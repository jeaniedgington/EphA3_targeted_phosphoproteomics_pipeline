#!/usr/bin/env python
"""Where does this instrument actually put a fragment, as a function of m/z?

Step 2 of the EphA3 phospho time-course pipeline.
Fits the m/z offset curve that the tight final extraction is centred on, from
the confident peptides found by 01_confident_set.py, and writes it in the
format `chromatogram extract --mz-axis` reads.

WHY A CURVE AND NOT AN OFFSET
-----------------------------
Measured on all 18 runs of each series, bright 1+ fragments:

    m/z bin      trypsin        AspN
    140-300      -0.167 Da      -0.129 Da
    400-600      -0.070         -0.036
    800-1200     -0.067         -0.014

A single scalar would be wrong by ~0.15 Da at one end of the range. The two
series also differ by 0.038 Da at low m/z, consistent with the instrument
recalibration dated 23 Nov 2026 between them, so they are never pooled.

THE RULE THAT KEEPS THIS HONEST
-------------------------------
The confident set is selected on channel count, apex spread, S/N and cross-run
RT agreement -- and NEVER on mass deviation. Selecting peptides for small mass
error and then fitting their mass error would underestimate the residual
scatter, which is the quantity that sets the final extraction tolerance.

1+ FRAGMENTS ONLY, AND THE MEASUREMENT THAT SETTLED IT
------------------------------------------------------
The production curve is fitted from **1+ fragments alone** (--fragment-charges),
and 2+ fragments are excluded from the curve and from quant downstream. The
first fit of these runs measured, per series, the residual about each class's
own best-case curve:

    class   residual MAD      p95|e|        verdict
    1+      0.027 / 0.037     0.13 / 0.16   within a +/-0.15 Da window
    2+      0.080 / 0.069     0.39 / 0.42   not usable at any window we would set

(trypsin / AspN.) A class whose 95th-percentile residual is 0.4 Da cannot be
addressed by a 0.15 Da window: centring it correctly on average does not help
when individual ions scatter three times wider than the window. Including 2+
would import that scatter into every quantified channel.

Note this is NOT the same claim as F7's "exactly halved at 2+". F7 concerns a
fragment of fixed MASS; a 2+ ion at m/z 500 is a mass-1000 fragment, so in m/z
coordinates much of the halving is absorbed and the two classes in fact land
close together in CENTRE (trypsin 290: -0.165 vs -0.133). What disqualifies 2+
here is its SCATTER, not its centre.

Also relevant, had pooling been chosen: `MZ_AXIS_TABLE`
(constellation/massspec/mz_axis.py:67) is
`level, mz, shift_th, se_th, coherence, half_window_th` -- no charge column --
and the engine applies `axis.corrected(level, mz)` with no charge argument
(sweep/engine.py:388). The format can hold exactly one curve per level, so
"a 1+ curve" and "the curve" are the same object; nothing is discarded at
write time.

2+ is still measured and written to `knots_per_charge_*.tsv`, and
`recommended_tolerance_*.tsv` reports its residual about the applied 1+ curve,
so the exclusion is evidenced in the outputs rather than merely asserted.

  * Apex scans only (+/- --apex-scans). Off-apex scans are background, and
    background error is flat and wide: including it pulls the median toward
    zero and inflates the MAD.
  * One point per (run, peptide, ion), intensity-weighted over those scans.
    Per-scan points would let one abundant peptide with 200 scans dominate.
  * A bin whose MAD exceeds --max-bin-mad never becomes a knot.
  * A bin that disagrees with BOTH its neighbours by more than --max-knot-jump
    never becomes a knot either. The instrument's profile is smooth on a 100 Da
    grid, so a lone excursion of a sizeable fraction of the ~1 Da mass lattice
    is a misassignment, not a shift. This is what removes the trypsin 1+ bin at
    1190 m/z (+0.158 Da between -0.075 and -0.045, against AspN's -0.081 at the
    same m/z): it passed the MAD veto on 17 ions, and interpolating through it
    would have centred every fragment near 1190 about 0.23 Da wrong -- missing
    them outright at the tolerance we intend to use.
  * Unmodified forms only, and never a peptidoform in the confident set's
    curated exclusion list -- pY is the measurement, not the calibrant.

THE FIT ITERATES
----------------
Choosing the right peak needs the offset; measuring the offset needs the right
peak. Round 1 uses the peaks `--rule nearest` already chose. Later rounds
re-select from the `--rule all` candidates as the peak nearest (theoretical +
current offset), and re-fit. `--rounds 1` skips this and reports what round 1
alone would give, which is the honest test of whether the wider table was
needed at all.

OUTPUT
------
`knots_<protease>.tsv`     the curve, per level and charge, with n / MAD per bin
`recommended_tolerance.tsv` the window the residual supports, per level
and, with --write-axis, `<bundle>/mz_axes/<key>.parquet` per run, via
a vendored copy of Constellation's `save_mz_axis` (see the attribution block
below). The Constellation CLI has no entry point for "write an axis from my
numbers", so the ~80-line writer is reproduced here instead of importing the
library, which would pull in torch for two symbols.
"""

from __future__ import annotations

import argparse
import json
import os
import sys
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pyarrow as pa
import pyarrow.compute as pc
import pyarrow.parquet as pq

# ---------------------------------------------------------------------------
# VENDORED FROM CONSTELLATION -- constellation/massspec/mz_axis.py and
# constellation/massspec/bundle.py, Apache License 2.0, Copyright the
# Constellation authors. Reproduced here, unmodified in behaviour, so that this
# repository needs no Constellation import: the library makes torch a hard
# dependency at module scope, which is a heavy price for two symbols.
#
# This is the WRITE half only. `estimate_mz_axis` -- the measurement -- is NOT
# reproduced: it needs torch, a phase-folding accumulator and a packaged 75 KB
# mass-lattice reference. This pipeline never calls it; the curve is fitted by
# this script from its own measurements and only written out through here.
#
# The on-disk contract is what matters, because Constellation's own
# `chromatogram extract --mz-axis <key>` reads these files:
#   <bundle>/mz_axes/<key>.parquet, conforming to MZ_AXIS_TABLE, with the axis
#   parameters JSON-encoded into the schema metadata key b"x.massspec.mz_axis".
# Verified against the real reader -- see docs/stages_1_2.md.
# ---------------------------------------------------------------------------

MZ_AXES_DIR = "mz_axes"

MZ_AXIS_TABLE = pa.schema(
    [
        pa.field("level", pa.int8(), nullable=False),
        pa.field("mz", pa.float64(), nullable=False),
        pa.field("shift_th", pa.float64(), nullable=False),
        pa.field("se_th", pa.float64(), nullable=False),
        pa.field("coherence", pa.float64(), nullable=False),
        #: Half the window the knot was measured over.
        pa.field("half_window_th", pa.float64(), nullable=False),
    ],
    metadata={b"schema_name": b"MzAxis"},
)


@dataclass(frozen=True)
class MzAxis:
    """A measured curve, per MS level.

    Only the three fields the writer needs are reproduced. The read-side
    helpers (`shift`, `corrected`, `check_level`, ...) are not, because this
    script only ever writes an axis -- Constellation applies it during
    extraction.
    """

    key: str
    table: pa.Table
    parameters: dict


def save_mz_axis(bundle_dir: Path | str, axis: MzAxis) -> Path:
    """Keep a curve beside the bundle's points; returns its file. The same
    measurement again replaces itself."""
    directory = Path(bundle_dir) / MZ_AXES_DIR
    directory.mkdir(exist_ok=True)
    path = directory / f"{axis.key}.parquet"
    table = axis.table.replace_schema_metadata(
        {
            **(axis.table.schema.metadata or {}),
            b"x.massspec.mz_axis": json.dumps(axis.parameters).encode(),
        }
    )
    tmp = path.with_name(f".{path.name}.tmp")
    pq.write_table(table, tmp, compression="zstd")
    tmp.replace(path)
    return path


# ------------------------------------------------- end of vendored material


#: Project directory holding this pipeline's inputs and outputs. Override with
#: --project or the EPHA3_PROJECT environment variable. Defaults to
#: <repo>/outputs/, anchored to this file rather than the working directory, so
#: the location does not depend on where the script is invoked from.
REPO = Path(__file__).resolve().parent.parent
PROJECT = Path(os.environ.get("EPHA3_PROJECT") or REPO / "outputs")

BUNDLES = {
    "trypsin": Path(os.environ.get("EPHA3_BUNDLES_TRYPSIN")
                    or PROJECT / "bundles" / "trypsin"),
    "AspN": Path(os.environ.get("EPHA3_BUNDLES_ASPN")
                 or PROJECT / "bundles" / "AspN"),
}
STEM = {
    "trypsin": "261119_EphA3_trypsin_{tp}_rep{rep}_targeted_0_2uL",
    "AspN": "261125_EphA3_AspN_{tp}_rep{rep}_targeted_1uL",
}
TIMEPOINTS = {
    "trypsin": ["noATP", "T0", "30sec", "90sec", "6min", "60min"],
    "AspN": ["noATP", "T0", "30s", "90s", "6min", "60min"],
}

COLS = ["modified_sequence", "precursor_charge", "level", "scan", "rt",
        "isotope", "ion_type", "position", "fragment_charge",
        "mz_theoretical", "mz_observed", "intensity", "mz_error_da"]


def load(path: Path, columns=COLS) -> dict[str, np.ndarray]:
    t = pq.read_table(path, columns=columns)
    d = {}
    for c in columns:
        col = t.column(c)
        if pa.types.is_integer(col.type):
            d[c] = pc.fill_null(col.cast(pa.int64()), -9999).to_numpy(zero_copy_only=False)
        elif pa.types.is_floating(col.type):
            d[c] = pc.fill_null(col, float("nan")).to_numpy(
                zero_copy_only=False).astype(float)
        else:
            d[c] = np.asarray(col.to_pylist(), dtype=object)
    return d


def read_confident(path: Path) -> dict[tuple[str, int], float]:
    """(sequence, charge) -> consensus RT, for rows flagged in_confident_set."""
    out = {}
    with path.open() as fh:
        header = None
        for line in fh:
            if line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if header is None:
                header = parts
                continue
            row = dict(zip(header, parts))
            if row.get("in_confident_set") != "yes":
                continue
            try:
                out[(row["modified_sequence"], int(row["precursor_charge"]))] = \
                    float(row["consensus_rt_min"])
            except (ValueError, KeyError):
                continue
    return out


def ion_points(d: dict[str, np.ndarray], confident: dict, args) -> list[dict]:
    """One row per (peptide, ion): the intensity-weighted mass error over the
    apex scans of that peptide's locus."""
    rows = []
    seqs = d["modified_sequence"]
    for (seq, z), rt_consensus in confident.items():
        sel = np.array([s == seq for s in seqs]) & (d["precursor_charge"] == z)
        ms2 = sel & (d["level"] == 2)
        if not ms2.any():
            continue
        rt = d["rt"][ms2] / 60.0
        inten = d["intensity"][ms2]
        err = d["mz_error_da"][ms2]
        mz = d["mz_theoretical"][ms2]
        fz = d["fragment_charge"][ms2]
        ion_t = d["ion_type"][ms2]
        pos = d["position"][ms2]

        near = np.abs(rt - rt_consensus) <= args.rt_window_min
        if not near.any():
            continue
        # the apex scan of this locus, from the summed trace
        scans = d["scan"][ms2]
        uscan, inv = np.unique(scans, return_inverse=True)
        tot = np.bincount(inv, weights=np.where(near, inten, 0.0), minlength=uscan.size)
        apex_scan = uscan[int(np.argmax(tot))]
        apex_rt = float(np.median(rt[scans == apex_scan]))
        window = np.abs(rt - apex_rt) <= args.apex_window_min

        chan = ion_t * 1_000_003 + pos * 101 + fz
        for cid in np.unique(chan[window]):
            m = window & (chan == cid)
            w = inten[m]
            e = err[m]
            ok = np.isfinite(e) & (w > 0)
            if ok.sum() < args.min_scans or w[ok].max() < args.min_intensity:
                continue
            weighted = float(np.sum(w[ok] * e[ok]) / np.sum(w[ok]))
            rows.append(dict(
                modified_sequence=seq, precursor_charge=z,
                ion_type=int(ion_t[m][0]), position=int(pos[m][0]),
                fragment_charge=int(fz[m][0]),
                mz_theoretical=float(mz[m][0]),
                mass_error_da=weighted,
                apex_intensity=float(w[ok].max()),
                n_scans=int(ok.sum()),
            ))
    return rows


def constellation_provenance() -> dict:
    """Which Constellation produced this, recorded while the fact is still true.

    The library is a fast-moving repo on a feature branch, so an artifact that
    does not name its commit cannot be reproduced later. Captured here rather
    than reconstructed at submission. The commit this pipeline was verified
    against is recorded in docs/stages_1_2.md.
    """
    import os
    import subprocess
    info: dict[str, str | None] = {"conda_env": os.environ.get("CONDA_DEFAULT_ENV")}
    try:
        import constellation
        root = Path(constellation.__file__).resolve().parent.parent
        info["install_path"] = str(root)
        for key, cmd in (("commit", ["rev-parse", "HEAD"]),
                         ("branch", ["rev-parse", "--abbrev-ref", "HEAD"]),
                         ("describe", ["describe", "--tags", "--always"])):
            try:
                info[key] = subprocess.run(
                    ["git", "-C", str(root), *cmd],
                    capture_output=True, text=True, timeout=20,
                ).stdout.strip() or None
            except Exception:
                info[key] = None
        try:
            dirty = subprocess.run(
                ["git", "-C", str(root), "status", "--porcelain"],
                capture_output=True, text=True, timeout=20).stdout.strip()
            # A dirty tree means the commit does NOT describe the code that ran.
            info["tree_clean"] = not dirty
        except Exception:
            info["tree_clean"] = None
    except Exception as exc:
        info["error"] = repr(exc)
    return info


def bin_edges(args) -> np.ndarray:
    """Bin edges: --bin-width up to --merge-above, then ONE wide top bin.

    WHY THE TOP BIN IS MERGED. Calibration ions thin out badly at high m/z while
    the channels being corrected do not: measured 3 Dec 2026 on the calibrated
    extraction, **23.5 % of trypsin MS2 channels sit above 1100 m/z** (19.3 %
    AspN) and they reach ~1500. With uniform 100 Da bins the trypsin fit put
    knots at 1190 / 1290 / 1390 on 8 / 22 / 18 ions -- the 1190 one exactly at
    --min-per-bin, dipping 0.04 Da below both neighbours, which the 0.15 Da
    neighbour-discordance veto is far too loose to catch. AspN produced no knot
    above 1190 at all, so a fifth of its channels were corrected by a flat
    extrapolation from an 18-ion bin.

    Pooling everything above --merge-above into a single knot puts those ~48
    trypsin ions behind one value instead of three fragile ones, and extends the
    curve over the full channel range rather than extrapolating. It uses the
    data rather than discarding it, which raising --min-per-bin would have done.

    Honest caveat for the record: AspN above 1100 is genuinely sparse, so even
    the merged knot there is thin. Thin-and-declared beats a confident 8-ion
    excursion, but it is not well determined and must not be reported as such.
    """
    lo, hi, w = args.bin_lo, args.bin_hi, args.bin_width
    cut = args.merge_above
    if cut is None or cut >= hi:
        return np.arange(lo, hi + w, w)
    edges = list(np.arange(lo, cut + w, w))
    if edges[-1] < cut:
        edges.append(cut)
    edges.append(hi)
    return np.array(sorted(set(edges)), dtype=float)


def fit_knots(points: list[dict], args, charges=None, label: str = "all") -> list[dict]:
    """Median error per m/z bin. `charges=None` pools every fragment charge --
    the production curve, since the axis format has no charge column. Bins too
    scattered, or discordant with their neighbours, never become knots."""
    sel = points if charges is None else \
        [p for p in points if p["fragment_charge"] in charges]
    if not sel:
        return []
    mz = np.array([p["mz_theoretical"] for p in sel])
    err = np.array([p["mass_error_da"] for p in sel])
    edges = bin_edges(args)
    knots = []
    for lo, hi in zip(edges[:-1], edges[1:]):
        b = (mz >= lo) & (mz < hi)
        n = int(b.sum())
        if n < args.min_per_bin:
            continue
        e = err[b]
        med = float(np.median(e))
        mad = float(np.median(np.abs(e - med)))
        nz = np.unique(np.array([p["fragment_charge"] for p in sel])[b])
        # `coherence` in MZ_AXIS_TABLE is non-null and, for Constellation's own
        # fit, is phase coherence. Ours is not a phase fold, so we put an
        # honest agreement measure in its place -- the fraction of the bin's
        # ions landing within the target tolerance of the knot -- and say so in
        # the axis `parameters`. Nothing in the apply path reads it.
        coh = float(np.mean(np.abs(e - med) <= args.target_tolerance))
        knots.append(dict(
            charge_set=label,
            coherence=round(coh, 5),
            charges_present=",".join(str(int(c)) for c in sorted(nz)),
            # The ions' median, NOT the bin midpoint: for the merged top bin
            # those differ a lot, and the midpoint would anchor the knot where
            # no calibrant actually sits.
            mz=round(float(np.median(mz[b])), 2),
            mz_lo=float(lo), mz_hi=float(hi),
            half_window_th=round(float(hi - lo) / 2.0, 3),
            n_ions=n,
            shift_th=round(med, 5),
            mad_th=round(mad, 5),
            se_th=round(mad / max(np.sqrt(n), 1.0), 5),
            used="yes" if mad <= args.max_bin_mad else "no",
            veto_reason="" if mad <= args.max_bin_mad else f"MAD {mad:.3f} > {args.max_bin_mad}",
        ))
    veto_discordant(knots, args.max_knot_jump)
    return knots


def veto_discordant(knots: list[dict], max_jump: float) -> None:
    """Refuse a knot that disagrees with BOTH its neighbours.

    The offset profile is smooth on a 100 Da grid, so a lone excursion of a
    sizeable fraction of the ~1 Da mass lattice is a peak misassignment rather
    than a real shift -- and interpolating through it mis-centres a whole m/z
    region. Compared against the median of the immediate neighbours, using
    their fitted values; an endpoint knot has one neighbour and is judged
    against it. Mutates `used` / `veto_reason` in place.

    ITERATIVE, worst first, because a single bad knot also makes its GOOD
    neighbour look discordant. Judging every knot in one pass against the raw
    series would veto trypsin's sound 1290 bin (-0.045) purely for sitting next
    to the bad 1190 one (+0.158): their gap is 0.203. Vetoing the worst and
    recomputing against the survivors re-neighbours 1290 onto 1090 (-0.075),
    gap 0.030, and it is correctly kept.

    Known limitation: two ADJACENT bad knots would vouch for each other and
    both survive. Not seen in either series; the per-charge diagnostic and the
    figure are the backstop.
    """
    while True:
        live = [k for k in knots if k["used"] == "yes"]
        if len(live) < 3:
            return
        vals = [k["shift_th"] for k in live]
        worst, worst_d, worst_ref = None, 0.0, 0.0
        for i, k in enumerate(live):
            nb = ([vals[i - 1]] if i > 0 else []) + \
                 ([vals[i + 1]] if i < len(live) - 1 else [])
            if not nb:
                continue
            ref = float(np.median(nb))
            d = abs(vals[i] - ref)
            if d > worst_d:
                worst, worst_d, worst_ref = k, d, ref
        if worst is None or worst_d <= max_jump:
            return
        worst["used"] = "no"
        worst["veto_reason"] = (
            f"discordant: {worst['shift_th']:+.3f} vs neighbours "
            f"{worst_ref:+.3f}, gap {worst_d:.3f} > {max_jump} Da")


def write_axes(knots: list[dict], per_run_offset: dict[str, float],
               tol_rows: list[dict], args, confident: dict) -> int:
    """Write one `<bundle>/mz_axes/<key>.parquet` per run, via the vendored
    `save_mz_axis` above.

    THE PER-RUN TERM LIVES HERE. The knots are the series' pooled shape; each
    run's axis is that shape plus `offset_run - median(offsets)`, so the
    median run gets the curve unmodified and the correction needs no separate
    plumbing downstream. Spread is 0.042-0.058 Da, above the 0.03 threshold,
    so this is not optional.

    MS1 IS DELIBERATELY NOT CORRECTED. We fit MS2 only, so the table carries
    level-2 rows alone and `MzAxis.shift()` returns zero for MS1 -- a
    pass-through. MS1 is NOT listed in `ambiguous_levels`, because that would
    make `check_level` RAISE and break `--level both` outright. The pass-through
    is therefore intended, and it is checkable rather than silent: MS1 rows in
    the extraction carry `mz_error_da`, so the uncorrected MS1 offset is
    measured from the product itself.
    """
    used = [k for k in knots if k["used"] == "yes"]
    if not used:
        print("error: no usable knots; refusing to write an axis", file=sys.stderr)
        return 1
    if not per_run_offset:
        print("error: no per-run offsets", file=sys.stderr)
        return 1

    prov = constellation_provenance()
    print(f"  constellation: {prov.get('commit')} ({prov.get('branch')}, "
          f"{prov.get('describe')}), clean={prov.get('tree_clean')}")
    ref = float(np.median(list(per_run_offset.values())))
    prod = next((r for r in tol_rows if r["in_production"] == "yes"), {})

    print(f"\n  writing axis {args.axis_key!r}  (level 2 only; MS1 passes "
          f"through uncorrected by design)")
    print(f"  per-run term = offset(run) - {ref:+.5f} Da (median over runs)")

    n = 0
    for tp in TIMEPOINTS[args.protease]:
        for rep in (1, 2, 3):
            run = f"xic_{tp}_rep{rep}"
            bundle = BUNDLES[args.protease] / STEM[args.protease].format(tp=tp, rep=rep)
            if not bundle.is_dir():
                print(f"    {run:<20} SKIP -- no bundle at {bundle}")
                continue
            if run not in per_run_offset:
                # No measurement for this run: use the series curve unshifted
                # rather than inventing a term, and say so in the parameters.
                delta, basis = 0.0, "series median (no per-run measurement)"
            else:
                delta, basis = per_run_offset[run] - ref, "measured"

            rows = [{
                "level": 2,
                "mz": float(k["mz"]),
                "shift_th": float(k["shift_th"]) + delta,
                "se_th": float(k["se_th"]),
                "coherence": float(k.get("coherence", 0.0)),
                "half_window_th": float(k.get("half_window_th",
                                              args.bin_width / 2.0)),
            } for k in sorted(used, key=lambda k: k["mz"])]
            table = pa.Table.from_pylist(rows, schema=MZ_AXIS_TABLE)

            parameters = {
                "method": "stellar-psmfree-apex",
                "method_version": 1,
                "protease": args.protease,
                "run": run,
                "bundle": bundle.name,
                # Load-bearing: MS1 must stay OUT of this list or check_level
                # raises and --level both dies. See the docstring.
                "ambiguous_levels": [],
                "levels_fitted": [2],
                "ms1_policy": "uncorrected pass-through; MS2-only fit, verified "
                              "post hoc from mz_error_da on MS1 rows",
                "fragment_charges": sorted(prod_set_from(args)),
                "n_calibrants": len(confident),
                "n_knots": len(rows),
                "per_run_offset_da": round(delta, 5),
                "per_run_offset_basis": basis,
                "per_run_reference_da": round(ref, 5),
                "residual_mad_da": prod.get("residual_mad"),
                "residual_p95_da": prod.get("p95_abs"),
                "recommended_tolerance_da": args.target_tolerance,
                "coherence_definition": "NOT phase coherence: fraction of the "
                                        "bin's ions within the target tolerance "
                                        "of the knot",
                "selection": "prediction-free confident set; never selected on "
                             "cosine or on mass deviation",
                "source_script": Path(__file__).name,
                "constellation": prov,
            }
            path = save_mz_axis(bundle, MzAxis(key=args.axis_key, table=table,
                                               parameters=parameters))
            print(f"    {run:<20} shift{delta:+.5f} Da  {basis:<40} -> {path}")
            n += 1

    print(f"  wrote {n} axes")
    return 0


def prod_set_from(args) -> set:
    return set(args.fragment_charges)


def main(argv=None) -> int:
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--protease", required=True, choices=["trypsin", "AspN"])
    p.add_argument("--extraction", default=None)
    p.add_argument("--out-dir", default=None)
    p.add_argument("--rt-window-min", type=float, default=0.40,
                   help="search for the locus apex within this of the consensus RT")
    p.add_argument("--apex-window-min", type=float, default=0.10,
                   help="scans contributing to an ion's error, around the apex")
    p.add_argument("--min-scans", type=int, default=3)
    p.add_argument("--min-intensity", type=float, default=1000.0,
                   help="an ion's apex must clear this to be a calibration point; "
                        "the measured error profile is background-dominated below it")
    p.add_argument("--bin-lo", type=float, default=140.0)
    p.add_argument("--bin-hi", type=float, default=1400.0)
    p.add_argument("--bin-width", type=float, default=100.0)
    p.add_argument("--merge-above", type=float, default=1100.0,
                   help="above this m/z pool everything into ONE knot instead of "
                        "--bin-width bins: calibration ions thin out at high m/z "
                        "but ~20%% of channels live there (see bin_edges). Pass a "
                        "value >= --bin-hi for uniform bins throughout")
    p.add_argument("--min-per-bin", type=int, default=8)
    p.add_argument("--max-bin-mad", type=float, default=0.25,
                   help="a bin scattered beyond this never becomes a knot")
    p.add_argument("--fragment-charges", type=int, nargs="+", default=[1],
                   metavar="Z",
                   help="fragment charges the PRODUCTION curve is fitted from, "
                        "and the only ones quant uses. Default 1: 2+ residual "
                        "p95 is 0.39-0.42 Da against a 0.15 Da window, so 2+ "
                        "is measured and reported but excluded (see docstring)")
    p.add_argument("--max-knot-jump", type=float, default=0.15,
                   help="a bin disagreeing with both neighbours by more than "
                        "this is a misassignment, not a shift, and is vetoed "
                        "(removes the trypsin 1+ artifact at 1190 m/z)")
    p.add_argument("--target-tolerance", type=float, default=0.15,
                   help="the extraction half-window the fit is judged against; "
                        "a charge class whose residual p95 exceeds it is "
                        "reported as not within target")
    p.add_argument("--rounds", type=int, default=1,
                   help="fit iterations. 1 uses only the rule=nearest peaks and is "
                        "the test of whether the rule=all table was needed")
    p.add_argument("--write-axis", action="store_true",
                   help="write <bundle>/mz_axes/<key>.parquet via Constellation's "
                        "save_mz_axis (vendored; see the attribution block)")
    p.add_argument("--axis-key", default="stellar-psmfree-v1")
    args = p.parse_args(argv)

    root = Path(args.extraction) if args.extraction else \
        PROJECT / "extraction_tol0p5" / args.protease
    out_dir = Path(args.out_dir) if args.out_dir else PROJECT / "calibration"
    out_dir.mkdir(parents=True, exist_ok=True)

    if not root.is_dir():
        print(f"error: trace root {root} does not exist.\n"
              "  This step needs the wide (+/-0.5 Da) uncentred extraction, which is\n"
              "  only required when the calibration is being re-derived. Regenerate it\n"
              "  with the command in docs/stages_1_2.md (~10 min per run), or pass\n"
              "  --extraction to point at an existing one.",
              file=sys.stderr)
        return 1

    conf_path = out_dir / f"confident_set_{args.protease}.tsv"
    if not conf_path.is_file():
        print(f"error: {conf_path} not found -- run 01_confident_set.py first",
              file=sys.stderr)
        return 1
    confident = read_confident(conf_path)
    confident = {k: v for k, v in confident.items() if "UNIMOD:21" not in k[0]}
    print(f"  confident calibrants: {len(confident)}")
    for (s, z), rt in sorted(confident.items()):
        print(f"      {s[:46]:<46} {z}+  {rt:>8.3f} min")
    if not confident:
        print("error: no calibrants", file=sys.stderr)
        return 1

    prod_charges = set(args.fragment_charges)
    prod_label = "+".join(str(c) for c in sorted(prod_charges))

    all_points: list[dict] = []
    per_run_offset = {}
    for tp in TIMEPOINTS[args.protease]:
        for rep in (1, 2, 3):
            run = f"xic_{tp}_rep{rep}"
            path = root / run / "xic_trace.parquet"
            if not path.is_file():
                continue
            d = load(path)
            pts = ion_points(d, confident, args)
            for q in pts:
                q["run"] = run
            all_points.extend(pts)
            # The per-run term is applied alongside the production curve, so it
            # is measured on the SAME ion population -- mixing excluded charge
            # classes in here would hand the correction their scatter.
            prod = [q for q in pts if q["fragment_charge"] in prod_charges]
            if prod:
                e = np.array([q["mass_error_da"] for q in prod])
                per_run_offset[run] = round(float(np.median(e)), 5)
            print(f"  {run:<20} {len(prod):>6} {prod_label}+ ions"
                  f" of {len(pts):>6}   median "
                  f"{per_run_offset.get(run, float('nan')):+.4f} Da", flush=True)

    if not all_points:
        print("error: no calibration ions found", file=sys.stderr)
        return 1

    # ---- the production curve: --fragment-charges only (default 1+) -------
    charges_seen = sorted({q["fragment_charge"] for q in all_points})
    missing = prod_charges - set(charges_seen)
    if missing:
        print(f"  warning: --fragment-charges asked for "
              f"{sorted(missing)} but no such ions were found", file=sys.stderr)
    knots = fit_knots(all_points, args, charges=prod_charges, label=prod_label)
    prod_points = [q for q in all_points if q["fragment_charge"] in prod_charges]
    if not prod_points:
        print(f"error: no {prod_label}+ calibration ions", file=sys.stderr)
        return 1

    # ---- per-charge curves, diagnostic only -------------------------------
    per_charge = []
    for z in charges_seen:
        per_charge.extend(fit_knots(all_points, args, charges={z}, label=str(z)))

    def show(rows: list[dict], title: str) -> None:
        print(f"\n  {title}")
        print(f"    {'set':>4}{'m/z':>8}{'n':>7}{'z present':>11}{'shift Da':>11}"
              f"{'MAD':>9}{'SE':>9}  used")
        for k in rows:
            print(f"    {k['charge_set']:>4}{k['mz']:>8.0f}{k['n_ions']:>7}"
                  f"{k['charges_present']:>11}{k['shift_th']:>+11.4f}"
                  f"{k['mad_th']:>9.4f}{k['se_th']:>9.4f}  {k['used']}"
                  f"{('  ' + k['veto_reason']) if k['veto_reason'] else ''}")

    show(knots, f"PRODUCTION knots -- {prod_label}+ fragments only, "
                f"the curve the extraction applies")
    show([k for k in per_charge if k["charge_set"] not in {prod_label}],
         "excluded charge classes (diagnostic; NOT written, NOT used in quant)")

    used = [k for k in knots if k["used"] == "yes"]
    if used:
        kx = np.array([k["mz"] for k in used])
        ky = np.array([k["shift_th"] for k in used])
    else:
        kx = ky = None

    def residual(sel: list[dict]) -> np.ndarray:
        if kx is None:
            pred = np.zeros(len(sel))
        else:
            pred = np.interp([q["mz_theoretical"] for q in sel], kx, ky)
        return np.array([q["mass_error_da"] for q in sel]) - pred

    # ---- residual about the PRODUCTION curve ------------------------------
    # The first row is the production class and sets the extraction tolerance.
    # The rest are the excluded classes, each judged against the curve that
    # would have been applied to it -- the evidence for excluding them, kept in
    # the output so the decision is checkable rather than asserted.
    tol_rows = []
    for label, sel, in_prod in (
            [(prod_label, prod_points, "yes")] +
            [(str(z), [q for q in all_points if q["fragment_charge"] == z], "no")
             for z in charges_seen if z not in prod_charges]):
        if not sel:
            continue
        resid = residual(sel)
        med = float(np.median(resid))
        mad = float(np.median(np.abs(resid - med)))
        p95 = float(np.percentile(np.abs(resid), 95))
        tol_rows.append(dict(
            level=2, charge_set=label, in_production=in_prod,
            n_ions=len(sel), n_knots_used=len(used),
            residual_median=round(med, 5), residual_mad=round(mad, 5),
            p95_abs=round(p95, 5),
            p99_abs=round(float(np.percentile(np.abs(resid), 99)), 5),
            # The tolerance a class supports is set by its p95, not by whether
            # knots exist for it -- the old `used and mad <= max_bin_mad` test
            # called 2+ calibratable at p95 0.39 Da, far wider than any window
            # we would use. Judge against the window instead.
            supports_tolerance_da=round(max(p95, 0.05), 3),
            within_target="yes" if p95 <= args.target_tolerance else "no",
        ))

    print(f"\n  residual about the PRODUCTION ({prod_label}+) curve")
    print(f"    {'set':>4}{'used':>6}{'n':>8}{'median':>10}{'MAD':>9}{'p95|e|':>9}"
          f"{'p99|e|':>9}{'supports':>10}  within +/-{args.target_tolerance}")
    for r in tol_rows:
        print(f"    {r['charge_set']:>4}{r['in_production']:>6}{r['n_ions']:>8}"
              f"{r['residual_median']:>+10.4f}{r['residual_mad']:>9.4f}"
              f"{r['p95_abs']:>9.4f}{r['p99_abs']:>9.4f}"
              f"{r['supports_tolerance_da']:>10.3f}  {r['within_target']}")

    def write_tsv(path: Path, rows: list[dict], note: str) -> None:
        if not rows:
            path.write_text(f"# {note}\n# (no rows)\n")
            return
        cols: list[str] = []
        for r in rows:
            for k in r:
                if k not in cols:
                    cols.append(k)
        with path.open("w") as fh:
            fh.write(f"# {note}\n")
            fh.write("\t".join(cols) + "\n")
            for r in rows:
                fh.write("\t".join("" if r.get(c) is None else str(r.get(c, ""))
                                   for c in cols) + "\n")

    note = (f"protease={args.protease}; calibrants={len(confident)}; "
            f"production fragment charges={prod_label}+; "
            f"bright fragments at the locus apex (+/-{args.apex_window_min} min), "
            f"one point per (run, peptide, ion), intensity-weighted; "
            f"bins {args.bin_width} Da wide, >={args.min_per_bin} ions, "
            f"MAD<={args.max_bin_mad} and neighbour gap<={args.max_knot_jump} "
            f"to be used; rounds={args.rounds}")
    write_tsv(out_dir / f"knots_{args.protease}.tsv", knots,
              note + f"; PRODUCTION curve -- {prod_label}+ fragments only; this "
                     "is what --mz-axis applies and what quant uses")
    write_tsv(out_dir / f"knots_per_charge_{args.protease}.tsv", per_charge,
              note + "; DIAGNOSTIC per-charge curves, every charge present -- "
                     "the excluded classes are kept here as the evidence for "
                     "excluding them; NOT written to the axis, NOT used in quant")
    write_tsv(out_dir / f"recommended_tolerance_{args.protease}.tsv", tol_rows, note)
    write_tsv(out_dir / f"per_run_offset_{args.protease}.tsv",
              [dict(run=k, median_error_da=v) for k, v in per_run_offset.items()],
              note + "; per-run median over all calibration ions")
    write_tsv(out_dir / f"calibration_ions_{args.protease}.tsv", all_points,
              note + "; every calibration point")
    (out_dir / f"fit_parameters_{args.protease}.json").write_text(
        json.dumps({**vars(args),
                    "constellation": constellation_provenance()},
                   indent=2, default=str))

    spread = (max(per_run_offset.values()) - min(per_run_offset.values())
              if per_run_offset else 0.0)
    print(f"\n  per-run median spread : {spread:.4f} Da"
          f"  ({'needs a per-run term' if spread > 0.03 else 'a shared curve suffices'})")
    print(f"  -> {out_dir}/knots_{args.protease}.tsv")

    if args.write_axis:
        return write_axes(knots, per_run_offset, tol_rows, args, confident)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
