#!/usr/bin/env python
"""Which peptides are confidently present, judged WITHOUT any prediction?

Step 1 of the EphA3 phospho time-course pipeline. Its output is the substrate
every calibration is fitted on:
fragment m/z knots, the Prosit NCE offset, and the retention-time consensus.

WHY THIS IS PREDICTION-FREE
---------------------------
Scoring normally leans on cosine against a predicted spectrum. Cosine needs a
Prosit NCE, and the NCE is itself one of the things being calibrated -- so
scoring this pass with an inherited NCE would bake in the assumption under test.
These metrics need no prediction at all:

    n_channels_over_bg   fragment channels whose in-window apex clears
                         `--over-bg-factor` x the 99th percentile of that
                         channel's OWN intensities outside the window
    apex_spread_s        max - min apex RT among those channels. Genuine loci
                         measured at 1.6-8.0 s; decoys at 6.4-54.4 s. This is
                         the criterion that rejected the 49.7-54.4 min DPHTYE
                         artifact, which correlation alone passed.
    snr_run              in-window apex of the summed trace / its own 99th
                         percentile outside the window
    n_runs_agreeing      runs whose best candidate falls within
                         `--rt-tol-min` of the cross-run consensus

BACKGROUND IS A PERCENTILE, NOT A MEDIAN -- AND THAT MATTERS
------------------------------------------------------------
The first version of this script used 5x the channel's run-MEDIAN as the
background. The extraction is all-RT, so most of a target's scans are empty, the
median is 0, and `max(median, 1)` collapsed the threshold to an absolute 5
counts, which anything clears. Every channel "passed" in every run: median
channels-over-background came out at 12-67 of ~40, and snr values reached 12,686
because the denominator was 1. The confident set it produced was junk -- it put
unmodified DPHTYE at 16.8 min (it is at 11.5), its phospho form at 11.9 (9.69),
and several trypsin peptides at 59.1 min, which is the wash.

The 99th percentile of a channel's own out-of-window intensities cannot go
degenerate the same way, is scale-free, and needs no tuned absolute floor --
only `--min-apex` as a guard against a channel that is genuinely empty outside
the window passing on a handful of counts.

CROSS-RUN AGREEMENT IS A GATE, NOT A FOOTNOTE
---------------------------------------------
The same first version computed the across-run RT spread and then only reported
it -- while admitting peptides whose "detections" scattered over 20-47 minutes.
A peptide run on a fixed method elutes in the same place every time, to well
inside a minute (measured drift across these series: -0.175 to +0.71 min). So
candidates are now clustered ACROSS runs and a peptide enters the confident set
only when `--min-runs` runs agree to within `--rt-tol-min`. This is the most
specific prediction-free evidence available and it costs nothing.

AND WHY THE PRECURSOR ENVELOPE IS *NOT* USED HERE
-------------------------------------------------
The envelope (M/M+1/M+2) is a good criterion and is used in pass 2 -- but it
cannot be used on this input. The interim extraction is +/-0.5 Da, which is
wider than the isotope spacing at charge >=2 (1.00336/z = 0.502 at 2+, 0.334 at
3+), so a precursor's own isotope channels overlap and a channel whose isotope is
absent is filled by its neighbour. Measured in point_claims.parquet: 85% of
multiply-claimed peaks (trypsin) and 97% (AspN) are one target's own isotope
channels. The envelope is therefore the single metric this artifact destroys.
It is computed and reported below for the record, with `envelope_trusted=no`,
and it is NOT gated on.

NO MASS FILTER, DELIBERATELY
----------------------------
A fragment channel can clear background on a pure noise peak. The protection is
co-elution, not mass: background peaks do not peak together across five channels
inside 12 s. Leaving the mass filter out keeps this pass free of the calibration
it is meant to produce -- the disjointness rule stated below. Median mass
deviation is reported per candidate, never gated on.

CANDIDATE SEARCH
----------------
The extraction is all-RT (no --rt-window), so the peak must be found rather than
assumed. The summed fragment trace is smoothed, its top `--n-candidates` maxima
at least `--min-separation-min` apart are taken, each is scored, and the best is
reported -- so a target whose global maximum is an interferent can still be found
at its real peak.

Self-contained single file. Reads bundles' extracted traces only;
no Constellation import.
"""

from __future__ import annotations

import argparse
import json
import os
import sys
from pathlib import Path

import numpy as np
import pyarrow as pa
import pyarrow.compute as pc
import pyarrow.parquet as pq

# --------------------------------------------------------------------------- #
# Run inventory, hardcoded: globbing hides the experimental design.
# --------------------------------------------------------------------------- #

TIMEPOINTS = {
    "trypsin": ["noATP", "T0", "30sec", "90sec", "6min", "60min"],
    "AspN": ["noATP", "T0", "30s", "90s", "6min", "60min"],
}

#: (run, reason) -- every one emitted to exclusions.tsv, never silently absent.
#: Runs dropped from pass 1 entirely. EMPTY BY DEFAULT -- a run is carried
#: unless there is a reason it cannot be read at all. A quality concern goes in
#: WATCH_RUNS below, not here, so that dropping a run is always a deliberate,
#: discussed act rather than a default inherited from an earlier analysis.
EXCLUDED_RUNS: dict[str, list[tuple[str, str]]] = {
    "trypsin": [],
    "AspN": [],
}

#: Runs CARRIED but with a recorded concern. Reported in `exclusions_*.tsv`
#: with status `carried`, counted in every total, and not dropped anywhere.
#: Promote one to EXCLUDED_RUNS only after an explicit decision.
#:
#: `xic_90sec_rep3`: 261119 PROVENANCE records a compositional failure. Kept
#: 3 Dec 2026 at the user's instruction pending a decision. Note its mass
#: calibration looks unremarkable -- per-run offset -0.0578 Da, inside the
#: -0.048 to -0.106 Da range of the other 17 runs -- so whatever is wrong with
#: it is composition, not mass accuracy, and it is sound as a calibrant source.
WATCH_RUNS = {
    "trypsin": [("xic_90sec_rep3",
                 "compositional failure, 261119 PROVENANCE; CARRIED pending "
                 "a decision (3 Dec 2026)")],
    "AspN": [],
}

#: Peptidoforms barred from the CALIBRATION SUBSTRATE by manual inspection.
#: They are still scored and still reported -- this only stops them anchoring
#: the mass calibration and the RT alignment, where a wrong locus propagates
#: into every other peptide's numbers.
#:
#: Curated, not inferred: each entry records a locus established by hand
#: vetting that this prediction-free pass cannot reach. Keyed
#: (modified_sequence, charge) with charge None meaning any.
CALIBRATION_EXCLUDE = {
    "AspN": [
        ("DPHTYE", None,
         "pass 1 locks onto the 13.4 min feature (16/18 runs, MAD 0.067) because "
         "that feature has tighter chromatography than the peptide. It is a "
         "diagnosed interferent: M+0 is 0.00-0.05 of the envelope in ALL 18 runs, "
         "it is b2/y4-dominant, 4-5x larger than the real peak, and flat across "
         "the series (late/base 0.85) where the peptide depletes 76%. The real "
         "locus is ~11.5 min, established by manual vetting (median cosine 0.88 "
         "over 12 runs vs the 260908 identification, all six channels co-eluting "
         "r = 0.72-1.00). The criterion that separates them is the precursor "
         "envelope, which the interim +/-0.5 Da extraction destroys via isotope "
         "overlap -- so this pass cannot make the call and is overridden here."),
    ],
    "trypsin": [],
}


def calibration_exclusion(protease: str, seq: str, z: int) -> str | None:
    for ex_seq, ex_z, reason in CALIBRATION_EXCLUDE.get(protease, []):
        if ex_seq == seq and (ex_z is None or int(ex_z) == int(z)):
            return reason
    return None

#: Project directory holding this pipeline's inputs and outputs. Override with
#: --project or the EPHA3_PROJECT environment variable. Defaults to
#: <repo>/outputs/, anchored to this file rather than the working directory, so
#: the location does not depend on where the script is invoked from.
REPO = Path(__file__).resolve().parent.parent
PROJECT = Path(os.environ.get("EPHA3_PROJECT") or REPO / "outputs")

TRACE_COLS = [
    "target_id", "modified_sequence", "precursor_charge", "level", "scan", "rt",
    "isotope", "ion_type", "position", "fragment_charge",
    "mz_theoretical", "mz_observed", "intensity", "mz_error_da",
]

INT_FILL = -9999


def runs_for(protease: str) -> list[str]:
    excluded = {r for r, _ in EXCLUDED_RUNS[protease]}
    out = []
    for tp in TIMEPOINTS[protease]:
        for rep in (1, 2, 3):
            name = f"xic_{tp}_rep{rep}"
            if name not in excluded:
                out.append(name)
    return out


# --------------------------------------------------------------------------- #
# Reading
# --------------------------------------------------------------------------- #

def read_trace(path: Path) -> dict[str, np.ndarray]:
    """Columns as numpy, with nulls filled. Several key columns are null by
    design (`isotope` on MS2 rows, `ion_type`/`position`/`fragment_charge` on
    MS1 rows) and are int8, which a large sentinel overflows -- so cast first."""
    table = pq.read_table(path, columns=TRACE_COLS)
    out: dict[str, np.ndarray] = {}
    for name in TRACE_COLS:
        col = table.column(name)
        if pa.types.is_integer(col.type):
            col = col.cast(pa.int64())
            out[name] = pc.fill_null(col, INT_FILL).to_numpy(zero_copy_only=False)
        elif pa.types.is_floating(col.type):
            out[name] = pc.fill_null(col, float("nan")).to_numpy(
                zero_copy_only=False).astype(float)
        else:
            out[name] = np.asarray(col.to_pylist(), dtype=object)
    return out


def smooth(y: np.ndarray, width: int) -> np.ndarray:
    """Boxcar, odd width, edges handled by shrinking the window."""
    if width <= 1 or y.size < 3:
        return y
    width = min(width | 1, (y.size // 2) * 2 + 1)
    kernel = np.ones(width)
    num = np.convolve(y, kernel, mode="same")
    den = np.convolve(np.ones_like(y), kernel, mode="same")
    return num / np.maximum(den, 1.0)


# --------------------------------------------------------------------------- #
# Scoring one target in one run
# --------------------------------------------------------------------------- #

def score_target(d: dict[str, np.ndarray], rows: np.ndarray, args) -> list[dict]:
    """Candidate peaks for one target in one run, best first.

    Builds a (channel x scan) matrix of MS2 intensities, finds maxima of the
    smoothed summed trace, and measures the prediction-free criteria at each.
    """
    level = d["level"][rows]
    ms2 = rows[level == 2]
    ms1 = rows[level == 1]
    if ms2.size == 0:
        return []

    rt_min = d["rt"][ms2] / 60.0                      # bundle rt is SECONDS
    scan = d["scan"][ms2]
    inten = d["intensity"][ms2]
    err = d["mz_error_da"][ms2]

    # channel identity for a fragment: (ion_type, position, fragment_charge)
    chan = (d["ion_type"][ms2] * 1_000_003
            + d["position"][ms2] * 101
            + d["fragment_charge"][ms2])
    chan_ids, chan_ix = np.unique(chan, return_inverse=True)
    scan_ids, scan_ix = np.unique(scan, return_inverse=True)
    n_chan, n_scan = chan_ids.size, scan_ids.size
    if n_chan < args.min_channels or n_scan < 2 * args.smooth_scans:
        return []

    # dense matrices; duplicates cannot occur under rule=nearest
    mat = np.zeros((n_chan, n_scan))
    mat[chan_ix, scan_ix] = inten
    emat = np.full((n_chan, n_scan), np.nan)
    emat[chan_ix, scan_ix] = err

    rt_of_scan = np.zeros(n_scan)
    rt_of_scan[scan_ix] = rt_min
    order = np.argsort(rt_of_scan)
    mat, emat, rt_of_scan = mat[:, order], emat[:, order], rt_of_scan[order]

    summed = mat.sum(axis=0)
    smoothed = smooth(summed, args.smooth_scans)

    # candidate maxima inside the usable gradient, at least
    # --min-separation-min apart
    usable = (rt_of_scan >= args.min_rt) & (rt_of_scan <= args.max_rt)
    candidates: list[int] = []
    work = np.where(usable, smoothed, -np.inf)
    for _ in range(args.n_candidates):
        i = int(np.argmax(work))
        if not np.isfinite(work[i]) or work[i] <= 0:
            break
        candidates.append(i)
        near = np.abs(rt_of_scan - rt_of_scan[i]) < args.min_separation_min
        work[near] = -np.inf

    half = args.window_min
    results = []
    for i in candidates:
        rt0 = float(rt_of_scan[i])
        in_win = np.abs(rt_of_scan - rt0) <= half
        outside = np.abs(rt_of_scan - rt0) > args.bg_exclude_min
        if in_win.sum() < 3 or outside.sum() < 50:
            continue

        sub = mat[:, in_win]
        apex = sub.max(axis=1)
        # background: the 99th percentile of each channel's OWN intensities
        # away from the candidate. Cannot go degenerate the way a median does.
        bg = np.percentile(mat[:, outside], args.bg_percentile, axis=1)
        thresh = np.maximum(args.over_bg_factor * bg, args.min_apex)
        over = apex >= thresh
        n_over = int(over.sum())

        if n_over >= 2:
            apex_at = np.argmax(sub, axis=1)
            apex_rt = rt_of_scan[in_win][apex_at]
            spread_s = float((apex_rt[over].max() - apex_rt[over].min()) * 60.0)
        else:
            spread_s = float("nan")

        s_bg = float(np.percentile(summed[outside], args.bg_percentile))
        snr = float(summed[in_win].max() / max(s_bg, 1.0))

        # reported, never gated on (disjointness rule; see the docstring)
        e_sub = emat[:, in_win]
        bright = sub >= thresh[:, None]
        dev = float(np.nanmedian(e_sub[bright])) if bright.any() else float("nan")

        results.append(dict(
            cand_rt_min=round(rt0, 4),
            n_channels_total=n_chan,
            n_channels_over_bg=n_over,
            apex_spread_s=None if np.isnan(spread_s) else round(spread_s, 2),
            snr_run=round(snr, 3),
            frag_mass_dev_da=None if np.isnan(dev) else round(dev, 4),
            summed_apex=round(float(summed[in_win].max()), 1),
            summed_bg=round(s_bg, 2),
        ))

    # envelope, reported with envelope_trusted=no (see module docstring)
    env = {"env_m0": None, "env_m1": None, "env_m2": None}
    if ms1.size and results:
        rt1 = d["rt"][ms1] / 60.0
        iso = d["isotope"][ms1]
        in_win = np.abs(rt1 - results[0]["cand_rt_min"]) <= half
        tot = 0.0
        peaks = {}
        for k in (0, 1, 2):
            sel = in_win & (iso == k)
            peaks[k] = float(d["intensity"][ms1][sel].max()) if sel.any() else 0.0
            tot += peaks[k]
        if tot > 0:
            env = {f"env_m{k}": round(peaks[k] / tot, 4) for k in (0, 1, 2)}

    for r in results:
        r.update(env)
        r["envelope_trusted"] = "no"

    def rank(r):
        spread = r["apex_spread_s"]
        return (-r["n_channels_over_bg"],
                spread if spread is not None else 1e9,
                -r["snr_run"])

    results.sort(key=rank)
    return results


# --------------------------------------------------------------------------- #
# Driver
# --------------------------------------------------------------------------- #

def main(argv=None) -> int:
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--protease", required=True, choices=["trypsin", "AspN"])
    p.add_argument("--extraction", default=None,
                   help="trace root (default <project>/extraction_tol0p5/<protease>)")
    p.add_argument("--out-dir", default=None,
                   help="default <project>/calibration")
    p.add_argument("--window-min", type=float, default=0.40,
                   help="half-width of the scoring window, minutes (default 0.40, "
                        "matching the production integration window)")
    p.add_argument("--over-bg-factor", type=float, default=5.0)
    p.add_argument("--bg-percentile", type=float, default=99.0,
                   help="percentile of a channel's out-of-window intensities used "
                        "as its background (default 99). NOT a median -- see the "
                        "module docstring for why that failed")
    p.add_argument("--bg-exclude-min", type=float, default=1.0,
                   help="scans within this of the candidate are excluded from its "
                        "own background estimate, minutes")
    p.add_argument("--min-apex", type=float, default=50.0,
                   help="absolute floor on a channel's in-window apex, so a channel "
                        "empty outside the window cannot pass on a few counts")
    p.add_argument("--min-channels", type=int, default=4,
                   help="a target with fewer extracted fragment channels is skipped")
    p.add_argument("--smooth-scans", type=int, default=5)
    p.add_argument("--n-candidates", type=int, default=8)
    p.add_argument("--min-separation-min", type=float, default=0.5)
    p.add_argument("--min-rt", type=float, default=4.0,
                   help="ignore candidates before this, minutes (the void)")
    p.add_argument("--max-rt", type=float, default=56.0,
                   help="ignore candidates after this, minutes. The first version "
                        "put several trypsin peptides at 59.1 min, which is the "
                        "ACN wash ramp, not chromatography")
    # confident-set thresholds
    p.add_argument("--min-over-bg", type=int, default=5)
    p.add_argument("--max-spread-s", type=float, default=12.0)
    p.add_argument("--min-snr", type=float, default=10.0)
    p.add_argument("--rt-tol-min", type=float, default=0.5,
                   help="how close two runs' candidates must be to count as the "
                        "same locus (default 0.5; measured run-to-run drift across "
                        "these series is -0.175 to +0.71 min)")
    p.add_argument("--min-runs", type=int, default=12,
                   help="runs that must AGREE on one locus for the confident set")
    p.add_argument("--include-modified", action="store_true",
                   help="keep modified forms in the confident set. OFF by default: "
                        "pY is the measurement, not the calibrant")
    args = p.parse_args(argv)

    root = Path(args.extraction) if args.extraction else PROJECT / "extraction_tol0p5" / args.protease
    if not root.is_dir():
        print(f"error: trace root {root} does not exist.\n"
              "  This step needs the wide (+/-0.5 Da) uncentred extraction, which is\n"
              "  only required when the calibration is being re-derived. Regenerate it\n"
              "  with the command in docs/stages_1_2.md (~10 min per run), or pass\n"
              "  --extraction to point at an existing one.",
              file=sys.stderr)
        return 1
    out_dir = Path(args.out_dir) if args.out_dir else PROJECT / "calibration"
    out_dir.mkdir(parents=True, exist_ok=True)

    runs = runs_for(args.protease)
    detail: list[dict] = []
    missing: list[str] = []

    for run in runs:
        path = root / run / "xic_trace.parquet"
        if not path.is_file():
            missing.append(run)
            print(f"  MISSING {run}", file=sys.stderr)
            continue
        d = read_trace(path)
        tids, inverse = np.unique(d["target_id"], return_inverse=True)
        print(f"  {run:<20} {len(d['target_id']):>10,} rows  {tids.size:>3} targets",
              flush=True)
        for t_i, tid in enumerate(tids):
            rows = np.flatnonzero(inverse == t_i)
            seqs = d["modified_sequence"][rows]
            seq = str(seqs[0]) if seqs.size else "?"
            z = int(np.max(d["precursor_charge"][rows]))
            cands = score_target(d, rows, args)
            if not cands:
                detail.append(dict(run=run, target_id=int(tid), modified_sequence=seq,
                                   precursor_charge=z, rank=0, passed="no",
                                   failing="no_fragment_channels"))
                continue
            for rank_i, c in enumerate(cands):
                fails = []
                if c["n_channels_over_bg"] < args.min_over_bg:
                    fails.append("n_channels")
                if c["apex_spread_s"] is None or c["apex_spread_s"] > args.max_spread_s:
                    fails.append("apex_spread")
                if c["snr_run"] < args.min_snr:
                    fails.append("snr")
                detail.append(dict(run=run, target_id=int(tid), modified_sequence=seq,
                                   precursor_charge=z, rank=rank_i,
                                   passed="yes" if not fails else "no",
                                   failing=",".join(fails), **c))

    # ---- cross-run clustering: a locus the runs AGREE on ------------------
    # A peptide run on a fixed method elutes in the same place every time. So
    # instead of taking each run's best candidate and hoping, seed every
    # candidate RT and keep the locus that the most DISTINCT runs support.
    passing_by_pep: dict[tuple, list[dict]] = {}
    runs_by_pep: dict[tuple, set] = {}
    for r in detail:
        key = (r["modified_sequence"], r["precursor_charge"])
        runs_by_pep.setdefault(key, set()).add(r["run"])
        if r.get("passed") == "yes" and r.get("cand_rt_min") is not None:
            passing_by_pep.setdefault(key, []).append(r)

    summary = []
    for key in sorted(runs_by_pep):
        seq, z = key
        cands = passing_by_pep.get(key, [])
        cluster: list[dict] = []
        for seed in cands:
            rt0 = seed["cand_rt_min"]
            members: dict[str, dict] = {}
            for c in cands:
                if abs(c["cand_rt_min"] - rt0) <= args.rt_tol_min:
                    prev = members.get(c["run"])
                    if prev is None or c["rank"] < prev["rank"]:
                        members[c["run"]] = c
            if len(members) > len(cluster):
                cluster = list(members.values())

        rts = np.array([c["cand_rt_min"] for c in cluster], dtype=float)
        modified = "UNIMOD" in seq
        excluded = calibration_exclusion(args.protease, seq, z)
        confident = (len(cluster) >= args.min_runs
                     and (args.include_modified or not modified)
                     and excluded is None)

        def med(field):
            vals = [c[field] for c in cluster if c.get(field) is not None]
            return round(float(np.median(vals)), 4) if vals else None

        summary.append(dict(
            modified_sequence=seq, precursor_charge=z,
            is_modified="yes" if modified else "no",
            calibration_excluded="yes" if excluded else "no",
            n_runs=len(runs_by_pep[key]),
            n_runs_passing_anywhere=len({c["run"] for c in cands}),
            n_runs_agreeing=len(cluster),
            consensus_rt_min=round(float(np.median(rts)), 4) if rts.size else None,
            rt_mad_min=round(float(np.median(np.abs(rts - np.median(rts)))), 4)
            if rts.size > 1 else None,
            rt_spread_min=round(float(rts.max() - rts.min()), 4) if rts.size > 1 else None,
            median_channels_over_bg=med("n_channels_over_bg"),
            median_apex_spread_s=med("apex_spread_s"),
            median_snr=med("snr_run"),
            median_frag_mass_dev_da=med("frag_mass_dev_da"),
            in_confident_set="yes" if confident else "no",
            exclusion_reason=excluded or "",
        ))

    def write_tsv(path: Path, rows: list[dict], header_note: str) -> None:
        if not rows:
            path.write_text(f"# {header_note}\n# (no rows)\n")
            return
        cols: list[str] = []
        for r in rows:
            for k in r:
                if k not in cols:
                    cols.append(k)
        with path.open("w") as fh:
            fh.write(f"# {header_note}\n")
            fh.write("\t".join(cols) + "\n")
            for r in rows:
                fh.write("\t".join("" if r.get(c) is None else str(r.get(c, ""))
                                   for c in cols) + "\n")

    note = (f"protease={args.protease}; prediction-free pass 1; "
            f"window=+/-{args.window_min} min; "
            f"bg=p{args.bg_percentile} outside +/-{args.bg_exclude_min} min, "
            f"over_bg={args.over_bg_factor}x, min_apex={args.min_apex}; "
            f"rt {args.min_rt}-{args.max_rt} min; "
            f"per-run gates: channels>={args.min_over_bg}, "
            f"spread<={args.max_spread_s}s, snr>={args.min_snr}; "
            f"confident: >={args.min_runs} runs agreeing within "
            f"+/-{args.rt_tol_min} min; "
            f"envelope reported but NOT gated (interim +/-0.5 Da isotope overlap)")
    write_tsv(out_dir / f"pass1_detail_{args.protease}.tsv", detail, note)
    write_tsv(out_dir / f"confident_set_{args.protease}.tsv", summary, note)

    excl = [dict(run=r, status="excluded", reason=reason)
            for r, reason in EXCLUDED_RUNS[args.protease]]
    excl += [dict(run=r, status="excluded", reason="trace file not found")
             for r in missing]
    excl += [dict(run=r, status="carried", reason=reason)
             for r, reason in WATCH_RUNS[args.protease]]
    write_tsv(out_dir / f"exclusions_{args.protease}.tsv", excl,
              f"protease={args.protease}; status=excluded means the run did not "
              f"contribute to pass 1, status=carried means it did and is only "
              f"flagged")
    for r, reason in WATCH_RUNS[args.protease]:
        print(f"  CARRIED with a concern: {r} -- {reason}")

    # a curated exclusion that matches nothing is a typo, not a no-op
    seen_keys = {(s["modified_sequence"], int(s["precursor_charge"])) for s in summary}
    for ex_seq, ex_z, _ in CALIBRATION_EXCLUDE.get(args.protease, []):
        if not any(ex_seq == s and (ex_z is None or int(ex_z) == z) for s, z in seen_keys):
            print(f"  !! CALIBRATION_EXCLUDE entry matches no target: "
                  f"{ex_seq!r} z={ex_z} -- check the spelling", file=sys.stderr)

    n_conf = sum(1 for s in summary if s["in_confident_set"] == "yes")
    barred = [s for s in summary if s["calibration_excluded"] == "yes"]
    print()
    print(f"  peptidoforms seen      : {len(summary)}")
    print(f"  in confident set       : {n_conf}")
    print(f"  barred by curation     : {len(barred)}")
    for s in barred:
        print(f"      {s['modified_sequence']} {s['precursor_charge']}+ "
              f"(pass 1 put it at {s['consensus_rt_min']} min, "
              f"{s['n_runs_agreeing']} runs agreeing)")
    print(f"  runs used              : {len(runs) - len(missing)} of {len(runs)}")
    print(f"  -> {out_dir / f'confident_set_{args.protease}.tsv'}")
    (out_dir / f"pass1_parameters_{args.protease}.json").write_text(
        json.dumps(vars(args), indent=2, default=str))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
