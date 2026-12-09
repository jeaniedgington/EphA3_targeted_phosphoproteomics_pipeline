#!/usr/bin/env python3
"""Which Prosit NCE reproduces these spectra? -- 261202 EphA3 time courses.

THE QUESTION
------------
Prosit's `collision_energies` input is a model coordinate, not the
instrument's setting. Downstream we use the prediction for three things:

  1. which fragments make the quant ion set (top-N predicted),
  2. cosine as identity evidence at the curation gate,
  3. the predicted side of the butterfly figures.

All three degrade if the NCE is wrong, so it gets measured here rather than
inherited.

WHAT WAS INHERITED, AND WHY IT IS NOT TRUSTED
---------------------------------------------
The earlier scripts used `NCE 27` = instrument 24 + 3, where the `+3` was an
**argparse default** citing an earlier instrument-characterisation result,
which establishes only that the
offset is approximately constant over the acquired range and says to read the
specific offset off its heat-map; it never asserts +3, and +3 was read at
instrument NCE **30**. Both production series here ran instrument NCE **24**
(measured: `hcd_energy` is a single value 24.0 on every MS2 scan of both, HCD,
no stepping). So the inherited number was never checked at the energy we used.

THE SUBSTRATE -- AND WHY IT IS THE CALIBRATION SET
--------------------------------------------------
Scoring a prediction against an observed spectrum needs to know *where* the
peptide elutes. Retention-time alignment is a LATER step, so using a
prediction-derived apex here would be circular.

The fit therefore runs on exactly the **9 prediction-free confident entries
per protease** that the m/z calibration used (`in_confident_set == yes` in
`confident_set_<prot>.tsv`). That set was selected on channel count over
background, apex spread, S/N and cross-run RT clustering -- **never on cosine
and never on mass deviation**. So no prediction picks the data its own fit is
scored on. Nine peptides is thin for a curve but ample for one scalar.

Two consequences of that choice, both real and both recorded rather than
hidden:

  * **Every confident entry is an unmodified, Cys-free peptide** (verified:
    no `UNIMOD:21`, no `UNIMOD:4` in either list). So the NCE is fitted
    without any phospho or carbamidomethyl peptide, then applied to both.
    This is the disjointness we want for pY -- pY is the measurement the
    calibration serves -- but it does mean the fit has not been tested on a
    modified ladder.
  * **DPHTYE is not in the AspN confident set** (barred by
    `CALIBRATION_EXCLUDE`: prediction-free pass 1 locks onto its 13.59 min
    interferent). DPHTYE is the Y602 peptide and the only entry on the narrow
    acquisition range, so the chosen NCE is *extrapolated* onto the single
    most important peptide in the series. Flagged in the output.

THE ACQUIRED-RANGE GATE -- the one that would silently bias the fit
------------------------------------------------------------------
Raising NCE shifts predicted intensity toward smaller fragments. If cosine is
scored against predicted ions that the instrument could not physically have
recorded, the sweep picks an NCE that compensates for missing-by-design ions
instead of measuring the energy.

The ranges are **parsed from `filter_string`, never assumed**, and they are
not uniform:

  trypsin  200-1500 m/z   all 30 entries
  AspN     200-1500 m/z   21 entries
  AspN     140- 850 m/z    3 entries -- DPHTYE 2+, pY-DPHTYE 2+, pY-DPHTYE 1+

That narrow method exists because DPHTYE's y1 sits at **148.06 m/z**, below
the 200 floor every other entry uses, and y1 carries the bulk of its signal.
So for DPHTYE the 200-1500 assumption would discard its dominant ion, and for
everything else a 140 floor would invent ions that were never scanned.

Every predicted ion is therefore gated by **that entry's own** acquired
range before the cosine is taken.

THE SCORING VECTOR
------------------
A **fixed** ion set, not "top-N predicted": all b/y 1+ ladder positions the
extractor produced for that entry, filtered to the acquired range. If the ion
set moved with NCE, the sweep would be comparing vectors of different
dimensionality across its own x-axis, which is not a comparison.

  observed[channel]  = mean(intensity in +/-RT_WINDOW of the consensus apex)
                       - median(intensity outside +/-BG_EXCLUDE)   [clipped >=0]
  predicted[channel] = Prosit intensity at this NCE, 0 if not returned

Cosine is scale-invariant, so the mean-vs-sum choice is immaterial; the
background term is per channel and scan-count-matched, which is why it is a
mean minus a median rather than a sum minus a sum.

Cosine is computed per (entry, run), reduced to a per-entry median over the 18
runs, then to a median over the 9 entries. Per-run-then-median rather than one
pooled spectrum so a single bright run cannot set the answer, and so run
scatter is observable.

DOES IT CHANGE ANYTHING? (`top6_sensitivity_<prot>.tsv`)
--------------------------------------------------------
The sweep is only worth its complexity if it moves a decision. So the script
also predicts **every** target at the chosen NCE and at the inherited 27, and
counts how many entries' top-6 in-range ion set actually differs. If that
count is ~0, the honest conclusion is that the inherited number was harmless,
and the output says so rather than implying a fix.

NOT DONE HERE, DELIBERATELY
---------------------------
The 261124 AspN runs carry the DPHTYE family at HCD 24/30/36 and would give an
independent slope check. **They are not production runs and are deliberately
not extracted into this analysis** (user's instruction, 3 Dec 2026), so no
external check on the NCE axis exists. Stated as a limitation.

Self-contained single file. Reads the calibrated extraction and
the bundles' scan metadata; the only Constellation coupling is the Koina
client (a library import, since the CLI's `predict-library` emits a library
rather than a per-NCE sweep).

Usage
-----
    python pipeline/03_nce_sweep.py --protease trypsin
    python pipeline/03_nce_sweep.py --protease AspN
    python pipeline/03_nce_sweep.py --plot-only          # combined figure
"""

from __future__ import annotations

import argparse
import csv
import json
import os
import re
import subprocess
import sys
from pathlib import Path

import numpy as np
import pyarrow as pa
import pyarrow.compute as pc
import pyarrow.parquet as pq

#: Project directory holding this pipeline's inputs and outputs. Override with
#: --project or the EPHA3_PROJECT environment variable. Defaults to
#: <repo>/outputs/, anchored to this file rather than the working directory, so
#: the location does not depend on where the script is invoked from.
REPO = Path(__file__).resolve().parent.parent
PROJECT = Path(os.environ.get("EPHA3_PROJECT") or REPO / "outputs")

#: Hardcoded inventory -- the experimental design belongs in
#: source, not in whatever happens to be on disk. `--root` relocates it.
PROTEASE = {
    "trypsin": {
        "bundles": Path(os.environ.get("EPHA3_BUNDLES_TRYPSIN")
                        or PROJECT / "bundles" / "trypsin"),
        "stem": "261119_EphA3_trypsin_{tp}_rep{r}_targeted_0_2uL",
        "timepoints": ["noATP", "T0", "30sec", "90sec", "6min", "60min"],
    },
    "AspN": {
        "bundles": Path(os.environ.get("EPHA3_BUNDLES_ASPN")
                        or PROJECT / "bundles" / "AspN"),
        "stem": "261125_EphA3_AspN_{tp}_rep{r}_targeted_1uL",
        "timepoints": ["noATP", "T0", "30s", "90s", "6min", "60min"],
    },
}

N_RUNS_EXPECTED = 18
INSTRUMENT_NCE = 24.0          # measured on both series, not assumed
INHERITED_NCE = 27.0           # instrument 24 + F10's argparse "+3"
IONS = {1: "b", 4: "y"}        # IonType enum as int8
COLOUR = {"trypsin": "#08519c", "AspN": "#c0392b"}

_FILTER = re.compile(r"ms2 ([\d.]+)@hcd([\d.]+) \[([\d.]+)-([\d.]+)\]")


# ---------------------------------------------------------------- provenance

def constellation_provenance() -> dict:
    """Stamp which Constellation produced this. Degrades to an error key."""
    out: dict[str, object] = {"conda_env": os.environ.get("CONDA_DEFAULT_ENV")}
    try:
        import constellation
        root = Path(constellation.__file__).resolve().parent.parent
        out["install_path"] = str(root)

        def git(*a: str) -> str:
            return subprocess.run(["git", "-C", str(root), *a],
                                  capture_output=True, text=True,
                                  check=True).stdout.strip()

        out["commit"] = git("rev-parse", "HEAD")
        out["branch"] = git("rev-parse", "--abbrev-ref", "HEAD")
        out["describe"] = git("describe", "--tags", "--always")
        out["tree_clean"] = git("status", "--porcelain") == ""
    except Exception as exc:                       # noqa: BLE001
        out["error"] = f"{type(exc).__name__}: {exc}"
    return out


# ------------------------------------------------------------------- reading

def read_confident(path: Path) -> list[dict]:
    """The 9 prediction-free entries, with their consensus apex RT."""
    rows = [ln for ln in path.read_text().splitlines() if not ln.startswith("#")]
    out = []
    for r in csv.DictReader(rows, delimiter="\t"):
        if r.get("in_confident_set") != "yes":
            continue
        out.append({"modseq": r["modified_sequence"],
                    "z": int(r["precursor_charge"]),
                    "rt_min": float(r["consensus_rt_min"]),
                    "rt_mad_min": float(r["rt_mad_min"])})
    return out


def run_dirs(extraction: Path) -> list[Path]:
    d = sorted(p for p in extraction.iterdir()
               if p.is_dir() and (p / "xic_trace.parquet").exists())
    if len(d) != N_RUNS_EXPECTED:
        raise SystemExit(f"error: expected {N_RUNS_EXPECTED} run directories "
                         f"under {extraction}, found {len(d)}. The inventory "
                         f"is pinned; investigate rather than proceeding.")
    return d


def acquired_ranges(prot: str, runs: list[Path], root: Path) -> dict[float, tuple]:
    """precursor m/z -> (lo, hi) MS2 scan range, parsed from filter_string.

    Read from EVERY run and asserted identical, so a mid-series method change
    cannot slip through as a silently averaged range.
    """
    spec = PROTEASE[prot]
    bundles = root / spec["bundles"].name if root != spec["bundles"].parent \
        else spec["bundles"]
    ref: dict[float, tuple] = {}
    energies: set[float] = set()
    for rd in runs:
        m = re.fullmatch(r"xic_(.+)_rep(\d+)", rd.name)
        if not m:
            raise SystemExit(f"error: cannot parse run name {rd.name!r}")
        stem = spec["stem"].format(tp=m.group(1), r=m.group(2))
        sm = bundles / stem / "scan_metadata.parquet"
        if not sm.exists():
            raise SystemExit(f"error: missing bundle metadata {sm}")
        t = pq.read_table(sm, columns=["level", "filter_string"])
        fs = pc.filter(t["filter_string"], pc.equal(t["level"], 2))
        here: dict[float, tuple] = {}
        for s in set(fs.drop_null().to_pylist()):
            g = _FILTER.search(s)
            if g is None:
                continue
            here[round(float(g.group(1)), 3)] = (float(g.group(3)),
                                                 float(g.group(4)))
            energies.add(float(g.group(2)))
        if not ref:
            ref = here
        elif here != ref:
            raise SystemExit(
                f"error: MS2 scan ranges differ between runs ({rd.name}). "
                f"The range gate assumes one method across the series; it is "
                f"not safe to average over a method change.")
    if energies != {INSTRUMENT_NCE}:
        raise SystemExit(f"error: expected a single instrument HCD "
                         f"{INSTRUMENT_NCE:g}, found {sorted(energies)}. "
                         f"A stepped or mixed energy invalidates one scalar "
                         f"NCE for the series.")
    return ref


def observed_spectra(runs: list[Path], entries: list[dict], *,
                     rt_window: float, bg_exclude: float,
                     min_channels: int) -> tuple[dict, dict, list[str]]:
    """(modseq, z) -> {run: {(ion_type, pos): intensity}}, plus channel m/z.

    `rt` in the trace is SECONDS (verified: max 4020 on a 67 min run).
    """
    want = {(e["modseq"], e["z"]): e["rt_min"] for e in entries}
    obs: dict = {k: {} for k in want}
    chan_mz: dict = {}
    notes: list[str] = []
    for rd in runs:
        t = pq.read_table(rd / "xic_trace.parquet",
                          columns=["modified_sequence", "precursor_charge",
                                   "level", "rt", "ion_type", "position",
                                   "intensity", "mz_theoretical"])
        t = t.filter(pc.equal(t["level"], 2))
        d = {c: t.column(c).to_numpy(zero_copy_only=False)
             for c in ("modified_sequence", "precursor_charge", "rt",
                       "ion_type", "position", "intensity", "mz_theoretical")}
        seq = d["modified_sequence"].astype(object)
        rt_min = d["rt"] / 60.0                       # trace rt is SECONDS
        for (ms, z), apex in want.items():
            sel = (seq == ms) & (d["precursor_charge"] == z)
            if not sel.any():
                notes.append(f"{rd.name}: no MS2 rows for {ms} {z}+")
                continue
            it = d["intensity"][sel]
            rtm = rt_min[sel]
            ion = d["ion_type"][sel].astype(np.int64)
            pos = d["position"][sel].astype(np.int64)
            mzt = d["mz_theoretical"][sel]
            inw = np.abs(rtm - apex) <= rt_window
            out = np.abs(rtm - apex) > bg_exclude
            if inw.sum() == 0 or out.sum() == 0:
                notes.append(f"{rd.name}: {ms} {z}+ has no in-window "
                             f"({int(inw.sum())}) or no background "
                             f"({int(out.sum())}) scans")
                continue
            spec: dict[tuple[int, int], float] = {}
            key = ion * 100000 + pos
            for k in np.unique(key):
                km = key == k
                ch = (int(k // 100000), int(k % 100000))
                chan_mz.setdefault((ms, z, *ch), float(mzt[km][0]))
                a = float(np.mean(it[km & inw])) if (km & inw).any() else 0.0
                b = float(np.median(it[km & out])) if (km & out).any() else 0.0
                spec[ch] = max(0.0, a - b)
            if sum(v > 0 for v in spec.values()) < min_channels:
                notes.append(f"{rd.name}: {ms} {z}+ only "
                             f"{sum(v > 0 for v in spec.values())} non-zero "
                             f"channels, skipped")
                continue
            obs[(ms, z)][rd.name] = spec
    return obs, chan_mz, notes


# ------------------------------------------------------------------ predict

def predict_koina(modseqs: list[str], charges: list[int], *, model: str,
                  nce: float, fragmentation: str,
                  server: str | None) -> dict[int, dict]:
    """Raw Koina passthrough. Request columns come from what the server
    declares the model takes -- koinapy silently drops undeclared columns.

    THE ONE PLACE THIS PIPELINE NEEDS CONSTELLATION AT RUN TIME, and it is
    reached only when the prediction cache has to be rebuilt. The repository
    ships `inputs/calibration/prosit_cache_<protease>.parquet`, so every
    other step --
    and every number in the published tables -- runs with neither
    Constellation nor network access.

    Why this is imported rather than vendored, unlike the m/z-axis writer:
    Koina is reached through `koinapy`, a gRPC wrapper that would become a new
    dependency of this repository and pins Python < 3.13, and the annotation
    parser needs Constellation's ion-type and neutral-loss registries to stay
    bit-compatible with the cache. Anyone who needs to regenerate predictions
    is regenerating from raw data, so they already have Constellation
    installed for stages 1-2 (docs/stages_1_2.md). Adding a dependency to
    serve a reader who necessarily has the alternative is the worse trade.
    """
    try:
        from constellation.massspec.library.koina import predict
        from constellation.massspec.library.koina._annotation import (
            parse_koina_annotation,
        )
        from constellation.massspec.library.koina.client import make_client
    except ImportError as exc:
        raise SystemExit(
            f"error: rebuilding the Prosit cache needs the constellation "
            f"library and a reachable Koina server ({exc}).\n"
            f"  This repository ships the prediction cache precisely so "
            f"this step is not needed. Seed the project directory from "
            f"inputs/ as README.md describes -- the cache is then found at "
            f"<out-dir>/prosit_cache_<protease>.parquet and no Koina call "
            f"is made. To rebuild it anyway, install Constellation (see "
            f"docs/stages_1_2.md)."
        ) from exc

    cl = make_client(model, server=server)
    declared = set(cl.model_inputs)
    n = len(modseqs)
    arrays: dict[str, list] = {"peptide_sequences": modseqs,
                               "precursor_charges": charges}
    if "collision_energies" in declared:
        arrays["collision_energies"] = [float(nce)] * n
    else:
        raise SystemExit(f"error: {model} declares no collision-energy input, "
                         f"so an NCE sweep is meaningless against it.")
    if "fragmentation_types" in declared:
        arrays["fragmentation_types"] = [fragmentation] * n
    if "instrument_types" in declared:
        arrays["instrument_types"] = ["LUMOS"] * n

    out = predict(model, arrays, client=cl)
    cols = {c: out.column(c).to_pylist() for c in out.column_names}
    idx = next((c for c in ("row_index", "index") if c in cols), None)
    if idx is None:
        raise SystemExit(f"Koina response carries no index column; "
                         f"got {out.column_names}")
    seq_len = [len(strip_mods(m)) for m in modseqs]
    grouped: dict[int, dict] = {}
    for row in range(out.num_rows):
        i = int(cols[idx][row])
        parsed = parse_koina_annotation(cols["annotation"][row], seq_len[i])
        if parsed is None:
            continue
        ion_type, bond_pos, fz, loss = parsed
        if loss is not None or fz != 1:
            continue                      # fixed set is b/y at 1+ only
        # Plain ints, not IonType enum members -- these become dict keys that
        # must compare equal to the int8 values read back from the trace.
        grouped.setdefault(i, {})[(int(ion_type), int(bond_pos))] = \
            float(cols["intensities"][row])
    return grouped


def strip_mods(modseq: str) -> str:
    out, depth = [], 0
    for ch in modseq:
        if ch == "[":
            depth += 1
        elif ch == "]":
            depth -= 1
        elif depth == 0 and ch.isalpha():
            out.append(ch)
    return "".join(out)


def cached_predictions(keys: list[tuple[str, int]], nces: list[float], *,
                       cache: Path, model: str, fragmentation: str,
                       server: str | None) -> dict:
    """{(modseq, z, nce): {(ion_type, pos): intensity}}, parquet-cached."""
    store: dict = {}
    if cache.exists():
        t = pq.read_table(cache)
        d = t.to_pydict()
        for i in range(t.num_rows):
            k = (d["modified_sequence"][i], d["precursor_charge"][i],
                 d["nce"][i])
            store.setdefault(k, {})[(d["ion_type"][i], d["position"][i])] = \
                d["intensity"][i]
        print(f"  cache: {len(store):,} (peptide, z, nce) entries from "
              f"{cache.name}")

    todo = [(k, n) for n in nces for k in keys if (k[0], k[1], n) not in store]
    by_nce: dict[float, list] = {}
    for k, n in todo:
        by_nce.setdefault(n, []).append(k)
    for n in sorted(by_nce):
        batch = by_nce[n]
        print(f"  Koina: {len(batch)} peptides at NCE {n:g} ...", flush=True)
        got = predict_koina([m for m, _ in batch], [z for _, z in batch],
                            model=model, nce=n, fragmentation=fragmentation,
                            server=server)
        for i, (m, z) in enumerate(batch):
            store[(m, z, n)] = got.get(i, {})

    if todo:
        rows = {"modified_sequence": [], "precursor_charge": [], "nce": [],
                "ion_type": [], "position": [], "intensity": []}
        for (m, z, n), spec in sorted(store.items()):
            for (it, p), v in sorted(spec.items()):
                rows["modified_sequence"].append(m)
                rows["precursor_charge"].append(z)
                rows["nce"].append(float(n))
                rows["ion_type"].append(int(it))
                rows["position"].append(int(p))
                rows["intensity"].append(float(v))
        tab = pa.table(rows).replace_schema_metadata({
            "model": model, "fragmentation": fragmentation,
            "instrument_nce": str(INSTRUMENT_NCE),
            "constellation": json.dumps(constellation_provenance()),
        })
        cache.parent.mkdir(parents=True, exist_ok=True)
        pq.write_table(tab, cache)
        print(f"  cache written: {tab.num_rows:,} rows -> {cache}")
    return store


# ------------------------------------------------------------------- scoring

def cosine(a: np.ndarray, b: np.ndarray) -> float:
    na, nb = float(np.linalg.norm(a)), float(np.linalg.norm(b))
    if na == 0.0 or nb == 0.0:
        return float("nan")
    return float(np.dot(a, b) / (na * nb))


def score(obs: dict, chan_mz: dict, store: dict, ranges: dict,
          entries: list[dict], nces: list[float]) -> tuple[dict, list[dict]]:
    """Per-(entry, nce) median cosine over runs, on the range-gated fixed set."""
    per_entry: dict = {}
    detail: list[dict] = []
    for e in entries:
        ms, z = e["modseq"], e["z"]
        runs = obs.get((ms, z), {})
        if not runs:
            continue
        # Fixed ion set: every b/y 1+ channel the extractor produced for this
        # entry, gated to ITS OWN acquired range.
        chans = sorted({(k[2], k[3]) for k in chan_mz
                        if k[0] == ms and k[1] == z})
        mzs = np.array([chan_mz[(ms, z, *c)] for c in chans])
        lo, hi = ranges[(ms, z)]
        keep = [c for c, mz in zip(chans, mzs) if lo <= mz <= hi]
        dropped = len(chans) - len(keep)
        if len(keep) < 3:
            continue
        ov = {r: np.array([spec.get(c, 0.0) for c in keep])
              for r, spec in runs.items()}
        for n in nces:
            pred = store.get((ms, z, n), {})
            pv = np.array([pred.get(c, 0.0) for c in keep])
            cs = [cosine(ov[r], pv) for r in sorted(ov)]
            cs = [c for c in cs if not np.isnan(c)]
            if not cs:
                continue
            per_entry.setdefault(n, []).append(float(np.median(cs)))
            detail.append({"modified_sequence": ms, "precursor_charge": z,
                           "nce": n, "n_channels_scored": len(keep),
                           "n_channels_out_of_range": dropped,
                           "mz_lo": lo, "mz_hi": hi, "n_runs": len(cs),
                           "cosine_median": float(np.median(cs)),
                           "cosine_min": float(np.min(cs)),
                           "cosine_max": float(np.max(cs))})
    return per_entry, detail


def top6(spec: dict, chan_mz: dict, ms: str, z: int,
         rng: tuple[float, float]) -> tuple:
    lo, hi = rng
    cand = [(v, c) for c, v in spec.items()
            if lo <= chan_mz.get((ms, z, *c), float("nan")) <= hi]
    cand.sort(key=lambda t: (-t[0], t[1]))
    return tuple(sorted(c for _, c in cand[:6]))


# ---------------------------------------------------------------------- main

def write_tsv(path: Path, rows: list[dict], header: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(header)
        for r in rows:
            w.writerow([r.get(h, "") for h in header])


def plot_combined(out_dir: Path, fig_dir: Path) -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    have = {p: out_dir / f"nce_sweep_{p}.tsv" for p in PROTEASE}
    have = {p: f for p, f in have.items() if f.exists()}
    if not have:
        raise SystemExit("error: no nce_sweep_*.tsv yet; run the sweep first.")
    fig, ax = plt.subplots(figsize=(8.0, 5.4))
    fig.patch.set_facecolor("white")
    ax.set_facecolor("white")
    for prot, f in have.items():
        rows = [r for r in csv.DictReader(
            [ln for ln in f.read_text().splitlines()
             if not ln.startswith("#")], delimiter="\t")]
        x = np.array([float(r["nce"]) for r in rows])
        y = np.array([float(r["cosine_median"]) for r in rows])
        q1 = np.array([float(r["cosine_q1"]) for r in rows])
        q3 = np.array([float(r["cosine_q3"]) for r in rows])
        c = COLOUR[prot]
        ax.fill_between(x, q1, q3, color=c, alpha=0.16, linewidth=0)
        ax.plot(x, y, color=c, lw=2.6, label=f"{prot} (n={rows[0]['n_entries']})")
        b = x[int(np.argmax(y))]
        ax.plot([b], [y.max()], "o", color=c, ms=10, zorder=5)
        ax.annotate(f"{b:g}", (b, y.max()), textcoords="offset points",
                    xytext=(0, 12), ha="center", fontsize=14, color=c)
    ax.axvline(INHERITED_NCE, color="#888888", ls="--", lw=1.6)
    ax.annotate("inherited 27", (INHERITED_NCE, ax.get_ylim()[0]),
                textcoords="offset points", xytext=(6, 10), fontsize=12,
                color="#555555")
    ax.set_xlabel("Prosit collision energy (model NCE)", fontsize=16)
    ax.set_ylabel("median cosine vs observed", fontsize=16)
    ax.tick_params(labelsize=13)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    ax.grid(False)
    ax.legend(fontsize=13, frameon=False)
    fig.tight_layout()
    fig_dir.mkdir(parents=True, exist_ok=True)
    out = fig_dir / "nce_sweep.png"
    fig.savefig(out, dpi=200, facecolor="white")
    print(f"figure -> {out}")


def main(argv: list[str] | None = None) -> int:
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--protease", choices=sorted(PROTEASE))
    p.add_argument("--root", default=None,
                   help="relocate the bundle root (for synthetic data)")
    p.add_argument("--extraction", default=None,
                   help="default <project>/extraction_cal/<protease>")
    p.add_argument("--confident", default=None,
                   help="default <project>/calibration/confident_set_<prot>.tsv")
    p.add_argument("--out-dir", default=None,
                   help="default <project>/calibration")
    p.add_argument("--fig-dir", default=None, help="default <project>/figures")
    p.add_argument("--model", default="Prosit_2025_intensity_40PTM")
    p.add_argument("--fragmentation", default="HCD")
    p.add_argument("--koina-url", default=None)
    p.add_argument("--nce-lo", type=float, default=15.0)
    p.add_argument("--nce-hi", type=float, default=45.0)
    p.add_argument("--nce-step", type=float, default=1.0)
    p.add_argument("--rt-window", type=float, default=0.4,
                   help="minutes either side of the consensus apex")
    p.add_argument("--bg-exclude", type=float, default=1.0,
                   help="minutes; background taken strictly outside this")
    p.add_argument("--min-channels", type=int, default=4,
                   help="non-zero observed channels required to score a run")
    p.add_argument("--plot-only", action="store_true")
    a = p.parse_args(argv)

    out_dir = Path(a.out_dir) if a.out_dir else PROJECT / "calibration"
    fig_dir = Path(a.fig_dir) if a.fig_dir else PROJECT / "figures"

    if a.plot_only:
        plot_combined(out_dir, fig_dir)
        return 0
    if not a.protease:
        p.error("--protease is required unless --plot-only")
    prot = a.protease

    extraction = Path(a.extraction) if a.extraction else \
        PROJECT / "extraction_cal" / prot
    confident = Path(a.confident) if a.confident else \
        out_dir / f"confident_set_{prot}.tsv"
    for pth, what in ((extraction, "calibrated extraction"),
                      (confident, "confident set")):
        if not pth.exists():
            print(f"error: {what} not found: {pth}\n"
                  f"  See docs/stages_1_2.md for how it is produced.",
                  file=sys.stderr)
            return 1

    root = Path(a.root) if a.root else PROTEASE[prot]["bundles"].parent
    nces = [float(x) for x in
            np.arange(a.nce_lo, a.nce_hi + a.nce_step / 2, a.nce_step)]

    print(f"=== NCE sweep: {prot} (instrument HCD {INSTRUMENT_NCE:g})")
    entries = read_confident(confident)
    print(f"  confident entries: {len(entries)}")
    modified = [e for e in entries
                if "UNIMOD:21" in e["modseq"] or "UNIMOD:4" in e["modseq"]]
    print(f"  of which modified: {len(modified)}  "
          f"(0 expected -- the fit is unmodified-only by construction)")

    runs = run_dirs(extraction)
    rng_by_mz = acquired_ranges(prot, runs, root)
    print(f"  MS2 scan ranges parsed: "
          f"{sorted(set(rng_by_mz.values()))} over {len(rng_by_mz)} precursors")

    obs, chan_mz, notes = observed_spectra(
        runs, entries, rt_window=a.rt_window, bg_exclude=a.bg_exclude,
        min_channels=a.min_channels)

    # entry -> acquired range, matched on the precursor m/z the extractor used
    ms1 = {}
    t0 = pq.read_table(runs[0] / "xic_trace.parquet",
                       columns=["modified_sequence", "precursor_charge",
                                "level", "isotope", "mz_theoretical"])
    t0 = t0.filter(pc.and_(pc.equal(t0["level"], 1), pc.equal(t0["isotope"], 0)))
    d0 = t0.to_pydict()
    for i in range(t0.num_rows):
        ms1[(d0["modified_sequence"][i], d0["precursor_charge"][i])] = \
            d0["mz_theoretical"][i]
    ranges = {}
    for e in entries:
        k = (e["modseq"], e["z"])
        mz = ms1.get(k)
        if mz is None:
            raise SystemExit(f"error: no MS1 row for {k}; cannot place it in "
                             f"an acquired range.")
        hit = [v for c, v in rng_by_mz.items() if abs(c - mz) < 0.05]
        if len(hit) != 1:
            raise SystemExit(f"error: {k} at {mz:.4f} matched {len(hit)} "
                             f"isolation centres; range gate is ambiguous.")
        ranges[k] = hit[0]

    store = cached_predictions([(e["modseq"], e["z"]) for e in entries], nces,
                               cache=out_dir / f"prosit_cache_{prot}.parquet",
                               model=a.model, fragmentation=a.fragmentation,
                               server=a.koina_url)
    per_entry, detail = score(obs, chan_mz, store, ranges, entries, nces)
    if not per_entry:
        print("error: nothing scored.", file=sys.stderr)
        for n in notes[:20]:
            print("  note:", n, file=sys.stderr)
        return 1

    grid = sorted(per_entry)
    med = np.array([float(np.median(per_entry[n])) for n in grid])
    best = grid[int(np.argmax(med))]
    best_cos = float(med.max())
    edge = best in (grid[0], grid[-1])

    sweep_rows = []
    for n, m in zip(grid, med):
        v = np.array(per_entry[n])
        sweep_rows.append({"nce": f"{n:g}", "n_entries": len(v),
                           "cosine_median": f"{m:.4f}",
                           "cosine_q1": f"{np.percentile(v, 25):.4f}",
                           "cosine_q3": f"{np.percentile(v, 75):.4f}",
                           "cosine_min": f"{v.min():.4f}",
                           "cosine_max": f"{v.max():.4f}"})
    write_tsv(out_dir / f"nce_sweep_{prot}.tsv", sweep_rows,
              ["nce", "n_entries", "cosine_median", "cosine_q1", "cosine_q3",
               "cosine_min", "cosine_max"])
    write_tsv(out_dir / f"nce_detail_{prot}.tsv", detail,
              ["modified_sequence", "precursor_charge", "nce",
               "n_channels_scored", "n_channels_out_of_range", "mz_lo",
               "mz_hi", "n_runs", "cosine_median", "cosine_min", "cosine_max"])

    def at(n: float) -> float:
        return float(med[grid.index(n)]) if n in grid else float("nan")

    print(f"\n  best Prosit NCE = {best:g}   median cosine {best_cos:.4f}")
    print(f"  offset from instrument {INSTRUMENT_NCE:g}: "
          f"{best - INSTRUMENT_NCE:+g}")
    print(f"  cosine at best-2 / best / best+2: "
          f"{at(best - 2):.4f} / {best_cos:.4f} / {at(best + 2):.4f}")
    print(f"  cosine at the inherited {INHERITED_NCE:g}: "
          f"{at(INHERITED_NCE):.4f}  "
          f"(delta {best_cos - at(INHERITED_NCE):+.4f})")
    if edge:
        print("  WARNING: the optimum sits at an edge of the swept grid -- "
              "widen --nce-lo/--nce-hi before trusting it.")

    write_tsv(out_dir / f"nce_offset_{prot}.tsv", [{
        "protease": prot, "instrument_nce": f"{INSTRUMENT_NCE:g}",
        "best_prosit_nce": f"{best:g}",
        "offset": f"{best - INSTRUMENT_NCE:+g}",
        "median_cosine": f"{best_cos:.4f}",
        "cosine_at_best_minus_2": f"{at(best - 2):.4f}",
        "cosine_at_best_plus_2": f"{at(best + 2):.4f}",
        "inherited_nce": f"{INHERITED_NCE:g}",
        "cosine_at_inherited": f"{at(INHERITED_NCE):.4f}",
        "n_entries": len(per_entry[best]),
        "optimum_at_grid_edge": "yes" if edge else "no",
        "model": a.model, "fragmentation": a.fragmentation,
        "rt_window_min": f"{a.rt_window:g}",
        "bg_exclude_min": f"{a.bg_exclude:g}",
    }], ["protease", "instrument_nce", "best_prosit_nce", "offset",
         "median_cosine", "cosine_at_best_minus_2", "cosine_at_best_plus_2",
         "inherited_nce", "cosine_at_inherited", "n_entries",
         "optimum_at_grid_edge", "model", "fragmentation", "rt_window_min",
         "bg_exclude_min"])

    # ---- did it change a decision? top-6 ion set at `best` vs inherited ----
    all_keys = sorted({(d0["modified_sequence"][i], d0["precursor_charge"][i])
                       for i in range(t0.num_rows)})
    all_mz = {k: ms1[k] for k in all_keys}
    all_rng = {}
    for k, mz in all_mz.items():
        hit = [v for c, v in rng_by_mz.items() if abs(c - mz) < 0.05]
        all_rng[k] = hit[0] if len(hit) == 1 else (200.0, 1500.0)
    all_chan_mz = {}
    tt = pq.read_table(runs[0] / "xic_trace.parquet",
                       columns=["modified_sequence", "precursor_charge",
                                "level", "ion_type", "position",
                                "mz_theoretical"])
    tt = tt.filter(pc.equal(tt["level"], 2))
    dd = tt.to_pydict()
    for i in range(tt.num_rows):
        all_chan_mz[(dd["modified_sequence"][i], dd["precursor_charge"][i],
                     dd["ion_type"][i], dd["position"][i])] = \
            dd["mz_theoretical"][i]
    store2 = cached_predictions(all_keys, [best, INHERITED_NCE],
                                cache=out_dir / f"prosit_cache_{prot}.parquet",
                                model=a.model, fragmentation=a.fragmentation,
                                server=a.koina_url)
    sens, n_diff = [], 0
    for k in all_keys:
        ms, z = k
        sa = top6(store2.get((ms, z, best), {}), all_chan_mz, ms, z, all_rng[k])
        sb = top6(store2.get((ms, z, INHERITED_NCE), {}), all_chan_mz, ms, z,
                  all_rng[k])
        same = sa == sb
        n_diff += 0 if same else 1
        lab = lambda s: ",".join(f"{IONS.get(i, i)}{p}" for i, p in s)
        sens.append({"modified_sequence": ms, "precursor_charge": z,
                     "mz_lo": all_rng[k][0], "mz_hi": all_rng[k][1],
                     f"top6_at_{best:g}": lab(sa),
                     f"top6_at_{INHERITED_NCE:g}": lab(sb),
                     "identical": "yes" if same else "no",
                     "n_shared": len(set(sa) & set(sb))})
    write_tsv(out_dir / f"top6_sensitivity_{prot}.tsv", sens,
              ["modified_sequence", "precursor_charge", "mz_lo", "mz_hi",
               f"top6_at_{best:g}", f"top6_at_{INHERITED_NCE:g}",
               "identical", "n_shared"])
    print(f"\n  top-6 ion set: {n_diff} of {len(all_keys)} targets differ "
          f"between NCE {best:g} and the inherited {INHERITED_NCE:g}")

    if prot == "AspN":
        in_fit = {(e["modseq"], e["z"]) for e in entries}
        if not any(m.startswith("DPHTY") for m, _ in in_fit):
            print("  NOTE: DPHTYE is NOT in the fit (CALIBRATION_EXCLUDE), so "
                  "the chosen NCE is extrapolated onto the Y602 peptide -- "
                  "the only entry on the 140-850 range.")

    if notes:
        print(f"\n  {len(notes)} per-(run, entry) notes; first 10:")
        for n in notes[:10]:
            print("   ", n)

    (out_dir / f"nce_parameters_{prot}.json").write_text(json.dumps({
        "protease": prot, "argv": sys.argv,
        "instrument_nce": INSTRUMENT_NCE, "inherited_nce": INHERITED_NCE,
        "best_prosit_nce": best, "median_cosine": best_cos,
        "nce_grid": [a.nce_lo, a.nce_hi, a.nce_step],
        "model": a.model, "fragmentation": a.fragmentation,
        "rt_window_min": a.rt_window, "bg_exclude_min": a.bg_exclude,
        "min_channels": a.min_channels,
        "n_confident_entries": len(entries),
        "n_modified_in_fit": len(modified),
        "scan_ranges": sorted(set(rng_by_mz.values())),
        "top6_differ_vs_inherited": n_diff, "n_targets": len(all_keys),
        "optimum_at_grid_edge": edge,
        "cross_check_24_30_36": "deliberately not run -- the 261124 multi-HCD "
                                "runs are not production and are not extracted "
                                "into this analysis (user instruction 3 Dec 2026)",
        "constellation": constellation_provenance(),
    }, indent=2) + "\n")
    print(f"\n  wrote nce_offset_{prot}.tsv, nce_sweep_{prot}.tsv, "
          f"nce_detail_{prot}.tsv, top6_sensitivity_{prot}.tsv, "
          f"nce_parameters_{prot}.json")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
