#!/usr/bin/env python3
"""Is each target actually there, and where? -- 261202 EphA3 time courses.

THE QUESTION
------------
For every entry in both isolation lists, in every run: find the best candidate
feature, then judge it. Produces a provisional identification tier and -- the
real deliverable -- `anchors_proposed_<prot>.tsv`, the RT proposal that the
curation gate then overrides for the peptides of interest.

This script DECIDES NOTHING FINAL. Its RTs are proposals. The peptides of
interest get hand-pinned afterwards precisely because an automated apex search
is known to wander onto interferents here: unmodified DPHTYE has been assigned
in turn to 9.7, 11.5, 13.4 and 45.05 min across this project's history.

CO-ELUTION FIRST, THEN JUDGE THE SPECTRUM
-----------------------------------------
The peak is located by **co-elution of the quant channels**, and only then is
its spectrum scored. The reverse order -- score every scan and take the best
cosine -- has already failed on this data: a one-ion feature scoring cosine
0.947 outranked real peaks.

The engine (`rolling_median_corr` / `consensus` / `features` /
`coelution_bounds`) is **duplicated from the co-elution engine of the
companion DIA analysis**, under the one-file rule. One adaptation:
that script builds XICs from raw peaks, whereas here the calibrated extraction
already provides per-channel traces, so `build_xic` is not needed.

Two properties of that engine carry over and matter:

  * **Co-elution is evaluated only at peaks in the consensus trace, never free
    across the gradient.** Free-running, the boxcar median saturates: measured
    on 20 accepted precursors and 117 BSA pY false positives, max co-elution
    anywhere was ~0.99 for BOTH groups at every window from 10-60 s, because a
    short window on a monotonic rise correlates near-perfectly. Evaluated at
    consensus peaks the same measure separates them (0.987 vs 0.876), and a
    0.90 cut keeps 19/20 accepted while removing 74 of 117 false positives.
  * **The consensus trace is the median of SELF-NORMALISED channels**, so every
    fragment gets one vote on where the peak is. Without that a single dominant
    interferent defines the peak position for the whole ladder.

THE CORRELATION WINDOW, AND WHY IT IS NOT TUNED
-----------------------------------------------
Chromatography here is narrow: ~5.7 s FWHM at a ~1.6 s MS2 interval per target
(measured), so only ~3-4 scans span the FWHM and a correlation window much
wider than the peak dilutes r with flanking baseline.

Measured 3 Dec 2026 on one AspN run, window 8 / 10 / 14 / 20 s at threshold
0.90 -- the sound entries are **insensitive**, finding the same apex at every
setting, and it matches their prediction-free consensus RT:

    DMGYVHR    2+   15.97 at all four widths   (consensus 15.91)
    DETYVPKAF  1+   38.65 at all four widths   (consensus 39.08)
    DFGLSRVLE  2+   50.27 at all four widths   (consensus 50.38)

`DPHTYE` 2+ is the opposite: it returns a *different* apex at nearly every
setting -- 11.67, 12.05, 13.54, 16.79, 37.24 across the window/threshold grid.
Its own documented history is the same (9.7, 11.5, 13.4, 45.05 min across this
project), and the hand-resolved answer is ~11.5 min.

**The window is therefore left at its chromatographically justified default and
NOT tuned.** Tuning a global parameter until one peptide returns the answer
already believed is how the earlier retractions happened; and since the sound
entries are insensitive, no setting is better evidenced than another. The
correct response to DPHTYE is the curation gate, not a parameter.

Worth recording: the 13.59 min DPHTYE feature -- the one that captured
prediction-free pass 1 -- **co-elutes at only 0.43-0.66** and is rejected by the
0.90 threshold. Co-elution independently declines the feature the envelope
metric separately diagnosed as an interferent.

THE METRIC PANEL -- reported and gated SEPARATELY, never composited
-------------------------------------------------------------------
A weighted composite is what let a cosine-0.947 one-ion feature outrank a real
peak. Every criterion stands alone and `failing_criteria` names the ones that
failed, so a rejection is always attributable.

  n_channels_over_bg  channels whose in-window apex exceeds `--over-bg` x that
                      channel's own run-median.          gate >= 4
  cosine              against Prosit at the DERIVED NCE (read from
                      nce_offset_<prot>.tsv, never retyped).
                                                         gate >= 0.70
  cosine_ceiling      the largest cosine a PURE SINGLE-CHANNEL spectrum can
                      score against this target's own prediction. Closed form:
                      max_i(p_i) / ||p||. A cosine threshold is meaningless
                      until it beats this -- measured elsewhere, a lone channel
                      scores 0.975 against a y1-dominated DPHTYE reference.
                                                         gate cosine > ceiling
  apex_spread_s       max - min apex RT across the channels over background.
                      Genuine loci measured 1.6-8.0 s; decoys 6.4-54.4 s, and
                      correlation alone passed those decoys.
                                                         gate <= 12 s
  frag_mass_dev_da    median CALIBRATED fragment mass deviation in-window.
                                                         gate |dev| <= 0.06
  prec_envelope_m0    observed M+0 share of M..M+2 on the co-eluting portion.
                      Reported, not gated -- see below.
  snr_run             in-window apex of the summed trace / its run-median.
                                                         gate >= 5

`frag_mass_dev_da` is **not** tautological here even though the extraction
window is +/-0.15 Da. Calibration centred the real 1+ population on zero
(measured: median within 0.02 Da of zero in all 36 runs, MAD 0.031-0.054), so
0.06 is about 2 MAD for a real peptide while the window still has room out to
0.15 for something that is not. Before calibration this gate would have been
worthless; after it, it is the cleanest single discriminator available.

`prec_envelope_m0` is **reported, not gated**. It is the metric that exposed
the 13.4 min DPHTYE interferent (M+0 was 0.00-0.05 in all 18 runs), but it is
measured on the co-eluting portion rather than the window maximum -- a
displaced M+2 spike 0.2 min away dominates the window-max version, which is
exactly the error that misled an earlier pass. Many entries here are too dim
for a reliable MS1 envelope, so it informs curation rather than gating.

TIERS ARE PROVISIONAL
---------------------
  tier 1  every gate passes in >= `--min-runs` runs
  tier 2  exactly one gate fails
  tier 3  two gates fail
  tier 4  three or more fail, or no feature found at all

Tier is a sorting aid for the vetting panels, not a verdict.

Self-contained single file.

Usage
-----
    python pipeline/04_score_targets.py --protease trypsin
    python pipeline/04_score_targets.py --protease AspN
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import os
import re
import subprocess
import sys
import warnings
from pathlib import Path

import numpy as np
import pyarrow.compute as pc
import pyarrow.parquet as pq

#: Project directory holding this pipeline's inputs and outputs. Override with
#: --project or the EPHA3_PROJECT environment variable. Defaults to
#: <repo>/outputs/, anchored to this file rather than the working directory, so
#: the location does not depend on where the script is invoked from.
REPO = Path(__file__).resolve().parent.parent
PROJECT = Path(os.environ.get("EPHA3_PROJECT") or REPO / "outputs")

PROTEASE = {
    "trypsin": {
        "bundles": Path(os.environ.get("EPHA3_BUNDLES_TRYPSIN")
                        or PROJECT / "bundles" / "trypsin"),
        "stem": "261119_EphA3_trypsin_{tp}_rep{r}_targeted_0_2uL",
    },
    "AspN": {
        "bundles": Path(os.environ.get("EPHA3_BUNDLES_ASPN")
                        or PROJECT / "bundles" / "AspN"),
        "stem": "261125_EphA3_AspN_{tp}_rep{r}_targeted_1uL",
    },
}

#: Flagged in every output so curation cannot lose them among 54 rows. These
#: are the forms the experiment exists to measure; their RTs are hand-pinned
#: downstream regardless of what this script proposes.
OF_INTEREST = {
    "AspN": [("DPHTYE", 2), ("DPHTY[UNIMOD:21]E", 2), ("DPHTY[UNIMOD:21]E", 1)],
    "trypsin": [],          # every UNIMOD:21 form, resolved dynamically
}

N_RUNS_EXPECTED = 18
IONS = {1: "b", 4: "y"}
MIN_PAIRS = 6              # fewer fragment pairs than this and the median is noise
PEAK_MIN_MAD = 5.0         # consensus peak must stand this many MAD above median
BOUND_FRAC = 0.8           # co-elution bound: walk while coel >= frac * apex
MAX_FEATURES = 8

_FILTER = re.compile(r"ms2 ([\d.]+)@hcd([\d.]+) \[([\d.]+)-([\d.]+)\]")


def constellation_provenance() -> dict:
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
        out["tree_clean"] = git("status", "--porcelain") == ""
    except Exception as exc:                        # noqa: BLE001
        out["error"] = f"{type(exc).__name__}: {exc}"
    return out


# --------------------------------------------------- engine (co-elution)

def rolling_median_corr(X: np.ndarray, w: int) -> np.ndarray:
    """Median all-by-all Pearson r in every window of `w` consecutive scans.

    Aligned to window CENTRES, NaN where undefined. From prefix sums: each
    pair's windowed r needs only rolling sums of x, y, xy, x^2, y^2.

    DUPLICATED deliberately, to keep this file self-contained.
    """
    n_f, n_s = X.shape
    if n_s < w or n_f < 2:
        return np.full(n_s, np.nan)
    c = np.concatenate([np.zeros((n_f, 1)), np.cumsum(X, axis=1)], axis=1)
    c2 = np.concatenate([np.zeros((n_f, 1)), np.cumsum(X ** 2, axis=1)], axis=1)
    n_win = n_s - w + 1
    sx = c[:, w:] - c[:, :-w]
    sxx = c2[:, w:] - c2[:, :-w]
    var = w * sxx - sx ** 2
    iu = np.triu_indices(n_f, 1)
    rs = np.empty((len(iu[0]), n_win))
    for k, (i, j) in enumerate(zip(*iu)):
        p = np.concatenate([[0.0], np.cumsum(X[i] * X[j])])
        sxy = p[w:] - p[:-w]
        den = np.sqrt(np.clip(var[i] * var[j], 0, None))
        with np.errstate(invalid="ignore", divide="ignore"):
            rs[k] = np.where(den > 0, (w * sxy - sx[i] * sx[j]) / den, np.nan)
    with np.errstate(invalid="ignore"), \
            warnings.catch_warnings():
        # Expected: a channel flat at zero across a window has zero
        # variance, so every pair involving it is NaN there.
        warnings.simplefilter("ignore", RuntimeWarning)
        med = np.nanmedian(rs, axis=0)
    med[np.sum(~np.isnan(rs), axis=0) < MIN_PAIRS] = np.nan
    out = np.full(n_s, np.nan)
    out[w // 2: w // 2 + n_win] = med
    return out


def consensus(X: np.ndarray) -> np.ndarray:
    """Median of the self-normalised channels -- one vote each on peak position.

    Used ONLY to locate candidate peaks, never to compute co-elution (which
    runs on raw intensities). DUPLICATED to keep this file self-contained.
    """
    mx = X.max(axis=1, keepdims=True)
    mx = np.where(mx <= 0, 1.0, mx)
    return np.median(X / mx, axis=0)


def features(coel, cons, rt_min, thresh, min_sep_min=0.25, cap=MAX_FEATURES):
    """Co-elution maxima anchored to real peaks in the consensus trace.

    Anchoring is what makes `thresh` mean anything -- see the module docstring
    for the measurement. DUPLICATED to keep this file self-contained.
    """
    med = float(np.median(cons))
    mad = float(np.median(np.abs(cons - med))) + 1e-12
    cand = [i for i in range(1, len(cons) - 1)
            if cons[i] >= cons[i - 1] and cons[i] >= cons[i + 1]
            and (cons[i] - med) / mad >= PEAK_MIN_MAD
            and np.isfinite(coel[i]) and coel[i] >= thresh]
    out, taken = [], []
    for k in sorted(cand, key=lambda i: -coel[i]):
        if all(abs(rt_min[k] - rt_min[t]) >= min_sep_min for t in taken):
            out.append(int(k))
            taken.append(k)
            if len(out) >= cap:
                break
    return sorted(out, key=lambda k: rt_min[k])


def coelution_bounds(coel, k, frac=BOUND_FRAC):
    """Peak ends where the fragments stop behaving like one molecule.

    Unlike an intensity walk this cannot run away, because co-elution is
    bounded and scale-free. DUPLICATED to keep this file self-contained.
    """
    floor = coel[k] * frac
    lo = k
    while lo > 0 and np.isfinite(coel[lo - 1]) and coel[lo - 1] >= floor:
        lo -= 1
    hi = k
    while (hi < len(coel) - 1 and np.isfinite(coel[hi + 1])
           and coel[hi + 1] >= floor):
        hi += 1
    return lo, hi


# ------------------------------------------------------------------- inputs

def read_nce(path: Path) -> float:
    if not path.exists():
        raise SystemExit(f"error: {path} not found -- run 03_nce_sweep.py "
                         f"first. The NCE is never retyped.")
    rows = [r for r in csv.DictReader(
        [l for l in path.read_text().splitlines() if not l.startswith("#")],
        delimiter="\t")]
    return float(rows[0]["best_prosit_nce"])


def read_predictions(cache: Path, nce: float) -> dict:
    if not cache.exists():
        raise SystemExit(f"error: {cache} not found -- run 03_nce_sweep.py.")
    t = pq.read_table(cache).to_pydict()
    pred: dict = {}
    for i in range(len(t["nce"])):
        if t["nce"][i] != nce:
            continue
        pred.setdefault((t["modified_sequence"][i], t["precursor_charge"][i]),
                        {})[(int(t["ion_type"][i]), int(t["position"][i]))] = \
            float(t["intensity"][i])
    if not pred:
        raise SystemExit(f"error: cache holds no predictions at NCE {nce:g}.")
    return pred


def run_dirs(extraction: Path) -> list[Path]:
    d = sorted(p for p in extraction.iterdir()
               if p.is_dir() and (p / "xic_trace.parquet").exists())
    if len(d) != N_RUNS_EXPECTED:
        raise SystemExit(f"error: expected {N_RUNS_EXPECTED} runs under "
                         f"{extraction}, found {len(d)}.")
    return d


def acquired_ranges(prot: str, runs: list[Path]) -> dict:
    """precursor m/z -> (lo, hi), parsed from filter_string; asserted stable."""
    spec = PROTEASE[prot]
    ref: dict = {}
    for rd in runs:
        m = re.fullmatch(r"xic_(.+)_rep(\d+)", rd.name)
        sm = spec["bundles"] / spec["stem"].format(tp=m.group(1),
                                                   r=m.group(2)) \
            / "scan_metadata.parquet"
        t = pq.read_table(sm, columns=["level", "filter_string"])
        fs = pc.filter(t["filter_string"], pc.equal(t["level"], 2))
        here = {}
        for s in set(fs.drop_null().to_pylist()):
            g = _FILTER.search(s)
            if g:
                here[round(float(g.group(1)), 3)] = (float(g.group(3)),
                                                     float(g.group(4)))
        if not ref:
            ref = here
        elif here != ref:
            raise SystemExit(f"error: MS2 scan ranges differ at {rd.name}; the "
                             f"range gate assumes one method per series.")
    return ref


# ------------------------------------------------------------------ scoring

def cosine(a: np.ndarray, b: np.ndarray) -> float:
    na, nb = float(np.linalg.norm(a)), float(np.linalg.norm(b))
    if na == 0.0 or nb == 0.0:
        return float("nan")
    return float(np.dot(a, b) / (na * nb))


def score_run(rd: Path, pred: dict, ranges: dict, prec_mz: dict, a) -> list[dict]:
    """Every (entry, feature) in one run, with the full metric panel."""
    t = pq.read_table(rd / "xic_trace.parquet",
                      columns=["modified_sequence", "precursor_charge", "level",
                               "scan", "rt", "isotope", "ion_type", "position",
                               "intensity", "mz_theoretical", "mz_error_da"])
    d = {c: t.column(c).to_numpy(zero_copy_only=False) for c in t.column_names}
    seq = d["modified_sequence"].astype(object)
    lvl = d["level"]
    rows: list[dict] = []
    keys = sorted({(seq[i], int(d["precursor_charge"][i]))
                   for i in range(len(seq))})
    for ms, z in keys:
        ent = (seq == ms) & (d["precursor_charge"] == z)
        ms2 = ent & (lvl == 2)
        ms1 = ent & (lvl == 1)
        if not ms2.any():
            continue
        lo, hi = ranges.get((ms, z), (200.0, 1500.0))
        # ---- pivot the MS2 channels onto the scan grid
        scans = d["scan"][ms2]
        uscan, inv = np.unique(scans, return_inverse=True)
        rt_s = np.zeros(len(uscan))
        rt_s[inv] = d["rt"][ms2]
        rt_min = rt_s / 60.0                       # trace rt is SECONDS
        ion = d["ion_type"][ms2].astype(int)
        pos = d["position"][ms2].astype(int)
        inten = d["intensity"][ms2]
        merr = d["mz_error_da"][ms2]
        mzt = d["mz_theoretical"][ms2]
        chan_key = ion * 100000 + pos
        # quant ion set: top-N predicted, gated to this entry's own range
        p = pred.get((ms, z), {})
        inrange = {}
        for k in np.unique(chan_key):
            km = chan_key == k
            mz = float(mzt[km][0])
            if lo <= mz <= hi:
                inrange[(int(k // 100000), int(k % 100000))] = mz
        cand = sorted(((p.get(c, 0.0), c) for c in inrange),
                      key=lambda x: (-x[0], x[1]))
        quant = [c for v, c in cand[:a.n_ions] if v > 0]
        base = {"run": rd.name, "modified_sequence": ms, "precursor_charge": z,
                "mz_lo": lo, "mz_hi": hi, "n_in_range": len(inrange),
                "n_quant_ions": len(quant),
                "quant_ions": ",".join(f"{IONS.get(i, i)}{q}" for i, q in quant)}
        if len(quant) < 2:
            rows.append({**base, "feature": 0, "status": "no_predicted_ions",
                         "failing_criteria": "no_quant_ion_set"})
            continue
        X = np.zeros((len(quant), len(uscan)))
        E: list[np.ndarray] = []
        for j, c in enumerate(quant):
            km = chan_key == (c[0] * 100000 + c[1])
            X[j, inv[km]] = inten[km]
            E.append(merr[km])
        pvec = np.array([p.get(c, 0.0) for c in quant])
        ceiling = float(pvec.max() / np.linalg.norm(pvec))
        # ---- co-elution-first feature finding
        dt_s = float(np.median(np.diff(rt_s))) if len(rt_s) > 1 else 1.0
        nw = max(int(round(a.coelution_window_s / max(dt_s, 1e-6))), 5)
        coel = rolling_median_corr(X, nw)
        cons = consensus(X)
        feats = features(coel, cons, rt_min, a.coelution_threshold,
                         min_sep_min=a.min_separation_min)
        if not feats:
            rows.append({**base, "feature": 0, "status": "no_feature",
                         "cosine_ceiling": f"{ceiling:.4f}",
                         "scan_interval_s": f"{dt_s:.2f}",
                         "coelution_window_scans": nw,
                         "failing_criteria": "no_coeluting_feature"})
            continue
        summed = X.sum(axis=0)
        run_med_sum = float(np.median(summed))
        ch_med = np.median(X, axis=1)
        for fi, k in enumerate(feats, 1):
            klo, khi = coelution_bounds(coel, k)
            inw = np.zeros(len(uscan), bool)
            inw[klo:khi + 1] = True
            out = np.abs(rt_min - rt_min[k]) > a.bg_exclude_min
            if out.sum() < 10:
                out = ~inw
            obs = np.array([max(0.0, float(X[j, inw].mean())
                                - float(np.median(X[j, out])))
                            for j in range(len(quant))])
            over = [j for j in range(len(quant))
                    if X[j, inw].max() > a.over_bg * max(ch_med[j], 1.0)]
            apexes = [rt_s[klo + int(np.argmax(X[j, inw]))] for j in over]
            spread = float(max(apexes) - min(apexes)) if len(apexes) > 1 else 0.0
            cos = cosine(obs, pvec)
            devs = np.concatenate([e for e in
                                   (E[j][np.isfinite(E[j])] for j in over)
                                   if e.size]) if over else np.array([])
            dev = float(np.median(devs)) if devs.size else float("nan")
            snr = (float(summed[inw].max()) / run_med_sum
                   if run_med_sum > 0 else float("inf"))
            # MS1 envelope on the co-eluting portion only
            m0 = float("nan")
            if ms1.any():
                r1 = d["rt"][ms1] / 60.0
                sel1 = (r1 >= rt_min[klo]) & (r1 <= rt_min[khi])
                iso1 = d["isotope"][ms1][sel1]
                in1 = d["intensity"][ms1][sel1]
                tot = {iso: float(in1[iso1 == iso].sum()) for iso in (0, 1, 2)}
                s = sum(tot.values())
                if s > 0:
                    m0 = tot[0] / s
            fail = []
            if len(over) < a.min_channels:
                fail.append(f"n_channels_over_bg={len(over)}")
            if not (cos >= a.min_cosine):
                fail.append(f"cosine={cos:.3f}")
            if not (cos > ceiling):
                fail.append(f"cosine_not_above_ceiling({cos:.3f}<={ceiling:.3f})")
            if spread > a.max_apex_spread_s:
                fail.append(f"apex_spread_s={spread:.1f}")
            if not (abs(dev) <= a.max_mass_dev):
                fail.append(f"frag_mass_dev_da={dev:.3f}")
            if not (snr >= a.min_snr):
                fail.append(f"snr_run={snr:.1f}")
            rows.append({**base, "feature": fi, "status": "scored",
                         "apex_rt_min": f"{rt_min[k]:.4f}",
                         "rt_lo_min": f"{rt_min[klo]:.4f}",
                         "rt_hi_min": f"{rt_min[khi]:.4f}",
                         "coelution": f"{coel[k]:.4f}",
                         "n_channels_over_bg": len(over),
                         "cosine": f"{cos:.4f}",
                         "cosine_ceiling": f"{ceiling:.4f}",
                         "cosine_margin": f"{cos - ceiling:+.4f}",
                         "apex_spread_s": f"{spread:.2f}",
                         "frag_mass_dev_da": f"{dev:.4f}",
                         "prec_envelope_m0": ("" if np.isnan(m0)
                                              else f"{m0:.3f}"),
                         "snr_run": f"{snr:.2f}",
                         "scan_interval_s": f"{dt_s:.2f}",
                         "coelution_window_scans": nw,
                         "n_gates_failed": len(fail),
                         "failing_criteria": ";".join(fail)})
    return rows


# ---------------------------------------------------------------------- out

def write_tsv(path: Path, rows: list[dict], header: list[str],
              comment: str | None = None) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as fh:
        if comment:
            fh.write(f"# {comment}\n")
        w = csv.writer(fh, delimiter="\t")
        w.writerow(header)
        for r in rows:
            w.writerow([r.get(h, "") for h in header])


def main(argv: list[str] | None = None) -> int:
    p = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--protease", required=True, choices=sorted(PROTEASE))
    p.add_argument("--extraction", default=None)
    p.add_argument("--out-dir", default=None)
    p.add_argument("--n-ions", type=int, default=6,
                   help="quant ion set = top-N predicted, range-gated")
    p.add_argument("--coelution-window-s", type=float, default=20.0,
                   help="rolling correlation window; peaks here are ~5.7 s "
                        "FWHM at ~1.8 s/scan, so this brackets peak+shoulders")
    p.add_argument("--coelution-threshold", type=float, default=0.90,
                   help="measured: keeps 19/20 accepted, drops 74/117 decoys")
    p.add_argument("--min-separation-min", type=float, default=0.25)
    p.add_argument("--bg-exclude-min", type=float, default=1.0)
    p.add_argument("--over-bg", type=float, default=5.0)
    p.add_argument("--min-channels", type=int, default=4)
    p.add_argument("--min-cosine", type=float, default=0.70)
    p.add_argument("--max-apex-spread-s", type=float, default=12.0)
    p.add_argument("--max-mass-dev", type=float, default=0.06)
    p.add_argument("--min-snr", type=float, default=5.0)
    p.add_argument("--min-runs", type=int, default=2,
                   help="runs that must pass every gate for tier 1")
    a = p.parse_args(argv)
    prot = a.protease

    out_dir = Path(a.out_dir) if a.out_dir else PROJECT / "scoring"
    cal = PROJECT / "calibration"
    extraction = Path(a.extraction) if a.extraction else \
        PROJECT / "extraction_cal" / prot
    if not extraction.exists():
        print(f"error: {extraction} not found; see docs/stages_1_2.md.",
              file=sys.stderr)
        return 1

    nce = read_nce(cal / f"nce_offset_{prot}.tsv")
    pred = read_predictions(cal / f"prosit_cache_{prot}.parquet", nce)
    runs = run_dirs(extraction)
    rng_by_mz = acquired_ranges(prot, runs)
    print(f"=== scoring {prot}: {len(runs)} runs, Prosit NCE {nce:g}, "
          f"top-{a.n_ions} ions")
    print(f"  scan ranges: {sorted(set(rng_by_mz.values()))}")

    # entry -> acquired range, via the extractor's own precursor m/z
    t0 = pq.read_table(runs[0] / "xic_trace.parquet",
                       columns=["modified_sequence", "precursor_charge",
                                "level", "isotope", "mz_theoretical"])
    t0 = t0.filter(pc.and_(pc.equal(t0["level"], 1), pc.equal(t0["isotope"], 0)))
    d0 = t0.to_pydict()
    prec_mz, ranges = {}, {}
    for i in range(t0.num_rows):
        k = (d0["modified_sequence"][i], d0["precursor_charge"][i])
        prec_mz[k] = d0["mz_theoretical"][i]
    for k, mz in prec_mz.items():
        hit = [v for c, v in rng_by_mz.items() if abs(c - mz) < 0.05]
        if len(hit) != 1:
            raise SystemExit(f"error: {k} at {mz:.4f} matched {len(hit)} "
                             f"isolation centres; range gate ambiguous.")
        ranges[k] = hit[0]
    print(f"  targets: {len(prec_mz)}")

    rows: list[dict] = []
    for rd in runs:
        got = score_run(rd, pred, ranges, prec_mz, a)
        rows.extend(got)
        n_ok = sum(1 for r in got
                   if r.get("status") == "scored" and not r["failing_criteria"])
        print(f"  {rd.name:28s} {len(got):4d} features, "
              f"{n_ok:3d} passing all gates", flush=True)

    hdr = ["run", "modified_sequence", "precursor_charge", "feature", "status",
           "apex_rt_min", "rt_lo_min", "rt_hi_min", "coelution",
           "n_channels_over_bg", "cosine", "cosine_ceiling", "cosine_margin",
           "apex_spread_s", "frag_mass_dev_da", "prec_envelope_m0", "snr_run",
           "mz_lo", "mz_hi", "n_in_range", "n_quant_ions", "quant_ions",
           "scan_interval_s", "coelution_window_scans", "n_gates_failed",
           "failing_criteria"]
    write_tsv(out_dir / f"scores_{prot}.tsv", rows, hdr,
              comment=(f"protease={prot}; Prosit NCE={nce:g}; top-{a.n_ions} "
                       f"range-gated ions; co-elution first (window "
                       f"{a.coelution_window_s:g}s, thresh "
                       f"{a.coelution_threshold:g}); gates: channels>="
                       f"{a.min_channels}, cosine>={a.min_cosine} AND >"
                       f"ceiling, spread<={a.max_apex_spread_s:g}s, "
                       f"|massdev|<={a.max_mass_dev:g}, snr>={a.min_snr:g}; "
                       f"ALL RTs ARE PROPOSALS"))

    # ---- aggregate to one row per entry
    of_int = set(OF_INTEREST.get(prot, []))
    ident, anchors = [], []
    for k in sorted(prec_mz):
        ms, z = k
        allmine = [r for r in rows if r["modified_sequence"] == ms
                   and r["precursor_charge"] == z]
        n_nofeat = sum(1 for r in allmine if r["status"] == "no_feature")
        mine = [r for r in allmine if r["status"] == "scored"]
        clean = [r for r in mine if not r["failing_criteria"]]
        # one best feature per run: fewest gates failed, then highest snr
        per_run: dict = {}
        for r in mine:
            cur = per_run.get(r["run"])
            kk = (int(r["n_gates_failed"]), -float(r["snr_run"]))
            if cur is None or kk < cur[0]:
                per_run[r["run"]] = (kk, r)
        best = [v[1] for v in per_run.values()]
        n_pass = len({r["run"] for r in clean})
        fails: dict[str, int] = {}
        for r in best:
            for f in filter(None, r["failing_criteria"].split(";")):
                fails[f.split("=")[0].split("(")[0]] = \
                    fails.get(f.split("=")[0].split("(")[0], 0) + 1
        n_fail_kinds = len([c for c in fails.values() if c > len(best) / 2])
        tier = (1 if n_pass >= a.min_runs else
                2 if n_fail_kinds <= 1 else
                3 if n_fail_kinds == 2 else 4)
        if not best:
            tier = 4
        src = clean if clean else best
        rts = [float(r["apex_rt_min"]) for r in src] if src else []
        med_rt = float(np.median(rts)) if rts else float("nan")
        mad_rt = float(np.median(np.abs(np.array(rts) - med_rt))) if rts else \
            float("nan")
        interesting = (ms, z) in of_int or "UNIMOD:21" in ms
        ident.append({
            "modified_sequence": ms, "precursor_charge": z,
            "precursor_mz": f"{prec_mz[k]:.4f}",
            "of_interest": "yes" if interesting else "no",
            "auto_tier": tier, "n_runs_passing_all": n_pass,
            "n_runs_with_feature": len(best),
            "n_runs_no_feature": n_nofeat,
            # Separates "nothing co-eluted anywhere" from "features found but
            # they failed". Both land in tier 4 and they mean different things:
            # the first is NOT evidence of absence, only that the automated
            # finder had nothing to judge.
            "outcome": ("no_coeluting_feature_in_any_run" if not best else
                        "passes" if n_pass >= a.min_runs else
                        "features_found_but_failing"),
            "consensus_rt_min": "" if np.isnan(med_rt) else f"{med_rt:.4f}",
            "rt_mad_min": "" if np.isnan(mad_rt) else f"{mad_rt:.4f}",
            "rt_source": "passing" if clean else ("best_available" if best
                                                  else "none"),
            "median_cosine": (f"{np.median([float(r['cosine']) for r in src]):.4f}"
                              if src else ""),
            "cosine_ceiling": (src[0]["cosine_ceiling"] if src else ""),
            "median_mass_dev_da": (
                f"{np.median([float(r['frag_mass_dev_da']) for r in src]):.4f}"
                if src else ""),
            "quant_ions": (src[0]["quant_ions"] if src else ""),
            "dominant_failures": ";".join(
                f"{c}x{n}" for c, n in sorted(fails.items(),
                                              key=lambda x: -x[1])),
        })
        anchors.append({
            "protease": prot, "modified_sequence": ms, "precursor_charge": z,
            "proposed_rt_min": "" if np.isnan(med_rt) else f"{med_rt:.4f}",
            "rt_mad_min": "" if np.isnan(mad_rt) else f"{mad_rt:.4f}",
            "auto_tier": tier, "n_runs_passing_all": n_pass,
            "of_interest": "yes" if interesting else "no",
            "anchor_rt_min": "", "verdict": "", "reviewer": "", "date": "",
            "rationale": "",
        })

    write_tsv(out_dir / f"identifications_{prot}.tsv", ident,
              ["modified_sequence", "precursor_charge", "precursor_mz",
               "of_interest", "auto_tier", "outcome", "n_runs_passing_all",
               "n_runs_with_feature", "n_runs_no_feature", "consensus_rt_min",
               "rt_mad_min", "rt_source", "median_cosine", "cosine_ceiling",
               "median_mass_dev_da", "quant_ions", "dominant_failures"],
              comment=f"protease={prot}; AUTO tiers are provisional proposals")

    ap = out_dir / f"anchors_proposed_{prot}.tsv"
    write_tsv(ap, anchors,
              ["protease", "modified_sequence", "precursor_charge",
               "proposed_rt_min", "rt_mad_min", "auto_tier",
               "n_runs_passing_all", "of_interest", "anchor_rt_min", "verdict",
               "reviewer", "date", "rationale"],
              comment=("PROPOSALS. Fill anchor_rt_min/verdict/reviewer/date/"
                       "rationale; quant refuses an unvetted table. verdict in "
                       "{accept, override, reject}; override must differ from "
                       "proposed_rt_min."))
    sha = hashlib.sha256(ap.read_bytes()).hexdigest()
    (out_dir / f"anchors_proposed_{prot}.sha256").write_text(f"{sha}  {ap.name}\n")

    tiers = {t: sum(1 for r in ident if r["auto_tier"] == t) for t in (1, 2, 3, 4)}
    print(f"\n  auto tiers: " + "  ".join(f"t{t}={n}" for t, n in tiers.items()))
    print(f"  of interest ({sum(1 for r in ident if r['of_interest'] == 'yes')}):")
    for r in ident:
        if r["of_interest"] == "yes":
            print(f"    t{r['auto_tier']} {r['modified_sequence'][:42]:42s} "
                  f"{r['precursor_charge']}+  rt={r['consensus_rt_min'] or 'n/a':>8s} "
                  f"({r['rt_source']})  cos={r['median_cosine'] or 'n/a':>6s} "
                  f"ceil={r['cosine_ceiling'] or 'n/a':>6s}  "
                  f"pass={r['n_runs_passing_all']}/18  "
                  f"[{r['outcome']}] {r['dominant_failures']}")

    (out_dir / f"scoring_parameters_{prot}.json").write_text(json.dumps({
        "protease": prot, "argv": sys.argv, "prosit_nce": nce,
        "n_ions": a.n_ions, "coelution_window_s": a.coelution_window_s,
        "coelution_threshold": a.coelution_threshold,
        "gates": {"min_channels": a.min_channels, "min_cosine": a.min_cosine,
                  "cosine_must_exceed_ceiling": True,
                  "max_apex_spread_s": a.max_apex_spread_s,
                  "max_mass_dev_da": a.max_mass_dev, "min_snr": a.min_snr},
        "min_runs_for_tier1": a.min_runs,
        "auto_tiers": tiers, "n_targets": len(prec_mz),
        "anchors_proposed_sha256": sha,
        "engine": "co-elution-first, duplicated from "
                  "the companion co-elution engine, kept self-contained",
        "constellation": constellation_provenance(),
    }, indent=2) + "\n")
    print(f"\n  wrote scores_{prot}.tsv, identifications_{prot}.tsv, "
          f"anchors_proposed_{prot}.tsv (+ .sha256), "
          f"scoring_parameters_{prot}.json -> {out_dir}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
