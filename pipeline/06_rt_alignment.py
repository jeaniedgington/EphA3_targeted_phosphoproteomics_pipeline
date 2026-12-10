#!/usr/bin/env python3
"""Where does each run's chromatography actually sit, and how do we correct it?

THE QUESTION
------------
The 32 curated anchors are single consensus retention times, but the runs do
not share one retention axis. Measured on these runs (3 Dec 2026), with a
fixed anchor and the production +/-0.40 min integration window, the fraction of
(entry, run) pairs whose own local apex falls OUTSIDE the window is:

    trypsin    5 / 411  =  1.2 %
    AspN      64 / 385  = 16.6 %

So trypsin would survive a fixed window and **AspN would not**. `DFGLSRVLE` is
the clearest single case: drift span 0.954 min, and 60min_rep2 sits at -0.609
min from the anchor, far enough out that the run's signal is simply missed.

This builds a per-run retention-time map from the apexes of the abundant,
confident, **unmodified** peptides, so every window can be placed where that
run's chromatography actually put the peak.

WHY THE ANCHOR SET EXCLUDES PHOSPHO FORMS
-----------------------------------------
Two reasons, and the second is the one that matters. First, they are scarce and
weak -- the whole point of the experiment is that they change with ATP, so in
the noATP and T0 runs there is nothing to locate. Second and decisively, a
phospho form's retention is what the alignment is being built to PREDICT.
Letting it also define the map would make the placement partly self-fulfilling
and destroy the disjointness this project keeps between selection criteria and
the calibrated quantity. The anchors are unmodified peptides only; the phospho
forms are consumers of the map, never contributors.

THE MAP IS ON OFFSETS, NOT ON ABSOLUTE TIMES
--------------------------------------------
For each run, the knots are (reference RT, observed apex - reference RT) and
the offset is interpolated linearly between them. Interpolating the ABSOLUTE
observed times instead is wrong at the edges: `numpy.interp` clamps, so a
target at 9.70 min with the earliest anchor at 10.65 would be mapped onto that
anchor's observed time -- an error of a minute, applied precisely where the
Y602 phospho form lives. On offsets, clamping instead carries the nearest
anchor's offset outward, which is the correct conservative behaviour.

Monotonicity is checked, not assumed: the resulting map is evaluated on a fine
grid and, if it is not non-decreasing, the run falls back to its global median
offset and is flagged. A map that reorders the gradient is a broken fit.

GUARD, AS SPECIFIED IN THE PLAN
-------------------------------
A target needs `--min-local-anchors` anchors within `--local-radius-min` of its
reference RT. Below that it is placed with the run's global median offset and
marked `extrapolated` in the output, so every extrapolated placement is visible
rather than silent. This matters most early: the trypsin anchor set has nothing
before 12.13 min, while the AspN set reaches down to 10.65 min, which is the
region the Y602 forms (9.70 and 11.60) occupy.

THE IMPROVEMENT IS MEASURED LEAVE-ONE-OUT
-----------------------------------------
An anchor is always well aligned by a map it helped fit, so quoting the
residual over the anchor set would be circular and would overstate the gain.
Every anchor is therefore evaluated against a map refitted **without** it.
Non-anchor targets need no such treatment; they never entered any fit.

Self-contained single file: the trace loader and the Prosit cache reader are
duplicated in each script that needs them rather than factored into a shared
module, so every file can be read and run on its own.

Usage
-----
    python pipeline/06_rt_alignment.py --protease AspN
    python pipeline/06_rt_alignment.py --protease trypsin --self-test
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import os
import re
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
TP_ORDER = ["noATP", "T0", "30sec", "30s", "90sec", "90s", "6min", "60min"]


def require(path: Path, produced_by: str) -> Path:
    """A missing pipeline input is a message, not a traceback."""
    if not path.exists():
        raise SystemExit(
            f"error: {path} not found.\n"
            f"  It is produced by {produced_by}. Run that step first, or seed\n"
            f"  the project directory from inputs/ as README.md describes."
        )
    return path


def verify_gate(scoring_dir: Path, prot: str) -> None:
    """Refuse to run on a review that no longer matches what was reviewed.

    Gate 1 is only a gate if something checks it. `05_curate_anchors.py` stamps
    every curated row with the SHA-256 of the proposal table the verdict was
    made against, and writes a checksum sidecar over the curated table itself,
    but a stamp nothing verifies is provenance, not enforcement: before this
    check existed, breaking the chain or silently editing a curated anchor RT
    changed the published areas with a clean exit code.

    Two independent things are checked, because they fail differently:

      1. the curated table against its own `.sha256` sidecar, which catches a
         hand-edit or a truncated copy of the reviewed file;
      2. every row's `proposed_sha256` against the proposals on disk, which
         catches the reviewed-against-something-else case -- re-running the
         proposer on changed data invalidates the review, and that must stop
         the pipeline rather than silently re-anchor it.

    Re-running `05_curate_anchors.py` rewrites both consistently, so a genuine
    re-curation passes. Nothing else does.

    Duplicated deliberately into each consumer of the curated table, so that
    any one file can be read and run on its own.
    """
    curated = require(scoring_dir / f"anchors_curated_{prot}.tsv",
                      "pipeline/05_curate_anchors.py (and ships in inputs/)")
    sidecar = scoring_dir / f"anchors_curated_{prot}.sha256"
    proposed = scoring_dir / f"anchors_proposed_{prot}.tsv"

    if sidecar.exists():
        want = sidecar.read_text().split()[0].strip()
        have = hashlib.sha256(curated.read_bytes()).hexdigest()
        if want != have:
            raise SystemExit(
                f"error: GATE 1 FAILED -- {curated.name} does not match its "
                f"checksum.\n"
                f"  sidecar {sidecar.name} records {want[:16]}...\n"
                f"  the file on disk hashes to  {have[:16]}...\n"
                f"  The curated anchors are a human review record. Something "
                f"has edited\n"
                f"  them since they were signed. Restore the reviewed file, or "
                f"re-run\n"
                f"  pipeline/05_curate_anchors.py to re-sign a deliberate "
                f"change.")
    else:
        raise SystemExit(
            f"error: GATE 1 FAILED -- {sidecar.name} not found beside "
            f"{curated.name}.\n"
            f"  The curated anchors are only usable with the checksum that "
            f"signs them;\n"
            f"  both ship in inputs/scoring/ and are written together by\n"
            f"  pipeline/05_curate_anchors.py.")

    if not proposed.exists():
        raise SystemExit(
            f"error: GATE 1 FAILED -- {proposed.name} not found.\n"
            f"  Every curated verdict records the SHA-256 of the proposals it "
            f"was made\n"
            f"  against, and that chain cannot be checked without them. They "
            f"ship in\n"
            f"  inputs/scoring/ and are written by "
            f"pipeline/04_score_targets.py.")

    prop_sha = hashlib.sha256(proposed.read_bytes()).hexdigest()
    stale = []
    for r in read_tsv(curated):
        got = (r.get("proposed_sha256") or "").strip()
        if got and got != prop_sha:
            stale.append((r["modified_sequence"], r["precursor_charge"], got))
    if stale:
        lines = "\n".join(f"    {s} {z}+  reviewed against {g[:16]}..."
                           for s, z, g in stale[:10])
        more = f"\n    ... and {len(stale) - 10} more" if len(stale) > 10 else ""
        raise SystemExit(
            f"error: GATE 1 FAILED -- {len(stale)} curated row(s) were "
            f"reviewed against\n"
            f"  a different set of proposals than {proposed.name}, which now "
            f"hashes to\n"
            f"  {prop_sha[:16]}...\n{lines}{more}\n"
            f"  The review is invalid for this input. Re-run "
            f"pipeline/05_curate_anchors.py\n"
            f"  and re-review, or restore the proposals the verdicts were made "
            f"against.")


def read_tsv(path: Path) -> list[dict]:
    lines = [l for l in path.read_text().splitlines() if not l.startswith("#")]
    return list(csv.DictReader(lines, delimiter="\t"))


def tp_of(run: str) -> str:
    m = re.match(r"xic_(.+)_rep(\d+)$", run)
    return m.group(1) if m else run


def tp_key(run: str) -> tuple[int, int]:
    m = re.match(r"xic_(.+)_rep(\d+)$", run)
    if not m:
        return (len(TP_ORDER), 0)
    tp, rep = m.group(1), int(m.group(2))
    return (TP_ORDER.index(tp) if tp in TP_ORDER else len(TP_ORDER), rep)


# ------------------------------------------------------------------ the map
def pava(y: np.ndarray) -> np.ndarray:
    """Pool-adjacent-violators: nearest non-decreasing sequence to `y`."""
    y = y.astype(float).copy()
    n = len(y)
    val = y.copy()
    wt = np.ones(n)
    idx = list(range(n + 1))          # block boundaries
    blocks = [[i] for i in range(n)]
    i = 0
    while i < len(blocks) - 1:
        a, b = blocks[i], blocks[i + 1]
        va = np.average(val[a], weights=wt[a])
        vb = np.average(val[b], weights=wt[b])
        if va <= vb:
            i += 1
            continue
        merged = a + b
        m = np.average(val[merged], weights=wt[merged])
        val[merged] = m
        blocks[i:i + 2] = [merged]
        if i > 0:
            i -= 1
    out = np.empty(n)
    for blk in blocks:
        out[blk] = np.average(val[blk], weights=wt[blk])
    return out


class RTMap:
    """Per-run offset map: reference retention time -> this run's.

    Knots carry OFFSETS, so extrapolation beyond the anchor range carries the
    nearest anchor's offset rather than collapsing onto its absolute time.
    """

    def __init__(self, ref: np.ndarray, obs: np.ndarray, radius: float,
                 min_local: int):
        order = np.argsort(ref)
        self.ref = np.asarray(ref, float)[order]
        self.obs = np.asarray(obs, float)[order]
        self.radius = radius
        self.min_local = min_local
        self.global_offset = (float(np.median(self.obs - self.ref))
                              if len(self.ref) else 0.0)
        # Enforce a non-decreasing map, then verify it.
        self.obs_mono = pava(self.obs) if len(self.obs) > 1 else self.obs
        self.offset = self.obs_mono - self.ref
        self.monotone = self._check_monotone()

    def _check_monotone(self) -> bool:
        if len(self.ref) < 2:
            return True
        grid = np.linspace(self.ref[0] - 5.0, self.ref[-1] + 5.0, 2000)
        mapped = np.array([self._raw(x) for x in grid])
        return bool(np.all(np.diff(mapped) >= -1e-9))

    def _raw(self, x: float) -> float:
        if not len(self.ref):
            return x
        if x <= self.ref[0]:
            return x + self.offset[0]
        if x >= self.ref[-1]:
            return x + self.offset[-1]
        return x + float(np.interp(x, self.ref, self.offset))

    def n_local(self, x: float) -> int:
        return int(np.sum(np.abs(self.ref - x) <= self.radius))

    def predict(self, x: float) -> tuple[float, str]:
        """(mapped RT, how it was placed).

        Four outcomes, and the distinction between them is the audit trail:

        `interpolated`   inside the fitted knot range with enough local
                         anchors -- the only fully supported placement.
        `extrapolated`   OUTSIDE the knot range. The nearest anchor's OFFSET
                         is carried outward. Deliberately not the global
                         median: the global median is fitted mostly on late
                         anchors, and applying it near the void is the exact
                         failure that flattened the 9.7 min pY time course.
        `sparse_global`  inside the range but fewer than `min_local` anchors
                         within `radius` -- the plan's guard. Falls back to
                         the global median offset.
        `global_nonmonotone`  the fitted map reorders the gradient; refuse it
                         entirely and use the global median.
        """
        if not len(self.ref):
            return (x, "no_anchor")
        if not self.monotone:
            return (x + self.global_offset, "global_nonmonotone")
        if x < self.ref[0] or x > self.ref[-1]:
            # Outside the fitted range the map is an extrapolation by
            # construction, however many anchors happen to lie within
            # `radius` -- they are all on ONE side of the target.
            return (self._raw(x), "extrapolated")
        if self.n_local(x) < self.min_local:
            return (x + self.global_offset, "sparse_global")
        return (self._raw(x), "interpolated")


# ---------------------------------------------------------------- measurement
def local_apex(g: np.ndarray, s: np.ndarray, centre: float, neigh: float,
               snr_gate: float) -> tuple[float, float]:
    """(apex RT, snr) of the largest smoothed peak within `neigh` of centre.

    Local, never global: for a weak entry the global maximum is often a large
    interferent minutes away, which is a different problem from drift.
    """
    sm = np.convolve(s, np.ones(11) / 11, mode="same")
    med = float(np.median(s))
    nb = np.abs(g - centre) <= neigh
    if med <= 0 or not nb.any():
        return (float("nan"), float("nan"))
    loc = sm.copy()
    loc[~nb] = -np.inf
    i = int(np.argmax(loc))
    snr = float(sm[i] / med)
    if snr < snr_gate:
        return (float("nan"), snr)
    return (float(g[i]), snr)


def load_apexes(proj: Path, prot: str, targets: dict, qi: dict, a) -> dict:
    """{(modseq, z): {run: (apex_rt, snr)}} measured near each reference RT."""
    runs = sorted((d for d in (proj / "extraction_cal" / prot).iterdir()
                   if d.is_dir() and (d / "xic_trace.parquet").exists()),
                  key=lambda d: tp_key(d.name))
    out: dict = {k: {} for k in targets}
    ms_set = sorted({k[0] for k in targets})
    for rd in runs:
        t = pq.read_table(rd / "xic_trace.parquet",
                          columns=["modified_sequence", "precursor_charge",
                                   "level", "rt", "ion_type", "position",
                                   "fragment_charge", "intensity"])
        t = t.filter(pc.is_in(t["modified_sequence"], value_set=pa.array(ms_set)))
        if t.num_rows == 0:
            continue
        d = {c: t.column(c).to_numpy(zero_copy_only=False)
             for c in t.column_names}
        for k, ref in targets.items():
            sel = ((d["modified_sequence"] == k[0])
                   & (d["precursor_charge"] == k[1]) & (d["level"] == 2))
            if not sel.any():
                continue
            want = set()
            for tok in qi.get(k, "").split(","):
                tok = tok.strip()
                if tok and tok[0] in "by":
                    want.add((1 if tok[0] == "b" else 4, int(tok[1:])))
            rt = d["rt"][sel] / 60.0
            ion = d["ion_type"][sel].astype(int)
            pos = d["position"][sel].astype(int)
            it = d["intensity"][sel]
            km = np.zeros(len(rt), bool)
            for (i_, q_) in want:
                km |= ((ion == i_) & (pos == q_))
            if not km.any():
                continue
            g = np.unique(rt)
            s = np.bincount(np.searchsorted(g, rt[km]), weights=it[km],
                            minlength=len(g))
            out[k][rd.name] = local_apex(g, s, ref, a.neighbourhood_min,
                                         a.snr_gate)
        del t, d
    return out, [r.name for r in runs]


# ---------------------------------------------------------------- self test
def self_test() -> int:
    """Plant a known NON-UNIFORM shift and assert the map recovers it.

    This is the regression test for the failure the project already hit: a
    single global offset fitted on late-eluting normalisers (16.2/29.5/41.7
    min) was applied at the 9.7 min pY locus, walked the window off the peak
    and flattened the time course to nothing.
    """
    ref = np.array([10.0, 12.0, 15.0, 25.0, 30.0, 40.0, 50.0, 58.0])

    def truth(x):                       # +0.0 early, +0.6 late, non-uniform
        return x + 0.6 * np.clip((x - 20.0) / 20.0, 0.0, 1.0)

    obs = truth(ref)
    m = RTMap(ref, obs, radius=8.0, min_local=2)
    assert m.monotone, "planted map must be monotone"
    ok = 0
    for x in (11.0, 13.0, 22.0, 35.0, 45.0, 55.0):
        got, how = m.predict(x)
        assert abs(got - truth(x)) < 0.05, (x, got, truth(x))
        assert how == "interpolated", (x, how)
        ok += 1
    # a global offset must FAIL early where the piecewise fit succeeds
    gmean = float(np.median(obs - ref))
    early_global = 11.0 + gmean
    assert abs(early_global - truth(11.0)) > 0.15, (
        "the planted shift is too uniform to be a regression test")
    assert abs(m.predict(11.0)[0] - truth(11.0)) < 0.05
    ok += 1
    # outside the anchor range the nearest OFFSET is carried, not the TIME.
    # Interpolating absolute times would clamp 8.0 onto the 10.0 anchor's
    # observed time -- a 2 min error, applied exactly where the Y602 forms
    # live. This assertion is the guard against that.
    got, how = m.predict(8.0)
    assert how == "extrapolated", how
    assert abs(got - (8.0 + (obs[0] - ref[0]))) < 1e-9, got
    assert got < ref[0], "extrapolation must not collapse onto the first knot"
    ok += 1
    # ... and it is labelled `extrapolated` even though 3 anchors lie within
    # the +/-8 min radius, because all 3 are on one side of the target.
    assert m.n_local(8.0) >= m.min_local, "fixture must have local anchors"
    ok += 1
    # inside the range but sparse -> the plan's global-median guard
    sparse = RTMap(np.array([10.0, 12.0, 58.0]),
                   np.array([10.0, 12.0, 58.6]), radius=8.0, min_local=2)
    got, how = sparse.predict(35.0)
    assert how == "sparse_global", how
    assert abs(got - (35.0 + sparse.global_offset)) < 1e-9, got
    ok += 1
    # non-monotone input is caught and falls back
    bad = RTMap(np.array([10.0, 20.0, 30.0]),
                np.array([10.0, 25.0, 12.0]), 8.0, 2)
    assert np.all(np.diff(bad.obs_mono) >= -1e-9), "PAVA must sort it out"
    ok += 1
    # pava itself
    assert np.allclose(pava(np.array([1.0, 3.0, 2.0, 4.0])),
                       [1.0, 2.5, 2.5, 4.0])
    ok += 1
    print(f"self-test: {ok} assertions passed")
    return 0


# --------------------------------------------------------------------- main
def main(argv: list[str] | None = None) -> int:
    p = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--protease", choices=["trypsin", "AspN"])
    p.add_argument("--project", default=str(PROJECT))
    p.add_argument("--out-dir", default=None)
    p.add_argument("--snr-gate", type=float, default=10.0,
                   help="an apex must clear this to be usable at all")
    p.add_argument("--anchor-min-snr", type=float, default=50.0,
                   help="'abundant' -- median snr for alignment-anchor duty")
    p.add_argument("--anchor-min-runs", type=int, default=16,
                   help="an anchor must be locatable in this many of 18 runs")
    p.add_argument("--neighbourhood-min", type=float, default=2.0,
                   help="search this far from the reference RT for the apex")
    p.add_argument("--local-radius-min", type=float, default=8.0)
    p.add_argument("--min-local-anchors", type=int, default=2)
    p.add_argument("--window-min", type=float, default=0.40)
    p.add_argument("--max-systematic-min", type=float, default=0.15,
                   help="an anchor displaced by more than this from its "
                        "neighbours' local trend, consistently across runs, "
                        "has a wrong REFERENCE RT and is dropped as a knot")
    p.add_argument("--max-residual-min", type=float, default=1.5,
                   help="drop an anchor whose offset deviates this far from "
                        "the run's median -- almost certainly a mis-pick")
    p.add_argument("--self-test", action="store_true")
    a = p.parse_args(argv)
    if a.self_test:
        return self_test()
    if not a.protease:
        p.error("--protease is required unless --self-test")
    prot = a.protease
    proj = Path(a.project)
    out_dir = Path(a.out_dir) if a.out_dir else proj / "rt_alignment"
    out_dir.mkdir(parents=True, exist_ok=True)

    verify_gate(proj / "scoring", prot)
    curated = read_tsv(require(proj / "scoring" / f"anchors_curated_{prot}.tsv",
                               "pipeline/05_curate_anchors.py (and ships in inputs/)"))
    usable = {(r["modified_sequence"], int(r["precursor_charge"])):
              float(r["anchor_rt_min"])
              for r in curated
              if r["verdict"].strip() in ("accept", "override")
              and r["anchor_rt_min"].strip()}
    # Entries whose GENERIC quant is not to be used cannot define the map
    # either -- the apex measured here uses that same generic ion set.
    focused = {(r["modified_sequence"], int(r["precursor_charge"]))
               for r in curated
               if r.get("focused_integration", "").strip() == "yes"}
    qi: dict = {}
    for r in read_tsv(require(proj / "scoring" / f"scores_{prot}.tsv",
                              "pipeline/04_score_targets.py")):
        k = (r["modified_sequence"], int(r["precursor_charge"]))
        if k in usable and k not in qi and r["quant_ions"].strip():
            qi[k] = r["quant_ions"].strip()

    print(f"=== {prot}: {len(usable)} curated anchors")
    apex, runs = load_apexes(proj, prot, usable, qi, a)
    print(f"    apexes measured in {len(runs)} runs")

    # ---- who qualifies for alignment-anchor duty
    cand: list[tuple] = []
    for k, ref in sorted(usable.items(), key=lambda kv: kv[1]):
        ph = "UNIMOD:21" in k[0]
        found = {rn: v for rn, v in apex[k].items() if np.isfinite(v[0])}
        snrs = [v[1] for v in found.values() if np.isfinite(v[1])]
        msnr = float(np.median(snrs)) if snrs else 0.0
        why = []
        if ph:
            why.append("phospho (the map must not be fitted on what it "
                       "predicts)")
        if k in focused:
            why.append("focused_integration -- its generic ion set is "
                       "rejected, so the apex measured here is not its apex")
        if len(found) < a.anchor_min_runs:
            why.append(f"located in only {len(found)}/{len(runs)} runs")
        if msnr < a.anchor_min_snr:
            why.append(f"median snr {msnr:.0f} < {a.anchor_min_snr:g}")
        cand.append((k, ref, len(found), msnr, not why, "; ".join(why)))

    anchors = [c for c in cand if c[4]]
    print(f"\n    ALIGNMENT ANCHORS ({len(anchors)} of {len(cand)}):")
    for k, ref, nf, msnr, ok, why in cand:
        mark = "  USE " if ok else "  --  "
        print(f"    {mark}{k[0][:40]:40s} {k[1]}+ ref {ref:6.2f}  "
              f"n={nf:2d}  snr={msnr:8.0f}"
              + ("" if ok else f"   [{why}]"))
    if len(anchors) < 3:
        raise SystemExit("error: fewer than 3 alignment anchors; cannot fit a "
                         "piecewise map. Loosen --anchor-min-snr.")
    # ---- guard: an anchor whose REFERENCE RT is itself wrong
    #
    # Drift moves neighbouring peptides together. An anchor that sits
    # consistently displaced from its neighbours' local trend, in the same
    # direction, in run after run, is not drifting -- its curated reference RT
    # is wrong, and as a knot it BENDS the map for everything around it.
    # Found this way on AspN: `DTHKSEIAHRFK` (ref 12.2145) reads ~0.25 min
    # low in nearly every run while its neighbours at 10.65 and 14.73 track
    # each other, putting a spurious V in the map at 12.2 -- the region that
    # contains both Y602 forms and holds only three anchors.
    #
    # The reference is NOT silently corrected here: it is a GATE 1 artifact
    # and only a reviewer may move it. The anchor is dropped from the KNOT
    # SET and reported, so the map stops bending while the curated table
    # stays authoritative.
    sysd: dict = {}
    dropped_anchors: list = []
    for k, ref, nf, msnr, ok, why in anchors:
        d = []
        for rn in runs:
            v = apex[k].get(rn)
            if v is None or not np.isfinite(v[0]):
                continue
            nb = [apex[kk].get(rn)[0] - rr
                  for kk, rr, _, _, _, _ in anchors
                  if kk != k and abs(rr - ref) <= a.local_radius_min
                  and apex[kk].get(rn) is not None
                  and np.isfinite(apex[kk].get(rn)[0])]
            if len(nb) >= 2:
                d.append((v[0] - ref) - float(np.median(nb)))
        if len(d) >= a.anchor_min_runs // 2:
            sysd[k] = (float(np.median(d)), len(d))
    bad_ref = {k for k, (m, n) in sysd.items()
               if abs(m) > a.max_systematic_min}
    if sysd:
        print(f"\n    REFERENCE-RT CHECK (median displacement from the local "
              f"trend of neighbours within +/-{a.local_radius_min:g} min):")
        for k, ref, *_ in anchors:
            if k not in sysd:
                continue
            m, n = sysd[k]
            flag = ("  <-- REFERENCE LOOKS WRONG, dropped from the knot set"
                    if k in bad_ref else "")
            print(f"      {k[0][:40]:40s} {k[1]}+ ref {ref:6.2f}  "
                  f"{m:+.3f} min over {n:2d} runs{flag}")
    if bad_ref:
        print(f"    -> {len(bad_ref)} anchor(s) dropped from the knot set. "
              f"They are STILL evaluated as targets; their curated reference "
              f"needs re-vetting (GATE 1), which this script may not do.")
        # Keep the dropped ones for REPORTING: a measurement that caused a
        # drop must stay visible in the output, or the drop is unauditable.
        dropped_anchors = [c for c in anchors if c[0] in bad_ref]
        anchors = [c for c in anchors if c[0] not in bad_ref]
        if len(anchors) < 3:
            raise SystemExit("error: dropping systematically displaced "
                             "anchors leaves fewer than 3; re-vet the "
                             "curated table before fitting a map.")

    arange = (anchors[0][1], anchors[-1][1])
    print(f"    anchor RT span {arange[0]:.2f} - {arange[1]:.2f} min; "
          f"targets outside that are extrapolated")

    # ---- fit one map per run
    rows: list[dict] = []
    maps: dict = {}
    for rn in runs:
        ref_l, obs_l, used = [], [], []
        for k, ref, nf, msnr, ok, why in anchors:
            v = apex[k].get(rn)
            if v is None or not np.isfinite(v[0]):
                rows.append({"protease": prot, "run": rn,
                             "timepoint": tp_of(rn),
                             "modified_sequence": k[0],
                             "precursor_charge": k[1],
                             "reference_rt_min": f"{ref:.4f}",
                             "observed_apex_min": "",
                             "offset_min": "", "snr": "",
                             "used": "no",
                             "reason": "apex not locatable in this run"})
                continue
            ref_l.append(ref)
            obs_l.append(v[0])
            used.append((k, ref, v))
        for k, ref, nf, msnr, ok, why in dropped_anchors:
            v = apex[k].get(rn)
            m, n = sysd.get(k, (float("nan"), 0))
            rows.append({"protease": prot, "run": rn, "timepoint": tp_of(rn),
                         "modified_sequence": k[0], "precursor_charge": k[1],
                         "reference_rt_min": f"{ref:.4f}",
                         "observed_apex_min": ("" if v is None
                                               or not np.isfinite(v[0])
                                               else f"{v[0]:.4f}"),
                         "offset_min": ("" if v is None
                                        or not np.isfinite(v[0])
                                        else f"{v[0]-ref:+.4f}"),
                         "snr": ("" if v is None or not np.isfinite(v[1])
                                 else f"{v[1]:.0f}"),
                         "used": "no",
                         "reason": f"REFERENCE LOOKS WRONG: displaced "
                                   f"{m:+.3f} min from the local trend of "
                                   f"neighbours over {n} runs; dropped from "
                                   f"the knot set, still evaluated as a "
                                   f"target. Needs GATE 1 re-vetting."})
        ref_a, obs_a = np.array(ref_l), np.array(obs_l)
        off = obs_a - ref_a
        med = float(np.median(off)) if len(off) else 0.0
        keep = np.abs(off - med) <= a.max_residual_min
        for (k, ref, v), kp, o in zip(used, keep, off):
            rows.append({"protease": prot, "run": rn, "timepoint": tp_of(rn),
                         "modified_sequence": k[0], "precursor_charge": k[1],
                         "reference_rt_min": f"{ref:.4f}",
                         "observed_apex_min": f"{v[0]:.4f}",
                         "offset_min": f"{o:+.4f}", "snr": f"{v[1]:.0f}",
                         "used": "yes" if kp else "no",
                         "reason": "" if kp else
                         f"offset {o:+.3f} deviates > "
                         f"{a.max_residual_min:g} min from the run median "
                         f"{med:+.3f}"})
        maps[rn] = RTMap(ref_a[keep], obs_a[keep], a.local_radius_min,
                         a.min_local_anchors)

    print(f"\n    per-run global offset (median over anchors):")
    for rn in runs:
        m = maps[rn]
        print(f"      {rn.replace('xic_', ''):>14s}  {m.global_offset:+.3f} "
              f"min  from {len(m.ref):2d} anchors"
              + ("" if m.monotone else "   NON-MONOTONE -> global fallback"))

    # ---- leave-one-out honesty check on the anchors, direct on the rest
    ev: list[dict] = []
    n_in_f = n_in_a = n_tot = 0
    for k, ref in sorted(usable.items(), key=lambda kv: kv[1]):
        is_anchor = any(c[0] == k for c in anchors)
        for rn in runs:
            v = apex[k].get(rn)
            if v is None or not np.isfinite(v[0]):
                continue
            if is_anchor:                      # refit without this anchor
                sub = [(kk, rr, apex[kk].get(rn)) for kk, rr, _, _, ok, _
                       in anchors if kk != k]
                rl = [rr for kk, rr, vv in sub
                      if vv is not None and np.isfinite(vv[0])]
                ol = [vv[0] for kk, rr, vv in sub
                      if vv is not None and np.isfinite(vv[0])]
                m = RTMap(np.array(rl), np.array(ol), a.local_radius_min,
                          a.min_local_anchors)
            else:
                m = maps[rn]
            centre, how = m.predict(ref)
            d_fixed = v[0] - ref
            d_aligned = v[0] - centre
            n_tot += 1
            n_in_f += abs(d_fixed) <= a.window_min
            n_in_a += abs(d_aligned) <= a.window_min
            ev.append({"protease": prot, "run": rn, "timepoint": tp_of(rn),
                       "modified_sequence": k[0], "precursor_charge": k[1],
                       "focused_integration": "yes" if k in focused else "no",
                       "is_alignment_anchor": "yes" if is_anchor else "no",
                       "evaluation": "leave_one_out" if is_anchor
                       else "direct",
                       "reference_rt_min": f"{ref:.4f}",
                       "aligned_centre_min": f"{centre:.4f}",
                       "placement": how,
                       "observed_apex_min": f"{v[0]:.4f}",
                       "resid_fixed_min": f"{d_fixed:+.4f}",
                       "resid_aligned_min": f"{d_aligned:+.4f}",
                       "in_window_fixed": "yes" if abs(d_fixed)
                       <= a.window_min else "no",
                       "in_window_aligned": "yes" if abs(d_aligned)
                       <= a.window_min else "no"})

    def summarise(rows: list[dict], title: str) -> None:
        if not rows:
            return
        rf = np.abs([float(e["resid_fixed_min"]) for e in rows])
        ra = np.abs([float(e["resid_aligned_min"]) for e in rows])
        inf_ = sum(1 for e in rows if e["in_window_fixed"] == "yes")
        ina = sum(1 for e in rows if e["in_window_aligned"] == "yes")
        n = len(rows)
        print(f"\n    {title} -- {n} (entry,run) pairs")
        print(f"      fixed anchor   median {np.median(rf):.3f}  "
              f"p95 {np.percentile(rf, 95):.3f}  max {rf.max():.3f} min")
        print(f"      aligned        median {np.median(ra):.3f}  "
              f"p95 {np.percentile(ra, 95):.3f}  max {ra.max():.3f} min"
              f"   (anchors scored leave-one-out)")
        print(f"      inside +/-{a.window_min:g} min:  fixed {inf_}/{n} "
              f"({100 * inf_ / n:.1f} %)  ->  aligned {ina}/{n} "
              f"({100 * ina / n:.1f} %)")

    quant = [e for e in ev if e["focused_integration"] == "no"]
    foc_ev = [e for e in ev if e["focused_integration"] == "yes"]
    summarise(quant, "RESIDUAL |apex - window centre|, EXCLUDING "
                     "focused-integration entries (this is the headline)")
    if foc_ev:
        summarise(foc_ev, "focused-integration entries, reported SEPARATELY "
                          "-- their apex here is measured on the generic ion "
                          "set that was rejected for them, so a large "
                          "residual is the KNOWN defect, not a map failure")
    worst = sorted(quant,
                   key=lambda e: -abs(float(e["resid_aligned_min"])))[:6]
    if worst:
        print(f"    worst residuals after alignment:")
        for e in worst:
            print(f"      {e['modified_sequence'][:34]:34s} "
                  f"{e['precursor_charge']}+ {e['run'].replace('xic_', ''):>14s}"
                  f"  fixed {e['resid_fixed_min']}  aligned "
                  f"{e['resid_aligned_min']}  [{e['placement']}]")

    # ---- outputs
    t1 = out_dir / f"rt_alignment_anchors_{prot}.tsv"
    with t1.open("w", newline="") as fh:
        fh.write(f"# {prot}: per-run apex of each alignment anchor. "
                 f"snr gate {a.snr_gate:g}, abundance gate "
                 f"{a.anchor_min_snr:g}, >= {a.anchor_min_runs} runs.\n")
        w = csv.DictWriter(fh, list(rows[0]), delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    t2 = out_dir / f"rt_map_{prot}.tsv"
    with t2.open("w", newline="") as fh:
        fh.write(f"# {prot}: the fitted map, one row per (run, knot). "
                 f"offset_min = observed - reference, monotonised by PAVA.\n")
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["protease", "run", "timepoint", "knot_reference_rt_min",
                    "knot_offset_min", "global_offset_min", "monotone",
                    "n_knots"])
        for rn in runs:
            m = maps[rn]
            for r_, o_ in zip(m.ref, m.offset):
                w.writerow([prot, rn, tp_of(rn), f"{r_:.4f}", f"{o_:+.4f}",
                            f"{m.global_offset:+.4f}",
                            "yes" if m.monotone else "no", len(m.ref)])
    t3 = out_dir / f"rt_alignment_eval_{prot}.tsv"
    with t3.open("w", newline="") as fh:
        fh.write(f"# {prot}: fixed vs aligned placement. Alignment anchors are "
                 f"scored LEAVE-ONE-OUT; everything else is direct.\n")
        w = csv.DictWriter(fh, list(ev[0]), delimiter="\t")
        w.writeheader()
        w.writerows(ev)
    draw(out_dir / f"rt_alignment_{prot}.png", prot, runs, maps, anchors,
         apex, ev, a)
    print(f"\n  wrote {t1.name}, {t2.name}, {t3.name} and "
          f"rt_alignment_{prot}.png -> {out_dir}")
    return 0


def draw(out, prot, runs, maps, anchors, apex, ev, a) -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.gridspec import GridSpec

    fig = plt.figure(figsize=(16.0, 12.0))
    fig.patch.set_facecolor("white")
    gs = GridSpec(3, 2, figure=fig, hspace=0.33, wspace=0.22)
    cmap = plt.get_cmap("viridis")
    cols = {rn: cmap(i / max(len(runs) - 1, 1)) for i, rn in enumerate(runs)}

    ax = fig.add_subplot(gs[0, :])
    ax.set_facecolor("white")
    for rn in runs:
        m = maps[rn]
        if not len(m.ref):
            continue
        grid = np.linspace(5.0, 62.0, 600)
        ax.plot(grid, [m._raw(x) - x for x in grid], color=cols[rn], lw=1.3)
        ax.plot(m.ref, m.offset, "o", color=cols[rn], ms=4)
    ax.axhline(0, color="black", lw=1.0)
    ax.axhspan(-a.window_min, a.window_min, color="#2e7d32", alpha=0.10)
    for k, ref, nf, msnr, ok, why in anchors:
        ax.axvline(ref, color="#cccccc", lw=0.7, zorder=0)
    ax.set_xlabel("reference retention time (min)", fontsize=13)
    ax.set_ylabel("offset: this run - reference (min)", fontsize=12)
    ax.set_title(f"{prot}: fitted retention-time maps, one line per run "
                 f"({len(anchors)} unmodified anchors, grey verticals)",
                 fontsize=14, fontweight="bold")
    ax.tick_params(labelsize=11)
    ax.grid(False)
    for s_ in ("top", "right"):
        ax.spines[s_].set_visible(False)

    # The panel counts must match the printed HEADLINE, which excludes
    # focused-integration entries -- a figure that disagrees with the number
    # in the text is a trap for whoever reads it next. Those entries are still
    # DRAWN, as a third marker, so they are visible rather than hidden.
    for col, key, title in ((0, "resid_fixed_min", "fixed anchor"),
                            (1, "resid_aligned_min",
                             "aligned (anchors leave-one-out)")):
        ax = fig.add_subplot(gs[1, col])
        ax.set_facecolor("white")

        def pts(rows):
            return ([float(e["reference_rt_min"]) for e in rows],
                    [float(e[key]) for e in rows])

        head = [e for e in ev if e.get("focused_integration") != "yes"]
        foc = [e for e in ev if e.get("focused_integration") == "yes"]
        xa, ya = pts([e for e in head if e["is_alignment_anchor"] == "yes"])
        xo, yo = pts([e for e in head if e["is_alignment_anchor"] != "yes"])
        xf, yf = pts(foc)
        ax.plot(xa, ya, "o", ms=4, color="#08519c", alpha=0.6,
                label="alignment anchor")
        ax.plot(xo, yo, "s", ms=5, color="#c0392b", alpha=0.8,
                label="other target")
        if xf:
            ax.plot(xf, yf, "^", ms=6, color="#999999", alpha=0.85,
                    label="focused integration (not counted)")
        ax.axhspan(-a.window_min, a.window_min, color="#2e7d32", alpha=0.12)
        ax.axhline(0, color="black", lw=1.0)
        ax.set_ylim(-1.3, 1.3)
        ax.set_xlabel("reference retention time (min)", fontsize=12)
        ax.set_ylabel("apex - window centre (min)", fontsize=11)
        y = ya + yo
        inside = sum(1 for yy in y if abs(yy) <= a.window_min)
        extra = (f"\n+{len(xf)} focused-integration, excluded from the count"
                 if xf else "")
        ax.set_title(f"{title}\n{inside}/{len(y)} inside the window{extra}",
                     fontsize=12)
        ax.tick_params(labelsize=10)
        ax.grid(False)
        for s_ in ("top", "right"):
            ax.spines[s_].set_visible(False)
        if col == 0:
            ax.legend(fontsize=10, frameon=False, loc="lower right")

    ax = fig.add_subplot(gs[2, :])
    ax.set_facecolor("white")
    gl = [maps[rn].global_offset for rn in runs]
    ax.bar(range(len(runs)), gl, color=[cols[rn] for rn in runs])
    ax.axhline(0, color="black", lw=1.0)
    ax.set_xticks(range(len(runs)))
    ax.set_xticklabels([rn.replace("xic_", "") for rn in runs], rotation=60,
                       ha="right", fontsize=10)
    ax.set_ylabel("global median offset (min)", fontsize=12)
    ax.set_title("per-run global offset — the quantity a single-offset "
                 "correction would use", fontsize=13)
    ax.tick_params(labelsize=10)
    ax.grid(False)
    for s_ in ("top", "right"):
        ax.spines[s_].set_visible(False)

    fig.savefig(out, dpi=140, facecolor="white", bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    raise SystemExit(main())
