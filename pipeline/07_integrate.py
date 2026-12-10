#!/usr/bin/env python3
"""What does each integration actually look like, and where should its edges go?

THE QUESTION
------------
The RT map (`06_rt_alignment.py`) places a window in each run; this script
is what you look at before trusting any area it produces. For every curated
entry it integrates with the locked rule, draws the boundaries on the traces,
and asks for a verdict. Abundant peptides are confirmed at a glance; the rest
get boundaries drawn by hand.

TWO PROPOSED WINDOWS, SIDE BY SIDE, DELIBERATELY
------------------------------------------------
Each panel shows and integrates BOTH:

`rule`   the locked +/-0.40 min window of the integration plan. Kept as the
         provenance comparison, because the measured CV response says
         narrowing makes reproducibility WORSE (+/-0.40 -> 27 %, +/-0.15 ->
         53 %) when the window is placed on an UNALIGNED anchor -- the apex
         wanders between runs and a narrow window clips a different fraction
         each time. The RT map removes that wander, which is what makes the
         narrower data-driven boundary safe here. See THE POLICY below.

`walk`   a data-driven boundary: from the apex of the cross-run consensus,
         walk out either side to `--boundary-frac` of apex height above the
         local baseline. At the project default of 0.02 this is the same
         **2 %-of-height BASE width** convention used everywhere else in this
         repo -- NOT FWHM, and roughly 2.4x wider than FWHM for a Gaussian.
         Always quote the threshold with the number.

Showing both means "confirm" and "redraw" are one review: you can see what a
custom boundary would buy before committing to it.

THE POLICY (reviewer, 4 Dec 2026)
----------------------------------
`walk` is the production boundary for EVERY entry. Specific entries are then
adjusted by hand, recorded in `BOUNDARY_OVERRIDES` below. An entry the
reviewer did not name keeps its walk boundary as drawn.

This reverses the 3 Dec position (`rule` everywhere), and the reason it can:
the rule's advantage was robustness to anchor wander, and the RT map now
removes the wander. On the 26 agreeing entries the two windows differ by
0.1-0.5 percentage points of replicate CV in either direction, so neither is
measurably better -- but the walk tracks the actual peak, which means a
boundary adjustment on a panel is a statement about the chromatography rather
than a nudge to an arbitrary constant. `rule_area` stays in the output so the
switch is auditable rather than a silent change of number.

Each override records BOTH the delta the reviewer asked for AND the walk
boundary it was asked against. If a re-fit moves the walk, the override is
stamped `override_stale=yes` and the run prints a warning: a delta silently
re-applied to a different boundary is the vetting-invalidation failure mode
that `anchors_curated` guards with a sha256, and the same discipline applies
here.

BOUNDARIES LIVE IN REFERENCE-RT SPACE
--------------------------------------
A custom boundary is stored as `lo_min`/`hi_min` on the **reference** axis and
mapped into each run through that run's RT map, exactly like the centre. Store
them per run instead and you would be hand-correcting drift that the map
already handles, 18 times over, and the boundary would stop meaning anything
when a run is added.

This also means the overlay is honest: traces are drawn **aligned**, each run
shifted by its own offset at this entry's anchor, so the boundary you draw is
the boundary every run gets.

BACKGROUND: NOT SUBTRACTED (reviewer, 5 Dec 2026)
--------------------------------------------------
`--baseline none` is the default and the production setting: the reported
area is the **raw integral between the boundaries**. The ring background is
still measured and reported per (entry, run) as `ring_background`, so the
size of the floor inside each number stays visible -- it is just not removed.

Two consequences, stated because they change how the output reads:

1. **A no-ATP channel will not read zero.** It reads the integrated floor.
   ATP dependence must therefore be judged as a RATIO against that floor,
   not as "absent vs present". Under subtraction a true zero was attainable;
   it is not here.
2. **Every area is positive**, since raw intensities are non-negative. The
   trapezoid is still computed signed, but the property it was guarding --
   that no-ATP noise must not bias areas positive -- no longer holds, because
   nothing is subtracted for the noise to be measured against.

`--baseline ring` restores the previous behaviour (median of a 1.0-3.0 min
ring either side, same channels, subtracted) for comparison.

**The walk BOUNDARY still uses the ring baseline, and must.** "2 % of height
above baseline" is a statement about peak SHAPE, and with no baseline the
walk would keep stepping outward while the trace sat above 2 % of the
absolute apex -- on any trace with a floor that runs to the search limit.
Boundary-finding and integration are different operations and the baseline
belongs to only one of them.

FOCUSED-INTEGRATION ENTRIES
----------------------------
Entries flagged `focused_integration` in the curated table are the reason this
script exists. They are drawn FIRST, their `focused_note` is printed on the
panel, and their row in the worksheet is pre-marked `needs_custom`. Their
`rule` area is computed but must not be reported as production.

Self-contained single file: `RTMap`/`pava` are duplicated from
`06_rt_alignment.py`, and the trace reader likewise, rather than factored into a
shared module, so every file can be read and run on its own. Any change to the
alignment maths must be made in both.

Usage
-----
    python pipeline/07_integrate.py --protease AspN
    python pipeline/07_integrate.py --protease trypsin --self-test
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

# ---------------------------------------------- reviewer boundary overrides
# Hand adjustments to the walk boundary, under the rule that reviewer
# decisions live in a hardcoded table in the script rather than in an edited
# TSV, so the result is reproducible and carries its rationale.
#
# Each edge is set independently, by whichever of these is present:
#   d_lo  / d_hi    a SHIFT from the fitted walk edge, signed (negative =
#                   earlier). Use when the reviewer said "move it 0.1 left".
#   abs_lo/ abs_hi  an ABSOLUTE reference-axis minute. Use when the reviewer
#                   named a time ("bring the right edge in to ~12.0").
#   neither         that edge keeps the fitted walk value.
# `abs_` wins if both are given for one edge.
#
#   as_reviewed   the walk (lo, hi) the reviewer was looking at. Checked on
#                 every run; a mismatch stamps `override_stale=yes` rather
#                 than silently re-applying a delta to a different edge.
#
# Key: (protease, modified_sequence, precursor_charge).
BOUNDARY_OVERRIDES: dict[tuple[str, str, int], dict] = {
    # ------------------------------------------------------------- trypsin
    ("trypsin", "LC[UNIMOD:4]VLHEK", 2): {
        "d_lo": 0.0, "d_hi": +0.100,
        "as_reviewed": (18.6962, 18.9662),
        "panel": "int_03_LCcamVLHEK_2.png",
        "reviewer": "JE", "date": "2026-12-04",
        "rationale": (
            "Reviewer, panel trypsin 3, SECOND pass: 'keep the integration "
            "window the same width but move the whole window to the right "
            "~0.1 min.' The window drawn on the reviewed panel was the "
            "4 Dec override 18.5962-18.9662 (width 0.370), so shifting that "
            "right by 0.1 gives 18.6962-19.0662 -- which is the fitted walk "
            "left edge plus 0.1 on the right. SUPERSEDES the 4 Dec -0.100 "
            "left extension: that was made to catch a run still rising at "
            "~18.62, and this decision gives that up in favour of the "
            "right-hand tail. Both edges cannot be had at a fixed width."),
    },
    ("trypsin", "EIFTGVEY[UNIMOD:21]SSC[UNIMOD:4]DTIAK", 2): {
        "d_lo": -0.050, "d_hi": +0.100,
        "as_reviewed": (38.0457, 38.1600),
        "panel": "int_12_EIFTGVEYphSSCcamDTIAK_2.png",
        "reviewer": "JE", "date": "2026-12-04",
        "rationale": (
            "Reviewer, panel trypsin 12 (pY937), two passes. Right edge "
            "+0.100 (4 Dec): measured on the four strongest runs, the "
            "summed trace descends monotonically from 1307 at the walk's "
            "right edge (38.160) to the ~103 ring baseline by ~38.26 and is "
            "noise beyond; +0.1 adds 41 of area (+20 %), +0.2 only 7 more. "
            "Left edge -0.050 (5 Dec): 'bring the left boundary to the left "
            "~0.05 min' -- the walk's left edge at 38.0457 already sits at "
            "~660 counts on a rising front (baseline ~103), so the leading "
            "edge was being clipped; 37.9957 reaches back to 38.006 (92 "
            "counts), i.e. baseline. Also the resolution of this entry's "
            "auto flag (median apex snr 4.4 < 10): the walk was not "
            "latching onto noise, it was truncating a real peak both ends."),
    },
    # ---------------------------------------------------------------- AspN
    ("AspN", "DPHTY[UNIMOD:21]E", 1): {
        "abs_lo": 9.4187, "abs_hi": 10.2431,
        "as_reviewed": (9.4187, 10.3931),
        "panel": "int_01_DPHTYphE_1.png",
        "reviewer": "JE", "date": "2026-12-04",
        "rationale": (
            "Reviewer, panel AspN 1, two passes. (a) 'bring the right "
            "boundary in 0.2 min': the walk ran 0.974 min wide on a weak "
            "entry (median apex snr 13.8) -- far wider than this gradient's "
            "peaks -- so its right half was accumulating baseline rather "
            "than peak. (b) then 'move the right boundary over to the right "
            "0.05 min' -> 10.2431, after the curated ion set (y5,y4,y3,b3) "
            "roughly doubled this entry's apex S/N to 28.0 and made the "
            "peak's right shoulder legible where it had not been."),
    },
    ("AspN", "DPHTY[UNIMOD:21]E", 2): {
        "abs_lo": 9.4187, "abs_hi": 10.300,
        "as_reviewed": (9.4187, 10.8505),
        "panel": "int_02_DPHTYphE_2.png",
        "reviewer": "JE", "date": "2026-12-04",
        "rationale": (
            "Reviewer, panel AspN 2: 'move the right boundary in to approx "
            "10.3 min.' The walk ran 1.432 min wide at median apex snr 6.8 "
            "-- it had latched onto the noise floor, not a peak edge. 10.30 "
            "also brings this form's window close to its 1+ partner's "
            "(10.19), which matters because the two are the same species at "
            "two charges and should be integrated over the same elution."),
    },
    ("AspN", "DPHTYE", 2): {
        "abs_lo": 11.4193, "abs_hi": 12.000,
        "as_reviewed": (11.4193, 13.1211),
        "panel": "int_03_DPHTYE_2.png",
        "reviewer": "JE", "date": "2026-12-04",
        "rationale": (
            "Reviewer, panel AspN 3, flagged IMPORTANT: 'right now we are "
            "integrating later garbage, move the right boundary in (to the "
            "left) to ~12 min. This should clean things up a lot.' The walk "
            "ran 1.702 min wide at median apex snr 6.3 and reached 13.12, "
            "which is on top of the 13.4-13.6 interferent this project has "
            "repeatedly had to separate from the real ~11.5-11.6 locus "
            "(see the DPHTYE RT history). Cutting at 12.00 excludes it."),
    },
    ("AspN", "DTHKSEIAHRFK", 3): {
        "d_lo": -0.200, "abs_hi": 12.200,
        "as_reviewed": (11.7181, 12.8572),
        "panel": "int_04_DTHKSEIAHRFK_3.png",
        "reviewer": "JE", "date": "2026-12-04",
        "rationale": (
            "Reviewer, panel AspN 4: 'move the left boundary to the left "
            "0.2 min and the right boundary to the left (12.2 min) to just "
            "capture this entire first peak.' REVERSES the 3 Dec decision "
            "to use a WIDE 11.5-12.8 window spanning both modes of this "
            "peptide's bimodal elution. Justified by the aligned traces: "
            "every one of the 18 runs now apexes at 11.72-11.95, i.e. in "
            "mode 1, and what remains at 12.0-12.3 is a small satellite "
            "(2-25 % of each run's main peak) that varies run to run. "
            "Including it adds run-dependent signal to a quant number. The "
            "left extension is load-bearing: 90s_rep3 loses 18.5 % of its "
            "area off the old left edge and 60min_rep1 loses 8.9 %."),
    },
    ("AspN", "DTIAKIST", 2): {
        "d_lo": 0.0, "d_hi": +0.100,
        "as_reviewed": (25.1302, 25.3818),
        "panel": "int_08_DTIAKIST_2.png",
        "reviewer": "JE", "date": "2026-12-04",
        "rationale": (
            "Reviewer, panel AspN 8, asked to confirm before acting: are "
            "the two right-hand peaks a misalignment or a second species? "
            "MEASURED: a misalignment. 16 of 18 runs apex within 0.022 min "
            "of the consensus; noATP_rep1 sits +0.075 and 6min_rep3 +0.128 "
            "to the right, and each has exactly ONE main maximum, so it is "
            "this peptide displaced, not a co-eluting species. 6min_rep3 is "
            "the worst-aligned AspN run overall (residuals to +-0.34 on "
            "other anchors). +0.100 on the right recovers both. The LEFT "
            "edge is deliberately NOT moved: the left-hand interference the "
            "reviewer saw is real but confined to 6min_rep3 alone (two "
            "maxima at 24.879/24.959, ~36 % of that run's peak height, "
            "absent from all 17 others), and the current left edge already "
            "excludes it -- widening left would pull it in."),
    },
    ("AspN", "DETYVPKAF", 1): {
        "d_lo": -0.200, "d_hi": +0.200,
        "as_reviewed": (38.6846, 39.0231),
        "panel": "int_10_DETYVPKAF_1.png",
        "reviewer": "JE", "date": "2026-12-04",
        "rationale": (
            "Reviewer, panel AspN 10: 'move the left boundary left ~0.2 min "
            "to capture the front of the peak and the right boundary right "
            "~0.2 min', suspecting an alignment problem. MEASURED: the "
            "alignment is sound here -- all 18 aligned apexes fall within "
            "0.027 min of each other and 95.5-98.6 % of each run's area is "
            "already inside the walk window. The two extensions are not "
            "symmetric in value: the right one captures a real tail (1.1-"
            "2.9 % per run), the left one gains essentially nothing (0.0 % "
            "of area sits left of the walk edge in every run). Applied as "
            "asked -- on a 1e6-3e6 count peak a wider window costs nothing "
            "-- but the left extension should not be read as a fix for "
            "anything. Note 60min_rep1 carries a genuine shoulder at 38.879 "
            "at ~55 % of its main peak, which both windows include."),
    },
}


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
    if not path.exists():
        raise SystemExit(f"error: {path} not found.")
    return list(csv.DictReader(
        [l for l in path.read_text().splitlines() if not l.startswith("#")],
        delimiter="\t"))


def tp_of(run: str) -> str:
    m = re.match(r"xic_(.+)_rep(\d+)$", run)
    return m.group(1) if m else run


def tp_key(run: str) -> tuple[int, int]:
    m = re.match(r"xic_(.+)_rep(\d+)$", run)
    if not m:
        return (len(TP_ORDER), 0)
    tp, rep = m.group(1), int(m.group(2))
    return (TP_ORDER.index(tp) if tp in TP_ORDER else len(TP_ORDER), rep)


def ion_label(ion_type: int, position: int, length: int, fz: int = 1) -> str:
    """`position` is a 0-BASED BOND INDEX, not an ion number."""
    if ion_type == 1:
        name = f"b{position + 1}"
    elif ion_type == 4:
        name = f"y{length - 1 - position}"
    else:
        name = f"t{ion_type}p{position}"
    return name if fz == 1 else f"{name}({fz}+)"


# ------------------------------------------------- the map (dup: aligner)
def pava(y: np.ndarray) -> np.ndarray:
    y = np.asarray(y, float)
    n = len(y)
    val = y.copy()
    blocks = [[i] for i in range(n)]
    i = 0
    while i < len(blocks) - 1:
        a, b = blocks[i], blocks[i + 1]
        if np.mean(val[a]) <= np.mean(val[b]):
            i += 1
            continue
        merged = a + b
        val[merged] = np.mean(val[merged])
        blocks[i:i + 2] = [merged]
        if i > 0:
            i -= 1
    out = np.empty(n)
    for blk in blocks:
        out[blk] = np.mean(val[blk])
    return out


class RTMap:
    """Reference RT -> this run's RT, by interpolating OFFSETS."""

    def __init__(self, ref, off, global_off, radius=8.0, min_local=2):
        order = np.argsort(np.asarray(ref, float))
        self.ref = np.asarray(ref, float)[order]
        self.offset = np.asarray(off, float)[order]
        self.global_offset = float(global_off)
        self.radius, self.min_local = radius, min_local

    def _raw(self, x: float) -> float:
        if not len(self.ref):
            return x
        if x <= self.ref[0]:
            return x + self.offset[0]
        if x >= self.ref[-1]:
            return x + self.offset[-1]
        return x + float(np.interp(x, self.ref, self.offset))

    def predict(self, x: float) -> tuple[float, str]:
        if not len(self.ref):
            return (x, "no_anchor")
        if x < self.ref[0] or x > self.ref[-1]:
            return (self._raw(x), "extrapolated")
        if int(np.sum(np.abs(self.ref - x) <= self.radius)) < self.min_local:
            return (x + self.global_offset, "sparse_global")
        return (self._raw(x), "interpolated")

    def offset_at(self, x: float) -> float:
        return self.predict(x)[0] - x


def load_maps(proj: Path, prot: str) -> dict:
    rows = read_tsv(proj / "rt_alignment" / f"rt_map_{prot}.tsv")
    by: dict = {}
    for r in rows:
        by.setdefault(r["run"], []).append(r)
    out = {}
    for rn, rs in by.items():
        out[rn] = RTMap([float(r["knot_reference_rt_min"]) for r in rs],
                        [float(r["knot_offset_min"]) for r in rs],
                        float(rs[0]["global_offset_min"]))
    return out


# ------------------------------------------------------------ integration
SEC_PER_MIN = 60.0      # areas are intensity x seconds; see integrate()

def integrate(g: np.ndarray, s: np.ndarray, lo: float, hi: float,
              ring_lo: float, ring_hi: float,
              subtract: bool = False) -> tuple[float, float, float]:
    """(trapezoid area, ring background, apex height above that background).

    `subtract=False` (the production setting since 4 Dec 2026) integrates the
    RAW trace between the boundaries. The ring background is still measured
    and returned, so its size is reportable, but it is not removed.

    The ring is OUTSIDE the window, so the measured background does not move
    when the window width changes.

    UNITS: the area is intensity x SECONDS. The reference axis `g` is in
    minutes, so the trapezoid is multiplied by `SEC_PER_MIN`. This matters
    only for the absolute magnitude -- every ratio, CV and fold change is
    scale-free -- but intensity x seconds is the convention used by the
    companion analyses these areas are compared against. Integrating in
    minutes made them 60x smaller than every comparable table for no reason.
    Corrected 4 Dec 2026.
    The background and apex are intensities and are NOT scaled.
    """
    win = (g >= lo) & (g <= hi)
    ring = ((np.abs(g - 0.5 * (lo + hi)) > ring_lo)
            & (np.abs(g - 0.5 * (lo + hi)) <= ring_hi))
    base = float(np.median(s[ring])) if ring.sum() >= 3 else 0.0
    if win.sum() < 2:
        return (0.0, base, 0.0)
    v = s[win] - (base if subtract else 0.0)
    return (float(np.trapezoid(v, g[win])) * SEC_PER_MIN, base,
            float(s[win].max() - base))


def walk_bounds(g: np.ndarray, s: np.ndarray, centre: float, base: float,
                frac: float, max_half: float) -> tuple[float, float, str]:
    """Walk out from the apex near `centre` to `frac` of its height.

    Returns the project's 2 %-of-height BASE width convention at frac=0.02.
    """
    near = np.abs(g - centre) <= max_half
    if not near.any():
        return (centre - 0.4, centre + 0.4, "no_data")
    idx = np.where(near)[0]
    j = idx[int(np.argmax(s[idx]))]
    peak = float(s[j] - base)
    if peak <= 0:
        return (centre - 0.4, centre + 0.4, "no_peak")
    thr = base + frac * peak
    i = j
    while i > 0 and s[i] > thr and (g[j] - g[i]) < max_half:
        i -= 1
    k = j
    while k < len(g) - 1 and s[k] > thr and (g[k] - g[j]) < max_half:
        k += 1
    note = "ok"
    if (g[j] - g[i]) >= max_half or (g[k] - g[j]) >= max_half:
        note = "hit_search_limit"
    return (float(g[i]), float(g[k]), note)


def strip_mods(ms: str) -> str:
    return re.sub(r"\[[^\]]*\]", "", ms)


def label_to_channel(label: str, length: int) -> tuple[int, int]:
    """Conventional ion name -> (ion_type, 0-based bond position).

    `ION_SETS` is written in CONVENTIONAL names (b2, y3) because that is what
    a reviewer reads off a butterfly. The extraction and `scores_*.tsv`
    `quant_ions` both use the 0-based bond index instead, where `y3` means
    position 3 and therefore the ion conventionally called y(L-1-3). Writing
    the table in the raw convention would make every entry silently mean a
    different ion than it appears to.
    """
    n = int(label[1:])
    if label[0] == "b":
        return (1, n - 1)
    if label[0] == "y":
        return (4, length - 1 - n)
    raise ValueError(f"not a b/y ion label: {label}")


# ------------------------------------------------- reviewer ion-set choices
# REVIEWER POLICY, 5 Dec 2026: pick the STRONGEST and CLEANEST channels.
# Shared-with-the-other-form is explicitly NOT a disqualifier -- these are
# targeted methods filtered at the precursor, so a fragment shared with a
# form that is 40 Th away in the isolation window cannot leak into it.
# Selection is therefore on S/B and share of signal only, measured on
# per-ion evidence panels at curation (Gate 2); the `site`/`shared` annotation
# is kept as information and not used as a criterion.
#
# Conventional ion names. Key: (protease, modified_sequence, charge).
ION_SETS: dict[tuple[str, str, int], dict] = {
    ("AspN", "DPHTYE", 2): {
        "ions": ["y1", "b4", "b3", "y3", "y5", "b5"],
        "reviewer": "JE", "date": "2026-12-04",
        "rationale": (
            "Strongest-and-cleanest, measured over 18 runs: y1 100 %, b4 "
            "38 % (S/B 7.2), b3 25 %, y3 22 % (S/B 3.5), b5 12 % (S/B 6.1), "
            "y5 9 % (S/B 7.4). DROPPED: b2 (S/B 0.7 -- the documented "
            "212.9 interferent that ramps at 12.0-12.5), y2 (S/B 2.5) and "
            "y4 (S/B 1.9). b3 is kept despite S/B 2.3 because it is 25 % of "
            "signal and shares the ladder position used on the pY forms; "
            "flagged as the weakest member of this set."),
    },
    ("AspN", "DPHTY[UNIMOD:21]E", 2): {
        "ions": ["y1", "b4", "b3", "b5", "y3", "y4", "y5"],
        "reviewer": "JE", "date": "2026-12-04",
        "rationale": (
            "Strongest-and-cleanest over the 6 ATP-rich runs: y1 100 %, b4 "
            "69 % (S/B 10.5), b3 56 % (S/B 3.4), b5 39 % (S/B 15.7), y3 "
            "22 % (S/B 4.0), y4 8 % (S/B 4.5), y5 7 % (S/B 8.3). DROPPED: "
            "b2 only (S/B 1.1, 2.3 % of signal) and y2 (S/B 1.6). Shared "
            "ions retained per the 5 Dec policy. KNOWN CAVEAT, not a "
            "rejection: in the no-ATP blanks b3 is the base peak at an "
            "absolute level ~35 % of its ATP-rich level, so this channel "
            "carries a floor that does not come from the phosphopeptide."),
    },
    ("AspN", "DPHTY[UNIMOD:21]E", 1): {
        "ions": ["y5", "y4", "y3", "b3"],
        "reviewer": "JE", "date": "2026-12-04",
        "rationale": (
            "The cleanest of the three Y602 forms and the one that beats "
            "its degeneracy ceiling by the widest margin (cosine 0.920 vs "
            "0.677). y5 100 % (S/B 11.7), y4 56 % (S/B 7.9), y3 19 % (S/B "
            "7.6), b3 7 % (S/B 4.7). DROPPED: y1 and b2 (both < 2 % of "
            "signal), y2 (S/B 2.2), b4 (S/B 2.8), b5 (S/B 1.7). Those five "
            "are 17 % of the ladder and would contribute mostly floor."),
    },
}


# ------------------------------------------- generic ion sets, reviewed
# A focused_integration entry normally has to carry a CURATED ion set before
# its area may be reported, because what flagged it was the ion set. This
# table is the other way a focused entry closes Gate 2: the reviewer looked
# at the generic Prosit top-6 and accepted it as-is. Recorded here rather
# than by clearing focused_integration, so the panel and the window
# rationale stay attached and the acceptance is dated and attributable.
GENERIC_ION_SET_ACCEPTED: dict[tuple[str, str, int], dict] = {
    ("AspN", "DTHKSEIAHRFK", 3): {
        "reviewer": "JE", "date": "2026-12-04",
        "rationale": (
            "Reviewer, 4 Dec: 'DTHKSEIAHRFK 3+ is fine to use prosit.' This "
            "entry was flagged focused_integration for its WINDOW -- the "
            "bimodal elution, resolved by integrating mode 1 only "
            "(11.5181-12.2000) -- not for its ion set. The ion evidence "
            "supports that: 14 of 20 extracted channels are usable, mode 1 "
            "scores cosine 0.948 against Prosit, and the generic top-6 are "
            "all drawn from those 14. Unlike the DPHTYE family there is no "
            "contaminated channel to drop, so a curated set would restate "
            "the generic one. Gate 2 closed on the generic set."),
    },
}

# Keys every decision-table entry must carry. Both tables are hand-edited,
# so an incomplete entry is a question of when, not if -- and before this
# check a missing `panel` surfaced as a bare KeyError from the rationale
# writer ~500 lines after the table was read, with nothing naming the
# entry at fault. Surfaced by validate_quant.py.
_OV_REQUIRED = ("as_reviewed", "panel", "reviewer", "date", "rationale")
_ION_REQUIRED = ("ions", "reviewer", "date", "rationale")


def check_decision_tables() -> None:
    """Refuse to run on an incomplete BOUNDARY_OVERRIDES / ION_SETS entry,
    naming the entry and the missing field."""
    for k, ov in BOUNDARY_OVERRIDES.items():
        miss = [f for f in _OV_REQUIRED if f not in ov]
        if miss:
            raise SystemExit(f"BOUNDARY_OVERRIDES {k}: missing {miss}")
        if not any(f in ov for f in ("abs_lo", "abs_hi", "d_lo", "d_hi")):
            raise SystemExit(f"BOUNDARY_OVERRIDES {k}: no edge given -- "
                             f"need abs_lo/abs_hi or d_lo/d_hi")
        if len(tuple(ov["as_reviewed"])) != 2:
            raise SystemExit(f"BOUNDARY_OVERRIDES {k}: as_reviewed must be "
                             f"(lo, hi)")
    for k, iv in ION_SETS.items():
        miss = [f for f in _ION_REQUIRED if f not in iv]
        if miss:
            raise SystemExit(f"ION_SETS {k}: missing {miss}")
        if not iv["ions"]:
            raise SystemExit(f"ION_SETS {k}: empty ion list")
    for k, gv in GENERIC_ION_SET_ACCEPTED.items():
        miss = [f for f in ("reviewer", "date", "rationale") if f not in gv]
        if miss:
            raise SystemExit(f"GENERIC_ION_SET_ACCEPTED {k}: missing {miss}")
        if k in ION_SETS:
            raise SystemExit(f"GENERIC_ION_SET_ACCEPTED {k}: this entry also "
                             f"has a curated ION_SETS entry -- pick one")


def ion_set_for(prot: str, k: tuple[str, int],
                fallback: str) -> tuple[set, str, str]:
    """(channels, source, label-list) for one entry."""
    ov = ION_SETS.get((prot, k[0], k[1]))
    length = len(strip_mods(k[0]))
    if ov is not None:
        chans = {label_to_channel(x, length) for x in ov["ions"]}
        return (chans, "reviewer_ion_set", ",".join(ov["ions"]))
    chans = set()
    for tok in fallback.split(","):
        tok = tok.strip()
        if tok and tok[0] in "by":
            chans.add((1 if tok[0] == "b" else 4, int(tok[1:])))
    labs = ",".join(sorted(ion_label(a, b, length) for a, b in chans))
    src = ("prosit_top6_accepted"
           if (prot, k[0], k[1]) in GENERIC_ION_SET_ACCEPTED
           else "prosit_top6")
    return (chans, src, labs)


def final_bounds(prot: str, k: tuple[str, int], wlo: float, whi: float,
                 tol: float = 0.001) -> tuple[float, float, str, str]:
    """Apply any reviewer override to the fitted walk boundary.

    Returns (lo, hi, source, stale). `source` is `walk` or
    `reviewer_override`; `stale` is "yes" when the fitted walk has moved away
    from the boundary the override was reviewed against, in which case the
    delta is still applied but every output says so. Refusing outright would
    block the whole run on one entry; stamping it keeps the number visible
    and marked.
    """
    ov = BOUNDARY_OVERRIDES.get((prot, k[0], k[1]))
    if ov is None:
        return (wlo, whi, "walk", "")
    rlo, rhi = ov["as_reviewed"]
    # An entry whose BOTH edges are absolute does not depend on the walk at
    # all, so a moved walk cannot silently change it and staleness does not
    # apply. Staleness is about a delta being re-applied to a different base.
    pinned = "abs_lo" in ov and "abs_hi" in ov
    stale = ("" if pinned
             else ("yes" if (abs(wlo - rlo) > tol or abs(whi - rhi) > tol)
                   else ""))
    lo = ov["abs_lo"] if "abs_lo" in ov else wlo + ov.get("d_lo", 0.0)
    hi = ov["abs_hi"] if "abs_hi" in ov else whi + ov.get("d_hi", 0.0)
    if hi <= lo:
        raise SystemExit(f"BOUNDARY_OVERRIDES {(prot, k[0], k[1])}: "
                         f"inverted window [{lo:.4f}, {hi:.4f}]")
    return (float(lo), float(hi), "reviewer_override", stale)


# ----------------------------------------------------------------- traces
def load_traces(proj: Path, prot: str, targets: dict, qi: dict,
                half: float, prot_name: str = "") -> tuple[dict, list[str], dict]:
    """{(ms,z): {run: (ref_grid, summed, precursor)}} on the ALIGNED axis."""
    prot_name = prot_name or prot
    maps = load_maps(proj, prot)
    runs = sorted((d for d in (proj / "extraction_cal" / prot).iterdir()
                   if d.is_dir() and (d / "xic_trace.parquet").exists()),
                  key=lambda d: tp_key(d.name))
    out: dict = {k: {} for k in targets}
    ions: dict = {}
    ms_set = sorted({k[0] for k in targets})
    for rd in runs:
        t = pq.read_table(rd / "xic_trace.parquet",
                          columns=["modified_sequence", "precursor_charge",
                                   "level", "rt", "ion_type", "position",
                                   "fragment_charge", "intensity"])
        t = t.filter(pc.is_in(t["modified_sequence"],
                              value_set=pa.array(ms_set)))
        if t.num_rows == 0:
            continue
        d = {c: t.column(c).to_numpy(zero_copy_only=False)
             for c in t.column_names}
        m = maps.get(rd.name)
        for k, ref in targets.items():
            off = m.offset_at(ref) if m else 0.0
            sel = ((d["modified_sequence"] == k[0])
                   & (d["precursor_charge"] == k[1]))
            if not sel.any():
                continue
            rt = d["rt"][sel] / 60.0 - off          # -> reference axis
            lvl = d["level"][sel].astype(int)
            # MS1 rows carry NULL ion_type/position. Casting NaN to int gives
            # an arbitrary large negative, which could in principle collide
            # with a real (ion_type, position) pair -- substitute a sentinel
            # that cannot match instead of casting blind.
            ion = np.nan_to_num(d["ion_type"][sel].astype(float),
                                nan=-1.0).astype(int)
            pos = np.nan_to_num(d["position"][sel].astype(float),
                                nan=-1.0).astype(int)
            it = d["intensity"][sel]
            want, _src, _labs = ion_set_for(prot_name, k, qi.get(k, ""))
            ions[k] = want
            keep = (np.abs(rt - ref) <= half)
            f2 = (lvl == 2) & keep
            km = np.zeros(len(rt), bool)
            for (i_, q_) in want:
                km |= ((ion == i_) & (pos == q_))
            f2 &= km
            if not f2.any():
                continue
            g = np.unique(rt[f2])
            s = np.bincount(np.searchsorted(g, rt[f2]), weights=it[f2],
                            minlength=len(g))
            m1 = (lvl == 1) & keep
            if m1.any():
                g1 = np.unique(rt[m1])
                s1 = np.bincount(np.searchsorted(g1, rt[m1]),
                                 weights=it[m1], minlength=len(g1))
                p = np.interp(g, g1, s1, left=0.0, right=0.0)
            else:
                p = np.zeros_like(s)
            out[k][rd.name] = (g, s, p)
        del t, d
    return out, [r.name for r in runs], ions


# -------------------------------------------------------------- self test
def self_test() -> int:
    g = np.linspace(10.0, 14.0, 801)
    base, amp, mu, sg = 50.0, 1000.0, 12.0, 0.05
    s = base + amp * np.exp(-0.5 * ((g - mu) / sg) ** 2)
    ok = 0

    # --baseline ring: the planted background is removed exactly
    a, b, h = integrate(g, s, mu - 0.4, mu + 0.4, 1.0, 3.0, subtract=True)
    assert abs(b - base) < 1e-6, b
    ok += 1
    exact = amp * sg * np.sqrt(2 * np.pi) * SEC_PER_MIN
    assert abs(a - exact) / exact < 0.01, (a, exact)
    ok += 1
    assert abs(h - amp) / amp < 0.01, h
    ok += 1
    # --baseline none (PRODUCTION): the raw integral keeps the floor, and
    # the floor's contribution is exactly base x window width
    araw, braw, hraw = integrate(g, s, mu - 0.4, mu + 0.4, 1.0, 3.0)
    assert abs(braw - base) < 1e-6, "background still MEASURED when not subtracted"
    assert abs(hraw - h) < 1e-6, "apex is still quoted over background"
    floor_contrib = base * 0.8 * SEC_PER_MIN       # height x width x unit
    assert abs((araw - a) - floor_contrib) / floor_contrib < 0.01, (araw, a)
    assert araw > a, "raw must exceed subtracted on a positive floor"
    ok += 1
    # ...so with no subtraction a flat blank integrates its floor, not zero
    flat = np.full_like(g, base)
    ablank, _, _ = integrate(g, flat, mu - 0.4, mu + 0.4, 1.0, 3.0)
    assert abs(ablank - floor_contrib) / floor_contrib < 0.01, ablank
    assert integrate(g, flat, mu - 0.4, mu + 0.4, 1.0, 3.0,
                     subtract=True)[0] < 1e-6, "subtracted blank must be 0"
    ok += 1
    # measured background must NOT move with window width -- the point of a ring
    _, b2, _ = integrate(g, s, mu - 0.15, mu + 0.15, 1.0, 3.0)
    assert abs(b2 - b) < 1e-9, (b, b2)
    ok += 1
    # 2 %-of-height base width ~= 2.4x FWHM for a Gaussian
    lo, hi, note = walk_bounds(g, s, mu, base, 0.02, 1.0)
    assert note == "ok", note
    fwhm = 2.0 * np.sqrt(2.0 * np.log(2.0)) * sg
    assert 2.2 < (hi - lo) / fwhm < 2.6, ((hi - lo) / fwhm)
    ok += 1
    # signed: pure noise about zero must not integrate positive
    rng = np.random.default_rng(0)
    n = rng.normal(0.0, 10.0, len(g))
    an, _, _ = integrate(g, n, mu - 0.4, mu + 0.4, 1.0, 3.0)
    assert abs(an) < 5.0 * SEC_PER_MIN, an
    ok += 1
    # the map carries offsets, and inverts for display
    m = RTMap([10.0, 20.0, 40.0], [0.0, 0.3, 0.6], 0.3)
    assert abs(m.offset_at(20.0) - 0.3) < 1e-9
    assert abs(m.offset_at(5.0) - 0.0) < 1e-9, "extrapolate carries offset"
    ok += 1
    # ion labels: position is a 0-based bond index
    assert ion_label(1, 1, 10) == "b2"
    assert ion_label(4, 3, 10) == "y6"
    ok += 1
    # label_to_channel is the exact inverse of ion_label, both conventions
    for L in (6, 10, 12):
        for ity, pos in [(1, 0), (1, L - 2), (4, 0), (4, L - 2)]:
            lab = ion_label(ity, pos, L)
            assert label_to_channel(lab, L) == (ity, pos), (L, lab)
    ok += 1
    # ...and the two conventions genuinely differ, which is why it exists
    assert label_to_channel("y3", 6) == (4, 2) != (4, 3)
    ok += 1
    # a reviewer ion set replaces the top-6 and is read as CONVENTIONAL names
    chans, src, labs = ion_set_for("AspN", ("DPHTYE", 2), "y3,y1,b1")
    assert src == "reviewer_ion_set", src
    assert (4, 4) in chans, "y1 of a 6-mer is position L-2 = 4 (mz 148.060)"
    assert (1, 3) in chans, "b4 is position 3"
    assert (1, 0) not in chans, "b2 must be excluded: it is the interferent"
    assert len(chans) == 6, chans
    ok += 1
    # an entry with no override keeps the inherited set, raw-position tokens
    chans, src, _ = ion_set_for("AspN", ("NOSUCH", 2), "y3,b1")
    assert src == "prosit_top6" and chans == {(4, 3), (1, 1)}, (src, chans)
    ok += 1
    # every ION_SETS entry must name real ions of its own peptide
    for (pr, msq, zz), ov in ION_SETS.items():
        L = len(strip_mods(msq))
        for lab in ov["ions"]:
            ity, pos = label_to_channel(lab, L)
            assert 0 <= pos <= L - 2, (msq, lab, pos)
        assert len(set(ov["ions"])) == len(ov["ions"]), (msq, "duplicate ion")
        assert ov.get("reviewer") and ov.get("date") and ov.get("rationale")
    ok += 1

    # ---- reviewer boundary overrides
    # an unnamed entry keeps its walk boundary untouched
    f = final_bounds("trypsin", ("NOSUCHPEPTIDE", 2), 10.0, 11.0)
    assert f == (10.0, 11.0, "walk", ""), f
    ok += 1
    # Every override resolves to the exact window the reviewer asked for.
    # Spelled out as absolute minutes so the test states the DECISION, not
    # the arithmetic -- a sign slip in d_lo/d_hi cannot pass this.
    EXPECT = {
        ("trypsin", "LC[UNIMOD:4]VLHEK", 2): (18.6962, 19.0662),
        ("trypsin", "EIFTGVEY[UNIMOD:21]SSC[UNIMOD:4]DTIAK", 2):
            (37.9957, 38.2600),
        ("AspN", "DPHTY[UNIMOD:21]E", 1): (9.4187, 10.2431),
        ("AspN", "DPHTY[UNIMOD:21]E", 2): (9.4187, 10.3000),
        ("AspN", "DPHTYE", 2): (11.4193, 12.0000),
        ("AspN", "DTHKSEIAHRFK", 3): (11.5181, 12.2000),
        ("AspN", "DTIAKIST", 2): (25.1302, 25.4818),
        ("AspN", "DETYVPKAF", 1): (38.4846, 39.2231),
    }
    assert set(EXPECT) == set(BOUNDARY_OVERRIDES), \
        set(EXPECT) ^ set(BOUNDARY_OVERRIDES)
    for key, (elo, ehi) in EXPECT.items():
        w = BOUNDARY_OVERRIDES[key]["as_reviewed"]
        f = final_bounds(key[0], (key[1], key[2]), *w)
        assert abs(f[0] - elo) < 1e-4 and abs(f[1] - ehi) < 1e-4, (key, f)
        assert f[2] == "reviewer_override" and f[3] == "", (key, f)
    ok += 1
    # trypsin 3 was asked for as "same width, moved right": its production
    # width must equal the 4 Dec override width it was reviewed at (0.370).
    kk = ("trypsin", "LC[UNIMOD:4]VLHEK", 2)
    f = final_bounds(kk[0], (kk[1], kk[2]),
                     *BOUNDARY_OVERRIDES[kk]["as_reviewed"])
    assert abs((f[1] - f[0]) - 0.3700) < 1e-4, (f[1] - f[0])
    ok += 1
    # a fully pinned entry is immune to a moved walk, by construction
    kk = ("AspN", "DPHTYE", 2)
    f = final_bounds(kk[0], (kk[1], kk[2]), 11.0, 14.0)
    assert f[3] == "" and abs(f[0] - 11.4193) < 1e-9 \
        and abs(f[1] - 12.0) < 1e-9, f
    ok += 1
    # a moved walk is STAMPED stale, not silently re-applied
    kk = ("trypsin", "EIFTGVEY[UNIMOD:21]SSC[UNIMOD:4]DTIAK", 2)
    w = BOUNDARY_OVERRIDES[kk]["as_reviewed"]
    f = final_bounds(kk[0], (kk[1], kk[2]), w[0] + 0.05, w[1])
    assert f[3] == "yes", f
    ok += 1
    # ...and within tolerance it is not
    f = final_bounds(kk[0], (kk[1], kk[2]), w[0] + 0.0005, w[1])
    assert f[3] == "", f
    ok += 1
    # every override must name a reviewer, a date, a panel and a reason, and
    # must actually move something -- a no-op override is a record of a
    # decision that was not made.
    for key, ov in BOUNDARY_OVERRIDES.items():
        for fld in ("reviewer", "date", "panel", "rationale"):
            assert ov.get(fld), (key, fld)
        assert len(ov["as_reviewed"]) == 2, key
        rl, rh = ov["as_reviewed"]
        nl = ov["abs_lo"] if "abs_lo" in ov else rl + ov.get("d_lo", 0.0)
        nh = ov["abs_hi"] if "abs_hi" in ov else rh + ov.get("d_hi", 0.0)
        assert nh > nl, (key, nl, nh)            # not inverted
        assert (nl, nh) != (rl, rh), (key, "no-op override")
    ok += 1
    # absolute edges are taken literally, and mix with a delta on the other
    f = final_bounds("AspN", ("DPHTYE", 2), *BOUNDARY_OVERRIDES[
        ("AspN", "DPHTYE", 2)]["as_reviewed"])
    assert abs(f[1] - 12.000) < 1e-9, f
    kk = ("AspN", "DTHKSEIAHRFK", 3)
    w = BOUNDARY_OVERRIDES[kk]["as_reviewed"]
    f = final_bounds(kk[0], (kk[1], kk[2]), *w)
    assert abs(f[0] - (w[0] - 0.200)) < 1e-9, f    # delta edge
    assert abs(f[1] - 12.200) < 1e-9, f            # absolute edge
    ok += 1
    # UNIT: a flat trace of height 1 over a 0.8 min window is 48 intensity.s
    unit = integrate(g, np.ones_like(g), mu - 0.4, mu + 0.4, 1.0, 3.0)[0]
    assert abs(unit - 48.0) < 1e-6, ("areas must be intensity x SECONDS", unit)
    ok += 1
    # widening an edge over a descending tail must ADD area, never remove it
    tail = base + amp * np.exp(-0.5 * ((g - mu) / sg) ** 2)
    a_n, _, _ = integrate(g, tail, mu - 0.1, mu + 0.10, 1.0, 3.0)
    a_w, _, _ = integrate(g, tail, mu - 0.1, mu + 0.20, 1.0, 3.0)
    assert a_w > a_n, (a_n, a_w)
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
    p.add_argument("--window-min", type=float, default=0.40,
                   help="the locked rule half-width")
    p.add_argument("--boundary-frac", type=float, default=0.02,
                   help="walk-out threshold as a fraction of apex height; "
                        "0.02 is this project's 2%%-of-height BASE width")
    p.add_argument("--baseline", choices=["none", "ring"], default="none",
                   help="none (production, 5 Dec 2026): integrate the raw "
                        "trace between the boundaries. ring: subtract the "
                        "ring median first, the pre-5-Dec behaviour.")
    p.add_argument("--ring-lo", type=float, default=1.0)
    p.add_argument("--ring-hi", type=float, default=3.0)
    p.add_argument("--half-window", type=float, default=3.2,
                   help="trace half-width to load, must exceed ring-hi")
    p.add_argument("--max-half", type=float, default=1.2,
                   help="largest half-width the walk may propose")
    p.add_argument("--reviewer", default="",
                   help="stamped into pre-filled confirm_rule rows")
    p.add_argument("--date", default="")
    p.add_argument("--min-snr", type=float, default=10.0,
                   help="below this median apex snr the consensus is noise "
                        "and the walk boundary cannot be trusted")
    p.add_argument("--ratio-lo", type=float, default=0.80)
    p.add_argument("--ratio-hi", type=float, default=1.25,
                   help="walk/rule area outside [ratio-lo, ratio-hi] means "
                        "the two proposals disagree -- flag for custom")
    p.add_argument("--self-test", action="store_true")
    a = p.parse_args(argv)
    if a.self_test:
        return self_test()
    if not a.protease:
        p.error("--protease is required unless --self-test")
    check_decision_tables()
    prot, proj = a.protease, Path(a.project)
    # One directory per protease: both write int_NN_* and the numbering
    # collides otherwise.
    base = Path(a.out_dir) if a.out_dir else proj / "integration_review"
    out_dir = base / prot
    out_dir.mkdir(parents=True, exist_ok=True)

    verify_gate(proj / "scoring", prot)
    curated = read_tsv(require(proj / "scoring" / f"anchors_curated_{prot}.tsv",
                               "pipeline/05_curate_anchors.py (and ships in inputs/)"))
    targets, meta = {}, {}
    for r in curated:
        if r["verdict"].strip() not in ("accept", "override"):
            continue
        if not r["anchor_rt_min"].strip():
            continue
        k = (r["modified_sequence"], int(r["precursor_charge"]))
        targets[k] = float(r["anchor_rt_min"])
        meta[k] = r
    qi = {}
    for r in read_tsv(proj / "scoring" / f"scores_{prot}.tsv"):
        k = (r["modified_sequence"], int(r["precursor_charge"]))
        if k in targets and k not in qi and r["quant_ions"].strip():
            qi[k] = r["quant_ions"].strip()

    print(f"=== {prot}: {len(targets)} curated entries, loading traces "
          f"on the ALIGNED reference axis")
    tr, runs, ions = load_traces(proj, prot, targets, qi, a.half_window,
                                 prot)

    # ---- per entry: consensus, two proposals, per-run areas
    rows, sheet, stale_rows = [], [], []
    order = sorted(targets, key=lambda k: (
        meta[k]["focused_integration"] != "yes", targets[k]))
    for n, k in enumerate(order, 1):
        ref = targets[k]
        per = tr.get(k, {})
        if not per:
            sheet.append({"n": n, "protease": prot, "modified_sequence": k[0],
                          "precursor_charge": k[1],
                          "focused_integration": meta[k]["focused_integration"],
                          "anchor_rt_min": f"{ref:.4f}",
                          "rule_lo_min": "", "rule_hi_min": "",
                          "walk_lo_min": "", "walk_hi_min": "",
                          "final_lo_min": "", "final_hi_min": "",
                          "boundary_source": "none", "override_stale": "",
                          "quant_ions": "", "ion_set_source": "",
                          "production_ready": "no: no trace",
                          "walk_note": "no_trace", "median_apex_snr": "",
                          "walk_width_consensus_min": "",
                          "walk_width_perrun_median_min": "",
                          "jitter_inflation": "",
                          "area_ratio_walk_over_rule": "",
                          "replicate_cv_rule": "", "replicate_cv_walk": "",
                          "replicate_cv_final": "",
                          "auto_flag": "no trace in any run",
                          "verdict": "needs_custom",
                          "reviewer": "", "date": "",
                          "rationale": "No trace in any run: nothing to "
                                       "integrate and no boundary to draw."})
            continue
        grid = np.linspace(ref - a.half_window, ref + a.half_window, 1400)
        stack = np.vstack([np.interp(grid, g, s, left=0.0, right=0.0)
                           for g, s, _ in per.values()])
        cons = np.median(stack, axis=0)
        cbase = float(np.median(cons[np.abs(grid - ref) > a.ring_lo]))
        wlo, whi, wnote = walk_bounds(grid, cons, ref, cbase,
                                      a.boundary_frac, a.max_half)
        rlo, rhi = ref - a.window_min, ref + a.window_min
        flo, fhi, fsrc, fstale = final_bounds(prot, k, wlo, whi)
        if fstale:
            stale_rows.append((k, (wlo, whi),
                               BOUNDARY_OVERRIDES[(prot, k[0], k[1])]
                               ["as_reviewed"]))
        # PER-RUN width, for comparison with the consensus width.
        # The consensus is a median of imperfectly aligned traces, so its
        # width is peak width PLUS residual alignment jitter. Measuring each
        # run against its OWN apex separates the two: if the consensus is
        # much wider than the per-run median, the extra is jitter, not peak.
        pw = []
        for rn, (g, s, _) in per.items():
            bb = float(np.median(s[np.abs(g - ref) > a.ring_lo])) \
                if (np.abs(g - ref) > a.ring_lo).any() else 0.0
            l2, h2, n2 = walk_bounds(g, s, ref, bb, a.boundary_frac,
                                     a.max_half)
            if n2 == "ok":
                pw.append(h2 - l2)
        pwm = float(np.median(pw)) if pw else float("nan")
        ar, aw, af, snrs = [], [], [], []
        for rn, (g, s, _) in per.items():
            sub = a.baseline == "ring"
            a1, b1, h1 = integrate(g, s, rlo, rhi, a.ring_lo, a.ring_hi, sub)
            a2, _, _ = integrate(g, s, wlo, whi, a.ring_lo, a.ring_hi, sub)
            a3, b3, _ = integrate(g, s, flo, fhi, a.ring_lo, a.ring_hi, sub)
            ar.append(a1)
            aw.append(a2)
            af.append(a3)
            snrs.append(h1 / b1 if b1 > 0 else float("nan"))
            rows.append({"protease": prot, "run": rn, "timepoint": tp_of(rn),
                         "modified_sequence": k[0], "precursor_charge": k[1],
                         "anchor_rt_min": f"{ref:.4f}",
                         "final_area": f"{a3:.6g}",
                         "boundary_source": fsrc,
                         "rule_area": f"{a1:.6g}", "walk_area": f"{a2:.6g}",
                         "ring_background": f"{b3:.6g}",
                         "baseline_subtracted": a.baseline,
                         "apex_over_baseline": f"{h1:.6g}"})
        # Within-timepoint CV across the 3 prep replicates, under BOTH
        # windows. This is the measurement that decides whether a custom
        # boundary buys anything: for an intense peak it does not, because
        # the extra width adds only baseline-subtracted noise that is
        # negligible against the peak area.
        bytp: dict = {}
        for rn, a1v, a2v, a3v in zip(per.keys(), ar, aw, af):
            bytp.setdefault(tp_of(rn), ([], [], []))
            bytp[tp_of(rn)][0].append(a1v)
            bytp[tp_of(rn)][1].append(a2v)
            bytp[tp_of(rn)][2].append(a3v)
        cvr, cvw, cvf = [], [], []
        for _tp, (v1, v2, v3) in bytp.items():
            for v, acc in ((v1, cvr), (v2, cvw), (v3, cvf)):
                v = [x for x in v if np.isfinite(x)]
                if len(v) >= 3 and np.mean(v) > 0:
                    acc.append(float(np.std(v, ddof=1) / np.mean(v)))
        cvr_m = float(np.median(cvr)) if cvr else float("nan")
        cvw_m = float(np.median(cvw)) if cvw else float("nan")
        cvf_m = float(np.median(cvf)) if cvf else float("nan")
        mr = float(np.median(ar)) if ar else 0.0
        ratio = (float(np.median(aw)) / mr) if mr else float("nan")
        msnr = float(np.nanmedian(snrs)) if snrs else float("nan")
        sheet.append({"n": n, "protease": prot, "modified_sequence": k[0],
                      "precursor_charge": k[1],
                      "focused_integration": meta[k]["focused_integration"],
                      "anchor_rt_min": f"{ref:.4f}",
                      "rule_lo_min": f"{rlo:.4f}", "rule_hi_min": f"{rhi:.4f}",
                      "walk_lo_min": f"{wlo:.4f}", "walk_hi_min": f"{whi:.4f}",
                      "final_lo_min": f"{flo:.4f}",
                      "final_hi_min": f"{fhi:.4f}",
                      "boundary_source": fsrc, "override_stale": fstale,
                      "quant_ions": ion_set_for(prot, k, qi.get(k, ""))[2],
                      "ion_set_source": ion_set_for(prot, k, qi.get(k, ""))[1],
                      "production_ready": _production_ready(
                          meta[k], fsrc,
                          ion_set_for(prot, k, qi.get(k, ""))[1]),
                      "walk_note": wnote, "median_apex_snr": f"{msnr:.1f}",
                      "walk_width_consensus_min": f"{whi - wlo:.4f}",
                      "walk_width_perrun_median_min": ("" if pwm != pwm
                                                       else f"{pwm:.4f}"),
                      "jitter_inflation": ("" if pwm != pwm or pwm <= 0
                                           else f"{(whi - wlo) / pwm:.2f}"),
                      "area_ratio_walk_over_rule": f"{ratio:.3f}",
                      "replicate_cv_rule": ("" if cvr_m != cvr_m
                                            else f"{100*cvr_m:.1f}"),
                      "replicate_cv_walk": ("" if cvw_m != cvw_m
                                            else f"{100*cvw_m:.1f}"),
                      "replicate_cv_final": ("" if cvf_m != cvf_m
                                             else f"{100*cvf_m:.1f}"),
                      "auto_flag": _flag(
                          meta[k], msnr, ratio, wnote, whi - wlo, a),
                      "verdict": _verdict(meta[k], msnr, ratio, wnote,
                                          whi - wlo, a, fsrc),
                      "reviewer": (BOUNDARY_OVERRIDES[(prot, k[0], k[1])]
                                   ["reviewer"]
                                   if fsrc == "reviewer_override"
                                   else a.reviewer),
                      "date": (BOUNDARY_OVERRIDES[(prot, k[0], k[1])]["date"]
                               if fsrc == "reviewer_override" else a.date),
                      "rationale": _rationale(meta[k], msnr, ratio, wnote,
                                              whi - wlo, cvr_m, cvw_m, a,
                                              fsrc, k, prot)})
        draw(out_dir, n, prot, k, ref, per, grid, cons, (rlo, rhi),
             (wlo, whi), (flo, fhi, fsrc), meta[k], ions.get(k, set()),
             msnr, ratio, a)

    t1 = out_dir / f"integration_worksheet_{prot}.tsv"
    with t1.open("w", newline="") as fh:
        fh.write(f"# {prot}: integration review. Windows are on the REFERENCE "
                 f"axis and are mapped per run by rt_map_{prot}.tsv.\n"
                 f"# PRODUCTION BOUNDARY = final_lo_min..final_hi_min. "
                 f"walk = {a.boundary_frac:g}-of-height BASE width "
                 f"(~2.4x FWHM, NOT FWHM), max half {a.max_half:g} min; "
                 f"rule = +/-{a.window_min:g} min, kept for comparison only."
                 f"\n# Reviewer policy 4 Dec 2026: walk everywhere, named "
                 f"entries adjusted in BOUNDARY_OVERRIDES in the script. "
                 f"boundary_source says which applied; override_stale=yes "
                 f"means the walk moved since the override was reviewed.\n"
                 f"# BACKGROUND: --baseline {a.baseline}. "
                 + ("Areas are RAW integrals between the boundaries; "
                    "ring_background in the areas table says how large the "
                    "floor inside each one is, but it is NOT removed, so a "
                    "no-ATP channel reads its floor, not zero.\n"
                    if a.baseline == "none" else
                    "The ring median is subtracted before integrating.\n")
                 + f"# quant_ions are CONVENTIONAL names. ion_set_source "
                   f"`reviewer_ion_set` = chosen in ION_SETS in the script "
                   f"on measured S/B and share; `prosit_top6` = inherited "
                   f"from scores_{prot}.tsv.\n")
        w = csv.DictWriter(fh, list(sheet[0]), delimiter="\t")
        w.writeheader()
        w.writerows(sheet)
    t2 = out_dir / f"integration_areas_{prot}.tsv"
    with t2.open("w", newline="") as fh:
        fh.write(f"# {prot}: per (entry, run) area. `final_area` is the "
                 f"production number (walk, plus any reviewer override); "
                 f"rule_area and walk_area are kept so the 4 Dec policy "
                 f"switch is auditable. Signed trapezoid, ring baseline "
                 f"{a.ring_lo:g}-{a.ring_hi:g} min taken around the FINAL "
                 f"window.\n")
        w = csv.DictWriter(fh, list(rows[0]), delimiter="\t")
        w.writeheader()
        w.writerows(rows)

    nfoc = sum(1 for s_ in sheet if s_["focused_integration"] == "yes")
    nov = sum(1 for s_ in sheet
              if s_["boundary_source"] == "reviewer_override")
    print(f"\n  {len(sheet)} entries: {len(sheet)-nfoc-nov} on the walk "
          f"boundary as drawn, {nov} reviewer-overridden, {nfoc} focused "
          f"(needs_custom pending Gate 2)")
    print(f"\n  {'#':>3s} {'entry':40s} {'z':>2s} {'anchor':>7s} {'snr':>7s} "
          f"{'production window':>18s} {'wide':>6s} {'verdict':14s} src")
    for s_ in sheet:
        fw = (f"{s_['final_lo_min']}-{s_['final_hi_min']}"
              if s_["final_lo_min"] else "n/a")
        wide = (f"{float(s_['final_hi_min'])-float(s_['final_lo_min']):.3f}"
                if s_["final_lo_min"] else "-")
        src = {"walk": "", "reviewer_override": "OVERRIDE",
               "none": "no trace"}[s_["boundary_source"]]
        if s_["override_stale"]:
            src += " STALE"
        if s_["focused_integration"] == "yes":
            src += " FOCUSED"
        print(f"  {s_['n']:3d} {s_['modified_sequence'][:40]:40s} "
              f"{s_['precursor_charge']}+ {s_['anchor_rt_min']:>7s} "
              f"{s_['median_apex_snr'] or '-':>7s} {fw:>18s} {wide:>6s} "
              f"{s_['verdict']:14s} {src}")
    for k_, got, want in stale_rows:
        print(f"\n  !! STALE OVERRIDE  {k_[0]} {k_[1]}+ : reviewed against "
              f"walk {want[0]:.4f}-{want[1]:.4f} but the fit now gives "
              f"{got[0]:.4f}-{got[1]:.4f}. The delta was still applied and "
              f"every row is stamped override_stale=yes -- re-review the "
              f"panel and update BOUNDARY_OVERRIDES['as_reviewed'].")
    print(f"\n  wrote {t1.name}, {t2.name} and {len(sheet)} panels -> "
          f"{out_dir}")
    return 0


def _verdict(md: dict, msnr: float, ratio: float, wnote: str, width: float,
             a, src: str) -> str:
    """`use_walk` unless the entry is focused or the reviewer overrode it.

    REVIEWER POLICY, 4 Dec 2026: the walk boundary is production for every
    entry; named entries are adjusted in `BOUNDARY_OVERRIDES`; an entry the
    reviewer did not name keeps its walk boundary as drawn. This replaces the
    3 Dec `confirm_rule` default -- see THE POLICY in the module docstring for
    why the rule's robustness argument lapses once the RT map is in place.

    An auto flag alone no longer forces `needs_custom`: the reviewer worked
    every trypsin panel by eye, and on the one flagged entry (pY937, median
    apex snr 4.4) the resolution was an override, not a redraw. `needs_custom`
    is now reserved for `focused_integration` entries, whose ion set -- not
    just their window -- is still outstanding (Gate 2).
    """
    if src == "reviewer_override":
        return "custom"
    if md.get("focused_integration") == "yes":
        return "needs_custom"
    return "use_walk"


def _production_ready(md: dict, src: str, ion_src: str) -> str:
    """Whether this entry's area may be reported.

    A reviewer-set WINDOW does not by itself make a focused entry
    production: the four AspN focused entries were flagged for their ION
    SET (Gate 2, b2 blacklisted on the DPHTYE family), and that is still
    outstanding even now that their windows are drawn. Two separate
    conditions, so they get two separate columns rather than one verdict
    that quietly means both.
    """
    if src == "none":
        return "no: no trace"
    if (md.get("focused_integration") == "yes"
            and ion_src not in ("reviewer_ion_set", "prosit_top6_accepted")):
        return "no: ion set pending Gate 2"
    return "yes"


def _edge_desc(ov: dict) -> str:
    def one(side: str) -> str:
        if f"abs_{side}" in ov:
            return f"{side}->{ov[f'abs_{side}']:.4f} abs"
        d = ov.get(f"d_{side}", 0.0)
        return f"{side} {d:+.3f}" if d else f"{side} unchanged"
    return f"{one('lo')}, {one('hi')}"


def _rationale(md: dict, msnr: float, ratio: float, wnote: str, width: float,
               cvr: float, cvw: float, a, src: str, k=None,
               prot: str = "") -> str:
    if src == "reviewer_override":
        ov = BOUNDARY_OVERRIDES[(prot, k[0], k[1])]
        foc = (" Entry is focused_integration: the WINDOW is now reviewer-set "
               "but the ION SET is still pending Gate 2, so this area is not "
               "yet production."
               if md.get("focused_integration") == "yes" else "")
        return (f"custom, reviewer {ov['reviewer']} {ov['date']} on "
                f"{ov['panel']}: from walk {ov['as_reviewed'][0]:.4f}-"
                f"{ov['as_reviewed'][1]:.4f}, {_edge_desc(ov)}. "
                f"{ov['rationale']}{foc}")
    if md.get("focused_integration") == "yes":
        return (f"needs_custom: focused_integration. Its window cannot be "
                f"settled before its ion set is (Gate 2) -- "
                f"{_flag(md, msnr, ratio, wnote, width, a)}. Neither the "
                f"walk nor the rule area is production for this entry.")
    cvtxt = ("" if cvr != cvr or cvw != cvw else
             f" Replicate CV {100*cvw:.1f}% under the walk vs "
             f"{100*cvr:.1f}% under the +/-{a.window_min:g} rule -- a "
             f"difference of {100*abs(cvr-cvw):.1f} points, inside noise.")
    flagged = _flag(md, msnr, ratio, wnote, width, a)
    ftxt = (f" Auto-flagged ({flagged}) but accepted on the panel by the "
            f"reviewer." if flagged else "")
    return (f"use_walk under the 4 Dec 2026 reviewer policy: the walk "
            f"boundary was accepted as drawn on the panel "
            f"({width:.3f} min wide at {a.boundary_frac:g} of height, "
            f"median apex snr {msnr:.0f}). It agrees with the "
            f"+/-{a.window_min:g} rule to within {abs(1-ratio)*100:.0f}% of "
            f"area (walk/rule {ratio:.2f}).{cvtxt}{ftxt}")


def _flag(md: dict, msnr: float, ratio: float, wnote: str, width: float,
          a) -> str:
    """Why this entry cannot simply be confirmed on the locked rule.

    Empty string means the two proposals agree and the peak is strong -- the
    reviewer can confirm it at a glance. Anything else names the specific
    disagreement, so `needs_custom` is never an unexplained verdict.
    """
    why = []
    if md.get("focused_integration") == "yes":
        why.append("focused_integration: curated ion set / window required")
    if not np.isfinite(msnr) or msnr < a.min_snr:
        why.append(f"median apex snr {msnr:.1f} < {a.min_snr:g}: the "
                   f"consensus is noise-dominated, so the walk boundary is "
                   f"latching onto noise, not a peak")
    if np.isfinite(ratio) and not (a.ratio_lo <= ratio <= a.ratio_hi):
        why.append(f"walk/rule area {ratio:.2f} outside "
                   f"[{a.ratio_lo:g}, {a.ratio_hi:g}]: the two proposals "
                   f"disagree about what belongs in the window")
    if wnote != "ok":
        why.append(f"walk note `{wnote}`")
    if width >= 2.0 * a.max_half - 1e-6:
        why.append("walk ran to its search limit on both sides")
    return "; ".join(why)


def draw(out_dir, n, prot, k, ref, per, grid, cons, rule, walk, final, md,
         ions, msnr, ratio, a) -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(2, 1, figsize=(15.0, 9.5),
                             gridspec_kw={"height_ratios": [2.4, 1.0]})
    fig.patch.set_facecolor("white")
    ax = axes[0]
    ax.set_facecolor("white")
    cmap = plt.get_cmap("viridis")
    names = sorted(per, key=tp_key)
    for i, rn in enumerate(names):
        g, s, _ = per[rn]
        ax.plot(g, s, lw=1.0, alpha=0.75,
                color=cmap(i / max(len(names) - 1, 1)))
    ax.plot(grid, cons, lw=2.6, color="black", label="cross-run consensus")
    ax.axvspan(rule[0], rule[1], color="#2e7d32", alpha=0.10,
               label=f"rule  +/-{a.window_min:g} min (comparison only)")
    flo, fhi, fsrc = final
    moved = fsrc == "reviewer_override"
    # The walk is drawn thin and dashed only where the reviewer moved it, so
    # the panel shows what was adjusted and by how much; otherwise the walk
    # IS the production boundary and only one pair of lines is drawn.
    if moved:
        for x in walk:
            ax.axvline(x, color="#999999", lw=1.4, ls="--")
        ax.plot([], [], color="#999999", lw=1.4, ls="--",
                label=f"walk as fitted ({walk[1]-walk[0]:.3f} min)")
    for x in (flo, fhi):
        ax.axvline(x, color="#c0392b", lw=2.4, ls="-")
    ax.axvspan(flo, fhi, color="#c0392b", alpha=0.07)
    ax.plot([], [], color="#c0392b", lw=2.4, ls="-",
            label=(f"PRODUCTION {'(reviewer override)' if moved else 'walk'}"
                   f"  {fhi-flo:.3f} min wide"))
    ax.axvline(ref, color="#08519c", lw=1.6, ls=":", label="curated anchor")
    for lo, hi in ((ref - a.ring_hi, ref - a.ring_lo),
                   (ref + a.ring_lo, ref + a.ring_hi)):
        ax.axvspan(lo, hi, color="#cccccc", alpha=0.35)
    ax.plot([], [], color="#cccccc", lw=6, label="baseline ring")
    ax.set_xlim(ref - 1.6, ref + 1.6)
    foc = md["focused_integration"] == "yes"
    ttl = (f"{k[0]}  {k[1]}+   ({prot}, anchor {ref:.3f} min, "
           f"median apex snr {msnr:.0f}, walk/rule area {ratio:.2f})")
    if moved:
        ov = BOUNDARY_OVERRIDES[(prot, k[0], k[1])]
        ttl += (f"\nREVIEWER OVERRIDE {ov['reviewer']} {ov['date']}: "
                f"{_edge_desc(ov)}")
    if foc:
        ttl += "\nFOCUSED INTEGRATION — the generic result may not be reported"
    ax.set_title(ttl, fontsize=13, fontweight="bold",
                 color=("#c0392b" if (foc or moved) else "black"))
    ax.set_ylabel("summed quant-ion intensity", fontsize=12)
    ax.set_xlabel("reference retention time (min) — runs drawn ALIGNED",
                  fontsize=12)
    ax.legend(fontsize=10, frameon=False, loc="upper right")
    ax.tick_params(labelsize=11)
    ax.grid(False)
    for s_ in ("top", "right"):
        ax.spines[s_].set_visible(False)
    if foc and md.get("focused_note"):
        ax.text(0.01, 0.97, "\n".join(
            _wrap(md["focused_note"], 110)[:6]), transform=ax.transAxes,
            fontsize=8.5, va="top", ha="left", color="#c0392b")

    ax = axes[1]
    ax.set_facecolor("white")
    xs = np.arange(len(names))
    sub = a.baseline == "ring"
    ar = [integrate(*per[rn][:2], rule[0], rule[1], a.ring_lo, a.ring_hi,
                    sub)[0] for rn in names]
    af = [integrate(*per[rn][:2], flo, fhi, a.ring_lo, a.ring_hi, sub)[0]
          for rn in names]
    ax.bar(xs - 0.2, ar, width=0.4, color="#2e7d32",
           label=f"rule +/-{a.window_min:g} (comparison)")
    ax.bar(xs + 0.2, af, width=0.4, color="#c0392b", label="PRODUCTION")
    ax.set_xticks(xs)
    ax.set_xticklabels([r.replace("xic_", "") for r in names], rotation=60,
                       ha="right", fontsize=9)
    ax.axhline(0, color="black", lw=1.0)
    ax.set_ylabel("integrated area", fontsize=11)
    ax.legend(fontsize=10, frameon=False)
    ax.tick_params(labelsize=9)
    ax.grid(False)
    for s_ in ("top", "right"):
        ax.spines[s_].set_visible(False)

    stem = re.sub(r"\[UNIMOD:21\]", "ph", k[0])
    stem = re.sub(r"\[UNIMOD:4\]", "cam", stem)
    stem = re.sub(r"[^A-Za-z0-9]", "", stem)[:46]
    fig.tight_layout()
    fig.savefig(out_dir / f"int_{n:02d}_{stem}_{k[1]}.png", dpi=135,
                facecolor="white")
    plt.close(fig)


def _wrap(t: str, w: int) -> list[str]:
    out, cur = [], ""
    for word in t.split():
        if len(cur) + len(word) + 1 > w:
            out.append(cur)
            cur = word
        else:
            cur = f"{cur} {word}".strip()
    if cur:
        out.append(cur)
    return out


if __name__ == "__main__":
    raise SystemExit(main())
