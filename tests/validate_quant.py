#!/usr/bin/env python3
"""validate_quant.py -- synthetic end-to-end validation of the
EphA3 time-course quant path.

THE QUESTION THIS ANSWERS
=========================
Does the production number come out right when the WHOLE CHAIN runs, not
just when one function is tested on its own?

A production area for one (peptidoform, charge, run) is the output of a
five-stage composition:

    xic_trace.parquet
      -> rt_map_<prot>.tsv              (06_rt_alignment.py)
      -> curated anchor placed in THIS run, RT-locally
      -> ION_SETS channel selection
      -> BOUNDARY_OVERRIDES window
      -> signed trapezoid, no background subtraction

The three scripts' own `--self-test` flags are unit-level: they prove
`integrate()` recovers a planted Gaussian's area, that `label_to_channel`
maps ion names correctly, and that the eight production windows are the
numbers we think they are. All true, all useful -- and none of them
execute the chain. A bug in a HANDOFF between stages passes every one of
them, and the handoff is precisely where this project's two worst
failures happened:

  * a global-median RT offset, fitted on late-eluting normalisers, walked
    the 9.7 min pY-DPHTYE window off its peak and flattened the time
    course to nothing;
  * auto gates promoted one-ion interferent features at 11.8 / 13.6 /
    49.7 min over the real locus.

The first of those is locked in below as assertion group 1. The second is
Gate 1's job and is human by design -- see WHAT THIS DOES NOT VALIDATE.

HOW IT WORKS
============
It fabricates the three inputs both scripts read, runs the REAL scripts
on them, and asserts the outputs. Nothing is reimplemented here; the code
under test is loaded from the repo by path and called through its own
`main()`.

    extraction_cal/<prot>/<run>/xic_trace.parquet   fabricated
    scoring/anchors_proposed_<prot>.tsv             fabricated
    scoring/anchors_curated_<prot>.tsv (+ .sha256) fabricated, gate-1 valid
    scoring/scores_<prot>.tsv                       fabricated

No bundle, no Constellation, no Koina, no network, no OSC. The plan for
this validator assumed synthetic *bundles* were needed; they are not,
because the pipeline's entry point is `xic_trace.parquet`. Everything
upstream of that is Constellation's, and is validated upstream.

THE DECISION TABLES ARE SYNTHETIC, DELIBERATELY
===============================================
`BOUNDARY_OVERRIDES` and `ION_SETS` in 07_integrate.py are
monkeypatched with the small synthetic tables below rather than exercised
as they ship. The split of duties:

  * THIS file tests the MECHANISM -- that a pinned window is honoured
    exactly, that staleness fires on a re-based delta and not on a pinned
    entry, that an inverted window refuses to run, that removing a
    channel removes exactly its contribution.
  * The review script's own `EXPECT` dict tests the DECISIONS -- all
    eight production windows, as absolute minutes.

Keeping them apart means this file does not break every time a reviewer
moves a boundary, while the boundaries themselves stay asserted
somewhere. If the two tables were exercised as they ship, a window change
would turn this validator red for no reason, and a red test nobody
believes is worse than no test.

WHAT THIS DOES NOT VALIDATE
===========================
It validates that the code does what the documentation says. It does NOT
and cannot tell you:

  * that a window sits on the RIGHT PEAK. That is Gate 1, it is human by
    design, and no synthetic fixture can supply it -- the fixture knows
    where the peak is because it put it there.
  * that a Prosit prediction, a modification mass or a charge state is
    correct. Those enter upstream.
  * anything biological.

A methods section may claim the pipeline is tested end to end against
known inputs. It may not claim the peak assignments are machine-verified.

FIXTURE DESIGN
==============
Two proteases (`trypsin`, `AspN`) built from the SAME entry table, so
"one code path" is testable as equal areas from equal input. Six runs,
two timepoints x three prep replicates, named to the production pattern
`xic_<timepoint>_rep<N>` so `tp_of` / `tp_key` parse them.

`xic_60min_rep3` is the DRIFT RUN. Its retention shift is non-uniform --
+0.02 min at 10 min rising to +0.72 min by 30 min and flat above -- which
is the shape of the real AspN failure: align on the late normalisers and
the early target is 0.64 min out, far outside its own ~0.28 min walked
window.

Every channel carries a small positive floor plus mean-zero noise. The
floor is required, not decorative: the aligner defines snr as
apex / median(trace) and refuses any entry whose median is <= 0, so a
mean-zero fixture drops entries at random and quietly shortens the knot
set. Because the floor is there, an "absent" entry integrates its floor
rather than zero -- which is what the production rule (signed trapezoid,
no subtraction) actually does, and is what assertion group 3 checks.

USAGE
=====
    python -I tests/validate_quant.py              # the full pass
    python -I tests/validate_quant.py --keep       # leave the fixture on disk
    python -I tests/validate_quant.py --self-test  # the fixture builders only

Exits non-zero on the first failed assertion.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import importlib.util
import shutil
import sys
import tempfile
from pathlib import Path

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq

#: The scripts under test live in the sibling pipeline/ directory.
PIPELINE_DIR = Path(__file__).resolve().parent.parent / "pipeline"


def _load(name: str, filename: str):
    """Load a script under test by path, the house pattern for validators."""
    path = PIPELINE_DIR / filename
    if not path.exists():
        raise SystemExit(f"error: {path} not found")
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod
    spec.loader.exec_module(mod)
    return mod


ALIGN = _load("_align", "06_rt_alignment.py")
REVIEW = _load("_review", "07_integrate.py")

PROTEASES = ("trypsin", "AspN")
TIMEPOINTS = ("noATP", "60min")
REPS = (1, 2, 3)
DRIFT_RUN = "xic_60min_rep3"

SIGMA_MIN = 0.05          # ~3 s, a realistic Stellar peak sigma
SCAN_S = 1.0              # trace sampling
SPAN_MIN = 4.0            # rows written either side of each entry's RT
SEC_PER_MIN = 60.0        # production areas are intensity x SECONDS, while
                          # every planted quantity here is per MINUTE, so each
                          # closed form below carries this factor. Asserted
                          # against REVIEW.SEC_PER_MIN so the two cannot drift.
NOISE_SD = 5.0
# A POSITIVE baseline floor, per channel. Not cosmetic: the aligner defines
# snr as apex / median(trace) and refuses an entry whose median is <= 0
# (`local_apex`). A mean-zero fixture therefore drops entries at random as
# the summed median crosses zero, which silently shortened the knot set and
# left the early probe extrapolated. Real traces never have a zero median;
# the fixture must not either.
FLOOR = 30.0

# Per-run retention offset. The drift run is non-uniform; its breakpoints
# sit exactly on alignment-anchor RTs so the fitted map can reproduce the
# planted curve exactly and a recovery shortfall means a real bug.
DRIFT_KNOTS = ((10.0, 0.02), (14.0, 0.10), (20.0, 0.70),
               (30.0, 0.72), (40.0, 0.72))
FLAT_OFFSETS = {"xic_noATP_rep1": 0.00, "xic_noATP_rep2": 0.04,
                "xic_noATP_rep3": -0.03, "xic_60min_rep1": 0.02,
                "xic_60min_rep2": -0.01}

# Six fragment channels, keyed by (ion_type, RAW 0-based position) exactly
# as `xic_trace.parquet` carries them. 1 = b, 4 = y.
CHANNELS = ((4, 1), (4, 2), (4, 3), (1, 1), (1, 2), (1, 3))
FLAT_AMPS = {c: 1.0 for c in CHANNELS}
# Unequal amplitudes, so dropping a channel changes the area by a known
# amount rather than by a sixth.
GRADED_AMPS = {(4, 1): 1000.0, (4, 2): 500.0, (4, 3): 250.0,
               (1, 1): 800.0, (1, 2): 400.0, (1, 3): 200.0}

# `quant_ions` as scores_<prot>.tsv carries it: RAW positions, per the
# documented convention that "y3" there means position 3, not y3.
QUANT_IONS = "y1,y2,y3,b1,b2,b3"

# seq, z, ref_rt, role, amp_noATP, amp_60min, channel amps, pedestal
ENTRIES = (
    ("AVLTGIDSLK", 2, 10.00, "anchor",   8000.0, 8000.0, FLAT_AMPS, 0.0),
    ("GFTSVLEDAK", 2, 14.00, "anchor",   8000.0, 8000.0, FLAT_AMPS, 0.0),
    ("LTPEAVSGMK", 2, 20.00, "anchor",   8000.0, 8000.0, FLAT_AMPS, 0.0),
    ("VDSAGLTFPK", 2, 30.00, "anchor",   8000.0, 8000.0, FLAT_AMPS, 0.0),
    ("ASGLTVDEMK", 2, 40.00, "anchor",   8000.0, 8000.0, FLAT_AMPS, 0.0),
    # phospho -> the aligner refuses it anchor duty, so the probes cannot
    # define the map they are used to test. This is also what the real
    # early target is.
    ("EALGTSVDY[UNIMOD:21]K", 2, 12.00, "early_probe",
     6000.0, 6000.0, FLAT_AMPS, 0.0),
    ("TGVLSAEDY[UNIMOD:21]K", 2, 38.00, "late_probe",
     6000.0, 6000.0, FLAT_AMPS, 0.0),
    ("SLDGVAEMTK", 2, 25.00, "ratio",    2000.0, 8000.0, FLAT_AMPS, 0.0),
    ("MTEAGVLSDK", 2, 15.00, "absent_in_noATP",
     0.0, 8000.0, FLAT_AMPS, 0.0),
    ("DAVSLGTEMK", 2, 22.00, "pedestal", 8000.0, 8000.0, FLAT_AMPS, 200.0),
    ("GTSELAVDMK", 2, 28.00, "pinned",   8000.0, 8000.0, FLAT_AMPS, 0.0),
    ("TVDSEAGLMK", 2, 35.00, "stale",    8000.0, 8000.0, FLAT_AMPS, 0.0),
    ("LAVDGTSEMK", 2, 33.00, "ion_set",  8000.0, 8000.0, GRADED_AMPS, 0.0),
)
ANCHOR_ROLE = "anchor"
# Only the single-purpose entries are addressed by role; the five plain
# alignment anchors all share one role and are addressed as a group.
BY_ROLE = {e[3]: e for e in ENTRIES if e[3] != ANCHOR_ROLE}
ANCHOR_ENTRIES = tuple(e for e in ENTRIES if e[3] == ANCHOR_ROLE)

# --------------------------------------------------- synthetic decision tables
# Conventional ion labels here, raw positions in QUANT_IONS above -- the
# asymmetry is the documented one and is itself under test.
#
# For a 10-mer, label_to_channel maps y(n) -> (4, 10-1-n) and b(n) -> (1, n-1):
#   y8 -> (4, 1)   y7 -> (4, 2)   y6 -> (4, 3)
#   b2 -> (1, 1)   b3 -> (1, 2)   b4 -> (1, 3)
SYN_ION_LABELS = ["y8", "y7", "b2", "b3"]          # drops (4,3) and (1,3)
SYN_ION_KEPT = {(4, 1), (4, 2), (1, 1), (1, 2)}

PINNED_LO, PINNED_HI = 27.80, 28.25


def synthetic_tables(prot: str) -> tuple[dict, dict]:
    """(BOUNDARY_OVERRIDES, ION_SETS) for one protease. Identical in both,
    so the one-code-path comparison is like for like."""
    ov = {
        (prot, BY_ROLE["pinned"][0], 2): {
            "abs_lo": PINNED_LO, "abs_hi": PINNED_HI,
            "as_reviewed": (0.0, 0.0),      # ignored: a pinned entry
            "panel": "fixture_pinned.png",
            "reviewer": "SYNTHETIC", "date": "2026-12-04",
            "rationale": "fixture: both edges absolute, staleness must not fire",
        },
        (prot, BY_ROLE["stale"][0], 2): {
            "d_lo": -0.10, "d_hi": 0.10,
            "as_reviewed": (0.0, 0.0),      # deliberately not the real walk
            "panel": "fixture_stale.png",
            "reviewer": "SYNTHETIC", "date": "2026-12-04",
            "rationale": "fixture: a delta re-based on a moved walk must flag",
        },
    }
    ions = {
        (prot, BY_ROLE["ion_set"][0], 2): {
            "ions": list(SYN_ION_LABELS),
            "reviewer": "SYNTHETIC", "date": "2026-12-04",
            "rationale": "fixture: area must drop by exactly the dropped amps",
        },
    }
    return ov, ions


# ------------------------------------------------------------------ fixture
def run_names() -> list[str]:
    return [f"xic_{tp}_rep{r}" for tp in TIMEPOINTS for r in REPS]


def planted_offset(run: str, rt: float) -> float:
    """The retention offset planted into `run` at reference RT `rt`."""
    if run != DRIFT_RUN:
        return FLAT_OFFSETS[run]
    ref = np.array([k[0] for k in DRIFT_KNOTS])
    off = np.array([k[1] for k in DRIFT_KNOTS])
    return float(np.interp(rt, ref, off))


def gaussian_area(amp: float) -> float:
    """Exact area of a planted Gaussian of amplitude `amp`, in intensity.s."""
    return amp * SIGMA_MIN * np.sqrt(2.0 * np.pi) * SEC_PER_MIN


def channel_amp(entry, tp: str, chan: tuple[int, int]) -> float:
    """Planted peak amplitude of one fragment channel, as written."""
    amps = entry[6]
    amp = entry[4] if tp == "noATP" else entry[5]
    return amp * amps[chan] / max(amps.values())


def summed_amp(entry, tp: str) -> float:
    """Planted amplitude of the SUMMED trace over the ion set in force."""
    return sum(channel_amp(entry, tp, c_) for c_ in CHANNELS)


def summed_floor(entry) -> float:
    """Planted baseline of the summed trace: floor + any pedestal, x6."""
    return len(CHANNELS) * (FLOOR + entry[7])


def write_traces(root: Path, prot: str, rng: np.random.Generator) -> None:
    for run in run_names():
        tp = run.split("_")[1]
        seq_c, z_c, lvl_c, rt_c = [], [], [], []
        ion_c, pos_c, fz_c, int_c, scan_c = [], [], [], [], []
        scan = 0
        for seq, z, ref, role, a_no, a_60, amps, ped in ENTRIES:
            amp = a_no if tp == "noATP" else a_60
            mu = ref + planted_offset(run, ref)
            n = int(2 * SPAN_MIN * 60.0 / SCAN_S) + 1
            rt_min = np.linspace(ref - SPAN_MIN, ref + SPAN_MIN, n)
            shape = np.exp(-0.5 * ((rt_min - mu) / SIGMA_MIN) ** 2)
            for (ion, posn) in CHANNELS:
                y = (amp * amps[(ion, posn)] / max(amps.values())
                     * shape + FLOOR + ped
                     + rng.normal(0.0, NOISE_SD, n))
                scan_c.extend(range(scan, scan + n))
                scan += n
                seq_c.extend([seq] * n)
                z_c.extend([z] * n)
                lvl_c.extend([2] * n)
                rt_c.extend(rt_min * 60.0)          # bundle rt is SECONDS
                ion_c.extend([ion] * n)
                pos_c.extend([posn] * n)
                fz_c.extend([1] * n)
                int_c.extend(y)
            # MS1: one channel, nulls in ion_type / position, as the real
            # extraction writes them.
            y1 = (3.0 * amp * shape + FLOOR
                  + rng.normal(0.0, NOISE_SD, n))
            scan_c.extend(range(scan, scan + n))
            scan += n
            seq_c.extend([seq] * n)
            z_c.extend([z] * n)
            lvl_c.extend([1] * n)
            rt_c.extend(rt_min * 60.0)
            ion_c.extend([None] * n)
            pos_c.extend([None] * n)
            fz_c.extend([None] * n)
            int_c.extend(y1)
        tbl = pa.table({
            "scan": pa.array(scan_c, pa.int64()),
            "modified_sequence": pa.array(seq_c, pa.string()),
            "precursor_charge": pa.array(z_c, pa.int64()),
            "level": pa.array(lvl_c, pa.int64()),
            "rt": pa.array(rt_c, pa.float64()),
            "ion_type": pa.array(ion_c, pa.int64()),
            "position": pa.array(pos_c, pa.int64()),
            "fragment_charge": pa.array(fz_c, pa.int64()),
            "intensity": pa.array(int_c, pa.float64()),
        })
        d = root / "extraction_cal" / prot / run
        d.mkdir(parents=True, exist_ok=True)
        pq.write_table(tbl, d / "xic_trace.parquet")


def write_tables(root: Path, prot: str) -> None:
    """Fabricate a project directory, including a VALID gate-1 review chain.

    The fixture writes proposals, stamps each curated row with their SHA-256
    and signs the curated table with a checksum sidecar, exactly as
    `05_curate_anchors.py` does. That is not ceremony: `06` and `07` verify
    that chain before they read an anchor, so a fixture without it cannot run
    them -- and building it here means this validator also covers the gate on
    the happy path, leaving only the tamper cases to be checked by hand.
    """
    sc = root / "scoring"
    sc.mkdir(parents=True, exist_ok=True)

    prop = sc / f"anchors_proposed_{prot}.tsv"
    with prop.open("w", newline="") as fh:
        fh.write("# SYNTHETIC fixture -- validate_quant.py\n")
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["protease", "modified_sequence", "precursor_charge",
                    "proposed_rt_min", "auto_tier"])
        for seq, z, ref, role, *_ in ENTRIES:
            w.writerow([prot, seq, z, f"{ref:.4f}", 1])
    prop_sha = hashlib.sha256(prop.read_bytes()).hexdigest()

    curated = sc / f"anchors_curated_{prot}.tsv"
    with curated.open("w", newline="") as fh:
        fh.write("# SYNTHETIC fixture -- validate_quant.py\n")
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["protease", "modified_sequence", "precursor_charge",
                    "anchor_rt_min", "verdict", "reviewer", "date",
                    "focused_integration", "focused_note", "rationale",
                    "proposed_sha256"])
        for seq, z, ref, role, *_ in ENTRIES:
            w.writerow([prot, seq, z, f"{ref:.4f}", "accept", "SYNTHETIC",
                        "2026-12-04", "", "", f"fixture role: {role}",
                        prop_sha])
    (sc / f"anchors_curated_{prot}.sha256").write_text(
        f"{hashlib.sha256(curated.read_bytes()).hexdigest()}  {curated.name}\n")
    with (sc / f"scores_{prot}.tsv").open("w", newline="") as fh:
        fh.write("# SYNTHETIC fixture -- validate_quant.py\n")
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["protease", "modified_sequence", "precursor_charge",
                    "quant_ions"])
        for seq, z, *_ in ENTRIES:
            w.writerow([prot, seq, z, QUANT_IONS])


def build(root: Path, prot: str, seed: int = 20261204) -> None:
    write_traces(root, prot, np.random.default_rng(seed))
    write_tables(root, prot)


# ------------------------------------------------------------------- drivers
def run_align(root: Path, prot: str) -> int:
    return ALIGN.main(["--protease", prot, "--project", str(root),
                       "--anchor-min-runs", "6", "--anchor-min-snr", "20"])


def run_review(root: Path, prot: str, out: Path,
               baseline: str = "none") -> int:
    return REVIEW.main(["--protease", prot, "--project", str(root),
                        "--out-dir", str(out), "--baseline", baseline,
                        "--reviewer", "SYNTHETIC", "--date", "2026-12-04"])


def read_tsv(path: Path) -> list[dict]:
    return list(csv.DictReader(
        [l for l in path.read_text().splitlines() if not l.startswith("#")],
        delimiter="\t"))


def areas(out: Path, prot: str) -> dict:
    """{(seq, z, run): row}"""
    rows = read_tsv(out / prot / f"integration_areas_{prot}.tsv")
    return {(r["modified_sequence"], int(r["precursor_charge"]), r["run"]): r
            for r in rows}


def sheet(out: Path, prot: str) -> dict:
    rows = read_tsv(out / prot / f"integration_worksheet_{prot}.tsv")
    return {(r["modified_sequence"], int(r["precursor_charge"])): r
            for r in rows}


def area_of(ar: dict, role: str, run: str) -> float:
    seq, z = BY_ROLE[role][0], BY_ROLE[role][1]
    return float(ar[(seq, z, run)]["final_area"])


def flatten_map(root: Path, prot: str) -> dict:
    """Replace the fitted piecewise map with each run's own GLOBAL offset,
    which is the fallback the aligner itself reports. Returns {run: offset}.

    This is the counterfactual for assertion group 1: the same production
    code, the same traces, the only difference being one offset per run
    instead of an RT-local map.
    """
    p = root / "rt_alignment" / f"rt_map_{prot}.tsv"
    rows = read_tsv(p)
    glob = {r["run"]: float(r["global_offset_min"]) for r in rows}
    refs = sorted({float(r["knot_reference_rt_min"]) for r in rows})
    with p.open("w", newline="") as fh:
        fh.write("# FLATTENED to one global offset per run (counterfactual)\n")
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["protease", "run", "timepoint", "knot_reference_rt_min",
                    "knot_offset_min", "global_offset_min", "monotone",
                    "n_knots"])
        for run, g in glob.items():
            for r_ in (refs[0], refs[-1]):
                w.writerow([prot, run, run.split("_")[1], f"{r_:.4f}",
                            f"{g:+.4f}", f"{g:+.4f}", "yes", 2])
    return glob


# ---------------------------------------------------------------- assertions
class Counter:
    def __init__(self) -> None:
        self.n = 0

    def ok(self, cond: bool, msg: str) -> None:
        if not cond:
            raise AssertionError(msg)
        self.n += 1
        print(f"    ok {self.n:2d}  {msg}")


def validate(root: Path, c: Counter) -> None:
    out_pw = root / "review_piecewise"
    out_gl = root / "review_global"
    out_ring = root / "review_ring"
    per_prot = {}

    # The unit the production rule reports in. Every closed form below is
    # built per minute and multiplied by this, so if the production unit ever
    # moves the fixture must move with it rather than quietly disagreeing.
    c.ok(abs(REVIEW.SEC_PER_MIN - SEC_PER_MIN) < 1e-12,
         f"area unit agrees with the production rule: intensity x seconds "
         f"(REVIEW.SEC_PER_MIN = {REVIEW.SEC_PER_MIN:g})")
    g_ = np.linspace(10.0, 14.0, 4001)
    c.ok(abs(REVIEW.integrate(g_, np.ones_like(g_), 11.6, 12.4,
                              1.0, 3.0)[0] - 48.0) < 1e-6,
         "a unit-height trace over a 0.8 min window integrates to 48 "
         "intensity.s, not 0.8 -- the areas are in seconds")

    for prot in PROTEASES:
        print(f"\n--- building and running {prot}")
        build(root, prot)
        ov, ions = synthetic_tables(prot)
        REVIEW.BOUNDARY_OVERRIDES = dict(ov)
        REVIEW.ION_SETS = dict(ions)

        rc = run_align(root, prot)
        c.ok(rc == 0, f"{prot}: aligner exits 0")
        rc = run_review(root, prot, out_pw)
        c.ok(rc == 0, f"{prot}: review exits 0 on the piecewise map")
        rc = run_review(root, prot, out_ring, baseline="ring")
        c.ok(rc == 0, f"{prot}: review exits 0 with --baseline ring")
        per_prot[prot] = (areas(out_pw, prot), sheet(out_pw, prot),
                          areas(out_ring, prot))

        # the RT-local map must reproduce the planted drift curve
        maps = REVIEW.load_maps(root, prot)
        c.ok(DRIFT_RUN in maps, f"{prot}: drift run present in the map")
        worst = max(abs(maps[DRIFT_RUN].offset_at(rt)
                        - planted_offset(DRIFT_RUN, rt))
                    for rt in (10.0, 12.0, 20.0, 25.0, 30.0, 38.0))
        c.ok(worst < 0.05,
             f"{prot}: fitted map tracks the planted non-uniform drift "
             f"(worst error {worst:.4f} min)")

        # --- group 1: the AspN pY failure, as a regression test
        ar_pw = per_prot[prot][0]
        good = [r for r in run_names() if r != DRIFT_RUN]
        for role in ("early_probe", "late_probe"):
            ref_area = float(np.median([area_of(ar_pw, role, r)
                                        for r in good]))
            got = area_of(ar_pw, role, DRIFT_RUN)
            c.ok(got / ref_area > 0.95,
                 f"{prot}: {role} recovers {100*got/ref_area:.1f} % of area "
                 f"in the drift run under the RT-local map")

        glob = flatten_map(root, prot)
        gap = abs(glob[DRIFT_RUN] - planted_offset(DRIFT_RUN, 12.0))
        c.ok(gap > 0.4,
             f"{prot}: a global offset is {gap:.2f} min wrong at 12 min -- "
             f"the fixture actually poses the problem")
        rc = run_review(root, prot, out_gl)
        c.ok(rc == 0, f"{prot}: review exits 0 on the flattened map")
        ar_gl = areas(out_gl, prot)
        ref_early = float(np.median([area_of(ar_pw, "early_probe", r)
                                     for r in good]))
        lost = area_of(ar_gl, "early_probe", DRIFT_RUN)
        c.ok(lost / ref_early < 0.30,
             f"{prot}: a global offset LOSES the early probe "
             f"({100*lost/ref_early:.1f} % of area) -- this is the measured "
             f"pY-DPHTYE failure")
        ref_late = float(np.median([area_of(ar_pw, "late_probe", r)
                                    for r in good]))
        kept = area_of(ar_gl, "late_probe", DRIFT_RUN)
        c.ok(kept / ref_late > 0.90,
             f"{prot}: a global offset still finds the LATE probe "
             f"({100*kept/ref_late:.1f} %) -- the failure is RT-local, and "
             f"the piecewise fit adds no variance where a constant would do")
        # restore the real map for anything downstream
        run_align(root, prot)

    # --- group 2: planted ratio, through the whole chain
    #
    # Under --baseline ring the planted ratio comes back exactly. Under the
    # PRODUCTION rule it comes back COMPRESSED, because the floor is in both
    # numerator and denominator and does not scale with the peak. That is
    # the accepted cost of removing background subtraction -- the same
    # effect that reads the real unmodified-DPHTYE depletion as 3.3x raw
    # where a floor-subtracted number says 4.3x. It is pinned here in
    # closed form, so the bias is a known quantity rather than a surprise.
    for prot in PROTEASES:
        ar, sh, ar_ring = per_prot[prot]
        e = BY_ROLE["ratio"]
        row = sh[(e[0], 2)]
        width = float(row["final_hi_min"]) - float(row["final_lo_min"])
        want = e[5] / e[4]

        def med(src, tp):
            return float(np.median([area_of(src, "ratio", f"xic_{tp}_rep{r}")
                                    for r in REPS]))

        c.ok(abs(med(ar_ring, "60min") / med(ar_ring, "noATP") - want)
             / want < 0.01,
             f"{prot}: with the floor removed, the planted {want:.0f}x ratio "
             f"is exact ({med(ar_ring,'60min')/med(ar_ring,'noATP'):.3f}x)")

        floor = summed_floor(e) * width * SEC_PER_MIN
        pred = ((gaussian_area(summed_amp(e, "60min")) + floor)
                / (gaussian_area(summed_amp(e, "noATP")) + floor))
        got = med(ar, "60min") / med(ar, "noATP")
        c.ok(abs(got - pred) / pred < 0.01,
             f"{prot}: the production rule compresses it to {got:.3f}x, "
             f"matching the closed form {pred:.3f}x for a floor of "
             f"{floor:.0f} counts-min")
        c.ok(got < want,
             f"{prot}: the compression is TOWARD 1 -- the unsubtracted "
             f"number understates a real change, never overstates it")

    # --- the one-code-path test
    a_t = per_prot["trypsin"][0]
    a_a = per_prot["AspN"][0]
    worst, worst_k, n_cmp = 0.0, "all identical", 0
    for (seq, z, ref, role, *_) in ENTRIES:
        for run in run_names():
            k_ = (seq, z, run)
            vt, va = float(a_t[k_]["final_area"]), float(a_a[k_]["final_area"])
            if abs(vt) < 1.0:
                continue
            n_cmp += 1
            d = abs(vt - va) / abs(vt)
            if d > worst:
                worst, worst_k = d, f"{role}/{run}"
    c.ok(n_cmp >= len(ENTRIES),
         f"ONE CODE PATH: {n_cmp} (entry, run) areas actually compared -- "
         f"the test is not vacuous")
    c.ok(worst < 0.01,
         f"ONE CODE PATH: identical input gives equal areas under both "
         f"protease configs (worst {100*worst:.3f} %, {worst_k})")

    # --- group 3: an absent entry integrates to a NUMBER, not NaN
    #
    # Under the production rule (signed trapezoid, no subtraction) a blank
    # window integrates its own floor, not zero. The thing that must never
    # happen is a NaN: that would silently delete the no-ATP control, which
    # is the zero point of every curve in the series.
    for prot in PROTEASES:
        ar, sh, _ = per_prot[prot]
        e = BY_ROLE["absent_in_noATP"]
        row = sh[(e[0], 2)]
        width = float(row["final_hi_min"]) - float(row["final_lo_min"])
        present = float(np.median([area_of(ar, "absent_in_noATP",
                                           f"xic_60min_rep{r}")
                                   for r in REPS]))
        floor_area = summed_floor(e) * width * SEC_PER_MIN
        for r in REPS:
            run = f"xic_noATP_rep{r}"
            raw = ar[(e[0], 2, run)]["final_area"]
            v = float(raw)
            c.ok(np.isfinite(v) and raw.strip().lower() not in ("nan", ""),
                 f"{prot}/{run}: absent entry reports a finite number "
                 f"({raw}), not NaN -- the no-ATP zero survives")
            c.ok(abs(v - floor_area) / floor_area < 0.15,
                 f"{prot}/{run}: absent entry integrates its floor and "
                 f"nothing more ({v:.1f} vs {floor_area:.1f} planted)")
            c.ok(abs(v) / present < 0.02,
                 f"{prot}/{run}: that floor is {100*abs(v)/present:.2f} % of "
                 f"the real peak, so a true zero stays distinguishable")

    # --- group 4: background is MEASURED and NOT subtracted
    for prot in PROTEASES:
        ar, sh, ar_ring = per_prot[prot]
        e = BY_ROLE["pedestal"]
        seq = e[0]
        row = sh[(seq, 2)]
        lo, hi = float(row["final_lo_min"]), float(row["final_hi_min"])
        run = "xic_noATP_rep1"
        want_bg = summed_floor(e)
        bg = float(ar[(seq, 2, run)]["ring_background"])
        c.ok(abs(bg - want_bg) / want_bg < 0.05,
             f"{prot}: the ring MEASURES the planted {want_bg:.0f}-count "
             f"pedestal as {bg:.1f}")
        c.ok(ar[(seq, 2, run)]["baseline_subtracted"] == "none",
             f"{prot}: production header declares baseline_subtracted=none")
        raw = float(ar[(seq, 2, run)]["final_area"])
        peak = gaussian_area(summed_amp(e, "noATP"))
        floor = want_bg * (hi - lo) * SEC_PER_MIN
        c.ok(abs(raw - (peak + floor)) / (peak + floor) < 0.05,
             f"{prot}: unsubtracted area {raw:.0f} = peak {peak:.0f} + floor "
             f"{floor:.0f} -- the pedestal IS in the reported number")

        sub = float(ar_ring[(seq, 2, run)]["final_area"])
        c.ok(abs(sub - peak) / peak < 0.05,
             f"{prot}: --baseline ring removes it ({sub:.0f} vs peak "
             f"{peak:.0f}), so the two policies are distinguishable")
        c.ok(raw > sub,
             f"{prot}: raw exceeds subtracted on a positive floor -- the "
             f"production choice is the CONSERVATIVE one")

    # --- group 5: the boundary-override mechanism
    for prot in PROTEASES:
        sh = per_prot[prot][1]
        row = sh[(BY_ROLE["pinned"][0], 2)]
        c.ok(abs(float(row["final_lo_min"]) - PINNED_LO) < 1e-6
             and abs(float(row["final_hi_min"]) - PINNED_HI) < 1e-6,
             f"{prot}: a pinned window is honoured exactly "
             f"({row['final_lo_min']}-{row['final_hi_min']})")
        c.ok(row["boundary_source"] == "reviewer_override",
             f"{prot}: pinned entry is attributed to reviewer_override")
        c.ok(row["override_stale"].strip() == "",
             f"{prot}: staleness does NOT fire on a fully pinned entry "
             f"-- it has no walk to be re-based on")
        srow = sh[(BY_ROLE["stale"][0], 2)]
        c.ok(srow["override_stale"].strip() == "yes",
             f"{prot}: staleness DOES fire on a delta whose as_reviewed walk "
             f"no longer matches")

    # inverted window must refuse to run
    prot = "AspN"
    ov, ions = synthetic_tables(prot)
    ov[(prot, BY_ROLE["pinned"][0], 2)] = {
        "abs_lo": 28.30, "abs_hi": 28.10, "as_reviewed": (0.0, 0.0),
        "panel": "fixture_inverted.png",
        "reviewer": "SYNTHETIC", "date": "2026-12-04",
        "rationale": "fixture: hi <= lo must refuse",
    }
    REVIEW.BOUNDARY_OVERRIDES = dict(ov)
    REVIEW.ION_SETS = dict(ions)
    refused = False
    try:
        run_review(root, prot, root / "review_bad")
    except SystemExit as exc:
        refused = "inverted window" in str(exc)
    c.ok(refused, "an inverted override window refuses to run, naming itself")

    # an incomplete hand-edited entry must be refused up front, naming the
    # entry -- before this check it was a bare KeyError from the rationale
    # writer, long after the table was read
    ov, ions = synthetic_tables(prot)
    k_bad = (prot, BY_ROLE["pinned"][0], 2)
    ov[k_bad] = {f: v for f, v in ov[k_bad].items() if f != "panel"}
    REVIEW.BOUNDARY_OVERRIDES = dict(ov)
    REVIEW.ION_SETS = dict(ions)
    msg = ""
    try:
        run_review(root, prot, root / "review_bad")
    except SystemExit as exc:
        msg = str(exc)
    c.ok("missing" in msg and "panel" in msg and BY_ROLE["pinned"][0] in msg,
         f"an override missing a required field refuses up front and names "
         f"the entry ({msg[:70]})")
    ov, ions = synthetic_tables(prot)
    ions[(prot, BY_ROLE["ion_set"][0], 2)]["ions"] = []
    REVIEW.BOUNDARY_OVERRIDES = dict(ov)
    REVIEW.ION_SETS = dict(ions)
    msg = ""
    try:
        run_review(root, prot, root / "review_bad")
    except SystemExit as exc:
        msg = str(exc)
    c.ok("empty ion list" in msg,
         "an empty curated ion set refuses to run rather than quantifying "
         "on nothing")

    # --- group 6: ion-set arithmetic
    for prot in PROTEASES:
        ar, sh, _ = per_prot[prot]
        seq = BY_ROLE["ion_set"][0]
        row = sh[(seq, 2)]
        c.ok(row["ion_set_source"] == "reviewer_ion_set",
             f"{prot}: the curated ion set is the one in force")
        c.ok(row["quant_ions"] == ",".join(SYN_ION_LABELS),
             f"{prot}: worksheet records the ions used "
             f"({row['quant_ions']})")
        amps = BY_ROLE["ion_set"][6]
        want = sum(amps[c_] for c_ in SYN_ION_KEPT) / sum(amps.values())
        # same entry, same window, generic ion set: rerun with no ION_SETS
        ovx, _ = synthetic_tables(prot)
        REVIEW.BOUNDARY_OVERRIDES = dict(ovx)
        REVIEW.ION_SETS = {}
        run_review(root, prot, root / f"review_allions_{prot}")
        ar_all = areas(root / f"review_allions_{prot}", prot)
        run = "xic_noATP_rep1"
        got = (float(ar[(seq, 2, run)]["final_area"])
               / float(ar_all[(seq, 2, run)]["final_area"]))
        c.ok(abs(got - want) / want < 0.02,
             f"{prot}: dropping 2 channels drops the area to {got:.4f} of "
             f"the full set, against {want:.4f} planted -- exactly their "
             f"contribution, no more")


# -------------------------------------------------------------- fixture tests
def self_test() -> int:
    """Tests of this file's own fixture builders. If these fail, every
    assertion above is measuring the fixture, not the pipeline."""
    ok = 0
    # the planted drift is non-uniform, monotone, and poses the real problem
    e = planted_offset(DRIFT_RUN, 12.0)
    l = planted_offset(DRIFT_RUN, 38.0)
    assert abs(e - 0.06) < 1e-9, e
    assert abs(l - 0.72) < 1e-9, l
    ok += 1
    xs = np.linspace(8.0, 42.0, 200)
    offs = [planted_offset(DRIFT_RUN, x) for x in xs]
    assert all(b >= a - 1e-12 for a, b in zip(offs, offs[1:])), "not monotone"
    ok += 1
    assert l - e > 0.4, "drift too small to defeat a global offset"
    ok += 1
    # a flat run is flat
    assert planted_offset("xic_noATP_rep1", 12.0) == \
        planted_offset("xic_noATP_rep1", 38.0)
    ok += 1
    # the drift breakpoints sit on alignment-anchor RTs, or the fitted map
    # cannot reproduce the curve and a shortfall would not mean a bug
    anchor_rts = {e_[2] for e_ in ENTRIES
                  if "UNIMOD" not in e_[0] and e_[3] != "absent_in_noATP"}
    for r_, _ in DRIFT_KNOTS:
        assert r_ in anchor_rts, f"breakpoint {r_} is not an anchor RT"
    ok += 1
    # the two probes are phospho, so the aligner cannot use them as anchors
    for role in ("early_probe", "late_probe"):
        assert "UNIMOD:21" in BY_ROLE[role][0], role
    ok += 1
    # the synthetic ion labels really do map to the planted channels
    length = len(REVIEW.strip_mods(BY_ROLE["ion_set"][0]))
    assert length == 10, length
    got = {REVIEW.label_to_channel(x, length) for x in SYN_ION_LABELS}
    assert got == SYN_ION_KEPT, (got, SYN_ION_KEPT)
    ok += 1
    assert got < set(CHANNELS), "curated set must be a strict subset"
    ok += 1
    # dropping them is a material change, not a rounding one
    amps = GRADED_AMPS
    frac = sum(amps[c] for c in SYN_ION_KEPT) / sum(amps.values())
    assert 0.5 < frac < 0.95, frac
    ok += 1
    # the raw-position convention in QUANT_IONS is the complement
    chans = set()
    for tok in QUANT_IONS.split(","):
        chans.add((1 if tok[0] == "b" else 4, int(tok[1:])))
    assert chans == set(CHANNELS), (chans, set(CHANNELS))
    ok += 1
    # single-purpose roles are unique, so BY_ROLE loses no entry
    singles = [e_ for e_ in ENTRIES if e_[3] != ANCHOR_ROLE]
    assert len(BY_ROLE) == len(singles), "duplicate role"
    assert len(ANCHOR_ENTRIES) >= 5, "too few plain anchors to fit a map"
    ok += 1
    # every run name parses to a timepoint the production code knows
    for r_ in run_names():
        assert REVIEW.tp_of(r_) in REVIEW.TP_ORDER, r_
    ok += 1
    print(f"fixture self-test: {ok} assertions passed")
    return 0


def main(argv: list[str] | None = None) -> int:
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    p.add_argument("--keep", action="store_true",
                   help="leave the fixture and all outputs on disk")
    p.add_argument("--fixture-dir", default=None,
                   help="build here instead of a temp directory")
    p.add_argument("--self-test", action="store_true",
                   help="test this file's fixture builders only")
    a = p.parse_args(argv)
    if a.self_test:
        return self_test()

    self_test()
    root = (Path(a.fixture_dir) if a.fixture_dir
            else Path(tempfile.mkdtemp(prefix="validate_quant_")))
    root.mkdir(parents=True, exist_ok=True)
    print(f"\nfixture: {root}")
    c = Counter()
    try:
        validate(root, c)
    finally:
        if a.keep or a.fixture_dir:
            print(f"\nfixture kept at {root}")
        else:
            shutil.rmtree(root, ignore_errors=True)
    print(f"\nend-to-end validation: {c.n} assertions passed")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
