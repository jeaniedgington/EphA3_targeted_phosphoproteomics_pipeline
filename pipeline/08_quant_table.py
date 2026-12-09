#!/usr/bin/env python3
"""08_quant_table.py -- the raw quant table for the EphA3 phospho
time courses, plus the diagnostics a normalisation decision needs.

THE QUESTION THIS ANSWERS
=========================
What is the integrated area of every target in every run, in one table
you can read, and what does the run-to-run structure of those areas look
like before anything is normalised?

NOTHING HERE IS NORMALISED. That is deliberate and is the whole point:
the normalisation procedure is still under discussion, and a table that
has already been divided by something cannot inform that discussion. The
areas are exactly `final_area` from `integration_review`, which is the
signed trapezoid over the production window with NO background
subtraction (see 07_integrate.py). The normalisation diagnostics go
in their own file and are descriptive only.

INPUTS -- both written by 07_integrate.py
======================================================
    integration_review/<prot>/integration_areas_<prot>.tsv   one row per (entry, run)
    integration_review/<prot>/integration_worksheet_<prot>.tsv   one row per entry

OUTPUTS -> quant/
=================
    quant_raw_<prot>.tsv          WIDE: one row per (peptidoform, charge),
                                  one column per run, in timepoint order
    quant_timepoint_<prot>.tsv    WIDE: median over the 3 prep replicates
                                  per timepoint, with the CV beside each
    quant_key_<prot>.tsv          per-entry key: protein, sequence classes,
                                  window, ion set, production_ready, QC
    run_diagnostics_<prot>.tsv    the normalisation diagnostic -- per run,
                                  how far its areas sit from each entry's
                                  cross-run median, split several ways

WHY THE RUN DIAGNOSTIC IS SHAPED THE WAY IT IS
==============================================
The obvious normaliser is one factor per run: divide every area in a run
by that run's median ratio to the cross-run median. That is what the
original plan (section 9) proposed, and it does not work here -- the run
effect is RT-DEPENDENT. On the trypsin series the late/early load ratio
spans 0.20 to 2.26, so a single factor per run is right in the middle of
the gradient and wrong at both ends. The same shape of problem already
cost one result: aligning retention on late normalisers walked the 9.7 min
pY window off its peak.

So the diagnostic reports the per-run factor computed SEVERAL ways -- all
entries, BSA only, construct-unmodified only, early-eluting only,
late-eluting only -- and the EARLY MINUS LATE discrepancy beside them. If
that discrepancy is small the simple factor is defensible; if it is large,
it quantifies exactly how wrong a single factor would be. It is reported,
never applied.

Replicates are PREP replicates (one quenched reaction split across three
S-traps), so their spread is preparation + instrument variation, not
biological error. Do not present it as biological error.

PROTEIN ASSIGNMENT
==================
Hardcoded in `PROTEIN`, derived once from the FragPipe `peptide.tsv`
`Entry Name` column of the 260908 multi-protease searches
(`trypsin_DDA/`, `AspN_DDA/`) -- not from recall and not from a sequence
heuristic. Two proteins are present: the FKBP-EphA3 fusion construct and
bovine albumin (the carrier). An unlisted peptide is reported as
`unassigned` and counted, never silently bucketed.

USAGE
=====
    python -I pipeline/08_quant_table.py --protease trypsin
    python -I pipeline/08_quant_table.py --protease AspN
    python -I pipeline/08_quant_table.py --self-test
"""
from __future__ import annotations

import argparse
import csv
import math
import os
import re
from pathlib import Path

import numpy as np

#: Project directory holding this pipeline's inputs and outputs. Override with
#: --project or the EPHA3_PROJECT environment variable. Defaults to
#: <repo>/outputs/, anchored to this file rather than the working directory, so
#: the location does not depend on where the script is invoked from.
REPO = Path(__file__).resolve().parent.parent
PROJECT = Path(os.environ.get("EPHA3_PROJECT") or REPO / "outputs")

# Canonical timepoint labels and their order. The two series spell the
# short timepoints differently in their run names (trypsin `30sec`/`90sec`,
# AspN `30s`/`90s`); both map onto one label set so the two tables are
# directly comparable.
TP_CANON = {"noATP": "noATP", "T0": "T0", "30sec": "30s", "30s": "30s",
            "90sec": "90s", "90s": "90s", "6min": "6min", "60min": "60min"}
TP_ORDER = ["noATP", "T0", "30s", "90s", "6min", "60min"]

# Protein per stripped sequence, from FragPipe peptide.tsv `Entry Name`.
# FKBP_EphA3 = the fusion construct; ALBU_BOVIN = the albumin carrier.
PROTEIN = {
    # ---- trypsin
    "AVDEGYR": "FKBP_EphA3",
    "ETYGDMADCCEK": "ALBU_BOVIN",
    "LCVLHEK": "ALBU_BOVIN",
    "VLEDDPEAAYTTR": "FKBP_EphA3",
    "YLSDMGYVHR": "FKBP_EphA3",
    "VSDFGLSR": "FKBP_EphA3",
    "EISVAIK": "FKBP_EphA3",
    "VVGAGEFGEVCSGR": "FKBP_EphA3",
    "ELDATNISIDK": "FKBP_EphA3",
    "WTSPEAIAYR": "FKBP_EphA3",
    "EIFTGVEYSSCDTIAK": "FKBP_EphA3",
    "NILINSNLVCK": "FKBP_EphA3",
    "TTGDWLNGVWTAHCK": "FKBP_EphA3",
    "FEQIVSILDK": "FKBP_EphA3",
    "IITSAAARPSNLLLDQSNVDITTFR": "FKBP_EphA3",
    "DAFLGSFLYEYSR": "ALBU_BOVIN",
    "MPCTEDYLSLILNR": "ALBU_BOVIN",
    # ---- AspN
    "DPHTYE": "FKBP_EphA3",
    "DTHKSEIAHRFK": "ALBU_BOVIN",
    "DLTKVHKECCHG": "ALBU_BOVIN",
    "DSFLRKH": "FKBP_EphA3",
    "DMGYVHR": "FKBP_EphA3",
    "DTIAKIST": "FKBP_EphA3",
    "DITTFRTTG": "FKBP_EphA3",
    "DETYVPKAF": "ALBU_BOVIN",
    "DFGLSRVLE": "FKBP_EphA3",
    "DLAARNILINSNLVCKVS": "FKBP_EphA3",
}

# The RT that splits "early" from "late" for the gradient-dependence test.
# Chosen as roughly the middle of the acquired range, not fitted.
EARLY_LATE_SPLIT_MIN = 20.0


def strip_mods(ms: str) -> str:
    return re.sub(r"\[[^\]]*\]", "", ms)


def read_tsv(path: Path) -> list[dict]:
    if not path.exists():
        raise SystemExit(f"error: {path} not found. Run "
                         f"07_integrate.py first.")
    return list(csv.DictReader(
        [l for l in path.read_text().splitlines() if not l.startswith("#")],
        delimiter="\t"))


def tp_of_run(run: str) -> str:
    m = re.match(r"xic_(.+)_rep(\d+)$", run)
    raw = m.group(1) if m else run
    if raw not in TP_CANON:
        raise SystemExit(f"error: run {run!r} has timepoint {raw!r}, which is "
                         f"not in TP_CANON. Add it rather than letting it "
                         f"fall through.")
    return TP_CANON[raw]


def rep_of_run(run: str) -> int:
    m = re.match(r"xic_(.+)_rep(\d+)$", run)
    return int(m.group(2)) if m else 0


def run_sort_key(run: str) -> tuple[int, int]:
    return (TP_ORDER.index(tp_of_run(run)), rep_of_run(run))


def cv(vals: list[float]) -> float:
    v = [x for x in vals if np.isfinite(x)]
    if len(v) < 2 or np.mean(v) <= 0:
        return float("nan")
    return float(np.std(v, ddof=1) / np.mean(v))


def fnum(x: float, nd: int = 6) -> str:
    return "" if x != x else f"{x:.{nd}g}"


# ------------------------------------------------------------------- loading
def load(proj: Path, prot: str) -> tuple[list, list, dict, dict]:
    """(entries, runs, areas, meta).

    entries: [(modified_sequence, charge)] in anchor-RT order
    areas:   {(seq, z, run): float}
    meta:    {(seq, z): worksheet row}
    """
    d = proj / "integration_review" / prot
    ar_rows = read_tsv(d / f"integration_areas_{prot}.tsv")
    ws_rows = read_tsv(d / f"integration_worksheet_{prot}.tsv")
    meta = {(r["modified_sequence"], int(r["precursor_charge"])): r
            for r in ws_rows}
    entries = sorted(meta, key=lambda k: float(meta[k]["anchor_rt_min"] or 0))
    runs = sorted({r["run"] for r in ar_rows}, key=run_sort_key)
    areas = {(r["modified_sequence"], int(r["precursor_charge"]), r["run"]):
             float(r["final_area"]) for r in ar_rows}
    return entries, runs, areas, meta


def classify(k: tuple[str, int]) -> dict:
    seq = strip_mods(k[0])
    phos = "UNIMOD:21" in k[0]
    prot = PROTEIN.get(seq, "unassigned")
    return {
        "protein": prot,
        "stripped_sequence": seq,
        "is_phospho": "yes" if phos else "",
        "has_tyrosine": "yes" if "Y" in seq else "",
        "has_cysteine": "yes" if "C" in seq else "",
        # The two normaliser-candidate rules the plan proposed. Candidacy
        # is a SEQUENCE property; whether a candidate is actually usable
        # also depends on its QC, which is a separate column.
        "norm_candidate_aspn_rule": ("yes" if (prot == "FKBP_EphA3"
                                               and not phos
                                               and "Y" not in seq) else ""),
        "norm_class_trypsin_rule": ("" if phos else
                                    ("cys" if "C" in seq else "non_cys")),
    }


# ------------------------------------------------------------------- writing
def write_raw(out: Path, prot: str, entries, runs, areas, meta) -> Path:
    p = out / f"quant_raw_{prot}.tsv"
    with p.open("w", newline="") as fh:
        fh.write(f"# {prot}: RAW integrated areas. One row per (peptidoform, "
                 f"charge), one column per run, runs in timepoint order.\n"
                 f"# Values are `final_area` from integration_review: a "
                 f"SIGNED trapezoid over the production window with NO "
                 f"background subtraction.\n"
                 f"# NOTHING IS NORMALISED. Replicates are PREP replicates "
                 f"(one reaction split across three S-traps), so their "
                 f"spread is not biological error.\n"
                 f"# See quant_key_{prot}.tsv for the window, ion set and "
                 f"production_ready flag of every row.\n")
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["modified_sequence", "precursor_charge", "protein",
                    "anchor_rt_min", "production_ready"]
                   + [r.replace("xic_", "") for r in runs])
        for k in entries:
            md, cl = meta[k], classify(k)
            w.writerow([k[0], k[1], cl["protein"], md["anchor_rt_min"],
                        md["production_ready"]]
                       + [fnum(areas.get((k[0], k[1], r), float("nan")))
                          for r in runs])
    return p


def write_timepoint(out: Path, prot: str, entries, runs, areas, meta) -> Path:
    p = out / f"quant_timepoint_{prot}.tsv"
    bytp = {tp: [r for r in runs if tp_of_run(r) == tp] for tp in TP_ORDER}
    bytp = {tp: rs for tp, rs in bytp.items() if rs}
    with p.open("w", newline="") as fh:
        fh.write(f"# {prot}: RAW areas collapsed to one value per timepoint "
                 f"-- the MEDIAN over the prep replicates, with the CV of "
                 f"those replicates beside it.\n"
                 f"# Median not mean: with three replicates a median is the "
                 f"middle value and is unmoved by one bad prep.\n"
                 f"# cv_* is a PREP CV (preparation + instrument), not "
                 f"biological variation. NOTHING IS NORMALISED.\n")
        w = csv.writer(fh, delimiter="\t")
        head = ["modified_sequence", "precursor_charge", "protein",
                "anchor_rt_min", "production_ready"]
        for tp in bytp:
            head += [tp, f"cv_{tp}", f"n_{tp}"]
        w.writerow(head)
        for k in entries:
            md, cl = meta[k], classify(k)
            row = [k[0], k[1], cl["protein"], md["anchor_rt_min"],
                   md["production_ready"]]
            for tp, rs in bytp.items():
                v = [areas.get((k[0], k[1], r), float("nan")) for r in rs]
                v = [x for x in v if np.isfinite(x)]
                row += [fnum(float(np.median(v)) if v else float("nan")),
                        ("" if (c := cv(v)) != c else f"{100*c:.1f}"),
                        len(v)]
            w.writerow(row)
    return p


def write_key(out: Path, prot: str, entries, meta) -> Path:
    p = out / f"quant_key_{prot}.tsv"
    with p.open("w", newline="") as fh:
        fh.write(f"# {prot}: one row per quantified entry -- what it is, "
                 f"where it was integrated, on which ions, and how good "
                 f"the measurement is.\n"
                 f"# protein is from the FragPipe peptide.tsv of the 260908 "
                 f"searches (see PROTEIN in this script), not a heuristic.\n"
                 f"# norm_candidate_aspn_rule / norm_class_trypsin_rule are "
                 f"SEQUENCE properties only -- candidacy, not use. Whether a "
                 f"candidate is usable also needs its QC columns.\n")
        w = csv.writer(fh, delimiter="\t")
        cols = ["modified_sequence", "precursor_charge", "protein",
                "stripped_sequence", "is_phospho", "has_tyrosine",
                "has_cysteine", "norm_candidate_aspn_rule",
                "norm_class_trypsin_rule", "anchor_rt_min", "final_lo_min",
                "final_hi_min", "window_width_min", "boundary_source",
                "override_stale", "quant_ions", "ion_set_source",
                "production_ready", "median_apex_snr", "replicate_cv_final",
                "focused_integration", "auto_flag"]
        w.writerow(cols)
        for k in entries:
            md, cl = meta[k], classify(k)
            lo, hi = md["final_lo_min"], md["final_hi_min"]
            width = (f"{float(hi) - float(lo):.4f}" if lo and hi else "")
            w.writerow([k[0], k[1], cl["protein"], cl["stripped_sequence"],
                        cl["is_phospho"], cl["has_tyrosine"],
                        cl["has_cysteine"], cl["norm_candidate_aspn_rule"],
                        cl["norm_class_trypsin_rule"], md["anchor_rt_min"],
                        lo, hi, width, md["boundary_source"],
                        md["override_stale"], md["quant_ions"],
                        md["ion_set_source"], md["production_ready"],
                        md["median_apex_snr"], md["replicate_cv_final"],
                        md["focused_integration"], md["auto_flag"]])
    return p


# ------------------------------------------------------- run diagnostics
def run_factors(entries, runs, areas, meta, subset) -> dict:
    """{run: median log2(area / that entry's cross-run median)} over the
    entries in `subset`.

    log2 of a ratio, and a MEDIAN over entries, so one entry that behaves
    oddly cannot carry a run. An entry contributes only where both its own
    cross-run median and its value in this run are positive -- a zero or
    negative area (which the signed rule permits) has no log.
    """
    out = {}
    med = {}
    for k in subset:
        v = [areas.get((k[0], k[1], r), float("nan")) for r in runs]
        v = [x for x in v if np.isfinite(x) and x > 0]
        med[k] = float(np.median(v)) if v else float("nan")
    for r in runs:
        lr = []
        for k in subset:
            a = areas.get((k[0], k[1], r), float("nan"))
            m = med.get(k, float("nan"))
            if np.isfinite(a) and a > 0 and np.isfinite(m) and m > 0:
                lr.append(np.log2(a / m))
        out[r] = (float(np.median(lr)) if lr else float("nan"), len(lr))
    return out


def substrate_sequences(entries) -> set:
    """Stripped sequences that are PART OF THE MEASUREMENT and so can
    never sit in a loading reference.

    A phospho form obviously changes with ATP. Less obviously, so does its
    own UNMODIFIED partner: it is the substrate being consumed, and on this
    series the unmodified DPHTYE drops ~3.3x over the time course. Both
    forms share a stripped sequence, so excluding by stripped sequence
    removes the pair together.
    """
    return {strip_mods(k[0]) for k in entries if "UNIMOD:21" in k[0]}


def loading_subsets(entries, meta) -> dict:
    """The entry subsets a loading factor may be computed over.

    Every one of them excludes the phospho forms AND their unmodified
    partners. A loading reference has to be made of things that are not
    supposed to change; anything that changes with ATP is signal, and
    dividing by signal would flatten the very effect being measured.
    """
    ready = [k for k in entries if meta[k]["production_ready"] == "yes"]
    subs = substrate_sequences(entries)
    stable = [k for k in ready if strip_mods(k[0]) not in subs]
    rt = {k: float(meta[k]["anchor_rt_min"]) for k in entries}
    return {
        "all": stable,
        "bsa": [k for k in stable if classify(k)["protein"] == "ALBU_BOVIN"],
        "construct_unmod": [k for k in stable
                            if classify(k)["protein"] == "FKBP_EphA3"],
        # The AspN rule's own pool: construct, unmodified, tyrosine-free --
        # strictest, because a Tyr-bearing peptide could be phosphorylated
        # at a site we are not measuring and deplete for that reason.
        "construct_noY": [k for k in stable
                          if classify(k)["protein"] == "FKBP_EphA3"
                          and "Y" not in strip_mods(k[0])],
        "early": [k for k in stable if rt[k] < EARLY_LATE_SPLIT_MIN],
        "late": [k for k in stable if rt[k] >= EARLY_LATE_SPLIT_MIN],
    }


def rt_tilt(entries, runs, areas, meta, ks) -> dict:
    """Per run: is the loading difference FLAT across the gradient, or tilted?

    A loading or injection difference is a constant multiplier -- every
    peptide moves together. A chromatographic or spray problem is not: it
    hits one end of the gradient harder than the other. The two are
    distinguishable, and the distinction matters, because the median-of-
    ratios factor in `09_normalize_quant.py` is a CONSTANT and can only
    remove the first kind.

    Regresses log2(area / that entry's cross-run median) on the entry's
    anchor RT, over the stable (non-substrate) loading set. Returns
    (slope log2/min, pearson r, factor across the observed RT span, n).

    DESCRIPTIVE ONLY. Measured 4 Dec 2026, trypsin 90sec_rep3 is the worst
    at -0.100 log2/min (r -0.81), a 26x tilt across 12-59 min: its early
    peptides come back at ~0.5x of their triplicate median and its late ones
    at 0.04x. Three RT-aware corrections were tried and all made the prep CV
    WORSE (RT-linear on references 21.5 -> 26.2 %, RT-local k-nearest
    unstable in k), because 8 references cannot estimate a slope without
    adding more variance than the bias they remove. So this column exists to
    be REPORTED, not corrected.
    """
    out = {}
    med = {}
    for k in ks:
        v = [areas.get((k[0], k[1], r), float("nan")) for r in runs]
        v = [x for x in v if np.isfinite(x) and x > 0]
        med[k] = float(np.median(v)) if v else float("nan")
    for r in runs:
        xs, ys = [], []
        for k in ks:
            a = areas.get((k[0], k[1], r), float("nan"))
            if (np.isfinite(a) and a > 0.0
                    and np.isfinite(med.get(k, float("nan")))
                    and med[k] > 0.0):
                xs.append(float(meta[k]["anchor_rt_min"]))
                ys.append(math.log2(a / med[k]))
        if len(xs) < 4:
            out[r] = (float("nan"), float("nan"), float("nan"), len(xs))
            continue
        x = np.array(xs); y = np.array(ys)
        sx, sy = x - x.mean(), y - y.mean()
        den = float((sx * sx).sum())
        slope = float((sx * sy).sum() / den) if den > 0 else float("nan")
        rr = float((sx * sy).sum()
                   / np.sqrt(den * float((sy * sy).sum()))) \
            if den > 0 and (sy * sy).sum() > 0 else float("nan")
        out[r] = (slope, rr, float(2.0 ** (slope * (x.max() - x.min()))),
                  len(xs))
    return out


def write_diagnostics(out: Path, prot: str, entries, runs, areas,
                      meta) -> tuple[Path, dict]:
    ready = [k for k in entries if meta[k]["production_ready"] == "yes"]
    subs = substrate_sequences(entries)
    excluded = [k for k in ready if strip_mods(k[0]) in subs]
    subsets = loading_subsets(entries, meta)
    fac = {name: run_factors(entries, runs, areas, meta, ks)
           for name, ks in subsets.items()}
    tilt = rt_tilt(entries, runs, areas, meta, subsets["all"])
    p = out / f"run_diagnostics_{prot}.tsv"
    with p.open("w", newline="") as fh:
        fh.write(f"# {prot}: per-run loading diagnostic. Each value is the "
                 f"MEDIAN over entries of log2(this run's area / that "
                 f"entry's cross-run median).\n"
                 f"# 0 means this run sits at the cross-run centre; +1 means "
                 f"its areas are 2x the centre. DESCRIPTIVE ONLY -- nothing "
                 f"in quant_raw is divided by any of this.\n"
                 f"# early = anchor RT < {EARLY_LATE_SPLIT_MIN:g} min, late "
                 f"= at or above. early_minus_late says whether ONE factor "
                 f"can cover the whole gradient.\n"
                 f"# bsa_minus_construct says whether it matters WHICH "
                 f"protein the reference is drawn from. The albumin carrier "
                 f"and the construct are different proteins through "
                 f"different preps; if they disagree, picking one is a "
                 f"decision with a size, not a formality.\n"
                 f"# EXCLUDED from every subset: the phospho forms and their "
                 f"own unmodified partners ({len(excluded)} entries -- "
                 f"{', '.join(sorted({strip_mods(k[0]) for k in excluded}))}"
                 f"). Both change with ATP, so neither can sit in a loading "
                 f"reference; dividing by signal would flatten the effect "
                 f"being measured.\n"
                 f"# Computed over production_ready entries only "
                 f"({len(ready)} of {len(entries)}, minus the "
                 f"{len(excluded)} above); n_* gives the entries that "
                 f"actually contributed (a zero or negative area has no log "
                 f"and is skipped).\n"
                 f"# rt_tilt_* regresses that same log2 ratio on anchor RT "
                 f"over the stable set. A loading difference is FLAT "
                 f"(slope 0); a tilt is a chromatographic or spray problem "
                 f"that hits one end of the gradient harder, and a constant "
                 f"normalisation factor CANNOT remove it. "
                 f"rt_tilt_span_factor is the implied early-to-late ratio "
                 f"across the observed RT span; 1.0 is flat. Reported, not "
                 f"corrected -- three RT-aware schemes were tested and all "
                 f"raised the prep CV.\n")
        w = csv.writer(fh, delimiter="\t")
        names = list(subsets)
        w.writerow(["protease", "run", "timepoint", "replicate"]
                   + [f"log2_{n}" for n in names]
                   + [f"n_{n}" for n in names]
                   + ["early_minus_late_log2", "early_over_late_ratio",
                      "bsa_minus_construct_log2", "bsa_over_construct_ratio",
                      "rt_tilt_log2_per_min", "rt_tilt_r",
                      "rt_tilt_span_factor", "n_rt_tilt"])
        for r in runs:
            e, l = fac["early"][r][0], fac["late"][r][0]
            diff = e - l
            b, cns = fac["bsa"][r][0], fac["construct_unmod"][r][0]
            bd = b - cns
            w.writerow([prot, r, tp_of_run(r), rep_of_run(r)]
                       + [fnum(fac[n][r][0], 4) for n in names]
                       + [fac[n][r][1] for n in names]
                       + [fnum(diff, 4),
                          fnum(2.0 ** diff, 4) if diff == diff else "",
                          fnum(bd, 4),
                          fnum(2.0 ** bd, 4) if bd == bd else "",
                          fnum(tilt[r][0], 5), fnum(tilt[r][1], 3),
                          fnum(tilt[r][2], 3), tilt[r][3]])
    return p, fac, tilt


# -------------------------------------------------------------- reporting
def report(prot: str, entries, runs, areas, meta, fac, tilt) -> None:
    ready = [k for k in entries if meta[k]["production_ready"] == "yes"]
    unassigned = [k for k in entries
                  if classify(k)["protein"] == "unassigned"]
    print(f"\n=== {prot}: {len(entries)} entries x {len(runs)} runs "
          f"= {len(areas)} areas")
    print(f"    production_ready  : {len(ready)} of {len(entries)}")
    for k in entries:
        if meta[k]["production_ready"] != "yes":
            print(f"      NOT READY  {k[0]} {k[1]}+  "
                  f"{meta[k]['production_ready']}")
    if unassigned:
        print(f"    UNASSIGNED protein: {len(unassigned)} -- add them to "
              f"PROTEIN rather than leaving them out of the class stats")
        for k in unassigned:
            print(f"      {k[0]} {k[1]}+")
    n_bsa = sum(1 for k in ready if classify(k)["protein"] == "ALBU_BOVIN")
    n_cand = sum(1 for k in ready
                 if classify(k)["norm_candidate_aspn_rule"] == "yes")
    n_cys = sum(1 for k in ready
                if classify(k)["norm_class_trypsin_rule"] == "cys")
    n_non = sum(1 for k in ready
                if classify(k)["norm_class_trypsin_rule"] == "non_cys")
    subs_seq = substrate_sequences(entries)
    excl = sorted({k[0] for k in ready if strip_mods(k[0]) in subs_seq})
    print(f"\n    NORMALISER POOLS (production_ready only)")
    print(f"      albumin carrier peptides       : {n_bsa}")
    print(f"      construct, unmodified, no Tyr  : {n_cand}   "
          f"<- the AspN rule's pool")
    print(f"      cys / non-cys classes          : {n_cys} / {n_non}   "
          f"<- the trypsin rule's classes")
    print(f"\n    EXCLUDED from every loading factor ({len(excl)}): the "
          f"phospho forms and their own unmodified partners.")
    for s in excl:
        print(f"      {s}")
    print(f"      Both change with ATP, so neither can be a loading "
          f"reference.")

    print(f"\n    PER-RUN FACTOR, median log2(area / entry cross-run median)")
    print(f"      {'run':>14s}  {'all':>7s} {'bsa':>7s} {'constr':>7s} "
          f"{'noY':>7s} {'early':>7s} {'late':>7s}   {'E-L':>7s} "
          f"{'E/L':>6s}")
    worst = (0.0, None)
    worst_b = (0.0, None)
    for r in runs:
        e, l = fac["early"][r][0], fac["late"][r][0]
        d = e - l
        if d == d and abs(d) > abs(worst[0]):
            worst = (d, r)
        bd = fac["bsa"][r][0] - fac["construct_unmod"][r][0]
        if bd == bd and abs(bd) > abs(worst_b[0]):
            worst_b = (bd, r)
        print(f"      {r.replace('xic_',''):>14s}  "
              f"{fac['all'][r][0]:+7.3f} {fac['bsa'][r][0]:+7.3f} "
              f"{fac['construct_unmod'][r][0]:+7.3f} "
              f"{fac['construct_noY'][r][0]:+7.3f} "
              f"{e:+7.3f} {l:+7.3f}   {d:+7.3f} {2.0**d:6.2f}")
    spread = [fac["all"][r][0] for r in runs if fac["all"][r][0] == fac["all"][r][0]]
    if spread:
        print(f"\n    run-to-run spread of the single 'all' factor: "
              f"{min(spread):+.3f} to {max(spread):+.3f} log2 "
              f"({2.0**min(spread):.2f}x to {2.0**max(spread):.2f}x)")
    if worst[1]:
        print(f"    LARGEST early-vs-late disagreement: {worst[0]:+.3f} log2 "
              f"({2.0**worst[0]:.2f}x) in {worst[1].replace('xic_','')}")
        if abs(worst[0]) > 0.3:
            print(f"    -> A SINGLE FACTOR PER RUN IS NOT SAFE. At "
                  f"{2.0**worst[0]:.2f}x disagreement between the early and "
                  f"late halves of the gradient, one factor is wrong at both "
                  f"ends. Normalise RT-locally, per class, or not at all -- "
                  f"and decide that deliberately.")
        else:
            print(f"    -> A single factor per run is defensible on this "
                  f"evidence; the gradient halves agree to within "
                  f"{2.0**abs(worst[0]):.2f}x.")
    # --- is a run's deviation FLAT, or tilted across the gradient?
    tl = [(abs(tilt[r][0]), r) for r in runs if tilt[r][0] == tilt[r][0]]
    if tl:
        tl.sort(reverse=True)
        print(f"\n    RT TILT -- is each run's deviation flat, or does it "
              f"lean across the gradient?")
        print(f"      a CONSTANT normalisation factor can only remove a "
              f"FLAT offset. A tilted run is a chromatography or spray "
              f"problem, and normalising it leaves residual structure.")
        bad = [(s, r) for s, r in tl
               if tilt[r][2] == tilt[r][2]
               and (tilt[r][2] > 2.0 or tilt[r][2] < 0.5)]
        for s, r in tl[:5]:
            sl, rr, sf, n = tilt[r]
            mark = "   <<< TILTED" if (sf > 2.0 or sf < 0.5) else ""
            print(f"      {r.replace('xic_',''):16s} "
                  f"{sl:+.4f} log2/min  r {rr:+.2f}  "
                  f"early:late {sf:6.2f}x  n={n}{mark}")
        if bad:
            print(f"      -> {len(bad)} of {len(runs)} runs lean by more "
                  f"than 2x across the gradient. Their normalised numbers "
                  f"carry residual RT structure that no constant factor "
                  f"removes. Report them; do NOT silently drop them, and do "
                  f"not fit an RT-dependent factor on a reference panel this "
                  f"small -- measured 4 Dec, that made the prep CV worse.")

    if worst_b[1]:
        print(f"\n    LARGEST albumin-vs-construct disagreement: "
              f"{worst_b[0]:+.3f} log2 ({2.0**worst_b[0]:.2f}x) in "
              f"{worst_b[1].replace('xic_','')}")
        bds = [fac["bsa"][r][0] - fac["construct_unmod"][r][0] for r in runs]
        bds = [x for x in bds if x == x]
        if bds:
            print(f"    median |albumin - construct|: "
                  f"{float(np.median([abs(x) for x in bds])):.3f} log2 "
                  f"({2.0**float(np.median([abs(x) for x in bds])):.2f}x) "
                  f"over {len(bds)} runs")
        if abs(worst_b[0]) > abs(worst[0]):
            print(f"    -> WHICH PROTEIN the reference comes from matters "
                  f"MORE than where in the gradient it sits. The carrier and "
                  f"the construct went through the same prep but are "
                  f"different proteins at very different abundance, so they "
                  f"do not share a loading factor. Decide the reference "
                  f"protein before worrying about RT.")


# -------------------------------------------------------------- self test
def self_test() -> int:
    ok = 0
    # timepoint canonicalisation covers both spellings, and refuses junk
    assert tp_of_run("xic_30sec_rep2") == "30s"
    assert tp_of_run("xic_30s_rep2") == "30s"
    assert tp_of_run("xic_noATP_rep1") == "noATP"
    assert rep_of_run("xic_90sec_rep3") == 3
    ok += 1
    try:
        tp_of_run("xic_nonsense_rep1")
        raise AssertionError("an unknown timepoint must refuse")
    except SystemExit:
        pass
    ok += 1
    # runs sort by timepoint order, not alphabetically ("6min" before
    # "60min" and after "90s", which no string sort gives)
    rs = ["xic_60min_rep1", "xic_noATP_rep2", "xic_6min_rep3",
          "xic_T0_rep1", "xic_90s_rep1", "xic_30s_rep1"]
    got = [r.replace("xic_", "") for r in sorted(rs, key=run_sort_key)]
    assert got == ["noATP_rep2", "T0_rep1", "30s_rep1", "90s_rep1",
                   "6min_rep3", "60min_rep1"], got
    ok += 1
    # classification: the two normaliser rules
    c = classify(("DPHTY[UNIMOD:21]E", 2))
    assert c["protein"] == "FKBP_EphA3" and c["is_phospho"] == "yes"
    assert c["has_tyrosine"] == "yes"
    assert c["norm_candidate_aspn_rule"] == "", "a phospho form is never a " \
        "normaliser candidate"
    assert c["norm_class_trypsin_rule"] == "", "nor in a trypsin class"
    ok += 1
    c = classify(("DTIAKIST", 2))
    assert c["protein"] == "FKBP_EphA3" and c["has_tyrosine"] == ""
    assert c["norm_candidate_aspn_rule"] == "yes"
    ok += 1
    c = classify(("ETYGDMADC[UNIMOD:4]C[UNIMOD:4]EK", 2))
    assert c["stripped_sequence"] == "ETYGDMADCCEK"
    assert c["protein"] == "ALBU_BOVIN", "CAM modifications must be stripped " \
        "before the protein lookup"
    assert c["has_cysteine"] == "yes"
    assert c["norm_class_trypsin_rule"] == "cys"
    assert c["norm_candidate_aspn_rule"] == "", "albumin is a carrier, not a " \
        "construct normaliser"
    ok += 1
    assert classify(("ZZZZK", 2))["protein"] == "unassigned"
    ok += 1
    # cv
    assert abs(cv([100.0, 100.0, 100.0])) < 1e-12
    assert abs(cv([90.0, 100.0, 110.0]) - 0.1) < 1e-9
    assert cv([5.0]) != cv([5.0]), "a single value has no CV"
    ok += 1
    # run factors recover a planted per-run loading
    runs = [f"xic_{tp}_rep1" for tp in ("noATP", "T0", "30s")]
    ents = [("AAAK", 2), ("BBBK", 2), ("CCCK", 2)]
    load_f = {runs[0]: 1.0, runs[1]: 2.0, runs[2]: 0.5}
    base = {ents[0]: 1000.0, ents[1]: 4000.0, ents[2]: 250.0}
    areas = {(k[0], k[1], r): base[k] * load_f[r] for k in ents for r in runs}
    meta = {k: {"production_ready": "yes", "anchor_rt_min": "10.0"}
            for k in ents}
    fac = run_factors(ents, runs, areas, meta, ents)
    assert abs(fac[runs[0]][0] - 0.0) < 1e-9, fac[runs[0]]
    assert abs(fac[runs[1]][0] - 1.0) < 1e-9, "2x loading must read +1 log2"
    assert abs(fac[runs[2]][0] + 1.0) < 1e-9, "0.5x must read -1 log2"
    assert fac[runs[0]][1] == 3
    ok += 1
    # a zero area contributes no log rather than -inf
    areas[(ents[0][0], 2, runs[0])] = 0.0
    fac = run_factors(ents, runs, areas, meta, ents)
    assert fac[runs[0]][1] == 2, "a zero area must be skipped, not logged"
    assert np.isfinite(fac[runs[0]][0])
    ok += 1
    # an RT-dependent run effect is visible in early-minus-late and
    # INVISIBLE in the single factor -- the whole reason for the split
    # Three runs, so each entry's cross-run median is its unperturbed
    # level and the planted deviation sits in one run only.
    runs2 = [f"xic_{tp}_rep1" for tp in ("noATP", "T0", "30s")]
    ents2 = [("EARLYK", 2), ("LATEK", 2)]
    meta2 = {ents2[0]: {"production_ready": "yes", "anchor_rt_min": "10.0"},
             ents2[1]: {"production_ready": "yes", "anchor_rt_min": "40.0"}}
    a2 = {}
    for r in runs2[:2]:
        a2[("EARLYK", 2, r)] = 1000.0
        a2[("LATEK", 2, r)] = 1000.0
    # run 3: early peptides 2x up, late ones 2x down -- a pure gradient tilt
    a2[("EARLYK", 2, runs2[2])] = 2000.0
    a2[("LATEK", 2, runs2[2])] = 500.0
    all_f = run_factors(ents2, runs2, a2, meta2, ents2)
    e_f = run_factors(ents2, runs2, a2, meta2, [ents2[0]])
    l_f = run_factors(ents2, runs2, a2, meta2, [ents2[1]])
    assert abs(all_f[runs2[2]][0]) < 1e-9, \
        f"the single factor must see NOTHING: +1 and -1 median to 0, got " \
        f"{all_f[runs2[2]][0]}"
    assert abs(e_f[runs2[2]][0] - 1.0) < 1e-9, e_f[runs2[2]]
    assert abs(l_f[runs2[2]][0] + 1.0) < 1e-9, l_f[runs2[2]]
    assert abs((e_f[runs2[2]][0] - l_f[runs2[2]][0]) - 2.0) < 1e-9, \
        "early-minus-late must expose it as 2 log2 (4x)"
    ok += 1
    # a phospho form and its own unmodified partner are BOTH kept out of
    # every loading subset -- the regression test for the defect where the
    # 16-18x pY rise leaked into the "early" loading factor
    ents3 = [("DPHTY[UNIMOD:21]E", 1), ("DPHTY[UNIMOD:21]E", 2),
             ("DPHTYE", 2), ("DTIAKIST", 2), ("DETYVPKAF", 1)]
    meta3 = {k: {"production_ready": "yes",
                 "anchor_rt_min": "10.0" if "DPHT" in k[0] else "30.0"}
             for k in ents3}
    assert substrate_sequences(ents3) == {"DPHTYE"}
    sub = loading_subsets(ents3, meta3)
    for name, ks in sub.items():
        assert not any("DPHT" in k[0] for k in ks), \
            f"subset {name} still contains a DPHTYE form: {ks}"
    assert set(sub["all"]) == {("DTIAKIST", 2), ("DETYVPKAF", 1)}, sub["all"]
    assert sub["construct_noY"] == [("DTIAKIST", 2)], sub["construct_noY"]
    assert sub["bsa"] == [("DETYVPKAF", 1)], sub["bsa"]
    assert sub["early"] == [], "all the early entries here are substrate"
    ok += 1
    # a non-ready entry never enters a loading subset either
    meta3[("DTIAKIST", 2)] = {"production_ready": "no: ion set pending "
                              "Gate 2", "anchor_rt_min": "30.0"}
    assert ("DTIAKIST", 2) not in loading_subsets(ents3, meta3)["all"]
    ok += 1
    print(f"self-test: {ok} assertions passed")
    return 0


def main(argv: list[str] | None = None) -> int:
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    p.add_argument("--protease", choices=["trypsin", "AspN"])
    p.add_argument("--project", default=str(PROJECT))
    p.add_argument("--out-dir", default=None,
                   help="default <project>/quant")
    p.add_argument("--self-test", action="store_true")
    a = p.parse_args(argv)
    if a.self_test:
        return self_test()
    if not a.protease:
        p.error("--protease is required unless --self-test")
    prot, proj = a.protease, Path(a.project)
    out = Path(a.out_dir) if a.out_dir else proj / "quant"
    out.mkdir(parents=True, exist_ok=True)

    entries, runs, areas, meta = load(proj, prot)
    p1 = write_raw(out, prot, entries, runs, areas, meta)
    p2 = write_timepoint(out, prot, entries, runs, areas, meta)
    p3 = write_key(out, prot, entries, meta)
    p4, fac, tilt = write_diagnostics(out, prot, entries, runs, areas,
                                      meta)
    report(prot, entries, runs, areas, meta, fac, tilt)
    print(f"\n  wrote {p1.name}, {p2.name}, {p3.name} and {p4.name} "
          f"-> {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
