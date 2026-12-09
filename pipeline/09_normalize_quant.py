#!/usr/bin/env python3
"""09_normalize_quant.py -- normalise the EphA3 time-course quant on
the construct's own tyrosine-free peptides, split by cysteine.

THE STRATEGY, AND WHY IT IS THE RIGHT SHAPE
===========================================
EphA3 is a tyrosine kinase, so the assumption is that over the time course
the construct's TYROSINE-FREE peptides do not change: there is no residue
in them for the kinase to act on. They are therefore a reference for how
much EphA3 was loaded, measured on EphA3 itself rather than on a carrier
protein. That matters here -- the albumin carrier and the construct were
measured to disagree by a median 1.32x (trypsin) / 1.63x (AspN) per run,
so a carrier-based factor would import a protein that is not the analyte.

The reference is split into TWO CLASSES, and each target is normalised by
its OWN class:

    cysteine-containing, tyrosine-free, construct, unmodified
    cysteine-free,       tyrosine-free, construct, unmodified

Cysteine peptides carry an extra, independent source of run-to-run
variation: the efficiency of reduction and carbamidomethylation. A
Cys-bearing target shares that with the Cys reference and not with the
Cys-free one. Splitting therefore corrects load and alkylation at once,
and the gap between the two factors MEASURES the alkylation effect rather
than absorbing it silently.

WHICH TARGETS DEPEND ON WHICH CLASS
===================================
On these two series the split is not academic:

    EIFTGVEY[p]SSC[cam]DTIAK  (pY937)   -> CYS class
    EIFTGVEYSSC[cam]DTIAK     (partner) -> CYS class
    VLEDDPEAAY[p]TTR / partner          -> Cys-free class
    DPHTY[p]E 1+/2+ / DPHTYE (Y602)     -> Cys-free class

So the Cys class carries pY937, which is also the weakest signal in either
series. The Y602 story does not touch it.

A MEASURED LIMITATION, SURFACED NOT HIDDEN
==========================================
The AspN Cys class has exactly **one** member, `DLAARNILINSNLVC[cam]KVS`,
and that peptide has the worst replicate CV in the series (97 %). A
one-peptide reference does not average anything: it transfers its own
noise onto every Cys target it normalises. On AspN nothing of interest is
a Cys target, so this costs nothing there -- but the script refuses to
pretend. Any class with fewer than `--min-class-n` members is reported,
and `--cys-fallback noncys` substitutes the Cys-free factor so the
alternative is one flag away rather than a code change.

THE FACTOR
==========
Median-of-ratios, the standard robust estimator:

    factor(run, class) = median over reference peptides in that class of
                         log2( area(pep, run) / median over runs of area(pep) )

    normalised area = raw area / 2 ** factor(run, class of that target)

A median over peptides, so one badly behaved reference cannot carry a run.
log2 of a ratio to each peptide's OWN cross-run median, so an abundant and
a faint reference contribute equally. Because every peptide is referenced
to its own median, the factors centre near zero across runs and normalised
areas stay on the raw count scale -- they remain readable as areas.

THE TEST OF WHETHER IT WORKED
=============================
Normalisation is a claim that some of the run-to-run spread is technical.
If the claim is right, the WITHIN-TIMEPOINT replicate CV falls, because
the three prep replicates of one timepoint should agree. If the CV rises,
the reference is injecting more noise than it removes and the
normalisation is making things worse. That comparison -- per (entry,
timepoint), raw CV against normalised CV -- is the decisive output here,
and it is reported before any normalised number is used.

Note the replicates are PREP replicates (one quenched reaction split
across three S-traps), so this tests removal of preparation and
instrument variation, which is exactly what a load factor should remove.

INPUT  : quant/quant_raw_<prot>.tsv, quant/quant_key_<prot>.tsv
         (from 08_quant_table.py)
OUTPUT -> quant/
    norm_factors_<prot>.tsv      the two factors per run, and their gap
    norm_raw_<prot>.tsv          WIDE normalised areas, entry x run
    norm_timepoint_<prot>.tsv    normalised timepoint medians + CV
    norm_cv_comparison_<prot>.tsv  raw CV vs normalised CV, per entry x timepoint
    normalization_<prot>.png     factors per run, CV before/after, key curves

USAGE
=====
    python -I pipeline/09_normalize_quant.py --protease trypsin
    python -I pipeline/09_normalize_quant.py --protease AspN
    python -I pipeline/09_normalize_quant.py --protease AspN --cys-fallback noncys
    python -I pipeline/09_normalize_quant.py --self-test
"""
from __future__ import annotations

import argparse
import csv
import re
from pathlib import Path

import numpy as np

import matplotlib
import os
matplotlib.use("Agg")
import matplotlib.pyplot as plt

#: Project directory holding this pipeline's inputs and outputs. Override with
#: --project or the EPHA3_PROJECT environment variable. Defaults to
#: <repo>/outputs/, anchored to this file rather than the working directory, so
#: the location does not depend on where the script is invoked from.
REPO = Path(__file__).resolve().parent.parent
PROJECT = Path(os.environ.get("EPHA3_PROJECT") or REPO / "outputs")

# The two series spell the short timepoints differently in their run names
# (trypsin `30sec`/`90sec`, AspN `30s`/`90s`). Both map onto one label set.
# This MUST match 08_quant_table.py: the wide table it writes keeps the
# original run spelling in its column headers, so a normaliser that only
# knew TP_ORDER silently dropped trypsin's 30sec and 90sec from every
# per-timepoint aggregate. Found by eye on the first real output; an
# unknown timepoint now refuses rather than disappearing.
TP_CANON = {"noATP": "noATP", "T0": "T0", "30sec": "30s", "30s": "30s",
            "90sec": "90s", "90s": "90s", "6min": "6min", "60min": "60min"}
TP_ORDER = ["noATP", "T0", "30s", "90s", "6min", "60min"]
CONSTRUCT = "FKBP_EphA3"

# Peptides whose normalised curve is drawn in the figure, per protease.
# Named rather than ranked, so the figure does not change shape when the
# numbers do.
OF_INTEREST = {
    "trypsin": [("VLEDDPEAAY[UNIMOD:21]TTR", 2),
                ("VLEDDPEAAYTTR", 2),
                ("EIFTGVEY[UNIMOD:21]SSC[UNIMOD:4]DTIAK", 2),
                ("EIFTGVEYSSC[UNIMOD:4]DTIAK", 2)],
    "AspN": [("DPHTY[UNIMOD:21]E", 1),
             ("DPHTY[UNIMOD:21]E", 2),
             ("DPHTYE", 2)],
}


def strip_mods(ms: str) -> str:
    return re.sub(r"\[[^\]]*\]", "", ms)


def read_tsv(path: Path) -> list[dict]:
    if not path.exists():
        raise SystemExit(f"error: {path} not found. Run "
                         f"08_quant_table.py first.")
    return list(csv.DictReader(
        [l for l in path.read_text().splitlines() if not l.startswith("#")],
        delimiter="\t"))


def tp_of(col: str) -> str:
    """Canonical timepoint of a run column. Refuses an unknown label."""
    raw = col.replace("xic_", "").rsplit("_rep", 1)[0]
    if raw not in TP_CANON:
        raise SystemExit(f"error: run column {col!r} has timepoint {raw!r}, "
                         f"which is not in TP_CANON. Add it rather than "
                         f"letting the timepoint vanish from the aggregates.")
    return TP_CANON[raw]


def cv(vals) -> float:
    v = [x for x in vals if np.isfinite(x)]
    if len(v) < 2 or np.mean(v) <= 0:
        return float("nan")
    return float(np.std(v, ddof=1) / np.mean(v))


def fnum(x: float, nd: int = 6) -> str:
    return "" if x != x else f"{x:.{nd}g}"


def ref_class(key: tuple[str, int], prot_name: str, is_phos: bool) -> str:
    """Which reference class a peptide BELONGS TO, and so is normalised by.

    Decided on the stripped sequence, so a phospho form and its own
    unmodified partner always land in the same class -- otherwise their
    ratio would carry a difference of factors as well as of chemistry.
    """
    return "cys" if "C" in strip_mods(key[0]) else "noncys"


def is_reference(row: dict) -> str:
    """"" if this entry may not be a reference, else its class.

    Four conditions, each for its own reason:
      construct     -- the reference must be the analyte, not the carrier
      not phospho   -- a phospho form is the measurement
      tyrosine-free -- the kinase assumption only protects Tyr-free peptides
      production_ready -- a reference has to be a number we trust
    """
    if row["protein"] != CONSTRUCT:
        return ""
    if row["is_phospho"] == "yes":
        return ""
    if "Y" in row["stripped_sequence"]:
        return ""
    if row["production_ready"] != "yes":
        return ""
    return "cys" if "C" in row["stripped_sequence"] else "noncys"


def factors(refs: dict, runs: list[str], areas: dict) -> dict:
    """{class: {run: (log2 factor, n contributing)}} by median of ratios."""
    out = {}
    for cls, keys in refs.items():
        med = {}
        for k in keys:
            v = [areas[(k, r)] for r in runs
                 if np.isfinite(areas.get((k, r), float("nan")))
                 and areas.get((k, r), -1) > 0]
            med[k] = float(np.median(v)) if v else float("nan")
        per = {}
        for r in runs:
            lr = []
            for k in keys:
                a, m = areas.get((k, r), float("nan")), med.get(k, float("nan"))
                if np.isfinite(a) and a > 0 and np.isfinite(m) and m > 0:
                    lr.append(np.log2(a / m))
            per[r] = (float(np.median(lr)) if lr else float("nan"), len(lr))
        out[cls] = per
    return out


# ---------------------------------------------------------------- loading
def load(proj: Path, prot: str):
    q = proj / "quant"
    key = {(r["modified_sequence"], int(r["precursor_charge"])): r
           for r in read_tsv(q / f"quant_key_{prot}.tsv")}
    rows = read_tsv(q / f"quant_raw_{prot}.tsv")
    fixed = {"modified_sequence", "precursor_charge", "protein",
             "anchor_rt_min", "production_ready"}
    runs = [c for c in rows[0] if c not in fixed]
    areas = {}
    entries = []
    for r in rows:
        k = (r["modified_sequence"], int(r["precursor_charge"]))
        entries.append(k)
        for c in runs:
            areas[(k, c)] = float(r[c]) if r[c] else float("nan")
    return entries, runs, areas, key


# ---------------------------------------------------------------- writing
def write_factors(out: Path, prot: str, runs, fac, refs, used) -> Path:
    p = out / f"norm_factors_{prot}.tsv"
    with p.open("w", newline="") as fh:
        fh.write(f"# {prot}: per-run normalisation factors, median of "
                 f"ratios on the construct's TYROSINE-FREE peptides.\n"
                 f"# EphA3 is a tyrosine kinase, so Tyr-free construct "
                 f"peptides are assumed not to change over the time course "
                 f"and stand in for EphA3 load.\n"
                 f"# Two classes: cysteine-containing and cysteine-free. A "
                 f"target is normalised by its OWN class, so load and "
                 f"alkylation are corrected together.\n"
                 f"# normalised area = raw / 2**factor.  "
                 f"cys_minus_noncys MEASURES the alkylation effect: 0 means "
                 f"the two classes track each other and the split buys "
                 f"nothing.\n"
                 f"# reference peptides -- cys ({len(refs['cys'])}): "
                 f"{', '.join(strip_mods(k[0]) for k in refs['cys'])}\n"
                 f"# reference peptides -- noncys ({len(refs['noncys'])}): "
                 f"{', '.join(strip_mods(k[0]) for k in refs['noncys'])}\n"
                 f"# factor APPLIED to cys targets: {used['cys']}\n")
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["protease", "run", "timepoint", "log2_factor_cys",
                    "n_cys", "log2_factor_noncys", "n_noncys",
                    "cys_minus_noncys_log2", "cys_over_noncys_ratio",
                    "linear_divisor_cys", "linear_divisor_noncys"])
        for r in runs:
            c, nc = fac["cys"][r], fac["noncys"][r]
            d = c[0] - nc[0]
            w.writerow([prot, r, tp_of(r), fnum(c[0], 4), c[1],
                        fnum(nc[0], 4), nc[1], fnum(d, 4),
                        fnum(2.0 ** d, 4) if d == d else "",
                        fnum(2.0 ** c[0], 4) if c[0] == c[0] else "",
                        fnum(2.0 ** nc[0], 4) if nc[0] == nc[0] else ""])
    return p


def write_wide(out: Path, prot: str, entries, runs, norm, key,
               cls_of) -> Path:
    p = out / f"norm_raw_{prot}.tsv"
    with p.open("w", newline="") as fh:
        fh.write(f"# {prot}: NORMALISED areas. raw / 2**factor, where the "
                 f"factor is that run's median-of-ratios over the "
                 f"construct's tyrosine-free peptides of the SAME cysteine "
                 f"class as the target.\n"
                 f"# Still on the raw count scale (each reference is "
                 f"referenced to its own cross-run median), so these read "
                 f"as areas and are comparable to quant_raw_{prot}.tsv.\n"
                 f"# ref_class says which factor was applied to each row. "
                 f"The reference peptides themselves are included and will "
                 f"read flat BY CONSTRUCTION -- they are not evidence.\n")
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["modified_sequence", "precursor_charge", "protein",
                    "anchor_rt_min", "ref_class", "is_reference",
                    "production_ready"]
                   + [r.replace("xic_", "") for r in runs])
        for k in entries:
            md = key[k]
            w.writerow([k[0], k[1], md["protein"], md["anchor_rt_min"],
                        cls_of[k], ("yes" if is_reference(md) else ""),
                        md["production_ready"]]
                       + [fnum(norm.get((k, r), float("nan"))) for r in runs])
    return p


def write_timepoint(out: Path, prot: str, entries, runs, norm, key,
                    cls_of) -> Path:
    p = out / f"norm_timepoint_{prot}.tsv"
    tps = [t for t in TP_ORDER if any(tp_of(r) == t for r in runs)]
    with p.open("w", newline="") as fh:
        fh.write(f"# {prot}: NORMALISED areas collapsed per timepoint -- "
                 f"median over the prep replicates, with their CV.\n"
                 f"# cv_* is a PREP CV. Compare it with the raw CV in "
                 f"norm_cv_comparison_{prot}.tsv: a fall is the evidence "
                 f"that normalisation removed technical variance.\n")
        w = csv.writer(fh, delimiter="\t")
        head = ["modified_sequence", "precursor_charge", "protein",
                "ref_class", "is_reference"]
        for t in tps:
            head += [t, f"cv_{t}"]
        w.writerow(head)
        for k in entries:
            md = key[k]
            row = [k[0], k[1], md["protein"], cls_of[k],
                   ("yes" if is_reference(md) else "")]
            for t in tps:
                v = [norm.get((k, r), float("nan")) for r in runs
                     if tp_of(r) == t]
                v = [x for x in v if np.isfinite(x)]
                c = cv(v)
                row += [fnum(float(np.median(v)) if v else float("nan")),
                        "" if c != c else f"{100*c:.1f}"]
            w.writerow(row)
    return p


def ref_raw_cv(k, runs, areas) -> float:
    """Median within-timepoint RAW CV of one candidate reference peptide.

    Measured on RAW areas, never normalised: the references DEFINE the
    normalisation, so judging them on normalised data would be circular.

    Selecting references on WITHIN-TIMEPOINT scatter is legitimate here and
    selecting on their TIME TREND would not be. These peptides are
    tyrosine-free, so a tyrosine kinase has nothing to do to them and their
    within-timepoint spread carries no information about the treatment --
    it is pure prep + LC noise. A reference is supposed to measure that
    noise; one that measures it badly transfers its own scatter to every
    target in its class.
    """
    tps = [tp for tp in TP_ORDER if any(tp_of(r) == tp for r in runs)]
    v = []
    for tp in tps:
        c = cv([areas.get((k, r), float("nan"))
                for r in runs if tp_of(r) == tp])
        if c == c:
            v.append(c)
    return float(np.median(v)) if v else float("nan")


def write_cv(out: Path, prot: str, entries, runs, areas, norm, key,
             cls_of, used_refs) -> tuple[Path, dict]:
    p = out / f"norm_cv_comparison_{prot}.tsv"
    tps = [t for t in TP_ORDER if any(tp_of(r) == t for r in runs)]
    pairs = []
    rows = []
    for k in entries:
        md = key[k]
        cand = bool(is_reference(md))      # candidate by the sequence rule
        ref = k in used_refs                # actually used to build a factor
        for t in tps:
            rs = [r for r in runs if tp_of(r) == t]
            a = [areas.get((k, r), float("nan")) for r in rs]
            n = [norm.get((k, r), float("nan")) for r in rs]
            ca, cn = cv(a), cv(n)
            rows.append((k, t, cls_of[k], ref, cand, ca, cn))
            # Reference peptides are flat by construction, so including
            # them would manufacture the improvement being tested for.
            if not ref and ca == ca and cn == cn:
                pairs.append((ca, cn))
    with p.open("w", newline="") as fh:
        fh.write(f"# {prot}: the TEST OF WHETHER NORMALISATION WORKED. "
                 f"Within-timepoint prep CV before and after, per (entry, "
                 f"timepoint).\n"
                 f"# The three replicates of one timepoint are one reaction "
                 f"split across three S-traps, so they SHOULD agree. If "
                 f"normalisation removes technical variance the CV falls; if "
                 f"it rises, the reference is adding noise.\n"
                 f"# is_reference rows are EXCLUDED from the summary: they "
                 f"are flat by construction and would manufacture the "
                 f"improvement.\n"
                 f"# is_reference = USED to build a factor. ref_candidate = "
                 f"qualifies by the sequence rule (construct, unmodified, "
                 f"Tyr-free). A candidate that --max-ref-cv declined is "
                 f"`ref_candidate` but NOT `is_reference`, and it then "
                 f"counts as an ordinary test point, which is the honest "
                 f"place for it.\n")
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["protease", "modified_sequence", "precursor_charge",
                    "ref_class", "is_reference", "ref_candidate",
                    "timepoint", "cv_raw_pct",
                    "cv_norm_pct", "cv_change_pct_points", "improved"])
        for k, t, cls, ref, cand, ca, cn in rows:
            ch = (cn - ca) if (ca == ca and cn == cn) else float("nan")
            w.writerow([prot, k[0], k[1], cls, ("yes" if ref else ""),
                        ("yes" if cand else ""), t,
                        "" if ca != ca else f"{100*ca:.1f}",
                        "" if cn != cn else f"{100*cn:.1f}",
                        "" if ch != ch else f"{100*ch:+.1f}",
                        "" if ch != ch else ("yes" if ch < 0 else "")])
    summ = {}
    if pairs:
        ra = np.array([x[0] for x in pairs])
        no = np.array([x[1] for x in pairs])
        summ = {"n": len(pairs),
                "median_raw": float(np.median(ra)),
                "median_norm": float(np.median(no)),
                "frac_improved": float(np.mean(no < ra))}
    return p, summ


# ----------------------------------------------------------------- figure
def draw(out: Path, prot: str, runs, fac, norm, areas, key, summ) -> Path:
    plt.rcParams.update({"font.size": 13, "axes.linewidth": 1.2,
                         "figure.facecolor": "white",
                         "axes.facecolor": "white"})
    fig, ax = plt.subplots(1, 3, figsize=(19, 5.4))
    x = np.arange(len(runs))
    lab = [r.replace("xic_", "") for r in runs]

    # (1) the two factors per run
    a = ax[0]
    a.axhline(0.0, color="#999999", lw=1.0)
    a.plot(x, [fac["noncys"][r][0] for r in runs], "o-", color="#1f6feb",
           lw=2, ms=6, label=f"Cys-free (n={fac['noncys'][runs[0]][1]})")
    a.plot(x, [fac["cys"][r][0] for r in runs], "s-", color="#d1495b",
           lw=2, ms=6, label=f"Cys (n={fac['cys'][runs[0]][1]})")
    a.set_xticks(x)
    a.set_xticklabels(lab, rotation=90, fontsize=9)
    a.set_ylabel("log2 load factor")
    a.legend(frameon=False, fontsize=11)
    a.grid(False)
    for s in ("top", "right"):
        a.spines[s].set_visible(False)

    # (2) CV before vs after, non-reference entries only
    a = ax[1]
    tps = [t for t in TP_ORDER if any(tp_of(r) == t for r in runs)]
    xs, ys = [], []
    for k in {kk for kk, _ in areas}:
        if is_reference(key[k]):
            continue
        for t in tps:
            rs = [r for r in runs if tp_of(r) == t]
            ca = cv([areas.get((k, r), float("nan")) for r in rs])
            cn = cv([norm.get((k, r), float("nan")) for r in rs])
            if ca == ca and cn == cn:
                xs.append(100 * ca)
                ys.append(100 * cn)
    lim = max(xs + ys + [10]) * 1.05
    a.plot([0, lim], [0, lim], color="#999999", lw=1.0)
    a.scatter(xs, ys, s=34, color="#1f6feb", alpha=0.65,
              edgecolors="none")
    a.set_xlim(0, lim)
    a.set_ylim(0, lim)
    a.set_xlabel("prep CV, raw (%)")
    a.set_ylabel("prep CV, normalised (%)")
    if summ:
        a.text(0.04, 0.95, f"below the line = improved\n"
                           f"{100*summ['frac_improved']:.0f} % of "
                           f"{summ['n']} points\n"
                           f"median {100*summ['median_raw']:.1f} % -> "
                           f"{100*summ['median_norm']:.1f} %",
               transform=a.transAxes, va="top", fontsize=11)
    a.grid(False)
    for s in ("top", "right"):
        a.spines[s].set_visible(False)

    # (3) the peptides of interest, normalised
    a = ax[2]
    cols = ["#d1495b", "#e8963a", "#1f6feb", "#30a46c", "#8b5cf6"]
    for i, k in enumerate(OF_INTEREST.get(prot, [])):
        if k not in key:
            continue
        y = []
        for t in tps:
            v = [norm.get((k, r), float("nan")) for r in runs
                 if tp_of(r) == t]
            v = [z for z in v if np.isfinite(z) and z > 0]
            y.append(float(np.median(v)) if v else float("nan"))
        nm = k[0].replace("[UNIMOD:21]", "(p)").replace("[UNIMOD:4]", "")
        a.plot(np.arange(len(tps)), y, "o-", lw=2, ms=7,
               color=cols[i % len(cols)], label=f"{nm[:26]} {k[1]}+")
    a.set_yscale("log")
    a.set_xticks(np.arange(len(tps)))
    a.set_xticklabels(tps, rotation=0)
    a.set_ylabel("normalised area")
    a.legend(frameon=False, fontsize=9.5)
    a.grid(False)
    for s in ("top", "right"):
        a.spines[s].set_visible(False)

    fig.tight_layout()
    p = out / f"normalization_{prot}.png"
    fig.savefig(p, dpi=160, facecolor="white")
    plt.close(fig)
    return p


# -------------------------------------------------------------- reporting
def report(prot: str, runs, fac, refs, summ, used, a) -> None:
    print(f"\n=== {prot}: normalising on the construct's tyrosine-free "
          f"peptides, split by cysteine")
    for cls in ("cys", "noncys"):
        print(f"\n    {cls.upper()} reference ({len(refs[cls])}):")
        for k in refs[cls]:
            print(f"      {strip_mods(k[0])}")
        if len(refs[cls]) < a.min_class_n:
            print(f"      WARNING: only {len(refs[cls])} peptide(s). A "
                  f"reference this thin does not average anything -- it "
                  f"transfers its own noise to every target it normalises.")
    print(f"\n    factor applied to CYS targets: {used['cys']}")

    d = [fac["cys"][r][0] - fac["noncys"][r][0] for r in runs]
    d = [x for x in d if x == x]
    print(f"\n    CYS FACTOR minus CYS-FREE FACTOR")
    if d:
        md = float(np.median([abs(x) for x in d]))
        print(f"      median |difference| {md:.3f} log2 ({2.0**md:.2f}x) "
              f"over {len(d)} runs; range {min(d):+.3f} to {max(d):+.3f}")
        if len(refs["cys"]) < a.min_class_n:
            print(f"      -> NOT INTERPRETABLE AS AN ALKYLATION EFFECT. The "
                  f"Cys class has {len(refs['cys'])} member(s), so this "
                  f"difference is that one peptide's own run-to-run noise, "
                  f"not a property of cysteine chemistry. Read it as a "
                  f"reason to distrust the Cys factor here, not as a "
                  f"measurement. It is harmless only while no target of "
                  f"interest is Cys-bearing -- check which ones are.")
        elif md < 0.1:
            print(f"      -> the two classes TRACK EACH OTHER. Splitting is "
                  f"harmless but buys little; there is no alkylation "
                  f"effect of consequence in these data.")
        else:
            print(f"      -> a real difference, averaged over "
                  f"{len(refs['cys'])} Cys references. The split is doing "
                  f"work: a Cys target normalised on the Cys-free class "
                  f"would carry a {2.0**md:.2f}x systematic error.")

    print(f"\n    DID IT WORK? within-timepoint prep CV, non-reference "
          f"entries only")
    if summ:
        print(f"      median CV  raw {100*summ['median_raw']:.1f} %  ->  "
              f"normalised {100*summ['median_norm']:.1f} %")
        print(f"      improved in {100*summ['frac_improved']:.0f} % of "
              f"{summ['n']} (entry, timepoint) points")
        if summ["median_norm"] < summ["median_raw"]:
            print(f"      -> NORMALISATION HELPS. The reference is removing "
                  f"variance the replicates share, which is what a load "
                  f"factor is supposed to do.")
        else:
            print(f"      -> NORMALISATION DOES NOT HELP on this measure. "
                  f"The reference is adding at least as much noise as it "
                  f"removes; prefer the raw areas, or a thicker reference.")
    else:
        print(f"      no comparable points")


# -------------------------------------------------------------- self test
def self_test() -> int:
    ok = 0
    # class membership is decided on the STRIPPED sequence, so a phospho
    # form and its partner always share a class
    assert ref_class(("EIFTGVEY[UNIMOD:21]SSC[UNIMOD:4]DTIAK", 2), "", True) \
        == "cys"
    assert ref_class(("EIFTGVEYSSC[UNIMOD:4]DTIAK", 2), "", False) == "cys"
    assert ref_class(("DPHTY[UNIMOD:21]E", 1), "", True) == "noncys"
    assert ref_class(("DPHTYE", 2), "", False) == "noncys"
    assert ref_class(("VLEDDPEAAY[UNIMOD:21]TTR", 2), "", True) == "noncys"
    ok += 1
    # reference eligibility: all four conditions bite
    base = {"protein": CONSTRUCT, "is_phospho": "", "stripped_sequence":
            "VSDFGLSR", "production_ready": "yes"}
    assert is_reference(base) == "noncys"
    assert is_reference({**base, "stripped_sequence": "NILINSNLVCK"}) == "cys"
    assert is_reference({**base, "protein": "ALBU_BOVIN"}) == "", \
        "the carrier may not be a reference"
    assert is_reference({**base, "is_phospho": "yes"}) == "", \
        "a phospho form is the measurement"
    assert is_reference({**base, "stripped_sequence": "WTSPEAIAYR"}) == "", \
        "a Tyr-bearing peptide is not protected by the kinase assumption"
    assert is_reference({**base, "production_ready": "no: x"}) == ""
    ok += 1
    # the factor recovers a planted per-run load, per class, independently
    runs = ["xic_noATP_rep1", "xic_T0_rep1", "xic_60min_rep1"]
    refs = {"cys": [("AC", 2), ("BC", 2)], "noncys": [("AN", 2), ("BN", 2)]}
    load = {runs[0]: {"cys": 1.0, "noncys": 1.0},
            runs[1]: {"cys": 4.0, "noncys": 2.0},
            runs[2]: {"cys": 1.0, "noncys": 1.0}}
    base_amp = {("AC", 2): 1000.0, ("BC", 2): 8000.0,
                ("AN", 2): 500.0, ("BN", 2): 2000.0}
    areas = {}
    for cls, keys in refs.items():
        for k in keys:
            for r in runs:
                areas[(k, r)] = base_amp[k] * load[r][cls]
    fac = factors(refs, runs, areas)
    assert abs(fac["cys"][runs[1]][0] - 2.0) < 1e-9, fac["cys"][runs[1]]
    assert abs(fac["noncys"][runs[1]][0] - 1.0) < 1e-9, fac["noncys"][runs[1]]
    assert abs(fac["cys"][runs[0]][0]) < 1e-9
    assert fac["cys"][runs[0]][1] == 2
    ok += 1
    # ...and normalising by the OWN class removes it exactly, while
    # normalising by the WRONG class leaves a 2x error -- the whole reason
    # for splitting
    tgt_c, tgt_n = 300.0, 300.0
    nc = (tgt_c * load[runs[1]]["cys"]) / 2.0 ** fac["cys"][runs[1]][0]
    nn = (tgt_n * load[runs[1]]["noncys"]) / 2.0 ** fac["noncys"][runs[1]][0]
    assert abs(nc - tgt_c) < 1e-9, nc
    assert abs(nn - tgt_n) < 1e-9, nn
    wrong = (tgt_c * load[runs[1]]["cys"]) / 2.0 ** fac["noncys"][runs[1]][0]
    assert abs(wrong / tgt_c - 2.0) < 1e-9, wrong
    ok += 1
    # a zero or negative area contributes no log rather than -inf
    areas[(("AC", 2), runs[0])] = 0.0
    fac2 = factors(refs, runs, areas)
    assert fac2["cys"][runs[0]][1] == 1
    assert np.isfinite(fac2["cys"][runs[0]][0])
    ok += 1
    # cv, and the CV test's direction
    assert abs(cv([90.0, 100.0, 110.0]) - 0.1) < 1e-9
    assert cv([7.0]) != cv([7.0])
    ok += 1
    # timepoint canonicalisation: BOTH spellings resolve, and an unknown
    # one refuses instead of vanishing. The regression test for a real bug
    # -- the wide table keeps the run's own spelling in its column header,
    # and trypsin's `30sec`/`90sec` silently dropped out of every
    # per-timepoint aggregate until this was added.
    assert tp_of("30sec_rep1") == "30s"
    assert tp_of("xic_30s_rep1") == "30s"
    assert tp_of("90sec_rep2") == "90s" and tp_of("90s_rep2") == "90s"
    assert tp_of("noATP_rep3") == "noATP" and tp_of("60min_rep1") == "60min"
    try:
        tp_of("bogus_rep1")
        raise AssertionError("an unknown timepoint must refuse")
    except SystemExit:
        pass
    # every canonical label is reachable, so none can be dropped silently
    assert set(TP_CANON.values()) == set(TP_ORDER), (TP_CANON, TP_ORDER)
    ok += 1
    # a planted PURELY technical per-replicate load must normalise away:
    # CV falls to ~0 on a target, and the reference stays flat
    runs3 = [f"xic_T0_rep{i}" for i in (1, 2, 3)]
    refs3 = {"cys": [], "noncys": [("R1", 2), ("R2", 2)]}
    lf = {runs3[0]: 1.0, runs3[1]: 2.0, runs3[2]: 0.5}
    ar3 = {}
    for k, amp in ((("R1", 2), 1000.0), (("R2", 2), 4000.0),
                   (("TGT", 2), 250.0)):
        for r in runs3:
            ar3[(k, r)] = amp * lf[r]
    f3 = factors(refs3, runs3, ar3)
    n3 = [ar3[(("TGT", 2), r)] / 2.0 ** f3["noncys"][r][0] for r in runs3]
    assert cv([ar3[(("TGT", 2), r)] for r in runs3]) > 0.4, "fixture must " \
        "start with real spread"
    assert cv(n3) < 1e-9, f"a purely technical load must normalise away: {n3}"
    ok += 1
    # ...whereas a BIOLOGICAL change must survive normalisation untouched
    for r in runs3:
        ar3[(("BIO", 2), r)] = 100.0 * lf[r]
    ar3[(("BIO", 2), runs3[2])] *= 5.0          # a real 5x in one replicate
    nb = [ar3[(("BIO", 2), r)] / 2.0 ** f3["noncys"][r][0] for r in runs3]
    assert abs(nb[0] - 100.0) < 1e-9 and abs(nb[1] - 100.0) < 1e-9
    assert abs(nb[2] - 500.0) < 1e-9, f"normalisation must not flatten a " \
        f"real change: {nb}"
    ok += 1
    print(f"self-test: {ok} assertions passed")
    return 0


def main(argv: list[str] | None = None) -> int:
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    p.add_argument("--protease", choices=["trypsin", "AspN"])
    p.add_argument("--project", default=str(PROJECT))
    p.add_argument("--out-dir", default=None, help="default <project>/quant")
    p.add_argument("--cys-fallback", choices=["auto", "none", "noncys"],
                   default="auto",
                   help="what to use for Cys targets when the Cys reference "
                        "class is too thin to trust. 'auto' (default) "
                        "substitutes the Cys-free factor whenever the Cys "
                        "class has fewer than --min-class-n members, since "
                        "a 1-member class is not a median of anything; "
                        "'none' applies it regardless; 'noncys' always "
                        "substitutes")
    p.add_argument("--max-ref-cv", type=float, default=None,
                   help="decline a candidate reference whose MEDIAN "
                        "within-timepoint RAW prep CV exceeds this percent. "
                        "Not circular -- the candidates are tyrosine-free so "
                        "their within-timepoint scatter carries no treatment "
                        "information. Omit to keep every candidate.")
    p.add_argument("--min-class-n", type=int, default=2,
                   help="warn when a reference class has fewer members than "
                        "this -- below 2 nothing is being averaged")
    p.add_argument("--self-test", action="store_true")
    a = p.parse_args(argv)
    if a.self_test:
        return self_test()
    if not a.protease:
        p.error("--protease is required unless --self-test")
    prot, proj = a.protease, Path(a.project)
    out = Path(a.out_dir) if a.out_dir else proj / "quant"
    out.mkdir(parents=True, exist_ok=True)

    entries, runs, areas, key = load(proj, prot)
    refs = {"cys": [], "noncys": []}
    for k in entries:
        cls = is_reference(key[k])
        if cls:
            refs[cls].append(k)
    declined = []
    if a.max_ref_cv is not None:
        for cls in ("cys", "noncys"):
            keep = []
            for k in refs[cls]:
                c = 100.0 * ref_raw_cv(k, runs, areas)
                if c == c and c > a.max_ref_cv:
                    declined.append((k, cls, c))
                else:
                    keep.append(k)
            refs[cls] = keep
    if not refs["noncys"]:
        raise SystemExit(f"error: no Cys-free tyrosine-free construct "
                         f"reference peptide for {prot}"
                         + (f" survives --max-ref-cv {a.max_ref_cv:g}"
                            if a.max_ref_cv is not None else "")
                         + "; cannot normalise.")
    if declined:
        print(f"\n    --max-ref-cv {a.max_ref_cv:g} %: declined "
              f"{len(declined)} candidate reference(s) on RAW within-"
              f"timepoint CV")
        for k, cls, c in sorted(declined, key=lambda x: -x[2]):
            print(f"      {strip_mods(k[0]):36s} {k[1]}+  {cls:6s} "
                  f"median raw CV {c:5.1f} %")
        print(f"      (they are not dropped from the data -- they become "
              f"ordinary test points in norm_cv_comparison)")
    fac = factors(refs, runs, areas)

    # Which factor a Cys target actually gets. Recorded in the output
    # header, because it changes every Cys number in the table.
    use_cys = "cys"
    thin = len(refs["cys"]) < a.min_class_n
    if (a.cys_fallback == "noncys" or not refs["cys"]
            or (a.cys_fallback == "auto" and thin)):
        use_cys = "noncys"
    used = {"cys": (f"the {use_cys} factor"
                    + (" (FALLBACK: the Cys reference was "
                       + ("empty" if not refs["cys"]
                          else f"too thin -- {len(refs['cys'])} peptide(s), "
                               f"below --min-class-n {a.min_class_n}"
                          if thin and a.cys_fallback == "auto" else "declined")
                       + ")" if use_cys != "cys" else "")),
            "noncys": "the noncys factor"}

    cls_of = {k: ref_class(k, prot, key[k]["is_phospho"] == "yes")
              for k in entries}
    norm = {}
    for k in entries:
        src = use_cys if cls_of[k] == "cys" else "noncys"
        for r in runs:
            f = fac[src][r][0]
            v = areas.get((k, r), float("nan"))
            norm[(k, r)] = (v / 2.0 ** f) if (f == f) else float("nan")

    p1 = write_factors(out, prot, runs, fac, refs, used)
    p2 = write_wide(out, prot, entries, runs, norm, key, cls_of)
    p3 = write_timepoint(out, prot, entries, runs, norm, key, cls_of)
    used_refs = set(refs['cys']) | set(refs['noncys'])
    p4, summ = write_cv(out, prot, entries, runs, areas, norm, key,
                        cls_of, used_refs)
    p5 = draw(out, prot, runs, fac, norm, areas, key, summ)
    report(prot, runs, fac, refs, summ, used, a)
    print(f"\n  wrote {p1.name}, {p2.name}, {p3.name}, {p4.name} and "
          f"{p5.name} -> {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
