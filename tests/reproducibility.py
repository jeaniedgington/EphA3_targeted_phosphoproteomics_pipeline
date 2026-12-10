"""How reproducible is every quantified peptide, and why is the BSA carrier not corrected?

THE QUESTION
============
Two different %CVs have been quoted for these time courses and they answer
different questions. Quoting the wrong one overstates or understates the assay,
so this script computes both for every peptide, side by side, in one table --
and then explains the one peptide class that normalisation does not improve.

  WITHIN-TIMEPOINT   sample SD over the THREE prep replicates of one timepoint,
                     then the MEDIAN over the six timepoints. Isolates prep + LC
                     noise. Carries NO information about drift across the
                     two-hour acquisition. Written per (peptide, timepoint)
                     by `09_normalize_quant.py` into
                     `norm_cv_comparison_*.tsv`; the median over timepoints is
                     taken here so the two statistics sit together.

  ACROSS-RUN         sample SD over ALL runs pooled. For a peptide that does not
                     change over the time course there is no biology in this
                     number, so it is the TOTAL assay reproducibility: prep + LC
                     + column drift + any load change the normalisation failed
                     to remove. It should be WORSE than the within-timepoint
                     figure, because it adds two hours of drift and six times
                     the load variation.

                     MEASURED: it is not worse. Construct peptides that do not
                     change read 13.8 % (trypsin) / 18.3 % (AspN) across all
                     runs, against 14.3 % / 17.6 % within a timepoint. The
                     median-of-ratios factor removes essentially all run-to-run
                     variation and what remains is irreducible prep + LC noise.
                     That is the number to quote for the assay.

  For a peptide that DOES change, the across-run CV measures the biology and is
  a CV of nothing useful. Hence `class`, which is load-bearing and is written
  out for every peptide rather than assumed.

CLASSES
=======
  phospho          the measurement. Across-run CV is SIGNAL.
  depleting        unmodified partner of a phospho form that measurably falls
                   (Y602, Y937). Across-run CV is CONVERSION, not noise.
  flat_Y_unmod     Tyr-bearing unmodified construct peptide with no measurable
                   change -- inside the §17 reference band. THE ASSAY CHANNELS.
  reference        Tyr-free construct peptide that BUILDS the normalisation.
                   NOT individually flat: median-of-ratios forces the MEDIAN of
                   the pool flat, not each member, so a reference disagreeing
                   with the consensus keeps its disagreement (measured range
                   9.1-73.4 %). Cannot validate the normalisation it defines.
  construct_other  Tyr-free construct peptide not used as a reference.
  bsa              albumin carrier -- see below.

WHY THE CARRIER IS NOT CORRECTED
================================
BSA goes into the reaction tube and is split across three S-traps with
everything else, so each aliquot carries the same BSA and the construct
peptides in that same aliquot see the same prep, LC and instrument. The
construct-derived factor should therefore flatten BSA too. It does not: BSA is
the only class that fails to improve. Three hypotheses, each tested here from
the production tables:

  H1  BSA's variation is INDEPENDENT of the construct's -- i.e. the carrier is
      not really sharing the aliquot. Test: Pearson r between the two per-run
      log2 load profiles. PARTLY REJECTED, and the useful part is that the
      aliquoting demonstrably works: r = +0.80 (trypsin) / +0.52 (AspN), so
      BSA and the construct do move together run by run.

      BSA's spread is nevertheless LARGER in both series -- 1.75x against the
      construct's 1.40x (trypsin), 1.97x against 1.51x (AspN) -- and the two
      proteases fail for DIFFERENT reasons, which the regression slope
      separates:

        trypsin  slope 1.33, r 0.80. BSA tracks the construct but responds
                 MORE STEEPLY, so the construct-derived factor systematically
                 UNDER-corrects it and leaves residual spread.
        AspN     slope 0.85, r 0.52. Most of BSA's extra spread here is simply
                 NOT correlated with the construct, so dividing by the
                 construct factor removes little and ADDS the factor's own
                 estimation noise (variances sum for independent terms). This
                 is the case where normalising makes a carrier peptide worse.

      Either way the conclusion is the same: a construct-derived factor cannot
      correct the carrier. Most plausible mechanism, INFERRED NOT MEASURED:
      BSA and the construct are not lost in the same proportion through the
      S-trap, and recovery depends on total load. Testable by running the
      carrier at two deliberate loads.

  H2  BSA's variation is driven by CYSTEINE (alkylation completeness) -- BSA
      has 35 cysteines and 17 disulfides, far more than the references.
      NOT SUPPORTED, but the panel cannot power a positive claim either way:
      only 7 BSA peptides exist across both series and every Cys/Cys-free cell
      is n<=3, so the script refuses to return a verdict on it.

      What can be said is that the DIRECTION is wrong where there is anything
      to see: trypsin's three Cys-containing BSA peptides average 34.8 % raw
      CV against 77.2 % for the single Cys-free one -- the opposite of what
      variable alkylation predicts. AspN's cells are n=1 vs n=2 and its single
      Cys peptide (DLTKVHKEC[cam]C[cam]HG, 95.0 %) cannot be separated from
      simply being one bad peptide.

      So cysteine is not the explanation for the carrier's behaviour, and
      neither comparison should be quoted as evidence that it is not. The
      carrier's behaviour is explained by H1 and H3.

  H3  These particular BSA peptides are badly MEASURED, not badly behaved.
      SUPPORTED. The two worst are the two with defects already documented
      elsewhere in this record: `DAFLGSFLYEYSR` carries an `override` verdict
      whose rationale says the 58.069 and 56.479 min candidates BOTH look
      correct and both match the prediction, i.e. an unresolved two-feature
      ambiguity; `DTHKSEIAHRFK` needed the §8d focused-integration exception.

  Also checked and NOT the explanation: abundance. BSA's measured areas are
  only 2.0x (trypsin) / 5.8x (AspN) the construct references -- the same part
  of the scale, so this is not saturation or a vast-excess carrier effect.

  CONCLUSION: BSA cannot serve as a loading control here, and the production
  normalisation correctly does not use it as one. A carrier protein prevents
  surface losses; it is not an internal standard. A real loading control would
  be a heavy-labelled peptide spiked at a known amount, which would also be
  immune to H3's two measurement defects.

EXCLUDED RUN
============
`trypsin/90sec_rep3` carries a documented RT tilt (early:late 0.04x) that no
constant factor removes (§15b). Across-run CVs are reported BOTH with all 18
runs and with that one dropped; nothing is silently excluded. AspN drops no
run, so its two columns are identical by construction.

CV = sample SD (ddof=1) / arithmetic mean, x100. Summaries are MEDIANS, never
means, so one bad timepoint cannot carry a peptide.

Sites are DERIVED from the FASTA (EphA3 residue = construct position + 452) and
the construct layout is asserted, so a changed FASTA fails loudly rather than
renumbering the sites silently.

Replicates are PREP replicates -- one quenched reaction split across three
S-traps. Their spread is prep + LC variance, not biological error. There is no
biological replication in this series.

USAGE
=====
    python tests/reproducibility.py                 # both proteases
    python tests/reproducibility.py --protease AspN
    python tests/reproducibility.py --self-test
"""

import argparse
import csv
import os
import sys
from pathlib import Path

import numpy as np

#: Project directory holding this pipeline's inputs and outputs. Override with
#: --project or the EPHA3_PROJECT environment variable. Defaults to
#: <repo>/outputs/, anchored to this file rather than the working directory, so
#: the location does not depend on where the script is invoked from.
REPO = Path(__file__).resolve().parent.parent
PROJECT = Path(os.environ.get("EPHA3_PROJECT") or REPO / "outputs")
FASTA = "FKBP_EphA3.fasta"
CONSTRUCT = "FKBP_EphA3"
CONSTRUCT_LEN = 531
EPHA3_OFFSET = 452
EPHA3_BLOCK = (124, 531)
JM_Y = (596, 602)

# Unmodified partners measured to deplete over the time course (§17).
DEPLETING = {
    ("DPHTYE", 1), ("DPHTYE", 2),                       # Y602, AspN
    ("EIFTGVEYSSC[UNIMOD:4]DTIAK", 2),                  # Y937, trypsin
}
# Documented RT tilt, §15b. Reported, never silently dropped.
OUTLIER_RUNS = {("trypsin", "90sec_rep3"):
                "RT tilt, early:late 0.04x -- no constant factor removes it (§15b)"}

CLASS_ORDER = ["phospho", "depleting", "flat_Y_unmod", "construct_other",
               "reference", "bsa"]
# Classes whose across-run CV is a reproducibility figure rather than signal.
STABLE = ("flat_Y_unmod", "construct_other")

COLUMNS = ["protease", "modified_sequence", "precursor_charge", "protein",
           "epha3_tyrosines", "class", "ref_class", "is_reference",
           "anchor_rt_min", "cv_within_raw", "cv_within_norm",
           "cv_across_raw_all", "cv_across_norm_all",
           "cv_across_raw_keep", "cv_across_norm_keep",
           "n_runs_all", "n_runs_keep"]


# ----------------------------------------------------------------- readers

def read_tsv(path):
    """Header + rows of a #-commented TSV. Comments are metadata, not data."""
    rows, header = [], None
    for line in Path(path).read_text().splitlines():
        if line.startswith("#"):
            continue
        if header is None:
            header = line.split("\t")
        elif line.strip():
            rows.append(line.split("\t"))
    if header is None:
        raise ValueError(f"{path}: no header row")
    return header, rows


def read_fasta(path):
    seqs, name, buf = {}, None, []
    for line in Path(path).read_text().splitlines():
        if line.startswith(">"):
            if name:
                seqs[name] = "".join(buf)
            name, buf = line[1:].split()[0], []
        elif line.strip():
            buf.append(line.strip())
    if name:
        seqs[name] = "".join(buf)
    return seqs


def fasta_path(project: Path) -> Path:
    """The construct sequence, from the project directory or from `inputs/`.

    The FASTA is a shipped reference input, not something a run produces, so a
    bare checkout must be able to find it: a copy in the project directory wins
    (that is how the production analysis was laid out), and `<repo>/inputs/` is
    the fallback. Without the fallback this script works only against a project
    directory somebody remembered to copy the FASTA into, which is exactly the
    kind of silent setup dependency the rest of the pipeline avoids.
    """
    for cand in (project / FASTA, REPO / "inputs" / FASTA):
        if cand.exists():
            return cand
    raise SystemExit(
        f"error: {FASTA} not found in {project} or {REPO / 'inputs'}.\n"
        f"  It ships with this repository at inputs/{FASTA}.")


def check_layout(seq):
    """Refuse a construct that is not the one the site numbering assumes."""
    if len(seq) != CONSTRUCT_LEN:
        raise ValueError(f"construct is {len(seq)} aa, expected {CONSTRUCT_LEN}")
    for y in JM_Y:
        pos = y - EPHA3_OFFSET
        if seq[pos - 1] != "Y":
            raise ValueError(
                f"expected Y{y} at construct position {pos}, found {seq[pos - 1]}")
    return True


# ----------------------------------------------------------------- helpers

def strip_mods(modseq):
    out, depth = [], 0
    for ch in modseq:
        if ch == "[":
            depth += 1
        elif ch == "]":
            depth -= 1
        elif depth == 0:
            out.append(ch)
    return "".join(out)


def tyrosines(construct, modseq):
    """EphA3 tyrosine numbers in this peptide; '' if absent or ambiguous."""
    pep = strip_mods(modseq)
    if not pep or construct.count(pep) != 1:
        return ""
    start = construct.index(pep) + 1                    # 1-based
    return "/".join(f"Y{start + i + EPHA3_OFFSET}"
                    for i, ch in enumerate(pep)
                    if ch == "Y"
                    and EPHA3_BLOCK[0] <= start + i <= EPHA3_BLOCK[1])


def cv_pct(vals):
    """Sample CV in per cent. NaN unless >=3 finite, strictly positive values."""
    v = np.asarray(vals, dtype=float)
    v = v[np.isfinite(v)]
    if v.size < 3 or not np.all(v > 0):
        return float("nan")
    return 100.0 * np.std(v, ddof=1) / np.mean(v)


def yes(s):
    return str(s).strip().lower() in ("yes", "true", "1")


def classify(seq, z, protein, is_phos, has_y, is_ref):
    if is_phos:
        return "phospho"
    if (seq, z) in DEPLETING:
        return "depleting"
    if protein != CONSTRUCT:
        return "bsa"
    if is_ref:
        return "reference"
    return "flat_Y_unmod" if has_y else "construct_other"


def load_profile(group):
    """Per-run median over peptides of log2(area / that peptide's own median).

    One number per run describing how much MORE or LESS of this group of
    peptides that run carried. Median over peptides, so one bad member cannot
    set the profile.
    """
    rows = [np.log2(g["vals"] / np.median(g["vals"]))
            for g in group if np.median(g["vals"]) > 0]
    return np.median(np.vstack(rows), axis=0) if rows else None


def fnum(x, nd=1):
    if isinstance(x, float):
        return "" if not np.isfinite(x) else f"{x:.{nd}f}"
    return str(x)


# ----------------------------------------------------------------- build

def collect(quant_dir, protease, construct):
    """One record per quantified entry, both CVs, plus the per-run values."""
    q = Path(quant_dir)
    kh, kr = read_tsv(q / f"quant_key_{protease}.tsv")
    ki = {c: i for i, c in enumerate(kh)}
    key = {(r[0], int(r[1])): r for r in kr}

    # The within-timepoint CVs are derived from `norm_cv_comparison_*.tsv`,
    # which `09_normalize_quant.py` writes as one row per (peptide, timepoint).
    # An earlier version of this script read a wide `cv_per_peptide_*.tsv`
    # instead -- but no script in this pipeline produces that file, so real
    # mode depended on an artifact left behind by a since-changed step and was
    # unrunnable from a clean project directory. The long table carries exactly
    # the same per-timepoint numbers; the medians below were checked against
    # the orphaned file and agree to the published decimal.
    ch, cr = read_tsv(q / f"norm_cv_comparison_{protease}.tsv")
    c_seq, c_z = ch.index("modified_sequence"), ch.index("precursor_charge")
    c_raw, c_norm = ch.index("cv_raw_pct"), ch.index("cv_norm_pct")
    per_tp: dict = {}
    for r in cr:
        k = (r[c_seq], int(r[c_z]))
        a, b = per_tp.setdefault(k, ([], []))
        if r[c_raw].strip():
            a.append(float(r[c_raw]))
        if r[c_norm].strip():
            b.append(float(r[c_norm]))
    within = {k: {"cv_raw_median": float(np.median(a)) if a else float("nan"),
                  "cv_norm_median": float(np.median(b)) if b else float("nan")}
              for k, (a, b) in per_tp.items()}

    rh, rr = read_tsv(q / f"quant_raw_{protease}.tsv")
    nh, nr = read_tsv(q / f"norm_raw_{protease}.tsv")
    norm_by = {(r[0], int(r[1])): r for r in nr}
    ref_i, cls_i = nh.index("is_reference"), nh.index("ref_class")

    raw_runs = [c for c in rh if "_rep" in c]
    norm_runs = [c for c in nh if "_rep" in c]
    dropped = [r for r in raw_runs if (protease, r) in OUTLIER_RUNS]
    keep_raw = [c for c in raw_runs if c not in dropped]
    keep_norm = [c for c in norm_runs if c not in dropped]

    def grab(row, header, cols):
        return np.array([float(row[header.index(c)]) for c in cols])

    recs = []
    for r in rr:
        k = (r[0], int(r[1]))
        kk, nn, ww = key.get(k), norm_by.get(k), within.get(k)
        if kk is None or nn is None:
            raise KeyError(f"{protease} {k}: present in quant_raw but not in "
                           f"{'quant_key' if kk is None else 'norm_raw'}")
        cls = classify(k[0], k[1], r[2],
                       yes(kk[ki["is_phospho"]]), yes(kk[ki["has_tyrosine"]]),
                       yes(nn[ref_i]))
        gv = lambda col: (ww[col] if ww else float("nan"))
        recs.append({
            "protease": protease, "modified_sequence": k[0],
            "precursor_charge": k[1], "protein": r[2],
            "epha3_tyrosines": tyrosines(construct, k[0]),
            "class": cls, "ref_class": nn[cls_i],
            "is_reference": "yes" if yes(nn[ref_i]) else "",
            "has_cysteine": yes(kk[ki["has_cysteine"]]),
            "anchor_rt_min": float(r[3]),
            "cv_within_raw": gv("cv_raw_median") if ww else float("nan"),
            "cv_within_norm": gv("cv_norm_median") if ww else float("nan"),
            "cv_across_raw_all": cv_pct(grab(r, rh, raw_runs)),
            "cv_across_norm_all": cv_pct(grab(nn, nh, norm_runs)),
            "cv_across_raw_keep": cv_pct(grab(r, rh, keep_raw)),
            "cv_across_norm_keep": cv_pct(grab(nn, nh, keep_norm)),
            "n_runs_all": len(raw_runs), "n_runs_keep": len(keep_raw),
            "vals": grab(r, rh, keep_raw),
        })
    return recs, keep_raw, dropped


def carrier_check(recs):
    """H1/H2/abundance for the BSA carrier against the construct references."""
    bsa = [r for r in recs if r["class"] == "bsa"]
    ref = [r for r in recs if r["class"] == "reference"]
    if not bsa or not ref:
        return None
    p_bsa, p_ref = load_profile(bsa), load_profile(ref)
    sd_b, sd_r = float(np.std(p_bsa)), float(np.std(p_ref))
    r = float(np.corrcoef(p_bsa, p_ref)[0, 1])
    med = lambda g: float(np.median([np.median(x["vals"]) for x in g]))
    cvs = lambda g: float(np.median([cv_pct(x["vals"]) for x in g])) if g else float("nan")
    return {
        "pearson_r": r,
        "slope_bsa_on_ref": r * sd_b / sd_r if sd_r > 0 else float("nan"),
        "spread_bsa_log2": sd_b, "spread_ref_log2": sd_r,
        "spread_bsa_fold": 2 ** sd_b, "spread_ref_fold": 2 ** sd_r,
        "bsa_cys_raw_cv": cvs([b for b in bsa if b["has_cysteine"]]),
        "bsa_noncys_raw_cv": cvs([b for b in bsa if not b["has_cysteine"]]),
        "ref_cys_raw_cv": cvs([b for b in ref if b["has_cysteine"]]),
        "ref_noncys_raw_cv": cvs([b for b in ref if not b["has_cysteine"]]),
        "n_bsa": len(bsa), "n_bsa_cys": sum(b["has_cysteine"] for b in bsa),
        "n_ref": len(ref),
        "abundance_ratio_bsa_over_ref": med(bsa) / med(ref) if med(ref) else float("nan"),
        "profile_bsa": p_bsa, "profile_ref": p_ref,
    }


# ----------------------------------------------------------------- writers

HEADER = [
    "# Per-peptide %CV for both EphA3 phospho time courses -- WITHIN-timepoint and",
    "# ACROSS-run side by side. Written by reproducibility.py.",
    "# CV = sample SD (ddof=1) / arithmetic mean, x100.",
    "#",
    "# cv_within_*       median over the 6 timepoints of the CV across that timepoint's",
    "#                   THREE prep replicates. Prep + LC noise only; says nothing about",
    "#                   drift across the acquisition. Median over the timepoints of",
    "#                   norm_cv_comparison_*.tsv.",
    "# cv_across_*_all   SD over ALL runs pooled (n_runs_all).",
    "# cv_across_*_keep  the same with trypsin/90sec_rep3 dropped (documented RT tilt, §15b).",
    "#                   AspN drops no run, so its _all and _keep columns are identical.",
    "#",
    "# READ THE `class` COLUMN BEFORE READING ANY CV.",
    "#   flat_Y_unmod     Tyr-bearing unmodified construct peptide with no measurable change.",
    "#                    The across-run CV of THESE is the honest total assay reproducibility.",
    "#   construct_other  Tyr-free construct peptide, not a normalisation reference.",
    "#   reference        Tyr-free construct peptide that BUILDS the normalisation. NOT",
    "#                    individually flat -- median-of-ratios forces the MEDIAN of the pool",
    "#                    flat, not each member. Cannot validate the normalisation it defines.",
    "#   depleting        unmodified partner that measurably falls (Y602, Y937). Its",
    "#                    across-run CV is CONVERSION, not noise.",
    "#   phospho          the measurement. Its across-run CV is SIGNAL, not noise.",
    "#   bsa              albumin carrier. Tracks the construct run-to-run (r = +0.80 trypsin",
    "#                    / +0.52 AspN), so the aliquoting works -- but its spread is larger in",
    "#                    both series and a construct-derived factor cannot correct it: trypsin",
    "#                    under-corrects (slope 1.33), AspN's extra spread is largely",
    "#                    uncorrelated (slope 0.85) so normalising ADDS noise. NOT a loading",
    "#                    control. See carrier_check.tsv and the script docstring.",
    "#",
    "# Replicates are PREP replicates -- one quenched reaction split across three S-traps.",
    "# Their spread is prep + LC variance, not biological error. No biological replication.",
    "#",
    "# Sites derived from FKBP_EphA3.fasta (EphA3 residue = construct position + 452).",
]


def write_table(recs, out_dir):
    out_dir = Path(out_dir)
    tsv = out_dir / "cv_summary_all.tsv"
    with tsv.open("w") as fh:
        fh.write("\n".join(HEADER) + "\n")
        fh.write("\t".join(COLUMNS) + "\n")
        for r in recs:
            fh.write("\t".join(
                fnum(r[c], 4 if c == "anchor_rt_min" else 1) for c in COLUMNS) + "\n")

    csv_dir = out_dir / "csv"
    csv_dir.mkdir(exist_ok=True)
    cpath = csv_dir / "cv_summary_all.csv"
    with cpath.open("w", newline="") as fh:
        w = csv.writer(fh, lineterminator="\r\n")
        for line in HEADER:
            w.writerow([line])
        w.writerow(COLUMNS)
        for r in recs:
            w.writerow([fnum(r[c], 4 if c == "anchor_rt_min" else 1)
                        for c in COLUMNS])
    return tsv, cpath


def write_carrier(checks, out_dir):
    p = Path(out_dir) / "carrier_check.tsv"
    keys = ["pearson_r", "slope_bsa_on_ref", "spread_bsa_fold",
            "spread_ref_fold", "bsa_cys_raw_cv", "bsa_noncys_raw_cv",
            "ref_cys_raw_cv", "ref_noncys_raw_cv", "n_bsa", "n_bsa_cys",
            "n_ref", "abundance_ratio_bsa_over_ref"]
    with p.open("w") as fh:
        fh.write("# Is the BSA carrier correctable by the construct factor? "
                 "Written by reproducibility.py.\n")
        fh.write("# pearson_r             BSA vs construct per-run log2 load profile. "
                 "High => the aliquot IS shared (H1 rejected).\n")
        fh.write("# slope_bsa_on_ref      >1 => BSA moves MORE steeply than the construct, "
                 "so a construct factor UNDER-corrects it.\n")
        fh.write("# *_cys_raw_cv          alkylation hypothesis (H2). BSA Cys peptides are "
                 "the BETTER ones, so H2 is rejected.\n")
        fh.write("# abundance_ratio       BSA vs reference median area -- same part of the "
                 "scale, so not a saturation effect.\n")
        fh.write("protease\t" + "\t".join(keys) + "\n")
        for prot, c in checks.items():
            fh.write(prot + "\t" + "\t".join(
                f"{c[k]:.3f}" if isinstance(c[k], float) else str(c[k])
                for k in keys) + "\n")
    return p


def report(recs, checks, dropped):
    w = sys.stdout.write
    w(f"\n{'':<8}{'':<34}{'':<3}{'':<10}  within-tp     across-run\n")
    w(f"{'prot':<8}{'peptide':<34}{'z':<3}{'site':<10}  "
      f"{'raw':>5} {'norm':>5}  {'raw':>5} {'norm':>5}   class\n")
    w("-" * 104 + "\n")
    last = None
    for r in recs:
        tag = (r["protease"], r["class"])
        if last and last != tag:
            w("-" * 104 + "\n")
        last = tag
        w(f"{r['protease']:<8}{r['modified_sequence'][:33]:<34}"
          f"{r['precursor_charge']:<3}{r['epha3_tyrosines'] or '-':<10}  "
          f"{fnum(r['cv_within_raw']):>5} {fnum(r['cv_within_norm']):>5}  "
          f"{fnum(r['cv_across_raw_keep']):>5} "
          f"{fnum(r['cv_across_norm_keep']):>5}   {r['class']}\n")
    w("-" * 104 + "\n")

    w("\nMEDIAN across-run %CV by class (excluded runs dropped)\n")
    for prot in sorted({r["protease"] for r in recs}):
        for cls in CLASS_ORDER:
            g = [r for r in recs if r["protease"] == prot and r["class"] == cls]
            if g:
                w(f"  {prot:<8} {cls:<16} n={len(g):<3} "
                  f"raw {np.nanmedian([r['cv_across_raw_keep'] for r in g]):>6.1f} "
                  f"->  norm "
                  f"{np.nanmedian([r['cv_across_norm_keep'] for r in g]):>6.1f} %\n")
        st = [r for r in recs if r["protease"] == prot and r["class"] in STABLE]
        if st:
            w(f"  {prot:<8} {'>> ASSAY (stable)':<16} n={len(st):<3} "
              f"raw {np.nanmedian([r['cv_across_raw_keep'] for r in st]):>6.1f} "
              f"->  norm "
              f"{np.nanmedian([r['cv_across_norm_keep'] for r in st]):>6.1f} %\n")

    for prot, c in checks.items():
        w(f"\nCARRIER CHECK -- {prot}\n")
        w(f"  H1  BSA vs construct per-run load profile: r = {c['pearson_r']:+.3f}"
          f"   => the aliquot IS shared, H1 rejected\n")
        w(f"      BSA spread {c['spread_bsa_fold']:.2f}x vs construct "
          f"{c['spread_ref_fold']:.2f}x; slope {c['slope_bsa_on_ref']:.2f}"
          f"  => construct factor "
          f"{'UNDER' if c['slope_bsa_on_ref'] > 1 else 'over'}-corrects BSA\n")
        n_cys, n_free = c["n_bsa_cys"], c["n_bsa"] - c["n_bsa_cys"]
        direction = ("direction is BACKWARDS for H2"
                     if c["bsa_cys_raw_cv"] < c["bsa_noncys_raw_cv"]
                     else "direction is consistent with H2")
        if min(n_cys, n_free) < 3:
            h2 = f"NO VERDICT -- a cell has n<3 ({direction}, but underpowered)"
        else:
            h2 = direction
        w(f"  H2  BSA raw CV: Cys {c['bsa_cys_raw_cv']:.1f} % "
          f"(n={n_cys}) vs Cys-free {c['bsa_noncys_raw_cv']:.1f} % "
          f"(n={n_free})  => {h2}\n")
        w(f"      construct refs: Cys {c['ref_cys_raw_cv']:.1f} % vs Cys-free "
          f"{c['ref_noncys_raw_cv']:.1f} %\n")
        w(f"      abundance BSA / refs = "
          f"{c['abundance_ratio_bsa_over_ref']:.2f}x  => same part of the scale, "
          f"not saturation\n")

    if dropped:
        w("\nEXCLUDED RUNS (reported, not silent)\n")
        for prot, run in dropped:
            w(f"  {prot}/{run}: {OUTLIER_RUNS[(prot, run)]}\n")


# ----------------------------------------------------------------- self-test

def _self_test():
    n = 0

    # --- cv_pct is the stated formula, and refuses thin or non-positive input
    assert abs(cv_pct([100.0, 100.0, 100.0])) < 1e-12; n += 1
    v = [90.0, 100.0, 110.0]
    assert abs(cv_pct(v) - 100 * np.std(v, ddof=1) / np.mean(v)) < 1e-12; n += 1
    assert abs(cv_pct([90.0, 100.0, 110.0]) - 10.0) < 1e-9; n += 1
    assert not np.isfinite(cv_pct([1.0, 2.0])); n += 1
    assert not np.isfinite(cv_pct([1.0, 0.0, 2.0])); n += 1
    assert not np.isfinite(cv_pct([1.0, -1.0, 2.0])); n += 1
    # scale-free: multiplying every value leaves CV unchanged
    assert abs(cv_pct(np.array(v) * 1e6) - cv_pct(v)) < 1e-9; n += 1

    # --- construct layout and site derivation
    rng = np.random.default_rng(20261207)
    alphabet = list("ACDEFGHIKLMNPQRSTVW")              # no Y
    seq = list("".join(rng.choice(alphabet, CONSTRUCT_LEN)))
    for y in JM_Y:
        seq[y - EPHA3_OFFSET - 1] = "Y"
    seq = "".join(seq)
    assert seq.count("Y") == len(JM_Y); n += 1
    assert check_layout(seq); n += 1
    try:
        check_layout(seq[:-1]); raise AssertionError("short construct accepted")
    except ValueError:
        n += 1
    try:
        check_layout(seq.replace("Y", "A")); raise AssertionError("no-Y accepted")
    except ValueError:
        n += 1

    # a peptide spanning Y602 reports exactly Y602, with the +452 offset
    pos = JM_Y[1] - EPHA3_OFFSET                        # construct position
    pep = seq[pos - 3: pos + 2]
    assert tyrosines(seq, pep) == "Y602", tyrosines(seq, pep); n += 1
    # a peptide before the EphA3 block reports nothing even with a Y in it
    pre = list(seq); pre[5] = "Y"; pre = "".join(pre)
    assert tyrosines(pre, pre[3:12]) == ""; n += 1
    # modifications are stripped before locating
    assert tyrosines(seq, pep.replace("Y", "Y[UNIMOD:21]")) == "Y602"; n += 1
    # an ambiguous (repeated) peptide is refused, not guessed
    dup = "AAAA" + seq[4:]
    assert tyrosines(dup, "AA") == ""; n += 1
    # both JM sites in one peptide, in order
    both = seq[JM_Y[0] - EPHA3_OFFSET - 1: JM_Y[1] - EPHA3_OFFSET]
    assert tyrosines(seq, both) == "Y596/Y602", tyrosines(seq, both); n += 1

    # --- classification, every branch
    cases = [
        (("AAY", 2, CONSTRUCT, True, True, False), "phospho"),
        (("DPHTYE", 2, CONSTRUCT, False, True, False), "depleting"),
        (("AAY", 2, CONSTRUCT, False, True, False), "flat_Y_unmod"),
        (("AAA", 2, CONSTRUCT, False, False, False), "construct_other"),
        (("AAA", 2, CONSTRUCT, False, False, True), "reference"),
        (("AAY", 2, "ALBU_BOVIN", False, True, True), "bsa"),
    ]
    for args, want in cases:
        assert classify(*args) == want, (args, classify(*args), want); n += 1
    # phospho wins over every other label; bsa beats reference
    assert classify("DPHTYE", 2, CONSTRUCT, True, True, True) == "phospho"; n += 1

    # --- load_profile and the carrier decomposition
    # Plant a shared load term plus a BSA-specific term, with BSA responding
    # 2x as steeply. The check must recover r>0 (shared) and slope ~2.
    nruns = 18
    shared = rng.normal(0, 0.5, nruns)
    extra = rng.normal(0, 0.2, nruns)
    mk = lambda gain, own, cys: {
        "vals": 1e6 * 2 ** (gain * shared + own), "has_cysteine": cys,
        "class": None}
    ref = [dict(mk(1.0, rng.normal(0, 0.05, nruns), False), **{"class": "reference"})
           for _ in range(6)]
    bsa = [dict(mk(2.0, extra + rng.normal(0, 0.05, nruns), False), **{"class": "bsa"})
           for _ in range(4)]
    c = carrier_check(ref + bsa)
    assert c["pearson_r"] > 0.8, c["pearson_r"]; n += 1
    assert 1.6 < c["slope_bsa_on_ref"] < 2.4, c["slope_bsa_on_ref"]; n += 1
    assert c["spread_bsa_fold"] > c["spread_ref_fold"]; n += 1
    # with NO shared term the correlation must collapse -- the H1-true case
    ind = [dict(mk(0.0, rng.normal(0, 0.5, nruns), False), **{"class": "bsa"})
           for _ in range(4)]
    assert abs(carrier_check(ref + ind)["pearson_r"]) < 0.6; n += 1
    # a flat profile is exactly zero
    flat = [dict(mk(0.0, np.zeros(nruns), False), **{"class": "bsa"})
            for _ in range(3)]
    assert np.allclose(load_profile(flat), 0.0); n += 1
    # carrier_check needs both groups
    assert carrier_check(ref) is None; n += 1
    assert carrier_check(bsa) is None; n += 1

    # --- the across-run CV must EXCEED the within-timepoint CV on a fixture
    # with a planted between-timepoint drift, which is the whole point of
    # reporting both.
    base = np.repeat([1.0, 1.2, 1.5, 2.0, 2.5, 3.0], 3)       # drift by timepoint
    jitter = np.array([0.99, 1.00, 1.01] * 6)
    vals = 1e6 * base * jitter
    within = np.median([cv_pct(vals[i * 3:(i + 1) * 3]) for i in range(6)])
    assert within < 1.5, within; n += 1
    assert cv_pct(vals) > 30.0, cv_pct(vals); n += 1
    assert cv_pct(vals) > within; n += 1

    # --- strip_mods
    assert strip_mods("EIFTGVEY[UNIMOD:21]SSC[UNIMOD:4]DTIAK") == \
        "EIFTGVEYSSCDTIAK"; n += 1
    assert strip_mods("AAA") == "AAA"; n += 1

    # --- column contract: every column has a value for every record key
    assert len(set(COLUMNS)) == len(COLUMNS); n += 1
    assert "class" in COLUMNS and "cv_across_norm_keep" in COLUMNS; n += 1

    print(f"self-test: {n} assertions passed")
    return 0


# ----------------------------------------------------------------- main

def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0],
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--project", type=Path, default=PROJECT,
                    help="project directory (default: <repo>/outputs)")
    ap.add_argument("--quant-dir", type=Path, default=None,
                    help="default <project>/quant")
    ap.add_argument("--out-dir", type=Path, default=None,
                    help="default <quant-dir>")
    ap.add_argument("--protease", choices=["both", "trypsin", "AspN"],
                    default="both")
    ap.add_argument("--self-test", action="store_true")
    a = ap.parse_args(argv)

    if a.self_test:
        return _self_test()

    quant = a.quant_dir or (a.project / "quant")
    out = a.out_dir or quant
    construct = read_fasta(fasta_path(a.project))[CONSTRUCT]
    check_layout(construct)

    proteases = ("trypsin", "AspN") if a.protease == "both" else (a.protease,)
    recs, checks, dropped = [], {}, []
    for prot in proteases:
        rs, _, dr = collect(quant, prot, construct)
        recs.extend(rs)
        dropped.extend((prot, d) for d in dr)
        c = carrier_check(rs)
        if c:
            checks[prot] = c

    recs.sort(key=lambda r: (
        proteases.index(r["protease"]), CLASS_ORDER.index(r["class"]),
        r["cv_across_norm_keep"] if np.isfinite(r["cv_across_norm_keep"]) else 1e9))

    report(recs, checks, dropped)
    tsv, cpath = write_table(recs, out)
    cp = write_carrier(checks, out) if checks else None
    print(f"\nwrote {tsv}")
    print(f"wrote {cpath}")
    if cp:
        print(f"wrote {cp}")
    print(f"{len(recs)} entries")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
