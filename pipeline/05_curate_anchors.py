#!/usr/bin/env python3
"""Turn RT proposals into a vetted anchor table -- 261202 EphA3 time courses.

WHAT THIS IS
------------
`04_score_targets.py` proposes an RT per entry. Nothing downstream may use
a proposal. This script applies the curation decisions and writes
`anchors_curated_<prot>.tsv`, the only table quant is allowed to read.

Four verdicts, each with a written rationale in the output:

  accept    the automated proposal is adopted as-is
  override  the proposal is replaced by a hand-validated RT (a "pin")
  reject    the entry is integrated but excluded from normalisation and from
            the RT-alignment anchor set
  (blank)   pending -- needs a vetting panel before anything uses it

ACCEPTANCE RULE -- tier 1 AND a stable RT
-----------------------------------------
Tier alone is not enough. Several tier-1 entries carry a cross-run RT MAD of
0.4-1.4 min, which cannot be chromatography: run offsets across this series are
+/-0.2 min, and F8 measured fragment apex reproducibility at a median SD of
**1.24 s (0.02 min)** at fixed load. A MAD above ~0.3 min is 15x that, which
means the feature finder is choosing *different features in different runs*,
not that the peptide is moving.

So acceptance requires `auto_tier == 1` **and** `rt_mad_min <= --max-rt-mad`
(default 0.30). A tier-1 entry that fails the stability test goes to pending
with the reason recorded, rather than being accepted on its tier.

THE PINS -- and the evidence behind each
----------------------------------------
Only RTs with a documented, hand-validated basis are pinned. Each carries its
provenance into the `rationale` column, so no pin is an unsourced number.

  DPHTYE 2+              -> 11.60   Resolved 2 Dec 2026: the unmodified Y602
                                    peptide elutes at ~11.5 min (integration
                                    window 11.60 +/- 0.40). 13.4, 45.05 and
                                    49.7-54.4 min were each examined and ruled
                                    out. The automated finder returns NO
                                    co-eluting feature here in any run.
  DPHTY[+80]E 2+         ->  9.70   261125: ATP-dependent pY-DPHTYE at
                                    9.69-9.70 min, with the unmodified channel
                                    verified EMPTY at 9.70 -- so the signal is
                                    not an unmodified-peptide artefact.
  DPHTY[+80]E 1+         ->  9.70   Same peptidoform, same retention; only the
                                    charge differs.
  EIFTGVEY[+80]SSC[+57]DTIAK 2+     unmod apex + VETTED_GAPS -1.06 min
                                    (261123 PROVENANCE D7, hand-vetted on the
                                    panels). **This is the one DERIVED pin** --
                                    the gap was validated, not the apex itself.
                                    Computed from this run's own accepted
                                    unmodified apex, not from 261123's.

THE REJECTS
-----------
  WTSPEAIAY[+80]R 2+     at 46.94 min. This project already records 46.8 min as
                         "the one known interference artifact (pY-WTSPEAIAYR at
                         46.8 min) **passes the gates**". The automated pass
                         reproduces it at 46.94. No validated true RT for this
                         form exists, so it is rejected rather than re-pinned.

Plus everything caught by the automatic rule below.

THE AUTOMATIC PHOSPHO-GAP RULE
------------------------------
Phosphorylation adds a phosphate and makes a peptide *more polar*, so on
reversed phase the phospho form elutes **at or before** its unmodified partner.
A phospho form proposed well *after* its own unmodified partner is therefore
chromatographically implausible and is almost certainly an interferent.

Measured precedent in this project: the three recorded trypsin pair gaps were
-4.58, -1.06 and **+12.37** min, and that third one (`WTSPEAIAY[+80]R`) is the
documented artifact. The rule mechanises that observation:

  pair_gap = phospho proposed RT - unmodified accepted RT
  pair_gap > +`--max-positive-gap` (default 1.0 min)  ->  reject, with the
  gap written into the rationale.

A gap is only computed where the unmodified partner was itself accepted, so
the rule never fires off one unvetted number. Negative and small gaps are
reported but never auto-accepted -- a plausible gap is not evidence of
identity, only the absence of one disproof.

Self-contained single file.

Usage
-----
    python pipeline/05_curate_anchors.py --protease trypsin --reviewer <name>
    python pipeline/05_curate_anchors.py --protease AspN    --reviewer <name>
"""

from __future__ import annotations

import argparse
import csv
import datetime as _dt
import hashlib
import json
import os
import re
import sys
from pathlib import Path

#: Project directory holding this pipeline's inputs and outputs. Override with
#: --project or the EPHA3_PROJECT environment variable. Defaults to
#: <repo>/outputs/, anchored to this file rather than the working directory, so
#: the location does not depend on where the script is invoked from.
REPO = Path(__file__).resolve().parent.parent
PROJECT = Path(os.environ.get("EPHA3_PROJECT") or REPO / "outputs")

#: (modseq, charge) -> (rt_min or None, basis). `None` means "derive it", see
#: DERIVED_PINS. Every entry's basis is reproduced in the output rationale.
PINS: dict[str, dict[tuple[str, int], tuple[float | None, str]]] = {
    "AspN": {
        ("DPHTYE", 2): (
            11.60,
            "hand-validated 2 Dec 2026: unmodified Y602 peptide elutes ~11.5 "
            "min (window 11.60 +/- 0.40); 13.4 / 45.05 / 49.7-54.4 min each "
            "examined and ruled out. Automated pass finds no co-eluting "
            "feature in any of 18 runs."),
        ("DPHTY[UNIMOD:21]E", 2): (
            9.70,
            "hand-validated 261125: ATP-dependent pY-DPHTYE at 9.69-9.70 min; "
            "unmodified channel verified EMPTY at 9.70, so the signal is not "
            "an unmodified-peptide artefact."),
        ("DPHTY[UNIMOD:21]E", 1): (
            9.70,
            "same peptidoform and retention as the 2+ form; only charge "
            "differs. Hand-validated 261125."),
    },
    "trypsin": {
        ("EIFTGVEY[UNIMOD:21]SSC[UNIMOD:4]DTIAK", 2): (
            None,
            "DERIVED pin: accepted unmodified apex + VETTED_GAPS -1.06 min "
            "(261123 PROVENANCE D7, gap hand-vetted on the panels). The GAP "
            "was validated, not this apex."),
    },
}

#: The gap is applied to this unmodified partner's accepted RT.
DERIVED_PINS: dict[str, dict[tuple[str, int], tuple[str, int, float]]] = {
    "trypsin": {
        ("EIFTGVEY[UNIMOD:21]SSC[UNIMOD:4]DTIAK", 2):
            ("EIFTGVEYSSC[UNIMOD:4]DTIAK", 2, -1.06),
    },
    "AspN": {},
}

#: Entries held PENDING despite passing the acceptance rule, because an
#: independent prior measurement disagrees. Holding is the honest action when
#: two methods conflict and nothing distinguishes them -- accepting either would
#: be a coin flip dressed as a result.
HOLDS: dict[str, dict[tuple[str, int], str]] = {
    "trypsin": {},
    "AspN": {},
}


#: Entries adjudicated on a per-entry RT-conflict evidence panel.
#: These take precedence over HOLDS and over the stability rule, because a
#: human looked at the XICs, butterfly and mass errors. `rt` None = confirm the
#: automated proposal; a number = override it.
PANEL_VERDICTS: dict[str, dict[tuple[str, int], tuple[str, float | None, str]]] = {
    "trypsin": {
        ("TTGDWLNGVWTAHC[UNIMOD:4]K", 3): ("accept", None, (
            "PANEL-REVIEWED 3 Dec 2026, resolving the 4.08 min conflict with "
            "the 261123 hand anchor (40.320 min). The 44.398 min feature is "
            "the peptide: cosine 0.9893 against a degeneracy ceiling of "
            "0.7154 (margin +0.274), all 6 quant ions present in correct "
            "proportion, all mass errors within 0.039 Da. The 40.320 min "
            "feature -- though 64x larger and carrying a strong MS1 precursor "
            "with a good isotope envelope -- has cosine 0.7363, clearing its "
            "ceiling by only 0.021, with y5 absent entirely and y12 near "
            "zero where Prosit predicts 0.48 and 0.29. That pattern is a "
            "co-isolating abundant species sharing this precursor m/z within "
            "the 2 Th window, not this peptide. Absence of an MS1 precursor "
            "at 44.398 is NOT disqualifying: a species giving usable MS2 in a "
            "targeted method can sit below MS1 detection, which is the reason "
            "for targeted acquisition. CONSEQUENCE: any prior quantification "
            "of this peptide taken at 40.320 min measured the interferent."),
        ),

        # ---- batch 2: pending-entry vetting panels of 3 Dec 2026.
        # All six are `override`, not `accept`: the stored proposal is the
        # off-peak value the co-elution finder produced from maxima on the
        # peak's TAIL, and the RT below is the cross-run consensus peak.
        # Reviewed on panels showing one run per timepoint at a SHARED
        # retention time, so run-to-run drift could not be mistaken for a
        # second locus.
        ("ETYGDMADC[UNIMOD:4]C[UNIMOD:4]EK", 2): ("override", 18.647, (
            "PANEL-REVIEWED 3 Dec 2026: candidate 1 is clearly correct. One "
            "peak per run in all 18 runs, drift 18.460-18.860 min (span "
            "0.400). The 4.32 min 'co-eluting region' and the 1.400 min RT "
            "MAD that held this entry were the finder wrapping the peak's "
            "tail, not competing loci. Proposal 18.981 superseded.")),
        ("VLEDDPEAAYTTR", 2): ("override", 27.327, (
            "PANEL-REVIEWED 3 Dec 2026: candidate 1 is clearly correct. One "
            "peak per run in all 18, prominence 9892x, cosine 0.980 vs "
            "ceiling 0.845, drift span 0.347 min. The held proposal of 26.327 "
            "was 1.00 min off-peak. INDEPENDENT CHECK: 261123 hand-vetted the "
            "pY gap for this pair at -4.580 min and the accepted pY form "
            "sits at 22.796, giving 22.796-27.327 = -4.531 -- agreement to "
            "0.05 min, where the old proposal would have given -3.53 and "
            "contradicted the hand vetting by a minute. COMPLETES THE Y779 "
            "unmodified+phospho PAIR.")),
        ("FEQIVSILDK", 2): ("override", 47.634, (
            "PANEL-REVIEWED 3 Dec 2026: candidate 1 is clearly correct. One "
            "sharp peak per run, prominence 1759x, cosine 0.996 vs ceiling "
            "0.537 in 16/18 runs, mass deviation -0.012 Da, drift span 0.267 "
            "min. Proposal 46.986 sat on the tail, 0.65 min early. "
            "Tyrosine-free EphA3 peptide: joins the trypsin non-Cys "
            "normaliser class.")),
        ("WTSPEAIAYR", 2): ("override", 34.484, (
            "PANEL-REVIEWED 3 Dec 2026: candidate 1 is clearly correct. One "
            "peak per run, prominence 6015x, cosine 0.996 vs ceiling 0.671, "
            "drift span 0.267 min. Proposal 33.706 was 0.78 min off-peak. "
            "NOTE: this is the UNMODIFIED form; its phospho form remains "
            "rejected as the documented 46.8 min interference artifact.")),
        ("NILINSNLVC[UNIMOD:4]K", 2): ("override", 39.846, (
            "PANEL-REVIEWED 3 Dec 2026: candidate 1 is clearly correct. "
            "Prominence 8706x, cosine 0.959 vs ceiling 0.517, 18/18 runs, "
            "drift span 0.267 min. The 0.480 min RT MAD that held it was two "
            "stray runs (50.88 and 58.91) out of 18, not an ambiguity. "
            "Tyrosine-free EphA3 peptide: takes the thin trypsin Cys "
            "normaliser class from 2 members to 3.")),
        ("DAFLGSFLYEYSR", 2): ("override", 58.069, (
            "PANEL-REVIEWED 3 Dec 2026: candidate 1. The reviewer noted that "
            "candidates 1 (58.069) and 2 (56.479) BOTH look correct, and "
            "both do match the prediction (cosine 0.958 and 0.972, mass "
            "deviation +0.036 and +0.034 Da). Candidate 1 is anchored because "
            "it carries essentially all of the signal -- prominence 7128x vs "
            "56x and max intensity 2.64e6 vs 2.16e4, a 122-fold difference -- "
            "and because the two are 1.59 min apart, so candidate 2 lies far "
            "outside the +/-0.40 min integration window and cannot contaminate "
            "the quantification either way. Candidate 2 is therefore recorded "
            "as a real minor satellite of no consequence to the number, not "
            "as a rejected interferent.")),

        # ---- rejected on the 3 Dec panels: entries 7-13.
        ("SKPVMIVTEY[UNIMOD:21]MENGSLDSFLR", 3): ("reject", 36.540, (
            "PANEL-REJECTED 3 Dec 2026. One feature in one run of 18; the "
            "best point rises only 8x over the consensus median at 2.18e3 "
            "counts, and the per-run peak count is 5, i.e. noise structure "
            "rather than a locus.")),
        ("HDAQFTVIQLVGMLR", 2): ("reject", 36.521, (
            "PANEL-REJECTED 3 Dec 2026. No co-eluting feature in ANY of the "
            "18 runs and NO peak anywhere rising 5x over the consensus "
            "median; absolute maximum 205 counts. Nothing to anchor. "
            "CONSEQUENCE: this tyrosine-free EphA3 peptide is NOT available "
            "as a normaliser, so the trypsin set reaches 9, not 10.")),
        ("LPPPMDC[UNIMOD:4]PAALYQLMLDC[UNIMOD:4]WQK", 3): ("reject", 15.721, (
            "PANEL-REJECTED 3 Dec 2026. No co-eluting feature in any run. The "
            "best point carries 3.22e4 counts but cosine 0.437 does NOT beat "
            "its own single-channel ceiling of 0.494 -- intensity without the "
            "predicted ladder, which is the interferent signature.")),
        ("LPPPMDC[UNIMOD:4]PAALY[UNIMOD:21]QLMLDC[UNIMOD:4]WQK", 3):
            ("reject", 18.921, (
                "PANEL-REJECTED 3 Dec 2026. No co-eluting feature in any run "
                "and no peak rising 5x over the consensus median; 773 "
                "counts.")),
        ("PYWEMSNQDVIK", 2): ("reject", 34.268, (
            "PANEL-REJECTED 3 Dec 2026. No co-eluting feature in any run; 942 "
            "counts and cosine 0.531 below its 0.573 ceiling.")),
        ("PY[UNIMOD:21]WEMSNQDVIK", 2): ("reject", 11.609, (
            "PANEL-REJECTED 3 Dec 2026. No co-eluting feature in any run, no "
            "peak rising 5x over the consensus median, 466 counts, and cosine "
            "0.602 below its 0.727 ceiling.")),
        ("SKPVMIVTEYMENGSLDSFLR", 3): ("reject", 11.610, (
            "PANEL-REJECTED 3 Dec 2026. No co-eluting feature in any run and "
            "no peak rising 5x over the consensus median; 478 counts.")),

        # ---- batch 3: the TIMEPOINT QC panels of 3 Dec 2026.
        # These review entries that the
        # automated pass had ACCEPTED, so a reject here retracts an earlier
        # acceptance rather than resolving a pending one.
        ("DFLGEASIMGQFDHPNIIR", 3): ("reject", 56.886, (
            "QC-REJECTED 3 Dec 2026 (qc_03), retracting the automated "
            "acceptance at 56.886 min. The timepoint panel shows noise, not a "
            "peptide: fragment intensities of 100-450 counts across all six "
            "timepoints -- against 1.25e5-4.28e5 for FEQIVSILDK on the same "
            "panel set -- with no coherent chromatographic peak, only one- to "
            "two-scan spikes. Calibrated mass errors scatter to +0.10 Da (y7) "
            "and -0.09 Da (y11), where accepted entries hold within 0.03 Da. "
            "The noATP cosine of 0.764 does NOT clear its own 0.779 "
            "single-channel ceiling. The MS1 precursor is noise across the "
            "whole window with no isotope envelope, and M0 wanders 0.23-0.41 "
            "against a theoretical 0.34. "
            "THREE CONSEQUENCES, each recorded rather than absorbed: "
            "(1) this peptide leaves the trypsin non-Cys normaliser class, "
            "taking it from 6 members to 5; "
            "(2) the AspN `DFLGEASIMGQF` rejection cited this entry as proof "
            "the peptide is present in the sample -- that justification is "
            "withdrawn, and the AspN rejection now rests only on its own "
            "evidence (cosine 0.707 below its 0.892 ceiling); "
            "(3) it is one of the 31 entries in `confident_set_trypsin.tsv` "
            "that fed both the NCE sweep and the fragment mass calibration, "
            "and it is one of only 2 trypsin entries whose best NCE shifted "
            "-- consistent with a bad spectrum. The fits are not re-run for "
            "one entry in 31, but the contamination is on the record. "
            "THE 43.9 MIN QUESTION, RESOLVED THE SAME DAY: the old pipeline "
            "hand-pinned this peptide (`CONSENSUS_RT_OVERRIDE = 56.8`) "
            "because its free-apex search jumped to a 43.9 min feature 3.5x "
            "larger, and this project wrote up 'co-elution-first finds 56.89 "
            "unaided' as evidence the new finder is better. Both features "
            "were scored head to head over the full 0-60 min extracted range "
            "in all 18 runs. NEITHER IS THE PEPTIDE. The 44.06 min feature is "
            "the larger by 5-10x (not 3.5x) and is present in 18/18 runs at "
            "80-331x over median, but its median cosine is 0.033 against a "
            "0.696 single-channel ceiling and it beats that ceiling in 0 of "
            "18 runs -- abundant signal carrying the right fragment masses in "
            "the window with entirely the wrong pattern, which is the "
            "definition of an interferent. The old label was therefore "
            "CORRECT. The 56.89 min feature reaches median cosine 0.564, "
            "still below the same 0.696 ceiling, and beats it in only 8 of 18 "
            "runs. So the finder did avoid the interferent -- genuinely to "
            "its credit -- but landed on a feature that does not survive "
            "scoring. The hand pin is unnecessary because the PEPTIDE is not "
            "usable in this series, NOT because the finder solved the "
            "problem; the record is corrected accordingly. "
            "CAVEAT ON ONE NUMBER: the head-to-head used all 20-21 predicted "
            "channels rather than the channels-over-background subset, so its "
            "apex-spread figures (27-45 s for both) are inflated by noise "
            "channels and are NOT comparable to the project's <=12 s gate. "
            "The cosine comparison is unaffected.")),
    },
    "AspN": {
        # ---- batch 2: panels of 3 Dec 2026.
        ("DETYVPKAF", 1): ("override", 38.879, (
            "PANEL-REVIEWED 3 Dec 2026: candidate 1. THE CASE THAT EXPOSED "
            "THE DRIFT ARTIFACT -- every one of the 18 runs holds exactly ONE "
            "maximum, drifting 38.499-39.346 min (span 0.848, MAD 0.173). The "
            "candidates at 40.32 and 41.38 were phantoms of an unaligned "
            "cross-run median (prominence 2463x against 39x and 16x) and no "
            "run's own apex lies near either. All six timepoints give cosine "
            "0.984-0.993 against a 0.941 ceiling, mass errors within 0.05 Da "
            "and M0 0.51-0.54 against a theoretical 0.55. NOTE the ceiling: "
            "Prosit puts almost everything on y4, so the +0.05 cosine margin "
            "is weak evidence here and the mass errors carry the call.")),
        ("DFGLSRVLE", 2): ("override", 50.453, (
            "PANEL-REVIEWED 3 Dec 2026: candidate 1, prominence 966x, cosine "
            "0.991 vs ceiling 0.863, 18/18 runs, one peak per run. The four "
            "apparent loci were drift: span 0.954 min, the largest measured. "
            "FLAGGED BY THE REVIEWER AS THE CLEAREST ARGUMENT FOR RT "
            "ALIGNMENT -- with a fixed anchor and a +/-0.40 min window, 3 of "
            "18 runs have their apex outside the window, worst 60min_rep2 at "
            "-0.609 min, so that run's signal is simply missed.")),
        ("DC[UNIMOD:4]WQKDRNNRPKFEQIVSIL", 3): ("reject", 53.197, (
            "PANEL-REJECTED 3 Dec 2026. Cosine 0.202 against a ceiling of "
            "0.712 -- the observed pattern is nothing like the prediction. "
            "Two features in one run of 18, best point 7x over the median.")),
        ("DWLNGVWTAHC[UNIMOD:4]KEIFTGVEYSSC[UNIMOD:4]", 3):
            ("reject", 18.418, (
                "PANEL-REJECTED 3 Dec 2026. No peak rises 5x over the "
                "consensus median (666 counts) and cosine 0.713 does not beat "
                "its 0.721 ceiling.")),
        ("DC[UNIMOD:4]PAALY[UNIMOD:21]QLML", 2): ("reject", 24.956, (
            "PANEL-REJECTED 3 Dec 2026. One feature in one run of 18, "
            "prominence 23x, 1.71e4 counts. A phospho form: rejecting it "
            "leaves Y779's AspN route unsupported, but the panel does not "
            "show a credible peak.")),
        ("DKLIRNPGSLKIITSAAARPSNLLL", 3): ("reject", 40.388, (
            "PANEL-REJECTED 3 Dec 2026. No peak rises 5x over the consensus "
            "median (1.76e3 counts) and cosine 0.450 is below its 0.634 "
            "ceiling. Credible in only 3 of 18 runs.")),
        ("DRNNRPKFEQIVSIL", 3): ("reject", 16.235, (
            "PANEL-REJECTED 3 Dec 2026. Cosine 0.984 looks high but the "
            "single-channel ceiling is 0.983, a margin of +0.001 -- the "
            "prediction is so dominated by one ion that cosine carries no "
            "information, and the mass deviation is -0.052 Da, the largest "
            "in the AspN set. One feature in one run.")),
        ("DEGY[UNIMOD:21]RLPPPM", 2): ("reject", 11.885, (
            "PANEL-REJECTED 3 Dec 2026. Cosine 0.710 clears its 0.673 ceiling "
            "by only +0.036 despite 2.88e5 counts, and the entry is credible "
            "in just 3 of 18 runs.")),
        ("DESHAGC[UNIMOD:4]EKSLHTLFG", 3): ("reject", 36.624, (
            "PANEL-REJECTED 3 Dec 2026. The most intense entry in the pending "
            "set at 3.27e7 counts, yet cosine 0.526 against a 0.913 ceiling: "
            "abundant signal whose pattern is not this peptide's ladder. "
            "Intensity is not identity.")),
        ("DC[UNIMOD:4]PAALYQLML", 2): ("reject", 39.475, (
            "PANEL-REJECTED 3 Dec 2026. No co-eluting feature in any of the "
            "18 runs.")),
        ("DWLNGVWTAHC[UNIMOD:4]KEIFTGVEY[UNIMOD:21]SSC[UNIMOD:4]", 3):
            ("reject", 13.149, (
                "PANEL-REJECTED 3 Dec 2026. No co-eluting feature in any run "
                "and cosine 0.194 against a 0.845 ceiling. 748 counts.")),
        ("DEGYRLPPPM", 2): ("reject", 44.264, (
            "PANEL-REJECTED 3 Dec 2026. Held briefly as 'could be real': "
            "cosine 0.984 against a 0.673 ceiling is a genuine margin, which "
            "is why it was not rejected with the rest of the batch. Rejected "
            "on reproducibility instead -- ONE co-eluting feature across all "
            "18 runs, prominence 16x, 2.0e4 counts. A spectrum that matches "
            "in a single run is not a detection, and nothing downstream may "
            "rest on one run.")),
        ("DFLGEASIMGQF", 2): ("reject", 38.156, (
            "PANEL-REJECTED 3 Dec 2026. Cosine 0.707 does NOT beat its own "
            "0.892 single-channel ceiling, the mass deviation of -0.048 Da is "
            "the largest in the AspN set, and there are 2 features across 18 "
            "runs. CORRECTED 3 Dec 2026: this rationale previously read 'the "
            "peptide itself certainly is in the sample -- trypsin's "
            "`DFLGEASIMGQFDHPNIIR` 3+ is accepted at 56.886 min and spans "
            "this sequence'. That justification is WITHDRAWN: the trypsin "
            "form was itself QC-rejected the same day as noise (qc_03). "
            "Neither protease now shows this peptide. The AspN rejection is "
            "unaffected -- it never depended on the trypsin entry and rests "
            "on its own evidence above -- but the claim that the peptide is "
            "present in the sample is no longer supported by anything, and "
            "must not be repeated. If a route to this sequence is wanted "
            "later it needs a fresh look under both enzymes.")),
    },
}


# ---------------------------------------------------------------------------
# FOCUSED INTEGRATION
#
# Entries whose GENERIC quant result must not be used or reported, even though
# the entry itself is real and keeps its anchor. These need a curated ion set
# and a hand-checked locus; the generic Prosit-top-6 rule produces a wrong
# number for them, and has done so before.
#
# This is deliberately NOT encoded as `reject`. A reject means "no usable RT".
# These have a usable RT -- what they lack is a usable generic ION SET. Folding
# the two into one verdict would either delete the Y602 unmodified channel (the
# centrepiece of the AspN result) or silently pass a bad number downstream.
#
# Consumers must honour this flag: a `focused_integration = yes` entry is
# excluded from RT-alignment anchor duty, from normaliser duty, and from the
# headline quant table, until its curated recipe is in `ion_blacklist.tsv` and
# its result has been re-reviewed.
FOCUSED: dict[str, dict[tuple[str, int], str]] = {
    "trypsin": {},
    "AspN": {
        ("DPHTYE", 2):
            "REVIEWER-FLAGGED 3 Dec 2026 from the timepoint QC panel (qc_07). "
            "The generic result is rejected: cosine runs 0.447-0.894 against a "
            "single-channel ceiling of 0.932, so it does NOT beat its ceiling "
            "in ANY of the six timepoints, and the anchor check reads "
            "OFF-PEAK. The cause is known and already documented -- the panel "
            "was drawn with the generic Prosit top-6 (b2,b3,b4,b5,y2,y1), and "
            "b2 at 212.9 is the documented interferent that ramps at 12.0-12.5 "
            "min, outside the window, at 4-6x the quant ions, and does not "
            "deplete. It dominates every trace in the panel. The peptide IS "
            "there: calibrated mass errors are +0.001 to +0.024 Da across all "
            "six timepoints, which is as good as any accepted entry. "
            "REQUIRED RECIPE: ion set y1,y2,y3,b4 (b2 blacklisted), window "
            "stays +/-0.40 min (do NOT narrow -- measured CV gets worse), RT "
            "from the per-run alignment map, and the number reported "
            "separately as a curated result. Note ~60 % of the unmodified "
            "signal is y1, the least specific ion in the ladder. This peptide "
            "required hand-focused integration to give clean results before; "
            "it will again.",
        ("DPHTY[UNIMOD:21]E", 1):
            "Same curated recipe as its unmodified partner (DPHTYE 2+): the "
            "b2 interferent and the y1-dominated ladder are properties of the "
            "peptide, not of the charge state or the modification. Flagged "
            "together so the pY and unmodified channels are quantified on the "
            "same ions -- otherwise the two are not comparable.",
        ("DPHTY[UNIMOD:21]E", 2):
            "Same curated recipe as its unmodified partner (DPHTYE 2+); see "
            "the 1+ note.",
        ("DTHKSEIAHRFK", 3):
            "REVIEWER-FLAGGED 3 Dec 2026: real, but BIMODAL, and needs a WIDE "
            "integration window. The identity is not in doubt -- cosine "
            "0.993-0.996 against a 0.662 ceiling in every timepoint, mass "
            "errors within 0.04 Da, 4e5-1.7e6 counts. What is wrong is the "
            "WINDOW. The peptide elutes in two modes, ~11.85 and ~12.45-12.5, "
            "and the curated anchor of 12.2145 sits in the TROUGH BETWEEN "
            "THEM, so a +/-0.40 min window catches part of each and all of "
            "neither -- the worst available placement. The panel reads "
            "anchor check: OFF-PEAK for exactly this reason. "
            "THIS RESOLVES A CONTRADICTION in the project record: the RT "
            "alignment measured this entry 0.25 min EARLIER than its anchor "
            "(consensus ~11.95) while an earlier note said to re-anchor it "
            "0.26 min LATER, to 12.473. Both were correct about DIFFERENT "
            "MODES -- 11.95 is mode 1, 12.473 is mode 2. Neither should be "
            "adopted as a single anchor. "
            "PARTIAL CONFOUND, stated rather than absorbed: the four runs "
            "whose apex falls in mode 2 are noATP_rep1, T0_rep1, 30s_rep1 and "
            "90s_rep1, which are also the four runs with the largest positive "
            "global RT offsets (+0.32, +0.47, +0.24, +0.35 min). So some of "
            "the apparent mode-switching is ordinary drift, and the two "
            "cannot be separated from the apex alone. "
            "REQUIRED RECIPE: a window wide enough to contain BOTH modes "
            "(~11.5-12.8, i.e. roughly +/-0.65 min about 12.15) rather than "
            "the standard +/-0.40. This is a genuine deviation from the "
            "single integration rule and must be declared per entry in "
            "section 8, not applied silently. "
            "SEPARATELY: it is barred from RT-alignment anchor duty. A "
            "bimodal peptide has no well-defined apex, so its run-to-run "
            "apex movement is mode-switching plus drift and would inject "
            "false curvature into the map -- which is precisely what it did, "
            "putting a spurious V at 12.2 min in the AspN map, in the "
            "anchor-poor region that holds both Y602 forms.",
    },
}


REJECTS: dict[str, dict[tuple[str, int], str]] = {
    "trypsin": {
        ("WTSPEAIAY[UNIMOD:21]R", 2):
            "documented interference artifact: this project records 46.8 min "
            "as 'the one known interference artifact (pY-WTSPEAIAYR at 46.8 "
            "min) passes the gates'; the automated pass reproduces it at "
            "46.94. No validated true RT for this form exists, so it is "
            "rejected rather than re-pinned.",
    },
    "AspN": {},
}

_MODS = re.compile(r"\[[^\]]*\]")


def stripped(modseq: str) -> str:
    return _MODS.sub("", modseq)


def is_phospho(modseq: str) -> bool:
    return "UNIMOD:21" in modseq


def unmod_partner(modseq: str) -> str:
    """The same peptidoform without its phospho mark (CAM-C etc. retained)."""
    return modseq.replace("[UNIMOD:21]", "")


def read_tsv(path: Path) -> list[dict]:
    if not path.exists():
        raise SystemExit(f"error: {path} not found -- run "
                         f"04_score_targets.py first.")
    return list(csv.DictReader(
        [l for l in path.read_text().splitlines() if not l.startswith("#")],
        delimiter="\t"))


def fnum(s: str) -> float:
    try:
        return float(s)
    except (TypeError, ValueError):
        return float("nan")


def main(argv: list[str] | None = None) -> int:
    p = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--protease", required=True, choices=sorted(PINS))
    p.add_argument("--scoring-dir", default=None)
    p.add_argument("--reviewer", required=True,
                   help="who is attesting to these verdicts")
    p.add_argument("--date", default=_dt.date.today().isoformat())
    p.add_argument("--max-rt-mad", type=float, default=0.30,
                   help="cross-run RT MAD (min) above which a tier-1 entry is "
                        "held pending instead of accepted")
    p.add_argument("--max-positive-gap", type=float, default=1.0,
                   help="phospho-minus-unmod gap (min) above which a phospho "
                        "form is auto-rejected as chromatographically "
                        "implausible")
    a = p.parse_args(argv)
    prot = a.protease
    sdir = Path(a.scoring_dir) if a.scoring_dir else PROJECT / "scoring"

    ident = {(r["modified_sequence"], int(r["precursor_charge"])): r
             for r in read_tsv(sdir / f"identifications_{prot}.tsv")}
    prop_path = sdir / f"anchors_proposed_{prot}.tsv"
    proposals = read_tsv(prop_path)
    prop_sha = hashlib.sha256(prop_path.read_bytes()).hexdigest()

    print(f"=== curating {prot}: {len(proposals)} entries")
    print(f"  proposals sha256 {prop_sha[:16]}...")

    # ---- pass 1: accept the strong, stable entries
    decision: dict[tuple[str, int], tuple[str, float, str]] = {}
    held: list[tuple] = []
    conflict_notes: dict = {}
    for r in proposals:
        k = (r["modified_sequence"], int(r["precursor_charge"]))
        tier = int(r["auto_tier"])
        rt = fnum(r["proposed_rt_min"])
        mad = fnum(r["rt_mad_min"])
        if tier != 1 or rt != rt:
            continue
        if not (mad <= a.max_rt_mad):
            held.append((k, rt, mad))
            continue
        decision[k] = ("accept", rt,
                       f"auto_tier 1, {r['n_runs_passing_all']}/18 runs pass "
                       f"every gate, cross-run RT MAD {mad:.3f} min "
                       f"(<= {a.max_rt_mad:g}); proposal adopted unchanged.")

    # ---- pass 2: explicit pins (override)
    for k, (rt, basis) in PINS[prot].items():
        if k not in ident:
            print(f"  WARNING: pin {k} is not a target in this series; skipped")
            continue
        if rt is None:
            src = DERIVED_PINS[prot].get(k)
            if src is None:
                raise SystemExit(f"error: {k} declared derived but has no "
                                 f"DERIVED_PINS entry.")
            pk = (src[0], src[1])
            if pk not in decision or decision[pk][0] != "accept":
                print(f"  WARNING: derived pin {k} needs an ACCEPTED "
                      f"{pk}; it is "
                      f"{decision.get(pk, ('absent',))[0]} -- held pending")
                held.append((k, float("nan"), float("nan")))
                continue
            rt = round(decision[pk][1] + src[2], 4)
            basis = (f"{basis} Unmodified partner accepted at "
                     f"{decision[pk][1]:.4f} min; {src[2]:+g} min gap applied "
                     f"-> {rt:.4f}.")
        decision[k] = ("override", float(rt), basis)

    # ---- pass 2b: conflicts with prior independent measurements
    for k, why in HOLDS[prot].items():
        if k not in ident:
            continue
        decision.pop(k, None)
        held.append((k, float("nan"), float("nan")))
        conflict_notes[k] = why

    # ---- pass 2c: panel verdicts win over the automated rules
    for k, (verdict, rt, why) in PANEL_VERDICTS[prot].items():
        if k not in ident:
            print(f"  WARNING: panel verdict {k} is not a target here; skipped")
            continue
        held[:] = [h for h in held if h[0] != k]
        conflict_notes.pop(k, None)
        if rt is None:
            rt = fnum(ident[k]["consensus_rt_min"])
            if rt != rt:
                raise SystemExit(f"error: panel verdict for {k} confirms the "
                                 f"automated proposal, but there is none.")
        decision[k] = (verdict, float(rt), why)

    # ---- pass 3: explicit rejects
    for k, why in REJECTS[prot].items():
        if k in ident:
            decision[k] = ("reject", fnum(ident[k]["consensus_rt_min"]), why)

    # ---- pass 4: automatic phospho-gap rule
    gaps: list[dict] = []
    for k, r in sorted(ident.items()):
        ms, z = k
        if not is_phospho(ms) or k in decision:
            continue
        rt = fnum(r["consensus_rt_min"])
        pk = (unmod_partner(ms), z)
        if rt != rt or pk not in decision or decision[pk][0] != "accept":
            continue
        gap = rt - decision[pk][1]
        gaps.append({"phospho": ms, "charge": z, "phospho_rt": f"{rt:.4f}",
                     "unmod_rt": f"{decision[pk][1]:.4f}",
                     "pair_gap_min": f"{gap:+.3f}",
                     "plausible": "no" if gap > a.max_positive_gap else "yes"})
        if gap > a.max_positive_gap:
            decision[k] = ("reject", rt, (
                f"automatic phospho-gap rule: proposed {rt:.3f} min is "
                f"{gap:+.3f} min relative to its accepted unmodified partner "
                f"at {decision[pk][1]:.3f} min. A phosphate increases polarity, "
                f"so the phospho form must elute at or before the unmodified "
                f"one on reversed phase; a gap above "
                f"+{a.max_positive_gap:g} min is chromatographically "
                f"implausible and indicates an interferent. Precedent: the "
                f"documented pY-WTSPEAIAYR artifact sits at +12.37 min."))

    # ---- write
    out_rows = []
    for r in proposals:
        k = (r["modified_sequence"], int(r["precursor_charge"]))
        v = decision.get(k)
        hold = next((h for h in held if h[0] == k), None)
        if v is None:
            why = conflict_notes.get(k, "")
            if not why and hold is not None and hold[2] == hold[2]:
                why = (f"HELD: auto_tier 1 but cross-run RT MAD "
                       f"{hold[2]:.3f} min exceeds {a.max_rt_mad:g} -- the "
                       f"finder is picking different features in different "
                       f"runs. Needs a panel.")
            out_rows.append({**r, "anchor_rt_min": "", "verdict": "",
                             "reviewer": "", "date": "", "rationale": why,
                             "focused_integration": "", "focused_note": "",
                             "proposed_sha256": prop_sha})
            continue
        verdict, rt, why = v
        foc = FOCUSED[prot].get(k, "")
        out_rows.append({**r, "anchor_rt_min": ("" if rt != rt else f"{rt:.4f}"),
                         "verdict": verdict, "reviewer": a.reviewer,
                         "date": a.date, "rationale": why,
                         "focused_integration": "yes" if foc else "no",
                         "focused_note": foc,
                         "proposed_sha256": prop_sha})

    missing_foc = [k for k in FOCUSED[prot]
                   if k not in {(r["modified_sequence"],
                                 int(r["precursor_charge"]))
                                for r in out_rows if r["verdict"]}]
    if missing_foc:
        raise SystemExit(
            f"error: focused-integration entries carry no verdict and so "
            f"would vanish from the table: {missing_foc}. A focused entry "
            f"must still be anchored -- that is the point of the flag.")

    hdr = ["protease", "modified_sequence", "precursor_charge",
           "proposed_rt_min", "rt_mad_min", "auto_tier", "n_runs_passing_all",
           "of_interest", "anchor_rt_min", "verdict", "reviewer", "date",
           "rationale", "focused_integration", "focused_note",
           "proposed_sha256"]
    out = sdir / f"anchors_curated_{prot}.tsv"
    with out.open("w", newline="") as fh:
        fh.write(f"# protease={prot}; curated {a.date} by {a.reviewer}; "
                 f"accept=tier1 AND rt_mad<={a.max_rt_mad:g}; "
                 f"auto-reject phospho gap>+{a.max_positive_gap:g} min; "
                 f"proposals sha256={prop_sha}\n")
        w = csv.writer(fh, delimiter="\t")
        w.writerow(hdr)
        for r in out_rows:
            w.writerow([r.get(h, "") for h in hdr])
    sha = hashlib.sha256(out.read_bytes()).hexdigest()
    (sdir / f"anchors_curated_{prot}.sha256").write_text(f"{sha}  {out.name}\n")

    if gaps:
        with (sdir / f"phospho_gaps_{prot}.tsv").open("w", newline="") as fh:
            fh.write("# phospho RT minus its ACCEPTED unmodified partner's RT; "
                     "a phosphate raises polarity so this should be <= 0\n")
            w = csv.DictWriter(fh, list(gaps[0]), delimiter="\t")
            w.writeheader()
            w.writerows(gaps)

    # ---- report
    tally: dict[str, int] = {}
    for r in out_rows:
        tally[r["verdict"] or "pending"] = tally.get(r["verdict"] or "pending",
                                                     0) + 1
    print("\n  verdicts: " + "  ".join(f"{k}={v}" for k, v in
                                       sorted(tally.items())))
    for want, label in (("override", "PINNED (override)"),
                        ("reject", "REJECTED")):
        rows = [r for r in out_rows if r["verdict"] == want]
        if rows:
            print(f"\n  {label}:")
            for r in rows:
                print(f"    {r['modified_sequence'][:44]:44s} "
                      f"{r['precursor_charge']}+  "
                      f"auto={r['proposed_rt_min'] or 'none':>8s} -> "
                      f"anchor={r['anchor_rt_min'] or 'n/a':>8s}")
    foc_rows = [r for r in out_rows if r.get("focused_integration") == "yes"]
    if foc_rows:
        print(f"\n  FOCUSED INTEGRATION ({len(foc_rows)}) -- anchored, but the "
              f"GENERIC quant result for these may not be used or reported;\n"
              f"  excluded from RT-alignment anchor duty, normaliser duty and "
              f"the headline table until a curated recipe is reviewed:")
        for r in foc_rows:
            print(f"    {r['modified_sequence'][:44]:44s} "
                  f"{r['precursor_charge']}+  anchor="
                  f"{r['anchor_rt_min'] or 'n/a':>8s}  ({r['verdict']})")

    pend = [r for r in out_rows if not r["verdict"]]
    print(f"\n  PENDING ({len(pend)}) -- nothing downstream may use these:")
    for r in pend:
        tag = " [OF INTEREST]" if r["of_interest"] == "yes" else ""
        print(f"    t{r['auto_tier']} {r['modified_sequence'][:42]:42s} "
              f"{r['precursor_charge']}+ "
              f"auto={r['proposed_rt_min'] or 'none':>8s} "
              f"mad={r['rt_mad_min'] or '-':>7s}{tag}")
    if gaps:
        print(f"\n  phospho pair gaps (should be <= 0):")
        for g in gaps:
            print(f"    {g['phospho'][:42]:42s} {g['charge']}+  "
                  f"pY {g['phospho_rt']} - unmod {g['unmod_rt']} = "
                  f"{g['pair_gap_min']} min   plausible={g['plausible']}")

    (sdir / f"curation_parameters_{prot}.json").write_text(json.dumps({
        "protease": prot, "argv": sys.argv, "reviewer": a.reviewer,
        "date": a.date, "max_rt_mad_min": a.max_rt_mad,
        "max_positive_gap_min": a.max_positive_gap,
        "proposals_sha256": prop_sha, "curated_sha256": sha,
        "verdicts": tally, "n_pins": len(PINS[prot]),
        "n_explicit_rejects": len(REJECTS[prot]),
        "n_held_unstable_rt": len([h for h in held if h[2] == h[2]]),
        "n_held_prior_conflict": len(conflict_notes),
        "n_panel_verdicts": len(PANEL_VERDICTS[prot]),
        "n_focused_integration": len(FOCUSED[prot]),
        "focused_integration": [list(k) for k in FOCUSED[prot]],
    }, indent=2) + "\n")
    print(f"\n  wrote anchors_curated_{prot}.tsv (+ .sha256), "
          f"phospho_gaps_{prot}.tsv, curation_parameters_{prot}.json")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
