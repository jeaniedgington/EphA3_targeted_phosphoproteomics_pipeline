# Analysis code for in vitro investigation of site-specific phosphorylation of recombinant EphA3

Analysis code for a targeted mass-spectrometry time course measuring
ATP-dependent tyrosine phosphorylation of recombinant EphA3,
acquired on a Thermo Stellar linear ion trap and quantified under two proteases
(trypsin and AspN).

This repository documents data processing. The mass
spectrometry data and the resulting tables are deposited in PRIDE under
accession PXD089319 (doi:10.6019/PXD089319).

## What the experiment measures

A kinase reaction between two purified constructs, FKBP–EphA3 and
SspB-FRB–EphA3, dimerised with rapamycin, was quenched at six timepoints
(no-ATP control, T0, 30 s, 90 s, 6 min, 60 min) and each quench split across
three S-trap preparations, giving 18 targeted runs per protease and 36 in total.
Each run acquires MS2 against a fixed inclusion list of unmodified/phospho
peptide pairs, non-tyrosine controls and BSA carrier peptides.

All EphA3 target peptides are common to both constructs, so the measured signal
is the sum of the two and is not attributable to either one. It is also why
`inputs/FKBP_EphA3.fasta` is the only construct sequence here: it covers every
construct-derived target. The remaining targets, four per protease, are from the
bovine serum albumin carrier (UniProt P02769).

## Running it

Stage 3 — everything in `pipeline/` and `tests/` — needs only the four packages
in [environment.yml](environment.yml):

```bash
conda env create -f environment.yml && conda activate epha3-targeted
python -I tests/validate_quant.py                 # 88 assertions
python -I tests/reproducibility.py --self-test    # 37 assertions
```

Both build fabricated data with planted answers and check that the pipeline
recovers them; they need no download and no network. Without `--self-test`,
`reproducibility.py` instead reports the real CVs and needs the quantification
tables, so it runs only after `08` and `09`.

Reproducing the deposited tables starts from the `.raw` files in PRIDE:

1. Convert them to bundles (stage 1).
2. Copy `inputs/calibration` and `inputs/scoring` into the project directory.
3. Run the wide, uncalibrated extraction (stage 2, pass 1) into
   `<project>/extraction_tol0p5/<protease>/`.
4. Run `02_fit_mz_axis.py --write-axis`, which measures the m/z calibration from
   that pass and writes it into each bundle.
5. Run the calibrated extraction (stage 2, pass 2) into
   `<project>/extraction_cal/<protease>/xic_<tp>_rep<n>/`.
6. Run `04` to `09`.

Both extraction commands are in [docs/stages_1_2.md](docs/stages_1_2.md). `01`
and `03` re-derive the confident peptide set and the collision-energy offset;
they are optional, because their outputs already ship in `inputs/calibration`.
`--project <dir>` or `EPHA3_PROJECT` sets the project directory; it defaults to
`outputs/`, which is gitignored.

## The pipeline

Analysis runs in three stages. Only the third is self-contained in this
repository; the first two are Constellation command-line steps at a pinned
commit, recorded exactly in [docs/stages_1_2.md](docs/stages_1_2.md), and
conversion also needs Thermo's licence-gated libraries.

```
  .raw  ──(1) constellation massspec convert──▶  bundle
                                                   │
  bundle ──(2) constellation massspec chromatogram extract──▶  xic_trace.parquet
                                                   │
  xic_trace.parquet ──(3) this repository──▶  quant tables
```

Stage 3, in order:

| | script | what it answers |
|---|---|---|
| 01 | `01_confident_set.py` | which peptides are confidently present, judged without spectral prediction |
| 02 | `02_fit_mz_axis.py` | fits the m/z calibration, derives the usable tolerance, and writes the axis stage 2 reads |
| 03 | `03_nce_sweep.py` | which Prosit collision energy reproduces these spectra |
| 04 | `04_score_targets.py` | scores target peptides on data metrics |
| 05 | `05_curate_anchors.py` | identifies each target's presence and retention time (**review gate 1**) |
| 06 | `06_rt_alignment.py` | aligns peptide retention times across runs, as a monotone piecewise-linear map |
| 07 | `07_integrate.py` | integrates each target over reviewed boundaries (**review gate 2**) |
| 08 | `08_quant_table.py` | the raw quantification tables |
| 09 | `09_normalize_quant.py` | the normalised tables |

Normalisation uses the construct's tyrosine-free peptides, with separate factors
for cysteine-containing and cysteine-free targets. In the AspN series only one
cysteine-containing reference peptide was available, so every AspN target uses
the cysteine-free factor.

Scripts take `--project <dir>` for their working directory, or the
`EPHA3_PROJECT` environment variable, and default to `outputs/` inside the
repository. Converted bundles are located with `EPHA3_BUNDLES_TRYPSIN` and
`EPHA3_BUNDLES_ASPN`.

### Spectral predictions

Scoring compares each target against a predicted MS2 spectrum from the Prosit
model `Prosit_2025_intensity_40PTM`, served by
[Koina](https://koina.wilhelmlab.org/) at an instrument collision energy of 24
(Prosit NCE 30, a derived offset of +6).

**The predictions themselves are stored in this repository**, at
`inputs/calibration/prosit_cache_<protease>.parquet` — every prediction the
deposited tables rest on, so the scoring is inspectable without a model server.

### Manual review

Two steps in the pipeline were manually reviewed, and the decisions are recorded
with a reviewer, date and written rationale.

**Review gate 1: presence and retention time.** `05_curate_anchors.py` proposes a
retention time for each target. Each proposal was manually accepted, changed or
rejected, and the verdicts are in the curated anchor tables.

**Review gate 2: integration boundaries.** `07_integrate.py` sets each boundary
automatically, at 2% of peak height on the median trace across all 18 runs. The
boundaries of all 31 quantified targets (19 trypsin, 12 AspN) were then reviewed
by eye, with all 18 runs overlaid. Eight were adjusted by hand (2 trypsin,
6 AspN), and the same boundaries were applied to every run. The adjustments are
in `BOUNDARY_OVERRIDES` in `07_integrate.py`.

Quantification ions were selected automatically for 28 of the 31 targets, as the
six most intense fragments predicted by Prosit within the scan range. The exceptions are the three
DPHTYE targets (unmodified 2+, phosphorylated 1+ and 2+), where ions were chosen
manually from measured signal-to-background and share of total signal to avoid
interference. These are in `ION_SETS` in `07_integrate.py`.

The curated anchor tables, one per protease, ship in `inputs/scoring/` and are
the audit trail as well as the input. Each is signed: every row carries the SHA-256 of the proposals it
was reviewed against, and a checksum covers the table itself, so `06` and `07`
refuse to run on a review that no longer matches what was reviewed. Revising an
anchor is a normal part of the method — it goes through `05`, which re-signs the
table under a named reviewer and date.

The notes in these tables record the review as it was made, and some describe ions
or windows that were later refined. The final ions and integration windows are in
`quant_key_<protease>.tsv`, deposited in PRIDE.

## Data availability

Deposited to the ProteomeXchange Consortium via PRIDE under accession PXD089319
(doi:10.6019/PXD089319): the `.raw`
files for all 36 runs (215 GB), the peptide identifications, the raw and
normalised quantification tables, the target lists, the construct sequence, and
a table mapping each file to its sample. The converted bundles and extracted ion
chromatograms (`xic_trace.parquet`) are not deposited; both are regenerated from
the `.raw` files with the commands in [docs/stages_1_2.md](docs/stages_1_2.md).

No data lives here. `inputs/` holds the roughly 120 KB of non-data inputs the
analysis depended on:

```
inputs/
├── targets_<protease>.parquet            the inclusion list
├── FKBP_EphA3.fasta                      the construct sequence (see above)
├── calibration/                          m/z knots, per-run offset, tolerance,
│                                         collision-energy offset, calibrants,
│                                         and the cached Prosit predictions
└── scoring/                              the anchor proposals and the curated,
                                          signed review of them
```

The curated anchors are the one input no code can regenerate — they are a human
review. Their signing chain is verifiable from the shipped files alone:

```bash
cd inputs/scoring && sha256sum -c anchors_curated_trypsin.sha256
```

The PRIDE deposition carries the target lists as readable text;
`inputs/targets_<protease>.parquet` is the form this analysis used.

## Dependencies

Stage 3 needs four packages — Python 3.12.13, numpy 2.5.1, pyarrow 25.0.0 and
matplotlib 3.11.1 — pinned in [environment.yml](environment.yml) at the versions
the deposited tables were computed with. There is no pandas anywhere: tabular
work is pyarrow and numpy throughout, so data stays Arrow-native.

[environment.full.yml](environment.full.yml) is the complete frozen export of
the cluster environment, which also ran stages 1–2 and therefore carries
Constellation, torch and the Koina client. It is recorded for provenance, not
because this repository needs it.

Stages 1–2 use [Constellation](https://github.com/wilburnlab/constellation);
the pinned commit and the Thermo prerequisite are in
[docs/stages_1_2.md](docs/stages_1_2.md).

## Licence

Apache License 2.0 — see [LICENSE](LICENSE). The m/z-axis writer in
`pipeline/02_fit_mz_axis.py` is vendored from Constellation under the same
licence and is marked as such in the source.
