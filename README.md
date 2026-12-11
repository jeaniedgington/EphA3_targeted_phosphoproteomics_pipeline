# Targeted phosphoproteomics of the EphA3 juxtamembrane and kinase domains

Analysis code for a targeted mass-spectrometry time course measuring
ATP-dependent tyrosine phosphorylation on a recombinant FKBP–EphA3 construct,
acquired on a Thermo Stellar linear ion trap and quantified under two proteases
(trypsin and AspN).

This repository is the method of record: every step from converted instrument
data to the final normalised quantification tables, as it was run. The
experimental design and the rationale for the method are detailed in manuscript (ADD CITATION); the mass spectrometry data are deposited separately in PRIDE (ADD IDENTIFIER).

## What the experiment measures

A kinase reaction on the purified construct was quenched at six timepoints
(no-ATP control, T0, 30 s, 90 s, 6 min, 60 min) and each quench split across
three S-trap preparations, giving 18 targeted runs per protease and 36 in total.
Each run acquires MS2 against a fixed inclusion list of unmodified/phospho
peptide pairs, non-tyrosine controls and BSA carrier peptides.


## Running it

Stage 3 — everything in `pipeline/` and `tests/` — needs only the four packages
in [environment.yml](environment.yml):

```bash
conda env create -f environment.yml && conda activate epha3-targeted
python -I tests/validate_quant.py             # synthetic ground truth
```

The two scripts in `tests/` build fabricated data with planted answers and
check that the pipeline recovers them; they need no download and no network.

Reproducing the published tables starts at `04` and needs the extracted traces
from PRIDE placed at `<project>/extraction_cal/<protease>/xic_<tp>_rep<n>/`,
with `inputs/calibration` and `inputs/scoring` copied into the project
directory. `--project <dir>` or `EPHA3_PROJECT` sets that directory; it
defaults to `outputs/`, which is gitignored. Steps `01`–`03` re-derive the m/z
calibration and the collision-energy offset, and are needed only to
recalibrate — every artifact they produce already ships in `inputs/`.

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
| 01 | `01_confident_set.py` | which peptides are confidently present, judged without using any spectral prediction |
| 02 | `02_fit_mz_axis.py` | where this instrument actually puts a fragment; fits the m/z calibration, derives the usable tolerance, and writes the axis stage 2 reads |
| 03 | `03_nce_sweep.py` | which Prosit collision energy reproduces these spectra |
| 04 | `04_score_targets.py` | is each target present, and where; per-criterion metrics with no composite score |
| 05 | `05_curate_anchors.py` | turns retention-time proposals into a vetted anchor table (**review gate 1**) |
| 06 | `06_rt_alignment.py` | where each run's chromatography sits, as a monotone piecewise-linear map |
| 07 | `07_integrate.py` | the production integration, window by window (**review gate 2**: ion sets) |
| 08 | `08_quant_table.py` | the raw quantification tables |
| 09 | `09_normalize_quant.py` | the normalised tables |

Each script is a single self-contained file with documented reasoning. Where two scripts need the same non-trivial engine it is duplicated
rather than imported, so that any one file can be read and run on its own; the
duplication is noted in both.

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
published tables rest on, so the scoring is inspectable without a model server.

### Two review gates

Two decisions in the pipeline are human judgements rather than thresholds, and
both are recorded rather than buried in code.

**Retention-time anchors.** `05_curate_anchors.py` proposes an anchor per
entry; the curated table records a verdict, reviewer, date and written
rationale for each one. Several entries are deliberate overrides of the
automatic proposal.

**Quantification ion sets.** Which fragment ions enter an area is likewise
curated, in `ION_SETS` in `07_integrate.py`, beside the evidence for each
choice.

Both curated tables ship in `inputs/scoring/` and are the audit trail as well
as the input. Each is signed: every row carries the SHA-256 of the proposals it
was reviewed against, and a checksum covers the table itself, so `06` and `07`
refuse to run on a review that no longer matches what was reviewed. Revising an
anchor is a normal part of the method — it goes through `05`, which re-signs the
table under a named reviewer and date.

## Data availability

Deposited in PRIDE under accession *to be added on publication*: the `.raw`
files (209 GB), the converted bundles, and the extracted ion chromatograms
(`xic_trace.parquet`, 1.7 GB) that stage 3 reads. The traces are deposited
because they are the input to everything in this repository, at under 1 % of
the raw size.

No data lives here. `inputs/` holds the 190 KB of non-data inputs the analysis
depended on:

```
inputs/
├── targets_<protease>.parquet            the inclusion list
├── FKBP_EphA3.fasta                      the construct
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

The inclusion lists as loaded on the instrument accompany the PRIDE deposition
with the acquisition methods; `inputs/targets_<protease>.parquet` is the form
this analysis used.

## Dependencies

Stage 3 needs four packages — Python 3.12.13, numpy 2.5.1, pyarrow 25.0.0 and
matplotlib 3.11.1 — pinned in [environment.yml](environment.yml) at the versions
the published numbers were computed with. There is no pandas anywhere: tabular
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
