# Targeted phosphoproteomics of the EphA3 juxtamembrane and kinase domains

Analysis code for a targeted mass-spectrometry time course measuring
ATP-dependent tyrosine phosphorylation on a recombinant FKBP–EphA3 construct,
acquired on a Thermo Stellar linear ion trap and quantified under two proteases
(trypsin and AspN).

This repository is the method of record: it contains every step from converted
instrument data to the final normalised quantification tables, with the
reasoning for each choice in the script that implements it. The mass
spectrometry data are deposited separately in PRIDE and are not part of this
repository.

## What the experiment measures

A kinase reaction on the purified construct was quenched at six timepoints
(no-ATP control, T0, 30 s, 90 s, 6 min, 60 min) and each quench split across
three S-trap preparations, giving 18 targeted runs per protease and 36 in total.
Each run acquires MS2 against a fixed inclusion list of unmodified/phospho
peptide pairs, non-tyrosine controls and BSA carrier peptides.

The design unit is the **pair**: a tyrosine peptide in its unmodified and
phosphorylated forms. The unmodified form is abundant and reliably detected, so
it supplies the retention anchor and the depletion channel; the phospho form is
the measurement. Neither is interpretable alone.

**The three replicates are preparation replicates of one reaction**, not
independent biological replicates. Their spread measures preparation and
instrument variability. The reaction itself is n = 1.

See [docs/samples.md](docs/samples.md) for the construct, the samples and the
run inventory, and [docs/method_design.md](docs/method_design.md) for why these
particular peptides are on the inclusion lists.

## What you can run

| | needs |
|---|---|
| `tests/validate_quant.py`, `tests/reproducibility.py` | nothing — synthetic fixtures |
| `pipeline/04` … `pipeline/09` — the quantification | the extracted traces from PRIDE (1.7 GB) |
| `pipeline/01` … `pipeline/03` — recalibration | the traces; `03` also needs Constellation only if it has to re-predict (see below) |
| stages 1–2 — conversion and extraction | the raw data, Constellation, and Thermo's libraries |

Steps `01`–`03` re-derive the m/z calibration and the collision-energy offset.
Every artifact they produce already ships in `inputs/`, so reproducing the
published tables starts at `04`.

```bash
conda env create -f environment.yml
conda activate epha3-targeted

python -I tests/validate_quant.py      # 77 assertions, synthetic ground truth
python -I tests/reproducibility.py --self-test   # 37 assertions
```

Both build fabricated data with planted answers and check that the pipeline
recovers them. They need no download and no network, and are the fastest way to
confirm the code behaves as described here.

To run the analysis itself, seed a project directory from `inputs/` so the
curated inputs sit where the scripts look for them, then point the extracted
traces at it:

```bash
mkdir -p outputs
cp -a inputs/calibration inputs/scoring outputs/
#   put the stage-2 traces at outputs/extraction_cal/<protease>/xic_<tp>_rep<n>/

python -I pipeline/04_score_targets.py  --protease AspN
python -I pipeline/06_rt_alignment.py   --protease AspN
python -I pipeline/07_integrate.py      --protease AspN
python -I pipeline/08_quant_table.py    --protease AspN
python -I pipeline/09_normalize_quant.py --protease AspN
```

`outputs/` is the default project directory and is gitignored, so the committed
inputs stay pristine while results land beside them. `--project <dir>` or
`EPHA3_PROJECT` moves it. Steps 01–03 re-derive the calibration and are needed
only if you are recalibrating rather than reproducing; every artifact they
produce already ships in `inputs/`.

## The pipeline

Analysis runs in three stages. Only the third is self-contained in this
repository; the first two are Constellation command-line steps, documented
exactly in [docs/stages_1_2.md](docs/stages_1_2.md) with the pinned version.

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

Each script is a single self-contained file that states its own reasoning in its
docstring. Where two scripts need the same non-trivial engine it is duplicated
rather than imported, so that any one file can be read and run on its own; the
duplication is noted in both.

Scripts take `--project <dir>` for their working directory, or the
`EPHA3_PROJECT` environment variable, and default to `outputs/` inside the
repository. Converted bundles are located with `EPHA3_BUNDLES_TRYPSIN` and
`EPHA3_BUNDLES_ASPN`.

### Where the spectral predictions come from

Scoring a target needs a predicted MS2 spectrum. Those predictions come from the
Prosit model `Prosit_2025_intensity_40PTM`, served by
[Koina](https://koina.wilhelmlab.org/), and they are **cached in this repository**
at `inputs/calibration/prosit_cache_<protease>.parquet` — 8,448 rows across the
two proteases.

The cache is deliberately two-tiered, and between them the two tiers cover every
prediction the published result rests on:

| | trypsin | AspN | covers |
|---|---|---|---|
| peptidoforms at the full 31-energy sweep (NCE 15–45) | 9 | 9 | re-deriving the collision-energy offset |
| peptidoforms at NCE 27 and 30 only | 21 | 15 | the production scoring, which reads NCE 30 |

So **no user of this repository contacts Koina to reproduce the published
tables**, and none needs Constellation to do it either. `03_nce_sweep.py`
requests predictions only for combinations absent from the cache, so with the
shipped cache the function holding the Koina call is never entered.

Koina is reached only on a genuine cache miss — a different model, a sweep
outside 15–45, or **a different peptide set**. Such a user is by definition
working on their own targets, which means they must run stage 2 to get traces
for them, which already requires Constellation. That is why the Koina client is
imported from Constellation rather than vendored here: it would add `koinapy`
(and a Python < 3.13 ceiling) to serve someone who necessarily already has the
alternative.

### Two review gates

Two points in the pipeline require a human and refuse to proceed without one.

**Gate 1 — retention-time anchors.** `05_curate_anchors.py` proposes an anchor
per entry; nothing downstream may use a proposal. The curated table carries a
verdict, reviewer, date and written rationale per row, plus the SHA-256 of the
proposals it was reviewed against, and a checksum sidecar over the table
itself.

Both consumers of that table — `06_rt_alignment.py` and `07_integrate.py` —
verify it before doing anything, and **exit non-zero naming the offending
rows** if either the table no longer matches its sidecar or a verdict was
reviewed against different proposals. The check is not decoration: without it,
editing one curated retention time took a measured area from 7,078 to 0 with a
clean exit code.

Changing a reviewed anchor is a normal part of the method — several of these
entries are deliberate overrides — so the gate does not forbid it. It requires
that the change go through `05_curate_anchors.py`, which re-signs the table and
re-stamps the row, leaving the new value on the record under a named reviewer
and date.

**Gate 2 — quantification ion sets.** Which fragment ions enter an area is a
curated decision, recorded the same way. These live in `ION_SETS` in
`07_integrate.py`, beside the evidence each choice rests on.

The curated tables ship in `inputs/`: they are both the input and the audit
trail.

## Method decisions

Most reasoning lives in the script that implements it. These few are
cross-cutting and have no single owner.

- **Centroiding: the vendor (Thermo) algorithm**, reversing an earlier choice of
  a local apex centroider. The cost is measured: fragment mass-error MAD rises
  from 0.037 to 0.044 Da. The reason is that vendor-centroided peaks are what
  `ThermoRawFileParser` and `msconvert` also produce, making it the defensible
  substrate; detection calls were identical either way (18/30).
- **Mass tolerance is read off the data, not asserted.** The calibrated residual
  supports ±0.096 Da for trypsin and ±0.159 Da for AspN at 1+; extraction runs
  at 0.15 Da. **2+ fragments are excluded from production** — their residual MAD
  is 0.063–0.067 Da with a 95th percentile past 0.42 Da, so they cannot be
  calibrated to a usable window.
- **The collision energy is derived, not inherited.** Sweeping Prosit NCE
  against the observed spectra puts the optimum at Prosit NCE 30 for an
  instrument setting of 24, an offset of **+6**, at median cosine 0.9945
  (trypsin) and 0.9835 (AspN). An inherited +3 scored 0.9858 / 0.9697.
- **Retention-time alignment interpolates offsets, not absolute times**, and the
  map is forced monotone by isotonic regression. Every placement is labelled
  (`interpolated`, `extrapolated`, `sparse_global`, `global_nonmonotone`), so
  extrapolation is never silent.
- **Integration** is a signed trapezoid over a ±0.40 min window on the aligned
  anchor, with **no background subtraction**. The background is measured and
  reported beside the area rather than removed. Areas are **intensity ×
  seconds**.
- **Normalisation** is median-of-ratios over the construct's tyrosine-free
  peptides, split into cysteine-containing and cysteine-free classes. It halves
  the preparation variability (trypsin within-timepoint CV 35.1 % → 14.3 %) and
  shrinks fold changes, so it is the conservative choice. Across all 18 runs the
  residual CV is 13.8 % (trypsin) and 18.3 % (AspN).
- **The BSA carrier is not an internal standard and is not used to normalise.**
  Aliquoting worked, but the carrier's load response differs from the
  construct's (slope 1.33 trypsin, 0.85 AspN), so correcting on it would inject
  error rather than remove it.
- **Exclusions are reported, never silently dropped.** Runs held out of an
  analysis, partial cycles, ambiguous classifications and unit assumptions all
  appear in the output.

## Data availability

Deposited in PRIDE under accession *to be added on publication*.

What a reader needs depends on where they want to start, and the three tiers
differ enormously in size:

| to run | you need | size |
|---|---|---|
| stage 3 only — reproduce the published tables | the **extracted traces** (`xic_trace.parquet`, 47 MB per run) | **1.7 GB** |
| stages 2–3 — re-extract with different targets or tolerances | the converted bundles | ~65 GB |
| everything from scratch | the `.raw` files | 209 GB |

Only the first tier runs on this repository's four packages alone. The other two
need Constellation, and the third additionally needs Thermo's licence-gated
libraries — so **the extracted traces are what make the method independently
checkable**, at under 1 % of the raw size. They are deposited for that reason.

Nothing in this repository needs regenerating to read the method; `inputs/` plus
the deposited traces are sufficient to re-run stage 3.

`inputs/` holds every non-data input, 190 KB in total, laid out exactly as the
scripts expect a project directory to look:

```
inputs/
├── targets_<protease>.parquet            the inclusion list, for stage 2
├── FKBP_EphA3.fasta                      the construct (reference)
├── calibration/
│   ├── knots_<p>.tsv, knots_per_charge_<p>.tsv    m/z calibration
│   ├── per_run_offset_<p>.tsv                     per-run m/z term
│   ├── recommended_tolerance_<p>.tsv              the supported window
│   ├── nce_offset_<p>.tsv                         derived collision energy
│   ├── confident_set_<p>.tsv                      prediction-free calibrants
│   └── prosit_cache_<p>.parquet                   cached predictions
└── scoring/
    ├── anchors_proposed_<p>.tsv + .sha256         what review started from
    └── anchors_curated_<p>.tsv + .sha256          the reviewed anchors
```

Two of these carry more weight than their size suggests. The **cached Prosit
predictions** are what let stage 3 run with neither Constellation nor network
access. The **curated anchors** cannot be regenerated by running code at all —
they are a human review, and the `proposed_sha256` on every row ties the
verdict to the exact proposals it was made against. That chain is verifiable
from the shipped files alone:

```bash
cd inputs/scoring && sha256sum -c anchors_curated_trypsin.sha256
```

The instrument inclusion lists as loaded on the mass spectrometer accompany the
PRIDE deposition with the acquisition methods. `inputs/targets_<protease>.parquet`
is the authoritative form used by this analysis.

## Dependencies

Stage 3 needs four packages — Python 3.12.13, numpy 2.5.1, pyarrow 25.0.0 and
matplotlib 3.11.1 — pinned in [environment.yml](environment.yml) at the versions
the published numbers were computed with. There is no pandas anywhere: tabular
work is pyarrow and numpy throughout, so data stays Arrow-native.

[environment.full.yml](environment.full.yml) is the complete frozen export of
the cluster environment, which also ran stages 1–2 and therefore carries
Constellation, torch and the Koina client. It is recorded for provenance, not
because this repository needs it.

Stages 1–2 use [Constellation](https://github.com/wilburnlab/constellation) at a
pinned commit, and conversion additionally needs Thermo's closed-source
RawFileReader libraries, which cannot be redistributed. See
[docs/stages_1_2.md](docs/stages_1_2.md).

## Licence

Apache License 2.0 — see [LICENSE](LICENSE). The m/z-axis writer in
`pipeline/02_fit_mz_axis.py` is vendored from Constellation under the same
licence and is marked as such in the source.
