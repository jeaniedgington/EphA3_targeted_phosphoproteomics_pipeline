# Stages 1 and 2 — conversion and XIC extraction

Conversion and extraction are [Constellation](https://github.com/wilburnlab/constellation)
command-line calls, not code in this repository. This is the record of how they
were run, not instructions: the `.raw` files are in PRIDE, and conversion needs
Thermo's licence-gated CommonCore libraries. Constellation's own documentation
covers installing it, the DLL prerequisite (`constellation doctor` verifies it)
and the bundle format.

Pinned version — the commit, not the branch, since `main` moves:

```bash
pip install "git+https://github.com/wilburnlab/constellation@90b61004e3ebf6810d32d81bf24585fa1c9f9349"
```

## Stage 1 — `.raw` to a bundle

```bash
constellation massspec convert <directory-of-raw-files>/ --threads 10
```

Defaults throughout, which means vendor (`thermo`) centroiding — see the
centroiding decision in the README. Each bundle's `manifest.json` records the
full parameter set and the source file's SHA-256.

## Stage 2 — bundle to `xic_trace.parquet`

Run once per run, with `<targets.parquet>` = `inputs/targets_<protease>.parquet`
from this repository.

```bash
constellation massspec chromatogram extract \
  --peaks-dir "<bundle>" --targets "<targets.parquet>" -o "<outdir>/<run>" \
  --acquisition-id <id> \
  --level both \
  --mz-axis stellar-psmfree-v1 \
  --ms1-tolerance 0.15 --ms1-tolerance-unit Da \
  --ms2-tolerance 0.15 --ms2-tolerance-unit Da \
  --rule nearest --layout scan-major \
  --n-isotopes 3 --ion-types b,y --max-fragment-charge 1 \
  --no-drop-unmatched --claims --workers 8 --summary
```

The four choices that carry a decision:

| flag | why |
|---|---|
| `--mz-axis stellar-psmfree-v1` | the calibration this analysis fitted, written into the bundle by `pipeline/02_fit_mz_axis.py --write-axis`. **Stage 2 cannot run until stage 02 has written it.** |
| `--ms1/ms2-tolerance 0.15 Da` | the window the calibrated residual supports; see the README |
| `--max-fragment-charge 1` | 2+ fragments cannot be calibrated to a usable window and are excluded from production |
| `--no-drop-unmatched` | keep the zero rows: an absent peptide must integrate to a measured zero, not a missing value |

`--acquisition-id` must be distinct per run; it is stamped on every output row
and is how run identity survives into the trace table. It was 101–118 for
trypsin and 201–218 for AspN, in timepoint then replicate order.

Stage 3 reads the traces from
`<project>/extraction_cal/<protease>/xic_<timepoint>_rep<n>/xic_trace.parquet`.
The timepoint spellings differ between the series — `30sec`/`90sec` for trypsin,
`30s`/`90s` for AspN — and those directory names are authoritative.

### The ordering constraint

Stage 2 consumes an m/z axis that a stage-3 script writes, so the real order is
a wide, uncentred extraction (`--tolerance 0.5 --tolerance-unit Da`, no
`--mz-axis`) for the calibration to be fitted on; then `pipeline/01` and
`pipeline/02 --write-axis`; then the production extraction above, which reads
the axis; then `pipeline/03`–`09`. The fitted knots, per-run offsets and
confident set all ship in `inputs/`, so reproducing the published tables starts
at the production extraction.

The calibration grid is extracted separately with `--rule nearest` and the
candidate peaks left-joined onto it, because `--rule all` drops unmatched rows
despite `--no-drop-unmatched`. Production is unaffected; the fix belongs
upstream in Constellation.

## Output schema

`xic_trace.parquet` carries 19 columns:

```
acquisition_id   target_id        modified_sequence  precursor_charge
level            scan             rt                 isolation_lower
isolation_upper  isotope          ion_type           position
fragment_charge  loss_id          mz_theoretical     mz_observed
intensity        mz_error_da      mz_error_ppm
```

`rt` is in **seconds**. The stage-3 scripts convert to minutes on read; the
reference retention-time axis is in minutes throughout.
