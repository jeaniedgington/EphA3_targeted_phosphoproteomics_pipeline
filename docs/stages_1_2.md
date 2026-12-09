# Stages 1 and 2 — conversion and XIC extraction

These two steps are [Constellation](https://github.com/wilburnlab/constellation)
command-line calls, not code in this repository. They are documented here
exactly, with the pinned version, because they produce the `xic_trace.parquet`
that everything in `pipeline/` consumes.

Neither can be run from a fresh clone: stage 1 needs the raw data and Thermo's
closed-source libraries, and stage 2 needs the converted bundles. The raw data
are in PRIDE.

## Pinned version

```
constellation  github.com/wilburnlab/constellation
commit         90b61004e3ebf6810d32d81bf24585fa1c9f9349   (main)
```

```bash
pip install "git+https://github.com/wilburnlab/constellation@90b61004e3ebf6810d32d81bf24585fa1c9f9349"
```

Pin the **commit**, not the branch: `main` moves.

### Why this commit, and how it was verified

The analysis was originally run against a development commit (`1ca1b74`) that
existed only on a local feature branch and on no remote, which would have made
the dependency uncitable. That branch's changes add an unrelated subcommand
group; they do not touch conversion, extraction or the m/z axis.

Rather than argue the two were equivalent, it was measured. Every one of the 36
targeted runs was re-extracted under `main` at `90b6100` and compared against
the production output column by column:

```
36 / 36 runs identical          93,200,080 trace rows
0 differing columns             identical schema, row counts and values
```

So the numbers in the published tables are exactly the numbers this public
commit produces. The commit is also the version the stage-3 scripts stamp into
their output headers when Constellation happens to be installed.

## Stage 1 — `.raw` to a bundle

```bash
constellation massspec convert <directory-of-raw-files>/ --threads 10
```

Defaults were used throughout; the parameters recorded in every bundle manifest
are:

| parameter | value |
|---|---|
| `peaks` | `centroid` |
| `centroider` | `thermo` (the vendor algorithm — see the centroiding decision in the README) |
| `rt_bin_width_s` | 60.0 |
| `batch_size` | 512 |
| `capture_trailer_extras` | true |
| Thermo DLL pack | 8.0.42 |
| bundle `schema_version` | 3 |

Each bundle is a directory beside the `.raw`:

```
<run_stem>/
├── manifest.json                  parameters, source SHA-256, run metadata
├── peaks/part-NNNNN.parquet       the centroided peak list (a DIRECTORY)
├── precursor_major/               m/z-ordered copy, for precursor-major reads
├── scan_metadata.parquet          one row per scan
└── acquisition_metadata.parquet
```

Two details that are easy to get wrong:

- **`peaks/` is a directory of parts**, not a single `peaks.parquet`.
- **There is no `--profile` flag.** The profile data are kept by default in a
  `<run_stem>.profile/` sibling bundle; `--no-profile` opts out and
  `--centroid-algo none` keeps profile only. This analysis uses the centroided
  bundle and ignores the `.profile` and `.apex-*` siblings by name.

### Prerequisite: Thermo RawFileReader

Conversion reads `.raw` through `pythonnet` against Thermo's CommonCore
assemblies, which are licence-gated and are **not** redistributed by
Constellation or by this repository. The chain is a .NET 8 runtime, `pythonnet`,
and four DLLs installed by Constellation's own
`scripts/install-thermo-dlls.sh` (version-pinned, SHA-256-checked); accepting
Thermo's licence is required. `constellation doctor` verifies the install.

This is the only step with a non-Python prerequisite. Everything downstream
reads parquet through pyarrow.

If you would rather not install it, any converter that produces an equivalent
centroided peak list and scan table can substitute, provided it reproduces the
bundle layout above — stage 2 reads only parquet.

## Stage 2 — bundle to `xic_trace.parquet`

Run once per run. `--acquisition-id` must be distinct per run: it is stamped on
every output row and is how run identity survives into the trace table.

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

`<targets.parquet>` is `inputs/targets_<protease>.parquet` from this repository.

**Where the output must go.** Stage 3 looks for the traces at
`<project>/extraction_cal/<protease>/xic_<timepoint>_rep<n>/xic_trace.parquet`,
so with the default project directory that is:

```
outputs/extraction_cal/AspN/xic_noATP_rep1/xic_trace.parquet
outputs/extraction_cal/AspN/xic_T0_rep1/xic_trace.parquet
...                       trypsin/xic_30sec_rep1/...
```

The timepoint spellings differ between the two series (`30sec`/`90sec` for
trypsin, `30s`/`90s` for AspN); use the ones in
[samples.md](samples.md#acquisition). `--acquisition-id` was 101–118 for trypsin
and 201–218 for AspN, in timepoint then replicate order.

| flag | why |
|---|---|
| `--level both` | precursor isotopes and fragments in one sweep |
| `--mz-axis stellar-psmfree-v1` | the calibration this analysis fitted, written into the bundle by `pipeline/02_fit_mz_axis.py --write-axis`. **Stage 2 cannot run until stage 02 has written it.** |
| `--ms1/ms2-tolerance 0.15 Da` | the window the calibrated residual supports; see the README |
| `--max-fragment-charge 1` | 2+ fragments cannot be calibrated to a usable window and are excluded from production |
| `--n-isotopes 3` | M, M+1, M+2 |
| `--rule nearest` | one peak per channel per scan, the nearest in m/z |
| `--no-drop-unmatched` | keep the zero rows: an absent peptide must integrate to a measured zero, not a missing value |
| `--claims` | records which point each channel claimed, for auditing overlap |

### The ordering constraint

Stage 2 consumes an m/z axis that a stage-3 script writes, so the real order is:

1. a **wide, uncentred** extraction (`--tolerance 0.5 --tolerance-unit Da`, no
   `--mz-axis`) for the calibration to be fitted on;
2. `pipeline/01_confident_set.py`, then `pipeline/02_fit_mz_axis.py --write-axis`;
3. the **production** extraction above, which reads the axis;
4. `pipeline/03` … `pipeline/09`.

The wide extraction is only needed if the calibration is being re-derived. The
fitted knots, per-run offsets and the confident set all ship in `inputs/`, so a
reader reproducing the published tables starts at step 3.

### One upstream defect, documented rather than worked around

With `--rule all`, unmatched rows are dropped despite `--no-drop-unmatched`.
This affects only the calibration iteration, which is why that grid is extracted
separately with `--rule nearest` and the candidate peaks are left-joined onto
it. Production uses `--rule nearest` and is unaffected. The fix belongs upstream
in Constellation, not here.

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
