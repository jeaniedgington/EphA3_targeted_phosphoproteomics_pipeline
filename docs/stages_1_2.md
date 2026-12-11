# Stages 1 and 2 — conversion and XIC extraction

Conversion and extraction are [Constellation](https://github.com/wilburnlab/constellation)
command-line calls, not code in this repository. This is the record of how they
were run: the `.raw` files are in PRIDE, and conversion needs
Thermo's licence-gated CommonCore libraries. Constellation's own documentation
covers installation, the DLL prerequisite and the bundle format.

Pinned version — the commit, not the branch, since `main` moves:

```bash
pip install "git+https://github.com/wilburnlab/constellation@90b61004e3ebf6810d32d81bf24585fa1c9f9349"
```

## Stage 1 — `.raw` to a bundle

```bash
constellation massspec convert <directory-of-raw-files>/
```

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
