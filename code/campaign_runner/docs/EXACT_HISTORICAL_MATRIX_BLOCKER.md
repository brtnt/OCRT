# Recovering the historical 8,045-case matrix

The August 2026 package records the total case count and common geometry grid. Reconstructing the exact commands also requires the following inputs.

- The 24 aerosol model identifiers and the central aerosol model.
- The seven AOD values at 865 nm.
- The chlorophyll, TSM, species and aDOM values for each of the 64 water states, and the central water-state identifier.
- The conditions for all 170 wind-sensitivity runs.
- The original command lines and advanced numerical options for the 5,525 coupled runs.
- The exact subset of 48 viewing directions used for the reduced output.

The [historical matrix placeholder](../matrices/HISTORICAL_RUN_MATRIX_REQUIRED.csv) is intentionally empty. Use archival commands to recover the matrix. The [pure-Rayleigh reference matrix](../matrices/PURE_RAYLEIGH_15RUN_MATRIX.csv) is ready to use with the installed campaign runtime.

## Recovery procedure

From the unpacked campaign directory, inventory the original local package:

```sh
python3 runner/inspect_historical_package.py --archive OCRT_paper_migration_2026-08-04.tar.gz
```

Look in `historical_import/HISTORICAL_PACKAGE_INVENTORY.json` for the extracted `run_commands.txt`. Set `COMMANDS` to its actual path and convert the commands. If the archive does not contain the original commands, the full run sequence remains unverified.

```sh
python3 runner/build_matrix_from_run_commands.py \
  --commands "$COMMANDS" --output matrices/HISTORICAL_RUN_MATRIX.csv
python3 runner/run_campaign.py \
  --runtime-root runtime/MIGRATION_PKG_2026-08-19 \
  --matrix matrices/HISTORICAL_RUN_MATRIX.csv \
  --output-dir results/polarization_full --workers 16 --pilot 16
```

The converter requires `--pssa` in every command and an explicit `--n-mu-water` for each water case. It rejects the broad truncation options. After checking the pilot, omit `--pilot 16` to process the remaining cases. See the [campaign run guide](../README_FIRST_KO.md) and the [original Korean recovery note](EXACT_HISTORICAL_MATRIX_BLOCKER_KO.md).
