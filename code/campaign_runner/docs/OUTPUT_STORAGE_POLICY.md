# Campaign outputs and storage

The verified, losslessly compressed `.csv.gz` file is the source of record for each full-grid run. The runner writes a temporary raw CSV, checks its structure, row count, geometry and finite values, compresses it, then renames the completed compressed file atomically. It removes the temporary raw CSV by default. Use `--keep-raw` to retain it.

Use the files in the campaign output directory to trace and reproduce a result.

| File | Recorded information |
| --- | --- |
| `run_manifest.csv` | Each case's execution status, command when executed, elapsed time, row count, output path and size, hashes of the binary and output, and log paths. |
| `run_config.json` | Selected campaign settings, child-process environment variables, worker count, binary and matrix hashes. |
| `run_commands.txt` | The generated command lines for the selected cases. |
| `PILOT_OR_RUN_ESTIMATE.json` | Timing and size estimates based on measured results. |

To plan disk capacity, run a 16-case pilot of the intended matrix and use the measured mean compressed size. When reprocessing a validation figure, release the source CSV.GZ, derived metrics, scatter or residual plots, plotting script, plot-to-data map (`PLOT_DATA_MAP`), and manifest together in the same revision.

See the [runner](../runner/run_campaign.py), the [campaign run guide](../README_FIRST_KO.md), and the [original Korean storage policy](OUTPUT_STORAGE_POLICY_KO.md). The runner records the child environment in `run_config.json`, alongside the per-case manifest.
