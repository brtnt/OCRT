# Campaign package layout

The August 2026 core package and its external data were distributed separately. Place the eleven data archives listed in the [parts manifest](manifests/REQUIRED_EXTERNAL_DATA_PARTS.csv) in the parent of the unpacked core package, or point the installer to their directory. The archives total about 1.4 GiB compressed. The core distribution does not duplicate them.

| Path in the original distribution | Contents |
| --- | --- |
| `base/` | The migration runtime and the approved code and numerical-policy overlay used for this campaign. These archives are absent from the Git checkout. |
| [runner/](runner/) | Setup, 16-process campaign execution, resuming and monitoring, and inspection of the historical archive. |
| [config/](config/) | PSSA, parallelism, truncation and output settings. |
| [matrices/](matrices/) | The runnable 15-case pure-Rayleigh matrix and the empty placeholder for the full historical matrix. |
| [docs/](docs/) | The missing historical inputs, calculation settings and output policy. |
| [manifests/](manifests/) | Expected archive names, SHA-256 hashes and sizes for the core inputs and PART00–PART10. |

See the [run guide](README_FIRST_KO.md) for setup and execution. The [original Korean package layout](PACKAGE_LAYOUT_KO.md) is preserved with the distribution.
