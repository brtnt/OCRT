# Scientific and numerical settings for the campaign

These settings belong to the archived August 2026 polarization-sensitivity campaign. Use the [campaign configuration](../config/polarization_campaign_pssa_16core.json) when reproducing its runs.

| Setting | Campaign value and scope |
| --- | --- |
| Atmospheric PSSA | Enabled through an explicit `--pssa` on each actual command. It corrects the direct-beam atmospheric path from TOA to just above the surface (0+). Water uses the existing plane-parallel geometry. |
| Water-particle phase function | The campaign's exact FR631 phase tables and direct linear kernel. Broad water-particle truncation is off. The local cap from 0 to 0.005° is unused. |
| Parallel execution | 16 independent OCRT process workers with one OpenMP thread per worker. |
| Water angular quadrature | Each water case supplies its own explicit advanced `--n-mu-water` value. A missing value stops that run. |
| Advanced and debug controls | `OCRT_ADVANCED=1` enables the advanced setting. The campaign adds no test or debug option and runs with `OCRT_DEBUG` unset. |

See the [campaign run guide](../README_FIRST_KO.md) for example commands and the [original Korean settings](SOURCE_BASIS_KO.md) for the historical record.
