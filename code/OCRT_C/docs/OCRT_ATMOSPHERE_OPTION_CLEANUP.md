# Atmospheric options

| Option | Compatibility spelling | Physical input |
|---|---|---|
| `--surface-pressure P` | `--pressure P` | Surface pressure in hPa, used to scale the Rayleigh column |
| `--gas-profile NAME` | `--atm-profile NAME` | AFGL vertical profile of absorbing gases |
| `--aod-555 X` or `--aod-865 X` | `--aod X` together with `--aod-ref-wavelength NM` (default 555 nm) | Aerosol optical depth at a fixed reference wavelength |
| `--rayleigh on` or `--rayleigh off` | `--no-rayleigh` is the off spelling | Bulk molecular scattering, controlled through the pressure setting |

The molecular profile uses the fixed US Standard Atmosphere 1962. Surface pressure scales the Bodhaine (1999) Rayleigh column. Gas absorption uses the selected AFGL profile and gas-column settings. The aerosol model uses the selected `.mie` file, reference AOD and a 2 km exponential profile. The `--pssa` switch applies the pseudo-spherical treatment to the direct solar path.

Earlier interface notes recommended `--aod-band` for AOD at the current calculation wavelength. The current parser rejects it with exit code 2. Select a fixed reference and let the solver calculate the spectral AOD. [AOD reference wavelength](OCRT_AOD_REFERENCE_WAVELENGTH.md) · [Korean documentation](OCRT_ATMOSPHERE_OPTION_CLEANUP_KO.md)
