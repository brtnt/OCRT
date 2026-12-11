# OCRT output variables at TOA and the air–water interface

`TOA` is the top of the atmosphere, where upward Stokes quantities are evaluated in the sensor direction. `0+` is the air side immediately above the sea surface. `0-` is the water side immediately below.

## Normalization

| Quantity | Definition | Units |
|---|---|---|
| TOA `rho_*` | Directional reflectance (BRF convention). OCRT Convention B gives `rho = I_TOA/mu_s`. | Dimensionless |
| `Rrs0plus_*` | `{Lu,Qu,Uu}(0+)/Ed(0+)` | sr⁻¹ |
| `rrs0minus_*` | `{Lu,Qu,Uu}(0-)/Ed(0-)` | sr⁻¹ |
| `BRF0plus_*`, `BRF0minus_*` | `pi*Rrs0plus_*`, `pi*rrs0minus_*` | Dimensionless |

An incident-direction radiance boundary condition defines the BRDF. OCRT's Rrs and rrs use the total downwelling irradiance. The radiance `L` and irradiance `Ed` are available separately for analyses that need the underlying quantities.

## TOA Stokes outputs

| Variable | Meaning |
|---|---|
| `TOA_rho_I/Q/U` | TOA Stokes reflectance with the direct sunglint contribution separated |
| `TOA_rho_atm_I/Q/U` | Atmospheric path component in a coupled ocean run |
| `TOA_rho_water_direct_I/Q/U` | TOA water signal excited by direct sunlight |
| `TOA_rho_water_sky_I/Q/U` | TOA water signal excited by diffuse illumination from the atmosphere |
| `TOA_rho_water_total_I/Q/U` | Sum of the direct and sky water signals |
| `TOA_rho_glint_direct_I/Q/U` | Increment from direct solar Cox–Munk sunglint |
| `TOA_rho_glint_on_I/Q/U` | Final TOA reflectance including direct sunglint |
| `I_TOA/Q_TOA/U_TOA` | Internal radiance state. Standard output reports reflectance by default. |

For coupled ocean runs, `TOA_rho = TOA_rho_atm + TOA_rho_water_total` and `TOA_rho_glint_on = TOA_rho + TOA_rho_glint_direct`.

For a non-ocean surface, `TOA_rho_atm` contains the solved atmosphere-plus-surface path. Separating the two requires a companion black-surface solve, which this output path does not perform.

## Atmospheric transmittance

| Variable | Meaning |
|---|---|
| `T_dir_dn` | Downward transmittance of the unscattered solar beam on the Beer–Lambert or pseudo-spherical path |
| `T_diff_dn_hemi` | Hemispheric integral of downwelling diffuse radiance at the base of the atmosphere from the successive-orders-of-scattering (SOS) solver, in the transmittance normalization |
| `T_total_dn_hemi` | Total downward irradiance transmittance, `T_dir_dn + T_diff_dn_hemi` |
| `T_diff_dn_dir` | Diffuse component in the specified direction reconstructed from the downward atmospheric SOS field |
| `T_dir_up_view` | Unscattered upward Beer–Lambert component for the selected view |
| `TOA_water_signal_I` | TOA radiance carried from the ocean by the atmospheric bottom-source SOS pass, `I_TOA_total - I_atm_path` |
| `T_total_up_view` | Source-dependent effective upwelling transmittance preserving the actual ocean BRDF, `TOA_water_signal_I / Lu0plus` |
| `T_diff_up_view` | Effective contribution from scattering and angular redistribution, `T_total_up_view - T_dir_up_view` |
| `T_up_rt_valid` | 1 for a valid bottom-source SOS solution, 0 for an undefined result or fallback |
| `diag_sunglint_up_flux_ratio` | Legacy diagnostic `rho_glint*mu_sun` |
| `diag_TOA_up_flux_ratio` | Legacy diagnostic `rho_TOA*mu_sun` |

Effective upward transmittance depends on the angular distribution of `Lu(0+)` and the ocean BRDF. The solver evaluates it from the actual source. Copying the downward hemispheric transmittance by reciprocity or adding that value to `exp(-tau/mu_view)` would lose this dependence. If the required bottom-source solve is unavailable, the output is `NaN` for `T_diff_up_view` and `T_total_up_view`, with `T_up_rt_valid=0`.

`T_diff_up_view` can be negative when redistribution reduces radiance in the selected view relative to the direct unscattered component. Both diagnostic flux ratios use a different normalization from these transmittances.

## Air side at 0+

| Variable | Meaning |
|---|---|
| `Lu0plus/Qu0plus/Uu0plus` | Upwelling Stokes radiance in the selected direction |
| `Ed0plus` | Total downwelling irradiance just above the sea surface |
| `Ed0plus_direct` | Downwelling irradiance in the unscattered collimated solar beam reaching 0+ |
| `Ed0plus_diffuse` | Diffuse downwelling irradiance, `Ed0plus-Ed0plus_direct` |
| `Rrs0plus_I/Q/U` | Above-water Stokes remote-sensing reflectance |
| `BRF0plus_I/Q/U` | Dimensionless directional factor, `pi*Rrs0plus` |

Calculating `Eu0plus` would require reconstructing and integrating the full upwelling air-side hemisphere. This output path omits it. A single `Lu0plus` view is insufficient to estimate the integral.

## Water side at 0−

| Variable | Meaning |
|---|---|
| `Lu0minus/Qu0minus/Uu0minus` | Upwelling underwater Stokes radiance in the selected direction |
| `Ed0minus` | Total downwelling irradiance just below the surface |
| `Ed0minus_direct` | Downwelling irradiance in the unscattered collimated solar beam after Fresnel/Snell transmission |
| `Ed0minus_diffuse` | Diffuse downwelling irradiance, `Ed0minus-Ed0minus_direct` |
| `Eu0minus` | Total upwelling irradiance just below the surface |
| `Eu0minus_direct` | Zero for the deep-water, black-bottom model |
| `Eu0minus_diffuse` | Diffuse upwelling irradiance, equal to `Eu0minus` in this model |
| `rrs0minus_I/Q/U` | Underwater remote-sensing reflectance |
| `BRF0minus_I/Q/U` | `pi*rrs0minus` |
| `Kd0minus`, `Ku0minus` | Downwelling and upwelling diffuse attenuation diagnostics just below the surface |

The six direct/diffuse irradiance components describe an angular split at each boundary. Direct is the unscattered collimated solar beam. Diffuse is the hemispheric integral of the remaining directional field. This split does not track the original source of every multiply scattered photon. The following sums hold in internal double precision.

```text
Ed0plus  = Ed0plus_direct  + Ed0plus_diffuse
Ed0minus = Ed0minus_direct + Ed0minus_diffuse
Eu0minus = Eu0minus_direct + Eu0minus_diffuse
```

The historical implementation record gives the detailed definitions and performance policy. [PSSA scope and radiometric split](PSSA_SCOPE_AND_RADIOMETRY_SPLIT_2026-07-18.md)

## Inherent optical properties

`a_w,b_w,bb_w,a_dom,a_pig,b_pig,bb_pig,a_min,b_min,bb_min,a_total,b_total,bb_total,omega_total` give the water, dissolved, pigment, mineral and total optical terms. Absorption, scattering and backscattering coefficients are in m⁻¹. Single-scattering albedo `omega_total` is dimensionless.

## Outputs identified for future work in the original reference

- Full air-side hemispheric upwelling irradiance `Eu0plus`.
- Full separation into `rho_atm_path`, `rho_surface_diffuse` and `rho_surface_direct` for non-ocean surfaces.
- An optional upward Mueller transmission operator connecting the full directional Stokes fields.
- A proposed `--output-radiometry` mode for requesting the full single-run variable set in LUT and batch CSV output.

[Korean translation](OCRT_OUTPUT_VARIABLE_REFERENCE_KO.md)
