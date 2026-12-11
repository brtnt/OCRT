# Simulate and reproduce a 350–1100 nm Rayleigh lookup table

The default `standard` profile writes a NetCDF of polarized radiance and reflectance on the full-disk (FD) atmospheric-correction grid. Use `--profile r38` to reproduce the manual's 12 viewing directions and the CSV used to validate the oxygen A and B bands and the sensor response. [Runnable example](rayleigh_hyperspectral.py)

## Standard full-disk calculation

| Quantity | `standard` setting |
|---|---|
| Wavelength | 751 vacuum band centers from 350 through 1100 nm at 1 nm spacing. Each output represents a unit, flat energy response over the center ±0.5 nm. |
| Geometry and wind | Solar zenith angle (SZA) 0–85° at 2.5° spacing (35 values), viewing zenith angle (VZA) 0–80° at 2.5° spacing (33 values), relative azimuth angle (RAA) 0–180° at 5° spacing (37 values). Wind speeds are 2, 4, 8, 12 and 20 m/s. One transport solution gives all 1,221 viewing directions of a scene. |
| Atmosphere | Sea level, latitude 45°, surface pressure 1013 hPa and AOD₅₅₅ = 0. Molecular scattering uses Bodhaine optical thickness and US62 molecular columns. Absorption uses AFGL `usstd76` gas profiles. The O₃ and H₂O columns are zero; O₂, NO₂, CO₂ and CH₄ retain their installed profiles. |
| Surface | Black Fresnel ocean with refractive index 1.34 and wind-dependent Cox–Munk roughness. Direct sunglint, in which sunlight reflects off the sea and reaches the sensor without atmospheric scattering, is separated. The solution includes atmospheric scattering and surface reflection of diffuse light. Water-leaving radiance is zero. |
| Transport | 40 atmospheric layers and 24 positive zenith quadrature nodes. The plane-parallel vector successive-orders-of-scattering (SOS) solver uses a convergence tolerance of 10⁻⁷ and at most 128 orders. Basic IPSS applies the directional spherical-shell correction factor κ to the converged plane-parallel Stokes field. The explicit VZA node used for output interpolation is 0°. |

At the 702 centers outside the oxygen bands, the solver runs once at the center-wavelength optical state and uses the TSIS solar energy for that 1 nm cell. In the O₂ B band (684–698 nm, 15 centers) and A band (748–781 nm, 34 centers), it uses layer-resolved oxygen absorption on a 0.0001 nm grid within each 1 nm window. At each representative wavelength, the oxygen profile enters both the plane-parallel SOS solution and the directional κ calculation. With the default seven points per oxygen window, one SZA and wind speed require 1,045 transport states for 751 outputs. [High-resolution oxygen inputs](../../../code/OCRT_Inelastic/data/gas_bands/spectra.json) · [TSIS solar input](../../../code/OCRT_Inelastic/data/solar/f0_tsis_1nm.txt)

For a strong absorption line that meets the seven-point Double-K criterion, the solver estimates the spectral rate of change from I using vertical gas optical depth as the coordinate. It reconstructs signed I, Q and U at the representative points. In other oxygen windows, the method selects seven actual wavelengths using layer transmittances and linearly weights their Stokes values. Both methods weight the reconstructed field by TSIS solar energy across the window.

### Run and resume

Run the following commands from the repository root. Use Python 3.10 or later, NumPy, netCDF4, threadpoolctl, Git and GCC with OpenMP. On Windows, use MinGW-w64 GCC. Install the listed Python packages with `python -m pip install numpy netCDF4 threadpoolctl`. This short run covers an ordinary wavelength and both oxygen bands.

```powershell
python docs/manual/examples/rayleigh_hyperspectral.py
python code/OCRT_C/tools/rayleigh_fd/build_worker.py --cc gcc --jobs 8
python docs/manual/examples/rayleigh_hyperspectral.py --run --bands 555 687 761 --szas 80 --winds 2 --workers 3 --outdir task/rayleigh_fd_test
```

Use a separate output directory for the full LUT.

```powershell
python docs/manual/examples/rayleigh_hyperspectral.py --run --outdir task/rayleigh_fd_standard
python docs/manual/examples/rayleigh_hyperspectral.py --status --outdir task/rayleigh_fd_standard
```

Give `--bands`, `--szas` and `--winds` space-separated values from the full axes. Set the number of independent jobs with `--workers`. Each job takes one wavelength, SZA and wind speed and calculates its own κ and surface reflection for that wind. Use `--fd-worker` to set the path to the built executable. To resume, run the same command with the same inputs, worker, axes and output directory. The driver skips completed scenes using checkpoints and assembles the NetCDF at the end. Start a different configuration in a new directory.

### Output and validation coverage

The full `rayleigh_fd.nc` contains 131,425 wavelength–SZA–wind combinations and 160,469,925 directional cells. `rho_I`, `rho_Q` and `rho_U` are dimensionless top-of-atmosphere (TOA) reflectances. `Ltoa_I`, `Ltoa_Q` and `Ltoa_U` are radiances integrated over 1 nm (W m⁻² sr⁻¹). All six variables use the dimension order `wind, wavelength, raa, vza, sza`. `F0` is the incident solar irradiance integrated over the same band (W m⁻²). For each Stokes component, $L_{j,\mathrm{TOA}}=\rho_j F_0\cos(\mathrm{SZA})/\pi$. `spectral_nodes` records the number of representative points used. Check run completion, the total cell count, finiteness of all variables and positive intensity.

On 10 December 2026, the Windows reference run with these settings took **35 min 34 s** from empty checkpoints to the final NetCDF using 16 workers with one thread each. The file contained 3,064,158,020 bytes (3.06 GB). All six variables were finite with no missing values. At 555 nm, all six matched an independent single-wavelength run bit for bit at every wind speed and direction. Runtime and file size can vary with the compiler, storage, CPU and process count. At 555 nm, the difference in TOA I between basic IPSS and the 400-layer IPSSM(4) evaluation was 1.14% RMS relative to the high-precision I. The largest difference, 11.07%, occurred at SZA 82.5°, VZA 80°, RAA 180° and wind speed 2 m/s. This comparison measures the difference between the two transport configurations.

The public-source rebuild was tested at all directions for all 751 wavelengths at SZA 80° and wind speed 2 m/s. A second test covered 350, 555, 687, 761 and 1100 nm at SZAs of 0°, 80° and 85° and winds of 2 and 20 m/s. Every value of all six outputs matched the local full-disk reference bit for bit in this build. [Validation results](../../validation/rayleigh_fd_standard_2026-12-10/validation.json) · [Five-wavelength NetCDF comparison script](../../validation/rayleigh_fd_standard_2026-12-10/compare_standard.py)

## R38 CSV example for 12 viewing directions

Sections 1–6 below describe `--profile r38`. At SZA 40°, it combines 751 wavelength centers with 12 directions to produce 9,012 rows. The R38 sensor example reads this CSV and its run record. [Validation figures and reference values (Korean report)](../../validation/rayleigh_o2_spectral_response_2026-12-09/REVIEW_KO.md)

## 1. Scene and numerical settings

| Quantity | Setting and interpretation |
|---|---|
| Atmospheric geometry | Horizontally homogeneous, plane-parallel atmosphere (PPA). Spherical-shell corrections are off. |
| Molecular scattering | The US Standard Atmosphere 1962 (US62) supplies the molecular column by altitude. Surface pressure is 1013.25 hPa. Rayleigh optical thickness uses the default Bodhaine et al. (1999) model. |
| Gas absorption | AFGL US Standard 1976 (`usstd76`) supplies temperature, pressure and vertical gas profiles. The O₃ and H₂O columns are explicitly set to zero. O₂, NO₂, CO₂ and CH₄ retain their installed concentrations. |
| Aerosols and in-water sources | Reference aerosol optical depth AOD₅₅₅ is zero. With the black-ocean boundary, underwater particle scattering, fluorescence and Raman sources are off, and water-leaving radiance is zero. |
| Sea surface | `black_fresnel_ocean`, refractive index 1.34, wind speed 5 m/s and Cox–Munk surface slopes. `--decouple-sunglint` separates specular reflection of the direct solar beam from TOA I, Q and U. TOA still includes Fresnel reflection of diffuse skylight and atmospheric scattering. |
| Solar and viewing angles | SZA 40°. All combinations of VZA 0°, 30° and 60° with RAA 0°, 90°, 180° and 270°. All angles are in degrees. A direction of 360° is equivalent to 0°. |
| Multiple scattering and polarization | Polarized SOS. Default atmospheric settings here are 24 positive Gauss–Legendre zenith nodes, maximum azimuthal Fourier order 2, at most 20 SOS iterations and convergence tolerance 10⁻⁷. The 12 output directions are independent of the internal quadrature nodes. |
| Vertical grid | The gas profiles have 40 boundaries and 39 layers between the surface and 100 km. The initial RT grid is divided according to cumulative optical depth. The comparison based on 1 nm mean cross sections uses 25,600 layers in the oxygen A and B bands and the default 40 layers elsewhere. The final, grouped oxygen-band calculations use **3,200 layers**. |

`--atm-profile usstd76` selects the gas profile. US62 supplies molecular columns for scattering. The output `rayleigh_band_manifest.json` records shared scene arguments in `scene_args` and the band-integration settings in `groups`, `layers`, `reference_vza_deg` and `nodes_by_center`. To inspect the precise commands and layer counts passed to the native solver at each band center, see `jobs[].argv` in the center-wavelength reference LUT's `manifest.json`. [Scene driver](rayleigh_hyperspectral.py) · [Native solver defaults](../../../code/OCRT_C/src/rt_types.h) · [Atmospheric vertical grid](../../../code/OCRT_C/src/rt_atm.c)

### Gas columns

Each entry gives the **number of molecules between the surface and the top of the atmosphere** in molecules cm⁻². The column integral uses the trapezoidal rule on mixing ratio in ppmv times air number density at each altitude. In $N_g=\int 10^{-6}\,q_g(z)n_{\rm air}(z)\,dz$, height is in cm. For NO₂, the distributed AFGL file preserves the OCRT NO₂ profile. [Installed profile and column definitions](../../../code/OCRT_C/inputs/afgl_atm/afgl_usstd76.dat) · [Column integration code](../../../code/OCRT_C/src/rt_absorption.c)

| Gas | Applied column (molecules cm⁻²) | Input |
|---|---:|---|
| H₂O | 0 | `--gas-column-h2o 0` |
| O₃ | 0 | `--gas-column-o3 0` |
| O₂ | 4.50694 × 10²⁴ | Integral of installed profile |
| CO₂ | 7.11622 × 10²¹ | Integral of installed profile |
| NO₂ | 2.84941 × 10¹⁵ | Integral of installed profile |
| CH₄ | 3.55318 × 10¹⁹ | Integral of installed profile |

### Relative azimuth and polarization reference frame

Measure solar and viewing azimuths (SAA and VAA) from the surface pixel, using the same zero and positive direction of rotation. The reported RAA is `(VAA − SAA) mod 360°`. The viewing meridian, defined by the viewing direction and the vertical, is the polarization reference plane. I is intensity. Q and U are signed linear polarization components. The default surface convention is `q_convention=1`, with Fresnel-kernel Q equal to `(Rp−Rs)/2`. RAA 90° and 270° are mirror directions that preserve the sign information in U. At VZA 0° the meridian is degenerate, so the reproduction checks use VZA 30° and RAA 90°. [Geometry and Stokes conventions](../latex/en/01_concepts_geometry.tex)

## 2. Spectral grid and optical inputs

Output **vacuum center wavelengths are 350, 351, …, 1100 nm**. The default 1 nm energy response is rectangular and equal to one within ±0.5 nm of each center. The default scene specifies no instrument response tied to a particular sensor, observation date or location.

| Spectral region | Centers | Numerical treatment |
|---|---|---|
| O₂ B band | 684–698 nm, 15 centers | Integrate each 1 nm cell using the 683.5–698.5 nm line table. |
| O₂ A band | 748–781 nm, 34 centers | Integrate each 1 nm cell using the 747.5–781.5 nm line table. |
| All other wavelengths | 350–683, 699–747 and 782–1100 nm, 702 centers | Use the native center-wavelength reflectance and convert to radiance with the solar irradiance in that 1 nm cell. |

The high-resolution oxygen tables give AFGL layer optical depths on a vacuum wavelength grid with spacing 0.0001 nm. A 1 nm cell includes both endpoints, for 10,001 samples. The tables use HITRAN lines, Voigt line shapes with air and self pressure broadening and pressure shifts, TIPS-2021 and line wings out to ±25 cm⁻¹ from line center. Line mixing and collision-induced absorption (CIA) are omitted. In each grouped RT calculation, the high-resolution profile replaces the default O₂ optical depth. Other gases use the installed 1 nm cross sections. [Line-table settings and file hashes](../../../code/OCRT_Inelastic/data/gas_bands/spectra.json) · [Gas cross-section tables](../../../code/OCRT_C/inputs/xsec/README.md)

The solar spectral irradiance $F_0$ is the distributed NASA OBPG copy of the TSIS-1 Hybrid Solar Reference Spectrum (HSRS). Multiply the source values in mW cm⁻² µm⁻¹ by 0.01 to obtain W m⁻² nm⁻¹. Interpolate linearly between source samples. Each value in the 1 nm $F_0$ table is the average over its center ±0.5 nm. The source solar spectrum and the 0.0001 nm oxygen line tables have different sampling intervals. [TSIS source data and provenance header](../../../code/OCRT_Inelastic/data/solar/source/f0_tsis_hires.txt) · [1 nm solar irradiance table](../../../code/OCRT_Inelastic/data/solar/f0_tsis_1nm.txt)

## 3. TOA reflectance within oxygen absorption lines

A single cell can contain a strong absorption line and an adjacent transmission window. Computing transmittance from the mean optical depth can then differ substantially from averaging the transmittance itself. For example, over 760.5–761.5 nm the solar-irradiance-weighted direct downward transmittance for oxygen alone at SZA 40° is 0.16815. Applying the mean vertical optical depth of about 17.20 from the same table gives about 1.76 × 10⁻¹⁰. Those two values describe the direct downward beam. The following procedure computes TOA reflectance including surface reflection and atmospheric scattering. [Direct transmittance comparison (Korean report)](../../validation/rayleigh_o2_761_2026-12-09/REVIEW_KO.md)

1. Divide the 1 nm cell into four contiguous 0.25 nm intervals. The weight at each fine wavelength is $F_0(\lambda)S(\lambda)\,d\lambda$, where $S$ is the relative energy response within the interval.
2. At each fine wavelength, compute cumulative O₂ transmittance over the 39 altitude intervals. The reference path combines a downward solar path at SZA 40° and an upward path at VZA 30°. Its effective cosine is $\mu_*=[1/\cos(40^\circ)+1/\cos(30^\circ)]^{-1}$.
3. Within each interval, group wavelengths with similar transmittance profiles. Use molecular-column and solar-irradiance weights to refine groups with high within-group variance. The default maximum is 64 groups per 0.25 nm interval. Stop subdividing a group when the transmittance range (maximum minus minimum) is at most 0.001 at every altitude.
4. Invert the weighted mean cumulative transmittance in each group to obtain optical depth. Difference adjacent altitude boundaries to obtain the effective optical depth of each layer. Solve elastic multiple-scattering RT with this O₂ profile at the group's weighted center wavelength. All 12 viewing directions share the layer profile, with scattering and propagation solved for each direction. The reference VZA is used only to construct the groups.
5. For each of the 12 directions, sum the group TOA I, Q and U with the solar-irradiance and response weights. The validation run required 6,507 grouped angular-grid calculations over the 49 cells, ranging from 4 to 256 per cell. The 687 nm and 761 nm cells used 200 and 256 calculations, respectively. [Group construction](../../../code/OCRT_C/scripts/inelastic_gas_bands.py) · [TOA integration](../../../code/OCRT_C/scripts/rayleigh_band.py)

## 4. Outputs and reference values

For Stokes component $j\in\{I,Q,U\}$ and $\mu_0=\cos(40^\circ)$, the quantities are defined by

$$
E_0=\int F_0(\lambda) S(\lambda)\,d\lambda,\qquad
L_{j,\mathrm{band}}=\int L_j(\lambda)S(\lambda)\,d\lambda,\qquad
\rho_j=\frac{\pi L_{j,\mathrm{band}}}{\mu_0 E_0}.
$$

| File or column | Definition |
|---|---|
| `wavelength_nm`, `sza_deg`, `vza_deg`, `raa_deg` in `toa_rayleigh.csv` | Keys identifying wavelength and geometry. |
| `spectral_treatment` | `resolved_O2_1nm` denotes integration over fine oxygen wavelengths. `native_center` denotes the center-wavelength reflectance. |
| `F0_band_W_m2` | Extraterrestrial solar irradiance $E_0$ integrated over 1 nm, in W m⁻². |
| `Ltoa_I_W_m2_sr`, `Ltoa_Q_W_m2_sr`, `Ltoa_U_W_m2_sr` | TOA radiances integrated over 1 nm, in W m⁻² sr⁻¹. |
| `rho_I`, `rho_Q`, `rho_U` | **Dimensionless TOA reflectances** normalized by the equation above. The example does not produce water-leaving remote-sensing reflectance $R_{rs}$ (sr⁻¹). |
| `rayleigh_band_manifest.json` | Scene arguments, grids, number of groups per center and SHA-256 hashes of the inputs, executables, computational code and outputs. |
| `spectral_lut.csv`, `manifest.json` | The center-wavelength reference LUT and its run record. The default run generates these, or reads them from `--reuse-mean-dir`. Their irradiance and transmittance diagnostics apply to that center-wavelength calculation. |

The reference direction is SZA 40°, VZA 30°, RAA 90°. The oxygen-on/off percentages vary only oxygen, keeping the 1 nm window, 3,200 layers, other gases and surface the same. The mean-cross-section column gives the older 25,600-layer comparison.

| Center | O₂ off, 1 nm $\rho_I$ | O₂ on, mean cross section $\rho_I$ | O₂ on, final $\rho_I$ | Final $\rho_Q$ | Final $\rho_U$ | Change in I due to O₂ |
|---|---:|---:|---:|---:|---:|---:|
| 687 nm | 0.017310276 | 0.005899885 | 0.013594604 | 0.002427276 | −0.004168143 | −21.47% |
| 761 nm | 0.011361494 | 0.000200996 | 0.003869820 | 0.000687621 | −0.001254173 | −65.94% |

A second reference solved the actual oxygen profile at each of 1,001 wavelengths spaced at 0.001 nm, using the same 3,200 layers. Across the 12 directions, the maximum $|\Delta\rho_I|/\rho_{I,\rm ref}$ for the grouped result was 0.00583% at 687 nm and 0.01641% at 761 nm. At 761 nm, increasing only the vertical resolution from 3,200 to 6,400 layers changed I by at most 0.09210% for a flat response. The former comparison measures grouping error, and the latter measures the difference between two vertical grids. Other SZAs, gas profiles, aerosols, oceans and comparisons with observations require separate validation. At the other 702 centers (8,424 rows), I, Q and U matched the original center-wavelength output. The reference CSV SHA-256 is `44c8211eed0f2fc22506ff5aa133233c0c77662ec20dae91eb1783b520b5be81`. [Directional values and validation metrics](../../validation/rayleigh_o2_spectral_response_2026-12-09/validation.json) · [Full spectrum and oxygen-band details](../../validation/rayleigh_o2_spectral_response_2026-12-09/band_comparison.png)

This validation covers oxygen bands in a plane-parallel scene with zero water vapor. It does not quantify errors in water-vapor absorption bands such as the 935–936 nm lines. At large zenith angles in a spherical atmosphere, solar and viewing slant paths and the transmittance at each altitude change. Check spectral and vertical convergence at the geometry in use.

## 5. Reproduce R38 in PowerShell

Run these commands from the repository root. The Windows x86-64-v3 reference build requires Python 3, NumPy, Git and MSYS2 MinGW64 GCC with OpenMP. If the main C solver and the Rayleigh band worker are already available, start with the plan command in the second block. The executables are built separately. Building the band worker applies the distributed transport patch to the existing C sources. [Windows build](../../../code/OCRT_C/build_win.bat) · [Band worker build](../../../code/OCRT_C/tools/inelastic_worker/build_worker.py)

```powershell
.\code\OCRT_C\build_win.bat
python .\code\OCRT_C\tools\inelastic_worker\build_worker.py --core code/OCRT_C --cc gcc --output code/OCRT_C/build/ocrt_rayleigh_band_rt.exe
if ($LASTEXITCODE -ne 0) { throw 'Rayleigh band worker build failed' }
```

```powershell
python .\docs\manual\examples\rayleigh_hyperspectral.py --profile r38
python .\docs\manual\examples\rayleigh_hyperspectral.py --profile r38 --run --workers 8
if ($LASTEXITCODE -ne 0) { throw 'Rayleigh LUT generation failed' }
```

The default directory is `task/rayleigh_350_1100_o2_resolved/`. The driver saves intermediate results for each center. After an interruption, use the same inputs, output directory and arguments to reuse the completed intervals that pass verification. Use a new `--outdir` for a different experiment.

| Option | Purpose |
|---|---|
| `--workers N` | Concurrent jobs, default 4. Each RT process uses one OpenMP thread. The validation run reused an existing completed mean-cross-section LUT and took about 11 min 14 s to generate the oxygen bands with 12 workers. A run from scratch also takes time to generate the center-wavelength LUT. |
| `--groups N` / `--band-layers N` | Maximum groups per 0.25 nm interval (default 64) and atmospheric RT layers per group (default 3,200). |
| `--profile r38 --mean-cross-sections --run` | Reproduce the older 1 nm mean-cross-section reference. The default output is `task/rayleigh_350_1100_usstd76_o3_h2o_off/spectral_lut.csv`. |
| `--profile r38 --gas-free --run` | Manual R38 control with all six gas columns set to zero. Use the oxygen-only switch comparison above to quantify the O₂ effect. The gas-free control also changes the other gases. |
| `--reuse-mean-dir PATH` | Directory containing a completed `spectral_lut.csv` and `manifest.json` for the same scene. The driver verifies the executable, scene inputs, wavelengths, angles and hashes. |
| `--exe PATH` / `--band-worker PATH` | Paths to the native center-wavelength solver and oxygen-band worker, respectively. Relative paths are resolved from `code/OCRT_C`. |

Use PowerShell to check completion and inspect the reference direction. SHA-256 checks the integrity of an identical distributed result file. When using another compiler or architecture, also compare the physical quantities and tolerances above.

```powershell
$lut = '.\task\rayleigh_350_1100_o2_resolved'
$meta = Get-Content -Raw -LiteralPath "$lut\rayleigh_band_manifest.json" | ConvertFrom-Json
$hash = (Get-FileHash -LiteralPath "$lut\toa_rayleigh.csv" -Algorithm SHA256).Hash
if ($meta.status -ne 'complete' -or $meta.total_rows -ne 9012 -or $hash -ne $meta.toa_sha256) {
    throw 'LUT completion status, row count or SHA-256 does not match'
}
Import-Csv -LiteralPath "$lut\toa_rayleigh.csv" |
    Where-Object { [int]$_.wavelength_nm -in 687,761 -and [double]$_.vza_deg -eq 30 -and [double]$_.raa_deg -eq 90 } |
    Select-Object wavelength_nm,rho_I,rho_Q,rho_U
```

## 6. Integrate a sensor response

The sensor example takes a two-column CSV containing vacuum `wavelength_nm` and relative **energy** `response`. Wavelengths must increase and responses must be nonnegative. The evaluator interpolates linearly between response samples and uses zero outside them. The nonzero support must lie within 349.5–1100.5 nm. For a table supplied as a photon response, check the provider's units and calibration definition and convert to an energy response first. [Sensor integration script](rayleigh_sensor_band.py)

```powershell
python .\docs\manual\examples\rayleigh_sensor_band.py --lut-dir task/rayleigh_350_1100_o2_resolved --srf docs/validation/rayleigh_o2_spectral_response_2026-12-09/sensor_test_response.csv --output task/rayleigh_sensor_761_test.csv
```

Within oxygen bands, the sensor response enters the solar-irradiance weights at fine wavelengths. If the response is constant throughout a 1 nm cell, the script reuses the integrated cell result. Outside the oxygen bands, it uses center-wavelength reflectance and integrates the product of the linearly interpolated TSIS irradiance and SRF. The sensor output `Ltoa_*_W_m2_sr_nm` is $L_{j,\rm band}/\int S\,d\lambda$, and `F0_response_mean_W_m2_nm` is $E_0/\int S\,d\lambda$. Compute DoLP from the band-integrated Stokes components as $\sqrt{Q^2+U^2}/I$.

The example input is a **synthetic validation SRF** with responses 0, 1, 0.5 and 0 at 760.5, 760.8, 761.25 and 761.5 nm, respectively. Its area is 0.55 nm. At VZA 30° and RAA 90°, it gives `rho_I` = 0.003695632. A flat 1 nm response at the same center gives 0.003869820. Record the wavelength axis, response shape and polarization reference plane when comparing sensors. [Synthetic SRF](../../validation/rayleigh_o2_spectral_response_2026-12-09/sensor_test_response.csv) · [Sensor results at all 12 directions](../../validation/rayleigh_o2_spectral_response_2026-12-09/sensor_test_result.csv) · [RTSOS instrument-response treatment (Korean report)](../../validation/rayleigh_o2_spectral_response_2026-12-09/RTSOS_KO.md)
