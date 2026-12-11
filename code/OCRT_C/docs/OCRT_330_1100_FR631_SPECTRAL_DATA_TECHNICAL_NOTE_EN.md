# OCRT optical data for 330–1100 nm and regeneration of the FR631 Mie tables

This technical note describes the 2026-08-20 data release for elastic, coupled ocean–atmosphere OCRT. Sections 16 and 17 record the subsequent decisions on truncation and validation artifacts.

## 1. Design objective

All production optical inputs cover 330–1100 nm. The particle phase functions resolve forward scattering on a fixed, high-resolution angular grid. Each input table explicitly covers its supported domain, so production calculations do not depend on runtime corrections to out-of-range values.

## 2. Data inventory

| Data | Count | Coverage |
|---|---:|---|
| Atmospheric SnF/OPAC Mie tables | 16 | 330–1100 nm, 1 nm, FR631 |
| Ahmad 2010 paper-based Mie tables | 80 | 330–1100 nm, 1 nm, FR631 |
| Ahmad 2010 AccuRT-based Mie tables | 80 | 330–1100 nm, 1 nm, FR631 |
| AHN mineral Mie tables | 4 | 330–1100 nm, 1 nm, FR631 |
| Detritus Mie table | 1 | 330–1100 nm, 1 nm, FR631 |
| EAP phytoplankton Mie tables | 17 | 330–1100 nm, 1 nm, FR631 |
| PLOPS chlorophyll-specific absorption | 1 | 330–1100 nm, 1 nm |
| AHN scalar specific absorption and scattering (a*, b*) | 8 | At least 330–1100 nm |
| Absorbing-gas LUTs | 6 | 330–1100 nm, 1 nm, 40 levels |
| Pure-water absorption temperature coefficient ψT | 1 | 330–1100 nm, 1 nm |

## 3. FR631 scattering angles

FR631 contains 631 angles in descending order. Each segment boundary appears once.

| Range | Step | Intervals |
|---|---:|---:|
| 180° to 20° | 0.5° | 320 |
| 20° to 5° | 0.1° | 150 |
| 5° to 1° | 0.05° | 80 |
| 1° to 0.2° | 0.02° | 40 |
| 0.2° to 0° | 0.005° | 40 |

The delivered grid follows the specification’s explicit 631-line list and segment definitions. Its summary gave inconsistent point counts for the half-open ranges [0°, 1°) and [0°, 10°). The explicit list contains 80 and 210 points in those ranges, respectively.

At each source wavelength, the Mie calculation evaluated the single-particle or ensemble phase matrix directly at every FR631 angle, including the forward segment with 0.005° spacing. No angular interpolation from a 0.5° or 0.1° calculation was used.

## 4. Common requirements for Mie phase matrices

### 4.1 Normalization

With μ the cosine of the scattering angle, each wavelength column satisfies

```text
(1/2) ∫[-1,1] P11(μ) dμ = 1
```

The bulk asymmetry parameter is calculated from the same FR631 P11 column.

```text
g = (1/2) ∫[-1,1] μ P11(μ) dμ
```

### 4.2 Values at 1 nm spacing

The Mie solver evaluated the source wavelength nodes selected for each particle family. Between the nodes, integer-wavelength columns were generated as follows.

1. Interpolate P11 along the wavelength axis using PCHIP in log space.
2. Interpolate P12/P11 and P33/P11 along wavelength using PCHIP. Limit both ratios to [−1, 1].
3. Reconstruct P12 and P33 and renormalize each 1 nm column.
4. Recalculate g from the final FR631 P11 at that wavelength.

This procedure interpolates between wavelengths only. FR631 angles are evaluated directly. At runtime, all integer-nanometre columns are present and only fractional wavelengths require linear interpolation.

### 4.3 Mueller matrix checks

The audit checked these inequalities in every column.

```text
P11 > 0
|P12| <= P11
|P33| <= P11
```

## 5. Atmospheric aerosols

### 5.1 Families

The 176 tables comprise 16 SnF/OPAC models, 80 models based on the Ahmad et al. (2010) paper and 80 based on the Ahmad 2010 AccuRT inputs. Each set of 80 combines eight relative humidities with ten fine-mode volume fractions.

### 5.2 Extending the refractive indices

The original 20-node input card was extended to include 330 and 1100 nm. The real and imaginary parts were treated independently. The 330 nm value was extrapolated linearly from 350–400 nm. The 1100 nm value was interpolated linearly between 860 and 1240 nm.

Direct phase calculations used the following wavelength nodes in nm.

```text
330, 350, 400, 412, 443, 470, 488, 515,
550, 590, 633, 670, 694, 760, 860, 1100
```

Positive bulk extinction was interpolated in log space. Single-scattering albedo (SSA) was interpolated directly and bounded to [0, 1]. Scattering was reconstructed as extinction × SSA.

## 6. Four AHN minerals

### 6.1 Source data

Chapter 3 of Ahn’s 1990 doctoral thesis supplied the following data.

| Source | Use |
|---|---|
| Figure 3-2 | Relative particle size distribution |
| Table 3.1 | m, minimum diameter and maximum diameter |
| Figure 3-7a | Imaginary part of the relative refractive index |
| Figure 3-7b | Real part of the relative refractive index |
| Figures 3-3 to 3-6 | Validation data for Qa, Qb, Qbb and bb/b |

The thesis defines the size parameter using vacuum wavelength and a seawater refractive index of 1.34. The particle refractive index is relative to seawater.

### 6.2 Size distribution

The digitized curves from Figure 3-2 were interpreted as relative number distributions. For the central calculation, the tail was set to zero beyond the last point distinguishable from the horizontal axis. A Junge continuation was retained only for sensitivity calculations.

### 6.3 Refractive indices

- 400–750 nm uses re-digitized source data.
- 330–399 nm extends the 400–420 nm trend by linear extrapolation.
- 751–1100 nm uses linear extrapolation at the long-wavelength end.
- A 50 nm low-pass filter was applied separately to the real and imaginary parts.
- The imaginary part for calcareous sand converges at 1100 nm to the mean for the other three minerals.

### 6.4 Mie calculation

The model uses homogeneous equivalent spheres in seawater with refractive index 1.34, vacuum wavelengths and size integration on a logarithmic diameter grid. All FR631 angles were calculated directly. This procedure reconstructs the tables from Ahn’s data. Byte-for-byte agreement with the historical front end has not been established.

## 7. Detritus

`Detritus_Stramski2001.mie` follows the retained OCRT recipe based on the detailed-composition IOP framework of Stramski, Bricaud and Morel (2001).

- The particles are homogeneous spheres with dN/dD ∝ D⁻⁴ and diameters from 0.05 to 500 μm.
- The real relative refractive index is 1.04. The wavelength-dependent imaginary index comes from the retained recipe.
- The seawater host refractive index is 1.334.
- Direct phase calculations used 22 wavelengths in nm: 330, 340, 350, 380, 400, 412, 443, 490, 510, 550, 620, 660, 680, 709, 745, 765, 780, 850, 865, 940, 1030 and 1100.

## 8. EAP phytoplankton

The release regenerated all 17 species for advanced selection and possible future activation. EAP was disabled in the production default and was not automatically coupled to default chlorophyll scattering.

- The original complex refractive indices from 350 to 850 nm were preserved exactly.
- The extension covers 330–349 nm and 851–1100 nm. At each edge it uses the nearest 50 nm for least-squares extrapolation, linear for the real part n and log-linear for the imaginary part k.
- Phase matrices were calculated directly on FR631 at 16 source wavelengths, then populated at 1 nm spacing as in Section 4.2.

## 9. PLOPS phytoplankton absorption

The PLOPS data of Lomas et al. (2024) include hyperspectral UV–visible particle absorption, backscattering, volume scattering functions, size distributions and pigments for more than 50 cultured strains. The default OCRT chlorophyll-specific phytoplankton absorption (a*ph) uses a representative diatom spectrum.

- 330–750 nm uses the representative spectrum derived from the source data.
- From 750 to 800 nm, absorption tapers linearly to zero.
- From 800 to 1100 nm, it is exactly zero.
- The spectrum gives specific absorption for a chlorophyll-a concentration of 1 mg m⁻³.

## 10. AHN scalar specific absorption and scattering

The existing 350–400 nm values for the four minerals had already been extrapolated. A linear regression fitted to the measured 400–420 nm range was used to extend a* and b* to 330–399 nm. The existing canonical values at 400 nm and longer were preserved.

## 11. Absorbing gases

Six cross-section LUTs cover 330–1100 nm at 1 nm spacing for 40 levels of the AFGL US Standard atmosphere. Units are cm² molecule⁻¹.

- H₂O, O₂, CO₂ and CH₄ use clean HITRAN transition downloads and HAPI-based line calculations.
- O₃ uses the Serdyuchenko–Gorshelev data covering 213–1100 nm and 193–293 K.
- NO₂ uses the UV spectral shape from Vandaele at 220 and 294 K, matched to the canonical 350 nm value at each level.
- The existing canonical values from 350 to 1100 nm were preserved.
- The tables exclude O₂–O₂ (O₄) collision-induced absorption (CIA).

## 12. Temperature coefficient for pure seawater absorption

```text
aw(λ,T) = aw(λ,20°C) + ψT(λ)(T-20°C)
```

ψT is exactly zero from 330 to 440 nm. Values for 441–1100 nm come from the Röttgers/WOPP source family. The 2 nm source nodes are preserved, with PCHIP at intervening odd wavelengths. The 20°C baseline is unchanged.

## 13. Audit of the release

| Check | Reported result |
|---|---:|
| Canonical Mie tables | 198/198 passed |
| Total uncompressed size | 4,941,848,335 bytes |
| Maximum phase normalization error | 1.0952 × 10⁻⁹ |
| Maximum difference between phase-derived g and bulk g | 5.8675 × 10⁻¹⁰ |
| P12 bound violations | 0 |
| P33 bound violations | 0 |
| Maximum SSA identity error | 5.0233 × 10⁻⁹ |
| Full C release build | Passed, 0 warnings |
| C reader, six representative families | Passed |
| Python reader, six representative families | Passed |

## 14. Known limits

- The AHN tables are a forward reconstruction informed by the original sources.
- The EAP data are complete. EAP is disabled by default.
- Phase matrices between the directly evaluated wavelength nodes use spectral interpolation.
- This elastic release excludes O₄ CIA and Raman scattering.
- Three legacy aliases were not regenerated.

## 15. References

1. Ahn, Y.-H. (1990). *Propriétés optiques des particules biologiques et minérales présentes dans l'océan; application: inversion de la réflectance*. Thèse de doctorat, Université Paris VI.
2. Lomas, M. W., Neeley, A. R., Vandermeulen, R., Mannino, A., Thomas, C., Novak, M. G., & Freeman, S. A. (2024). Phytoplankton optical fingerprint libraries for development of phytoplankton ocean color satellite products. *Scientific Data*, 11, 168. doi:10.1038/s41597-024-03001-z.
3. Ahmad, Z., Franz, B. A., McClain, C. R., Kwiatkowska, E. J., Werdell, J., Shettle, E. P., & Holben, B. N. (2010). New aerosol models for the retrieval of aerosol optical thickness and normalized water-leaving radiances from the SeaWiFS and MODIS sensors over coastal regions and open oceans. *Applied Optics*, 49, 5545–5560. doi:10.1364/AO.49.005545.
4. Hess, M., Koepke, P., & Schult, I. (1998). Optical properties of aerosols and clouds: The software package OPAC. *Bulletin of the American Meteorological Society*, 79, 831–844. doi:10.1175/1520-0477(1998)079<0831:OPOAAC>2.0.CO;2.
5. Stramski, D., Bricaud, A., & Morel, A. (2001). Modeling the inherent optical properties of the ocean based on the detailed composition of the planktonic community. *Applied Optics*, 40, 2929–2945. doi:10.1364/AO.40.002929.
6. Röttgers, R., McKee, D., & Utschig, C. (2014). Temperature and salinity correction coefficients for light absorption by water in the visible to infrared spectral region. *Optics Express*, 22, 25093–25108. doi:10.1364/OE.22.025093.
7. Sullivan, J. M., Twardowski, M. S., Zaneveld, J. R. V., Moore, C. M., Barnard, A. H., Donaghay, P. L., & Rhoades, B. (2006). Hyperspectral temperature and salt dependencies of absorption by water and heavy water in the 400–750 nm spectral range. *Applied Optics*, 45, 5294–5309. doi:10.1364/AO.45.005294.
8. Kochanov, R. V., Gordon, I. E., Rothman, L. S., Wcisło, P., Hill, C., & Wilzewski, J. S. (2016). HITRAN Application Programming Interface (HAPI). *Journal of Quantitative Spectroscopy and Radiative Transfer*, 177, 15–30. doi:10.1016/j.jqsrt.2016.03.005.
9. Gorshelev, V., Serdyuchenko, A., Weber, M., Chehade, W., & Burrows, J. P. (2014). High spectral resolution ozone absorption cross-sections – Part 1. *Atmospheric Measurement Techniques*, 7, 609–624. doi:10.5194/amt-7-609-2014.
10. Serdyuchenko, A., Gorshelev, V., Weber, M., Chehade, W., & Burrows, J. P. (2014). High spectral resolution ozone absorption cross-sections – Part 2. *Atmospheric Measurement Techniques*, 7, 625–636. doi:10.5194/amt-7-625-2014.
11. Vandaele, A. C., et al. (1998). Measurements of the NO2 absorption cross-section from 42,000 to 10,000 cm⁻¹ (238–1000 nm) at 220 K and 294 K. *JQSRT*, 59, 171–184. doi:10.1016/S0022-4073(97)00168-4.
12. Bohren, C. F., & Huffman, D. R. (1983). *Absorption and Scattering of Light by Small Particles*. Wiley.
13. van de Hulst, H. C. (1957). *Light Scattering by Small Particles*. Wiley.
14. Fritsch, F. N., & Carlson, R. E. (1980). Monotone piecewise cubic interpolation. *SIAM Journal on Numerical Analysis*, 17, 238–246.

## 16. Interpreting raw FR631 and truncation (2026-08-21)

FR631 resolves both 0° and 0.005° explicitly. In the tested underwater Mie cases, capping the local 0–0.005° interval gave the same results as raw FR631 to machine precision. OSOAA-style broad truncation affects the wider forward lobe. Under some conditions it transferred a large fraction of particle scattering into the transformed term and changed directional `Rrs/rrs` by several percent.

Broad truncation is off by default on FR631 because the raw phase matrix is the canonical representation for the original radiative transfer equation. Raw/raw and matched broad/broad comparisons are distinct validation modes. Mark a mixed raw/broad comparison as `REFERENCE_MISMATCH`.

Identify the exact legacy 361-point grid at 0.5° spacing and prioritize its replacement with FR631. For other custom grids, check forward-angle resolution and convergence of the radiative transfer calculation before assigning validation status.

## 17. Figure and CSV provenance

Each quantitative figure in this note and subsequent validation documents must map to an authoritative source CSV in the package. Each campaign includes `PLOT_DATA_MAP.csv`, the reproduction script, campaign metadata and a SHA-256 manifest.

When the input data or processing change, regenerate and replace the source CSV, derived metrics and all associated figures in the same revision. A CSV-only or figure-only update leaves the validation record incomplete.

The release package uses the following artifact directory and audit command.

```text
05_VALIDATION/artifacts/<campaign_id>/
python 05_VALIDATION/tools/audit_validation_artifacts.py
```

The original package identified the policy as `01_OCRT_C/docs/OCRT_MIE_GRID_TRUNCATION_AND_VALIDATION_ARTIFACT_POLICY_2026-08-21.md`. [Truncation and validation artifact policy](OCRT_MIE_GRID_TRUNCATION_AND_VALIDATION_ARTIFACT_POLICY_2026-08-21.md)
