# Extraterrestrial solar spectral irradiance F₀

The standalone OCRT inelastic module uses this reference solar spectrum to specify the incident excitation light at the top of the atmosphere. The first column gives the integer band-center wavelength in nm. The second gives F₀ averaged over a 1 nm band, in W m⁻² nm⁻¹. The columns are tab-separated and lines beginning with `#` are comments. [OCRT 1 nm F₀ table](f0_tsis_1nm.txt)

## Source spectrum and band averaging

The NASA Ocean Biology Processing Group distributes the TSIS-1 Hybrid Solar Reference Spectrum (HSRS) at 0.1 nm intervals. The source table contains 25,280 values from 202.0 to 2729.9 nm. Multiply its irradiance in mW cm⁻² µm⁻¹ by 0.01 to obtain W m⁻² nm⁻¹. [Archived source table](source/f0_tsis_hires.txt) · [NASA source table](https://oceandata.sci.gsfc.nasa.gov/rsr_tables/images/rsr/sources/hires/f0_tsis.txt) · [Coddington et al., 2021](https://doi.org/10.1029/2020GL091709)

Each integer center wavelength λ has a uniform response over [λ − 0.5, λ + 0.5] nm. Integrate the linearly interpolated source spectrum across that interval and divide by its 1 nm width. Under this trapezoidal rule the two endpoints each have weight 0.05 and each of the nine interior samples has weight 0.10. For example, the 291 nm row is the mean over 290.5–291.5 nm.

Both band edges lie within the source table for 2,527 integer centers from 203 through 2729 nm. The table covers the entire OCRT range of 250–1100 nm, including all 39 bands at 291–329 nm needed for Raman excitation. When comparing with NASA's separately distributed 1 nm table, state the band centers and averaging method used here. [NASA spectral data catalogue](https://oceandata.sci.gsfc.nasa.gov/rsr_tables/)

## Verification of integrated irradiance

The verification reads back the saved table, multiplies each F₀ by its 1 nm bandwidth and sums the bands. In decimal arithmetic the sum equals the direct integral of the source table over the same outer edges.

| Center wavelengths (nm) | Integration interval (nm) | Bands | Integrated irradiance from both tables (W m⁻²) |
|---|---|---:|---:|
| 203–2729 | 202.5–2729.5 | 2,527 | 1325.7200529535 |
| 250–1100 | 249.5–1100.5 | 851 | 1015.165471575 |
| 291–329 | 290.5–329.5 | 39 | 25.38586170 |
| 330–1100 | 329.5–1100.5 | 771 | 982.11439130 |

All 2,527 values are positive. Reintegrating at the original wavelength coordinates in double precision gave a maximum absolute difference of at most 3.85 × 10⁻¹⁴ W m⁻² nm⁻¹ across individual rows. F₀ is 0.60879225 at 291 nm, 0.97125710 at 329 nm and 1.89881800 W m⁻² nm⁻¹ at 550 nm.

| File | SHA-256 |
|---|---|
| NASA source table | `28bb4e0e523cba868aae96c4ba11c50befa300b46308ae4bf547f364ccda8269` |
| OCRT 1 nm F₀ table | `f676dd77a92012a2ca613c161b5eaeb9691645403d327625fa01aa38a153fcfc` |

[Korean translation](README_KO.md)
