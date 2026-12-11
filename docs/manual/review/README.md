# Worked example review

Review date: 2026-09-12

The manual retains **10 of the original 40 recipes** for first-time users. Together they cover atmospheric and ocean calculations, relative azimuth and polarization signs, the aerosol reference wavelength, water constituents and bulk inherent optical properties, lookup tables, batch output and numerical convergence. The other 30 recipes are archived for individual review, starting with variants of the core examples and diagnostics that require additional interpretation.

The core set is **R01, R02, R07, R21, R26, R28, R36, R38, R39 and R40**. Running all ten makes **13 calls to the C executable**. R39 makes three calls, R40 makes two, and the other eight make one each. The batch call in R39 contains two wavelength states.

Restoring a deferred recipe to the default run list or manual requires an individual assessment of its use, overlap and interpretation. The original R01–R40 identifiers are preserved for cross-references to earlier documentation, output files and verification records. The gaps in the current manual are intentional.

## Purpose and status of the 40 recipes

The table uses the comparison cases in the archived catalogue. When a deferred recipe uses another deferred recipe as its reference, review them together. I, Q and U are Stokes components. AOD is aerosol optical depth, IOP means inherent optical property, and TOA means top of atmosphere. SZA, VZA and RAA denote solar zenith, viewing zenith and relative azimuth angles.

| ID | Calculation or comparison | Status | Interpretation and limits |
| --- | --- | --- | --- |
| R01 | Calculate reference TOA I/Q/U for molecular scattering at 555 nm over a black lower boundary with zero gas absorption and no aerosols. | Retained | This is the simplest atmospheric reference. Q and U can legitimately be negative. |
| R02 | Change the RAA in R01 from 90° to 270° and check I/Q symmetry and U sign reversal in the mirror direction. | Retained | Tests OCRT's 0–360° RAA convention and polarization signs. |
| R03 | Test whether U approaches zero in the 0° relative-azimuth principal plane over a black boundary. | Deferred | Geometry variant of R01/R02. Review with R04. I and Q can differ between the two principal planes. |
| R04 | Calculate I/Q/U in the 180° relative-azimuth principal plane using the settings from R03. | Deferred | Paired with R03. The black boundary suppresses surface glint even in the glint direction. |
| R05 | Set VZA to 0° in R01 to check azimuth and the polarization reference axis at nadir. | Deferred | Overlaps the nadir rows of R38. Changing the azimuth label at nadir still describes the same viewing ray. |
| R06 | Change only VZA in R01 from 30° to 60° to compare scattering and attenuation along a longer viewing path. | Deferred | Basic geometry variant. A simple airmass multiplier is insufficient to convert the results. |
| R07 | Calculate a Rayleigh reference over a rough Fresnel surface with black water, 5 m/s wind and direct sunglint separated. | Retained | Atmosphere–surface reference for the R38 LUT. The case excludes underwater radiative transfer and water-leaving light. |
| R08 | Set wind in R07 to 0 m/s and evaluate the flat-surface limit away from the specular direction. | Deferred | Boundary variant of R07. Zero wind selects the flat-surface calculation directly. |
| R09 | Increase wind in R07 from 5 to 10 m/s to compare the effect of the surface slope distribution. | Deferred | Wind sensitivity extension of R07. Directional reflectance can increase or decrease. |
| R10 | Include direct sunglint in TOA reflectance over a rough surface at SZA = VZA = 40° and RAA = 180°. | Deferred | Review with R11. Subtract their total outputs to isolate the direct term. |
| R11 | Repeat R10 with direct sunglint separated to measure the directly reflected, single-bounce contribution. | Deferred | Paired with R10. Other atmosphere–surface interactions persist after separation. |
| R12 | Reduce pressure in R07 from 1013.25 to 900 hPa and compare molecular optical depth and TOA reflectance. | Deferred | Candidate pressure axis for the Rayleigh LUT. `tau_R` scales with pressure, while total reflectance need not scale exactly in proportion. |
| R13 | Change only the wavelength in R07 from 555 to 443 nm to compare molecular scattering. | Deferred | Wavelength extension and original aerosol-free reference for R21. The output is monochromatic. |
| R14 | Run the plane-parallel calculation at SZA 75° and VZA 70° with spherical correction off. | Deferred | Baseline for R15. R07 uses different geometry and cannot isolate the IPSS effect. |
| R15 | Enable `--pssa` for the R14 scene and compare the IPSS correction. | Deferred | Paired with R14 and overlaps other IPSS examples. Coupled `surface ocean` does not support IPSS. |
| R16 | Remove all six zero gas-column overrides in R07 and calculate absorption at 555 nm using the default `usstd76` columns. | Deferred | Save each gas column with the log. Older batch implementations may initialize the gases differently. |
| R17 | Add 300 DU of ozone to R07, keeping the other five gas columns at zero, to isolate ozone absorption. | Deferred | Single-gas extension of R16. Ozone uses DU and other gases have their own column units. |
| R18 | Compare water-vapour columns of 0 and 3 g/cm² at 940 nm with the other gases disabled. | Deferred | Two calls. The input is mass per unit area. The monochromatic calculation does not establish a validated band integral. |
| R19 | At 760 nm, compare O₂ columns of 0 and 4.4 × 10²⁴ molecules/cm² to diagnose strong absorption. | Deferred | **Strong sensitivity to vertical layer count.** The 40-, 400- and 4000-layer results differ substantially even with `conv=1`. Validate vertical resolution independently before using this case as a production gas-correction reference. |
| R20 | Compare the `usstd76` and `tropical` gas profiles at 760 nm with their native integrated columns. | Deferred | Both profile shape and total column change. Check vertical resolution as in R19. To isolate shape, prescribe the same six gas columns in both runs. |
| R21 | Use M80C aerosol and AOD555 = 0.1 at 443 nm to compare AOD at the reference and calculation wavelengths. | Retained | Requires `M80C.mie`. AOD conversion uses the extinction-coefficient ratio. The difference from the aerosol-free run also includes interactions and numerical defaults specific to each calculation path. |
| R22 | Change the R21 input from AOD555 = 0.1 to AOD865 = 0.1 to test the reference wavelength choice. | Deferred | Extends R21. The same numerical AOD at different reference wavelengths can represent different aerosol amounts. |
| R23 | Change R21 from M80C to C50 at fixed AOD555 = 0.1 and compare the 443 nm outputs. | Deferred | Requires both aerosol files. The phase function, single-scattering albedo and spectral extinction can all change. |
| R24 | Compare M80C at AOD555 = 0.1 and 0.2 with the same maximum of 40 successive scattering orders. | Deferred | Two calls. The 0.2 case failed to converge at the default 20 orders. Set ADVANCED and 40 orders in both runs and check convergence. |
| R25 | Compare aerosol scale heights of 2 and 1 km at high zenith angles with IPSS and AOD555 fixed at 0.1. | Deferred | Two calls isolate sensitivity to the vertical distribution at fixed total AOD. |
| R26 | Couple pure seawater at 20°C and salinity 35 g/kg to a molecular atmosphere and calculate water reflectance, IOPs and TOA components. | Retained | Ocean reference. Internal solar normalization is π. Use normalized outputs to compare with paths containing nonzero constituents, since raw `Lu` has a different normalization. |
| R27 | Set pressure and all gas columns to zero in R26 and omit aerosols to calculate the ocean with zero atmospheric optical depth. | Deferred | Atmosphere-removal test. Zero pressure alone leaves gas absorption active. Sunlight and the air–water interface remain. |
| R28 | Add CDOM absorption of 0.1 m⁻¹ at 440 nm to R26 and compare absorption and water reflectance at 555 nm. | Retained | CDOM adds no particle phase function. The path uses internal solar normalization of 1. Compare normalized quantities such as `Rrs` or reflectance with R26. |
| R29 | Fix CDOM absorption at 0.1 m⁻¹ at 440 nm and compare spectral slopes of 0.014 and 0.020 nm⁻¹ at 555 nm. | Deferred | Two-call extension of R28. Above 440 nm, the steeper slope yields lower CDOM absorption. |
| R30 | With TSM and CDOM at zero, calculate IOPs and water reflectance for Chl = 1 mg/m³ using the OCRT constituent path. | Deferred | **EAP phytoplankton scattering is disabled.** Chlorophyll-linked detritus scattering can remain, limiting interpretation as a complete species-specific phytoplankton simulation. |
| R31 | Use mineral TSM of 0.5 g/m³ and `red_clay` with Chl and CDOM at zero to calculate the optical effect of red clay. | Deferred | Requires the phase table and mass-specific coefficient table. TSM specifies the mass of inorganic particles here. |
| R32 | Keep the mineral concentration from R31, change species to `brown_earth` and compare IOPs and water reflectance. | Deferred | Review with R31. The comparison fixes mineral mass. The species' a, b and bb can change along with the phase function. |
| R33 | Keep Chl = 1 mg/m³ from R30 and add detrital absorption of 0.01 m⁻¹ at 440 nm with a slope of 0.0109 nm⁻¹. | Deferred | The current interface requires positive Chl. Detrital scattering can remain even when detrital absorption is zero. |
| R34 | Reduce water temperature in R26 from 20 to 5°C at fixed salinity and boundary refractive index 1.34 to compare pure-water IOP effects. | Deferred | Temperature sensitivity of R26. The temperature input leaves the explicitly prescribed boundary index fixed. |
| R35 | Use Chl = 1 mg/m³ and TSM = CDOM = 0 in the CCRR constituent conversion and compare IOPs and water reflectance with R30. | Deferred | This path converts the inputs to OCRT IOPs and uses the OCRT solver. The same Chl can yield different IOPs. |
| R36 | Supply total absorption a = 0.1, scattering b = 0.2 and backscattering bb = 0.005 m⁻¹ to calculate the coupled ocean. | Retained | Totals include pure water. Backscattering is part of b and adds no separate extinction. Multiple phase functions can share these a/b/bb values. |
| R37 | Keep a and b from R36 fixed and increase bb from 0.005 to 0.01 m⁻¹ to test the backscattering ratio. | Deferred | Direct-IOP extension of R36. The result applies to the selected default phase construction. Other phase functions with the same bb/b can produce different results. |
| R38 | Under R07 conditions, generate a 12-row, 13-column Rayleigh LUT CSV at VZA 0/30/60° and RAA 0/90/180/270°. | Retained | Small grid for writing and reading a LUT. The four nadir RAA rows share one ray. The grid does not establish operational angular resolution. |
| R39 | Generate angular grids at 555 and 443 nm for CDOM-bearing seawater in separate runs and in one native batch, then compare corresponding outputs. | Retained | Three calls produce four CSV files, each with 12 rows and 60 columns. Explicit refractive index 1.34 and water quadrature 96 in all paths eliminate differences due to automatic settings and defaults. |
| R40 | Increase atmospheric quadrature from 24 to 32 for R07 and water quadrature from 48 to 96 for R26. | Retained | Two calls. Compare each run with its own reference scene. Small changes for one state do not establish accuracy across other scenes. |

## Archived source records

These files preserve the original 40-example catalogue separately from the active run list.

- [Original 40 recipes in English](recipes_2026-09-12/cookbook_40_en.tex)
- [Original 40 recipes in Korean](recipes_2026-09-12/cookbook_40_ko.tex)
- [Commands and inputs for all 40 recipes](recipes_2026-09-12/recipe_catalog_40.json)
- [Run verification record for 2026-09-11](recipes_2026-09-12/verification_40_2026-09-11.json)

The verification record shows that **49 calls to the C executable passed the basic checks** for all 40 recipes. Those checks covered successful execution, finite results, grid structure and convergence flags. Physical validity and production accuracy require further assessment. In particular, R19 and R20 require independent vertical-resolution checks under strong absorption. Any future reinstatement of R30 should document its scattering limitations.

---

## Korean supplement

# 실행 예시 검토 목록

검토 기준일: 2026-09-12

기존 40개 레시피 중 처음 사용하는 사람이 계산 흐름과 결과를 확인하는 데 필요한 **10개를 유지하고, 나머지 30개는 검토 대기로 보류**한다. 선정 기준은 기본 대기·해양 계산, OCRT의 RAA와 편광 부호, 에어로졸 기준 파장, 수질 구성성분과 전체 IOP 입력, LUT·배치 출력, 수치 수렴을 적은 수의 예시로 이어서 익힐 수 있는지이다. 보류 예시는 삭제하지 않고 원본을 보존하며, 기본 예시와 겹치는 변형이나 별도 해석이 필요한 진단 사례부터 검토한다.

현재 기본 목록은 **R01, R02, R07, R21, R26, R28, R36, R38, R39, R40**이다. 모두 실행하면 **10개 레시피, C 실행 파일 13회 호출**이며, R39가 3회, R40이 2회, 나머지 8개가 각각 1회이다. R39의 배치 호출 한 번에는 두 파장 상태가 들어간다.

보류한 30개는 기본 실행 목록이나 매뉴얼에 **자동으로 복원하지 않는다**. 필요성·중복·해석상의 한계를 검토한 뒤 개별적으로 추가한다. R01–R40 번호는 이전 문서, 결과 파일, 검증 기록과의 대응을 유지하기 위해 보존하며, 현재 매뉴얼의 번호 사이에 빈 구간이 있는 것은 의도한 구성이다.

## 40개 레시피의 목적과 상태

표의 비교 대상은 보존된 원본에 따른다. 보류 예시가 다른 보류 예시를 기준으로 삼는 경우에는 함께 검토한다. I/Q/U는 Stokes 성분, AOD는 에어로졸 광학두께, IOP는 고유광학특성을 뜻한다.

| ID | 무엇을 계산·비교하는가 | 현재 상태 | 중복이나 주의점 |
| --- | --- | --- | --- |
| R01 | 555 nm, 검은 하부 경계에서 기체 흡수와 에어로졸이 없는 분자 산란의 TOA I/Q/U 기준값을 계산한다. | 유지 | 가장 단순한 대기 기준이며, 음의 Q/U 자체는 오류가 아니다. |
| R02 | R01의 RAA를 90°에서 270°로 바꾸어 거울 방향에서 I/Q의 대칭성과 U의 부호 반전을 확인한다. | 유지 | OCRT의 0–360° RAA와 편광 부호를 확인하는 핵심 비교이다. |
| R03 | 검은 경계의 RAA 0° 주평면에서 U가 0에 가까운지 계산한다. | 보류 | R01/R02의 기하 변형이며 R04와 함께 검토한다. 두 주평면의 I/Q가 같을 필요는 없다. |
| R04 | R03과 같은 조건에서 RAA 180° 주평면의 I/Q/U를 계산한다. | 보류 | R03과 짝을 이루며, 검은 경계이므로 글린트 방향에 놓여도 수면 글린트가 생기지 않는다. |
| R05 | R01의 VZA를 0°로 바꾸어 천저 관측에서 방위각과 편광 기준축의 처리를 확인한다. | 보류 | R38의 천저 격자 해석과 겹친다. 천저의 서로 다른 RAA 표기는 독립적인 관측 광선이 아니다. |
| R06 | R01의 VZA만 30°에서 60°로 바꾸어 긴 관측 경로의 산란·감쇠 영향을 비교한다. | 보류 | 기본 기하 변형이다. 결과를 단순 공기질량 배율로 환산하지 않는다. |
| R07 | 풍속 5 m/s의 거친 Fresnel 해면과 검은 물에서 직달 선글린트를 분리한 Rayleigh 기준을 계산한다. | 유지 | 대기·해면 및 R38 LUT의 기준이다. 수중 복사전달과 수출광은 포함하지 않는다. |
| R08 | R07의 풍속을 0 m/s로 바꾸어 정반사 방향 밖의 평탄 해면 한계를 계산한다. | 보류 | R07의 경계 변형이다. 풍속 0은 작은 유한 거칠기의 대용값이 아니라 평탄면 경로를 선택한다. |
| R09 | R07의 풍속을 5에서 10 m/s로 높여 해면 경사 분포 변화의 영향을 비교한다. | 보류 | R07의 풍속 민감도 확장이다. 특정 방향 반사도가 반드시 증가하거나 감소하지는 않는다. |
| R10 | SZA=VZA=40°, RAA 180°의 거친 해면에서 직달 선글린트를 포함한 TOA 반사도를 계산한다. | 보류 | R11과 함께 유지 여부를 검토한다. 두 예시의 총출력 차이로 직달 항을 비교한다. |
| R11 | R10에 직달 선글린트 분리 옵션만 추가하여 직접 한 번 반사된 성분의 영향을 비교한다. | 보류 | R10과 한 쌍이다. 분리 후에도 다른 대기–해면 상호작용은 남는다. |
| R12 | R07의 기압을 1013.25에서 900 hPa로 낮춰 분자 광학두께와 TOA 반사도 변화를 계산한다. | 보류 | Rayleigh LUT의 기압 축 확장 후보이다. `tau_R`의 기압 비례가 전체 반사도의 정확한 비례를 뜻하지는 않는다. |
| R13 | R07의 파장만 555에서 443 nm로 바꾸어 분자 산란의 파장 의존성을 비교한다. | 보류 | 파장 축 확장이며 원본 R21의 무에어로졸 비교 기준이다. 단색 계산을 센서 밴드 평균으로 해석하지 않는다. |
| R14 | SZA 75°, VZA 70°에서 구면 보정 없는 평행평면 계산을 수행한다. | 보류 | R15의 기준 계산이다. 기하가 다른 R07과의 차이를 IPSS 효과로 해석하지 않는다. |
| R15 | R14와 같은 장면에 `--pssa`를 켜서 IPSS 보정의 영향을 비교한다. | 보류 | R14와 짝을 이루며 다른 IPSS 실행 예시와도 겹친다. 결합 `surface ocean`과 IPSS 조합은 지원하지 않는다. |
| R16 | R07의 기체 0 지정을 제거하고 `usstd76`의 기본 여섯 기체 총량으로 555 nm 흡수를 계산한다. | 보류 | 기본 기체 입력 시연이다. 기체별 총량을 로그와 함께 보관하며, 예전 배치 경로에 같은 기체 초기화를 가정하지 않는다. |
| R17 | R07에 오존 300 DU만 넣고 다른 다섯 기체는 0으로 두어 오존 흡수를 비교한다. | 보류 | R16의 기체별 분리 실험이다. 오존의 DU와 다른 기체의 총량 단위를 구분한다. |
| R18 | 940 nm에서 다른 기체를 끄고 수증기 총량 0과 3 g/cm²의 두 계산을 비교한다. | 보류 | 2회 호출이다. 입력은 상대습도가 아닌 질량 면적밀도이며, 단색 결과를 검증된 밴드 적분으로 대체하지 않는다. |
| R19 | 760 nm에서 O₂ 총량 0과 4.4×10²⁴ molecules/cm²를 비교하여 강한 흡수 조건의 구현을 진단한다. | 보류 | **강한 수직 층 수 민감도**가 확인되었다. 40·400·4000층에서 `conv=1`이어도 결과가 크게 달라 생산용 기체 보정 기준으로 채택하기 전에 추가 검증이 필요하다. |
| R20 | 760 nm에서 총량을 재지정하지 않은 `usstd76`와 `tropical` 기체 프로파일을 비교한다. | 보류 | 모양과 적분 총량이 함께 변한다. R19와 같은 강한 흡수의 층 수 검증이 필요하며, 모양만 비교하려면 여섯 총량을 같게 고정한다. |
| R21 | 443 nm에서 M80C 에어로졸과 AOD555=0.1을 사용하여 기준 파장 AOD와 계산 파장 AOD를 확인한다. | 유지 | `M80C.mie` 자료가 필요하다. AOD는 소광계수 비로 변환되며, 무에어로졸 계산과의 차이에는 상호작용과 경로별 수치 기본값 차이도 포함된다. |
| R22 | R21의 AOD 입력을 AOD555=0.1에서 AOD865=0.1로 바꾸어 기준 파장 지정의 효과를 비교한다. | 보류 | R21 설명의 확장이다. 두 입력의 숫자가 같아도 같은 에어로졸 양을 뜻하지 않는다. |
| R23 | AOD555=0.1을 유지하며 R21의 에어로졸 자료를 M80C에서 C50으로 바꾸어 443 nm 결과를 비교한다. | 보류 | 위상함수뿐 아니라 단일산란알베도와 분광 소광도 바뀔 수 있다. 두 자료 파일이 필요하다. |
| R24 | M80C의 AOD555=0.1과 0.2를 같은 SOS 최대 40차 설정으로 각각 계산하여 광학두께 증가를 비교한다. | 보류 | 2회 호출이다. 기본 20차에서 0.2 사례가 미수렴했으므로 두 계산 모두 ADVANCED와 40차를 명시하고 실제 수렴을 확인한다. |
| R25 | 큰 천정각의 IPSS 계산에서 AOD555=0.1을 유지하며 에어로졸 척도 높이 2 km와 1 km를 비교한다. | 보류 | 2회 호출의 수직 분포 민감도 실험이다. 전체 AOD를 바꾸는 실험과 구분한다. |
| R26 | 수온 20°C, 염분 35 g/kg인 순수 해수와 분자 대기를 결합하여 물 반사도·IOP·TOA 성분을 계산한다. | 유지 | 해양 기준이다. 내부 태양광 정규화가 π이므로 비영 구성성분 경로와 원시 `Lu`를 직접 비교하지 않는다. |
| R27 | R26에서 기압·기체 총량을 모두 0으로 두고 에어로졸도 제외하여 대기 광학두께 없는 해양 계산을 수행한다. | 보류 | R26의 대기 제거 실험이다. 기압 0만으로 기체 흡수가 꺼지지 않으며 태양광과 공기–물 경계는 남는다. |
| R28 | R26에 CDOM의 440 nm 흡수계수 0.1 m⁻¹을 추가하여 555 nm 흡수와 물 반사도를 비교한다. | 유지 | CDOM은 입자 위상을 추가하지 않는다. 내부 태양광 정규화가 1인 경로이므로 R26과 `Rrs`·반사도 같은 정규화 비율로 비교한다. |
| R29 | 440 nm CDOM 흡수계수 0.1 m⁻¹을 고정하고 분광 기울기 0.014와 0.020 nm⁻¹의 555 nm 결과를 비교한다. | 보류 | 2회 호출의 R28 확장이다. 440 nm보다 긴 파장에서는 기울기가 클수록 CDOM 흡수가 작아진다. |
| R30 | TSM과 CDOM을 0으로 두고 Chl=1 mg/m³에서 현재 OCRT 구성성분 경로의 IOP와 물 반사도를 계산한다. | 보류 | **현재 EAP 식물플랑크톤 산란은 비활성화**되어 있다. Chl과 연결된 쇄설물 산란은 남을 수 있어 완전한 종별 식물플랑크톤 모의로 해석하지 않는다. |
| R31 | Chl·CDOM 없이 무기 TSM 0.5 g/m³와 `red_clay`를 넣어 적색 점토의 해양 광학 효과를 계산한다. | 보류 | 해당 위상표와 질량당 계수표가 필요하다. TSM 입력은 무기입자 질량이며 모든 부유물의 합으로 읽지 않는다. |
| R32 | R31의 무기입자 농도를 유지하고 종을 `brown_earth`로 바꾸어 IOP와 물 반사도를 비교한다. | 보류 | R31과 함께 검토한다. 일정 질량의 종 비교이며 a/b/bb를 고정한 위상함수만의 비교가 아니다. |
| R33 | R30의 Chl=1 mg/m³를 유지하며 쇄설물의 440 nm 흡수계수 0.01 m⁻¹과 기울기 0.0109 nm⁻¹을 추가한다. | 보류 | 양의 Chl이 필요한 현재 인터페이스의 확장이다. 쇄설물 흡수 0이 쇄설물 산란 0을 뜻하지 않는다. |
| R34 | R26의 염분과 경계 굴절률 1.34를 고정하고 수온을 20에서 5°C로 바꾸어 순수 해수 IOP의 영향을 비교한다. | 보류 | R26의 수온 민감도 실험이다. 수온 입력이 명시한 경계 굴절률을 자동으로 바꾸지는 않는다. |
| R35 | Chl=1 mg/m³, TSM=CDOM=0을 CCRR 구성성분 변환 경로에 넣어 R30과 IOP·물 반사도를 비교한다. | 보류 | 입력을 OCRT IOP로 변환하는 경로이며 별도 CCRR 복사전달 솔버가 아니다. 같은 Chl이 같은 IOP를 보장하지 않는다. |
| R36 | 전체 흡수 a=0.1, 산란 b=0.2, 후방산란 bb=0.005 m⁻¹을 직접 입력하여 결합 해양 결과를 계산한다. | 유지 | 순수 해수를 포함한 총량이다. bb는 b의 일부이며 추가 소광이 아니다. a/b/bb만으로 모든 위상함수가 유일하게 정해지지는 않는다. |
| R37 | R36의 a와 b를 고정하고 bb를 0.005에서 0.01 m⁻¹로 늘려 후방산란 비율 변화의 영향을 비교한다. | 보류 | R36의 직접 IOP 확장이다. 선택한 기본 위상 구성의 결과이며 같은 bb/b를 가진 임의 위상함수 전체로 일반화하지 않는다. |
| R38 | R07 조건에서 VZA 0/30/60°와 RAA 0/90/180/270°의 12행 13열 Rayleigh LUT CSV를 생성한다. | 유지 | LUT 생성·읽기 흐름을 확인하는 작은 격자이다. 천저의 네 RAA 행을 독립 관측으로 세거나 생산용 해상도 권고로 쓰지 않는다. |
| R39 | CDOM 해수의 555·443 nm 각도 격자를 두 번의 개별 계산과 한 번의 네이티브 배치로 생성해 대응 결과를 비교한다. | 유지 | 3회 호출로 각각 12행 60열인 CSV 4개를 만든다. 모든 경로에 굴절률 1.34와 수중 구적 96을 명시하여 자동 선택·기본값 차이를 제거한다. |
| R40 | R07의 대기 구적을 24→32로, R26의 수중 구적을 48→96으로 각각 늘려 기준 계산과의 차이를 확인한다. | 유지 | 2회 호출이다. 각 결과는 자기 기준과 비교하며, 두 장면을 서로 비교하지 않는다. 한 상태의 작은 차이가 보편적 정확도를 보증하지 않는다. |

## 보존한 원본

다음 파일은 40개를 포함했던 상태의 기록이다. 현재 기본 실행 목록과 구분하여 보관한다.

- [한국어 40개 레시피 원문](recipes_2026-09-12/cookbook_40_ko.tex)
- [영어 40개 레시피 원문](recipes_2026-09-12/cookbook_40_en.tex)
- [40개 레시피의 명령·입력 목록](recipes_2026-09-12/recipe_catalog_40.json)
- [2026-09-11 실행 검증 기록](recipes_2026-09-12/verification_40_2026-09-11.json)

원본 검증 기록은 40개 레시피의 **49회 C 호출이 기본 검사를 통과했다**는 실행 기록이다. 실행 성공, 유한수, 격자 구조와 수렴 플래그 등의 확인을 뜻하며 모든 사례의 물리적 타당성이나 생산 정확도를 검증했다는 뜻은 아니다. 특히 R19·R20의 강한 흡수 조건은 독립적인 수직 해상도 검증이 필요하고, R30의 산란 구현 한계는 예시를 다시 추가할 때도 함께 명시해야 한다.
