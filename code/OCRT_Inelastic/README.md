# Inelastic volume sources in seawater

This standalone module calculates directional I, Q and U volume sources from one inelastic event: chlorophyll fluorescence, CDOM fluorescence or water Raman scattering. Supply the elastic underwater light field and the absorption of each component. Source units are W m⁻³ sr⁻¹ nm⁻¹. Propagation from these sources to radiances below and above the surface, and to Rrs, belongs to the coupled solver. [Coupled solver build and run guide](../../docs/technical/OCRT_INELASTIC_INSTALL.md)

## Build and run

Use Python 3.10 or later and NumPy. Validation also uses SciPy. Run the following from `code/OCRT_Inelastic`. A source checkout must build the native library first.

```sh
python build_native.py
python example.py
python -m unittest discover -s tests -v
python validate.py
```

The build uses C11 with x64 MSVC on Windows, or a C11 compiler on POSIX. It builds the standalone library in `lib/` and links and runs a separate C client that checks all three sources. Windows builds write the DLL and its import library there. C clients include `native/ocrt_inelastic.h` for spectral weights, phase-matrix rotations, directional projection, spectral integration and separation of absorption from extinction. `tests/native_source.c` demonstrates one depth and one emission wavelength. C and Python share the FP64 spectral and rotation coefficients. The CUDA path uses the same coefficients and carries out directional projection and spectral summation on the GPU.

`example.py` uses **synthetic light fields in absolute units** for the direct beam, diffuse boundary field and scattered underwater field. It prints component results for three depths and seven emission wavelengths. `validate.py` calculates all 771 outputs from 330 to 1100 nm. For a CUDA comparison, use a compatible CuPy installation and an NVIDIA GPU. Save a fresh report with `--output report.json`.

```sh
python validate.py --cuda
```

## From inputs to outputs

1. Build the spectral plan with `plan = make_plan(output_nm, Options(chl="morrison", cdom="hawes", raman="water"))`. All three components are off by default. The default step is 1 nm. `plan.excitation_nm` is the union of the excitation wavelengths. If elastic results are also needed at the requested emission wavelengths, solve once per wavelength in `plan.elastic_solve_nm`. The plan removes duplicates across components and between excitation and output. Sparse output selections are supported. Repeated outputs are returned once, in first-requested order.
2. Supply the common physical depth grid, excitation wavelengths, SI units, normalization and Stokes convention in `ElasticField`. Its spectral axis must cover the full excitation plan. If wavelengths are missing, the error reports their count and the first and last missing values. Absorptions in m⁻¹ already include concentration. For fluorescence, the source calculation reads `a_phyto` only over 370–690 nm and `a_cdom` only over 330–490 nm. Entries outside the respective integration bands may be NaN on the field grid. An independent elastic solve at those wavelengths still requires the physical absorption of the selected material.
3. Call `result = compute_sources(plan, depth_m, outgoing, field)`. The axes of `result.chl`, `result.cdom`, `result.raman` and `result.total` are **depth × emission wavelength × viewing direction × (I,Q,U)**. The total sums all three generated sources. Emission wavelengths retain their input order.
4. In `result.diagnostics`, inspect the full-solid-angle integral of incident light for each component, PAR and yield, fluorescence photon and energy budgets for absorption and emission, the available Raman excitation intervals and omitted kernel mass, and the classification of water losses.

Depth increases downwards from 0 m at the water surface. Fields and absorptions are linearly interpolated to common physical depths. Insufficient depth or spectral coverage raises an error. For fluorescence alone, supply the all-direction scalar irradiance `scalar_irradiance[z,x]` directly if desired. Supplying both scalar irradiance and directional fields duplicates the same input.

For directional calculations, `scattered_diffuse` and `boundary_diffuse` each have shape `[z,x,direction,3]` and units W m⁻² sr⁻¹ nm⁻¹. Full-sphere quadrature weights sum to 4π sr. The direct beam is supplied separately as `beam_stokes[z,x,3]` with its direction of propagation and a strength in W m⁻² nm⁻¹ per area normal to the beam. Keep scattered light and the unscattered boundary field disjoint. The scalar irradiance is the solid-angle integral of directional I plus the direct-beam strength. No additional solar irradiance, π or cosθ factor is required. A wavelength-dependent beam direction can be supplied as `[x,2]`.

Directions are propagation directions `(μ,φ)`. The cosine μ is measured from the upward axis, φ is in radians, and the reference vector is (−sinφ, cosφ, 0). At exact vertical, φ defines the Q/U reference. Pass φ=0 for a legacy routine with +y as its vertical reference axis. Incident and outgoing angular grids are independent. Within one call the outputs share viewing directions. To evaluate physical directions that vary with emission wavelength, pass the corresponding directions in calls for those wavelengths.

## Component physics and spectral limits

| Component | Excitation and yield | Emission and polarization |
|---|---|---|
| Chlorophyll a | Constant, Morrison and prescribed depth-dependent yields all request the 370–700 nm elastic field. Integrate fluorescence absorption over 370–690 nm and Morrison PAR over 400–700 nm. The default constant yield is 0.02. | Photon probability density centered on 685 nm, standard deviation 10.6 nm. Isotropic emission with initial Q=U=0. |
| CDOM | Mix Hawes FA7 and HA6 effective yields in proportions 0.9 and 0.1. Interpolate linearly within the A0 table over 330–490 nm. | Evaluate absolute photon efficiency for emission over 330–1100 nm. Isotropic emission with initial Q=U=0. |
| Water Raman | Directional excitation I, Q and U. Photon removal coefficient 2.9075314265 × 10⁻⁴ (488/λex)^5.3 m⁻¹, with λex in nm. | Four vibrational Stokes-shift lines, depolarization ratio 0.17, independent P22 and rotations between the incident and outgoing meridian planes and the scattering plane. |

For chlorophyll and CDOM, the energy source is `∫ a E0 η (λex/λem) dλex / (4π)`. For chlorophyll, η is the yield times the emission probability density. Morrison yield uses scalar PAR over 400–700 nm. To prescribe a yield profile, supply a `depth_m,yield` CSV. Fluorescence excitation and emission bands may overlap. CDOM excludes the part of the original excitation table from 310 up to 330 nm. At every excitation wavelength, the CDOM photon and energy efficiencies refer to the entire 330–1100 nm emission window. The requested output selection does not renormalize the yield. `tests/fixtures/` and `tests/test_kernels.py` contain the reference coefficients and midpoint interpolation tests. [Zhai et al. on CDOM fluorescence](https://doi.org/10.1364/OE.25.00A223)

For Raman scattering, Δν = 10⁷/λex − 10⁷/λem. Photon density per emission wavelength is `g(Δν) × 10⁷/λem²`. Conversion to an energy source applies `λex/λem` once. The integration domain spans the union of the ±7σ intervals about the four Gaussian centers. Tail truncation omits a probability mass of 6.53 × 10⁻¹³. The code precomputes cell weights by eight-point Gauss–Legendre integration where each grid cell intersects the permitted excitation interval. This integrates narrow Raman lines between 1 nm elastic-field samples. Excitation above 500 nm is treated as an extension beyond the Bartlett measurement range. [Bartlett et al. (1998)](https://pubmed.ncbi.nlm.nih.gov/18273291/) · [Zhai et al. on polarized Raman scattering](https://doi.org/10.1364/OE.23.023582)

**Output wavelengths span 330–1100 nm.** For each Raman output, invert the ends of the finite shift distribution using `λex = 1/(1/λem + Δν/10⁷)` and include the elastic grid points bracketing the interval. In C, `oi_raman_excitation_bounds` returns these limits. A 330 nm output needs excitation at 291.17–303.69 nm and requests 291–304 nm on the 1 nm grid. A 1100 nm output requests 761–854 nm. A Raman calculation requesting just those two outputs does not fill the gap between the excitation bands.

With all three components on and every output from 330 to 1100 nm, the plan uses **564 excitation wavelengths** (291–854 nm) and **810 elastic wavelengths** including the outputs (291–1100 nm). The auxiliary UV wavelengths serve the elastic excitation solve. `raman_coverage = COMPLETE` means the integration grid covers the entire finite Raman shift interval. `excitation_below_330_kernel_mass` is the fraction of kernel area from excitation below 330 nm. `water_budget` records the kernel probability mass below, inside and above the emission window. Availability of operational UV inputs is documented separately. [291–329 nm operational input audit](validation/UV_INPUTS.md)

## Inputs for coupling

The header of `code/OCRT_C/inputs/water_iop/water_coef_z09_1nm.txt` cites Pope–Fry and Kou for absorption and Zhang for scattering. It does not specify whether the absorption column includes Raman loss. The file checked has SHA-256 `f173e1a4514b653973def109a5415678afbe4f39564a7b19f94a71ef55ea0e46`. Operational OCRT assumes that this table includes 100% of the Raman loss. The operational coefficient converts Bray's 532 nm photon-count measurement to 488 nm. Changing the included fraction to 0% reduced Raman ΔRrs just above the water by 0.043–0.354% in a 113-wavelength test. The standalone module raises an error if a Raman calculation receives unclassified absorption. [Bray et al.](https://doi.org/10.1364/AO.52.002503) · [Operational coefficient and sensitivity validation (Korean)](../../docs/validation/raman_azimuth_2026-12-06/REVIEW_KO.md)

- With `true_absorption_excludes_raman`, nonradiative absorption equals input a and extinction is a + b_elastic + b_R.
- With `absorption_includes_raman_loss`, nonradiative absorption is a − b_R and extinction is input a + b_elastic. Negative a − b_R raises an error.

The C row-generation functions expose low-level integration. Direct C callers are responsible for checks on yield, component absorption, depth and the budget across the full emission window. Python's `compute_sources` performs those checks and sums the components. Both paths take already attenuated elastic excitation light. Source propagation and the operational OCRT command-line options belong to the coupled calculation.

## Validation and provenance

`VALIDATION.json` records 23 test groups, numerical reference values, CPU/CUDA comparisons for all 771 outputs, and excitation-grid convergence at 1 nm and 0.25 nm. Errors for each component are normalized by its peak I. Tests with synthetic absolute elastic fields cover UV Raman integration in wavelength and wavenumber, out-of-window photon mass, agreement of single and multiple outputs, fixed fluorescence bands, deduplication and missing UV inputs. The tests also cover unit and photon conversions, PAR, fluorescence efficiency, Raman phase normalization, vertical Q/U rotation, beam and diffuse addition, and depth coverage. Radiance at the surface and at the top of the atmosphere requires propagation beyond this source test.

The reference package `OCRT_INELASTIC_WORKORDER_2026-11-21.zip` has SHA-256 `a512cf4094844c103ab6ee11cf0e108802d563853d75a619f6a7e66f45023ac9`. The five reference files retain their original bytes. The validation report records their individual hashes.

The approved detritus update was applied separately to `Detritus_Stramski2001.mie` in the directly run C, Python and Workbench installations. The data span 250–1100 nm at 1 nm using FR631, with 1024× Mie integration and a spectral filter of σ=5 nm. The installed SHA-256 is `7a207e075093b3cb45b4363c6d695bfb7c835016decd5924b934bd92c8bdd7f5`. The shared workspace keeps the previous files and their before/after hashes in `backups/detritus_fr631_1024x_2026-11-21/SHA256.json`.

---

## 한국어 설명

**OCRT 해수 비탄성 체적광원 모듈**

탄성 수중광장과 성분별 흡수를 받아 한 번의 비탄성 사건으로 생긴 엽록소 형광, CDOM 형광, 물 라만 산란의 방향별 I·Q·U 체적광원을 계산한다. 결과 단위는 W m⁻³ sr⁻¹ nm⁻¹이다. 이 디렉토리에서 독립 실행할 수 있다. 수면 아래·위 관측 복사휘도와 Rrs를 얻기 위한 광원 전파 및 수면–대기 결합은 후속 통합 범위다.

### 실행

소스를 처음 내려받으면 `python build_native.py`를 먼저 실행한다. Windows x64용 DLL과 C 연결용 import library는 `lib/`에 생성된다. Python 3.10 이상과 NumPy가 필요하고, 검증에는 SciPy를 사용한다. 다음 명령은 이 디렉토리에서 실행한다.

```text
python example.py
python -m unittest discover -s tests -v
python validate.py --cuda
```

`example.py`는 절대단위로 정의한 **합성** 직접광·경계 확산광·수중 산란광으로 수심 3개, 방출 파장 7개의 성분별 결과를 출력한다. `validate.py`는 330–1100 nm의 771개 출력을 계산한다. CUDA 비교에는 호환되는 CuPy와 NVIDIA GPU가 필요하다. CPU 비교만 하려면 `python validate.py`를 사용한다. 새 검산 결과는 `--output 보고서파일.json`으로 저장할 수 있다.

C11/MSVC 또는 C11/POSIX 컴파일러로 `python build_native.py`를 실행하면 독립 라이브러리를 빌드하고 별도의 C 클라이언트를 연결·실행해 세 광원을 검산한다. C에서 `native/ocrt_inelastic.h`를 포함하면 분광 가중치 생성, 위상행렬 회전, 방향 투영, 분광적분, 흡수·소멸 분리를 호출할 수 있다. `tests/native_source.c`가 한 수심·한 방출 파장의 예제다. FP64 분광 및 회전 계수는 C와 Python이 공유한다. CUDA 경로는 같은 계수로 방향 투영과 분광 합산을 GPU에서 수행한다.

### 입력에서 출력까지

1. `plan = make_plan(output_nm, Options(chl="morrison", cdom="hawes", raman="water"))`로 필요한 여기 파장을 정한다. 기본 설정에서는 세 성분이 모두 꺼져 있다. 기본 간격은 1 nm다. `plan.excitation_nm`은 광원에 필요한 여기 파장의 합집합이다. 요청한 출력의 탄성값도 필요하면 `plan.elastic_solve_nm`의 각 파장에서 탄성광장을 한 번씩 구해 넘긴다. 성분 간 중복과 여기·출력 간 중복을 제거한다. 출력은 드문드문 지정할 수 있으며 반복된 출력은 최초 요청 순서에 따라 한 번 반환한다.
2. `ElasticField`에 공통 물리 수심, 여기 파장, `SI` 단위·정규화·Stokes 기준을 명시한다. 광장은 계획이 요구한 모든 여기 파장을 포함해야 한다. 누락 시 개수와 처음·마지막 누락 파장을 보고한다. 흡수는 이미 농도를 반영한 m⁻¹ 값이다. 형광 광원 계산에서는 `a_phyto`의 370–690 nm, `a_cdom`의 330–490 nm만 읽는다. 광장의 파장축에 맞춘 흡수 배열은 각 성분의 적분 대역 밖을 NaN으로 둘 수 있다. 해당 파장의 탄성광장을 별도로 구할 때는 선택한 물질의 물리적 흡수가 필요하다.
3. `result = compute_sources(plan, depth_m, outgoing, field)`를 호출한다. `result.chl`, `result.cdom`, `result.raman`, `result.total`의 축 순서는 **수심 × 방출 파장 × 관측 방향 × (I,Q,U)** 이다. `total`은 생성된 비탄성 광원 세 개의 합이다. 입력한 방출 파장의 순서를 보존한다.
4. `result.diagnostics`에서 성분별 입사광의 전 방향 적분, PAR와 수율, 형광의 흡수·방출 광자 및 에너지, 라만의 사용 가능한 여기 구간과 제외된 커널 질량, 물의 광손실 분류를 확인한다.

깊이는 수면 0 m부터 아래로 증가하고, 광장과 흡수는 공통 물리 수심에서 선형 보간한다. 입력의 수심 또는 분광 범위가 부족하면 해당 계산은 오류를 낸다. 형광만 계산할 때에는 전 방향 스칼라 복사조도 `scalar_irradiance[z,x]`를 직접 제공할 수 있다. 방향자료와 함께 쓰는 경우 이중 입력으로 처리한다.

방향별 계산에서 `scattered_diffuse`와 `boundary_diffuse`는 각각 `[z,x,direction,3]`이고 단위는 W m⁻² sr⁻¹ nm⁻¹이다. 전 방향 구적 가중치의 합은 4π sr이다. 직접광은 실제 진행방향과 별도의 `beam_stokes[z,x,3]`로 받으며, 빔에 수직인 면에 대한 W m⁻² nm⁻¹ 세기다. 흩어진 빛과 미산란 경계광을 서로 겹치지 않게 공급한다. 전 방향 스칼라 복사조도는 방향별 I의 입체각 적분에 직접광 세기를 더해 얻는다. 태양 복사조도, π, cosθ를 다시 곱할 필요가 없다. 파장에 따라 달라지는 빔 방향은 `[x,2]`로 전달할 수 있다.

모든 방향은 진행방향 기준 `(μ,φ)`로 표현한다. μ는 위쪽 축에 대한 방향 코사인, φ는 라디안이다. 기준벡터는 (−sinφ, cosφ, 0)이다. 정확한 연직에서도 지정한 φ가 Q/U의 기준을 정한다. 기존 루틴이 연직의 기준축으로 +y를 사용하는 경우 φ=0으로 전달하면 된다. 입사와 방출의 각도격자를 독립적으로 지정한다. 한 번의 호출에서 방출 파장들이 관측방향을 공유하며, 서로 다른 실제 방향을 평가하려면 파장별로 해당 방향을 넘길 수 있다.

### 성분별 물리식과 경계

| 성분 | 여기와 수율 | 방출과 편광 |
|---|---|---|
| 엽록소 a | 상수·Morrison·수심별 지정 수율 모두 370–700 nm의 탄성광장을 요청. 형광 흡수는 370–690 nm, Morrison PAR는 400–700 nm에서 적분. 상수 수율 기본값 0.02 | 중심 685 nm, 표준편차 10.6 nm의 광자 확률밀도. 등방 방출, 최초 Q=U=0 |
| CDOM | Hawes 계수 FA7·HA6의 유효 수율을 0.9·0.1로 혼합. A0 원표 안의 330–490 nm를 선형 보간 | 330–1100 nm에서 절대 광자 효율을 평가. 등방 방출, 최초 Q=U=0 |
| 물 라만 | 여기광의 방향별 I·Q·U, 광자 제거계수 2.9075314265×10⁻⁴(488/λex)⁵·³ m⁻¹ | 네 개의 진동 Stokes 이동선. 탈편광비 0.17, 독립 P22, 산란면과 자오면 사이의 입·출사 회전 |

엽록소·CDOM의 에너지 광원은 `∫ a E0 η (λex/λem) dλex / (4π)`이다. 엽록소의 η는 수율과 방출 확률밀도의 곱이다. Morrison 수율은 400–700 nm 스칼라 PAR를 사용하며 처방형 수율은 `depth_m,yield` CSV로 지정한다. 형광은 여기·방출 대역의 겹침을 허용한다. CDOM은 원표 중 310 nm 이상 330 nm 미만의 여기를 제외한다. 각 여기 파장에서 330–1100 nm 전체로 나가는 CDOM의 광자·에너지 효율을 확인하며, 요청한 출력 파장들만으로 수율을 재정규화하지 않는다. 계수 원본과 중간점 선형 보간 시험은 `tests/fixtures/`와 `tests/test_kernels.py`에 있다. [Zhai 등, CDOM 형광](https://doi.org/10.1364/OE.25.00A223)

라만은 Δν=10⁷/λex−10⁷/λem, 방출 파장당 광자 밀도는 `g(Δν) × 10⁷/λem²`이다. 에너지 광원에는 `λex/λem`을 한 번 곱한다. 네 Gaussian 성분에 대해 각 중심 ±7σ 구간의 합집합을 덮는 범위를 사용한다. 극단의 수치 절단 확률질량은 6.53×10⁻¹³이다. 허용 여기 범위와 겹치는 각 격자 셀에서 8점 Gauss–Legendre 적분으로 분광 가중치를 미리 계산한다. 따라서 좁은 라만선도 1 nm의 탄성광장 사이에서 적분된다. 500 nm보다 긴 여기 파장은 Bartlett 측정 구간 밖의 모형 연장으로 기록한다. [Bartlett 등, 1998](https://pubmed.ncbi.nlm.nih.gov/18273291/) · [Zhai 등, 편광 라만 모형](https://doi.org/10.1364/OE.23.023582)

**출력 범위는 330–1100 nm**다. 각 라만 출력에 대해 유한 이동량 분포의 양 끝을 `λex=1/(1/λem+Δν/10⁷)`로 역산하고, 양쪽을 감싸는 탄성 격자점을 포함한다. C에서는 `oi_raman_excitation_bounds`가 이 구간을 돌려준다. 예를 들어 330 nm 출력은 291.17–303.69 nm의 여기광을 사용해 1 nm 격자에서 291–304 nm를 요청한다. 1100 nm 출력은 761–854 nm를 요청한다. 이 두 파장만 지정한 라만 계산은 두 여기 대역 사이를 채우지 않는다.

세 성분을 모두 켜고 330–1100 nm 전체를 요청하면 여기광은 291–854 nm의 **564개**, 출력까지 포함한 탄성 파장은 291–1100 nm의 **810개**다. 보조 UV 파장은 탄성 여기광 계산에만 쓴다. `raman_coverage`의 `COMPLETE`는 적분 격자가 유한 라만 이동량 범위 전체를 포함한다는 뜻이다. `excitation_below_330_kernel_mass`는 그중 330 nm 미만 여기에서 오는 면적이다. `water_budget`에는 방출창 아래·안·위의 커널 확률질량을 각각 기록한다. 운영 입력의 실제 UV 가용성은 별도로 점검했다. [291–329 nm 운영 입력 점검](validation/UV_INPUTS_KO.md)

### 운영 연동 전에 확인할 입력

현 운영 물 IOP 파일 `code/OCRT_C/inputs/water_iop/water_coef_z09_1nm.txt` 헤더에는 Pope–Fry 및 Kou 흡수, Zhang 산란 출처가 있으나 흡수 열에 라만 손실이 포함되었는지는 명시되어 있지 않다. 확인한 파일의 SHA-256은 `f173e1a4514b653973def109a5415678afbe4f39564a7b19f94a71ef55ea0e46`이다. 운영 OCRT는 이 표에 라만 손실이 100% 포함된 것으로 가정한다. Bray의 532 nm 광자수 실측값을 488 nm로 환산해 사용한다. 113개 파장에서 포함률을 0%로 바꾸면 수면 직상 라만 ΔRrs가 0.043–0.354% 감소했다. [Bray 등 원문](https://doi.org/10.1364/AO.52.002503) · [운영 계수 및 민감도 검증](../../docs/validation/raman_azimuth_2026-12-06/REVIEW_KO.md) 모듈은 분류가 미상인 입력으로 라만 광원을 계산하면 오류를 반환한다.

- `true_absorption_excludes_raman`이면 비복사 흡수는 입력 a, 소멸은 a+b_elastic+b_R이다.
- `absorption_includes_raman_loss`이면 비복사 흡수는 a−b_R, 소멸은 입력 a+b_elastic이다. a−b_R가 음수이면 오류다.

라이브러리의 C 행 생성 함수는 저수준 적분 연산이다. 직접 C 호출 시 수율·성분 흡수·수심·전체 방출창 예산 검사를 호출 측에서 적용한다. Python의 `compute_sources` 경로는 이 검사와 성분 합산을 함께 제공한다. 두 경로 모두 이미 감쇠된 탄성 여기광을 입력받는다. 광원의 전파와 OCRT 실행 옵션은 별도 단계다.

### 검증과 추적

`VALIDATION.json`에 23개 시험 묶음, 동봉된 수치 기준값, 771개 출력의 CPU/CUDA 비교, 1 nm와 0.25 nm 여기 격자 수렴 결과를 기록했다. 각 성분별 정규화 기준은 그 성분의 최대 I다. 합성 절대 탄성광장으로 UV 라만의 파장·파수 적분, 창 밖 광자 질량, 단일·복수 출력 결과의 일치, 고정 형광 대역, 중복 제거, UV 입력 누락 오류를 검증했다. 단위·광자 변환, PAR, 형광 효율, 라만 위상 정규화, 연직 Q/U 회전, 빔·확산광의 합산과 수심 범위 시험도 포함한다. 수면과 대기 상단에서의 관측값은 후속 전파 계산에 해당한다.

참조 패키지 `OCRT_INELASTIC_WORKORDER_2026-11-21.zip`의 SHA-256은 `a512cf4094844c103ab6ee11cf0e108802d563853d75a619f6a7e66f45023ac9`이다. 원래의 참조 파일 다섯 개는 원본 바이트로 보존했으며 개별 해시는 검증 보고서에 있다.

이번에 승인된 detritus 입력은 별도로 직접 실행용 C, Python, Workbench의 `Detritus_Stramski2001.mie`에 반영되었다. 250–1100 nm, 1 nm, FR631, 1024배 Mie 적분 후 파장축 σ=5 nm 필터를 적용한 자료다. 설치 SHA-256은 `7a207e075093b3cb45b4363c6d695bfb7c835016decd5924b934bd92c8bdd7f5`다. 세 경로의 이전 파일과 전후 해시는 공동 폴더의 `backups/detritus_fr631_1024x_2026-11-21/SHA256.json`에서 확인할 수 있다.
