# 350–1100 nm Rayleigh LUT의 시뮬레이션 조건과 재현 방법

기본 프로파일 `standard`는 대기보정용 FD 격자 전체에 대해 편광 복사휘도와 반사도의 NetCDF를 만든다. `--profile r38`은 12개 관측 방향의 매뉴얼 장면과 산소 A·B대역·센서 응답 검증에 사용한 CSV를 생성한다. [실행 예제](rayleigh_hyperspectral.py)

## 기본 FD 계산

| 항목 | `standard` 설정 |
|---|---|
| 파장 | 진공 중심 파장 350–1100 nm, 양 끝을 포함해 1 nm 간격 751개. 각 출력은 중심 ±0.5 nm의 단위 평탄 에너지 응답에 해당한다. |
| 기하·풍속 | SZA 0–85°(2.5° 간격, 35개), VZA 0–80°(2.5°, 33개), RAA 0–180°(5°, 37개). 풍속 2·4·8·12·20 m/s. 한 장면의 1,221개 시선은 한 수송 해에서 얻는다. |
| 대기 | 해수면, 위도 45°, 지표기압 1013 hPa, AOD₅₅₅ 0. Bodhaine 분자 광학두께와 US62 분자 기둥량, AFGL `usstd76`의 기체 프로파일을 사용한다. O₃·H₂O 컬럼은 0이며 O₂·NO₂·CO₂·CH₄는 설치 프로파일의 농도를 유지한다. |
| 수면 | 굴절률 1.34의 검은 Fresnel 해면과 풍속별 Cox–Munk 거칠기. 태양광이 대기 산란 없이 해면에서 반사되어 센서에 도달하는 직달 선글린트 항을 분리한다. 대기 산란과 확산광 해면 반사는 포함하며 물이탈광은 0이다. |
| 수송 | 대기 40층, 양의 천정각 구적 절점 24개, 평면 벡터 SOS 수렴 허용오차 10⁻⁷, 최대 128차. 기본 IPSS의 방향별 구각 보정계수 κ를 수렴한 평면 Stokes 장에 적용한다. 출력 보간에 쓰는 명시적 VZA 절점은 0°다. |

702개 일반 파장에서는 중심 파장의 광학 상태로 한 번 계산하고 해당 1 nm의 TSIS 태양에너지를 사용한다. O₂ B대역 684–698 nm(15개)와 A대역 748–781 nm(34개)에서는 각 1 nm 창의 0.0001 nm 층별 산소 흡수표를 사용한다. 각 대표 파장에서 산소 프로파일을 적용해 평면 SOS와 방향별 κ를 모두 계산한다. 기본 배정은 창마다 7점이며 한 SZA·풍속에 대해 전체 751개 출력의 수송 상태 수는 1,045개다. [고해상도 산소 입력](../../../code/OCRT_Inelastic/data/gas_bands/spectra.json) · [TSIS 입력](../../../code/OCRT_Inelastic/data/solar/f0_tsis_1nm.txt)

강한 흡수선에서 7점 Double-K 조건을 충족하면, 가스 수직 광학두께 좌표에서 I로 파장별 변화율을 구하고 각 대표점의 부호 있는 I·Q·U를 복원한다. 이 조건을 충족하지 않는 산소 창에서는 층별 투과율에 근거해 실제 파장 7개를 선택하고, 그 파장들의 Stokes에 선형 가중치를 적용한다. 두 경우 모두 복원한 복사장을 창 전체의 TSIS 에너지로 가중한다.

### 실행 및 재개

저장소 최상위에서 Python 3.10 이상, NumPy, netCDF4, threadpoolctl, Git, OpenMP를 지원하는 GCC를 사용한다. Windows에서는 MinGW-w64 GCC를 사용한다. Python 패키지는 `python -m pip install numpy netCDF4 threadpoolctl`로 설치할 수 있다. 아래 대표 장면으로 일반 파장과 두 산소 대역을 함께 확인할 수 있다.

```powershell
python docs/manual/examples/rayleigh_hyperspectral.py
python code/OCRT_C/tools/rayleigh_fd/build_worker.py --cc gcc --jobs 8
python docs/manual/examples/rayleigh_hyperspectral.py --run --bands 555 687 761 --szas 80 --winds 2 --workers 3 --outdir task/rayleigh_fd_test
```

전체 LUT는 별도 폴더에서 생성한다.

```powershell
python docs/manual/examples/rayleigh_hyperspectral.py --run --outdir task/rayleigh_fd_standard
python docs/manual/examples/rayleigh_hyperspectral.py --status --outdir task/rayleigh_fd_standard
```

`--bands`, `--szas`, `--winds`는 전체 축에서 사용할 값들을 공백으로 구분해 지정한다. `--workers`로 독립 작업 수를 선택한다. 각 작업의 입력은 한 파장·SZA·풍속이며 다른 풍속 작업의 κ나 해면 반사 결과를 참조하지 않는다. `--fd-worker`에는 빌드한 실행기의 경로를 지정할 수 있다. 중간에 종료되면 입력·실행기·축과 출력 폴더를 유지하고 같은 명령을 다시 실행한다. 체크포인트를 이용해 완료된 장면을 건너뛰고 마지막에 NetCDF를 조립한다. 설정을 바꾼 실행에는 별도 폴더를 쓴다.

### 산출물과 검증 범위

전체 `rayleigh_fd.nc`에는 파장·SZA·풍속 조합 131,425개, 관측 셀 160,469,925개가 있다. `rho_I`, `rho_Q`, `rho_U`는 무차원 TOA 반사도이고, `Ltoa_I`, `Ltoa_Q`, `Ltoa_U`는 1 nm 대역 적분 복사휘도(W m⁻² sr⁻¹)다. 여섯 변수의 축 순서는 `wind, wavelength, raa, vza, sza`다. `F0`는 같은 창의 입사 태양에너지(W m⁻²)로, 각 성분에 대해 $L_{j,\mathrm{TOA}}=\rho_j F_0\cos(\mathrm{SZA})/\pi$가 성립한다. `spectral_nodes`는 실제 사용한 대표점 수다. 세션의 완료 상태와 전체 셀 수, 각 변수의 유한값, 양의 I를 확인할 수 있다.

동일 설정의 2026년 12월 10일 Windows 기준 실행은 16개 작업 × 1스레드로 빈 체크포인트부터 최종 NetCDF까지 **35분 34초**가 걸렸다. 최종 파일 크기는 3,064,158,020바이트(3.06 GB)였다. 전체 여섯 변수에 결측·비유한 값이 없었고, 555 nm의 모든 풍속과 방향에서 여섯 변수가 별도 단일 파장 실행과 비트 단위로 일치했다. 컴파일러·저장장치·CPU·프로세스 수에 따라 시간과 파일 크기는 달라질 수 있다. 555 nm에서 기본 IPSS의 TOA I와 검토용 400층 IPSSM(4)의 차이는 고정밀 I 기준 RMS 1.14%, 최대 11.07%였다(SZA 82.5°, VZA 80°, RAA 180°, 2 m/s). 이는 두 수송 설정 사이의 차이다.

공개 소스 재빌드 검증은 SZA 80°·풍속 2 m/s의 751파장 전 방향과 350·555·687·761·1100 nm의 SZA 0·80·85° 및 풍속 2·20 m/s를 대상으로 했다. 로컬 전체 FD 기준과 비교한 여섯 출력 변수의 모든 값이 이 빌드에서 비트 단위로 일치했다. [검증 수치](../../validation/rayleigh_fd_standard_2026-12-10/validation.json) · [다섯 파장 NetCDF 대조 코드](../../validation/rayleigh_fd_standard_2026-12-10/compare_standard.py)

## R38 12방향 CSV 예제

아래 1–6절은 `--profile r38`에 해당한다. 이 프로파일은 SZA 40°에서 751개 중심 파장과 12개 관측 방향을 조합해 9,012행을 생성한다. R38 센서 예제는 여기서 작성한 CSV와 실행 기록을 입력으로 받는다. [검증 그림 및 기준 수치](../../validation/rayleigh_o2_spectral_response_2026-12-09/REVIEW_KO.md)

## 1. 물리 장면과 수치 설정

| 항목 | 적용값과 해석 |
|---|---|
| 대기 기하 | 수평으로 균일한 평면평행 대기(PPA). 구각대기 보정 옵션은 꺼져 있다. |
| 분자 산란 | US Standard Atmosphere 1962(US62)의 고도별 분자 기둥량을 사용한다. 표면기압 1013.25 hPa, Rayleigh 광학두께는 기본 Bodhaine et al. (1999) 모형으로 계산한다. |
| 흡수기체 | AFGL US Standard 1976(`usstd76`)의 온도·기압·기체 고도분포를 쓴다. O₃·H₂O의 총량은 명시적으로 0이다. O₂·NO₂·CO₂·CH₄는 설치 표의 농도를 유지한다. |
| 입자·수중 광원 | 에어로졸 기준 광학두께 AOD₅₅₅는 0. 검은 해양 경계에서 수중 입자 산란, 수중 형광 및 라만 광원은 꺼져 있고 물이탈광은 0이다. |
| 해면 | `black_fresnel_ocean`, 굴절률 1.34, 풍속 5 m/s, Cox–Munk 해면 경사분포. `--decouple-sunglint`로 태양 직달광의 해면 정반사 항을 TOA I·Q·U에서 분리한다. 대기 확산광의 Fresnel 반사와 대기 산란은 결과에 들어간다. |
| 태양·관측각 | SZA 40°. VZA 0°, 30°, 60°와 RAA 0°, 90°, 180°, 270°의 전 조합. 모든 각의 단위는 도이며, 360°는 0°와 같은 방향이다. |
| 다중산란·편광 | 편광을 포함한 산란차수 누적법(SOS). 예제의 대기 기본 설정은 Gauss–Legendre 양의 천정 방향 노드 24개, 방위각 Fourier 최대 차수 2, SOS 반복 상한 20, 설정 허용오차 10⁻⁷이다. 출력의 12개 관측 방향과 내부 적분 노드는 별개다. |
| 수직격자 | 기체 프로파일은 지표에서 100 km까지 40개 경계·39개 층이다. RT의 초기 대기격자는 누적 광학두께에 따라 나뉜다. 1 nm 평균 단면적 계산은 산소 A·B 밴드에 25,600층, 나머지 파장에 기본 40층을 쓴다. **최종 산소밴드 그룹별 계산에는 3,200층**을 사용한다. |

기체 프로파일을 지정하는 `--atm-profile usstd76`와 분자 산란량에 쓰는 US62는 서로 다른 입력이다. 공통 장면 인자는 결과의 `rayleigh_band_manifest.json`에 있는 `scene_args`에 기록된다. 같은 파일의 `groups`, `layers`, `reference_vza_deg`, `nodes_by_center`는 밴드 적분 설정이다. 중심 파장에서 C 실행기에 전달한 실제 명령과 층 수는 기준 LUT의 `manifest.json`에서 파장별 `jobs[].argv`로 확인한다. [장면 생성 코드](rayleigh_hyperspectral.py) · [C 실행기의 기본 옵션](../../../code/OCRT_C/src/rt_types.h) · [대기 수직격자](../../../code/OCRT_C/src/rt_atm.c)

### 기체별 적용 컬럼

표의 값은 해당 자료가 정의하는 **지표부터 상단까지의 분자 수**다. 단위는 molecules cm⁻²이다. 고도별 ppmv와 분자수밀도를 곱하고 높이 방향으로 사다리꼴 적분한다. $N_g=\int 10^{-6}\,q_g(z)n_{\rm air}(z)\,dz$에서 높이 단위는 cm이다. NO₂는 배포된 AFGL 파일이 보존한 OCRT NO₂ 프로파일을 따른다. [설치 프로파일 및 열 설명](../../../code/OCRT_C/inputs/afgl_atm/afgl_usstd76.dat) · [기체 컬럼 적분 코드](../../../code/OCRT_C/src/rt_absorption.c)

| 기체 | 적용 컬럼 (molecules cm⁻²) | 입력 방법 |
|---|---:|---|
| H₂O | 0 | `--gas-column-h2o 0` |
| O₃ | 0 | `--gas-column-o3 0` |
| O₂ | 4.50694 × 10²⁴ | 설치 프로파일 적분 |
| CO₂ | 7.11622 × 10²¹ | 설치 프로파일 적분 |
| NO₂ | 2.84941 × 10¹⁵ | 설치 프로파일 적분 |
| CH₄ | 3.55318 × 10¹⁹ | 설치 프로파일 적분 |

### 방위각과 편광 기준

지상 화소에서 태양과 센서를 바라보는 방위각 SAA·VAA의 원점과 양의 회전 방향을 일치시키면 공개 RAA는 `(VAA − SAA) mod 360°`이다. 관측 방향과 수직선이 이루는 자오면이 출력 편광 기준이다. I는 강도이고 Q·U는 부호가 있는 선형 편광 성분이다. 표면의 기본 Q 규약은 `q_convention=1`이며 Fresnel 핵의 Q는 `(Rp−Rs)/2`이다. RAA 90°와 270°는 거울 방향으로 U 부호 정보를 보존한다. VZA 0°에서는 자오면이 퇴화하므로 재현 비교에는 VZA 30°, RAA 90°를 대표 방향으로 쓴다. [기하각 및 Stokes 규약](../latex/ko/01_concepts_geometry.tex)

## 2. 파장 격자와 광학 입력

출력 파장은 **진공 중심 파장 350, 351, …, 1100 nm**다. 기본 1 nm 응답은 각 중심의 ±0.5 nm 안에서 1인 직사각형이다. 센서 모델이나 관측 날짜·위치에 종속된 기기 응답은 기본 장면에 지정되어 있지 않다.

| 처리 구간 | 중심 파장 | 수치 방법 |
|---|---|---|
| O₂ B 밴드 | 684–698 nm, 15개 | 683.5–698.5 nm의 흡수선 표로 각 1 nm 셀을 적분 |
| O₂ A 밴드 | 748–781 nm, 34개 | 747.5–781.5 nm의 흡수선 표로 각 1 nm 셀을 적분 |
| 나머지 | 350–683, 699–747, 782–1100 nm, 702개 | 기존 C 실행기의 중심 파장 반사도를 사용하고 해당 1 nm 태양 조도로 복사휘도를 환산 |

고해상도 산소 표는 AFGL 층별 광학두께를 진공 파장 0.0001 nm 간격으로 제공한다. 한 1 nm 셀에 양 끝을 포함해 10,001개 표본이 있다. HITRAN 흡수선에 공기·자기 압력 넓어짐과 압력 이동을 포함한 Voigt 선형을 적용하며, TIPS-2021과 중심 기준 ±25 cm⁻¹ 선익 범위를 사용한다. 선 혼합과 충돌 유도 흡수(CIA)를 생략했다. O₂ 고해상도 표는 그룹별 RT에서 기본 O₂ 광학두께를 **대체**한다. 다른 기체는 설치된 1 nm 기체 단면적 경로를 따른다. [흡수선 표의 조건과 파일 해시](../../../code/OCRT_Inelastic/data/gas_bands/spectra.json) · [기체 단면적 표](../../../code/OCRT_C/inputs/xsec/README.md)

태양 분광조도 $F_0$는 배포된 NASA OBPG의 TSIS-1 Hybrid Solar Reference Spectrum(HSRS)을 사용한다. 원자료 단위 mW cm⁻² µm⁻¹에 0.01을 곱하면 W m⁻² nm⁻¹가 된다. 태양 스펙트럼을 원자료 표본 사이에서 선형 보간한다. 1 nm $F_0$ 표는 각 중심 ±0.5 nm 구간의 평균이다. 태양 원자료의 간격과 O₂ 흡수선 표의 0.0001 nm 간격은 서로 다르다. [TSIS 원자료와 출처 헤더](../../../code/OCRT_Inelastic/data/solar/source/f0_tsis_hires.txt) · [1 nm 태양 조도표](../../../code/OCRT_Inelastic/data/solar/f0_tsis_1nm.txt)

## 3. 산소 흡수선에서 TOA 반사도를 계산하는 과정

강한 흡수선과 인접 투과창이 한 셀에 들어가면 광학두께의 평균으로 계산한 투과율과 투과율의 평균이 크게 다를 수 있다. 예를 들어 760.5–761.5 nm의 하향 직달 경로에서 산소만 고려하면, SZA 40°의 태양 조도 가중 투과율은 0.16815다. 같은 표의 평균 수직 광학두께 약 17.20을 먼저 적용한 투과율은 약 1.76 × 10⁻¹⁰이다. 이 두 수치는 물리 과정을 설명하기 위한 하향 직달광 값이며, 표면 반사와 대기 산란을 포함한 TOA 반사도는 다음 절차로 얻는다. [직달 투과율 대조](../../validation/rayleigh_o2_761_2026-12-09/REVIEW_KO.md)

1. 1 nm를 연속적인 0.25 nm 네 구간으로 나눈다. 각 미세 파장의 가중치는 $F_0(\lambda)S(\lambda)\,d\lambda$다. $S$는 구간 안의 상대 에너지 응답이다.
2. 미세 파장마다 39개 고도 구간의 누적 O₂ 투과율을 구한다. 기준 경로는 태양 하향 SZA 40°와 상향 VZA 30°를 합친 경로다. 경로의 유효 코사인은 $\mu_*=[1/\cos(40^\circ)+1/\cos(30^\circ)]^{-1}$이다.
3. 각 구간 안에서 고도별 투과율이 유사한 파장을 묶는다. 고도별 분자 기둥량과 태양 조도 가중치를 사용해 그룹 내 분산이 큰 쪽을 세분화한다. 각 0.25 nm마다 기본 최대 64개 그룹이다. 한 그룹의 모든 고도에서 투과율 산포(최대−최소)가 0.001 이하이면 그 그룹의 추가 분할이 끝난다.
4. 그룹별 가중 평균 누적 투과율을 광학두께로 역산하고 인접 고도 경계 간 차로 유효 층 광학두께를 구한다. 그룹의 가중 중심 파장에서 이 O₂ 프로파일을 사용해 탄성 다중산란 RT를 계산한다. 12개 관측 방향에 같은 층 프로파일을 사용하고 각 방향에 맞는 산란과 전파를 푼다. 기준 VZA는 그룹을 구성하는 데만 쓴다.
5. 12방향 각각에서 그룹별 TOA I·Q·U를 태양 조도와 응답 가중치로 합산한다. 검증 실행에서는 49개 셀에 총 6,507회의 그룹별 각도 격자 계산이 필요했다. 셀당 4–256회이고 687 nm는 200회, 761 nm는 256회였다. [그룹 생성 코드](../../../code/OCRT_C/scripts/inelastic_gas_bands.py) · [TOA 적분기](../../../code/OCRT_C/scripts/rayleigh_band.py)

## 4. 출력 정의와 검증값

Stokes 성분 $j\in\{I,Q,U\}$, $\mu_0=\cos(40^\circ)$일 때,

$$
E_0=\int F_0(\lambda) S(\lambda)\,d\lambda,\qquad
L_{j,\mathrm{band}}=\int L_j(\lambda)S(\lambda)\,d\lambda,\qquad
\rho_j=\frac{\pi L_{j,\mathrm{band}}}{\mu_0 E_0}.
$$

| 파일·열 | 정의 |
|---|---|
| `toa_rayleigh.csv`의 `wavelength_nm`, `sza_deg`, `vza_deg`, `raa_deg` | 파장·관측 방향을 식별하는 키 |
| `spectral_treatment` | `resolved_O2_1nm`은 산소 미세 파장 적분, `native_center`는 중심 파장 반사도 |
| `F0_band_W_m2` | 1 nm 폭에 적분한 대기권 밖 태양 조도 $E_0$, W m⁻² |
| `Ltoa_I_W_m2_sr`, `Ltoa_Q_W_m2_sr`, `Ltoa_U_W_m2_sr` | 1 nm 폭에 적분한 TOA 복사휘도, W m⁻² sr⁻¹ |
| `rho_I`, `rho_Q`, `rho_U` | 위 식으로 정규화한 **무차원 TOA 반사도**. 물이탈 원격반사도 $R_{rs}$(sr⁻¹)는 이 예제의 관측량에 포함되지 않는다. |
| `rayleigh_band_manifest.json` | 실제 장면 인자, 격자, 중심별 그룹 수, 입력·실행기·계산 코드·출력의 SHA-256 |
| `spectral_lut.csv`, `manifest.json` | 기본 실행 중 생성되거나 `--reuse-mean-dir`에서 읽는 중심 파장 기준 LUT와 해당 실행 기록. 여기에 있는 조도·투과율 진단 열은 그 계산의 값이다. |

SZA 40°, VZA 30°, RAA 90°의 재현 기준은 다음과 같다. 산소 켬·끔 백분율은 두 경우 모두 같은 1 nm 폭·3,200층·기타 기체·해면에서 산소만 바꿔 비교했다. 평균 단면적 열은 과거 방식의 25,600층 대조값이다.

| 중심 파장 | O₂ 끔, 1 nm $\rho_I$ | O₂ 켬, 평균 단면적 $\rho_I$ | O₂ 켬, 최종 $\rho_I$ | 최종 $\rho_Q$ | 최종 $\rho_U$ | O₂에 의한 I 변화 |
|---|---:|---:|---:|---:|---:|---:|
| 687 nm | 0.017310276 | 0.005899885 | 0.013594604 | 0.002427276 | −0.004168143 | −21.47% |
| 761 nm | 0.011361494 | 0.000200996 | 0.003869820 | 0.000687621 | −0.001254173 | −65.94% |

같은 3,200층에서 산소 프로파일을 실제 1,001개 파장(0.001 nm 간격)마다 직접 풀어 기준을 만들었다. 12방향 최대 $|\Delta\rho_I|/\rho_{I,\rm ref}$는 687 nm에서 0.00583%, 761 nm에서 0.01641%였다. 761 nm에서 수직격자만 3,200층에서 6,400층으로 바꾸면 평탄 응답의 최대 I 차이는 0.09210%였다. 이들은 각각 그룹 적분 오차와 두 수직격자 간 차이다. 다른 SZA, 기체 프로파일, 에어로졸·해양 또는 측정 자료에 대한 정확도는 별도 검증이 필요하다. 702개 중심(8,424행)의 I·Q·U는 원래 중심 파장 결과와 일치했다. 기준 CSV SHA-256은 `44c8211eed0f2fc22506ff5aa133233c0c77662ec20dae91eb1783b520b5be81`이다. [방향별 수치와 검증 지표](../../validation/rayleigh_o2_spectral_response_2026-12-09/validation.json) · [전체 스펙트럼 및 A·B 밴드 확대](../../validation/rayleigh_o2_spectral_response_2026-12-09/band_comparison.png)

이 검증은 수증기 컬럼 0인 평면평행 장면에서의 산소밴드 시험이다. 수증기 흡수대, 특히 935–936 nm의 수증기선에 대해서는 이 결과로 오차를 정할 수 없다. 고천정각의 구각대기에서는 태양 및 관측 경사경로와 고도별 투과율이 달라지므로 해당 기하에 맞는 분광·수직 수렴을 따로 확인해야 한다.

## 5. PowerShell로 재현하기

명령은 저장소 최상위에서 실행한다. Windows x86-64-v3 기준 빌드에는 Python 3와 NumPy, Git, OpenMP를 지원하는 MSYS2 MinGW64 GCC가 필요하다. 기본 C 실행기와 Rayleigh 밴드 실행기가 준비되어 있다면 계획 확인부터 시작한다. 두 실행기는 각자 빌드되며 밴드 실행기는 기존 C 소스에 배포된 수송 패치를 적용해 만든다. [Windows 빌드](../../../code/OCRT_C/build_win.bat) · [밴드 실행기 빌드](../../../code/OCRT_C/tools/inelastic_worker/build_worker.py)

```powershell
.\code\OCRT_C\build_win.bat
python .\code\OCRT_C\tools\inelastic_worker\build_worker.py --core code/OCRT_C --cc gcc --output code/OCRT_C/build/ocrt_rayleigh_band_rt.exe
if ($LASTEXITCODE -ne 0) { throw 'Rayleigh 밴드 실행기 빌드 실패' }
```

```powershell
python .\docs\manual\examples\rayleigh_hyperspectral.py --profile r38
python .\docs\manual\examples\rayleigh_hyperspectral.py --profile r38 --run --workers 8
if ($LASTEXITCODE -ne 0) { throw 'Rayleigh LUT 생성 실패' }
```

기본 폴더는 `task/rayleigh_350_1100_o2_resolved/`이다. 각 중심 파장의 중간 결과를 저장하므로 산소밴드 계산이 중단됐을 때 같은 입력·출력 폴더와 인자로 다시 실행하면 검증된 완료 구간을 재사용한다. 새 실험은 `--outdir`로 구분한다.

| 옵션 | 용도 |
|---|---|
| `--workers N` | 동시 작업 수. 기본 4이며 개별 RT 실행은 OpenMP 1스레드를 사용한다. 검증 실행에서는 기존의 완성된 평균 단면적 LUT를 재사용했고 12개 작업자의 산소밴드 생성에 약 11분 14초가 걸렸다. 처음부터 만드는 전체 소요시간은 여기에 중심 파장 LUT 계산시간이 더해진다. |
| `--groups N` / `--band-layers N` | 0.25 nm당 최대 그룹 수(기본 64) / 그룹별 대기 RT 층 수(기본 3,200). |
| `--profile r38 --mean-cross-sections --run` | 이전 1 nm 평균 단면적 기준을 다시 만드는 대조 모드. 기본 출력은 `task/rayleigh_350_1100_usstd76_o3_h2o_off/spectral_lut.csv`다. |
| `--profile r38 --gas-free --run` | 여섯 기체 컬럼을 모두 0으로 만든 매뉴얼 R38 대조. 이 모드는 O₂만 끈 대조와 조건이 다르므로 두 표의 O₂ 효과 계산에 사용하지 않는다. |
| `--reuse-mean-dir PATH` | 같은 장면의 완성된 `spectral_lut.csv`와 `manifest.json`가 있는 폴더를 지정한다. 실행기·입력 장면·파장·각도·해시를 검사한다. |
| `--exe PATH` / `--band-worker PATH` | 각각 중심 파장 C 실행기와 산소밴드 실행기의 경로다. 상대 경로의 기준은 `code/OCRT_C`다. |

완료 상태와 대표 방향을 PowerShell에서 읽을 수 있다. SHA-256은 같은 배포 결과 파일의 무결성 확인에 쓰며, 컴파일러나 아키텍처를 바꿔 재계산한 결과는 위의 물리량·허용오차도 함께 대조한다.

```powershell
$lut = '.\task\rayleigh_350_1100_o2_resolved'
$meta = Get-Content -Raw -LiteralPath "$lut\rayleigh_band_manifest.json" | ConvertFrom-Json
$hash = (Get-FileHash -LiteralPath "$lut\toa_rayleigh.csv" -Algorithm SHA256).Hash
if ($meta.status -ne 'complete' -or $meta.total_rows -ne 9012 -or $hash -ne $meta.toa_sha256) {
    throw 'LUT 완료 상태, 행 수 또는 SHA-256이 일치하지 않음'
}
Import-Csv -LiteralPath "$lut\toa_rayleigh.csv" |
    Where-Object { [int]$_.wavelength_nm -in 687,761 -and [double]$_.vza_deg -eq 30 -and [double]$_.raa_deg -eq 90 } |
    Select-Object wavelength_nm,rho_I,rho_Q,rho_U
```

## 6. 센서 응답으로 적분하기

센서용 예제는 진공 파장 `wavelength_nm`과 상대 **에너지** 응답 `response` 두 열의 CSV를 읽는다. 파장은 오름차순이며 응답은 0 이상이어야 한다. 응답 사이에는 선형 보간을 적용하고 밖은 0으로 처리한다. 유효 지지는 349.5–1100.5 nm에 들어가야 한다. 광자 반응도로 제공된 표는 공급자의 응답 단위와 보정 정의를 확인해 에너지 기준으로 준비한다. [센서 적분 코드](rayleigh_sensor_band.py)

```powershell
python .\docs\manual\examples\rayleigh_sensor_band.py --lut-dir task/rayleigh_350_1100_o2_resolved --srf docs/validation/rayleigh_o2_spectral_response_2026-12-09/sensor_test_response.csv --output task/rayleigh_sensor_761_test.csv
```

산소밴드 안에서는 해당 응답을 미세 파장의 태양 조도 가중치에 포함한다. 응답이 1 nm 셀 전체에서 일정하면 이미 적분한 셀의 값을 재사용한다. 산소밴드 밖은 중심 파장 반사도를 사용해 선형 보간한 TSIS와 SRF의 곱을 적분한다. 센서 출력의 `Ltoa_*_W_m2_sr_nm`은 $L_{j,\rm band}/\int S\,d\lambda$, `F0_response_mean_W_m2_nm`는 $E_0/\int S\,d\lambda$다. DoLP는 밴드 적분이 끝난 뒤 $\sqrt{Q^2+U^2}/I$로 구한다.

위 명령의 입력은 760.5·760.8·761.25·761.5 nm에서 응답 0·1·0.5·0인 **검증용 합성 SRF**다. 면적은 0.55 nm이고 VZA 30°, RAA 90°의 `rho_I`는 0.003695632다. 같은 중심의 평탄한 1 nm 응답에서는 0.003869820이므로 센서 비교 시 파장축·응답 모양·편광 기준면을 함께 기록한다. [합성 SRF](../../validation/rayleigh_o2_spectral_response_2026-12-09/sensor_test_response.csv) · [센서 결과 12방향](../../validation/rayleigh_o2_spectral_response_2026-12-09/sensor_test_result.csv) · [RTSOS에서 기기 응답을 처리하는 방식](../../validation/rayleigh_o2_spectral_response_2026-12-09/RTSOS_KO.md)
