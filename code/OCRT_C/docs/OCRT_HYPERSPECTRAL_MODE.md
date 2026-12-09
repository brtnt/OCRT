# OCRT hyperspectral mode

## 2026-12-09 · 탄성 Rayleigh LUT의 산소 흡수대 수직격자

탄성 초분광 실행기에 `--oxygen-band-layers COUNT`를 `--` 앞에 지정하면 O₂ 흡수가 켜진 상태에서 684–698 nm와 748–781 nm(양 끝 포함)에 해당하는 파장만 대기 수직격자를 바꾼다. `COUNT`는 2 이상의 정수다. `--` 뒤의 네이티브 `--n-layers`가 우선하며, O₂ 컬럼이 0이면 밴드별 격자 설정을 건너뛴다. `--inelastic raman|chl|cdom|all`은 별도의 밴드 전파 경로를 사용하므로 이 옵션과 조합하면 실행기가 오류를 반환한다.

기본값은 미지정이다. [검은 Fresnel 해면 예제](../../../docs/manual/examples/rayleigh_hyperspectral.py)는 산소가 켜진 경우에만 `--oxygen-band-layers 25600`을 선택한다. 선택된 파장에서는 네이티브 `--n-layers COUNT`와 해당 작업의 `OCRT_ADVANCED=1`이 실행 계획과 `manifest.json`에 기록된다. 옵션은 수직층 수를 조절하며 각 파장 계산은 기존 1 nm 평균 흡수단면적 표를 사용한다. [검증 장면 및 수렴 결과](../../../docs/validation/rayleigh_o2_761_2026-12-09/REVIEW_KO.md)

For elastic hyperspectral runs, place `--oxygen-band-layers COUNT` before `--` to refine the atmospheric grid at O₂ band centers in 684–698 and 748–781 nm. An explicit native `--n-layers` takes precedence. The standard Rayleigh example selects 25,600 layers in these windows when oxygen is enabled.

## 해수 비탄성광의 대기상단 복사휘도

생성된 라만·CDOM·엽록소 광원을 수면에서 대기상단까지 전파하려면 활성 성분과 함께 `--inelastic-toa`를 지정한다. 단일 파장은 직접 실행기를 사용한다. 여러 파장·기하는 초분광 실행기의 `--` 앞에 `--inelastic-toa`를 둔다. 여기 파장에서는 기존 수심별 직달광, 수면에서 굴절된 하늘 확산광 및 수중 산란장을 사용한다. 방출 파장에서는 수면으로 나온 방향별 I·Q·U를 대기 하단의 광원으로 주고, 대기에서 되돌아온 방향별 복사휘도를 다시 해수에 입사시킨다. 경계에서 되돌아오는 장이 수렴할 때까지 반복하며 매 반복마다 같은 체적광원을 한 번 넣는다.

443 nm 대기상단 예제와 아래 330 nm 수면 직상 예제는 공개 Windows 빌드 후 `code/OCRT_C` 디렉터리에서 실행한다.

```powershell
.\build\ocrt_x86-64-v3.exe --surface ocean --water-model ocrt --ocrt-chl 5 --ocrt-tsm 1 --ocrt-tsm-species red_clay --ocrt-adom440 0.05 --wind-speed 3 --sza 40 --vza 30 --raa 90 --wavelength 443 --inelastic raman --inelastic-toa
```

| 출력 | 물리량 |
|---|---|
| `Ltoa_inelastic_I/Q/U` | 물에서 비탄성 산란·방출된 광자가 대기상단에서 만드는 분광복사휘도 |
| `Ltoa_elastic_I/Q/U` | 동일 장면의 기존 OCRT 탄성 TOA 반사도를 절대 복사휘도로 환산한 값 |
| `Ltoa_total_I/Q/U` | 위 두 Stokes 벡터의 성분별 합 |
| `Lu_coupled_air_I/Q/U` | 대기 재입사까지 포함한 비탄성 물이탈 분광복사휘도 |
| `Ed_return_air`, `Ed_coupled_air` | 비탄성광이 대기에서 되돌아와 수면 직상에 더한 하향평면조도, 그리고 이를 기존 하향조도에 더한 값 |
| `coupled_rrs_I/Q/U` | (탄성 물이탈광 + 재입사 포함 비탄성 물이탈광) / `Ed_coupled_air` |
| `coupling_iterations`, `coupling_residual` | 경계 반복 횟수와 마지막 상대 잔차. 기체 밴드에서는 사용한 적분점들의 최댓값 |

복사휘도의 단위는 W m⁻² sr⁻¹ nm⁻¹, 조도는 W m⁻² nm⁻¹, Rrs는 sr⁻¹이다. `total_rrs_*`, `Lu_air_*`, `Ed_air`는 기존 수면 결과와의 비교에 쓴다. TOA는 기존 OCRT의 직달 태양광택 분리 규약을 따르며 대기 경로광을 포함한다.

지원하는 1 nm 산소·수증기 창에서 방출광은 관측 방향의 상향 경로, 탄성 태양광은 입사와 관측 경로를 함께 사용하여 고도별 투과율을 보존한다. 탄성 TOA에는 0.25 nm 구간마다 로그 광학두께 16그룹, 비탄성 TOA에는 같은 구간마다 파장 폭 4그룹을 사용한다. 귀환 조도에는 모든 관측각에서 동일한 분광 적분을 사용한다. 이 강흡수대의 새 TOA 전파에만 기본 대기 수직격자를 최소 400층으로 설정하며 사용자가 명시한 `--n-layers`가 우선한다.

지원 범위는 주간 평면평행 대기, 균질 수주, 검은 바닥 및 단일 비탄성 사건이다. 새 경계 반복은 방출 파장에 적용한다. 여기 파장의 해양→대기→해양 고차 귀환과 두 번째 라만 이동·재형광은 계산 범위 밖이다. 1 nm 기체 창에서는 태양에 비례하는 탄성광과, 이미 물에서 생성되어 에너지 단위를 갖는 방출광의 적분 가중치가 다르다. 방출광은 창의 파장 폭을 가중치로 사용한다. 지원하지 않는 기체 프로파일의 강흡수대에서 이 옵션은 진단 메시지와 함께 종료한다. 센서별 SRF 적분은 별도 단계다.

검증 수치, 장면과 기체 적분의 정확도는 공동 폴더의 `docs/validation/inelastic_toa_2026-12-03/REVIEW_KO.md`에 있다.


## 2026-12-03 · 해수 비탄성 Rrs 운영 실행

직접 실행용 OCRT에서 관측방향을 지정하고 `--inelastic raman|cdom|chl|all`을 주면 수심별 절대 여기광, 비탄성 광원, 방출파장에서의 전파와 수면 직상 물이탈 Rrs를 계산한다. 기본 `none`은 기존 탄성 실행 경로를 사용한다. `--plan-only`는 실제 계산 전에 파장 격자를 확인할 때 사용한다. 아래 11월 21일 절은 당시 인터페이스의 이력이다.

```powershell
.\build\ocrt_x86-64-v3.exe --surface ocean --water-model ocrt --ocrt-chl 10 --ocrt-tsm 1 --ocrt-tsm-species red_clay --ocrt-adom440 0.05 --wind-speed 3 --sza 40 --vza 30 --raa 90 --wavelength 330 --inelastic raman
```

일반 활성 실행은 파이썬과 NumPy, 같은 설치본의 `build/ocrt_inelastic_rt.exe` 및 `../OCRT_Inelastic`를 사용한다. Windows에서 다른 인터프리터가 필요하면 `OCRT_PYTHON`에 경로를 지정한다. 파장 병렬수는 `OCRT_INELASTIC_WORKERS`로 정할 수 있다. PowerShell 예는 `$env:OCRT_INELASTIC_WORKERS='4'`이다. 직접 실행 결과의 `elastic_rrs_I`, `delta_rrs_I`, `total_rrs_I`는 sr⁻¹이며 Q·U도 출력한다. `Lu_air_I`는 추가된 물이탈 복사휘도, `Ed_air`는 출력 파장의 수면 직상 하향평면조도다.

여러 출력과 관측방향을 한 번에 계산할 때는 `scripts/run_hyperspectral.py`의 기존 격자와 `--inelastic`을 사용한다. 한 요청에서 겹치는 여기 파장은 한 번 계산해 공유한다. Chl은 Morrison을 기본으로 쓰고 `--chl-yield 0.02`로 상수 2%를 지정한다. 공통 수심은 기본 30 m이며 `--inelastic-depth`의 단위는 m이다. 검은 바닥의 균질 수주, 단일 비탄성 사건과 전후 탄성 다중산란을 사용한다. 지원 기하는 주간 평면평행 대기다. 비탄성 실행에서 절단과 수중 천정각 격자를 모두 생략하면 전 파장에서 반구당 96개 적분점을 사용한다. 직접 지정한 수중 적분 설정은 우선한다. 탄성 기본값은 종전과 같다.

`--inelastic cdom`, `--inelastic chl`, `--inelastic raman`, `--inelastic all`은 수중 입자 위상행렬의 방위각 적분점을 기본 9,600개로 고정한다. 여기 파장과 방출 파장, 기체흡수대 내부 계산에도 같은 격자를 사용한다. 기존 환경변수 `OCRT_WATER_VALUE_NPHI`를 명시하면 그 설정이 우선한다. 검증 장면의 113개 파장에서 19,500점 기준 수면 직상 라만 ΔRrs(I)의 최대 상대차는 0.01527%였다. `OCRT_WATER_VALUE_NPHI=0`은 기존의 파장별 자동 격자를 선택한다.

CDOM과 Chl을 각각 켜고 기준 장면의 7개 파장을 여기광부터 계산했다. 수면 직상 ΔLw의 9,600점 결과를 19,500점과 비교한 최대 상대차는 CDOM에서 I 0.00739%, Q 0.00861%, Chl에서 I 0.00274%, Q 0.00526%였다. 이 장면에서 U는 두 격자 모두 0이었다. 운영 기본값과 명시적 9,600점 계산은 42개 값(2개 성분 × 7개 파장 × I·Q·U)이 모두 일치했다. [형광 검증](../../../docs/validation/fluorescence_grid_2026-12-06/REVIEW_KO.md) · [격자별 수치](../../../docs/validation/fluorescence_grid_2026-12-06/grid_summary.csv)

네이티브 구성요소를 다시 빌드할 때는 기존 운영 C 빌드 뒤 `python tools/inelastic_worker/build_worker.py --core . --cc gcc`를 실행한다. 작업자 실행기의 입력 원본은 설치 디렉터리의 최신 C 소스다. Windows MinGW 또는 Linux의 GCC 및 Git이 필요하다. 출력 실행기의 이름은 Windows에서 `build/ocrt_inelastic_rt.exe`, Linux에서 `build/ocrt_inelastic_rt`다.

출력 파장은 330–1100 nm다. 330 nm 라만 출력은 내부의 291–304 nm를 사용한다. 330 nm 미만 여기광에서 수온 보정은 20°C 기준값을 사용하며, 식물플랑크톤 291–299 nm 흡수는 검토에서 사용한 300 nm 값이다. 검토한 여섯 기체 UV 연장과 식물플랑크톤 UV 표는 `inputs/inelastic_uv/`에 있다. 물 흡수표에 라만 손실이 포함된 것으로 계산한다. 아래 절에 강흡수대의 운영 적분과 지원 조건을 정리했다.

### 산소·수증기 강흡수대의 1 nm 출력

`--inelastic raman|cdom|chl|all`은 지원 대기에서 산소 B대 684–698 nm, A대 748–781 nm, 수증기 927–958 nm의 출력을 밴드 중심 ±0.5 nm로 적분한다. 새 실행 옵션은 필요 없다. 정수 중심 81개에 해당하며 범위 안의 소수 중심도 사용할 수 있다. 수면 직상 탄성 물이탈 복사휘도와 총 하향조도는 미세 흡수선에서 구한 태양 가중치와 대표 층별 광학두께를 사용한다. 물에서 생성된 비탄성 복사휘도는 폭 1 nm에서 0.25 nm 간격 Simpson 공식으로 적분한다. 각 Stokes 성분의 Rrs는 적분된 물이탈 복사휘도를 같은 창의 적분된 하향조도로 나눈 값이다. 이 정의는 평탄한 1 nm 응답을 사용한다. 개별 센서의 SRF에는 해당 센서 응답을 별도로 적용해야 한다.

산소 B·A대가 여기 영역에 들어오면 수중 여기광도 다시 적분한다. 수심별 PAR와 엽록소가 흡수한 광자 수에는 파장 가중치를, 라만 광원에는 편광 여기장을 적용한다. 출력 파장에서 B대와 수증기는 4개 구간에 각각 2개 그룹을, A대는 통상 2개 그룹을 사용한다. 761 nm는 SZA가 70°를 넘으면 4개 그룹을 사용한다. 소수 중심에서 이 선택은 760 < λ < 762 nm에 적용한다. 70°와 75° 사이의 전환점은 두 각도의 검증 결과로 정한 보수적 운영 규칙이다.

결과 CSV의 `gas_band_treatment`는 출력 밴드에 적용한 방법이다. `integrated_1nm`는 적분 적용, `native_zero_column`은 대상 기체량 0, `native_unsupported`는 요청 조건에 대응하는 분광자료가 없어 기존 계산 적용, `outside_band`는 대상 대역 밖을 뜻한다. 여기광에 적분한 파장 목록과 대기 조건별 안내는 진단 기록에 있다. `Ed_air`는 수면 직상 하향조도, `Lu_air_I/Q/U`는 비탄성 물이탈 복사휘도이며 밴드 안에서는 평균 분광량을 표시한다. 지원 밖의 강흡수대에서는 기존 Rrs 돌출이 다시 나타날 수 있다.

분광자료는 AFGL usstd76의 고도별 기압·온도·기체 분포를 사용한다. 산소는 표준 칼럼, 수증기는 표준 가강수량 약 1.42217 g/cm²에서 전체 창을 지원한다. 표준 가강수량의 절반·두 배인 경우에는 실제 선폭을 다시 계산한 935–936 nm를 지원한다. 사용자 지정 대기 프로파일이나 다른 대상 기체량으로 전환하면 해당 기체의 상태 표시를 확인한다. 고해상도 광학두께표와 태양광 가중치의 단위·출처·해시는 `../OCRT_Inelastic/data/gas_bands/spectra.json`에 있다.

검증 조건과 전체 결과는 공동 작업 폴더의 `docs/validation/gas_band_operational_2026-12-03/`에 있다. 기존 탄성 단독 실행과 Workbench는 이번 비탄성 밴드 적분의 적용 대상에서 제외된다.



## 2026-11-21 · 비탄성 산란 파장 계획

직접 실행용 C와 초분광 실행기에서 `--inelastic none|raman|cdom|chl|all`로 성분을 선택한다. 생략값은 `none`이다. `--plan-only`를 함께 지정하면 파장 계획을 표준 출력의 JSON으로 돌려준다. 선택한 성분, 요청 출력 수, 여기 파장 수, 추가되는 파장 수와 중복 제거 후 총수를 표준 오류로 한 번 안내한다. 실제 비탄성 전파는 후속 단계이며, 활성 성분을 지정한 일반 실행은 안내 후 오류 코드 2로 종료한다.

OCRT_C 디렉토리에서 CDOM이 있는 해수의 443 nm 라만 계획은 다음 명령으로 확인한다.

```powershell
.\build\ocrt.exe --surface ocean --water-model ocrt --ocrt-chl 0 --ocrt-tsm 0 --ocrt-adom440 0.1 --wind-speed 3 --sza 40 --wavelength 443 --inelastic raman --plan-only
```

같은 장면 조건에서 출력 파장 범위를 지정하려면 초분광 실행기의 기존 `--start`, `--stop`, `--step`을 쓴다. 비탄성 옵션은 장면 옵션을 구분하는 `--` 앞에 둔다. `--outdir`에는 기존 규칙대로 새 경로를 지정하며 미리보기는 출력 파일을 만들지 않는다.

```powershell
python scripts/run_hyperspectral.py --ocrt-root . --exe build/ocrt.exe --outdir results/preview --start 330 --stop 1100 --step 1 --inelastic all --plan-only -- --surface ocean --water-model ocrt --ocrt-chl 1 --ocrt-tsm 0 --ocrt-adom440 0.1 --wind-speed 3 --sza 40
```

| JSON 필드 | 의미 |
|---|---|
| `output_nm` | 사용자가 요청한 출력 파장 |
| `excitation_nm` | 선택한 성분을 합한 1 nm 여기 파장 |
| `additional_nm` | 요청 출력 외에 추가되는 여기 파장 |
| `elastic_solve_nm` | 동일 장면에서 한 번씩 풀어야 할 출력과 여기 파장의 합집합 |
| `rt_executed`, `input_coverage` | 미리보기에서는 각각 `false`, `unchecked` |

물 라만은 각 출력 파장에서 독립 모듈의 유한 Raman shift 범위를 역산하여 양끝을 감싸는 1 nm 노드를 포함한다. CDOM은 330–490 nm, 엽록소는 370–700 nm를 포함한다. 443 nm 라만의 경우 375–397 nm의 23개 파장이 추가되어 총 24개다. 330–1100 nm의 771개 출력을 모두 요청하고 세 성분을 켜면 여기 564개(291–854 nm), 출력 외에 39개(291–329 nm), 총 810개다. 계획은 필요한 파장을 기록하며, 각 파장의 수심별 광장 계산 및 장면별 입력 자료 검증은 후속 단계에 속한다.

아래 2026-11-11 기록의 비탄성 옵션 예약 설명은 당시 탄성 실행기의 동작을 기술한다.

## English

### Scope

`scripts/run_hyperspectral.py` adds a command-line driver that evaluates the existing OCRT C engine on a wavelength grid for one fixed scene. It uses native angular-grid calculations at each wavelength and collects the spectral results. The C command-line parser and Workbench GUI are unchanged.

This is an **elastic hyperspectral calculation path**. Raman, chlorophyll-a fluorescence, CDOM fluorescence, their internal excitation-field LUTs, and spectral response function (SRF) convolution are **not implemented** by this driver. The development policy is to support future inelastic calculations only through hyperspectral mode. Selecting an unimplemented inelastic process fails explicitly; it never falls back to an elastic result labelled as inelastic.

### What existed before

Repository-relative evidence distinguishes spectral input coverage from completed spectral RT calculations:

| Evidence | Verified meaning |
|---|---|
| `code/campaign_runner/matrices/PURE_RAYLEIGH_15RUN_MATRIX.csv` | Five Rayleigh wavelengths: **412, 555, 667, 748, 865 nm**, each at SZA **25, 50, 75 degrees**: 15 runs. |
| `code/campaign_runner/TEST_RESULTS/PURE_RAYLEIGH_RUN_SUMMARY.json` | Stored campaign summary: **15 selected, 15 successful or reused, 0 failures, PASS**. This is historical evidence, not a new validation run. |
| `docs/manual/examples/make_c_luts.py` | A pre-existing external driver repeats independent single-wavelength C calls for a supplied wavelength list; its default list is **443, 555 nm**. |
| `docs/manual/latex/ko/06_python_batch.tex` | The documented Python Rayleigh example uses **443, 555, 865 nm**. |
| `docs/status/OCRT_MIGRATION_STATUS_2026-08-23.md` | **330–1100 nm at 1 nm spacing, 771 wavelengths**, describes the FR631 optical-property input tables. It does not establish that a 771-wavelength Rayleigh RT LUT was generated. |

These records show selected-band Rayleigh calculations. A previous continuous hyperspectral Rayleigh production run was not established by the inspected records.

### Command-line interface

Required options:

- `--ocrt-root`: engine directory containing `src/` and `inputs/`.
- `--exe`: existing C executable to run. Use an explicit absolute path to select the intended build.
- `--outdir`: destination for this calculation.
- `--start`, `--stop`, `--step`: output wavelength grid in **nm**.

Optional options:

- `--threads`: OpenMP threads per engine process; default **1**.
- `--workers`: concurrent independent C processes; default **1**. For native single-wavelength LUTs, use process workers to parallelize wavelengths; setting OpenMP threads alone does not create wavelength parallelism.
- `--raa-max`: optional inclusive maximum RAA in the combined output, e.g. **180**. Every raw native 0–360-degree grid is still calculated and validated; this filters output only and does not halve solve time.
- `--timeout`: time limit per engine invocation.
- `--plan-only`: prepare the calculation plan without running the engine.
- `--inelastic none|raman|chl|cdom|all`: only **`none`** is implemented. Other choices are rejected explicitly.

Place native engine options after `--`. Use them to define the fixed scene, including `--sza`, `--surface`, and angular-grid settings. The driver owns the wavelength sweep; do not supply a second native wavelength or batch sweep.

For example, run three Rayleigh wavelengths, **440, 441, 442 nm**, over a coarse angular grid:

```powershell
python scripts/run_hyperspectral.py `
  --ocrt-root "D:\Claud_Cowork\OCRT\OCRT-Workbench\code\OCRT_C" `
  --exe "D:\Claud_Cowork\OCRT\OCRT-Workbench\code\OCRT_C\build\ocrt.exe" `
  --outdir "results\rayleigh_440_442" `
  --start 440 --stop 442 --step 1 --threads 1 --inelastic none `
  -- --sza 40 --surface black --pressure 1013.25 `
  --lut-vza-step 30 --lut-vza-max 60 --lut-raa-step 90 `
  --gas-column-h2o 0 --gas-column-o3 0 --gas-column-no2 0 `
  --gas-column-o2 0 --gas-column-co2 0 --gas-column-ch4 0
```

Run this example from the directory containing `scripts/`. Add `--plan-only` before `--` to inspect the plan first. The explicit Workbench path is an example of engine selection; the driver does not modify or rebuild that engine. This example uses a black lower boundary, with no aerosol options and all six gas columns zero. It is a small execution check, not a production-resolution or convergence recommendation.

The grid includes both endpoints, must contain at least two wavelengths, and must stay within 330–1100 nm. The stop must be exactly reachable using the specified step. Wavelength precision is limited to 0.001 nm by the current C CSV writer. `--plan-only` prints JSON to standard output without creating files or invoking the engine. A real run requires a new output directory and produces:

- `manifest.json`: selected engine hash, source snapshot hash (not proof of binary provenance), commands, settings, and per-wavelength completion/failure records at start and finish.
- `events.jsonl` and `progress.json`: current job status while a parallel run is active, without rewriting the entire manifest after every job.
- `wavelengths/*.csv` and `logs/*`: native outputs and raw execution logs.
- `spectral_lut.csv`: the combined spectrum, published only after all wavelengths pass schema, geometry, wavelength, finite-value and, where available, water-convergence checks.

Set `--workers 8 --threads 1` to run eight independent wavelength jobs on CPU. Avoid oversubscribing the machine with workers times threads. Existing results are never silently resumed or overwritten. A failed run stops submission of new jobs, waits for active jobs to finish or time out, retains diagnostic outputs, and does not publish a completed combined spectrum. Ctrl+C also waits for active jobs; choose an appropriate per-job `--timeout`.

### Verification on 2026-11-11

`tests/test_hyperspectral.py`: **10 tests passed** using Python 3.13.9 and the existing Windows Workbench C executable, including the parallel update. Native cases included Rayleigh at 440/441/442 nm with two workers and RAA <= 180 (27 combined angular rows, 36 raw rows, including a Korean/space-containing output path), and pure water at 555/556 nm (132 combined rows, including the ocean-specific RAA rounding rule). Every selected output field matched separate direct invocations of the same executable. Tests also covered decimal grids, input/mode rejection, missing or wrong output fields, water nonconvergence, output overwrite prevention, and parallel timeout failure records.

The 330–1100 nm, 1 nm grid was checked for 771 wavelength entries; a full 771-wavelength production calculation was not run. No C source or executable was changed. These tests validate the driver and consistency with the selected binary, not the physical accuracy of a new solver or the source/binary correspondence of that pre-existing build.

To repeat native tests from `code/OCRT_C` in PowerShell:

```powershell
$env:OCRT_TEST_ROOT = "D:\Claud_Cowork\OCRT\OCRT-Workbench\code\OCRT_C"
$env:OCRT_TEST_EXE = "$env:OCRT_TEST_ROOT\build\ocrt.exe"
python -m unittest discover -s tests -p test_hyperspectral.py -v
```

### Scientific interpretation and future work

Output wavelength sampling does not by itself establish effective spectral resolution or convergence. The engine's optical-property data and numerical settings still determine the calculation's capabilities.

The outputs retain the engine's existing reflectance definitions and normalization. They are **not automatically absolute spectral radiance** and are not SRF-integrated sensor bands. Future band integration must identify the output quantity, apply the appropriate solar-spectrum weighting and normalization, and use the instrument SRF consistently. Averaging normalized reflectance with the SRF alone is not a general substitute for integrating spectral radiance.

Future inelastic support requires a separate excitation wavelength grid, depth-resolved excitation fields, Raman/fluorescence volume sources, and their propagation at emission wavelengths. Simply collecting monochromatic output CSVs does not provide those internal fields. The implementation must also check excitation-data coverage and preserve a common physical depth coordinate across wavelengths.

## 한국어

### 범위

`scripts/run_hyperspectral.py`는 동일한 장면 조건에서 기존 OCRT C 엔진을 파장 격자별로 실행하는 명령행 도구다. 각 파장에서는 엔진의 기존 각도 격자 계산을 사용하고 분광 결과를 모은다. **C 명령행 파서와 Workbench 화면은 변경하지 않는다.**

이번 기능은 **탄성 초분광 계산 경로**다. Raman, 엽록소 형광, CDOM 형광, 이를 위한 내부 여기장 LUT 및 SRF 적분은 **아직 구현하지 않았다**. 향후 비탄성산란은 초분광 모드에서만 지원한다는 개발 원칙을 적용한다. 구현되지 않은 비탄성 과정을 선택하면 명확한 오류로 중단하며, 탄성 결과를 비탄성 결과처럼 내보내지 않는다.

### 기존 Rayleigh 계산과의 관계

위 표의 저장소 기록에서 확인되는 과거 Rayleigh campaign은 **412, 555, 667, 748, 865 nm의 5밴드 × SZA 25, 50, 75도의 15회 실행**이다. 저장된 요약에는 **15개 성공 또는 재사용, 실패 0, PASS**가 기록되어 있다. 이는 과거 기록이며 이번에 다시 실행한 검증을 뜻하지 않는다.

기존 `make_c_luts.py`는 파장 목록을 받아 단색 계산을 반복할 수 있었지만 기본값은 443·555 nm였다. Python Rayleigh 매뉴얼 예제도 443·555·865 nm의 선택 밴드 계산이다. **330–1100 nm, 1 nm 간격, 771파장이라는 기존 규격은 FR631 입력 광학표의 범위이며, 동일 범위의 Rayleigh 복사전달 LUT를 실제로 생성했다는 증거가 아니다.** 확인한 기록에서는 연속 초분광 Rayleigh 생산 실행을 찾지 못했다.

### 사용법

필수 옵션은 엔진 폴더 `--ocrt-root`, 실행파일 `--exe`, 출력 폴더 `--outdir`, 파장 범위·간격 `--start`, `--stop`, `--step`이다. 파장 단위는 **nm**다. 실행파일은 의도한 빌드를 명확히 선택하도록 절대 경로로 지정하는 것이 좋다.

`--threads`는 엔진 프로세스당 OpenMP 스레드 수이며 기본값은 1이다. `--timeout`은 파장별 실행 제한시간, `--plan-only`는 엔진 실행 없이 계획만 준비하는 옵션이다. `--inelastic`은 `none`, `raman`, `chl`, `cdom`, `all`을 구분하지만 **현재 실행 가능한 값은 `none`뿐**이다.

`--workers`는 동시에 실행할 독립 C 프로세스 수다. `--workers 8 --threads 1`이면 파장 8개를 동시에 계산한다. 기존 단색 LUT에 `--threads`만 늘리는 것으로 파장 병렬화가 되지는 않는다. `--raa-max 180`은 최종 통합 출력에서 RAA 0–180도만 남긴다. 원본 각도 격자는 모두 계산·검증하므로 계산시간이 절반으로 줄어드는 옵션은 아니다.

`--` 뒤에는 `--sza`, `--surface`, 각도 격자 등 기존 엔진의 장면 조건을 지정한다. 파장 반복은 도구가 관리하므로 별도의 단일 파장이나 배치 반복 옵션을 중복 지정하지 않는다. 위 PowerShell 예제는 검은 하부 경계에서 기체흡수·에어로졸 없이 **440–442 nm, 1 nm 간격의 3파장 Rayleigh 계산**을 수행한다. `--` 앞에 `--plan-only`를 추가하면 계획을 먼저 확인할 수 있다. 작은 실행 확인용 격자이며 생산용 해상도나 수렴 기준을 제안하는 예제는 아니다.

시작·끝을 모두 포함하는 격자이며 330–1100 nm 안에서 최소 2파장이어야 한다. 끝 파장은 지정 간격으로 정확히 도달해야 하며, 현재 CSV 정밀도에 따라 0.001 nm보다 세밀한 지정은 거부한다. `--plan-only`는 화면에 JSON 계획만 출력하며 파일을 만들거나 엔진을 실행하지 않는다.

실행 결과는 새 폴더의 `manifest.json`, `wavelengths/*.csv`, `logs/*`에 기록한다. 실행 중 상태는 `events.jsonl`과 `progress.json`에 기록하고 모든 파장의 출력 검사가 통과하면 `spectral_lut.csv`를 생성한다. 기존 결과를 자동 재사용하거나 덮어쓰지 않는다. 실패 또는 Ctrl+C 이후에는 새 작업 제출을 중단하고 이미 실행 중인 작업의 완료 또는 시간 초과를 기다린다.

**2026-11-11 검증:** 병렬 기능 추가 후에도 시험 10개 통과. Rayleigh 440/441/442 nm를 2개 작업으로 병렬 실행하고 RAA 0–180도만 선택한 27개 행(원본 36행), 순수 해수 555/556 nm의 132개 행을 각각 직접 실행한 결과와 비교해 모든 선택 출력 필드가 일치했다. 한글·공백 경로, 해양 RAA 격자 반올림, 잘못된 입력·출력·수렴 상태, 덮어쓰기 방지 및 병렬 시간 초과도 검사했다. 771파장 격자 생성은 검증했지만 전체 771파장 생산 계산을 수행한 것은 아니다. 기존 C 소스와 실행파일은 변경하지 않았다.

### 결과 해석과 후속 구현

1 nm 간격의 출력만으로 1 nm의 유효 분광 해상도나 수치 수렴이 보장되지는 않는다. 입력 광학자료와 엔진의 수치 설정을 함께 확인해야 한다.

결과는 기존 엔진의 반사도 정의·정규화를 유지한다. **절대 분광 복사휘도나 SRF가 적용된 센서 밴드 결과로 자동 변환되지 않는다.** 향후 SRF 적분에서는 출력 물리량을 구분하고 태양 스펙트럼 가중과 정규화를 일관되게 적용해야 한다. 정규화된 반사도를 SRF만으로 평균하는 방법을 분광 복사휘도 적분과 항상 같다고 취급하면 안 된다.

비탄성산란을 구현하려면 별도의 여기 파장 격자, 깊이별 여기 복사장, Raman·형광 체적 광원, 방출 파장에서의 전달 계산이 추가되어야 한다. 최종 단색 CSV를 모으는 것만으로 필요한 내부 여기장이 확보되지는 않는다. 여기 파장의 입력자료 범위와 파장 간 공통 물리 수심 좌표도 검증해야 한다.
