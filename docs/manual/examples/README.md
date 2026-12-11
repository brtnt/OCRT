# C lookup-table examples

## Standard 350–1100 nm full-direction Rayleigh LUT

The default `standard` profile of [rayleigh_hyperspectral.py](rayleigh_hyperspectral.py) computes top-of-atmosphere I, Q and U over a black Fresnel ocean with the default 40-layer IPSS calculation. The full-direction (FD) grid comprises 751 wavelengths × 35 solar zenith angles (SZA) × 5 wind speeds × 33 viewing zenith angles (VZA) × 37 relative azimuth angles (RAA). Only the O₃ and H₂O columns are zeroed. NO₂ is retained. Each 1 nm cell in the O₂ A and B bands is resolved with seven representative wavelengths. [Simulation conditions, units and validation](RAYLEIGH_LUT_350_1100_EN.md)

From the repository root, preview the plan, build the FD worker on first use, start the calculation, and inspect progress:

```powershell
python docs/manual/examples/rayleigh_hyperspectral.py
python code/OCRT_C/tools/rayleigh_fd/build_worker.py --cc gcc --jobs 8
python docs/manual/examples/rayleigh_hyperspectral.py --run --outdir task/rayleigh_fd_standard
python docs/manual/examples/rayleigh_hyperspectral.py --status --outdir task/rayleigh_fd_standard
```

The result is `task/rayleigh_fd_standard/rayleigh_fd.nc`. Each combination of wavelength, SZA and wind is an independent job. Restart an interrupted run with the same inputs and output directory. To reproduce the 12-view CSV and synthetic sensor-response example, use the `r38` profile below.

## Small C LUT examples

[make_c_luts.py](make_c_luts.py) uses the Python 3 standard library to invoke a compiled OCRT C executable. The solver for these examples is OCRT C. Run `python make_c_luts.py --help` from the script's directory for the full option list. The small default grid is intended for testing. For `simulation`, the current ocean output array permits at most 512 RAA samples. This limits azimuth sampling and is independent of the internal Fourier order.

From the repository root, generate a plan:

```bash
python3 docs/manual/examples/make_c_luts.py rayleigh \
  --ocrt-root code/OCRT_C --exe code/OCRT_C/build/ocrt \
  --outdir task/rayleigh_demo
```

Inspect `jobs.csv` and `manifest.json`. Repeat with `--run` to calculate. The plan invokes only `--version` to identify the executable. On Windows use `python` and the Windows executable, e.g. `code/OCRT_C/build/ocrt_x86-64-v3.exe`.

| Option | Meaning and default |
|---|---|
| `rayleigh` / `simulation` | Required positional choice. Rayleigh with a sea surface, or coupled-ocean simulation with CDOM. |
| `--ocrt-root`, `--exe`, `--outdir` | Required C working directory, executable and output directory. Relative CLI paths resolve from the invocation directory. |
| `--wavelengths` | Comma-separated wavelengths in nm, default `443,555`. |
| `--szas` | Comma-separated SZA values in degrees, default `30`. |
| `--pressures` | Comma-separated pressures in hPa, default `1013.25`. |
| `--winds` | Comma-separated wind speeds in m/s, default `5`. |
| `--aods` | AOD at 555 nm for `simulation`, default `0`. A positive value requires `--mie`. |
| `--adom440` | CDOM absorption at 440 nm for `simulation` (m⁻¹), default `0.1`. Chl and TSM are fixed at zero. |
| `--mie` | Aerosol file. Relative paths resolve from the C working directory. |
| `--vza-step`, `--vza-max`, `--raa-step` | Angles in degrees, defaults `30`, `60`, `90`. Choose a VZA step that divides the maximum VZA and an RAA step that divides 360°. |
| `--pssa` | Use IPSS for `rayleigh`. This option is unavailable for the coupled ocean. |
| `--include-direct-glint` | Include direct sunglint for `rayleigh`. The default separates it. In `simulation` the ocean-grid TOA result excludes that direct term and the CSV does not record it separately. |
| `--gas-off` | Set all six gas columns to zero for `simulation`. The `rayleigh` mode of this small example tool always sets all six to zero. |
| `--threads` | OpenMP threads per process, default `1`. Cases run sequentially. |
| `--timeout` | Seconds per case, default `900`. |
| `--run` | Calculate the plan. Stops if a case CSV already exists. |

Each case saves a CSV and separate stdout and stderr logs. The tool checks row counts, finite primary observables and the ocean convergence flag. Assess convergence accuracy and I/Q/U symmetry separately. Use `T_up_rt_valid` to assess the upward transmission ratio. Start a failed run in a fresh output directory. The tool inherits `OCRT_*` environment variables and records them in the manifest, so check for experimental settings in the shell.

`jobs.csv` describes this tool's plan. For exact C arguments, see `argv` in `manifest.json`. The CLI's `--batch` and `--batch-full-grid` use different schemas. Record the source commit and input hashes alongside the executable hash when reproducing a run.

## R38 12-view Rayleigh LUT and sensor response

The `r38` profile computes top-of-atmosphere polarized reflectance from 350 to 1100 nm at 1 nm spacing for the surface and geometry of manual recipe R38. From the repository root, preview the plan with the first command and run it with the second. The technical guide describes the atmosphere, boundary, geometry, oxygen quadrature, units and validation criteria. [Simulation conditions and methods](RAYLEIGH_LUT_350_1100_EN.md)

```powershell
python docs/manual/examples/rayleigh_hyperspectral.py --profile r38
python docs/manual/examples/rayleigh_hyperspectral.py --profile r38 --run --workers 8
```

| Setting | R38 profile defaults |
|---|---|
| Atmosphere and surface | Rayleigh scattering with the US62 vertical distribution at 1013.25 hPa and no aerosol. Black Fresnel ocean, 5 m/s wind, refractive index 1.34. |
| Gases | O₃ and H₂O are set to zero. O₂, NO₂, CO₂ and CH₄ use the distributed `usstd76` absorbing-gas profile. |
| Geometry | SZA 40°, VZA 0°, 30°, 60° and RAA 0°, 90°, 180°, 270°. Direct glint is separated. Diffuse reflection at the surface is included. |
| Samples | 751 wavelengths, including both endpoints, × 12 views = 9,012 rows. |
| Spectral treatment | Each 1 nm cell in the O₂ B band (684–698 nm) and A band (748–781 nm) resolves oxygen lines and transmission windows. Other wavelengths use the native elastic monochromatic calculation. |

**The TOA results are saved in `task/rayleigh_350_1100_o2_resolved/toa_rayleigh.csv`.** In the oxygen bands, `rho_I/Q/U` is reflectance weighted by solar spectral irradiance, and `Ltoa_I/Q/U_W_m2_sr` is radiance integrated over a 1 nm cell. `spectral_treatment` identifies each wavelength's treatment. `rayleigh_band_manifest.json` records geometry, quadrature groups and vertical grid, and hashes of the executables, inputs and outputs. The default instrument response is flat over the 1 nm cell.

This example needs Python 3, NumPy, an OCRT C executable and the elastic oxygen-band worker `ocrt_rayleigh_band_rt`. After the normal C build, run the following from the repository root to build the Windows worker. On Linux omit `.exe` from the output name. The worker shares the validated radiative-transfer sources. The package includes the gas profiles, high-resolution oxygen tables and TSIS solar spectrum.

```powershell
python code/OCRT_C/tools/inelastic_worker/build_worker.py --core code/OCRT_C --cc gcc --output code/OCRT_C/build/ocrt_rayleigh_band_rt.exe
```

- Use `--profile r38 --mean-cross-sections --run` for the original 1 nm mean-cross-section calculation and the original irradiance/transmittance diagnostic CSV. Use `--profile r38 --gas-free --run` for the original R38 experiment with all six gas columns at zero. [Mean-cross-section vertical-grid validation (Korean)](../../validation/rayleigh_o2_761_2026-12-09/REVIEW_KO.md)
- To reuse a completed mean-cross-section result for the same scene, pass the directory containing the complete `manifest.json` and `spectral_lut.csv` to `--reuse-mean-dir`, and a fresh output directory to `--outdir`. Choose the native and oxygen-band executables with `--exe` and `--band-worker`.
- After an interruption during the oxygen-band calculation, run the same command with the same output directory. The program checks geometry, grids, executables and the hashes of the inputs and computation code before resuming at the last completed wavelength. The final product is written once all 751 wavelengths are complete.
- Use `--groups` and `--band-layers` for convergence studies of the oxygen quadrature and vertical grid. Coarse vertical grids can bias scattering in the uppermost layer. [Validation against direct line calculations (Korean)](../../validation/rayleigh_o2_spectral_response_2026-12-09/REVIEW_KO.md)

### Apply a sensor spectral response

Provide the completed TOA output directory and a sensor energy-response CSV to [rayleigh_sensor_band.py](rayleigh_sensor_band.py). The two columns are `wavelength_nm` (vacuum nm, ascending) and `response` (nonnegative relative energy response). The response is interpolated linearly between samples and is zero outside the table. Its nonzero support must lie within 349.5–1100.5 nm. Convert a photon-response table to energy response according to the manufacturer's convention before passing it to the program.

```powershell
python docs/manual/examples/rayleigh_sensor_band.py --lut-dir task/rayleigh_350_1100_o2_resolved --srf sensor_srf.csv --output task/sensor_toa.csv
```

Inside the oxygen bands, the supplied sensor response weights the fine wavelengths in a new radiative-transfer quadrature. Elsewhere the program uses the existing 1 nm cell reflectances and integrates the product of TSIS irradiance and the linear response. Outputs are response-normalized radiance (W m⁻² sr⁻¹ nm⁻¹), solar-irradiance-normalized TOA reflectance, and DoLP computed from the integrated I, Q and U. [Synthetic sensor response for validation](../../validation/rayleigh_o2_spectral_response_2026-12-09/sensor_test_response.csv)

## Ten core worked examples

[run_recipes.py](run_recipes.py) uses the Python standard library to select, plan and run the retained Appendix C examples with the native C solver. [recipe_catalog.json](recipe_catalog.json) contains the corresponding C arguments. `--select all` covers R01, R02, R07, R21, R26, R28, R36, R38, R39 and R40: ten recipes and thirteen C invocations. Edit the English and Korean LaTeX cookbook chapters (`latex/en/09_cookbook.tex` and `latex/ko/09_cookbook.tex` under the manual directory) when changing the instructions, and update the catalogue if a command changes. The other 30 candidates are documented in the [review record](../review/README.md) and cannot be selected in the current catalogue.

From the repository root:

```bash
python3 docs/manual/examples/run_recipes.py --list
python3 docs/manual/examples/run_recipes.py \
  --select R01,R02,R07,R38 \
  --ocrt-root code/OCRT_C --exe code/OCRT_C/build/ocrt \
  --outdir task/cookbook_selected --threads 1 --timeout 900
```

Planning does not call the executable. Inspect `manifest.json`, then repeat with `--run`. On Windows use `python` and the Windows executable path. The runner requires neither a Bash array nor redirection.

| Option | Behavior |
|---|---|
| `--list` | List IDs, groups and English titles. No path arguments are needed. |
| `--select` | Comma-separated IDs or `all`, default `all`. |
| `--group` | Comma-separated selection from `geometry`, `rayleigh`, `aerosol`, `ocean` and `workflow`. Applied as an intersection with `--select`. |
| `--ocrt-root` | C working directory, normally `code/OCRT_C`. |
| `--exe` | Built C executable. |
| `--outdir` | Fresh output directory or the directory of an identical unexecuted plan. |
| `--timeout` | Seconds per C invocation, default 900. |
| `--threads` | OpenMP threads per C process, default 1. Cases run sequentially. |
| `--run` | Execute after preflight checks for required data and existing files. |

Relative CLI paths resolve from the invocation directory. Catalogue input paths resolve from the C working directory, and `{out}` expands to the absolute output directory. R39 generates a native UTF-8 batch input without a byte-order mark. Batch output paths cannot contain commas, quotes or newlines. Missing required data are listed before execution.

The runner clears inherited `OCRT_*` settings and enables the documented per-case values. The manifest records the documented source commit, executable/input/catalogue hashes, complete arguments, environment, timing, exit code and check results. Use a fresh output directory after any execution. Existing stdout, stderr and CSV files are preserved, and a partially executed directory cannot be resumed.

The basic checks cover finite primary observables, grid dimensions and angles, and convergence flags. For atmospheric single-text output, `conv` aggregates Fourier SOS convergence. For coupled-ocean single-text output it describes convergence of the returned water solve. Ocean CSVs use `water_converged`. Invalid upward transmittance (`T_up_rt_valid=0`) is recorded separately. These checks do not establish production accuracy. The [current verification summary](verification_core_examples.json) contains the thirteen retained invocations from 2026-09-11. The [review archive](../review/recipes_2026-09-12/verification_40_2026-09-11.json) preserves the original 40 recipes and 49 invocations, including the strong gas-absorption vertical-grid sensitivity diagnostics.

---

## 한국어 설명

**C LUT 예시 도구**

### 350–1100 nm 기본 Rayleigh FD LUT

[`rayleigh_hyperspectral.py`](rayleigh_hyperspectral.py)의 기본 프로파일은 `standard`다. 40층 기본 IPSS로 검은 Fresnel 해면 위 TOA I·Q·U를 계산한다. FD 격자는 751파장 × 35 SZA × 5풍속 × 33 VZA × 37 RAA다. O₃·H₂O만 0으로 두고 NO₂를 유지하며, 산소 A·B 대역의 각 1 nm 창에서 대표 파장 7개를 푼다. [시뮬레이션 조건·단위·검증](RAYLEIGH_LUT_350_1100_KO.md)

저장소 최상위에서 첫 명령으로 계획을 확인한다. 처음 사용할 때 FD 실행기를 빌드한 다음 두 번째 Python 예제 명령으로 전체 계산을 시작한다.

```powershell
python docs/manual/examples/rayleigh_hyperspectral.py
python code/OCRT_C/tools/rayleigh_fd/build_worker.py --cc gcc --jobs 8
python docs/manual/examples/rayleigh_hyperspectral.py --run --outdir task/rayleigh_fd_standard
python docs/manual/examples/rayleigh_hyperspectral.py --status --outdir task/rayleigh_fd_standard
```

결과는 `task/rayleigh_fd_standard/rayleigh_fd.nc`에 저장된다. 각 파장·태양천정각·풍속 작업은 독립적으로 실행된다. 중단한 작업은 같은 입력과 출력 폴더로 재개할 수 있다. 12방향 CSV와 합성 센서 응답을 재현할 때는 아래의 `r38` 프로파일을 사용한다.

### 소규모 C LUT 예시

[make_c_luts.py](make_c_luts.py)는 **Python 표준 라이브러리로 C 실행 파일을 호출**한다. OCRT Python 물리 구현을 실행하는 도구가 아니다. 설치된 Python 3과 빌드된 OCRT C가 필요하다.

전체 옵션은 `python make_c_luts.py --help`로 본다. 기본 격자는 테스트용으로 작다. 생산 정확도나 최적 격자를 뜻하지 않는다.

현재 해양 출력기의 배열 크기에 맞춰 simulation의 RAA 표본은 512개 이하로 제한한다. 이 제약은 방위각 간격과 관련되며 내부 Fourier 차수와는 다르다.

저장소 최상위에서 먼저 계획을 만든다.

```bash
python3 docs/manual/examples/make_c_luts.py rayleigh \
  --ocrt-root code/OCRT_C --exe code/OCRT_C/build/ocrt \
  --outdir task/rayleigh_demo
```

생성된 `jobs.csv`와 `manifest.json`을 확인한 뒤 같은 명령에 `--run`을 붙인다. `--run` 없이도 버전 확인을 위해 `--version`만 호출하지만 복사전달 계산은 수행하지 않는다. Windows는 `python3` 대신 `python`, 실행 파일은 `code/OCRT_C/build/ocrt_x86-64-v3.exe`를 사용한다.

| 옵션 | 의미·기본값 |
|---|---|
| `rayleigh` / `simulation` | 필수 위치 인자. 해면 포함 Rayleigh / 결합 해양 CDOM 모의자료 |
| `--ocrt-root`, `--exe`, `--outdir` | 필수. C 작업 폴더, 실행 파일, 결과 폴더. 상대 경로는 호출 당시 폴더 기준 |
| `--wavelengths` | 쉼표 구분 nm, 기본 `443,555` |
| `--szas` | 쉼표 구분 도, 기본 `30` |
| `--pressures` | 쉼표 구분 hPa, 기본 `1013.25` |
| `--winds` | 쉼표 구분 m/s, 기본 `5` |
| `--aods` | simulation의 AOD555, 기본 `0`; 양수에는 `--mie` 필수 |
| `--adom440` | simulation의 aDOM440(m⁻¹), 기본 `0.1`; Chl/TSM은 이 도구에서 0 고정 |
| `--mie` | 에어로졸 파일. 상대 경로는 C 작업 폴더 기준 |
| `--vza-step`, `--vza-max`, `--raa-step` | 도 단위, 기본 `30`, `60`, `90`; VZA 간격은 최대각을, RAA 간격은 360을 정확하게 나누도록 선택 |
| `--pssa` | rayleigh에 IPSS 적용. 결합 해양에는 사용 불가 |
| `--include-direct-glint` | rayleigh의 직달 선글린트 포함. 기본은 decouple. simulation의 해양 격자 TOA는 직달 선글린트가 분리된 값이며 해당 항은 CSV에 별도 기록되지 않음 |
| `--gas-off` | simulation의 6기체 총량을 0으로 설정. rayleigh는 항상 0 |
| `--threads` | 각 프로세스 OMP 스레드 수, 기본 `1`; 사례는 순차 실행 |
| `--timeout` | 사례당 제한 초, 기본 `900` |
| `--run` | 실제 계산. 기존 사례 CSV가 있으면 덮어쓰지 않고 종료 |

각 사례는 CSV, 표준출력, 표준에러 로그를 저장한다. 행 수·주요 관측량의 유한수·해수 수렴 플래그를 검사하지만 수렴 정확도나 I/Q/U 대칭까지 자동 보장하지 않는다. 상향 전달비의 유효성은 사용자가 `T_up_rt_valid`로 확인한다. 실패한 폴더를 그대로 재개하지 않으며 새 폴더를 사용한다. 외부에서 설정한 `OCRT_*` 환경변수는 상속되고 manifest에 기록되므로, 진단·실험 변수가 켜진 셸인지 확인한다.

`jobs.csv`는 **이 도구의 계획표**이며 C의 `--batch` 또는 `--batch-full-grid` 입력 형식이 아니다. 전체 C 인자 배열은 `manifest.json`의 `argv`에 있다. 실행 파일 해시 외에도 사용 소스 커밋과 입력 자료 해시는 따로 보관한다.

### R38 12방향 Rayleigh LUT와 센서 응답

[시뮬레이션 조건 기술 문서](RAYLEIGH_LUT_350_1100_KO.md)에서 대기·해면·기하 설정, 산소밴드 적분식, 출력 단위와 검증 기준을 확인할 수 있다.

같은 실행기에 `--profile r38`을 지정하면 매뉴얼 R38의 해면과 기하에서 350–1100 nm의 대기상단 편광 반사도를 1 nm 간격으로 계산한다. 저장소 최상위에서 아래 명령을 실행한다. 첫 줄은 계획 확인, 둘째 줄은 실제 계산이다.

```powershell
python docs/manual/examples/rayleigh_hyperspectral.py --profile r38
python docs/manual/examples/rayleigh_hyperspectral.py --profile r38 --run --workers 8
```

| 항목 | R38 프로파일 기본값 |
|---|---|
| 대기와 해면 | US62 고도분포의 Rayleigh 산란, 1013.25 hPa, 에어로졸 없음. 검은 Fresnel 해면, 풍속 5 m/s, 굴절률 1.34 |
| 기체 | O₃·H₂O는 0. O₂·NO₂·CO₂·CH₄는 배포된 `usstd76` 흡수기체 프로파일을 사용한다. |
| 기하 | SZA 40°, VZA 0·30·60°, RAA 0·90·180·270°. 직달 선글린트는 분리하고 확산광의 해면 반사는 포함한다. |
| 표본 | 양 끝을 포함한 751개 파장 × 12개 관측 방향 = 9,012행 |
| 분광 처리 | 산소 B밴드 684–698 nm와 A밴드 748–781 nm는 1 nm 창 내부의 산소선과 투과창을 분리해 계산한다. 다른 파장은 기존 탄성 단색 계산을 사용한다. |

**TOA 결과는 `task/rayleigh_350_1100_o2_resolved/toa_rayleigh.csv`에 저장된다.** 산소밴드 안에서 `rho_I/Q/U`는 태양 분광조도 가중 반사도이며, `Ltoa_I/Q/U_W_m2_sr`는 1 nm 폭으로 적분한 복사휘도다. `spectral_treatment`에 각 파장의 처리 방식이 표시된다. `rayleigh_band_manifest.json`에는 기하, 사용한 적분점·수직격자, 실행기·입력 자료와 출력 파일의 해시가 기록된다. 기기 응답을 따로 지정하지 않으면 폭 1 nm의 평탄한 응답을 사용한다.

이 예제에는 Python 3, NumPy, OCRT C 실행기와 탄성 산소밴드 실행기 `ocrt_rayleigh_band_rt`가 필요하다. 소스에서 설치할 때는 기존 C 빌드 후 저장소 최상위에서 다음 명령으로 Windows 실행기를 만든다. Linux에서는 출력 이름에서 `.exe`를 생략한다. 이 실행기는 기존에 검증된 복사전달 소스를 공유한다. 기체 프로파일, 고해상도 산소 표, TSIS 태양 분광표는 패키지에 있다.

```powershell
python code/OCRT_C/tools/inelastic_worker/build_worker.py --core code/OCRT_C --cc gcc --output code/OCRT_C/build/ocrt_rayleigh_band_rt.exe
```

- 이전의 **1 nm 평균 단면적** 계산과 기존 조도·투과율 진단 CSV는 `--profile r38 --mean-cross-sections --run`으로 생성한다. 원래 R38의 6기체 무흡수 계산은 `--profile r38 --gas-free --run`을 사용한다. [평균 단면적 모델의 수직격자 검증](../../validation/rayleigh_o2_761_2026-12-09/REVIEW_KO.md)
- 기존 장면의 평균 단면적 결과를 재사용하려면 완전한 `manifest.json`과 `spectral_lut.csv`가 있는 폴더를 `--reuse-mean-dir`에 지정하고 `--outdir`에는 새 결과 폴더를 지정한다. `--exe`와 `--band-worker`로 각각 실행기를 선택할 수 있다.
- 산소밴드 계산 도중 실행이 중단되면 같은 명령과 출력 폴더로 다시 실행한다. 프로그램이 기하·격자·실행기·입력 및 계산 코드의 해시를 대조한 뒤 마지막으로 완료된 파장부터 이어간다. 최종 결과는 751개 파장이 모두 완성되면 기록된다.
- `--groups`와 `--band-layers`는 산소밴드 적분군과 수직격자의 수렴 비교에 사용한다. 저층수에서 최상층 산란광의 편향이 커질 수 있다. [직접 흡수선 계산과 적분 결과 검증](../../validation/rayleigh_o2_spectral_response_2026-12-09/REVIEW_KO.md)

#### 센서 분광응답 적용

[rayleigh_sensor_band.py](rayleigh_sensor_band.py)에 완성된 TOA 결과 폴더와 센서 에너지 응답 CSV를 준다. CSV의 두 열은 `wavelength_nm`(진공 nm, 오름차순)과 `response`(0 이상, 상대 에너지 응답)이다. 응답은 표본 사이에서 선형 보간하고 표 밖에서는 0으로 둔다. 모든 유효 응답이 349.5–1100.5 nm 안에 있어야 한다. 광자 반응도 형식의 센서 표는 제조사 규약에 맞춰 에너지 응답으로 환산하여 입력한다.

```powershell
python docs/manual/examples/rayleigh_sensor_band.py --lut-dir task/rayleigh_350_1100_o2_resolved --srf sensor_srf.csv --output task/sensor_toa.csv
```

산소밴드에서는 실제 입력한 SRF로 미세 파장에 가중치를 부여해 복사전달 적분을 다시 수행한다. 다른 파장에서는 기존 1 nm 셀의 반사도를 사용해 TSIS 분광조도와 선형 SRF의 곱을 적분한다. 출력은 응답으로 정규화한 복사휘도(W m⁻² sr⁻¹ nm⁻¹), 태양 분광조도로 정규화한 대기상단 반사도, 적분한 I·Q·U로 구한 DoLP다. [검증용 합성 SRF 예시](../../validation/rayleigh_o2_spectral_response_2026-12-09/sensor_test_response.csv)

### 핵심 사용 예시 10개

[run_recipes.py](run_recipes.py)는 LaTeX 매뉴얼 부록 C의 10가지 예시(13개 C 호출)를 선택·계획·실행한다. [recipe_catalog.json](recipe_catalog.json)은 **현재 매뉴얼에 남긴 C 인자의 실행 목록**이다. ID는 R01, R02, R07, R21, R26, R28, R36, R38, R39, R40이며 기본 `--select all`도 이 10개만 포함한다. 설명을 고칠 때는 `latex/ko/09_cookbook.tex`와 `latex/en/09_cookbook.tex`를 직접 수정하고, 명령을 바꾸면 카탈로그도 같은 내용으로 수정한다. Python 표준 라이브러리 외의 패키지는 필요 없다.

저장소 최상위에서:

```bash
python3 docs/manual/examples/run_recipes.py --list
python3 docs/manual/examples/run_recipes.py \
  --select R01,R02,R07,R38 \
  --ocrt-root code/OCRT_C --exe code/OCRT_C/build/ocrt \
  --outdir task/cookbook_selected --threads 1 --timeout 900
```

계획 단계에서는 실행 파일도 호출하지 않는다. `manifest.json`을 확인한 뒤 같은 명령에 `--run`을 추가한다. Windows에서는 `python`과 Windows용 실행 파일 경로를 사용한다.

| 옵션 | 동작 |
|---|---|
| `--list` | ID·그룹·영문 제목을 표시. 다른 경로 인자는 불필요 |
| `--select` | 쉼표 구분 ID 또는 `all`; 기본 `all` |
| `--group` | geometry, rayleigh, aerosol, ocean, workflow 중 쉼표 구분 선택; `--select`와 교집합 |
| `--ocrt-root` | C 작업 폴더 |
| `--exe` | 빌드된 C 실행 파일 |
| `--outdir` | 새 결과 폴더 또는 동일한 미실행 계획 폴더 |
| `--timeout` | C 호출당 제한 초; 기본 900 |
| `--threads` | C 프로세스 내부 OMP 스레드 수; 기본 1. 사례는 순차 실행 |
| `--run` | 자료·기존 파일 확인 후 실제 실행 |

CLI의 상대 경로는 도구를 호출한 폴더 기준이다. 카탈로그 내부 자료 경로는 C 작업 폴더 기준이다. `{out}`은 절대 결과 폴더로 바꾼다. R39는 BOM 없는 UTF-8 네이티브 배치 입력을 자동 생성하며 경로의 쉼표·따옴표·줄바꿈을 거부한다. 자료가 없으면 실제 실행 전에 필요한 파일 목록을 보여준다.

이 도구는 상속된 `OCRT_*` 환경변수를 지우고 사례에 명시된 설정만 활성화한다. 소스 기준 커밋, 실행 파일·필수 자료·카탈로그 해시, 전체 인자, 환경 설정, 시간, 종료 코드, 검사 결과를 manifest에 기록한다. 기존 stdout·stderr·CSV를 덮어쓰지 않으며 실행한 폴더의 재개는 지원하지 않는다. 새 폴더를 사용한다.

주요 관측량·격자 행/열/각도·수렴 플래그를 검사하지만 생산 정확도를 보증하지 않는다. 대기 단일 출력의 `conv`는 Fourier SOS 수렴, 결합 해양 단일 출력의 `conv`는 반환된 수중 계산 수렴을 보고한다. 해양 CSV는 `water_converged`를 검사한다. `T_up_rt_valid=0`은 별도로 기록한다. [현재 검증 요약](verification_core_examples.json)은 2026-09-11에 실행한 명령 중 유지한 13건을 선별한 기록이다. 원래 40개·49회 및 강한 기체흡수의 층 수 민감도 등의 과거 진단은 [검토 보관본](../review/recipes_2026-09-12/verification_40_2026-09-11.json)에 남긴다.
