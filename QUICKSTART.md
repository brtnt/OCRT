# Run your first OCRT simulation

Compute polarized top-of-atmosphere (TOA) reflectance at **555 nm** over a black Fresnel ocean. This case includes molecular scattering and gas absorption, with zero aerosol optical depth. Wind speed is 3 m/s. Solar zenith, viewing zenith and relative azimuth are 40°, 30° and 90°, respectively. The repository includes all optical inputs for this example.

## Run on the CPU

Use Python 3.10 or newer and a 64-bit GCC compiler with OpenMP on your `PATH`. On Windows, use MinGW-w64 GCC. The CPU example uses only the Python standard library and GCC. If your Python command is `python3`, use it in place of `python`.

```sh
git clone https://github.com/brtnt/OCRT.git
cd OCRT
python scripts/run_quickstart.py
```

If you already have a checkout, run just the last line from its root directory. The first run builds the native solver if needed. Subsequent runs reuse that executable.

## Read the result

The three dimensionless values are the intensity reflectance (I) and its two linear polarization components (Q and U) in the viewing-meridian reference frame. The sign of U follows OCRT's relative-azimuth convention. Expected values are shown to nine decimal places.

```text
TOA_rho_I ≈  0.037715495
TOA_rho_Q ≈  0.006501496
TOA_rho_U ≈ -0.011211855
```

## Run the same case on an NVIDIA GPU

Install a compatible NVIDIA driver and make the CUDA NVRTC library available for the build. From the repository root, run the command below. The GPU executable is built in a separate directory, so you can run either backend from the same checkout. [CUDA build instructions](code/OCRT_C/tools/gpu_backend/README.md)

```sh
python scripts/run_quickstart.py --gpu
```

To run your own scene, pass native C options through the Python launcher. The workflow guide also covers coupled inelastic transport and full-direction Rayleigh LUT generation. [Python and GPU workflows](code/OCRT_Python/docs/NATIVE_GPU.md)

---

## 한국어 안내

**555 nm**에서 검은 프레넬 해양 위의 대기상단(TOA) 편광 반사도를 계산한다. 분자 산란과 기체 흡수를 포함하며 에어로졸 광학두께는 0이다. 풍속은 3 m/s, 태양천정각은 40°, 관측천정각은 30°, 상대방위각은 90°이다. 이 예제에 필요한 모든 광학 입력은 저장소에 들어 있다.

### CPU에서 실행

Python 3.10 이상과 OpenMP를 지원하는 64비트 GCC가 필요하다. Windows에서는 MinGW-w64 GCC를 사용하고 컴파일러 경로를 `PATH`에 등록한다. CPU 예제에는 Python 표준 라이브러리와 GCC만 필요하다. Python 명령이 `python3`이면 아래의 `python`을 `python3`로 바꾼다.

```sh
git clone https://github.com/brtnt/OCRT.git
cd OCRT
python scripts/run_quickstart.py
```

이미 저장소를 받았다면 저장소 최상위 폴더에서 마지막 줄만 실행한다. 실행 파일이 없으면 처음에 빌드하고, 이후에는 같은 실행 파일을 사용한다.

### 결과 읽기

출력은 관측 자오면을 기준으로 한 무차원 강도 반사도 I와 두 선형 편광 성분 Q, U이다. U의 부호는 OCRT의 상대방위각 규약을 따른다. 소수점 아래 아홉 자리까지의 예상값은 다음과 같다.

```text
TOA_rho_I ≈  0.037715495
TOA_rho_Q ≈  0.006501496
TOA_rho_U ≈ -0.011211855
```

### 같은 장면을 NVIDIA GPU에서 실행

호환되는 NVIDIA 드라이버를 설치하고 빌드에서 CUDA NVRTC 라이브러리를 찾을 수 있게 설정한 뒤, 저장소 최상위 폴더에서 아래 명령을 실행한다. GPU 실행 파일은 별도 폴더에 빌드되어 한 저장소에서 CPU와 GPU를 선택해 실행할 수 있다. [CUDA 빌드 안내](code/OCRT_C/tools/gpu_backend/README.md)

```sh
python scripts/run_quickstart.py --gpu
```

다른 장면은 Python 실행기에 네이티브 C 옵션을 전달해 계산한다. 결합 비탄성 복사전달과 전체 방향 Rayleigh LUT 생성 절차도 같은 안내서에 있다. [Python과 GPU 실행 안내](code/OCRT_Python/docs/NATIVE_GPU.md)
