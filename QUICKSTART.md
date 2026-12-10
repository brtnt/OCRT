# Run one OCRT case · 첫 시뮬레이션

Compute top-of-atmosphere polarized reflectance at **555 nm** over a black Fresnel ocean. The atmosphere contains molecules and absorbing gases, aerosol optical depth is zero, and wind speed is 3 m/s. The Sun is at 40° zenith, the view is at 30° zenith and their relative azimuth is 90°. All optical inputs for this case are included in the clone.

### Run from the repository root

Use Python 3.10 or newer and a 64-bit GCC with OpenMP on your PATH. On Windows, use MinGW-w64 GCC. If your Python command is `python3`, substitute it for `python` below. The first run builds the native solver for this computer. Later runs reuse the executable.

```sh
git clone https://github.com/brtnt/OCRT.git
cd OCRT
python scripts/run_quickstart.py
```

이미 저장소를 받았다면 루트 폴더에서 마지막 한 줄만 실행하세요. CPU 예제는 Python 표준 라이브러리와 GCC로 실행할 수 있으며, 광학 입력은 저장소에 포함되어 있습니다.

### Read the result

The three dimensionless values are the intensity reflectance and its two linear polarization components in the viewing meridian. The sign of U follows OCRT's relative-azimuth convention. Expect the following values to the digits shown here.

```text
TOA_rho_I ≈  0.037715495
TOA_rho_Q ≈  0.006501496
TOA_rho_U ≈ -0.011211855
```

같은 장면을 NVIDIA GPU로 계산하려면 호환 드라이버와 빌드용 CUDA NVRTC를 준비한 뒤 아래 명령을 실행하세요. GPU 실행기는 별도 디렉터리에 빌드됩니다. [CUDA build instructions](code/OCRT_C/tools/gpu_backend/README.md)

```sh
python scripts/run_quickstart.py --gpu
```

For your own scene, use the Python launcher with the native C options. The guide also includes the coupled inelastic and full-direction Rayleigh LUT commands. [Python and GPU workflows / 실행 안내](code/OCRT_Python/docs/NATIVE_GPU.md)
