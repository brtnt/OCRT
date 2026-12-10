# CUDA backend for the native OCRT solver

This builder preserves the native argument parser, optical tables, SOS order stopping rules, atmosphere–water coupling and output writers. It runs the scalar or vector successive-scattering source contraction on the NVIDIA GPU. Each CUDA thread sums the incoming ordinates for one vertical level and one outgoing ordinate, in the original order and in binary64. The device uses the native Fourier phase coefficients and layer mixture. The polarized products and signs come from the checkout's own `rt_sos_operator.c` at build time.

The CPU still computes the primary source, prepares the phase matrices, integrates the source along each ray, and checks convergence. Wall time includes the native code, host/device transfer and CUDA initialization. A small atmospheric scene can finish faster with the CPU backend. Different devices, CPU counts, quadratures and workload sizes require separate timing measurements.

## Build

Use a 64-bit GCC toolchain with OpenMP and Python 3.9 or newer. Building the auxiliary workers also uses Git to apply the repository's native transport patches. GPU builds require NVIDIA's NVRTC library and a compatible NVIDIA driver. The builder looks under the active Python installation's NVIDIA packages and under `CUDA_PATH`. The default embedded PTX target is compute capability 7.5. To select another supported target, pass its digits with `--compute`.

From the OCRT repository root on Windows, run

```powershell
python -B .\code\OCRT_C\tools\gpu_backend\build_gpu.py --core .\code\OCRT_C --cc gcc --jobs 4
```

The default destination is `code/OCRT_C/build/gpu`. The build generates the general solver, native inelastic worker, Rayleigh band worker and standard Rayleigh FD worker. The band and inelastic programs use the same operational transport overlay. Each process owns its GPU workspace. `--output-dir` selects another separate directory. `--nvrtc` accepts the full path to the NVRTC library.

The same builder can compile the original CPU solver in `code/OCRT_C/build`. The following builds the general executable for the local CPU using Python's standard library and GCC:

```powershell
python -B .\code\OCRT_C\tools\gpu_backend\build_gpu.py --backend cpu --variants general --arch native --cc gcc --jobs 4
```

For coupled ocean and aerosol cases, install the applicable optical tables from the project releases. For inelastic transport, also build the source library and install its hydrosol update using the [inelastic installation guide](../../../../docs/technical/OCRT_INELASTIC_INSTALL.md). The single-band Rayleigh case in the [root quick guide](../../../../QUICKSTART.md) runs with the inputs in a fresh checkout.

## Run and inspect

Use the Python entry point with the normal C options. For direct execution, run from the core directory so relative input paths resolve as they do in the CPU version.

```powershell
Set-Location -LiteralPath '.\code\OCRT_C'
$env:OCRT_CORE_ROOT = (Get-Location).Path
$env:OCRT_GPU_STATS = '1'
.\build\gpu\ocrt.exe --surface black_fresnel_ocean --wind-speed 3 --sza 40 --vza 30 --raa 90 --wavelength 555 --pressure 1013.25
```

`OCRT_GPU_DEVICE` selects a visible device by its zero-based ordinal. A CUDA driver or launch failure terminates that process with an error. `OCRT_GPU_STATS=1` prints completed vector and scalar launch counts to stderr. For workflows that capture worker stderr, set `OCRT_GPU_TRACE_DIR` to an existing writable directory to collect a JSON record per process that launched the operator. A workflow that only plans wavelengths or prints help performs no RT solve.

## Reproduce the checks

From the core directory, run

```powershell
python -B .\tools\gpu_backend\check_operator.py --core . --cc gcc
python -B .\tools\gpu_backend\validate_native.py --core . --cpu .\build\ocrt.exe --gpu .\build\gpu\ocrt.exe --output .\build\gpu\scene_comparison.json
python -B .\tools\gpu_backend\validate_native.py --core . --cpu .\build\ocrt.exe --gpu .\build\gpu\ocrt.exe --large --repeats 3 --output .\build\gpu\large_scene_comparison.json
```

The operator check covers scalar and polarized fields, signed directions, zero quadrature weight, the central NaN slot and both the prepared and temporary phase pack. The ordinary-scene check compares the printed fields, including TOA I/Q/U, for a Rayleigh atmosphere, an absorbing atmosphere with aerosol, and a coupled atmosphere–ocean scene. The larger scene uses 400 layers and 64 atmospheric ordinates per hemisphere. Its CPU and GPU processes each use one OpenMP thread.
