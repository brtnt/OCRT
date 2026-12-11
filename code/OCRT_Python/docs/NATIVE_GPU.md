# Python entry point for native OCRT and CUDA

`ocrt_native.py` passes scene options to the native C solver and calls the repository's existing drivers for hyperspectral, inelastic and Rayleigh products. Select the backend before the workflow or scene arguments. The native Python launcher defaults to GPU. The first-case example defaults to CPU so that it also runs on hosts without an NVIDIA device. [First case](../../../QUICKSTART.md)

## General and inelastic runs

Run the following from the repository root to build the GPU solver and its transport workers. The build uses Git, a GCC toolchain with OpenMP, and NVIDIA NVRTC. The resulting executable uses the NVIDIA driver. Ordinary native point runs read the optical tables relative to `code/OCRT_C`.

```powershell
python code/OCRT_C/tools/gpu_backend/build_gpu.py --jobs 4
Set-Location code/OCRT_C
python ../OCRT_Python/ocrt_native.py --wavelength 555 --surface black_fresnel_ocean --wind-speed 3 --sza 40 --vza 30 --raa 90
```

The native GPU build evaluates the scalar or polarized scattering source for the atmosphere and water in double precision. The CPU prepares optical properties, integrates along rays and checks SOS convergence. The CPU and GPU use the same C parser and output definitions. To run an existing CPU build, place `--backend cpu` immediately after `ocrt_native.py`. Use `--launcher-help` for launcher options and `--help` for the native solver options.

For ocean runs with inelastic scattering, first install the optical tables and build the inelastic source library using the existing installation guide. Use the native scene options `--inelastic raman`, `cdom`, `chl`, or `all`. Add `--inelastic-toa` for transport of the emitted field through the atmosphere. The physics and angular grids selected by the native driver also apply to the Python invocation. The `hyperspectral`, `inelastic` and `rayleigh-srf` subcommands call their respective batch drivers. [Inelastic installation and example](../../../docs/technical/OCRT_INELASTIC_INSTALL.md) · [CUDA build and diagnostics](../../OCRT_C/tools/gpu_backend/README.md)

## Rayleigh LUTs

The standard FD profile uses 40 atmospheric layers and the basic IPSS correction. The high-precision profile uses 400 layers for the plane SOS and directional κ calculation, a plane tolerance of 10⁻¹⁰, and a deterministic spherical correction through atmospheric order four. The remaining higher-order plane contribution is included. Both profiles produce all 33 VZAs and 37 RAAs per SZA/wind sheet. The black Fresnel boundary separates direct sunglint. O₃ and H₂O columns are zero, with nominal O₂, NO₂, CO₂ and CH₄. The default coarse oxygen treatment solves seven representative states per 1 nm band at 684–698 and 748–781 nm and one elsewhere.

The following commands start in the **repository root**. The standard FD requires NumPy, SciPy, netCDF4 and threadpoolctl, plus the `ocrt_rayleigh_fd` worker from the general GPU build. This command previews a one-sheet standard FD run. Add `--run --outdir <directory>` to generate it. [Standard LUT settings and examples](../../../docs/manual/examples/RAYLEIGH_LUT_350_1100_EN.md)

```powershell
python code/OCRT_Python/ocrt_native.py rayleigh-fd --bands 555 --szas 80 --winds 2 --workers 1
```

For high precision, install NumPy, netCDF4, threadpoolctl and a CuPy build matching your CUDA environment. From the root, use GCC and G++ (C++17/OpenMP) to build the high-precision native helpers. The following example writes 3,663 directional cells for one wind and one solar angle. The public build and numerical comparisons were tested on Windows x86-64. [High-precision build and spectral options](../high_fd/README.md)

```powershell
python code/OCRT_Python/high_fd/build_native.py --jobs 4
python code/OCRT_Python/ocrt_native.py rayleigh-fd-high plan --bands 555 687 761 --szas 80 --winds 2 --workers 1 --threads 6 --out outputs/high-three
python code/OCRT_Python/ocrt_native.py rayleigh-fd-high run --bands 555 687 761 --szas 80 --winds 2 --workers 1 --threads 6 --out outputs/high-three
```

The high GPU workflow executes the directional κ, spherical orders and solar-side first surface reflection on the GPU. The plane SOS remainder and the direct-beam part of the first-order observer integral use the CPU. Each wind solve uses its own physical state. Use `--device 0` for the first visible CUDA device. The default GPU worker count is one. Set `--threads` to a number supported by your host CPU. For a CPU comparison, prepend `--backend cpu` to the subcommand and choose a different output directory.

Omitting `--bands`, `--szas` and `--winds` selects the full 350–1100 nm grid, 35 SZAs and five winds (160,469,925 directional cells). Use `status --out <directory>` to inspect progress and the same `run` command to resume. Start each new configuration in its own output directory. The signature includes model inputs, code and native helpers. The NetCDF contains TOA reflectance and radiance I/Q/U, solar irradiance and the number of spectral nodes. [Numerical comparisons and measured timings](../../../docs/validation/python_gpu_2026-12-11/validation.json)
