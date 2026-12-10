# High-precision Rayleigh LUT

`rayleigh-fd-high` computes a 400-layer plane SOS field to a tolerance of 1e-10 and replaces the first four atmospheric orders with deterministic spherical transport. The surface is a black Fresnel ocean. Direct sunglint is separated. The atmospheric profile is US Standard, with O₃ and H₂O columns set to zero and nominal O₂, NO₂, CO₂ and CH₄. Each wind speed is solved independently.

## Build and run a small case

Start in the repository root. The native build uses Git, GCC and G++ with OpenMP and C++17. On Windows use 64-bit MinGW-w64. The runtime uses NumPy, threadpoolctl and netCDF4. The GPU path also needs CuPy with a compatible NVIDIA driver, CUDA runtime and NVRTC. Select a Python interpreter containing these packages.

```powershell
python code/OCRT_Python/high_fd/build_native.py
python code/OCRT_Python/ocrt_native.py rayleigh-fd-high plan --bands 555 --szas 80 --winds 2 --workers 1 --threads 2 --out outputs/high_555
python code/OCRT_Python/ocrt_native.py rayleigh-fd-high run --bands 555 --szas 80 --winds 2 --workers 1 --threads 2 --out outputs/high_555
```

The builder creates the native helpers in `code/OCRT_C/build/high_fd/`. To select tools outside `PATH`, pass `--cc <path-to-gcc> --cxx <path-to-g++>`. This workflow uses its own native helpers and can run independently of the general CUDA executable.

The example saves one 33 VZA × 37 RAA sheet in `outputs/high_555/rayleigh_fd.nc`. The output variables `rho_I/Q/U` and `Ltoa_I/Q/U` are TOA reflectance and radiance in the OCRT viewing meridian. For a CPU comparison insert `--backend cpu` before `rayleigh-fd-high` and use a separate output directory.

## Axes and spectral integration

Omitting the axis selectors chooses the full FD grid of 350–1100 nm at 1 nm, SZA 0–85° at 2.5°, wind 2/4/8/12/20 m/s, VZA 0–80° at 2.5° and RAA 0–180° at 5°. Each wind/band field supplies every requested SZA and the full viewing grid. GPU work includes spherical scattering orders 1–4, sea-reflected first scattering and directional κ. The converged plane remainder runs on the CPU.

The default `--spectral-preset coarse` solves seven representatives per 1 nm output inside each O₂ window (B at 684–698 nm and A at 748–781 nm). `fine` selects 16 and `max` selects 32. `auto` uses optical depth to choose the count. Outside these windows the solver uses one node per band. Override representative counts separately with `--o2b-groups` and `--o2a-groups`. Output radiance uses TSIS irradiance weighting.

One GPU worker is the default. `--threads` selects the CPU threads within each job. `--device` selects the GPU index, starting from zero. `status --out <directory>` reports durable wavelength/SZA/wind sheets. Re-run the same `run` command after an interruption to complete the remaining sheets. The manifest checks axes, physical inputs, runtime files and the selected backend. Results from different installations or binary builds may require separate output folders.
