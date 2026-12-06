# Build the coupled inelastic OCRT release on Windows

Start in the root of a checkout of [brtnt/OCRT](https://github.com/brtnt/OCRT). These instructions build the direct C executable, its companion transport worker and the standalone source library. Use 64-bit Python 3.10 or newer with NumPy and SciPy, Git, MSYS2 MinGW64 GCC on PATH, and the MSVC x64 C++ build tools for the standalone library. The default Windows C build targets x86-64-v3.

## Install the optical inputs on a fresh checkout

Run the existing data-v1 installer first. It supplies 181 tables and also populates the Python model. The second command updates the four mineral tables and detritus table used by the C model. Rerun the second command if you reinstall data-v1.

```powershell
powershell -ExecutionPolicy Bypass -File .\scripts\fetch_data.ps1
powershell -ExecutionPolicy Bypass -File .\scripts\fetch_inelastic_hydrosol.ps1
```

The second installer verifies the SHA-256 of the archive and all five tables. It accepts `-Archive C:\path\ocrt_hydrosol_2026-12-03.zip` for offline installation. The O₂ and H₂O arrays, their manifest and the 1 nm solar irradiance table are included in the checkout under `code/OCRT_Inelastic/data/`. [Hydrosol release assets](https://github.com/brtnt/OCRT/releases/tag/inelastic-2026-12-03)

## Build and run

```powershell
Push-Location .\code\OCRT_Inelastic
python build_native.py
python -m unittest discover -s tests -v
Pop-Location

Push-Location .\code\OCRT_C
.\build_win.bat
python tools\inelastic_worker\build_worker.py --core . --cc gcc
$env:OCRT_PYTHON = (python -c "import sys; print(sys.executable)")
$scene = @('--surface','ocean','--water-model','ocrt','--ocrt-chl','10','--ocrt-tsm','1','--ocrt-tsm-species','red_clay','--ocrt-adom440','0.05','--wind-speed','3','--sza','40','--vza','30','--raa','90','--wavelength','761','--inelastic','all')
.\build\ocrt_x86-64-v3.exe @scene --plan-only
.\build\ocrt_x86-64-v3.exe @scene
Pop-Location
```

The preview lists required excitation wavelengths. The second run computes the 761 nm observation; `gas_band_treatment` reports how the output was evaluated. The source library reads its native DLL from `code/OCRT_Inelastic/lib/`. The public executable locates the Python driver and `build/ocrt_inelastic_rt.exe` relative to its installation.

The operating benchmark uses additional water-grid and depth settings. Its reported 761 nm total Rrs at SZA 40° was 0.000210434 sr⁻¹. The smoke test above uses the driver's default water-grid settings. The operating manual documents output definitions, supported gas columns and the interpretation of the 1 nm response. [Operating manual](../../code/OCRT_C/docs/OCRT_HYPERSPECTRAL_MODE.md) · [Benchmark and validation](../validation/gas_band_operational_2026-12-03/REVIEW_KO.md)


## Optional atmospheric transport of the emitted light

After rebuilding both C executables, add `--inelastic-toa` to an active point run. For the 761 nm scene above, run `.\build\ocrt_x86-64-v3.exe @scene --inelastic-toa` from `code/OCRT_C`. With the hyperspectral runner, put the switch before the scene separator `--`.

The result includes the inelastic, elastic and total Stokes radiances at TOA in W m⁻² sr⁻¹ nm⁻¹, and the downwelling irradiance returned by the atmosphere. The existing optical data installations also serve this mode. [Output definitions](../../code/OCRT_C/docs/OCRT_HYPERSPECTRAL_MODE.md) · [Validation](../validation/inelastic_toa_2026-12-03/REVIEW_KO.md)

## Water azimuth grid and Raman coefficient

All four inelastic selections (`cdom`, `chl`, `raman`, and `all`) use a fixed 9,600-point water-particle azimuth grid at every excitation and emission wavelength, including internal gas-band points. Set `OCRT_WATER_VALUE_NPHI=0` to use the existing adaptive native grid. An explicit `OCRT_WATER_VALUE_NPHI` setting takes precedence. Upgrading a build that predates the Raman coefficient update also requires rebuilding the inelastic source library for the Bray-calibrated 488 nm coefficient. From the repository root, run:

```powershell
Push-Location .\code\OCRT_Inelastic
python build_native.py
Pop-Location
```

In the 113-wavelength validation scene, the default reproduced the explicit 9,600-point surface results byte for byte. The maximum Raman ΔRrs(I) difference from 19,500 points was 0.01527%. [Case, grid comparison and option checks](../validation/raman_azimuth_2026-12-06/REVIEW_KO.md)

An installation already using the Bray-calibrated source library can apply the CDOM and chlorophyll grid change by updating the transport driver. The operating regression compares seven wavelengths against the explicit 9,600-point calculations. [Fluorescence grid and option checks](../validation/fluorescence_grid_2026-12-06/REVIEW_KO.md)
