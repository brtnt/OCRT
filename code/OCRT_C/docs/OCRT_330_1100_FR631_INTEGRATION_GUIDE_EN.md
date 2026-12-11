# Integrating the OCRT 330–1100 nm FR631 spectral data

**Document version** 2026-08-20  
**Applies to** the paired OCRT C and Python development trees  
**Scope** Elastic OCRT with EAP disabled by default and Raman scattering excluded

## 1. Scope of the handoff

This bundle replaces the reduced, incomplete spectral data archive of 2026-08-14. It replaces the 361-angle representation and sparse phase-function wavelength sampling. Every canonical Mie file was regenerated with the following specification.

- 198 Mie files
- Bulk spectral table covering 330–1100 nm in 1 nm steps, with 771 rows
- Phase tables with 771 wavelength columns covering 330–1100 nm in 1 nm steps
- phase elements: P11, P12, P33
- Exact FR631 angle grid, 631 points in descending order from 180° to 0°
- Direct calculation at each FR631 angle. Interpolating previously computed coarse-grid values to construct an FR631 file is prohibited.
- Linear interpolation in wavelength and angle by both C and Python readers

The 198 files cover 16 SNF/OPAC aerosols, 80 Ahmad2010 paper aerosols, 80 Ahmad2010 AccuRT aerosols, four AHN minerals, one detritus model and 17 EAP models. Three legacy aliases are outside the canonical inventory: `Phytoplankton.mie`, `TSM_mineral.mie` and `Calcareous_sand_from_OSOAA_phase_443_550.mie`.

## 2. Required packages

Extract PART00–PART10 into the same parent directory to form a single bundle root. PART11 contains the sources for reproducing the data and is optional for runtime installation.

Check for these paths after extraction.

```text
<BUNDLE>/README_FIRST_KO.md
<BUNDLE>/02_RUNTIME_MIE/aerosol/...
<BUNDLE>/02_RUNTIME_MIE/water/...
<BUNDLE>/02_RUNTIME_NON_MIE/...
<BUNDLE>/03_INTEGRATION_PATCH/...
<BUNDLE>/06_MANIFESTS/MIE_CANONICAL_INVENTORY_198.csv
```

Verify the entire inventory.

```bash
python <BUNDLE>/05_TOOLS/verify_extracted_bundle.py
```

Expected output

```text
expected=198
failure_count=0
status=PASS
```

## 3. Code changes required before data installation

### 3.1 C reader line buffer

One angle followed by 771 phase values exceeds the original 8192-byte line buffer. Increase the line buffer in `src/shared/mie_io.c` and `mie_io.h` to at least 131072 bytes. With the smaller buffer, the reader can truncate a phase row or fail to locate a phase block.

### 3.2 Angular representation

FR631 uses a piecewise-linear representation with closely spaced angles near the forward direction. The C and Python readers must both use the following numerical methods.

- phase angle interpolation: linear
- Linear densification for Legendre/P2 moments
- Trapezoidal integration of bb/b directly on the native FR631 grid
- PCHIP and cubic angular interpolation are prohibited

[FR631 angle grid specification](PHASE_ANGLE_GRID_FR631_SPEC.md) · [Phase-function representation policy](PHASE_REPRESENTATION_POLICY.md)

### 3.3 Wavelength representation

Every integer wavelength from 330 to 1100 nm appears explicitly in the file. At an integer wavelength the reader must return the exact column value. For fractional wavelengths, interpolate linearly between the two adjacent columns.

### 3.4 Organic particle wavelength range

Set the C `ORGANIC_WAVELENGTH_MIN_NM/MAX_NM` limits and corresponding Python checks to 330 and 1100 nm. Remove silent out-of-range clamping or raise an explicit error when an input is outside the supported range.

### 3.5 Python cache key

Key the Python `bb_b_ratio()` cache by `(source_path, mtime_ns, size)`. A key based on `id(mie)` can return a stale entry when an object ID is reused.

Patch locations in the bundle

```text
03_INTEGRATION_PATCH/OCRT_FR631_C_PYTHON_INTEGRATION.patch
03_INTEGRATION_PATCH/C/...
03_INTEGRATION_PATCH/Python/...
```

## 4. Installation

### 4.1 dry-run

```bash
python <BUNDLE>/05_TOOLS/apply_data_patch.py \
  --c-root <OCRT_C_ROOT> \
  --python-root <OCRT_PY_ROOT>
```

### 4.2 Apply the installation

```bash
python <BUNDLE>/05_TOOLS/apply_data_patch.py \
  --c-root <OCRT_C_ROOT> \
  --python-root <OCRT_PY_ROOT> \
  --apply
```

The installer copies the canonical source files into the C and Python trees and verifies the SHA-256 digests after copying. For all 80 Python AccuRT models it installs identical bytes at both the canonical subdirectory and the historical flat lookup path.

### 4.3 Installation destinations

| Data | C | Python |
|---|---|---|
| SNF/OPAC | `inputs/*.mie` | `data/*.mie` |
| Ahmad paper | `inputs/aerosol_ahmad2010_paper_mie/` | `data/aerosol_ahmad2010_paper_mie/` |
| Ahmad AccuRT | `inputs/aerosol_ahmad2010_accurt_mie/` | `data/aerosol_ahmad2010_accurt_mie/` + flat alias |
| AHN minerals | `inputs/tsm_ahn/` | `data/tsm_ahn/` |
| detritus | `inputs/water_iop/` | `data/water_iop/` |
| EAP | `inputs/water_iop/eap/` | `data/water_iop/eap/` |
| gas xsec | `inputs/xsec/` | `data/xsec/` |
| PLOPS/psi_T | `inputs/water_iop/` | `data/water_iop/` |

The complete 215-entry logical source mapping is in `06_MANIFESTS/INSTALLATION_MAP_C_PYTHON.csv`.

## 5. Performance and memory

Each Mie file is approximately 25 MB. The 198 files occupy about 4.94 GB uncompressed. Avoid loading the entire bundle into memory.

- Load and cache only the active aerosol model and the active water constituents.
- Keep mutable caches separate for each worker process.
- Read the data once outside the per-case processing loop.
- Keep each file's 771-wavelength × 631-angle arrays read-only.
- Compute multiple viewing geometries in a single successive-orders-of-scattering (SOS) run.

## 6. Validation sequence

### Gate A — File structure

Verify all of the following for each of the 198 files.

- first declaration = 631
- angle text exact match
- bulk rows = 771
- phase blocks = 3
- phase rows/block = 631
- phase wavelength columns = 771
- range = 330–1100 nm, step 1 nm

### Gate B — Physical consistency

- P11 > 0
- |P12| ≤ P11
- |P33| ≤ P11
- 0 ≤ SSA ≤ 1
- Scatter = Extinction × SSA
- 1/2 ∫P11 dμ = 1
- bulk g = 1/2 ∫μP11 dμ

### Gate C — loader/build

- full C release build warning 0
- C reader representative 6 families PASS
- Python reader representative 6 families PASS
- C/Python same file and wavelength return exact/near-machine parity

### Gate D — RT smoke

Test these wavelengths first.

```text
330, 340, 350, 400, 443, 550, 865, 1100 nm
```

Prioritize these models.

```text
M50C
Ahmad paper r80f20
Ahmad AccuRT r80f20
Brown earth AHN
Detritus_Stramski2001
EAP_00 (advanced option only; default remains disabled)
```

Check the following outputs or cases.

- aerosol-only TOA I/Q/U
- pure-water Rrs/rrs I/Q/U
- Chl-only
- each AHN TSM-only
- coupled atmosphere-ocean

### Gate E — regression

For families with preserved bulk IOPs, compare with the existing 350–1100 nm baseline and require exact agreement or agreement to machine precision for those properties. The phase representation now uses FR631 and 1 nm wavelength columns. Isolate changes attributable to the new angular or spectral representation.

## 7. Acceptance criteria

- Mie structural audit: 198/198 PASS
- phase normalization max error ≤ 2×10⁻⁹
- g phase-vs-bulk max error ≤ 1×10⁻⁹
- Mueller bound violation = 0
- C and Python pass the matched-input comparison.
- The 20°C pure-water baseline is preserved exactly.
- EAP remains disabled by default.
- The documentation identifies Raman scattering as outside this handoff.

## 8. Rollback

Before applying the changes, preserve the full C and Python trees in an immutable archive or Git tag. If a problem occurs, revert the data and code changes together. A mixed installation that reads FR631 with the old cubic/PCHIP consumer is unsupported.

## 9. Mie grid and truncation policy (approved 2026-08-21)

- The canonical scientific reference uses the exact FR631 grid with raw phase functions and broad truncation OFF.
- The `0–0.005°` local cap produced a negligible effect in the tests. OSOAA-style broad truncation can shift directional `Rrs/rrs` by several percent and, under some conditions, move a large fraction of particle scattering into the transformed term.
- For a recognized legacy 361×0.5° grid, warn about possible forward-peak under-resolution and recommend replacing it with FR631. The matched-reference fallback `--ocrt-mie-truncation` requires `OCRT_ADVANCED=1` and explicit selection.
- Treat an unknown non-FR631 grid as unvalidated until forward-angle resolution and RT convergence have been checked. A custom grid can resolve the forward peak.
- For broad-truncation comparisons, match the transform, coefficient `A`, `b/omega/tau`, vector moments, source correction and physical depth in OCRT and the reference model.

[Mie angular grids, truncation and validation artifacts](OCRT_MIE_GRID_TRUNCATION_AND_VALIDATION_ARTIFACT_POLICY_2026-08-21.md)

## 10. Keeping scatter plots and CSVs together

Store every quantitative validation figure beside its authoritative source CSV in `05_VALIDATION/artifacts/<campaign_id>/`.

```text
05_VALIDATION/artifacts/<campaign_id>/
  CAMPAIGN_METADATA.json
  PLOT_DATA_MAP.csv
  authoritative/paired CSV
  derived metrics CSV
  scatter/residual PNG
  repro/ or plotting scripts
  SHA256SUMS.txt
  ARTIFACT_MANIFEST.json
```

After reprocessing, regenerate the source CSV, metrics, all associated figures, mapping, metadata and SHA manifest from the same revision. Replace the entire campaign directory atomically so a figure and its source CSV always change together.

Run the audit.

```bash
python 05_VALIDATION/tools/audit_validation_artifacts.py
```

## 11. Keeping code comments in sync

At the implementation site, summarize the physical and numerical decisions, defaults, scope, reference-matching conditions, side effects and validation gates. Use `DOC-REF` to point to the full technical document. Update the implementation, comments, documentation, tests, CSVs and figures in the same change.

[Korean edition](OCRT_330_1100_FR631_INTEGRATION_GUIDE_KO.md)
