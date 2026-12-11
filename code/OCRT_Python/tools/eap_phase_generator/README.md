# EAP phytoplankton phase-matrix generator

The generator computes P11, P12 and P33 for 17 EAP phytoplankton groups. From this directory you can write the 17 representative files, all 70 species–diameter combinations, or one file for a specified species and size. To select an existing phase function in OCRT, see the [EAP phytoplankton option guide](../../EAP_PHYTO_OPTION_GUIDE_2026-07-26.md).

## Build and generate phase files

Use a POSIX shell and a C11 compiler. Run these commands in `code/OCRT_Python/tools/eap_phase_generator`. The checked-in refractive-index catalog is ready to compile. Regenerate it only when the inputs change, using Python 3 with NumPy, pandas and SciPy.

```sh
# Optional, after changing the catalog inputs
python3 tools/generate_eap_species_catalog.py

mkdir -p build
gcc -std=c11 -O3 -march=native -Isrc -o build/eap_mie_writer \
    tools/eap_mie_writer.c src/internal/rt_eap_species_catalog.c \
    src/internal/rt_eap_coated_mie.c -lm

# Representative combination for each of the 17 groups
sh tools/eap_generate_all.sh representative inputs/water_iop

# All 70 combinations from Table 1 of the source publication
sh tools/eap_generate_all.sh all inputs/water_iop

# One species ID, effective diameter in micrometres, and destination file
build/eap_mie_writer 2 6 build/centric_diatom_6um.mie
```

The legacy `.mie` layout has 1,195 lines. The 101 spectral rows span 0.350–0.850 µm at 5 nm intervals. Each of the three phase blocks contains P11, P12 or P33 at 12 wavelengths and 361 angles, descending from 180° to 0° in 0.5° steps. This is the standalone July writer's output format. For the spectral range and angle grid of the runtime data you actually load, check its file header.

## Source files

| Path | Purpose |
|---|---|
| `src/rt_eap_mie_phase.h` and `.c` | Public header from Appendix A of the integration work order and implementation. |
| `src/internal/rt_eap_coated_mie.h` and `.c` | Layered-sphere scattering calculation. |
| `src/internal/rt_eap_species_catalog.h` and `.c` | Access to the 17-species catalog. |
| `src/generated/rt_eap_species_data.inc` | Generated, read-only refractive-index table included by `rt_eap_species_catalog.c`. |
| `tools/eap_catalog_freeze.py` | Fixed catalog values and source annotations for the constants. |
| `tools/generate_eap_species_catalog.py` | Converts the two original data sources into the C table. |
| `tools/eap_mie_writer.c` and `tools/eap_generate_all.sh` | File writer outside the public C API and batch driver for the 70 combinations. |
| `tests/eap_mie_shim.c` | Real-argument wrapper for testing. |
| `inputs/eap_source/` | Two source datasets. Their hashes are recorded in the generated include file. |

## Integrating the C API into an OCRT source tree

The integration record describes baseline `OCRT-v1.2-2026-07-25-KST-stage2-coupling-clamp-fix`, work order `OCRT-WO-EAP-MIE-PHASE-20260726 Rev.1`. Its public-header SHA-256 was `034f25ac13766ee6575edb504068bc686f731482ef09fcecfa36d24433a34ada`, as specified in the work order. The baseline added these files without editing the existing solver. The optional integration steps below explain how that baseline connected to the solver.

In a **full C solver source tree** with the generator sources installed, add the three new `.c` files to the existing build. A build that discovers C sources recursively includes them automatically. The generated `.inc` file is included by the catalog source.

```sh
mkdir -p build
gcc -std=c11 -O3 -march=native -ffp-contract=fast -fassociative-math \
    -fno-signed-zeros -fno-trapping-math -DOCRT_FAST_KERNELS -fopenmp \
    -Isrc $(find src -name '*.c') -o build/ocrt -lm
```

### Add a diagnostic path

Call the public phase function and pass its results to the existing moment converter. The adapter belongs outside the public API (work order §7.2). This uses the existing caches and all downstream calculations. The converter calls `rt_phase_normalize_vector()` to renormalize β₀, so an overall factor on all input phase components does not affect the normalized result.

```c
#include "rt_eap_mie_phase.h"

/* Adapter outside the public API (work order section 7.2). */
static int eap_phase_to_moments(unsigned species_id, double wl_nm,
                                const double *theta_deg, int n_theta,
                                int lmax, int mie_n_mu,
                                double *betal, double *gammal,
                                double *alphal, double *zetal)
{
    double *p11 = malloc((size_t)n_theta * sizeof *p11);
    double *p12 = malloc((size_t)n_theta * sizeof *p12);
    double *p33 = malloc((size_t)n_theta * sizeof *p33);
    if (!p11 || !p12 || !p33) { free(p11); free(p12); free(p33); return -1; }

    int rc = rt_eap_mie_phase_compute(species_id, &wl_nm, 1,
                                      theta_deg, (size_t)n_theta,
                                      p11, p12, p33);
    if (rc == RT_EAP_PHASE_OK)
        rc = rt_aerosol_compute_vector_legendre_gauss(
                 p11, p12, p33, theta_deg, n_theta, lmax, mie_n_mu,
                 betal, gammal, alphal, zetal);

    free(p11); free(p12); free(p33);
    return rc;
}
```

### Add species to a solver using the file interface

The baseline used one enumeration, a name array and a filename array. The example kept the original three entries' IDs and filenames to preserve existing batch grids and regression outputs. It avoided automatic cache replacement before verification (Appendix C).

1. Extend `organic_phyto_group_t` in `src/rt_iop_organic.h` with the 17 EAP groups.

```c
typedef enum {
    ORGANIC_PHYTO_PICO  = 0,
    ORGANIC_PHYTO_NANO  = 1,
    ORGANIC_PHYTO_MICRO = 2,
    /* Seventeen EAP groups. */
    ORGANIC_PHYTO_EAP_DIATOMS_PENNATE = 3,
    ORGANIC_PHYTO_EAP_CHLOROPHYTES,
    ORGANIC_PHYTO_EAP_DIATOMS_CENTRIC,
    ORGANIC_PHYTO_EAP_CRYPTOPHYTES,
    ORGANIC_PHYTO_EAP_CYANO_BLUE,
    ORGANIC_PHYTO_EAP_CYANO_RED,
    ORGANIC_PHYTO_EAP_DINOFLAGELLATES,
    ORGANIC_PHYTO_EAP_EUSTIGMATOPHYTES,
    ORGANIC_PHYTO_EAP_HAPTO_PAVLOVACEAE,
    ORGANIC_PHYTO_EAP_PELAGOPHYTES,
    ORGANIC_PHYTO_EAP_PRASINOPHYTES,
    ORGANIC_PHYTO_EAP_PROCHLOROCOCCUS,
    ORGANIC_PHYTO_EAP_HAPTO_PRYMNESIACEAE,
    ORGANIC_PHYTO_EAP_RAPHIDOPHYTES,
    ORGANIC_PHYTO_EAP_RHODOPHYTES,
    ORGANIC_PHYTO_EAP_SYNECHOCOCCUS,
    ORGANIC_PHYTO_EAP_MICROCYSTIS,
    ORGANIC_PHYTO_GROUP_COUNT
} organic_phyto_group_t;
```

2. Add the names and filenames to `k_group_name[]` and `k_phyto_file[]` in `src/rt_iop_organic.c` in the same order. The names are the values accepted by `--ocrt-phyto-group`. The first three filenames shown here are the historical integration example. The option guide above gives their current aliases.

```c
static const char *const k_group_name[ORGANIC_PHYTO_GROUP_COUNT] = {
    "pico", "nano", "micro",
    "eap_diatoms_pennate", "eap_chlorophytes", "eap_diatoms_centric",
    "eap_cryptophytes", "eap_cyano_blue", "eap_cyano_red",
    "eap_dinoflagellates", "eap_eustigmatophytes", "eap_hapto_pavlovaceae",
    "eap_pelagophytes", "eap_prasinophytes", "eap_prochlorococcus",
    "eap_hapto_prymnesiaceae", "eap_raphidophytes", "eap_rhodophytes",
    "eap_synechococcus", "eap_microcystis"
};
static const char *const k_phyto_file[ORGANIC_PHYTO_GROUP_COUNT] = {
    "pico_Synechococcus_EAP.mie", "nano_Haptophytes_EAP.mie",
    "Diatoms_centric_EAP.mie",
    "EAP_00_Diatoms_pennate_D6.mie",   "EAP_01_Chlorophytes_D8.mie",
    "EAP_02_Diatoms_centric_D6.mie",   "EAP_03_Cryptophytes_D6.mie",
    "EAP_04_Cyano_blue_D6.mie",        "EAP_05_Cyano_red_D6.mie",
    "EAP_06_Dinoflagellates_D24.mie",  "EAP_07_Eustigmatophytes_D6.mie",
    "EAP_08_Hapto_Pavlovaceae_D6.mie", "EAP_09_Pelagophytes_D3.mie",
    "EAP_10_Prasinophytes_D3.mie",     "EAP_11_Prochlorococcus_D0p5.mie",
    "EAP_12_Hapto_Prymnesiaceae_D4.mie", "EAP_13_Raphidophytes_D24.mie",
    "EAP_14_Rhodophytes_D6.mie",       "EAP_15_Synechococcus_D1p2.mie",
    "EAP_16_Microcystis_D5.mie"
};
```

3. Update the help text in `src/main.c` (near line 279 of the baseline). The parser `rt_iop_organic_group_parse()` traverses the name array and picks up the added names automatically.

## Optical assumptions and sampling

The catalog records the source of each fixed parameter in `tools/eap_catalog_freeze.py`.

| Parameter | Value | Basis recorded in the integration guide |
|---|---|---|
| Surrounding medium refractive index | 1.334 | Equation 1 of the source study |
| Maximum unpackaged specific absorption | 0.027 m²/mg at 675 nm | Johnsen et al. (1994) |
| Normalization wavelength | 675 nm | Equation 1 of the source study |
| Intracellular chlorophyll concentration | 2 kg/m³ | Only tested value for which the shell's refractive index remained above that of water |
| Effective variance of size distribution | 0.6 | Source study |
| Eukaryote shell volume fraction | 0.2 | Source study, checked by inversion |
| Eukaryote shell real refractive index | 1.10 | Source study, checked by inversion |
| Eukaryote core real refractive index | 1.02 | Source study |
| *Microcystis* shell volume fraction | 0.5 | Matthews & Bernard (2013) |
| *Microcystis* shell real refractive index | 1.12 | Matthews & Bernard (2013) |
| Gas vacuole refractive index | n = 333λ⁻¹·⁹⁴ + 0.82, k = 2.28 × 10⁷ λ⁻⁴·⁶⁶ + 1.08 × 10⁻⁵ | Matthews & Bernard (2013) |
| Hilbert-transform grid | 300–1000 nm in 1 nm steps | Edge-effect and convergence check |
| Diameter sampling interval | 0.05 µm | Convergence check found equal results for intervals ≤ 0.10 µm |
| Diameter integration upper limit | 5.5 × effective diameter | Cross-section-weighted tail of the distribution |

The integration record traces the public EAP CSV's **655 nm** shell imaginary-index normalization to an index in a source-code comment. On the 1 nm grid, it identified 675 nm as the 255th sample instead of the 275th. For four species, the record reproduced the species-specific scaling factors (1.35–3.05) to within 1%. At 655 nm, shell real indices for 15 of 17 groups fell outside the original authors' stated 1.06–1.22 range, pelagophytes fell below water, and the maximum linear polarization lost its size dependence (0.95 for both 6 µm diatoms and 1.2 µm *Synechococcus*). The generator uses **675 nm**. It therefore gives different absorption and scattering values from the public CSV. The July audit closed E5 by identifying the cause of the discrepancy.

## Validation recorded for the July baseline

| Gate | Test | Result at that time |
|---|---|---|
| E0 | Freeze catalog provenance | Source SHA-256 hashes recorded in the include file header |
| E1 | API and error handling | Test program available. Sanitizer had not run. |
| E2 | Independent Mie comparison | Four cases had bit-identical Qext and Qsca, with phase-component differences of 10⁻¹⁴. |
| E3 | Normalization and physical checks | Residual 10⁻¹⁵ (limit 10⁻⁸). P33/P11 was +1 at 0° and −1 at 180°. |
| E4 | Convergence | An eightfold change in order margin preserved 12 digits. Diameter steps ≤ 0.10 µm agreed. |
| E5 | Three legacy species | Source of differences identified above. |
| E6–E10 | Moment closure, RT, performance and regressions | Tests pending in the integration record. |

The original Fortran used a fixed starting order `NMX1 = 1500` in the downward recurrence. The record reports instability for size parameters above 1350 and cites approximately 180 µm at 400 nm as a diameter limit. Its numerical comparison already shows a discrepancy at 150 µm. Raphidophytes with effective diameter 60 µm and diatoms with effective diameter 48 µm have distribution tails beyond the range the legacy routine could reliably calculate.

| Diameter (µm) | Size parameter | C Qext | Original Fortran Qext |
|---:|---:|---:|---:|
| 100 | 1048 | 2.03123 | 2.03123 |
| 150 | 1572 | 2.01955 | 2.95496 |
| 200 | 2095 | 2.00986 | 3.09121 |
| 340 | 3562 | 2.00823 | −0.15901 |

The legacy files sampled diameter every 1 µm. The estimated interference period at the wavelength in water was about 0.1 µm, causing angular oscillations in the legacy phase functions. For centric diatoms at 443 nm over the smooth 90–170° interval, the record reported the following ripple magnitudes.

| Input | Median ripple | Maximum ripple |
|---|---:|---:|
| Legacy file | 0.01046 | 0.7101 |
| Updated sampling at 0.05 µm | 0.00008 | 0.0033 |

On one core, the baseline timing was 0.5 s for three wavelengths, 361 angles and an effective diameter of 6 µm, or approximately 2 s for 12 wavelengths. Runtime stayed unchanged when callers did not invoke the generator.

The integration record listed these remaining checks: E6 moment closure (`beta[0]=1` and angular reconstruction), E7 fixed-IOP RT with independent I/Q/U scatter plots, E9 concurrent calls, repeatability and sanitizers, and E10 comparison of 72 legacy physics runs and the 600-cell regression table at byte level. It also listed production of all 70 combinations and a consolidated validation table for the 17 species.

[Korean integration guide](EAP_PHASE_INTEGRATION.md)
