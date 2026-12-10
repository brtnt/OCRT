/* Full-direction sheets for one independent wind and solar angle. */
#include <math.h>
#include <stdio.h>
#include "fd_standard.h"
#include "rt_band_profile.h"
#include "rt_solver.h"

double fd_pi_l_over_f0[FD_VZA][FD_RAA][3];
int fd_standard_active;

int fd_standard_run(rt_case_t *scene, rt_options_t *options, rt_absorption_t *absorption,
                    const char *input_path, const char *output_path) {
    enum { NL = RT_BAND_AFGL_LAYERS, NDIR = FD_VZA * FD_RAA };
    if (!input_path || !output_path || !absorption || absorption->atm.n_levels != NL + 1 ||
        !options->pssa || options->ipss_coupled || options->n_layers != 40 ||
        options->n_mu != 24 || options->sos.max_iterations != 128 || options->sos.tolerance != 1e-7 ||
        scene->surface != RT_SURFACE_BLACK_FRESNEL_OCEAN || !scene->decouple_sunglint ||
        scene->aerosol_on || scene->vza_deg != 0.0 || scene->raa_deg != 0.0) {
        fprintf(stderr, "FD worker requires the standard 40-layer basic IPSS black Fresnel ocean scene.\n");
        return 2;
    }

    double vza[FD_VZA], raa[FD_RAA], rho[3][NDIR], o2_column[NL];
    rt_lut_grid_out_t grid = {.n_vza = FD_VZA, .n_raa = FD_RAA, .vza_deg = vza, .raa_deg = raa,
                              .rho_I = rho[0], .rho_Q = rho[1], .rho_U = rho[2]};
    for (int i = 0; i < FD_VZA; ++i) vza[i] = 2.5 * i;
    for (int i = 0; i < FD_RAA; ++i) raa[i] = 5.0 * i;
    const rt_afgl_atm_t *af = &absorption->atm;
    for (int i = 0; i < NL; ++i) {
        const double lo = af->n_total_cm3[i] * af->mr[RT_GAS_O2][i] * 1.e-6;
        const double hi = af->n_total_cm3[i+1] * af->mr[RT_GAS_O2][i+1] * 1.e-6;
        o2_column[i] = 0.5 * (lo + hi) * (af->z_km[i+1] - af->z_km[i]) * 1.e5;
        if (!(o2_column[i] > 0)) return 2;
    }

    FILE *input = fopen(input_path, "rb");
    if (!input) { perror(input_path); return 1; }
    FILE *output = fopen(output_path, "wb");
    if (!output) { perror(output_path); fclose(input); return 1; }
    rt_band_profile_t profile = {.gas = RT_GAS_O2, .toa_transport = 1};
    absorption->band_profile = &profile;
    fd_standard_active = 1;
    double row[1 + NL];
    int count = 0, status = 1;
    size_t bytes;
    /* Each row holds one representative wavelength and its 39 AFGL optical depths. */
    while ((bytes = fread(row, 1, sizeof(row), input)) == sizeof(row)) {
        if (!(row[0] >= 349.5 && row[0] <= 1100.5)) goto done;
        scene->wavelength_nm = row[0];
        profile.total_tau = 0.;
        for (int i = 0; i < NL; ++i) {
            if (!(row[i+1] >= 0) || !isfinite(row[i+1])) goto done;
            profile.effective_cross_section[i] = row[i+1] / o2_column[i];
            profile.total_tau += row[i+1];
        }
        rt_result_t result = {0};
        if (rt_solve_case_pol_lut(scene, options, NULL, &result, &grid) || !result.converged) goto done;
        for (int iv = 0; iv < FD_VZA; ++iv)
            for (int ia = 0; ia < FD_RAA; ++ia)
                for (int c = 0; c < 3; ++c)
                    if (!isfinite(fd_pi_l_over_f0[iv][ia][c])) goto done;
        if (fwrite(fd_pi_l_over_f0, sizeof(fd_pi_l_over_f0), 1, output) != 1) goto done;
        ++count;
    }
    if (bytes == 0 && !ferror(input) && count > 0) status = 0;
done:
    if (status) fprintf(stderr, "Invalid FD gas row or unconverged transport after %d rows.\n", count);
    if (fclose(output)) status = 1;
    fclose(input);
    fd_standard_active = 0;
    absorption->band_profile = NULL;
    return status;
}
