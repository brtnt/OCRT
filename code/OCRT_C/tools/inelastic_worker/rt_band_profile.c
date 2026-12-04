#include "rt_band_profile.h"
#include <math.h>
#include <stdio.h>
#include <string.h>

int rt_band_profile_load(const char *path, int gas, const rt_absorption_t *state,
                         rt_band_profile_t *profile) {
    const rt_afgl_atm_t *atm = &state->atm;
    if (atm->n_levels != RT_BAND_AFGL_LAYERS + 1 ||
        (gas != RT_GAS_O2 && gas != RT_GAS_H2O)) {
        fprintf(stderr, "band gas profile requires the reference AFGL grid and O2 or H2O\n");
        return -1;
    }
    FILE *f = fopen(path, "r");
    if (!f) {
        fprintf(stderr, "cannot open band gas profile '%s'\n", path);
        return -1;
    }
    char line[512], extra;
    int row = 0;
    *profile = (rt_band_profile_t){.gas = gas};
    for (; row < RT_BAND_AFGL_LAYERS; ++row) {
        double lo, hi, tau, column;
        if (!fgets(line, sizeof(line), f) ||
            (!strchr(line, '\n') && !feof(f)) ||
            sscanf(line, "%lf %lf %lf %lf %c", &lo, &hi, &tau, &column, &extra) != 4 ||
            !isfinite(lo) || !isfinite(hi) || !isfinite(tau) || !isfinite(column) ||
            tau < 0.0 || column <= 0.0 || hi <= lo ||
            fabs(lo - atm->z_km[row]) > 1e-9 || fabs(hi - atm->z_km[row + 1]) > 1e-9)
            goto invalid;
        /* Both the reference spectrum and the native AFGL integration use
         * trapezoidal molecular columns between these altitude boundaries. */
        double n_lo = atm->n_total_cm3[row] * atm->mr[gas][row] * 1e-6;
        double n_hi = atm->n_total_cm3[row + 1] * atm->mr[gas][row + 1] * 1e-6;
        double expected = 0.5 * (n_lo + n_hi) * (hi - lo) * 1e5;
        if (!(expected > 0.0) || fabs(column - expected) > expected * 1e-6)
            goto invalid;
        profile->effective_cross_section[row] = tau / column;
        profile->total_tau += tau;
        if (!isfinite(profile->effective_cross_section[row]) || !isfinite(profile->total_tau))
            goto invalid;
    }
    if (fscanf(f, " %c", &extra) == 1 || ferror(f)) goto invalid;
    if (state->column_eff[gas] == 0.0 && profile->total_tau > 0.0) {
        fclose(f);
        fprintf(stderr, "nonzero band gas profile conflicts with a zero gas column\n");
        return -1;
    }
    fclose(f);
    return 0;

invalid:
    fclose(f);
    fprintf(stderr, "invalid band gas profile '%s' near AFGL layer %d "
            "(expected 39 reference altitude pairs, nonnegative tau and the matching gas columns)\n",
            path, row + 1);
    return -1;
}

double rt_band_profile_layer(const rt_absorption_t *state, double z_lo, double z_hi) {
    const rt_band_profile_t *p = state->band_profile;
    const rt_afgl_atm_t *atm = &state->atm;
    double tau = 0.0;
    for (int i = 0; i < RT_BAND_AFGL_LAYERS; ++i) {
        double lo = fmax(z_lo, atm->z_km[i]);
        double hi = fmin(z_hi, atm->z_km[i + 1]);
        if (lo < hi)
            tau += rt_afgl_layer_column(atm, p->gas, lo, hi) * p->effective_cross_section[i];
    }
    return tau;
}

void rt_band_elastic_toa(const rt_result_t *r, double sza_deg, double f0, double toa[3]) {
    /* The public ocean reflectances apply the atmospheric and water-source
     * normalization separately. Raw ocean I_TOA combines unlike conventions. */
    const double irradiance = f0*cos(sza_deg*RT_F_SOLAR_PI/180.0)/RT_F_SOLAR_PI;
    toa[0] = r->rho_I*irradiance;
    toa[1] = r->rho_Q*irradiance;
    toa[2] = r->rho_U*irradiance;
}

int rt_band_elastic_print(double wavelength, double sza_deg, double native_f0, const rt_result_t *r) {
    if (!r->converged || !isfinite(native_f0) || native_f0 <= 0.0) {
        fprintf(stderr, "band elastic transport: unconverged solve or invalid incident flux\n");
        return -1;
    }
    double ed = r->Ed_0plus_air / native_f0, direct = r->Ed_0plus_direct / native_f0;
    double diffuse = r->Ed_0plus_diffuse / native_f0;
    double i = r->Lu_0plus_view / native_f0, q = r->Qu_0plus_view / native_f0;
    double u = r->Uu_0plus_view / native_f0;
    if (!isfinite(ed) || !isfinite(direct) || !isfinite(diffuse) ||
        !isfinite(i) || !isfinite(q) || !isfinite(u) || ed < 0.0 || direct < 0.0 || i < 0.0 ||
        diffuse < -1e-12 * ed || hypot(q, u) > i * (1.0 + 1e-8) + 1e-25) {
        fprintf(stderr, "band elastic transport: invalid surface irradiance or water-leaving Stokes vector\n");
        return -1;
    }
    double toa[3];
    rt_band_elastic_toa(r, sza_deg, 1.0, toa);
    printf("OCRT_BAND_ELASTIC wavelength_nm=%.17g Ed_per_F0=%.17g "
           "Ed_direct_per_F0=%.17g Ed_diffuse_per_F0=%.17g "
           "Lu_per_F0_I=%.17g Lu_per_F0_Q=%.17g Lu_per_F0_U=%.17g "
           "Ltoa_per_F0_I=%.17g Ltoa_per_F0_Q=%.17g Ltoa_per_F0_U=%.17g\n",
           wavelength, ed, direct, diffuse, i, q, u,
           toa[0], toa[1], toa[2]);
    return 0;
}
