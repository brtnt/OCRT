#ifndef OCRT_REVIEW_VOLUME_OBSERVATION_H
#define OCRT_REVIEW_VOLUME_OBSERVATION_H

#include <stdio.h>
#include "rt_types.h"
#include "rt_solver.h"
#include "rt_water_rt.h"

/* One emission band, one air-side view. Only populated for the review CLI. */
typedef struct rt_volume_observation {
    const char *source_path;
    double f0;
    double native_toa, ed, ed_direct, ed_diffuse;
    double lu_air[3], lu_water[3], elastic_rrs[3], delta_rrs[3], total_rrs[3];
    double z_max, tau_max, n_water, mu_air, mu_water, residual;
    int orders, surface_route, ready;
    int toa_requested, coupling_iterations;
    double toa_elastic[3], toa_inelastic[3], toa_total[3], lu_coupled[3];
    double ed_return, coupling_residual;
} rt_volume_observation_t;

int rt_volume_observe(rt_volume_observation_t *v, const rt_case_t *cs,
                      const rt_options_t *options, const rt_aerosol_input_t *aerosol,
                      const rt_water_rt_options_t *medium,
                      const rt_water_iop_lut_t *aw, const rt_water_iop_psi_T_lut_t *psi,
                      double temperature, double salinity, double n, double native_toa, double tau_air,
                      const rt_result_t *elastic);
void rt_volume_observation_print(FILE *out, double wavelength, const rt_volume_observation_t *v);

#endif
