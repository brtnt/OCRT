#ifndef OCRT_REVIEW_VOLUME_OBSERVATION_H
#define OCRT_REVIEW_VOLUME_OBSERVATION_H

#include <stdio.h>
#include "rt_types.h"
#include "rt_water_rt.h"

/* One emission band, one air-side view. Only populated for the review CLI. */
typedef struct rt_volume_observation {
    const char *source_path;
    double f0;
    double native_toa, ed, ed_direct, ed_diffuse;
    double lu_air[3], lu_water[3], elastic_rrs[3], delta_rrs[3], total_rrs[3];
    double z_max, tau_max, n_water, mu_air, mu_water, residual;
    int orders, surface_route, ready;
} rt_volume_observation_t;

int rt_volume_observe(rt_volume_observation_t *v, const rt_case_t *cs,
                      const rt_water_rt_options_t *medium,
                      const rt_water_iop_lut_t *aw, const rt_water_iop_psi_T_lut_t *psi,
                      double temperature, double salinity, double n, double native_toa,
                      const rt_result_t *elastic);
void rt_volume_observation_print(FILE *out, double wavelength, const rt_volume_observation_t *v);

#endif
