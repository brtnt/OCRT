#ifndef RT_EXCITATION_CAPTURE_H
#define RT_EXCITATION_CAPTURE_H

#include <stdio.h>
#include "rt_types.h"
#include "rt_water_rt.h"

/* Review-only hook. One instance per monochromatic coupled ocean solve. */
typedef struct ocrt_excitation_capture {
    const char *path;
    FILE *stream;
    double f0, native_toa, native_water, radiance_scale;
    int nz, nq, nsky, nm, converged, max_orders;
    double worst_residual, a_chl, a_cdom, a_water, b_water;
} ocrt_excitation_capture_t;

int rt_excitation_mode(ocrt_excitation_capture_t *cap, int m, const rt_atm_t *atm,
    const rt_water_rt_options_t *opts, double wavelength, double native_water,
    double mu_beam, double extinction, const double *i, const double *q, const double *u);
int rt_excitation_finish(ocrt_excitation_capture_t *cap, const rt_result_t *res);
void rt_excitation_discard(ocrt_excitation_capture_t *cap);
#endif
