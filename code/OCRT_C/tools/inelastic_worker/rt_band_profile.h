#ifndef OCRT_BAND_PROFILE_H
#define OCRT_BAND_PROFILE_H

#include "rt_absorption.h"
#include "rt_types.h"

/* Profile data shipped with the resolved-gas quadrature use the 40 native
 * US Standard Atmosphere boundaries. Optical depth includes the requested
 * abundance. The fourth column remains the unscaled reference column. */
#define RT_BAND_AFGL_LAYERS 39
typedef struct rt_band_profile {
    int gas;
    int toa_transport;
    double total_tau;
    double effective_cross_section[RT_BAND_AFGL_LAYERS];
} rt_band_profile_t;

int rt_band_profile_load(const char *path, int gas, const rt_absorption_t *state,
                         rt_band_profile_t *profile);
double rt_band_profile_layer(const rt_absorption_t *state, double z_lo, double z_hi);
void rt_band_elastic_toa(const rt_result_t *result, double sza_deg, double f0, double toa[3]);
int rt_band_elastic_print(double wavelength, double sza_deg, double native_f0, const rt_result_t *result);

#endif
