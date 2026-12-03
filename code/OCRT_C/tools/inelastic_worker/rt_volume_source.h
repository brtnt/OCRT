#ifndef OCRT_RT_VOLUME_SOURCE_H
#define OCRT_RT_VOLUME_SOURCE_H

#include "rt_types.h"

typedef struct rt_volume_source {
    double wavelength_nm;
    double additional_loss_m1;
    int nlevels;
    /* Each row contains physical depth [m] followed by xx yy zz xy xz yz of
     * a real symmetric emissivity tensor [W m^-3 sr^-1 nm^-1]. */
    double (*profile)[7];
} rt_volume_source_t;

/* Initialize source to zero before loading.  The caller owns the profile. */
int rt_volume_source_load(const char *path, rt_volume_source_t *source);
void rt_volume_source_free(rt_volume_source_t *source);

/* Build an optical grid containing every supplied source knot, subdividing
 * intervals to respect the requested maximum layer thickness.  A null tau
 * pointer returns the required number of layers without writing. */
int rt_volume_source_grid(const rt_volume_source_t *source, int nominal_layers,
                          double extinction, double *tau);
int rt_volume_source_mode(const rt_volume_source_t *source, const rt_atm_t *atm,
                          int mode, double extinction, double *i, double *q, double *u);
#endif
