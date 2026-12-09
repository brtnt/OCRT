/* Absorption changes extinction, but cannot create scattering optical depth. */
#include <math.h>
#include <stdio.h>
#include "rt_absorption.h"
#include "rt_atm.h"

static int check_cell(double cross_section)
{
    double altitudes[] = {0.0, 1.0}, density[] = {1e19, 1e19};
    double mixture[] = {1e5, 1e5}, zeros[] = {0.0, 0.0};
    double waves[] = {760.0, 762.0}, sigma[] = {cross_section, cross_section};
    rt_absorption_t gas = {0};
    gas.atm.n_levels = 2;
    gas.atm.z_km = altitudes;
    gas.atm.n_total_cm3 = density;
    for (int g = 0; g < RT_N_GAS; ++g) gas.atm.mr[g] = zeros;
    gas.atm.mr[RT_GAS_O2] = mixture;
    gas.xsec[RT_GAS_O2] = (rt_xsec_t){.available=1, .n_layers=1, .n_wl=2,
                                        .wl_nm=waves, .sigma_cm2=sigma};
    gas.initialized = 1;

    double levels[] = {1.0, 0.0}, h[] = {0.0, 0.2}, beam[2], absorption[1];
    double particle[] = {0.25, 0.4}, molecular[] = {0.75, 0.5};
    rt_atm_t atm = {.n_layers=1, .mu_sun=0.8, .z_km_level=levels, .h=h,
                    .ch=beam, .xdel=particle, .ydel=molecular, .tau_abs_layer=absorption};
    if (rt_atm_apply_gas_absorption(&atm, (const struct rt_absorption_state *)&gas, 761) != 0)
        return 1;

    /* 1 km of 1e18 O2 molecules/cm3 gives a column of 1e23 molecules/cm2. */
    const double extinction = 0.2 + cross_section * 1e23;
    const double particle_depth[] = {0.05, 0.08}, molecular_depth[] = {0.15, 0.10};
    if (fabs(h[1] - extinction) > 1e-12) return 1;
    for (int k = 0; k < 2; ++k) {
        if (fabs(particle[k] * extinction - particle_depth[k]) > 1e-12 ||
            fabs(molecular[k] * extinction - molecular_depth[k]) > 1e-12) {
            fprintf(stderr, "Incorrect scattering depth at level %d with sigma=%g\n",
                    k, cross_section);
            return 1;
        }
    }
    return 0;
}

int main(void)
{
    return check_cell(0.0) || check_cell(5e-24);
}
