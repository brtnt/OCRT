#include "rt_volume_observation.h"
#include "rt_volume_source.h"
#include <math.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

static int passive(const double s[3]) {
    if (!isfinite(s[0]) || !isfinite(s[1]) || !isfinite(s[2]) || s[0] < 0.0)
        return 0;
    return hypot(s[1],s[2]) <= s[0]*(1.0+1e-8);
}

int rt_volume_observe(rt_volume_observation_t *v, const rt_case_t *cs,
                      const rt_water_rt_options_t *medium,
                      const rt_water_iop_lut_t *aw, const rt_water_iop_psi_T_lut_t *psi,
                      double temperature, double salinity, double n, double native_toa,
                      const rt_result_t *elastic) {
    v->ready = 0;
    if (!(elastic->converged && native_toa>0. && isfinite(native_toa) && v->f0>0.)) {
        fprintf(stderr,"volume transport: elastic water solution or emission-band normalization unavailable\n");
        return -1;
    }
    const double solar_scale = v->f0/native_toa;
    v->native_toa = native_toa;
    v->ed = elastic->Ed_0plus_air * solar_scale;
    v->ed_direct = elastic->Ed_0plus_direct * solar_scale;
    v->ed_diffuse = elastic->Ed_0plus_diffuse * solar_scale;
    if (!(isfinite(v->ed) && v->ed>0. && isfinite(v->ed_direct) && isfinite(v->ed_diffuse))) {
        fprintf(stderr,"volume transport: undefined Rrs, emission-band surface Ed is not positive and finite\n");
        return -1;
    }
    rt_volume_source_t source = {0};
    if (rt_volume_source_load(v->source_path,&source) != 0) {
        fprintf(stderr,"volume transport: failed to read source profile '%s'\n",v->source_path);
        return -1;
    }
    /* Reuse native elastic scattering, internal reflection and water-to-air
     * transmission at the emission wavelength. Solar and sky forcing already
     * entered the prescribed emission field at its excitation wavelengths. */
    rt_water_rt_options_t o = *medium;
    o.volume_source = &source;
    o.ext_top_mu = NULL;
    o.ext_top_I = o.ext_top_Q = o.ext_top_U = NULL;
    o.ext_top_n = 0;
    o.ext_top_m_max = -1;
    o.excitation_capture = NULL;
    o.bypass_grid_cache = 1;
    rt_water_rt_result_t r = {0};
    /* The native surface operator multiplies radiance by F_sun/pi. Its
     * unit multiplier here preserves the physical units of the volume source. */
    int rc = rt_water_rt_sos_pure(cs->sza_deg,cs->vza_deg,cs->raa_deg,cs->wavelength_nm,
                                  temperature,salinity,n,M_PI,aw,psi,&o,&r);
    rt_volume_source_free(&source);
    if (rc != 0 || !r.all_converged) {
        fprintf(stderr,"volume transport: emitted-field solve failed rc=%d converged=%d residual=%.8g\n",
                rc,r.all_converged,r.max_residual);
        return -1;
    }
    v->lu_air[0]=r.I_0plus_view; v->lu_air[1]=r.Q_0plus_view; v->lu_air[2]=r.U_0plus_view;
    v->lu_water[0]=r.I_0minus_view; v->lu_water[1]=r.Q_0minus_view; v->lu_water[2]=r.U_0minus_view;
    if (!passive(v->lu_air) || !passive(v->lu_water)) {
        fprintf(stderr,"volume transport: nonphysical emitted Stokes at surface view\n");
        return -1;
    }
    v->elastic_rrs[0]=elastic->R_rs_0plus;
    v->elastic_rrs[1]=elastic->R_rs_0plus_Q;
    v->elastic_rrs[2]=elastic->R_rs_0plus_U;
    for (int k=0; k<3; ++k) {
        v->delta_rrs[k] = v->lu_air[k]/v->ed;
        v->total_rrs[k] = v->elastic_rrs[k]+v->delta_rrs[k];
        if (!isfinite(v->total_rrs[k])) return -1;
    }
    v->z_max = r.z_max_used;
    v->tau_max = r.tau_max_used;
    v->n_water = n;
    double theta = cs->vza_deg * (M_PI/180.);
    v->mu_air = cos(theta);
    /* Flat-interface Snell reference view; the rough operator integrates
     * the full incident-water field over facets for this air-side view. */
    double sin_w = sin(theta)/n;
    v->mu_water = sqrt(1.-sin_w*sin_w);
    v->surface_route = r.volume_escape_route;
    v->orders = r.max_orders_used;
    v->residual = r.max_residual;
    v->ready = 1;
    return 0;
}

static void print_iqu(FILE *out, const char *key, const double s[3]) {
    fprintf(out," %s_I=%.17g %s_Q=%.17g %s_U=%.17g",key,s[0],key,s[1],key,s[2]);
}

void rt_volume_observation_print(FILE *out, double wavelength, const rt_volume_observation_t *v) {
    fprintf(out,"OCRT_VOLUME_RESULT wavelength_nm=%.17g f0=%.17g native_toa=%.17g"
            " z_max_m=%.17g tau_max=%.17g n_water=%.17g mu_air=%.17g mu_water=%.17g"
            " orders=%d surface_route=%d converged=1 residual=%.17g Ed_air=%.17g Ed_direct=%.17g Ed_diffuse=%.17g",
            wavelength,v->f0,v->native_toa,v->z_max,v->tau_max,v->n_water,v->mu_air,v->mu_water,
            v->orders,v->surface_route,v->residual,v->ed,v->ed_direct,v->ed_diffuse);
    print_iqu(out,"Lu_air",v->lu_air);
    print_iqu(out,"Lu_water",v->lu_water);
    print_iqu(out,"elastic_rrs",v->elastic_rrs);
    print_iqu(out,"delta_rrs",v->delta_rrs);
    print_iqu(out,"total_rrs",v->total_rrs);
    fputc('\n',out);
}

