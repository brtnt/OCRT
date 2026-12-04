#include "rt_volume_observation.h"
#include "rt_volume_source.h"
#include "rt_air_water_coupling.h"
#include "rt_angle_grid.h"
#include "rt_band_profile.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

static int passive(const double s[3]) {
    if (!isfinite(s[0]) || !isfinite(s[1]) || !isfinite(s[2]) || s[0] < 0.0)
        return 0;
    return hypot(s[1],s[2]) <= s[0]*(1.0+1e-8);
}

/* The volume tensor has modes 0..2. Horizontal stratification and the
 * azimuthally symmetric interface conserve m in every subsequent scattering. */
static int transport_toa(rt_volume_observation_t *v, const rt_case_t *cs,
                         const rt_options_t *options, const rt_aerosol_input_t *aerosol,
                         const rt_water_iop_lut_t *aw, const rt_water_iop_psi_T_lut_t *psi,
                         double temperature, double salinity, double n, double tau_air,
                         rt_water_rt_options_t *water, rt_water_rt_result_t *r) {
    const int scattering = cs->rayleigh_on || (aerosol && aerosol->tau_a * aerosol->ssa_a > 0.0);
    const double mu = cos(cs->vza_deg*M_PI/180.0);
    if (!isfinite(tau_air) || tau_air < 0.0 || !(mu > 0.0)) return -1;
    if (tau_air == 0.0 || !scattering) {
        const double transmission = exp(-tau_air/mu);
        memcpy(v->lu_coupled, v->lu_air, sizeof(v->lu_air));
        for (int s=0; s<3; ++s) v->toa_inelastic[s] = transmission*v->lu_air[s];
        return 0;
    }

    rt_uangles_t air;
    int view;
    if (rt_uangles_init(&air, water->n_mu_water) ||
        rt_uangles_add(&air, mu, &view)) return -1;
    const int modes = 2, na = air.n_total, nw = r->n_mu_water_filled;
    if (nw < 2 || r->m_max_filled < modes) return -1;
    const size_t ashape = (size_t)(modes+1)*na, wshape = (size_t)(modes+1)*nw;
    double *up = calloc(3*ashape, sizeof(double));
    double *top = calloc(3*wshape, sizeof(double));
    rt_atm_boa_export_t back = {0};
    rt_aw_coupled_field_t sky = {0};
    int status = -1;
    if (!up || !top || rt_atm_boa_export_alloc(&back, modes, na) ||
        rt_aw_coupled_field_alloc(&sky, modes, nw)) goto finish;

    rt_case_t ac = *cs;
    ac.surface = cs->wind_speed > 0 ? RT_SURFACE_BLACK_FRESNEL_OCEAN : RT_SURFACE_FLAT;
    ac.F_sun = M_PI;
    ac.n_water = n;
    ac.decouple_sunglint = 1;
    rt_options_t ao = *options;
    ao.n_mu = water->n_mu_water;
    ao.fourier_m_max = modes;
    ao.view_as_node = 1;
    ao.bottom_source_only = 1;
    /* The legacy 20-order ceiling was selected for illumination from above.
     * A unit source launched at the bottom of a UV Rayleigh atmosphere can
     * require more orders. Keep its residual criterion and stop as soon as met. */
    if (ao.sos.max_iterations < 128) ao.sos.max_iterations = 128;
    ao.volume_observation = NULL;
    ao.excitation_capture = NULL;
    ao.toa_view_per_m_I = ao.toa_view_per_m_Q = ao.toa_view_per_m_U = NULL;
    ao.ext_bottom_per_m_I = up;
    ao.ext_bottom_per_m_Q = up+ashape;
    ao.ext_bottom_per_m_U = up+2*ashape;
    ao.ext_bottom_n_mu = na;
    ao.ext_bottom_m_max = modes;

    water->ext_top_n = nw;
    water->ext_top_m_max = modes;
    water->ext_top_mu = r->mu_water_pos;
    water->ext_top_I = top;
    water->ext_top_Q = top+wshape;
    water->ext_top_U = top+2*wshape;
    for (int pass=1; pass<=options->sos.max_iterations; ++pass) {
        if (rt_air_water_couple_water_to_atm(r->I_up_per_m, r->Q_up_per_m, r->U_up_per_m,
                r->mu_water_pos, r->w_water_pos, nw, modes, n, cs->q_convention,
                cs->wind_speed, cs->sigma_type, air.mu, na, air.w,
                up, up+ashape, up+2*ashape)) goto finish;

        /* Some native SOS stopping tests use an absolute floor. Carry a unit
         * boundary through the linear atmosphere, then restore physical units. */
        double scale = 0.0;
        for (size_t k=0; k<3*ashape; ++k) {
            if (!isfinite(up[k])) goto finish;
            scale = fmax(scale, fabs(up[k]));
        }
        v->lu_coupled[0] = r->I_0plus_view;
        v->lu_coupled[1] = r->Q_0plus_view;
        v->lu_coupled[2] = r->U_0plus_view;
        if (scale == 0.0) { status = 0; break; }
        for (size_t k=0; k<3*ashape; ++k) up[k] /= scale;
        rt_result_t atmosphere = {0};
        const int arc = rt_solve_case_pol_for_ocean(&ac, &ao, aerosol, &atmosphere, &back);
        if (arc || !atmosphere.converged) {
            fprintf(stderr,"volume TOA: atmosphere pass %d failed, status=%d orders=%d/%d\n",
                    pass, arc, atmosphere.n_orders_used, ao.sos.max_iterations);
            goto finish;
        }
        if (rt_air_water_couple_atm_to_water(&back, n, cs->q_convention,
                r->mu_water_pos, nw, air.w, cs->wind_speed, cs->sigma_type, &sky)) {
            fprintf(stderr,"volume TOA: air-to-water transmission failed on pass %d\n", pass);
            goto finish;
        }
        v->toa_inelastic[0] = scale*atmosphere.I_TOA;
        v->toa_inelastic[1] = scale*atmosphere.Q_TOA;
        v->toa_inelastic[2] = scale*atmosphere.U_TOA;
        v->ed_return = 0.0;
        for (int j=0; j<na; ++j)
            v->ed_return += 2*M_PI*scale*air.w[j]*air.mu[j]*back.I_per_m[j];
        const double *returned[3] = {sky.I_inwater_per_m, sky.Q_inwater_per_m, sky.U_inwater_per_m};
        double norm = 0.0, diff = 0.0;
        for (int s=0; s<3; ++s) {
            for (int m=0; m<=modes; ++m) {
                /* Same pi azimuth convention as the native external-sky source. */
                const double factor = m%2 ? -scale : scale;
                for (int j=0; j<nw; ++j) {
                    const size_t k = (size_t)m*nw+j, i = s*wshape+k;
                    const double next = factor*returned[s][k];
                    if (!isfinite(next)) goto finish;
                    norm = fmax(norm, fmax(fabs(top[i]), fabs(next)));
                    diff = fmax(diff, fabs(top[i]-next));
                    top[i] = next;
                }
            }
        }
        v->coupling_iterations = pass;
        v->coupling_residual = norm > 0.0 ? diff/norm : 0.0;
        if (v->coupling_residual <= options->sos.tolerance) { status = 0; break; }
        if (rt_water_rt_sos_pure(cs->sza_deg, cs->vza_deg, cs->raa_deg, cs->wavelength_nm,
                temperature, salinity, n, M_PI, aw, psi, water, r) || !r->all_converged ||
                r->n_mu_water_filled != nw) goto finish;
    }
finish:
    rt_aw_coupled_field_free(&sky);
    rt_atm_boa_export_free(&back);
    free(top);
    free(up);
    if (status) fprintf(stderr,"volume TOA: boundary transport failed after %d passes, residual %.8g\n",
                        v->coupling_iterations, v->coupling_residual);
    return status;
}

int rt_volume_observe(rt_volume_observation_t *v, const rt_case_t *cs,
                      const rt_options_t *options, const rt_aerosol_input_t *aerosol,
                      const rt_water_rt_options_t *medium,
                      const rt_water_iop_lut_t *aw, const rt_water_iop_psi_T_lut_t *psi,
                      double temperature, double salinity, double n, double native_toa, double tau_air,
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
    double *field = NULL;
    if (v->toa_requested && tau_air > 0.0 &&
            (cs->rayleigh_on || (aerosol && aerosol->tau_a*aerosol->ssa_a > 0.0))) {
        const size_t nodes = o.n_mu_water+4+o.n_view_vza;
        const size_t modes = (o.m_max_water < 2 ? 2 : o.m_max_water)+1;
        field = calloc((3*modes+2)*nodes, sizeof(double));
        if (!field) { rt_volume_source_free(&source); return -1; }
        r.I_up_per_m = field;
        r.Q_up_per_m = field+modes*nodes;
        r.U_up_per_m = field+2*modes*nodes;
        r.mu_water_pos = field+3*modes*nodes;
        r.w_water_pos = r.mu_water_pos+nodes;
    }
    /* The native surface operator multiplies radiance by F_sun/pi. Its
     * unit multiplier here preserves the physical units of the volume source. */
    int rc = rt_water_rt_sos_pure(cs->sza_deg,cs->vza_deg,cs->raa_deg,cs->wavelength_nm,
                                  temperature,salinity,n,M_PI,aw,psi,&o,&r);
    if (!rc && r.all_converged && v->toa_requested) {
        v->lu_air[0]=r.I_0plus_view; v->lu_air[1]=r.Q_0plus_view; v->lu_air[2]=r.U_0plus_view;
        rt_water_rt_result_t closed = r;
        rc = transport_toa(v, cs, options, aerosol, aw, psi, temperature, salinity, n, tau_air, &o, &closed);
        rt_band_elastic_toa(elastic, cs->sza_deg, v->f0, v->toa_elastic);
        for (int s=0; s<3; ++s) {
            v->toa_total[s] = v->toa_elastic[s]+v->toa_inelastic[s];
        }
        if (!isfinite(v->ed_return) || v->ed_return < 0.0 || !passive(v->toa_inelastic) ||
            !passive(v->lu_coupled) || !passive(v->toa_elastic) || !passive(v->toa_total)) rc = -1;
    }
    free(field);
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
    if (v->toa_requested) {
        print_iqu(out,"Ltoa_elastic",v->toa_elastic);
        print_iqu(out,"Ltoa_inelastic",v->toa_inelastic);
        print_iqu(out,"Ltoa_total",v->toa_total);
        print_iqu(out,"Lu_coupled_air",v->lu_coupled);
        fprintf(out," Ed_return_air=%.17g coupling_iterations=%d coupling_residual=%.17g",
                v->ed_return, v->coupling_iterations, v->coupling_residual);
    }
    fputc('\n',out);
}

