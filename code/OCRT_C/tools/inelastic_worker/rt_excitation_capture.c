#include "rt_types.h"
#include "rt_excitation_capture.h"
#include <fcntl.h>
#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <sys/stat.h>
#ifdef _WIN32
#include <io.h>
#else
#include <unistd.h>
#endif

/* Little-endian scratch exchange for the reviewed x86 build. SI radiance is
 * applied while streaming, so downstream consumers never rescale diffuse light. */
static int write_items(FILE *f, const void *ptr, size_t size, size_t count) {
    return fwrite(ptr, size, count, f) == count;
}

static FILE *open_new(const char *path) {
#ifdef _WIN32
    int fd = _open(path, _O_WRONLY | _O_CREAT | _O_EXCL | _O_BINARY, _S_IREAD | _S_IWRITE);
    FILE *f = fd < 0 ? NULL : _fdopen(fd, "wb");
    if (fd >= 0 && !f) { _close(fd); remove(path); }
#else
    int fd = open(path, O_WRONLY | O_CREAT | O_EXCL, 0600);
    FILE *f = fd < 0 ? NULL : fdopen(fd, "wb");
    if (fd >= 0 && !f) { close(fd); remove(path); }
#endif
    return f;
}

void rt_excitation_discard(ocrt_excitation_capture_t *cap) {
    if (cap && cap->stream) {
        fclose(cap->stream);
        cap->stream = NULL;
        remove(cap->path);
    }
}

static int write_header(ocrt_excitation_capture_t *cap, const rt_atm_t *atm,
    const rt_water_rt_options_t *opts, double wavelength, double native_water,
    double mu_beam, double extinction) {
    if (!(cap->native_toa > 0 && native_water > 0 && mu_beam > 0 && extinction > 0))
        return 0;
    cap->stream = open_new(cap->path);
    if (!cap->stream) { perror("opening new excitation file"); return 0; }
    cap->nz = atm->n_layers + 1;
    cap->nsky = opts->ext_top_I ? opts->ext_top_m_max + 1 : 0;
    for (int j = 1; j <= atm->n_mu; ++j) if (atm->gb[j] > 0) ++cap->nq;
    if (!cap->nq || cap->nz < 2 || (cap->nsky && !opts->ext_top_mu)) return 0;
    cap->native_water = native_water;
    cap->radiance_scale = (native_water / 3.14159265358979323846) * (cap->f0 / cap->native_toa);
    const uint32_t dims[] = {(uint32_t)cap->nz, (uint32_t)cap->nq, (uint32_t)cap->nsky, (uint32_t)opts->q_convention};
    const double meta[] = {wavelength,cap->f0,cap->native_toa,native_water,mu_beam,atm->beam_q,extinction};
    FILE *f = cap->stream;
    if (!write_items(f,"OCRTEX01",1,8) || !write_items(f,dims,4,4) ||
        !write_items(f,meta,8,7) || !write_items(f,atm->h,8,cap->nz)) return 0;
    for (int t=0; t<2; ++t) {
        for (int j=1; j<=atm->n_mu; ++j) if (atm->gb[j] > 0) {
            double v = t == 0 ? atm->rm[j] : atm->gb[j];
            if (!write_items(f,&v,8,1)) return 0;
        }
    }
    const double *sky[3] = {opts->ext_top_I,opts->ext_top_Q,opts->ext_top_U};
    for (int m=0; m<cap->nsky; ++m) for (int s=0; s<3; ++s) {
        for (int j=1; j<=atm->n_mu; ++j) if (atm->gb[j] > 0) {
            int e=0;
            while (e < opts->ext_top_n && fabs(opts->ext_top_mu[e] - atm->rm[j]) > 1e-12) ++e;
            if (e == opts->ext_top_n) { fprintf(stderr,"excitation: boundary quadrature mismatch\n"); return 0; }
            const double v = sky[s] ? sky[s][(size_t)m*opts->ext_top_n+e]*cap->radiance_scale : 0;
            if (!write_items(f,&v,8,1)) return 0;
        }
    }
    return 1;
}

int rt_excitation_mode(ocrt_excitation_capture_t *cap, int m, const rt_atm_t *atm,
    const rt_water_rt_options_t *opts, double wavelength, double native_water,
    double mu_beam, double extinction, const double *i, const double *q, const double *u) {
    if (m != cap->nm) return 0;
    if (!m && !write_header(cap,atm,opts,wavelength,native_water,mu_beam,extinction)) return 0;
    const double *component[3] = {i,q,u};
    const int nmu = atm->n_mu, stride = 2*nmu+1;
    double *row = malloc((size_t)cap->nq * sizeof(*row));
    if (!row) return 0;
    for (int k=0; k<cap->nz; ++k) for (int s=0; s<3; ++s) for (int sign=-1; sign<=1; sign+=2) {
        int p=0;
        for (int j=1; j<=nmu; ++j) if (atm->gb[j]>0) {
            size_t index = (size_t)k*stride + (nmu + sign*j);
            row[p++] = component[s][index]*cap->radiance_scale;
        }
        if (!write_items(cap->stream,row,sizeof(*row),p)) { free(row); return 0; }
    }
    free(row);
    ++cap->nm;
    return 1;
}

int rt_excitation_finish(ocrt_excitation_capture_t *cap, const rt_result_t *res) {
    if (!cap->stream || !cap->nm || !cap->converged || !res->converged) {
        fprintf(stderr,"excitation: missing field or unconverged water solution\n");
        rt_excitation_discard(cap);
        return 0;
    }
    const uint32_t dims[] = {(uint32_t)cap->nm,(uint32_t)cap->max_orders};
    const double f = cap->f0 / cap->native_toa;
    const double diagnostics[] = {cap->worst_residual,cap->a_chl,cap->a_cdom,cap->a_water,cap->b_water,
        res->Ed_0minus_water*f,res->Eu_0minus_water*f,res->Ed_0minus_direct*f};
    int ok = write_items(cap->stream,diagnostics,8,8) && write_items(cap->stream,dims,4,2) &&
             write_items(cap->stream,"OCRTEND1",1,8);
    if (fclose(cap->stream) != 0) ok=0;
    cap->stream=NULL;
    if (!ok) remove(cap->path);
    return ok;
}
