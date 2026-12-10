/* Included by the isolated GPU build, after the CPU operator's packer and validator. */
#include "gpu_driver.h"

static int gpu_vector_dispatch(const rt_atm_t *atm, int m, const rt_legendre_workspace_t *ws,
        const double *I, const double *Q, const double *U, double *JI, double *JQ, double *JU)
{
    const int n=atm->n_mu;
    const size_t stride=packed_row_size(atm), count=(size_t)n*stride;
    const int prepared=ws->sos_kernel_pack_valid && ws->sos_kernel_pack_m==m &&
        ws->sos_kernel_pack && ws->sos_kernel_pack_capacity>=count;
    double *temp=NULL;
    if (!prepared) {
        temp=malloc(count*sizeof(*temp));
        if (!temp) return -3;
        for (int out=1; out<=n; ++out)
            fill_pair_operator(atm,m,ws,out,temp+(out-1)*stride);
    }
    ocrt_gpu_apply(n,atm->n_layers+1,ocrt_sos_zero_col_skip_enabled(),prepared,
        prepared ? ws->sos_kernel_pack : temp,count,atm->gb,atm->xdel,atm->ydel,
        I,Q,U,JI,JQ,JU);
    free(temp);
    return 0;
}

static int gpu_scalar_dispatch(const rt_atm_t *atm, int m, const rt_legendre_workspace_t *ws,
        const double *I, double *JI)
{
    const int n=atm->n_mu, width=n+1, directions=2*n+1;
    const size_t count=(size_t)n*4*width;
    for (int l=0; l<=atm->n_layers; ++l) {
        for (int i=1; i<=n; ++i) {
            size_t mid=(size_t)l*directions+n;
            if (!isfinite(I[mid+i]) || !isfinite(I[mid-i])) {
                for (size_t j=0; j<(size_t)(atm->n_layers+1)*directions; ++j) JI[j]=NAN;
                return -2;
            }
        }
    }
    double *temp=malloc(count*sizeof(*temp));
    if (!temp) return -3;
    const double beta0=m==0 ? atm->beta0 : 0.0;
    for (int out=1; out<=n; ++out) {
        double *p=temp+(size_t)(out-1)*4*width;
        for (int in=1; in<=n; ++in) {
            p[in]=ws->phase_fourier_m[in][out];
            p[width+in]=ws->phase_fourier_m[in][-out];
            p[2*width+in]=beta0+atm->beta2*atm->xpl[in]*atm->xpl[out];
            p[3*width+in]=beta0+atm->beta2*atm->xpl[in]*atm->xpl[-out];
        }
    }
    ocrt_gpu_apply(n,atm->n_layers+1,ocrt_sos_zero_col_skip_enabled(),0,temp,count,
        atm->gb,atm->xdel,atm->ydel,I,NULL,NULL,JI,NULL,NULL);
    free(temp);
    return 0;
}
