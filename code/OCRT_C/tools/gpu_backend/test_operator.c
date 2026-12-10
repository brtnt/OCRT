/* Exercise the C and CUDA operators on the same unrounded signed I/Q/U fields. */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include "rt_sos_operator.h"
int ref_vector(const rt_atm_t *, int, const rt_legendre_workspace_t *,
    const double *,const double *,const double *,double *,double *,double *);
int ref_scalar(const rt_atm_t *, int, const rt_legendre_workspace_t *,const double *,double *);

enum { N=8, L=13, D=2*N+1, F=(L+1)*D };
static size_t compared;
static double max_error;
static int compare(const double *ref,const double *got) {
    for(int j=0;j<F;++j) {
        if(isnan(ref[j]) && isnan(got[j])) continue;
        double delta=fabs(ref[j]-got[j]);
        if(!isfinite(delta) || delta>1.e-12*(1+fabs(ref[j]))) return 1;
        if(delta>max_error) max_error=delta;
        ++compared;
    }
    return 0;
}
int main(void) {
    rt_atm_t atm={0};
    rt_legendre_workspace_t ws={0};
    atm.n_mu=ws.n_mu=N; atm.n_layers=L; atm.beta0=1.; atm.beta2=.42;
    atm.gamma2=-.8; atm.alpha2=2.;
    double angular[4][D], layers[2][L+1], phase[6][D][D], *rows[6][D];
    atm.xpl=angular[0]+N; atm.xrl=angular[1]+N; atm.xtl=angular[2]+N; atm.gb=angular[3]+N;
    for(int c=0;c<4;++c) for(int i=0;i<D;++i)
        angular[c][i]=c==3 ? (i==N+3 ? 0 : .09) : cos(.02*(c+1)*(i+1));
    atm.xdel=layers[0]; atm.ydel=layers[1];
    for(int i=0;i<=L;++i) {atm.xdel[i]=.01*i; atm.ydel[i]=.09-.005*i;}
    for(int c=0;c<6;++c) for(int i=0;i<D;++i) {
        rows[c][i]=phase[c][i]+N;
        for(int j=0;j<D;++j) phase[c][i][j]=sin(.013*(c+1)*(i+1)*(j+1));
    }
    ws.phase_fourier_m=rows[0]+N; ws.gr_pol=rows[1]+N; ws.gt_pol=rows[2]+N;
    ws.arr_pol=rows[3]+N; ws.art_pol=rows[4]+N; ws.att_pol=rows[5]+N;
    double input[3][F], ref[3][F], got[3][F];
    for(int m=0;m<=6;++m) {
        ws.sos_kernel_pack_valid=0;
        /* The same address receives a different phase matrix between modes. */
        ws.phase_fourier_m[2][-4]+=.137;
        for(int prep=0;prep<=1;++prep) {
            if(prep && rt_sos_operator_prepare(&atm,m,&ws)) return 2;
            for(int k=0;k<3;++k) for(int i=0;i<F;++i) input[k][i]=sin(.01*(1+k)*(1+i+m));
            if(ref_vector(&atm,m,&ws,input[0],input[1],input[2],ref[0],ref[1],ref[2]) ||
               rt_sos_operator_apply_vector(&atm,m,&ws,input[0],input[1],input[2],got[0],got[1],got[2])) return 3;
            for(int k=0;k<3;++k) if(compare(ref[k],got[k])) return 4;
            if(ref_scalar(&atm,m,&ws,input[0],ref[0]) ||
               rt_sos_operator_apply_scalar(&atm,m,&ws,input[0],got[0]) || compare(ref[0],got[0])) return 5;
        }
    }
    printf("{\"finite_values\":%zu,\"maximum_absolute_error\":%.17g}\n",compared,max_error);
    free(ws.sos_kernel_pack);
    free(ws.sos_source_arena);
    return 0;
}
