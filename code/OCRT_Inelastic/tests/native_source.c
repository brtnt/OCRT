/* Small independent C client. Synthetic unit beam from (mu=0,phi=0),
   outgoing zenith with +y reference. One depth, 685 nm emission. */
#include "../native/ocrt_inelastic.h"
#include <math.h>
#include <stdio.h>

int main(void) {
    enum {n=771};
    const double pi=acos(-1.), one=1., beam[3]={1.,0.,0.}, em=685.;
    double x[n], wc[n], wd[n], wr[n], phyto[n], dom[n], incident[n*3];
    double m[9], projected[3], chl, cdom, raman[3], a, extinction;
    if (oi_abi_version()!=1 || oi_raman_matrix(0.,0.,1.,0.,m)) return 1;
    oi_project(1,1,1,&one,m,beam,projected);
    for (int i=0;i<n;++i) {
        x[i]=330.+i; phyto[i]=.03; dom[i]=.016;
        for (int j=0;j<3;++j) incident[3*i+j]=projected[j];
    }
    if (oi_source_row(x,n,em,OI_CHL|OI_CDOM|OI_RAMAN,1.,wc,wd,wr)) return 2;
    oi_integrate(1,n,1,1,wc,phyto,&chl);
    oi_integrate(1,n,1,1,wd,dom,&cdom);
    oi_integrate(1,n,1,3,wr,incident,raman);
    chl*=.02;
    const double analytic_chl=.03*.02*(690.*690.-370.*370.)*.5
                              *oi_chl_density(em)/(4.*pi*em);
    /* CDOM knot interpolation + trapezoids; Raman reference integrates the
       shift distribution directly in cm^-1 rather than incident nm. */
    if (fabs(chl-analytic_chl)>1e-16 || fabs(cdom-1.3696479448044061e-6)>1e-16 ||
        fabs(raman[0]-5.2358734351254689e-6)>1e-15 ||
        fabs(raman[1]+2.8779966563934696e-6)>1e-15 || fabs(raman[2])>1e-16) return 3;
    const double b488 = 2.9075314265014597e-4;
    if (oi_water_loss(488.,.02,.005,0,&a,&extinction) || fabs(extinction-(.025+b488))>1e-14 ||
        oi_water_loss(488.,.02+b488,.005,1,&a,&extinction) || fabs(a-.02)>1e-14 ||
        oi_water_loss(488.,.02,.005,2,&a,&extinction)==0) return 4;
    double uv[14], uv_row[14], bounds[2], integral=0.;
    if (oi_raman_excitation_bounds(330.,bounds) ||
        floor(bounds[0])!=291. || ceil(bounds[1])!=304.) return 5;
    for (int i=0;i<14;++i) uv[i]=291.+i;
    if (oi_source_row(uv,14,330.,OI_RAMAN,1.,NULL,NULL,uv_row) ||
        oi_source_row(x,n,330.,OI_RAMAN,1.,NULL,NULL,wr)==0 ||
        oi_water_loss(291.,.02,.005,0,&a,&extinction)) return 6;
    for (int i=0;i<14;++i) integral+=uv_row[i];
    if (!(integral>0.) || fabs(extinction-(.025+oi_raman_removal(291.)))>1e-14) return 7;
    printf("Standalone C source at 685 nm: Chl %.12g, CDOM %.12g, Raman [%.12g %.12g %.12g]\n",
           chl,cdom,raman[0],raman[1],raman[2]);
    return 0;
}
