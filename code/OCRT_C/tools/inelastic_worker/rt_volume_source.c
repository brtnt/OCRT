#include "rt_volume_source.h"
#include <ctype.h>
#include <float.h>
#include <limits.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

void rt_volume_source_free(rt_volume_source_t *source) {
    if (source) {
        free(source->profile);
        *source = (rt_volume_source_t){0};
    }
}

static int physical_row(const double row[7]) {
    double scale = 0.;
    for (int v = 1; v <= 6; v++) scale = fmax(scale, fabs(row[v]));
    if (scale == 0.) return 1;
    const double xx = row[1]/scale, yy = row[2]/scale;
    const double zz = row[3]/scale, xz = row[5]/scale;
    const double tol = 1.e-11;
    /* The native solar-plane representation uses cosines for I,Q and sines
     * for U. xy and yz would require the independent rotated Fourier system. */
    return fabs(row[4]/scale) <= tol && fabs(row[6]/scale) <= tol &&
           xx >= -tol && yy >= -tol && zz >= -tol && xx*zz - xz*xz >= -tol;
}

int rt_volume_source_load(const char *path, rt_volume_source_t *source) {
    if (!path || !source || source->profile) return -1;
    FILE *fp = fopen(path, "r");
    if (!fp) { perror("emission profile"); return -1; }
    rt_volume_source_t tmp = {0};
    char magic[32];
    long long n;
    int valid = fscanf(fp,"%31s %lf %lld %lf",magic,&tmp.wavelength_nm,&n,&tmp.additional_loss_m1)==4 &&
        strcmp(magic,"OCRT_VOLUME_1")==0 && n>=2 && n<INT_MAX &&
        (unsigned long long)n <= SIZE_MAX/sizeof(*tmp.profile) &&
        isfinite(tmp.wavelength_nm) && tmp.wavelength_nm>0. &&
        isfinite(tmp.additional_loss_m1) && tmp.additional_loss_m1>=0.;
    if (valid) {
        tmp.nlevels = (int)n;
        tmp.profile = calloc((size_t)n,sizeof(*tmp.profile));
        valid = tmp.profile != NULL;
    }
    for (int k=0; valid && k<tmp.nlevels; k++) {
        double *row = tmp.profile[k];
        for (int j=0; j<7; j++) {
            if (fscanf(fp,"%lf",&row[j])!=1 || !isfinite(row[j])) { valid=0; break; }
        }
        if (valid) valid = (k ? row[0] > tmp.profile[k-1][0] : row[0] == 0.) && physical_row(row);
    }
    int c;
    while (valid && (c=fgetc(fp))!=EOF) if (!isspace((unsigned char)c)) valid=0;
    if (ferror(fp)) valid=0;
    fclose(fp);
    if (!valid) {
        fprintf(stderr,"Invalid emission profile: expected finite increasing depths from zero and physical solar-plane tensors\n");
        rt_volume_source_free(&tmp);
        return -1;
    }
    *source=tmp;
    return 0;
}

int rt_volume_source_grid(const rt_volume_source_t *src, int nominal_layers,
                          double extinction, double *tau) {
    const double bottom = src->profile[src->nlevels-1][0];
    if (!(extinction>0.) || !isfinite(bottom*extinction) || nominal_layers<1) return -1;
    int level=0;
    if (tau) tau[0]=0.;
    for (int k=1; k<src->nlevels; k++) {
        const double a=src->profile[k-1][0], b=src->profile[k][0];
        const double needed = ceil(((b-a)/bottom)*nominal_layers);
        if (!(needed>=1.) || needed >= INT_MAX-level) return -1;
        const int pieces=(int)needed;
        for (int j=1; tau && j<=pieces; j++) {
            double z = j==pieces ? b : a + (b-a)*((double)j/pieces);
            tau[level+j] = extinction*z;
            if (!(tau[level+j] > tau[level+j-1])) return -1;
        }
        level+=pieces;
    }
    return level;
}

int rt_volume_source_mode(const rt_volume_source_t *source, const rt_atm_t *atm,
                          int mode, double extinction, double *i, double *q, double *u) {
    if (mode<0 || mode>2 || !(extinction>0.)) return -1;
    const int nmu=atm->n_mu, dirs=2*nmu+1;
    const double bottom=source->profile[source->nlevels-1][0];
    int hi=1;
    for (int k=0; k<=atm->n_layers; k++) {
        const double depth=atm->h[k]/extinction;
        if (depth<0. || depth>bottom*(1.+8.*DBL_EPSILON)) return -1;
        while (hi+1<source->nlevels && source->profile[hi][0]<depth) hi++;
        const double *a=source->profile[hi-1], *b=source->profile[hi];
        const double w = k==atm->n_layers ? 1. : (depth-a[0])/(b[0]-a[0]);
        const double xx=(1.-w)*a[1]+w*b[1], yy=(1.-w)*a[2]+w*b[2];
        const double zz=(1.-w)*a[3]+w*b[3], xz=(1.-w)*a[5]+w*b[5];
        const double mean=.5*(xx+yy), difference=.5*(xx-yy);
        for (int j=-nmu; j<=nmu; j++) {
            const size_t idx=(size_t)k*(size_t)dirs+(size_t)(nmu+j);
            if (j==0) { i[idx]=q[idx]=u[idx]=0.; continue; } /* not an angular node */
            const double mu=atm->rm[j], mu2=mu*mu, s2=fmax(0.,1.-mu2);
            double si, sq, su;
            /* Exact coefficients of pTp+sTs, pTp-sTs and 2pTs. The native
             * Fourier reconstruction doubles all nonzero mode coefficients. */
            if (mode==0) {
                si=(1.+mu2)*mean+s2*zz; sq=s2*(zz-mean); su=0.;
            } else if (mode==1) {
                const double s=sqrt(s2);
                si=-mu*s*xz; sq=si; su=s*xz;
            } else {
                si=-.5*s2*difference; sq=.5*(1.+mu2)*difference; su=-mu*difference;
            }
            /* The 6S formal solver integrates input / 2 in optical depth.
             * Convert physical volumetric emission per metre to that convention. */
            i[idx]=2.*si/extinction; q[idx]=2.*sq/extinction; u[idx]=2.*su/extinction;
        }
    }
    return 0;
}
