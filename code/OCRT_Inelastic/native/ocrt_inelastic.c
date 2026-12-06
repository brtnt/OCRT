#include "ocrt_inelastic.h"
#include <math.h>
#include <string.h>

static const double pi = 3.14159265358979323846;
static const double sqrt2 = 1.4142135623730950488;
static const double sqrt2pi = 2.5066282746310005024;
static const double fwhm_to_sigma = 0.42466090014400952136;
static const double area[4] = {0.41, 0.39, 0.10, 0.10};
static const double center[4] = {3250., 3425., 3530., 3625.};
static const double fwhm[4] = {210., 175., 140., 140.};

int oi_abi_version(void) { return 1; }

double oi_chl_density(double em) {
    if (!(em > 0.) || !isfinite(em)) return NAN;
    const double t = (em - 685.) / 10.6;
    return exp(-0.5*t*t) / (sqrt2pi*10.6);
}

double oi_morrison(double par, double lo, double hi, double ek, double et, double qi) {
    if (!isfinite(par) || par < 0. || !(0. <= lo && lo <= hi && hi <= 1.) ||
        !(ek > 0. && et > 0.) || !isfinite(ek) || !isfinite(et) ||
        !(0. <= qi && qi <= 1.)) return NAN;
    return qi * exp(-par/et) * (lo - (hi-lo)*expm1(-par/ek));
}

/* FA7, HA6. A0 is an absolute photon efficiency density, not a PDF. */
double oi_cdom_eta(double ex, double em) {
    static const double a0[2][10] = {
        {5.18e-5,6.34e-5,8.00e-5,9.89e-5,9.39e-5,1.048e-4,1.259e-4,1.348e-4,1.361e-4,9.27e-5},
        {5.77e-5,6.86e-5,7.27e-5,8.37e-5,7.08e-5,7.80e-5,8.90e-5,9.30e-5,8.41e-5,6.68e-5}
    };
    static const double fraction[2] = {0.9,0.1};
    static const double a1[2]={0.470,0.447}, b1[2]={0.0008077,0.0008594};
    static const double a2[2]={0.407,0.417}, b2[2]={-0.000457,-0.000464};
    if (!(ex >= 330. && ex <= 490. && em >= 330. && em <= 1100.)) return NAN;
    const double position = (ex-310.)/20.;
    const int left = (ex == 490.) ? 8 : (int)floor(position);
    const double t = position-left;
    double eta=0.;
    for (int s=0;s<2;++s) {
        const double amp = (1.-t)*a0[s][left] + t*a0[s][left+1];
        const double d = (1./em - a1[s]/ex - b1[s]) / (0.6*(a2[s]/ex+b2[s]));
        eta += fraction[s]*amp*exp(-d*d);
    }
    return eta;
}

double oi_raman_removal(double ex) {
    return ex > 0. && isfinite(ex) ? 2.9075314265014597e-4*pow(488./ex,5.3) : NAN;
}
void oi_shift_limits(double limits[2]) {
    double low = INFINITY, high = 0.;
    for (int i=0;i<4;++i) {
        const double span=7.*fwhm[i]*fwhm_to_sigma;
        low=fmin(low,center[i]-span);
        high=fmax(high,center[i]+span);
    }
    limits[0]=low; limits[1]=high;
}
int oi_raman_excitation_bounds(double em, double bounds[2]) {
    if (!bounds || !(em>=330. && em<=1100.)) return -1;
    double shift[2]; oi_shift_limits(shift);
    bounds[0]=1./(1./em+shift[1]/1e7);
    bounds[1]=1./(1./em+shift[0]/1e7);
    return 0;
}
/* Integrate the positive-shift distribution analytically; the negative
   Gaussian mass is below binary64 resolution for all four components. */
double oi_shift_mass(double low, double high) {
    if (isnan(low) || isnan(high) || high<low) return NAN;
    low=fmax(0.,low);
    if (high<=low) return 0.;
    double sum=0.;
    for (int i=0;i<4;++i) {
        const double width=sqrt2*fwhm[i]*fwhm_to_sigma;
        const double a=(low-center[i])/width, b=(high-center[i])/width;
        const double mass=a>=0. ? erfc(a)-erfc(b) : erfc(-b)-erfc(-a);
        sum += 0.5*area[i]*mass;
    }
    return sum;
}
double oi_shift_density(double d) {
    if (isnan(d)) return NAN;
    if (d<=0.) return 0.;
    double sum=0.;
    for (int i=0;i<4;++i) {
        const double sigma=fwhm[i]*fwhm_to_sigma;
        const double t=(d-center[i])/sigma;
        sum+=area[i]*exp(-0.5*t*t)/(sqrt2pi*sigma);
    }
    return sum;
}
double oi_raman_photon_density(double ex, double em) {
    if (!(ex>0. && em>0.) || !isfinite(ex) || !isfinite(em)) return NAN;
    const double shift=1e7/ex-1e7/em;
    double limits[2]; oi_shift_limits(limits);
    if (shift<limits[0] || shift>limits[1]) return 0.;
    return oi_shift_density(shift)*1e7/(em*em);
}
void oi_cdom_row(double ex, const double *em, size_t count, double *eta) {
    for (size_t i=0;i<count;++i) eta[i]=oi_cdom_eta(ex,em[i]);
}
void oi_raman_row(double em, const double *ex, size_t count, double *row) {
    for (size_t i=0;i<count;++i)
        row[i]=oi_raman_removal(ex[i])*oi_raman_photon_density(ex[i],em)*ex[i]/em;
}

/* Eight-point Gauss-Legendre on each clipped elastic-grid interval. Each
   kernel integral is distributed over the two nodal basis functions. */
static void raman_weights(const double *x,size_t n,double em,const double bounds[2],double *row) {
    static const double nodes[4]={0.183434642495649805,0.525532409916328986,
                                 0.796666477413626740,0.960289856497536232};
    static const double weights[4]={0.362683783378361983,0.313706645877887287,
                                    0.222381034453374471,0.101228536290376259};
    const double lo=bounds[0], hi=bounds[1];
    for (size_t i=0;i+1<n && x[i]<hi;++i) {
        const double a=fmax(x[i],lo), b=fmin(x[i+1],hi);
        if (a>=b) continue;
        const double half=0.5*(b-a), mid=a+half;
        for (int j=0;j<4;++j) for (int sign=-1;sign<=1;sign+=2) {
            const double ex=mid+sign*half*nodes[j], frac=(ex-x[i])/(x[i+1]-x[i]);
            const double d=1e7/ex-1e7/em;
            const double w=half*weights[j]*oi_raman_removal(ex)*oi_shift_density(d)
                           *(1e7/(em*em))*(ex/em);
            row[i]+=(1.-frac)*w; row[i+1]+=frac*w;
        }
    }
}
static double band_width(const double *x,size_t n,size_t i,double lo,double hi) {
    if (x[i]<lo || x[i]>hi) return 0.;
    const double left=(i>0 && x[i]>lo) ? x[i]-x[i-1] : 0.;
    const double right=(i+1<n && x[i]<hi) ? x[i+1]-x[i] : 0.;
    return 0.5*(left+right);
}
int oi_source_row(const double *x,size_t n,double em,unsigned flags,double scale,
                  double *chl,double *cdom,double *raman) {
    if (!x || n<2 || !(x[0]>0.) || x[n-1]>1100. || !(em>=330. && em<=1100.) ||
        (flags & ~7u) || !isfinite(scale) || scale<0. ||
        ((flags&OI_CHL) && !chl) || ((flags&OI_CDOM) && !cdom) ||
        ((flags&OI_RAMAN) && !raman)) return -1;
    int chl_low=0,chl_high=0,par_low=0,par_high=0,cdom_low=0,cdom_high=0;
    for (size_t i=0;i<n;++i) {
        if (!isfinite(x[i]) || (i && x[i]<=x[i-1])) return -1;
        chl_low|=x[i]==370.; chl_high|=x[i]==690.;
        par_low|=x[i]==400.; par_high|=x[i]==700.;
        cdom_low|=x[i]==330.; cdom_high|=x[i]==490.;
    }
    if (((flags&OI_CHL) && !(chl_low && chl_high && par_low && par_high)) ||
        ((flags&OI_CDOM) && !(cdom_low && cdom_high))) return -1;
    double bounds[2];
    if ((flags&OI_RAMAN) && (oi_raman_excitation_bounds(em,bounds) ||
                            x[0]>bounds[0] || x[n-1]<bounds[1])) return -1;
    if (flags&OI_CHL) {
        const double common=oi_chl_density(em)/(4.*pi*em);
        for (size_t i=0;i<n;++i) chl[i]=common*x[i]*band_width(x,n,i,370.,690.);
    }
    if (flags&OI_CDOM) {
        for (size_t i=0;i<n;++i) {
            const double width=band_width(x,n,i,330.,490.);
            cdom[i]=width ? scale*width*oi_cdom_eta(x[i],em)*(x[i]/em)/(4.*pi) : 0.;
        }
    }
    if (flags&OI_RAMAN) {
        memset(raman,0,n*sizeof(double));
        raman_weights(x,n,em,bounds,raman);
    }
    return 0;
}
int oi_water_loss(double ex,double absorption,double elastic,int classification,double *a,double *c) {
    double bounds[2]; oi_raman_excitation_bounds(330.,bounds);
    if (!a || !c || !(ex>=floor(bounds[0]) && ex<=1100.) || !isfinite(absorption) ||
        !isfinite(elastic) || absorption<0. || elastic<0. ||
        (classification!=0 && classification!=1)) return -1;
    const double b=oi_raman_removal(ex), true_a=classification ? absorption-b : absorption;
    if (true_a<0.) return -1;
    *a=true_a; *c=classification ? absorption+elastic : absorption+elastic+b;
    return 0;
}
void oi_raman_phase(double mu, double m[9]) {
    const double rho=0.17, c=3./(4.*(1.+2.*rho)), a=1.-rho;
    if (!(mu>=-1. && mu<=1.)) {
        for (int i=0;i<9;++i) m[i]=NAN;
        return;
    }
    memset(m,0,9*sizeof(double));
    m[0]=c*(1.+3.*rho+a*mu*mu);
    m[1]=m[3]=c*a*(mu*mu-1.);
    m[4]=c*a*(1.+mu*mu);
    m[8]=2.*c*a*mu;
}
static double dot(const double a[3],const double b[3]) {
    return a[0]*b[0]+a[1]*b[1]+a[2]*b[2];
}
static void cross(const double a[3], const double b[3], double v[3]) {
    v[0]=a[1]*b[2]-a[2]*b[1];
    v[1]=a[2]*b[0]-a[0]*b[2];
    v[2]=a[0]*b[1]-a[1]*b[0];
}
static void direction(double mu,double phi,double k[3],double e[3]) {
    const double s=sqrt((1.-mu)*(1.+mu)), cp=cos(phi), sp=sin(phi);
    k[0]=s*cp; k[1]=s*sp; k[2]=mu;
    e[0]=-sp; e[1]=cp; e[2]=0.;
}
static double basis_angle(const double e[3],const double n[3],const double k[3]) {
    double v[3]; cross(e,n,v);
    return atan2(dot(v,k),dot(e,n));
}
int oi_raman_matrix(double mi,double fi,double mo,double fo,double m[9]) {
    if (!(mi>=-1. && mi<=1. && mo>=-1. && mo<=1.) ||
        !isfinite(fi) || !isfinite(fo)) return -1;
    double ki[3],ko[3],ei[3],eo[3],n[3],p[9];
    direction(mi,fi,ki,ei); direction(mo,fo,ko,eo);
    cross(ki,ko,n);
    const double length=sqrt(dot(n,n));
    if (length<1e-14) memcpy(n,ei,sizeof(n));
    else for (int i=0;i<3;++i) n[i]/=length;
    const double ai=2.*basis_angle(ei,n,ki), ao=2.*basis_angle(eo,n,ko);
    const double ci=cos(ai),si=sin(ai),co=cos(ao),so=sin(ao);
    oi_raman_phase(fmin(1.,fmax(-1.,dot(ki,ko))),p);
    /* R(-sigma_out) P R(sigma_in), R(a) has first QU row (cos2a,sin2a). */
    m[0]=p[0]; m[1]=p[1]*ci; m[2]=p[1]*si;
    m[3]=co*p[3]; m[4]=co*p[4]*ci+so*p[8]*si; m[5]=co*p[4]*si-so*p[8]*ci;
    m[6]=so*p[3]; m[7]=so*p[4]*ci-co*p[8]*si; m[8]=so*p[4]*si+co*p[8]*ci;
    return 0;
}
void oi_project(size_t batch,size_t ni,size_t no,const double *w,const double *m,
                const double *in,double *out) {
    for (size_t b=0;b<batch;++b) for (size_t o=0;o<no;++o) {
        double *target=out+(b*no+o)*3;
        target[0]=target[1]=target[2]=0.;
        for (size_t i=0;i<ni;++i) {
            const double *matrix=m+(o*ni+i)*9, *s=in+(b*ni+i)*3;
            for (int k=0;k<3;++k) target[k]+=w[i]*dot(matrix+3*k,s);
        }
        for (int k=0;k<3;++k) target[k]/=(4.*pi);
    }
}
void oi_integrate(size_t nz,size_t nx,size_t ne,size_t nc,const double *w,
                  const double *in,double *out) {
    for (size_t z=0;z<nz;++z) for (size_t e=0;e<ne;++e) {
        double *target=out+(z*ne+e)*nc;
        memset(target,0,nc*sizeof(double));
        for (size_t i=0;i<nx;++i) {
            const double weight=w[e*nx+i];
            if (weight==0.) continue;
            const double *sample=in+(z*nx+i)*nc;
            for (size_t c=0;c<nc;++c) target[c]+=weight*sample[c];
        }
    }
}
