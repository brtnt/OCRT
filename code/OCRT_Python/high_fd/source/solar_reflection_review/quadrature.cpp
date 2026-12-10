// Direct integral of the solar-side surface-reflected first atmospheric scatter.
// Reuse exactly the adjoint Rayleigh and Cox--Munk/Fresnel operators of fd_paths.
#include "../sphere/operators.inc"
#include "../fd_export.h"

namespace {
#ifdef FD_SINGLE_WIND
// Reuse the same facet geometry and Fresnel amplitudes for the three analyzers.
static void add_rough_sun(V n,V o,V sun,const Analyzers& sensor,double w,array<double,3>& accum) {
    const double mu_o=dot(n,o), mu_i=dot(n,sun);
    if (mu_o<=0 || mu_i<=0) return;
    const double c2=0.5*(1.+dot(o,sun));
    if (c2<=1e-12) return;
    const double c=std::sqrt(c2), nz=(mu_o+mu_i)/(2*c), nz2=nz*nz;
    if (nz<=1e-6) return;
    const double tan2=std::max(0.,1.-nz2)/std::max(nz2,1e-8);
    const double shape=std::exp(-tan2/rough_sigma2);
    if (shape==0.) return;
    V s=cross(sun,o);
    s=dot(s,s)>1e-20 ? unit(s) : transverse(o);
    const V p=cross(s,o);
    const auto f=fresnel(c);
    const double denominator=(4.*rough_sigma2*mu_o*nz2*nz2*(1.+rough_lambda(mu_o)+rough_lambda(mu_i)));
    for(int c=0;c<3;++c) {
        const M analyzer=rayleigh(sensor[c],o);
        const double pol=.5*(f.rs*f.rs*quad(analyzer,s)+f.rp*f.rp*quad(analyzer,p));
        accum[c]+=w*(pol*shape/denominator);
    }
}
#endif

double chord(double radius, double surface_projection) {
    return std::sqrt(surface_projection*surface_projection + (radius-R)*(radius+R));
}

// Normalized shell lengths from the ocean to space for an outward-facing ray.
void outward_mass(const vector<double>& radii,double mu,vector<double>& mass) {
    double projection=R*mu, previous=projection;
    for(size_t j=0;j<mass.size();++j) {
        double end=chord(radii[j+1],projection);
        mass[j]=(radii[j+1]+radii[j])/(end+previous);
        previous=end;
    }
}

double contract(const double* tau,const vector<double>& mass) {
    double s=0;
    for(size_t j=0;j<mass.size();++j) s+=tau[j]*mass[j];
    return s;
}
}

extern "C" FD_EXPORT int reflected(
    int nl,int ng,const double* z,const double* tau,const double* ray,
    const double* energy,double sza,double vza,double raa,double wind,
    int nv,const double* xv,const double* wv,int nm,const double* xm,const double* wm,
    int na,const double* xa,const double* wa,int ns,const double* solar_table,double* result) {
    try {
        if(nl<1 || ng<1 || z[0]!=0. || nv<1 || nm<1 || na<1 || ns<0) return 1;
        rough_sigma2=.003+.00512*wind;
        const V zenith={0.,0.,1.};
        const V sun={-std::sin(sza),0.,std::cos(sza)};
        const V view={-std::sin(vza)*std::cos(raa),std::sin(vza)*std::sin(raa),std::cos(vza)};
        V merid=zenith-dot(zenith,view)*view;
        merid=dot(merid,merid)<1e-20?V{1.,0.,0.}:unit(merid);
        const V perp=cross(view,merid);
        const Analyzers sensor={proj(view),sym(merid,merid)+(-1.)*sym(perp,perp),(-2.)*sym(merid,perp)};
        vector<double> radii(nl+1), view_steps(nl+1), view_chords(nl+1);
        for(int j=0;j<=nl;++j) {
            radii[j]=R+z[j]; view_chords[j]=chord(radii[j],R*view.z);
            view_steps[j]=z[j]*(radii[j]+R)/(view_chords[j]+R*view.z);
        }
        vector<double> solar_mass(nl),view_mass(nl),both(nl),incoming(nl),weights(ng);
        // The incident atmospheric transmittance depends only on the local
        // solar cosine at the ocean, because the optical properties are radial.
        array<double,3> accum{};
#ifdef FD_SINGLE_WIND
        vector<double> az_cos(na),az_sin(na);
        for(int a=0;a<na;++a) {az_cos[a]=std::cos(xa[a]);az_sin[a]=std::sin(xa[a]);}
        vector<vector<double>> outward(nm,vector<double>(nl));
        for(int im=0;im<nm;++im) outward_mass(radii,xm[im],outward[im]);
#endif
        for(int k=0;k<nl;++k) for(int iv=0;iv<nv;++iv) {
            // Split the observing ray at every atmospheric shell crossing.
            double segment=view_steps[k+1]-view_steps[k], distance=view_steps[k]+xv[iv]*segment;
            V x=R*zenith+distance*view;
            double r=std::sqrt(dot(x,x)), dz=radii[k+1]-radii[k];
            V normal_x=(1./r)*x, tang=dot(normal_x,sun)*normal_x-sun;
            V xaxis=dot(tang,tang)>1e-20?unit(tang):transverse(normal_x);
            V yaxis=cross(normal_x,xaxis);
            for(int j=0;j<nl;++j) {
                if(j<k) view_mass[j]=0.;
                if(j==k) view_mass[j]=(view_steps[j+1]-distance)/dz;
                if(j>k) view_mass[j]=(radii[j+1]+radii[j])/(view_chords[j+1]+view_chords[j]);
            }
            for(int im=0;im<nm;++im) {
                // Parameterize the apparent disk by the outgoing cosine at the
                // surface. Its projected solid-angle measure at x is J du dphi.
                double u=xm[im], proj_ground=R*u, radial=chord(r,proj_ground);
                double mux=radial/r,sinx=R/r*std::sqrt(1-u*u);
                double length=(r-R)*(r+R)/(radial+proj_ground);
                double jac=(R/r)*(R/r)*u/mux;
#ifdef FD_SINGLE_WIND
                const auto& lower_mass=outward[im];
#else
                outward_mass(radii,u,incoming);
                const auto& lower_mass=incoming;
#endif
                for(int j=0;j<nl;++j) {
                    double lower=0.;
                    if(j<k) lower=lower_mass[j];
                    if(j==k) lower=(r-radii[k])*(r+radii[k])/(dz*(radial+chord(radii[k],proj_ground)));
                    both[j]=view_mass[j]+lower;
                }
                for(int g=0;g<ng;++g)
                    weights[g]=energy[g]*ray[size_t(g)*nl+k]*std::exp(-contract(tau+size_t(g)*nl,both));
                double factor=(segment/dz)*wv[iv]*wm[im]*jac/(4*pi);
                for(int a=0;a<na;++a) {
                    // ± azimuths have identical solar cosine by reflection in
                    // the sun/radial plane; the polarimetric analyzers differ.
#ifdef FD_SINGLE_WIND
                    double cx=az_cos[a],sy=az_sin[a];
#else
                    double cx=std::cos(xa[a]),sy=std::sin(xa[a]);
#endif
                    V common=mux*normal_x+sinx*cx*xaxis;
                    V side=sinx*sy*yaxis,o=common+side;
                    V n=(1./R)*(x-length*o);
                    double mu=dot(sun,n);
                    if(mu<=0.) continue;
                    double spec=0.;
                    if(ns>0) {
                        double pos=std::clamp(mu,0.,1.)*ns;
                        int j=std::min(int(pos),ns-1); double frac=pos-j;
                        const double* lo=&solar_table[size_t(j)*ng]; const double* hi=lo+ng;
                        for(int g=0;g<ng;++g) spec+=weights[g]*(lo[g]+frac*(hi[g]-lo[g]));
                    } else {
                        outward_mass(radii,mu,solar_mass);
                        for(int g=0;g<ng;++g) spec+=weights[g]*std::exp(-contract(tau+size_t(g)*nl,solar_mass));
                    }
                    double w=factor*wa[a]*spec;
                    for(int sign=0;sign<2;++sign) {
                        if(sign) {o=common-side;n=(1./R)*(x-length*o);}
#ifdef FD_SINGLE_WIND
                        add_rough_sun(n,o,sun,sensor,w,accum);
#else
                        for(int c=0;c<3;++c)
                            accum[c]+=w*rough_sun_I(n,o,sun,rayleigh(sensor[c],o));
#endif
                    }
                }
            }
        }
        std::copy(accum.begin(),accum.end(),result);
        return 0;
    } catch(...) {return 2;}
}

extern "C" FD_EXPORT int make_table(
    int nl,int ng,const double* z,const double* tau,int ns,double* table) {
    try {
        if (nl < 1 || ng < 1 || ns < 1) return 1;
        vector<double> radii(nl+1),solar_mass(nl);
        for (int i=0;i<=nl;++i) radii[i]=R+z[i];
        for (int j=0;j<=ns;++j) {
            outward_mass(radii,double(j)/ns,solar_mass);
            for (int g=0;g<ng;++g)
                table[size_t(j)*ng+g]=std::exp(-contract(tau+size_t(g)*nl,solar_mass));
        }
        return 0;
    } catch (...) {return 2;}
}
