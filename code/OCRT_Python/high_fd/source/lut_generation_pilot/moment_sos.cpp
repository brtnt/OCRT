// Deterministic successive orders in a spherically layered Rayleigh atmosphere.
// One node and one homogeneous rough-ocean wind yield a global diffuse field.
#include "../sphere/operators.inc"
#include <omp.h>
#include "../fd_export.h"

namespace sos {
const V sun{0,0,1};
const M zero{};
const double two_pi=2*pi;
struct Frame { V t,y,n; };
Frame axes(V n) {
    const double h=std::hypot(n.x,n.y);
    V t=h<1e-12?V{-n.z,0,0}:V{-n.x*n.z/h,-n.y*n.z/h,h};
    return {t,cross(n,t),n};
}
double radius(V x) { return std::sqrt(dot(x,x)); }
M tensor(const Frame& f,const M& m) {
    return m.xx*sym(f.t,f.t)+m.yy*sym(f.y,f.y)+m.zz*sym(f.n,f.n)+(2*m.xz)*sym(f.t,f.n);
}
M components(const Frame& f,const M& m) {
    return {quad(m,f.t),quad(m,f.y),quad(m,f.n),0,dot(f.t,mul(m,f.n)),0};
}
struct Q { int n;const double *x,*w; };
struct Index { int i;double f; };
Index idx(double u,int intervals) {
    double v=bound(u,0.,1.)*intervals;int i=std::min(int(v),intervals-1);return {i,v-i};
}
M mix(M a,M b,double f) {return (1-f)*a+f*b;}
V mixv(V a,V b,double f) {return (1-f)*a+f*b;}
struct Config {
    int nl,nt,nu,na,nz,ntau;
    vector<double> rad,beta,sca;
    double sigma;
    Q mu,phi,facet;
    vector<double> ground_sun;
    vector<Frame> frames;
    Config(int nl_,const double* heights,const double* tau,const double* ray,double wind,
           int nt_,int nu_,int na_,int nz_,int ntau_,Q qm,Q qa,Q qf):
        nl(nl_),nt(nt_),nu(nu_),na(na_),nz(nz_),ntau(ntau_),rad(nl+1),beta(nl),sca(nl),
        sigma(.003+.00512*wind),mu(qm),phi(qa),facet(qf),ground_sun(4097),frames(nt+1) {
        for(int j=0;j<=nl;j++)rad[j]=R+heights[j];
        for(int j=0;j<nl;j++){double dz=rad[j+1]-rad[j];beta[j]=tau[j]/dz;sca[j]=ray[j]/dz;}
        for(int k=0;k<=nt;k++){
            double theta=pi*k/nt;frames[k]=axes({std::sin(theta),0,std::cos(theta)});
        }
        for(int k=0;k<4097;k++){
            double mu0=double(k)/4096,ell=0;V d={std::sqrt(1-mu0*mu0),0,mu0};
            walk({0,0,R},d,[&](int i,double a,double b){ell+=beta[i]*(b-a);});
            ground_sun[k]=std::exp(-ell);
        }
    }
    // Trace from a source point upwind. A hit returns the first intersection
    // with the mean ocean. The inward and outward halves of a tangent shell
    // are distinct integration panels, with the true turning point as a cut.
    template <class F> double walk(V x,V e,F visit) const {
        double r=radius(x),b=dot(x,e),impact=radius(cross(x,e)),s=0;
        if(std::abs(r-R)<1e-8 && std::abs(b)<1e-8) b=0.;
        int l=std::clamp(int(std::upper_bound(rad.begin(),rad.end(),r+2e-10)-rad.begin())-1,0,nl-1);
        auto root=[&](int j){return std::sqrt(std::max(0.,(rad[j]-impact)*(rad[j]+impact)));};
        auto through=[&](int j,double end){if(end>s+1e-12){visit(j,s,end);s=end;}};
        if(b<0) {
            for(;l>=0;l--){
                if(rad[l]<impact-1e-10){through(l,-b);break;}
                through(l,-b-root(l));
                if(l==0) return s;
            }
        }
        for(;l<nl;l++)through(l,-b+root(l+1));
        return -1.;
    }
    double surface_t(double u) const {
        if(u<=0)return 0.;
        auto k=idx(u,4096);return (1-k.f)*ground_sun[k.i]+k.f*ground_sun[k.i+1];
    }
    double shadow_lambda(double mu) const {
        if(mu>=1.-1e-10)return 0.;
        const double v=mu/std::sqrt(sigma*std::max(1e-20,1.-mu*mu));
        if(v>20.)return 0.;
        return .5*(std::exp(-v*v)/(v*std::sqrt(pi))-std::erfc(v));
    }
    double solar_t(V x) const {
        double tau=0;
        double hit=walk(x,sun,[&](int i,double a,double b){tau+=beta[i]*(b-a);});
        return hit>=0?0.:std::exp(-tau);
    }
};

// Rayleigh sources need only the mean incident coherency. Reflection is
// retained separately as an outgoing surface radiance; both act in the
// global Cartesian basis along each straight characteristic.
using Moments=vector<M>;
using Surface=vector<V>; // meridian pp, ss, ps components
M field_at(const Config& c,const Moments& m,int shell,V x) {
    double r=radius(x);Frame f=axes((1./r)*x);
    auto a=idx(std::acos(bound(f.n.z,-1.,1.))/pi,c.nt);
    double h=bound((r-c.rad[shell])/(c.rad[shell+1]-c.rad[shell]),0.,1.);
    int p=shell*(c.nt+1)+a.i;
    return tensor(f,mix(mix(m[p],m[p+1],a.f),mix(m[p+c.nt+1],m[p+c.nt+2],a.f),h));
}
Frame meridian(V n,V q,V a,double u) {
    V p=std::sqrt(std::max(0.,1-u*u))*n-u*a;return {p,cross(q,p),q};
}
M surface_at(const Config& c,const Surface& table,V n,V q) {
    Frame f=axes(n); double u=bound(dot(n,q),0.,1.);
    V horizontal=q-u*n;
    V a=dot(horizontal,horizontal)<1e-20?f.t:unit(horizontal);
    auto a0=idx(std::acos(bound(n.z,-1.,1.))/pi,c.nt), u0=idx(u,c.nu);
    auto az=idx(std::acos(bound(dot(a,f.t),-1.,1.))/pi,c.na);
    auto sample=[&](int t,int v){
        int j=(t*(c.nu+1)+v)*(c.na+1)+az.i;
        return mixv(table[j],table[j+1],az.f);
    };
    V v=mixv(mixv(sample(a0.i,u0.i),sample(a0.i,u0.i+1),u0.f),
             mixv(sample(a0.i+1,u0.i),sample(a0.i+1,u0.i+1),u0.f),a0.f);
    Frame f2=meridian(n,q,a,u);
    return v.x*sym(f2.t,f2.t)+v.y*sym(f2.y,f2.y)
          +(dot(a,f.y)<0?-2.:2.)*v.z*sym(f2.t,f2.y);
}
M direct_ocean(const Config& c,V n,V o) {
    double ui=dot(n,sun),uo=dot(n,o);if(ui<=0||uo<=0)return {};
    double cosine=std::sqrt(std::max(0.,.5*(1+dot(o,sun))));if(cosine<1e-6)return {};
    double hn=(ui+uo)/(2*cosine),h2=hn*hn;if(h2<1e-12)return {};
    double norm=c.surface_t(ui)*std::exp(-std::max(0.,1-h2)/(h2*c.sigma))
               /(8*c.sigma*uo*h2*h2*(1.+c.shadow_lambda(uo)+c.shadow_lambda(ui)));
    if(norm==0)return {};
    V s=cross(sun,o);s=dot(s,s)>1e-20?unit(s):transverse(o);
    V p=cross(s,o);auto fr=fresnel(cosine);
    return norm*(fr.rs*fr.rs*sym(s,s)+fr.rp*fr.rp*sym(p,p));
}
M direct_moment(const Config& c,V n,const Frame& f,double r) {
    V x=r*n;
    M total=(.125*c.solar_t(x))*proj(sun);
    const double h=r-R;
    for(int j=0;j<c.mu.n;j++) {
        // Resolved glint integration in the visible disk, parameterized by
        // emergent cosine at the ocean; exact limb and solid-angle Jacobian.
        double u=c.mu.x[j],p=R*u,radial=std::sqrt(p*p+h*(r+R)),mx=radial/r;
        double sx=(R/r)*std::sqrt(1-u*u),length=h*(r+R)/(p+radial);
        double tau=0,prev=p;
        for(int l=0;l<c.nl && c.rad[l]<r-1e-10;l++){
            double upper=std::min(c.rad[l+1],r);
            double next=std::sqrt(p*p+(upper-R)*(upper+R));tau+=c.beta[l]*(next-prev);prev=next;
        }
        double wt=c.mu.w[j]*std::exp(-tau)*(R/r)*(R/r)*u/(4*pi*mx);
        const double bounds[5]={0,.07,.23,.65,pi};
        for(int k=0;k<4;k++)for(int a=0;a<c.phi.n;a++){
            double ph=bounds[k]+(bounds[k+1]-bounds[k])*c.phi.x[a];
            V o=mx*n+sx*((-std::cos(ph))*f.t+std::sin(ph)*f.y);
            V g=unit(x-length*o);
            // The opposite azimuth is the mirror image; only even moment
            // components are retained in the axisymmetric frame.
            double w=wt*2*(bounds[k+1]-bounds[k])*c.phi.w[a];
            total=total+w*direct_ocean(c,g,o);
        }
    }
    M v=components(f,total);if(std::abs(n.z)>1.-1e-12){v.xx=v.yy=.5*(v.xx+v.yy);v.xz=0.;}return v;
}
M characteristic(const Config& c,const Moments& m,const Surface* surface,V x,V upstream,M* ground_part=nullptr) {
    V d=(-1.)*upstream; M source{};
    double trans=1.;
    double hit=c.walk(x,upstream,[&](int l,double a,double b){
        if(trans<1e-19 || c.sca[l]<=0){trans*=std::exp(-c.beta[l]*(b-a));return;}
        const double optical=c.beta[l]*(b-a);
        // Midpoint in optical-transmission measure. Subdivision simultaneously
        // limits geometric and optical thickness in nearly tangent segments.
        int panels=std::max(c.nz,int(std::ceil(std::min(optical,45.)/c.ntau)));
        double size=(b-a)/panels,dt=optical/panels,tstep=std::exp(-dt);
        double gain=c.beta[l]>0?(-std::expm1(-dt))*c.sca[l]/c.beta[l]:c.sca[l]*size;
        double f=dt<1e-5?.5-dt/8.:-std::log1p(.5*std::expm1(-dt))/dt;
        for(int j=0;j<panels && trans>1e-19;j++) {
            source=source+(gain*trans)*field_at(c,m,l,x+(a+(j+f)*size)*upstream);
            trans*=tstep;
        }
    });
    M result=rayleigh(source,d);
    if(ground_part)*ground_part={};
    if(surface && hit>=0 && trans>1e-19) {
        V ground=unit(x+hit*upstream);M reflected=trans*surface_at(c,*surface,ground,d);
        result=result+reflected;
        if(ground_part)*ground_part=reflected;
    }
    return result;
}
M next_moment(const Config& c,const Moments& m,const Surface& surface,const Frame& f,double r) {
    M value{};V x=r*f.n;
    double horizon=-std::sqrt(std::max(0.,(r-R)*(r+R)))/r;
    double bounds[4]={-1.,horizon,0.,1.};
    for(int panel=0;panel<3;panel++){
        double width=bounds[panel+1]-bounds[panel];if(width<1e-12)continue;
        for(int j=0;j<c.mu.n;j++) {
            double u=bounds[panel]+width*c.mu.x[j],s=std::sqrt(1-u*u);
            for(int a=0;a<c.phi.n;a++){
                double ph=pi*c.phi.x[a];
                V e=u*f.n+s*(std::cos(ph)*f.t+std::sin(ph)*f.y);
                value=value+(.5*width*c.mu.w[j]*c.phi.w[a])*characteristic(c,m,&surface,x,e);
            }
        }
    }
    M v=components(f,value);if(std::abs(f.n.z)>1.-1e-12){v.xx=v.yy=.5*(v.xx+v.yy);v.xz=0.;}return v;
}
void make_surface(const Config& c,const Moments& m,Surface& boundary,int threads) {
    // Downwelling radiance can reach the convex ocean only from atmosphere.
    // Tabulate it first, then integrate its rough-facet reflection. Neither
    // boundary introduces a new atmospheric scattering event.
    Surface down(boundary.size());
    #pragma omp parallel for num_threads(threads) schedule(dynamic)
    for(int k=0;k<=c.nt;k++){
        Frame f=c.frames[k];
        for(int j=0;j<=c.nu;j++)for(int a=0;a<=c.na;a++){
            double u=double(j)/c.nu,s=std::sqrt(1-u*u),ph=pi*a/c.na;
            V tangent=std::cos(ph)*f.t+std::sin(ph)*f.y,q=u*f.n+s*tangent;
            M light=characteristic(c,m,nullptr,R*f.n,q);Frame g=meridian(f.n,q,tangent,u);
            down[(k*(c.nu+1)+j)*(c.na+1)+a]={quad(light,g.t),quad(light,g.y),dot(g.t,mul(light,g.y))};
        }
    }
    #pragma omp parallel for num_threads(threads) schedule(dynamic)
    for(int k=0;k<=c.nt;k++){
        Frame f=c.frames[k];
        for(int j=0;j<=c.nu;j++)for(int a=0;a<=c.na;a++){
            double u=std::max(1e-7,double(j)/c.nu),s=std::sqrt(1-u*u),ph=pi*a/c.na;
            V tangent=std::cos(ph)*f.t+std::sin(ph)*f.y,o=u*f.n+s*tangent;
            Frame g=meridian(f.n,o,tangent,u);M sum{};
            // PDF-weighted facet slopes integrated by quadrature, not drawn
            // from RNG. Uniform periodic quadrature about the emergent ray.
            int angles=4*c.phi.n;
            for(int ifa=0;ifa<c.facet.n;ifa++)for(int ka=0;ka<angles;ka++){
                double az=two_pi*(ka+.5)/angles,sl=std::sqrt(-c.sigma*std::log(c.facet.x[ifa])),hn=1/std::sqrt(1+sl*sl);
                V h=hn*(f.n+sl*(std::cos(az)*tangent+std::sin(az)*cross(f.n,tangent)));
                double oh=dot(o,h);if(oh<=1e-6)continue;
                V q=(2*oh)*h-o;double ui=dot(q,f.n);if(ui<=0)continue;
                V es=cross(h,o);es=dot(es,es)>1e-20?unit(es):transverse(o);
                V pi0=cross(es,(-1.)*q),po=cross(es,o);
                M li=surface_at(c,down,f.n,q);auto fr=fresnel(oh);
                M lr=(fr.rs*fr.rs*quad(li,es))*sym(es,es)+(fr.rp*fr.rp*quad(li,pi0))*sym(po,po)
                    +(2*fr.rs*fr.rp*dot(es,mul(li,pi0)))*sym(es,po);
                double wt=(c.facet.w[ifa]/angles)*oh/(u*hn*(1.+c.shadow_lambda(u)+c.shadow_lambda(ui)));
                sum=sum+wt*lr;
            }
            boundary[(k*(c.nu+1)+j)*(c.na+1)+a]={quad(sum,g.t),quad(sum,g.y),dot(g.t,mul(sum,g.y))};
        }
    }
}
}

extern "C" FD_EXPORT int moment_orders(int nl,const double* z,const double* tau,const double* ray,
    double wind,int nt,int nu,int na,int nz,int ntau,int nm,const double* xm,const double* wm,
    int np,const double* xp,const double* wp,int nf,const double* xf,const double* wf,
    int nd,const double* geometry,int max_order,int threads,double* output,double* first_boundary) {
    using namespace sos;
    try {
        if(nl<1||nt<2||nu<2||na<2||nz<1||ntau<1||nm<1||np<1||nf<1||nd<1||max_order<1||max_order>4||threads<1)return 2;
        Config c(nl,z,tau,ray,wind,nt,nu,na,nz,ntau,{nm,xm,wm},{np,xp,wp},{nf,xf,wf});
        Moments field((nl+1)*(nt+1)),next(field.size());
        Surface boundary((nt+1)*(nu+1)*(na+1));
        #pragma omp parallel for num_threads(threads) schedule(dynamic)
        for(int l=0;l<=nl;l++)for(int k=0;k<=nt;k++)field[l*(nt+1)+k]=direct_moment(c,c.frames[k].n,c.frames[k],c.rad[l]);
        for(int ord=0;ord<max_order;ord++) {
            make_surface(c,field,boundary,threads);
            #pragma omp parallel for num_threads(threads) schedule(static)
            for(int i=0;i<nd;i++){
                double sza=geometry[3*i],vza=geometry[3*i+1],raa=geometry[3*i+2];
                Frame f=axes({std::sin(sza),0,std::cos(sza)});
                V tangent=std::cos(raa)*f.t-std::sin(raa)*f.y;
                V d=std::cos(vza)*f.n+std::sin(vza)*tangent;
                double b=R*std::cos(vza),h=z[nl];
                double lim=h*(2*R+h)/(std::sqrt(b*b+h*(2*R+h))+b);
                M reflected{};
                M found=characteristic(c,field,&boundary,R*f.n+lim*d,(-1.)*d,ord==0?&reflected:nullptr);
                Frame g=meridian(f.n,d,tangent,std::cos(vza));
                auto record=[&](M m,double* value){
                    value[0]=tr(m);
                    value[1]=quad(m,g.t)-quad(m,g.y);
                    value[2]=-2*dot(g.t,mul(m,g.y));
                    if(vza==0.) {
                        // At nadir the principal-plane U is zero by symmetry.
                        // Report this single tensor in the requested meridian.
                        const double q0=quad(m,f.t)-quad(m,f.y);
                        value[1]=q0*std::cos(2*raa);
                        value[2]=-q0*std::sin(2*raa);
                    }
                    if(std::abs(std::sin(sza))<1e-12 || std::abs(std::sin(raa))<1e-12)value[2]=0;
                    if(std::abs(std::sin(sza))<1e-12 && std::abs(std::sin(vza))<1e-12)value[1]=0;
                };
                record(found,output+(ord*nd+i)*3);
                if(ord==0)record(reflected,first_boundary+i*3);
            }
            if(ord+1<max_order){
                #pragma omp parallel for num_threads(threads) schedule(dynamic)
                for(int l=0;l<=nl;l++)for(int k=0;k<=nt;k++)
                    next[l*(nt+1)+k]=next_moment(c,field,boundary,c.frames[k],c.rad[l]);
                field.swap(next);
            }
        }
        return 0;
    } catch(...) {return 1;}
}
