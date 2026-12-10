/* Matched spherical/plane backward polarized transport in the archived mixed atmosphere. */
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>
using std::array;
using std::vector;
constexpr double pi=3.14159265358979323846,R=6371.,H=100.,nw=1.34,delta=.0279;
constexpr double anis=2*(1-delta)/(2+delta), eps=1e-12;
struct V {double x,y,z;};
V operator+(V a,V b){return {a.x+b.x,a.y+b.y,a.z+b.z};}
V operator-(V a,V b){return {a.x-b.x,a.y-b.y,a.z-b.z};}
V operator*(double q,V a){return {q*a.x,q*a.y,q*a.z};}
double dot(V a,V b){return a.x*b.x+a.y*b.y+a.z*b.z;}
V cross(V a,V b){return {a.y*b.z-a.z*b.y,a.z*b.x-a.x*b.z,a.x*b.y-a.y*b.x};}
V unit(V a){return (1/std::sqrt(dot(a,a)))*a;}
V transverse(V n){V t=std::fabs(n.z)<.8?V{0,0,1}:V{1,0,0};return unit(cross(t,n));}
double bound(double x,double a,double b){return std::max(a,std::min(x,b));}
struct M {double xx=0,yy=0,zz=0,xy=0,xz=0,yz=0;};
M operator+(M a,M b){return {a.xx+b.xx,a.yy+b.yy,a.zz+b.zz,a.xy+b.xy,a.xz+b.xz,a.yz+b.yz};}
M operator*(double v,M a){return {v*a.xx,v*a.yy,v*a.zz,v*a.xy,v*a.xz,v*a.yz};}
M sym(V a,V b){return {a.x*b.x,a.y*b.y,a.z*b.z,(a.x*b.y+b.x*a.y)/2,(a.x*b.z+b.x*a.z)/2,(a.y*b.z+b.y*a.z)/2};}
M proj(V u){return {1-u.x*u.x,1-u.y*u.y,1-u.z*u.z,-u.x*u.y,-u.x*u.z,-u.y*u.z};}
V mul(M m,V a){return {m.xx*a.x+m.xy*a.y+m.xz*a.z,m.xy*a.x+m.yy*a.y+m.yz*a.z,m.xz*a.x+m.yz*a.y+m.zz*a.z};}
double tr(M m){return m.xx+m.yy+m.zz;}
double quad(M m,V u){return dot(u,mul(m,u));}
using Analyzers=array<M,3>;
/* Adjoint of depolarizing Rayleigh. Spatial coherency implements parallel
 * transport in Cartesian space and changes of scattering/meridian bases. */
M rayleigh(M m,V u){
    V v=mul(m,u);
    return (1.5*anis)*(m+(-2.)*sym(u,v)+dot(v,u)*sym(u,u))
            +(.5*(1-anis)*tr(m))*proj(u);
}
struct Fresnel {double rs,rp;};
Fresnel fresnel(double mu){
    double q=std::sqrt(nw*nw-1+mu*mu);
    return {(mu-q)/(mu+q),(nw*nw*mu-q)/(nw*nw*mu+q)};
}
void reflect(Analyzers& a,V upstream,V downstream,V normal){
    V s=cross(normal,downstream);s=dot(s,s)>1e-20?unit(s):transverse(downstream);
    V po=cross(s,downstream),pin=cross(s,upstream);
    auto f=fresnel(std::fabs(dot(normal,downstream)));
    const M ss=sym(s,s),pp=sym(pin,pin),sp=sym(s,pin);
    for(M& m:a)m=(f.rs*f.rs*quad(m,s))*ss+(f.rp*f.rp*quad(m,po))*pp
                  +(2*f.rs*f.rp*dot(s,mul(m,po)))*sp;
}

/* OCRT black Fresnel ocean, isotropic Cox--Munk at the requested wind (sigma_type=1).
 * n points into air, o and sun point away from the mean surface. The
 * Cartesian electric-field coherency analyzer is expressed in world space.
 * Masking/shadowing is the native additive Sancer expression.
 */
thread_local double rough_sigma2;

inline double rough_lambda(double mu) {
    if (mu >= 1.0-1e-10) return 0.0;
    const double v = mu/std::sqrt(rough_sigma2*std::max(1e-20,1.0-mu*mu));
    if (v>20.) return 0.0;
    return 0.5*(std::exp(-v*v)/(v*std::sqrt(pi)) - std::erfc(v));
}

/* Importance sample D(h) (n.h) dh using isotropic Gaussian facet slopes.
 * For omega_i = 2(o.h)h - o, d(omega_i) = 4(o.h) dh. BRDF * mu_i /
 * direction pdf then reduces to S_bi * (o.h)/[(n.o)(n.h)] times Fresnel.
 * Rejected slopes have zero measure in the physical integrand, not a
 * conditional density with subsequent renormalization.
 */
inline bool rough_reflect(V n,V o,double u,double v,V& d,Analyzers& A) {
    const double mu_o = dot(n,o);
    if (mu_o<=0) return false;
    const V tx=transverse(n), ty=cross(n,tx);
    const double slope=std::sqrt(-rough_sigma2*std::log(u)), phi=2*pi*v;
    const double nz=1.0/std::sqrt(1.0+slope*slope);
    const V h=nz*(n+(slope*std::cos(phi))*tx+(slope*std::sin(phi))*ty);
    const double cosine=dot(o,h);
    if (cosine<=1e-6) return false;
    d=(2*cosine)*h-o;
    const double mu_i=dot(n,d);
    if (mu_i<=0.) return false;
    const double weight=cosine/(mu_o*nz*(1.+rough_lambda(mu_o)+rough_lambda(mu_i)));
    reflect(A,(-1.)*d,o,h);
    for (M& m:A) m=weight*m;
    return true;
}

/* pi * mu_sun * BRDF acting on unpolarized F0=1, contracted with
 * one downstream analyzer. No direct or view optical transmission here.
 */
inline double rough_sun_I(V n,V o,V sun,const M& analyzer) {
    const double mu_o=dot(n,o), mu_i=dot(n,sun);
    if (mu_o<=0 || mu_i<=0) return 0.;
    const double c2=0.5*(1.+dot(o,sun));
    if (c2<=1e-12) return 0.;
    const double c=std::sqrt(c2), nz=(mu_o+mu_i)/(2*c), nz2=nz*nz;
    if (nz<=1e-6) return 0.;
    const double tan2=std::max(0.,1.-nz2)/std::max(nz2,1e-8);
    const double shape=std::exp(-tan2/rough_sigma2);
    if (shape==0.) return 0.;
    V s=cross(sun,o);
    s=dot(s,s)>1e-20 ? unit(s) : transverse(o);
    const V p=cross(s,o);
    const auto f=fresnel(c);
    const double pol=.5*(f.rs*f.rs*quad(analyzer,s)+f.rp*f.rp*quad(analyzer,p));
    return pol*shape/(4.*rough_sigma2*mu_o*nz2*nz2*(1.+rough_lambda(mu_o)+rough_lambda(mu_i)));
}
