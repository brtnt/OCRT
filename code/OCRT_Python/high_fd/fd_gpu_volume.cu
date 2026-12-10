
// One work item handles the paired azimuth integrals for one direction,
// outgoing shell Gauss node, and sea disk cosine, as in quadrature.cpp.
extern "C" __global__ void sea_scatter(
    const double *angles, const double *radii, const double *d2, const double *z,
    const double *xv, const double *wv, const double *xm, const double *wm,
    const double *ca, const double *sa, const double *wa, const double *incident_chords,
    const double *incident, const double *tau, const double *ray, const double *energy,
    const double *solar_table, double variance, int directions, int nl, int ng,
    int nv, int nm, int na, int ns, int g0, int count, double *out) {
    int id = blockIdx.x*blockDim.x+threadIdx.x;
    const int dir = id/(nl*nv*nm);
    if (dir>=directions) return;
    const int im=id%nm, iv=id/nm%nv, k=id/(nm*nv)%nl;
    const double sza=angles[3*dir], vza=angles[3*dir+1], raa=angles[3*dir+2];
    const V zenith={0.,0.,1.}, sun={-sin(sza),0.,cos(sza)};
    const V view={-sin(vza)*cos(raa),sin(vza)*sin(raa),cos(vza)};
    V merid=zenith-dot(zenith,view)*view;
    merid=dot(merid,merid)<1.e-20?V{1.,0.,0.}:unit(merid);
    const V perp=cross(view,merid);
    const M sensor[3]={proj(view),sym(merid,merid)+(-1.)*sym(perp,perp),(-2.)*sym(merid,perp)};
    const double vproj=R*view.z;
    double previous=sqrt(vproj*vproj+d2[k+1]);
    const double lo=z[k]*(radii[k]+R)/(sqrt(vproj*vproj+d2[k])+vproj);
    const double hi=z[k+1]*(radii[k+1]+R)/(previous+vproj);
    const double segment=hi-lo, distance=lo+xv[iv]*segment;
    const V x=R*zenith+distance*view;
    const double r=sqrt(dot(x,x)), dz=radii[k+1]-radii[k];
    const V normal=(1./r)*x, tangent=dot(normal,sun)*normal-sun;
    const V xaxis=dot(tangent,tangent)>1.e-20?unit(tangent):transverse(normal);
    const V yaxis=cross(normal,xaxis);
    const double u=xm[im], proj=R*u, radial=sqrt(proj*proj+(r-R)*(r+R));
    const double mux=radial/r, sinx=R/r*sqrt(1.-u*u);
    const double length=(r-R)*(r+R)/(radial+proj);
    const double jac=(R/r)*(R/r)*u/mux;
    double weights[8]={};
    for (int j=0;j<nl;++j) {
        double mass;
        if (j<k) mass=incident[im*nl+j];
        else if (j==k)
            mass=(hi-distance)/dz+(r-radii[k])*(r+radii[k])/(dz*(radial+incident_chords[im*nl+k]));
        else {
            const double next=sqrt(vproj*vproj+d2[j+1]);
            mass=(radii[j+1]+radii[j])/(next+previous);
            previous=next;
        }
        for (int g=0;g<count;++g) weights[g]+=tau[(g0+g)*nl+j]*mass;
    }
    for (int g=0;g<count;++g)
        weights[g]=energy[g0+g]*ray[(g0+g)*nl+k]*exp(-weights[g]);
    const double factor=(segment/dz)*wv[iv]*wm[im]*jac/(4*pi);
    double sum[3]={};
    for (int a=0;a<na;++a) {
        const V common=mux*normal+(sinx*ca[a])*xaxis, side=(sinx*sa[a])*yaxis;
        V o=common+side, n=(1./R)*(x-length*o);
        const double mu=dot(sun,n);
        if (mu<=0.) continue;
        const double pos=bound(mu,0.,1.)*ns;
        const int j=min((int)pos,ns-1);
        const double frac=pos-j;
        double spectrum=0.;
        for (int g=0;g<count;++g) {
            const double bottom=solar_table[j*ng+g0+g], top=solar_table[(j+1)*ng+g0+g];
            spectrum+=weights[g]*(bottom+frac*(top-bottom));
        }
        const double w=factor*wa[a]*spectrum;
        for (int sign=0;sign<2;++sign) {
            if (sign) { o=common-side; n=(1./R)*(x-length*o); }
            for (int c=0;c<3;++c)
                sum[c]+=w*rough_sun_I(n,o,sun,rayleigh(sensor[c],o),variance);
        }
    }
    for (int c=0;c<3;++c) out[3*id+c]=sum[c];
}
