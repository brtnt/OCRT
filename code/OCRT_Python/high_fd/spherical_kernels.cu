// Definitions of vector operators, frames, sources and characteristics precede this file.
// One block sums the angular terms for exactly one outgoing ray or one atmosphere cell.
#define ARGS const double* optical,const double* quadrature,double* sunlight,Frame* frames
#define CONFIG Config c(optical,quadrature,sunlight,frames)

extern "C" __global__ void axes_kernel(Frame* frames) {
    int k=blockIdx.x*blockDim.x+threadIdx.x;
    if(k<=144){double angle=pi*k/144;frames[k]=axes({sin(angle),0.,cos(angle)});}
}
extern "C" __global__ void solar_ground(ARGS) {
    int k=blockIdx.x*blockDim.x+threadIdx.x;
    if(k>4096)return;
    CONFIG;
    double u=double(k)/4096,tau=0;
    c.walk({0,0,R},{sqrt(1-u*u),0,u},[&](int i,double a,double b){tau+=c.beta[i]*(b-a);});
    sunlight[k]=exp(-tau);
}
extern "C" __global__ void initial_field(ARGS,M* field) {
    int i=blockIdx.x*blockDim.x+threadIdx.x;
    if(i>=40*145)return;
    CONFIG;
    Frame f=c.frames[i%145];
    field[i]=direct_moment(c,f.n,f,c.rad[i/145]);
}
extern "C" __global__ void downward(ARGS,const M* field,V* down) {
    int i=blockIdx.x*blockDim.x+threadIdx.x;
    if(i>=145*33*29)return;
    CONFIG;
    int a=i%29,j=i/29%33,k=i/(29*33);
    Frame f=c.frames[k];
    double u=double(j)/c.nu,s=sqrt(1-u*u),ph=pi*a/c.na;
    V tangent=cos(ph)*f.t+sin(ph)*f.y,q=u*f.n+s*tangent;
    M light=characteristic(c,field,nullptr,R*f.n,q);
    Frame g=meridian(f.n,q,tangent,u);
    down[i]={quad(light,g.t),quad(light,g.y),dot(g.t,mul(light,g.y))};
}

// Fixed tree order for double precision reduction without cross-block atomics.
template<int threads>
M sum_block(M value,double* scratch) {
    int t=threadIdx.x;
    double* row=scratch+6*t;
    row[0]=value.xx;row[1]=value.yy;row[2]=value.zz;
    row[3]=value.xy;row[4]=value.xz;row[5]=value.yz;
    __syncthreads();
    for(int stride=threads/2;stride;stride/=2) {
        if(t<stride) {
            for(int j=0;j<6;j++) row[j]+=row[stride*6+j];
        }
        __syncthreads();
    }
    return {row[0],row[1],row[2],row[3],row[4],row[5]};
}
extern "C" __global__ void reflect_downward(ARGS,const V* down,V* boundary) {
    __shared__ double scratch[64*6];
    CONFIG;
    int i=blockIdx.x,a=i%29,j=i/29%33,k=i/(29*33);
    Frame f=c.frames[k];
    double u=max(1.e-7,double(j)/c.nu),s=sqrt(1-u*u),ph=pi*a/c.na;
    V tangent=cos(ph)*f.t+sin(ph)*f.y,o=u*f.n+s*tangent;
    Frame g=meridian(f.n,o,tangent,u);M sum{};
    int angles=4*c.phi.n;
    for(int n=threadIdx.x;n<c.facet.n*angles;n+=blockDim.x) {
        int ifa=n/angles,ka=n%angles;
        double az=two_pi*(ka+.5)/angles,sl=sqrt(-c.sigma*log(c.facet.x[ifa])),hn=1/sqrt(1+sl*sl);
        V h=hn*(f.n+sl*(cos(az)*tangent+sin(az)*cross(f.n,tangent)));
        double oh=dot(o,h);if(oh<=1.e-6)continue;
        V q=(2*oh)*h-o;double ui=dot(q,f.n);if(ui<=0)continue;
        V es=cross(h,o);es=dot(es,es)>1.e-20?unit(es):transverse(o);
        V pi0=cross(es,(-1.)*q),po=cross(es,o);
        M li=surface_at(c,down,f.n,q);auto fr=fresnel(oh);
        M lr=(fr.rs*fr.rs*quad(li,es))*sym(es,es)+(fr.rp*fr.rp*quad(li,pi0))*sym(po,po)
            +(2*fr.rs*fr.rp*dot(es,mul(li,pi0)))*sym(es,po);
        double wt=(c.facet.w[ifa]/angles)*oh/(u*hn*(1.+c.shadow_lambda(u)+c.shadow_lambda(ui)));
        sum=sum+wt*lr;
    }
    sum=sum_block<64>(sum,scratch);
    if(threadIdx.x==0)boundary[i]={quad(sum,g.t),quad(sum,g.y),dot(g.t,mul(sum,g.y))};
}
extern "C" __global__ void advance_field(ARGS,const M* field,const V* boundary,M* next) {
    __shared__ double scratch[128*6];
    CONFIG;
    int i=blockIdx.x;
    Frame f=c.frames[i%145];double r=c.rad[i/145];
    V x=r*f.n; M value{};
    double horizon=-sqrt(max(0.,(r-R)*(r+R)))/r;
    double bounds[4]={-1.,horizon,0.,1.};
    for(int n=threadIdx.x;n<3*c.mu.n*c.phi.n;n+=blockDim.x) {
        int a=n%c.phi.n,j=n/c.phi.n%c.mu.n,panel=n/(c.phi.n*c.mu.n);
        double width=bounds[panel+1]-bounds[panel];if(width<1.e-12)continue;
        double u=bounds[panel]+width*c.mu.x[j],s=sqrt(1-u*u);
        double ph=pi*c.phi.x[a];
        V e=u*f.n+s*(cos(ph)*f.t+sin(ph)*f.y);
        value=value+(.5*width*c.mu.w[j]*c.phi.w[a])*characteristic(c,field,&boundary,x,e);
    }
    value=sum_block<128>(value,scratch);
    if(threadIdx.x==0){
        M v=components(f,value);if(fabs(f.n.z)>1.-1.e-12){v.xx=v.yy=.5*(v.xx+v.yy);v.xz=0.;}
        next[i]=v;
    }
}
extern "C" __global__ void observer(ARGS,const M* field,const V* boundary,const double* geom,
       int count,int ord,double* out,double* surface_first) {
    int i=blockIdx.x*blockDim.x+threadIdx.x;
    if(i>=count)return;
    CONFIG;
    double sza=geom[3*i],vza=geom[3*i+1],raa=geom[3*i+2];
    Frame f=axes({sin(sza),0.,cos(sza)});
    V tangent=cos(raa)*f.t-sin(raa)*f.y;
    V d=cos(vza)*f.n+sin(vza)*tangent;
    double b=R*cos(vza),h=c.rad[c.nl]-R;
    double lim=h*(2*R+h)/(sqrt(b*b+h*(2*R+h))+b);
    M reflected{};M found=characteristic(c,field,&boundary,R*f.n+lim*d,(-1.)*d,ord==0?&reflected:nullptr);
    Frame g=meridian(f.n,d,tangent,cos(vza));
    auto record=[&](M m,double* value){
        value[0]=tr(m);value[1]=quad(m,g.t)-quad(m,g.y);value[2]=-2*dot(g.t,mul(m,g.y));
        if(vza==0.){double q0=quad(m,f.t)-quad(m,f.y);value[1]=q0*cos(2*raa);value[2]=-q0*sin(2*raa);}
        if(fabs(sin(sza))<1.e-12 || fabs(sin(raa))<1.e-12)value[2]=0.;
        if(fabs(sin(sza))<1.e-12 && fabs(sin(vza))<1.e-12)value[1]=0.;
    };
    record(found,out+(ord*count+i)*3);if(ord==0)record(reflected,surface_first+i*3);
}
