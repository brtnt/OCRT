"""CUDA evaluation of the frozen CPU quadrature. Only the loop parallelism changes.

The shell tracer, interpolation, Cartesian Stokes transport and Fresnel operators
are read directly from the included C++ sources. The supplied CUDA kernels
map independent angular nodes to threads, with double precision reductions.
"""
from functools import lru_cache
from pathlib import Path
import os
import tempfile

import numpy as np

HERE = Path(__file__).resolve().parent
os.environ.setdefault("CUPY_CACHE_DIR", str(Path(tempfile.gettempdir()) / "ocrt_fd_doublek7_cupy"))
import cupy as cp
from fd_spherical import default_grid
from moment_sos import _gauss


def device_source():
    root = HERE / "source"
    common = (root / "sphere/operators.inc").read_text(encoding="utf8")
    native = (root / "lut_generation_pilot/moment_sos.cpp").read_text(encoding="utf8")
    def section(src, first, last):
        i = src.index(first)
        return src[i:src.index(last, i)]
    basic = section(common, "constexpr double pi=", "using Analyzers=")
    basic += section(common, "M rayleigh(", "void reflect(")
    geometry = section(native, "const V sun", "struct Config {")
    geometry = geometry.replace("const V sun", "constexpr V sun").replace("const M zero", "constexpr M zero")
    config = """
struct Config {
    int nl=39, nt=144, nu=32, na=28, nz=1, ntau=1;
    const double *rad, *beta, *sca, *ground_sun;
    double sigma;
    Q mu,phi,facet;
    const Frame *frames;
    Config(const double *p,const double *q,const double *g,const Frame *fr):
        rad(p),beta(p+40),sca(p+79),ground_sun(g),sigma(p[118]),
        mu{20,q,q+20},phi{12,q+40,q+52},facet{18,q+64,q+82},frames(fr){}
"""
    tracer = section(native, "    template <class F>", "// Rayleigh sources")
    tracer = tracer.replace("int(std::upper_bound(rad.begin(),rad.end(),r+2e-10)-rad.begin())",
                            "upper_index(rad,nl+1,r+2e-10)")
    fields = section(native, "M field_at(", "M next_moment(")
    code = basic + geometry + """
int upper_index(const double *p,int count,double value) {
    int lo=0,hi=count;
    while(lo<hi) {int mid=(lo+hi)/2; if(p[mid]<=value) lo=mid+1; else hi=mid;}
    return lo;
}
template<class T>T clamp(T u,T lo,T hi){return max(lo,min(hi,u));}
""" + config + tracer + "using Moments=const M*; using Surface=const V*;\n" + fields
    cuda = (HERE/"spherical_kernels.cu").read_text(encoding="utf8")
    return code.replace("std::", "") + cuda


@lru_cache(maxsize=1)
def kernels():
    names = ("axes_kernel","solar_ground","initial_field","downward","reflect_downward",
             "advance_field","observer")
    mod = cp.RawModule(code=device_source(), options=("--std=c++17","--device-as-default-execution-space",
                       "--fmad=false"), name_expressions=names)
    return {name:mod.get_function(name) for name in names}


class Transport:
    def __init__(self,spec,geometry,wind):
        self.spec=spec
        self.geom=np.asarray(geometry,dtype=float)
        self.dgeom=cp.asarray(np.ascontiguousarray(np.deg2rad(self.geom)))
        self.wind=wind
        g=default_grid()
        if tuple(g.__dict__.values())!=(144,32,28,1,1,20,12,18,1) or len(spec["z_edges_km"])!=40:
            raise ValueError("Unsupported quadrature; use the frozen CPU solver for other settings")
        self.rad=6371.+np.asarray(spec["z_edges_km"])
        self.k=kernels()
        self.q=cp.asarray(np.concatenate([v for n in (20,12,18) for v in _gauss(n)]))
        self.frames=cp.empty((145,9))
        self.k["axes_kernel"]((2,),(128,),(self.frames,))
        self.sun=cp.empty(4097)
        self.mom=cp.empty((40,145,6))
        self.next=cp.empty_like(self.mom)
        self.down=cp.empty((145,33,29,3))
        self.up=cp.empty_like(self.down)
        self.out=cp.empty((4,len(self.geom),3))
        self.boundary=cp.empty((len(self.geom),3))

    def solve(self,idx):
        sc=self.spec
        dz=np.diff(self.rad)
        p=cp.asarray(np.r_[self.rad,sc["tau_total"][idx]/dz,sc["tau_rayleigh"][idx]/dz,
                           .003+.00512*self.wind])
        args=(p,self.q,self.sun,self.frames)
        self.k["solar_ground"]((65,),(64,),args)
        self.k["initial_field"]((91,),(64,),(*args,self.mom))
        for n in range(4):
            self.k["downward"]((2169,),(64,),(*args,self.mom,self.down))
            self.k["reflect_downward"]((145*33*29,),(64,),(*args,self.down,self.up))
            nd=len(self.geom)
            self.k["observer"](((nd+31)//32,),(32,),
                (*args,self.mom,self.up,self.dgeom,np.int32(nd),np.int32(n),self.out,self.boundary))
            if n<3:
                self.k["advance_field"]((40*145,),(128,),(*args,self.mom,self.up,self.next))
                self.mom,self.next=self.next,self.mom
        return self.out.get(),self.boundary.get()
