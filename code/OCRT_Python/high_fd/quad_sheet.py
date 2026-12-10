"""Integrate solar→sea reflection→first atmospheric scatter on the FD angular grid."""
from concurrent.futures import ThreadPoolExecutor
import ctypes
from functools import lru_cache
import numpy as np
from fd_paths import native_path

@lru_cache(maxsize=32)
def nodes(n):
    x,w=np.polynomial.legendre.leggauss(n)
    return (x+1)/2,w/2

@lru_cache(maxsize=32)
def azimuth(n):
    # Subdivide close to the antisolar azimuth where the Fresnel lobe is narrow.
    # The full azimuth is included; every positive node has a negative partner.
    x,w=nodes(n)
    bounds=[0,.07,.23,.65,np.pi]
    return (np.concatenate([a+(b-a)*x for a,b in zip(bounds,bounds[1:])]),
            np.concatenate([(b-a)*w for a,b in zip(bounds,bounds[1:])]))


VZA = np.arange(33, dtype=float)*2.5
RAA = np.arange(37, dtype=float)*5.


@lru_cache(maxsize=1)
def library():
    dll=ctypes.CDLL(str(native_path("quad_sheet")))
    p=np.ctypeslib.ndpointer(dtype=np.float64,flags="C_CONTIGUOUS")
    i,d=ctypes.c_int,ctypes.c_double
    dll.make_table.argtypes=[i,i,p,p,i,p]
    dll.make_table.restype=i
    dll.reflected.argtypes=[i,i,p,p,p,p,d,d,d,d,i,p,p,i,p,p,i,p,p,i,p,p]
    dll.reflected.restype=i
    return dll


class SurfaceIntegral:
    """Immutable optical and quadrature arrays shared by all viewing directions."""
    def __init__(self,spec,*,vertical=3,mu=20,phi=8,sun_grid=2048):
        self.z,self.tau,self.ray,self.weight=[
            np.ascontiguousarray(spec[k],dtype=np.float64) for k in
            ("z_edges_km","tau_total","tau_rayleigh","weight")]
        nl,ng=len(self.z)-1,len(self.weight)
        if self.tau.shape!=(ng,nl) or self.ray.shape!=self.tau.shape or min(vertical,mu,phi)<1 or sun_grid<0:
            raise ValueError("Invalid spectrum or quadrature settings")
        if (nl<1 or ng<1 or self.z[0]!=0 or (np.diff(self.z)<=0).any()
                or any(not np.isfinite(a).all() for a in (self.z,self.tau,self.ray,self.weight))
                or (self.weight<0).any() or (self.ray<0).any() or (self.tau<0).any()
                or not np.isclose(np.sum(self.weight),1.,rtol=1e-10,atol=1e-12)):
            raise ValueError("Expected contiguous ascending shells and normalized nonnegative optical input")
        self.base=(nl,ng,self.z,self.tau,self.ray,self.weight)
        self.grid=(vertical,*nodes(vertical),mu,*nodes(mu),4*phi,*azimuth(phi))
        self.sun_grid=sun_grid
        self.table=np.empty((sun_grid+1,ng),dtype=np.float64)
        if sun_grid and library().make_table(nl,ng,self.z,self.tau,sun_grid,self.table):
            raise RuntimeError("Solar transmission table initialization failed")

    def point(self,sza,vza,raa,wind):
        """Positive VZA uses the native meridian; nadir uses its VZA→0 limit."""
        if not (0<=sza<90 and 0<=vza<90 and np.isfinite(raa) and wind>=0 and np.isfinite(wind)):
            raise ValueError("Expected finite daytime FD angles and nonnegative wind")
        raw_raa=0. if vza==0 or sza==0 else raa
        result=np.empty(3)
        status=library().reflected(*self.base,*np.deg2rad([sza,vza,raw_raa]),wind,
                                   *self.grid,self.sun_grid,self.table,result)
        if status or not np.isfinite(result).all(): raise ArithmeticError("Invalid surface integral")
        if sza==0 or raw_raa%180.==0: result[2]=0.
        if vza==0.:
            q=0. if sza==0. else result[1]
            a=np.deg2rad(2*raa)
            result[1:]=[q*np.cos(a),-q*np.sin(a)]
            if raa%90.==0: result[2]=0.
        return result

    def sheet(self,*,sza=80.,wind=2.,vza=VZA,raa=RAA,workers=8):
        vza=np.asarray(vza,dtype=float); raa=np.asarray(raa,dtype=float)
        if vza.ndim!=1 or raa.ndim!=1 or not len(vza) or not len(raa) or workers<1:
            raise ValueError("Expected one-dimensional FD angle arrays and positive worker count")
        if not np.isfinite(raa).all():
            raise ValueError("Relative azimuth must be finite")
        result=np.empty((len(vza),len(raa),3))
        def cell(job):
            i,j=job
            return i,j,self.point(sza,vza[i],0. if vza[i]==0. or sza==0. else raa[j],wind)
        jobs=[(i,j) for i,v in enumerate(vza) for j in (range(1) if v==0. or sza==0. else range(len(raa)))]
        with ThreadPoolExecutor(max_workers=workers) as pool:
            for i,j,val in pool.map(cell,jobs):
                if vza[i]==0.:
                    angle=np.deg2rad(2*raa)
                    result[i,:,0]=val[0]
                    result[i,:,1]=val[1]*np.cos(angle)
                    result[i,:,2]=-val[1]*np.sin(angle)
                    result[i,raa%90.==0,2]=0.
                elif sza==0.: result[i]=val
                else: result[i,j]=val
        return result
