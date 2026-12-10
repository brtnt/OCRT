"""The 1 nm FD spectral rule for a Rayleigh/black Fresnel ocean calculation."""
import ctypes
from functools import lru_cache
import importlib.util
from pathlib import Path
import numpy as np

from fd_paths import native_path
WINDOWS=((684,698),(748,781))


class Spectra:
    def __init__(self,core):
        self.core=Path(core).resolve()
        self.afgl=np.loadtxt(self.core/"inputs/afgl_atm/afgl_usstd76.dat")
        z=self.afgl[:,0]
        self.z=z
        self.gas={}
        for key,col in (("o2",6),("no2",8),("co2",7),("ch4",9)):
            x=np.loadtxt(self.core/f"inputs/xsec/xsec_{key}.dat")
            s=x[1:]
            if len(s)!=len(z) or x[0,0]>350 or x[0,-1]<1100:
                raise ValueError(f"Incomplete {key} spectrum")
            n=(self.afgl[:,3]*self.afgl[:,col]*1e-6)[:,None]
            tau=(2*s[:-1]*n[:-1]+s[:-1]*n[1:]+s[1:]*n[:-1]+2*s[1:]*n[1:])*(np.diff(z)[:,None]*1.e5/6.)
            self.gas[key]=(x[0],tau)
        data=self.core.parent/"OCRT_Inelastic/data"
        f0=np.loadtxt(data/"solar/f0_tsis_1nm.txt")
        self.f0=dict(f0)
        density=self.afgl[:,3]*self.afgl[:,6]*1.e-6
        self.o2col=.5*(density[:-1]+density[1:])*np.diff(z)*1.e5
        mod=importlib.util.spec_from_file_location("fd_gas_bands",self.core/"scripts/inelastic_gas_bands.py")
        self.module=importlib.util.module_from_spec(mod)
        mod.loader.exec_module(self.module)
        self.rt=ctypes.CDLL(str(native_path("rayleigh", self.core)))
        self.rt.rt_rayleigh_tau_bodhaine1999_full.argtypes=[ctypes.c_double]*4
        self.rt.rt_rayleigh_tau_bodhaine1999_full.restype=ctypes.c_double
        self.rt.rt_molecular_us62_layer_fraction.argtypes=[ctypes.c_double]*2
        self.rt.rt_molecular_us62_layer_fraction.restype=ctypes.c_double
        self.profile=np.array([self.rt.rt_molecular_us62_layer_fraction(a,b) for a,b in zip(z[:-1],z[1:])])
        np.testing.assert_allclose(self.profile.sum(),1.,rtol=0,atol=1e-12)
        self.assets={}

    @lru_cache(maxsize=3)
    def groups(self,sza):
        g=self.module.GasBands(self.core,["--surface","black_fresnel_ocean","--pressure","1013","--atm-profile",
                               "usstd76","--gas-column-h2o","0","--gas-column-o3","0","--aod-555","0","--sza",str(sza)])
        g._spectra=self.assets
        return g

    def _gas(self,key,waves):
        axis,tau=self.gas[key]
        return np.stack([np.interp(waves,axis,level) for level in tau],axis=1)

    def ray(self,wave):
        return self.rt.rt_rayleigh_tau_bodhaine1999_full(wave,1013.,45.,0.)*self.profile
