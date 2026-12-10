"""Crash-safe scene checkpoints and the FD-axis NetCDF for a manual LUT build."""
import contextlib
import hashlib
import json
import os
from pathlib import Path
import sqlite3
import zlib

import numpy as np

VZA=np.arange(33)*2.5
RAA=np.arange(37)*5.


@contextlib.contextmanager
def controller_lock(root):
    root.mkdir(parents=True,exist_ok=True)
    with (root/"controller.lock").open("a+b") as f:
        if os.name=="nt":
            import msvcrt
            if f.tell()==0:
                f.write(b"0")
                f.flush()
            f.seek(0)
            acquire=lambda: msvcrt.locking(f.fileno(),msvcrt.LK_NBLCK,1)
            release=lambda: msvcrt.locking(f.fileno(),msvcrt.LK_UNLCK,1)
        else:
            import fcntl
            acquire=lambda: fcntl.flock(f,fcntl.LOCK_EX|fcntl.LOCK_NB)
            release=lambda: fcntl.flock(f,fcntl.LOCK_UN)
        try:
            acquire()
        except OSError as ex:
            raise RuntimeError(f"Another generator is using {root}") from ex
        try:
            yield
        finally:
            f.seek(0)
            release()


def write_json(path,values):
    tmp=path.with_suffix(".tmp")
    with tmp.open("w",encoding="utf8") as f:
        json.dump(values,f,indent=2,allow_nan=False,ensure_ascii=False)
        f.write("\n")
        f.flush()
        os.fsync(f.fileno())
    os.replace(tmp,path)


def scene_path(root,sza,wind):
    return Path(root)/"checkpoints"/f"s{round(sza*10):03d}_w{int(wind):02d}.sqlite"


def connect(path):
    path.parent.mkdir(exist_ok=True,parents=True)
    db=sqlite3.connect(path,timeout=50)
    db.execute("PRAGMA synchronous=FULL")
    db.execute("""CREATE TABLE IF NOT EXISTS sheets (
      nm INTEGER PRIMARY KEY, f0 REAL NOT NULL, nodes INTEGER NOT NULL,
      seconds REAL NOT NULL, data BLOB NOT NULL, digest TEXT NOT NULL)""")
    return db


def save(db,nm,rho,f0,nodes,seconds):
    a=np.asarray(rho,dtype="<f8",order="C")
    if a.shape!=(33,37,3) or not np.isfinite(a).all() or (a[:,:,0]<=0).any():
        raise ValueError(f"Invalid Stokes at {nm} nm")
    if not np.isfinite(f0) or f0<=0 or nodes<1 or not np.isfinite(seconds): raise ValueError("Invalid band metadata")
    raw=a.tobytes()
    with db:
        db.execute("INSERT INTO sheets VALUES (?,?,?,?,?,?)",(int(nm),float(f0),int(nodes),float(seconds),
                   zlib.compress(raw,1),hashlib.sha256(raw).hexdigest()))


def rows(db):
    for nm,f0,nodes,seconds,blob,digest in db.execute("SELECT * FROM sheets ORDER BY nm"):
        raw=zlib.decompress(blob)
        if hashlib.sha256(raw).hexdigest()!=digest: raise OSError(f"Checkpoint checksum mismatch at {nm} nm")
        yield nm,f0,nodes,seconds,np.frombuffer(raw,dtype="<f8").reshape(33,37,3)


def count(root):
    n=0
    for path in (root/"checkpoints").glob("*.sqlite"):
        with contextlib.closing(sqlite3.connect(path,timeout=15)) as db:
            if db.execute("SELECT 1 FROM sqlite_master WHERE name='sheets'").fetchone():
                n+=db.execute("SELECT COUNT(*) FROM sheets").fetchone()[0]
    return n


def export(root,config,signature):
    from netCDF4 import Dataset
    root=Path(root)
    dest=root/"rayleigh_fd.nc"
    if dest.exists():
        with Dataset(dest) as d:
            if getattr(d,"signature",None)!=signature or getattr(d,"complete",0)!=1: raise ValueError("Existing NetCDF differs")
        return dest
    stage=root/"rayleigh_fd.partial.nc"
    winds=config["winds"]; wv=config["wavelengths"]; szas=config["sza"]
    pos={nm:i for i,nm in enumerate(wv)}
    with Dataset(stage,"w",format="NETCDF4") as d:
        d.set_fill_off()
        d.signature=signature
        d.model=config["method"]
        d.scene="Black Fresnel ocean; direct surface-only sunlight separated; Rayleigh; O3=0, H2O=0; AFGL usstd76 O2/NO2/CO2/CH4"
        d.reference_plane="OCRT viewing meridian; rho_j = pi Ltoa_j / (F0 cos(SZA)); Ltoa is integrated over 1 nm box"
        axes={"wind":(winds,"m s-1"),"wavelength":(wv,"nm"),"raa":(RAA,"degree"),"vza":(VZA,"degree"),"sza":(szas,"degree")}
        for name,(axis,unit) in axes.items():
            d.createDimension(name,len(axis))
            v=d.createVariable(name,"f8",(name,)); v.units=unit; v[:]=axis
        energy=d.createVariable("F0","f8",("wavelength","sza")); energy.units="W m-2"
        nodesv=d.createVariable("spectral_nodes","i2",("wavelength","sza"))
        outputs={}
        for prefix,unit in (("rho","1"),("Ltoa","W m-2 sr-1")):
            for j,k in enumerate("IQU"):
                v=d.createVariable(f"{prefix}_{k}","f4",tuple(axes),zlib=True,complevel=1,chunksizes=(1,1,37,33,1))
                v.units=unit; outputs[prefix,j]=v
        for iw,wind in enumerate(winds):
            for ia,sza in enumerate(szas):
                path=scene_path(root,sza,wind)
                if not path.is_file(): raise ValueError(f"Incomplete scene {path}")
                with contextlib.closing(connect(path)) as db:
                    found=set()
                    for nm,f0,nodes,_,rho in rows(db):
                        idx=pos[nm]
                        found.add(nm)
                        if iw==0: energy[idx,ia]=f0; nodesv[idx,ia]=nodes
                        elif not np.isclose(float(energy[idx,ia]),f0,rtol=1e-12) or int(nodesv[idx,ia])!=nodes:
                            raise ValueError("Different spectral rule for different winds")
                        scale=f0*np.cos(np.deg2rad(sza))/np.pi
                        for j in range(3):
                            sheet=rho[:,:,j].T
                            outputs["rho",j][iw,idx,:,:,ia]=sheet
                            outputs["Ltoa",j][iw,idx,:,:,ia]=sheet*scale
                    if found!=set(wv): raise ValueError(f"Incomplete spectrum in {path}")
        d.complete=1
    os.replace(stage,dest)
    return dest
