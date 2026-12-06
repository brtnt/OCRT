#!/usr/bin/env python3
"""Compute first-event, water-leaving Rrs for one OCRT scene and one or more outputs."""
from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
from functools import lru_cache
from itertools import islice
import json
import math
import os
from pathlib import Path
import subprocess
import sys
import tempfile
from threading import Lock
import time


def pop_option(arguments, name, default=None):
    """Consume one explicitly specified option, detecting missing or repeated values."""
    if name not in arguments:
        return default
    index = arguments.index(name)
    if arguments.count(name) != 1 or index+1 >= len(arguments) or arguments[index+1].startswith("--"):
        raise ValueError(f"{name} requires one value")
    value = arguments[index+1]
    del arguments[index:index+2]
    return value


def value_of(arguments, name, default=None):
    return pop_option(arguments.copy(), name, default)


def invoke(worker, root, args, env, timeout):
    process = subprocess.run([str(worker), *map(str,args)], cwd=root, env=env, timeout=timeout,
                             stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    if process.returncode:
        error=(process.stderr+process.stdout).decode("utf8",errors="replace")
        raise RuntimeError(f"Native inelastic transport exited {process.returncode}: {error[-4000:]}")
    return process.stdout


def assigned_wavelengths(wavelengths):
    waves = [float(w) for w in wavelengths]
    if not waves or any(not math.isfinite(w) or not 330 <= w <= 1100 for w in waves):
        raise ValueError("Requested output must lie in 330–1100 nm")
    if len(set(waves)) != len(waves):
        raise ValueError("Repeated output wavelengths")
    return waves


def compute(root, engine, scene, mode, wavelengths, views, *, workers=1, timeout=3600,
            constant_yield=None, depth=None, env=None, consume=None, toa=False):
    """Use one per-call excitation cache shared by every output wavelength and observer."""
    import numpy as np
    from inelastic_gas_bands import GasBands
    from inelastic_band_transport import band_observation, excitation_moments, prepare_groups, simpson_wavelengths
    root, engine = Path(root).resolve(), Path(engine).resolve()
    module = root.parent / "OCRT_Inelastic"
    sys.path.insert(0,str(module))
    try:
        from ocrt_inelastic import Options, make_plan
        from inelastic_fields import FluorescenceBridge, load_native, raman_tensor
    finally:
        sys.path.remove(str(module))
    if workers < 1 or not math.isfinite(timeout) or timeout <= 0:
        raise ValueError("workers and timeout must be positive")
    start=time.perf_counter()
    scene=list(scene)
    if value_of(scene,"--surface")!="ocean" or value_of(scene,"--water-model")!="ocrt":
        raise ValueError("Inelastic sources require --surface ocean --water-model ocrt")
    if value_of(scene,"--sza") is None or value_of(scene,"--wind-speed") is None:
        raise ValueError("Supply solar zenith and wind speed for the water surface")
    if not 0<=float(value_of(scene,"--sza"))<90:
        raise ValueError("The plane-parallel coupled Rrs calculation requires 0 <= SZA < 90 degrees")
    if any(key in scene for key in ("--pssa","--ipss-coupled")):
        raise ValueError("Coupled IPSS surface feedback is unavailable for inelastic transport")
    if value_of(scene,"--q-convention","1")!="1":
        raise ValueError("Water inelastic Stokes tensors require OCRT --q-convention 1")
    if any(arg.startswith(("--review-","--band-","--volume-toa","--batch","--output","--lut","--ccrr-compare","--inelastic"))
           or arg in {"--plan-only","--vza-gap","--raa-gap","--vza","--raa","--wavelength","--help","--version"}
           for arg in scene):
        raise ValueError("Conflicting view, output or execution-mode switch in the native scene")
    if not views or any(not all(math.isfinite(float(v)) for v in view) for view in views):
        raise ValueError("At least one finite observer geometry is required")
    if toa and any(not 0 <= float(view[0]) < 90 for view in views):
        raise ValueError("Coupled TOA observations require 0 <= VZA < 90 degrees")
    outputs=assigned_wavelengths(wavelengths)
    if mode not in ("chl","cdom","raman","all"):
        raise ValueError("Choose chl, cdom, raman or all")
    opts=Options(chl=("morrison" if constant_yield is None else "constant") if mode in ("chl","all") else "off",
                 constant_yield=constant_yield,cdom="hawes" if mode in ("all","cdom") else "off",
                 raman="water" if mode in ("all","raman") else "off")
    gas=GasBands(root,scene)
    band_outputs=[w for w in outputs if gas.band(w)]
    # The elastic illumination and the already-excited water source have
    # different spectral weights. Build each source at its actual emission node.
    outgoing_nodes={}
    flux_view=(math.degrees(math.acos(2./3.)),0.)
    vzas={float(view[0]) for view in views}
    if toa:
        for w in outputs:
            if gas.treatment(w)=="native_unsupported":
                raise ValueError(f"Resolved 1 nm target gas profiles are unavailable at {w:g} nm for this atmosphere/column")
        for w in band_outputs:
            for vza in sorted(vzas | {flux_view[0]}):
                outgoing_nodes[w,vza]=list(gas.emission_nodes(w,vza))
    transport_waves=list(dict.fromkeys([*outputs, *(v for w in band_outputs for v in simpson_wavelengths(w)),
                                       *(v for group in outgoing_nodes.values() for _,v,_,_ in group)]))
    plan=make_plan(transport_waves,opts)
    existing_depths=[float(value_of(scene,key)) for key in ("--debug-water-max-depth","--debug-water-min-depth") if key in scene]
    if len(set(existing_depths))>1 or (depth is not None and existing_depths and depth!=existing_depths[0]):
        raise ValueError("Inconsistent physical bottom in --inelastic-depth and native depth controls")
    if depth is None:
        depth=existing_depths[0] if existing_depths else 30.
    if not math.isfinite(depth) or depth<=0:
        raise ValueError("Inelastic source depth must be positive and finite")
    layers=int(value_of(scene,"--debug-water-n-layers",360))
    if layers<1:
        raise ValueError("The source column requires at least one depth interval")
    z=np.linspace(0,depth,layers+1)
    worker=engine.with_name("ocrt_inelastic_rt"+engine.suffix)
    if not worker.is_file():
        raise FileNotFoundError(f"Native inelastic worker is missing: {worker}")
    solar=np.loadtxt(module/"data/solar/f0_tsis_1nm.txt",encoding="utf8")
    if (solar.ndim!=2 or solar.shape[1]!=2 or not np.isfinite(solar).all() or
            np.any(np.diff(solar[:,0])!=1) or np.any(solar[:,1]<=0)
            or solar[0,0]>min(plan.excitation_nm) or solar[-1,0]<max(transport_waves)):
        raise ValueError("Invalid or incomplete TSIS 1 nm irradiance table")
    F0=lambda w: float(np.interp(w,solar[:,0],solar[:,1]))
    base_env=dict(os.environ if env is None else env)
    base_env.setdefault("OMP_NUM_THREADS","1")
    if mode in ("raman", "all"):
        # Use the same water-particle azimuth grid for Raman excitation and emission.
        base_env.setdefault("OCRT_WATER_VALUE_NPHI", "9600")
    # Validate user options using the public parser before the helper requests its
    # internal low-order Fourier fields or enables its fixed quadrature.
    invoke(engine,root,[*scene,"--vza",views[0][0],"--raa",views[0][1],"--wavelength",outputs[0],
                        "--inelastic",mode,"--plan-only"],base_env,timeout)
    advanced_flags={"--n-mu-water","--water-m-max","--ocrt-mie-truncation"}
    if any(flag in scene for flag in advanced_flags) and base_env.get("OCRT_ADVANCED","0") in ("","0"):
        raise ValueError("Explicit advanced native water settings require OCRT_ADVANCED=1")
    nmu=value_of(scene,"--n-mu-water")
    if nmu is None and "--ocrt-mie-truncation" not in scene:
        # The same polar quadrature at every wavelength avoids wavelength-dependent grid switches.
        nmu="96"
        scene.extend(["--n-mu-water",nmu])
        base_env["OCRT_ADVANCED"]="1"
    base_env["OCRT_INELASTIC_DEPTH_M"]=format(depth,".17g")
    field_env=base_env
    required=plan.excitation_nm
    uses_raman=(np.any(plan.raman_weights!=0,axis=0) if plan.raman_weights is not None
                else np.zeros(len(required),dtype=bool))
    bridge=(FluorescenceBridge(plan,z,np.array([[.5,0.]])) if mode!="raman" else None)
    tensors=np.zeros((len(required),len(z),6)) if uses_raman.any() else None
    phi_modes=value_of(scene,"--water-m-max")
    if uses_raman.any() and phi_modes is not None and int(phi_modes)==1 and float(value_of(scene,"--sza"))!=0:
        raise ValueError("A directional Raman source requires at least two water Fourier harmonics")
    capture_view=["--vza",str(views[0][0]),"--raa",str(views[0][1])]
    max_residual=0.
    chl_energy_correction=np.zeros(len(z))

    with tempfile.TemporaryDirectory(prefix="ocrt_inelastic_") as folder:
        folder=Path(folder)
        excitation_groups=prepare_groups(gas,required,folder,excitation=True)
        emission_groups=prepare_groups(gas,band_outputs,folder)
        def toa_profiles(nodes,role,j,center):
            species="h2o" if gas.band(center)=="h2o" else "o2"
            group=[]
            for i,(segment,w,weight,profile) in enumerate(nodes):
                path=folder/f"{role}_{j}_{i}.txt"
                np.savetxt(path,profile,fmt="%.17g")
                group.append((segment,w,weight,("--band-gas-profile",species,path)))
            if not group or any(not math.isfinite(wt) or wt<=0 for _,_,wt,_ in group):
                raise ValueError(f"Invalid {role} gas quadrature at {center:g} nm")
            return group
        outgoing_groups={}
        toa_solar_groups={}
        for j,((center,vza),nodes) in enumerate(outgoing_nodes.items()):
            group=toa_profiles(nodes,"outgoing",j,center)
            if not math.isclose(math.fsum(item[2] for item in group),1.,rel_tol=1e-10):
                raise ValueError(f"Invalid geometric emission weights at {center:g} nm, VZA {vza:g}")
            outgoing_groups[center,vza]=group
            if vza in vzas:
                toa_solar_groups[center,vza]=toa_profiles(gas.toa_solar_nodes(center,vza),"toa_solar",j,center)
        outgoing_nodes.clear()
        for message in gas.diagnostics:
            print(f"[OCRT] {message}",file=sys.stderr,flush=True)
        def capture(j):
            w=required[j]
            path=folder/f"field_{j}.bin"
            local_scene=scene.copy()
            # Only m=0 contributes to E0; the Cartesian dipole tensor also uses m=1,2.
            # Requesting only the needed harmonics avoids writing discarded Fourier fields.
            if phi_modes is not None:
                pop_option(local_scene,"--water-m-max")
            capture_env=dict(field_env,OCRT_ADVANCED="1")
            local_scene+=["--water-m-max", "2" if uses_raman[j] else "1"]
            def at_wave(wave,flux,profile_args):
                try:
                    invoke(worker,root,[*local_scene,*capture_view,"--wavelength",wave,*profile_args,
                           "--review-excitation-out",path,"--review-excitation-f0",flux],capture_env,timeout)
                    field=load_native(path)
                except (OSError,ValueError,RuntimeError) as exc:
                    raise RuntimeError(f"Excitation at {wave:g} nm: {exc}") from exc
                finally:
                    path.unlink(missing_ok=True)
                if (field["wavelength_nm"]!=wave or field["F0_W_m2_nm"]!=flux or
                        not 0<=field["water_max_residual"]<=1.005e-7):
                    raise ValueError(f"Unconverged or mismatched excitation at {wave:g} nm")
                native_depth=field["depth_m"]
                if not np.isclose(native_depth[-1],depth,rtol=2e-9,atol=1e-10):
                    raise ValueError(f"Excitation at {wave:g} nm reaches {native_depth[-1]:g} m, requested {depth:g} m")
                # Snap only the roundoff difference in tau/ext at the prescribed black bottom.
                native_depth[-1]=depth
                def sample(arr):
                    return np.column_stack([np.interp(z,native_depth,col) for col in arr.T])
                def absorption(key):
                    a=field[key]
                    return a if np.ndim(a)==0 else np.interp(z,native_depth,a)
                e0=sample(field["E0_W_m2_nm"])
                tensor=sample(raman_tensor(field)) if uses_raman[j] else None
                return e0,tensor,absorption("a_chl_m1"),absorption("a_cdom_m1"),field["water_max_residual"]
            if w in excitation_groups:
                return (j,*excitation_moments(w,excitation_groups[w],at_wave,plan.chl_interval[j]>0))
            return (j,*at_wave(w,F0(w),()),None)

        # Fail early on input/worker errors before submitting the whole excitation range.
        def store(result):
            nonlocal max_residual
            j,e0,tensor,aph,adom,residual,energy_correction=result
            if bridge is not None and bridge.required[j]:
                bridge.add(j,e0,aph,adom)
                if energy_correction is not None:
                    chl_energy_correction[:]+=plan.chl_interval[j]*energy_correction
            if tensor is not None:
                tensors[j]=tensor
            max_residual=max(max_residual,residual)

        print(f"[OCRT] {mode}: {len(required)} unique 1 nm excitation bands, {len(outputs)} output(s), "
              f"source column 0–{depth:g} m.",file=sys.stderr,flush=True)
        if excitation_groups or emission_groups:
            print(f"[OCRT] 1 nm gas integration: {len(excitation_groups)} excitation and "
                  f"{len(emission_groups)} output band(s).",file=sys.stderr,flush=True)
        store(capture(0))
        with ThreadPoolExecutor(workers) as pool:
            remaining=iter(range(1,len(required)))
            while group:=list(islice(remaining,2*workers)):
                for result in pool.map(capture,group):
                    store(result)
        after_fields=time.perf_counter()
        isotropic=None
        if bridge is not None:
            fluorescence=bridge.finish()
            if opts.chl!="off" and excitation_groups:
                budget=fluorescence.diagnostics["chl_budget"]
                budget["absorbed_energy_W_m3"]+=chl_energy_correction
                if np.any(budget["emitted_energy_W_m3"]>budget["absorbed_energy_W_m3"]*(1.+1e-10)):
                    raise ValueError("Chl emitted energy exceeds band-integrated absorption")
            isotropic=.5*(fluorescence.chl+fluorescence.cdom)[:,:,0,0].T
        tables={}
        for i,w in enumerate(transport_waves):
            total=np.zeros((len(z),6))
            if tensors is not None:
                active=np.flatnonzero(plan.raman_weights[i])
                if len(active):
                    total=np.tensordot(plan.raman_weights[i,active],tensors[active],axes=1)
            if isotropic is not None:
                total[:,:3]+=isotropic[i,:,None]
            path=folder/f"source_{i}.dat"
            np.savetxt(path,np.column_stack((z,total)),fmt="%.17g",comments="",
                       header=f"OCRT_VOLUME_1 {w:.17g} {len(z)} 0")
            tables[w]=path
        after_sources=time.perf_counter()
        def parse(stdout,marker,w,view):
            lines=[s for s in stdout.decode("utf8",errors="replace").splitlines() if s.startswith(marker+" ")]
            if len(lines)!=1:
                raise ValueError(f"Expected one {marker} observation at {w:g} nm, {view}")
            result={k:float(v) for k,v in (s.split("=",1) for s in lines[0].split()[1:])}
            if not np.isfinite(list(result.values())).all() or result["wavelength_nm"]!=w:
                raise ValueError(f"Invalid {marker} observation at {w:g} nm, {view}")
            return result
        def volume(w,view,profile=(),*,couple=False):
            stdout=invoke(worker,root,[*scene,"--vza",view[0],"--raa",view[1],
                          "--wavelength",w,*profile,"--review-emission-f0",F0(w),"--review-volume-source",tables[w],
                          *(["--volume-toa"] if couple else [])],
                          base_env,timeout)
            r=parse(stdout,"OCRT_VOLUME_RESULT",w,view)
            if (r["converged"]!=1 or r["Ed_air"]<=0 or r["f0"]!=F0(w)
                    or not np.isclose(r["z_max_m"],depth,rtol=2e-9,atol=1e-10)):
                raise ValueError(f"Invalid emission result at {w:g} nm, {view}")
            for k in "IQU":
                if (not np.isclose(r["delta_rrs_"+k],r["Lu_air_"+k]/r["Ed_air"],rtol=5e-13,atol=1e-30)
                        or not np.isclose(r["total_rrs_"+k],r["elastic_rrs_"+k]+r["delta_rrs_"+k],rtol=5e-13,atol=1e-30)):
                    raise ArithmeticError(f"Inconsistent {k} reflectance at {w:g} nm")
                if couple and not math.isclose(r["Ltoa_total_"+k],r["Ltoa_elastic_"+k]+r["Ltoa_inelastic_"+k],
                                               rel_tol=5e-13,abs_tol=1e-28):
                    raise ArithmeticError(f"Inconsistent TOA {k} radiance at {w:g} nm, {view}")
            return r
        # Adjacent 1 nm response windows share an endpoint. Keep this cache
        # bounded even for a streaming, multi-view angular LUT.
        cached_volume=lru_cache(maxsize=512)(volume)
        flux_locks={w:Lock() for w in band_outputs} if toa else {}
        reference_requested=flux_view in {tuple(map(float,v)) for v in views}
        @lru_cache(maxsize=None)
        def band_flux(center):
            # Ed is hemispheric. Use one observer-independent gas quadrature,
            # matched at the mean cosine of the planar flux integral, 2/3.
            weighted=[]
            reference_rows={}
            iterations=residual=0.
            def solve_flux_node(node):
                _,nm,width,profile=node
                return width,profile,volume(nm,flux_view,profile,couple=True)
            for width,profile,row in node_map(solve_flux_node,outgoing_groups[center,flux_view[0]]):
                weighted.append(width*row["Ed_return_air"])
                iterations=max(iterations,row["coupling_iterations"])
                residual=max(residual,row["coupling_residual"])
                if reference_requested:
                    reference_rows[profile]=row
            return math.fsum(weighted),iterations,residual,reference_rows
        def elastic(w,view,profile,*,toa_band=False):
            stdout=invoke(worker,root,[*scene,"--vza",view[0],"--raa",view[1],"--wavelength",w,
                                       *profile,"--band-toa-elastic" if toa_band else "--band-elastic"],base_env,timeout)
            return parse(stdout,"OCRT_BAND_ELASTIC",w,view)
        def observe(task):
            i,view=task
            w=outputs[i]
            if w in emission_groups:
                flux=None
                if toa:
                    # Multiple RAA/VZA tasks in this band can arrive together.
                    with flux_locks[w]:
                        flux=band_flux(w)
                def coupled_source(nm,v,p):
                    if v==flux_view:
                        return flux[3][p]
                    return volume(nm,v,p,couple=True)
                r=band_observation(w,tuple(view),emission_groups[w],cached_volume,elastic,
                                   toa_groups=outgoing_groups.get((w,float(view[0]))),
                                   toa_solar_groups=toa_solar_groups.get((w,float(view[0]))),
                                   coupled_volume=coupled_source,toa_elastic=lambda nm,v,p: elastic(nm,v,p,toa_band=True),
                                   flux=flux[:3] if flux else None,node_map=node_map)
            else:
                r=volume(w,view,couple=toa)
            if toa:
                r["Ed_coupled_air"]=r["Ed_air"]+r["Ed_return_air"]
                if not math.isfinite(r["Ed_coupled_air"]) or r["Ed_coupled_air"]<=0:
                    raise ValueError(f"Invalid coupled surface irradiance at {w:g} nm, {view}")
                for k in "IQU":
                    lw_elastic=r["elastic_rrs_"+k]*r["Ed_air"]
                    r["coupled_rrs_"+k]=(lw_elastic+r["Lu_coupled_air_"+k])/r["Ed_coupled_air"]
            band = ("O2_B" if 684<=w<=698 else "O2_A" if 748<=w<=781 else
                    "H2O" if 927<=w<=958 else "unflagged")
            return dict(sza_deg=float(value_of(scene,"--sza")),vza_deg=float(view[0]),raa_deg=float(view[1]),mode=mode,
                        Ed_over_F0=r["Ed_air"]/r["f0"],gas_band_sensitivity=band,**r,
                        gas_band_treatment=gas.treatment(w))
        rows=[]
        with ThreadPoolExecutor(workers) as pool:
            # For a single gas-band observation, submit the independent native
            # sub-band solves instead. Both routes use exactly one worker pool.
            single_band=toa and len(outputs)==len(views)==1 and outputs[0] in emission_groups
            node_map=pool.map if single_band else map
            observation_map=map if single_band else pool.map
            pending=((i,view) for i in range(len(outputs)) for view in views)
            # Bound submitted work and RAM without serializing sparse-angle spectral runs.
            while tasks:=list(islice(pending,2*workers)):
                for result in observation_map(observe,tasks):
                    if consume is None:
                        rows.append(result)
                    else:
                        consume(result)
    end=time.perf_counter()
    diagnostics=dict(mode=mode,excitation_nm=required.tolist(),output_nm=outputs,workers=workers,
                     n_observations=len(outputs)*len(views),source_depth_m=depth,depth_intervals=layers,chl_model=opts.chl,
                     polar_nodes_per_hemisphere=int(nmu) if nmu is not None else "native truncated water default",
                     constant_yield=constant_yield,water_absorption="absorption_includes_raman_loss",
                     reference="elastic water column with the same black bottom as excitation and emission",
                     spectral_sampling=("O2 A/B and H2O: rectangular 1 nm at supported band centers, using "
                                        "separate solar-weighted elastic radiance and irradiance integrals and "
                                        "0.25 nm Simpson integration of generated radiance. Other outputs use "
                                        "the native wavelength. Geometry and tau_max refer to band centers."),
                     band_integrated_outputs_nm=list(emission_groups),
                     band_integrated_excitation_nm=list(excitation_groups),
                     gas_band_diagnostics=list(gas.diagnostics),
                     max_excitation_residual=max_residual,excitation_seconds=after_fields-start,
                     source_seconds=after_sources-after_fields,emission_seconds=end-after_sources,elapsed_seconds=end-start)
    if toa:
        diagnostics.update(inelastic_toa=True,
                           toa_radiance_units="W m-2 nm-1 sr-1", surface_irradiance_units="W m-2 nm-1",
                           toa_spectral_sampling="Separate solar-weighted elastic and wavelength-weighted emission solves in resolved 1 nm gas bands.",
                           gas_band_return_flux_reference_mu=2./3.,gas_band_return_flux_reference_raa_deg=0.,
                           toa_resolved_bands_nm=list(emission_groups))
    return rows,diagnostics


def save_csv(path, rows):
    """Commit completed results atomically. All intermediate files stay in the same filesystem."""
    path=Path(path)
    with tempfile.NamedTemporaryFile("w",encoding="utf8",newline="",dir=path.parent,
                                     prefix=".ocrt_",suffix=".tmp",delete=False) as file:
        tmp=Path(file.name)
        try:
            out=csv.DictWriter(file,fieldnames=list(rows[0]))
            out.writeheader()
            out.writerows(rows)
        except BaseException:
            file.close()
            tmp.unlink(missing_ok=True)
            raise
    try:
        os.replace(tmp,path)
    finally:
        tmp.unlink(missing_ok=True)


def main():
    if "--" not in sys.argv[1:]:
        raise ValueError("Separate native scene options with '--'")
    i=sys.argv.index("--")
    parser=argparse.ArgumentParser(description=__doc__,allow_abbrev=False)
    parser.add_argument("--root",type=Path,required=True)
    parser.add_argument("--engine",type=Path,required=True)
    parser.add_argument("--wavelengths",nargs="+",type=float)
    parser.add_argument("--csv",type=Path)
    parser.add_argument("--workers",type=int,default=int(os.environ.get("OCRT_INELASTIC_WORKERS","1")))
    parser.add_argument("--timeout",type=float,default=3600)
    args=parser.parse_args(sys.argv[1:i])
    scene=sys.argv[i+1:]
    mode=pop_option(scene,"--inelastic")
    toa="--inelastic-toa" in scene
    if toa:
        scene.remove("--inelastic-toa")
    native_wave=pop_option(scene,"--wavelength")
    if bool(args.wavelengths)==bool(native_wave):
        raise ValueError("Provide exactly one of native --wavelength and driver --wavelengths")
    vza,raa=pop_option(scene,"--vza"),pop_option(scene,"--raa")
    if vza is None or raa is None:
        raise ValueError("For one scene provide --vza and --raa; use run_hyperspectral.py for an angular grid")
    constant_yield=pop_option(scene,"--chl-yield")
    depth=pop_option(scene,"--inelastic-depth")
    native_out=pop_option(scene,"--output")
    # Native resource defaults are rooted at OCRT_C; user-named paths are relative
    # to the working directory from which the public C launcher was invoked.
    if "--mie" in scene:
        at=scene.index("--mie")+1
        if at>=len(scene):
            raise ValueError("--mie requires an aerosol input file")
        scene[at]=str(Path(scene[at]).resolve())
    if native_out and args.csv:
        raise ValueError("Supply only one output CSV path")
    csv_path=Path(native_out) if native_out else args.csv
    rows,stats=compute(args.root,args.engine,scene,mode,args.wavelengths or [native_wave],[(float(vza),float(raa))],
                       workers=args.workers,timeout=args.timeout,
                       constant_yield=None if constant_yield is None else float(constant_yield),
                       depth=None if depth is None else float(depth),toa=toa)
    if csv_path:
        save_csv(csv_path,rows)
    if len(rows)==1:
        print(json.dumps({**rows[0],"diagnostics":stats},allow_nan=False))
    else:
        print(json.dumps({"results":rows,"diagnostics":stats},allow_nan=False))


if __name__=="__main__":
    try:
        main()
    except (ImportError,OSError,ValueError,RuntimeError,ArithmeticError,subprocess.TimeoutExpired) as exc:
        print(f"error: {exc}",file=sys.stderr)
        raise SystemExit(2)
