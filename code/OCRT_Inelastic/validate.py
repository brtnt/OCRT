"""Reproduce standalone analytic tests, dense spectral convergence and optional CUDA parity."""
import argparse
import hashlib
import io
import json
from pathlib import Path
import platform
import unittest

import numpy as np
from scipy.integrate import quad
from example import example
from ocrt_inelastic import Options, make_plan, kernels as k

ROOT = Path(__file__).resolve().parent


def compare(trial, reference):
    report = {}
    for tag in ("chl","cdom","raman"):
        a, b = getattr(trial,tag), getattr(reference,tag)
        if not (np.isfinite(a).all() and np.isfinite(b).all()):
            raise ArithmeticError(f"Nonfinite {tag}")
        scale = float(np.max(b[...,0]))
        diff = a-b
        metrics = {}
        for i, name in enumerate("IQU"):
            ref, err = b[...,i], diff[...,i]
            tol = 1e-6*scale
            bright = np.abs(ref) > tol
            metrics[name] = dict(max_abs=float(abs(err).max()), bias=float(err.mean()),
                                 max_over_component_I=float(abs(err).max()/scale),
                                 mean_abs_percent=float(100*np.mean(abs(err[bright]/ref[bright]))) if bright.any() else None,
                                 included=int(bright.sum()), excluded=int(bright.size-bright.sum()))
        report[tag] = dict(peak_reference_I=scale, percentage_mask_min_abs=1e-6*scale, stokes=metrics)
    return report


def validate(with_cuda):
    log = io.StringIO()
    suite = unittest.defaultTestLoader.discover(str(ROOT/"tests"),pattern="test_*.py")
    result = unittest.TextTestRunner(stream=log,verbosity=2).run(suite)
    if not result.wasSuccessful():
        raise RuntimeError(log.getvalue())
    outputs = np.arange(330.,1101.)
    cpu = example(output_nm=outputs)
    excitation=cpu.diagnostics["excitation_nm"]
    elastic=cpu.diagnostics["elastic_solve_nm"]
    fine = example(output_nm=outputs,step_nm=.25)
    coarse = compare(cpu,fine)
    for tag in coarse:
        peak = coarse[tag]["peak_reference_I"]
        a,b = getattr(cpu,tag),getattr(fine,tag)
        if np.max(abs(a-b))/peak > 1e-3:
            raise AssertionError(f"1 nm spectral source refinement failed: {tag}")
    low,high=k.SHIFT_LIMITS
    p=make_plan([330.,350.,370.,380.,443.,685.,1100.],Options(raman="water"))
    # Independent spectral variable and direction-integrated P11 verification.
    delta_errors=[]
    for i,em in enumerate(p.output_nm):
        def ref(t):
            ex=1/(1/em+t/1e7)
            return k.shift_density(t)*k.raman_removal(ex)*(ex/em)**3*(1+.001*ex)
        target=quad(ref,low,high,epsabs=1e-15)[0]
        val=p.raman_weights[i]@(1+.001*p.excitation_nm)
        delta_errors.append(abs(val-target)/target)
    metrics=dict(status="pass", scope="standalone underwater single-event volume source; synthetic elastic incident field",
                 output_units=cpu.units, output_wavelengths=771, output_nm=[330,1100],
                 spectral_plan=dict(excitation_limits_nm=excitation[[0,-1]].tolist(),
                                    unique_excitation_count=int(excitation.size),
                                    elastic_limits_nm=elastic[[0,-1]].tolist(),
                                    unique_elastic_count=int(elastic.size),
                                    extra_UV_samples=int(np.count_nonzero(elastic<330.)),
                                    UV_excitation_supplied="synthetic absolute field"),
                 depths_m=cpu.depth_m.tolist(), outgoing_mu_phi_rad=cpu.outgoing.tolist(),
                 unit_tests_passed=result.testsRun, reference_fixture_rows={"CDOM":40,"Morrison":8},
                 platform=platform.platform(), numpy=np.__version__, python=platform.python_version(),
                 quadrature=dict(shift_cm_inverse=[low,high], seven_sigma_tail_mass=p.shift_cutoff_mass,
                    raman_phase_4pi_relative_error=abs(quad(lambda x:k.phase(x)[0,0],-1,1)[0]/2.-1.),
                    raman_lambda_vs_shift_max_relative_error=max(delta_errors)),
                 convergence_1nm_vs_025nm=coarse, raman_boundary_examples=list(p.raman_coverage),
                 input_absorption_convention="synthetic true_absorption_excludes_raman",
                 thresholds=dict(refinement_max_per_component_peak_I=1e-3,
                                 cuda_abs_per_component_peak_I=1e-10,cuda_relative=1e-6),
                 cuda=None)
    if with_cuda:
        import cupy
        gpu=example("cuda",output_nm=outputs)
        diff=compare(gpu,cpu)
        for tag in diff:
            a,b=getattr(gpu,tag),getattr(cpu,tag)
            if not np.all(abs(a-b)<=1e-10*diff[tag]["peak_reference_I"]+1e-6*abs(b)):
                raise AssertionError(f"CUDA parity failed: {tag}")
        props=cupy.cuda.runtime.getDeviceProperties(cupy.cuda.Device().id)
        device=props["name"]
        metrics["cuda"]=dict(device=device.decode() if isinstance(device,bytes) else str(device),
                             cupy=cupy.__version__,comparison=diff)
    metrics["reference_sha256"]={f.name:hashlib.sha256(f.read_bytes()).hexdigest()
                                 for f in sorted((ROOT/"tests/fixtures").iterdir()) if f.is_file()}
    native_names=["ocrt_inelastic.c","ocrt_inelastic.h"]
    metrics["native_sha256"]={name:hashlib.sha256((ROOT/"native"/name).read_bytes()).hexdigest()
                              for name in native_names}
    metrics["binding_and_library_sha256"]={
        f.relative_to(ROOT).as_posix():hashlib.sha256(f.read_bytes()).hexdigest()
        for f in sorted([*(ROOT/"ocrt_inelastic").glob("*.py"), *(ROOT/"lib").glob("*")]) if f.is_file()}
    return metrics


if __name__ == "__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cuda",action="store_true",help="Require full-output FP64 CPU/CUDA agreement")
    parser.add_argument("--output",type=Path,help="Optional path for the machine-readable report")
    args=parser.parse_args()
    metrics=validate(args.cuda)
    payload=json.dumps(metrics,indent=2,allow_nan=False)+"\n"
    if args.output:
        args.output.write_text(payload,encoding="utf-8")
    print(f"PASS: {metrics['unit_tests_passed']} test groups, {metrics['output_wavelengths']} emission bins, "
          f"1 vs 0.25 nm excitation; CUDA {'checked' if args.cuda else 'not requested'}.")

