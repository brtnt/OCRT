"""Build the native helpers for the 400-layer IPSSM(4) Rayleigh LUT."""
import argparse
import importlib.util
import os
from pathlib import Path
import platform
import shutil
import subprocess
from tempfile import TemporaryDirectory


HERE = Path(__file__).resolve().parent
SOURCE = HERE / "source"


def load_builder(path):
    spec = importlib.util.spec_from_file_location(path.parent.name + "_builder", path)
    builder = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(builder)
    return builder


def cpp_headers(compiler, env):
    """Look up the selected MinGW toolchain's headers if it has been relocated."""
    if os.name != "nt":
        return []
    def test(flags):
        check = subprocess.run([str(compiler), *flags, "-x", "c++", "-E", "-"],
                               input=b"#include <vector>\n#include <cmath>\n#include <omp.h>\n",
                               env=env, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        return check.returncode == 0
    if test([]):
        return []
    def query(flag):
        return subprocess.check_output([str(compiler), flag], env=env, text=True).strip()
    target = query("-dumpmachine")
    prefix = compiler.parent.parent
    cpp = prefix / "include/c++" / query("-dumpfullversion")
    dirs = [cpp, cpp / target, cpp / "backward", Path(query("-print-file-name=include")), prefix / target / "include"]
    flags = [arg for path in dirs for arg in ("-isystem", str(path))]
    if not all(path.is_dir() for path in dirs) or not test(flags):
        raise RuntimeError(f"Cannot preprocess <vector>, <cmath> and <omp.h> with {compiler}")
    return flags


def build(core, destination, cc, cxx, jobs, arch):
    if jobs < 1:
        raise ValueError("--jobs must be positive")
    cc = Path(shutil.which(cc) or cc).resolve(strict=True)
    cxx = Path(shutil.which(cxx) or cxx).resolve(strict=True)
    env = dict(os.environ, PATH=os.pathsep.join((str(cc.parent), str(cxx.parent), os.environ["PATH"])))
    fd = core / "tools/rayleigh_fd"
    fd_builder = load_builder(fd / "build_worker.py")
    worker_builder = load_builder(core / "tools/inelastic_worker/build_worker.py")
    cflags = fd_builder.mingw_header_flags(str(cc), [])
    cxxflags = cpp_headers(cxx, env)
    suffix = ".dll" if os.name == "nt" else ".so"
    exe = "sheet_batched.exe" if os.name == "nt" else "sheet_batched"
    libflags = ["-shared", "-static"] if os.name == "nt" else ["-shared", "-fPIC"]
    # The Windows sphere reference libraries use the v2 ISA, the full-plane
    # executable the v3 ISA. Neither build enables approximate math for geometry.
    sphere_arch = "x86-64-v2" if arch == "x86-64-v3" else arch
    destination.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=destination) as tmp:
        work = Path(tmp)
        overlay = work / "src"
        overlay.mkdir()
        for unit in ("main.c", "rt_solver.c", "rt_ipss.c"):
            shutil.copyfile(core / "src" / unit, overlay / unit)
        for unit in ("fd_standard.c", "fd_standard.h", "fd_sos.inc"):
            shutil.copyfile(fd / unit, overlay / unit)
        for patch in (fd / "standard.patch", SOURCE / "high.patch"):
            subprocess.run(["git", "apply", "--no-index", "--ignore-space-change", "--whitespace=nowarn", str(patch)],
                           cwd=overlay, check=True)
        worker_builder.build(core, work / exe, str(cc), cflags, jobs, arch, overlay)
        subprocess.run([str(cc), "-O2", "-std=c11", *cflags, *libflags, str(core/"src/rt_rayleigh.c"),
                        str(core/"src/rt_molecular_profile.c"), "-o", str(work/("rayleigh"+suffix)), "-lm"],
                       env=env, check=True)
        targets = (("moment_sos", "lut_generation_pilot/moment_sos.cpp", ["-fopenmp"]),
                   ("quad_sheet", "solar_reflection_review/quadrature.cpp", []),
                   ("single_wind_surface", "solar_reflection_review/quadrature.cpp", ["-DFD_SINGLE_WIND"]))
        for name, unit, extra in targets:
            subprocess.run([str(cxx), "-std=c++17", "-O3", "-march="+sphere_arch, *cxxflags, *libflags, *extra,
                            str(SOURCE/unit), "-o", str(work/(name+suffix))], env=env, check=True)
        for name in [exe, "rayleigh"+suffix, *(name+suffix for name, _, _ in targets)]:
            os.replace(work/name, destination/name)
            print("Built", destination/name, flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--core", type=Path, default=HERE.parents[1] / "OCRT_C")
    parser.add_argument("--output-dir", type=Path, help="Default: code/OCRT_C/build/high_fd")
    parser.add_argument("--cc", default=os.environ.get("CC", "gcc"))
    parser.add_argument("--cxx", default=os.environ.get("CXX", "g++"))
    parser.add_argument("--jobs", type=int, default=4)
    parser.add_argument("--arch", default="x86-64-v3" if platform.machine().lower() in ("amd64","x86_64") else "native")
    args = parser.parse_args()
    core = args.core.resolve(strict=True)
    build(core, (args.output_dir or core / "build/high_fd").resolve(), args.cc, args.cxx, args.jobs, args.arch)
