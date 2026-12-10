"""Build the standard FD Rayleigh worker alongside the public OCRT executables."""
import argparse
import importlib.util
import os
from pathlib import Path
import platform
import shutil
import subprocess
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent


def mingw_header_flags(cc, extra_flags):
    """Recover relocatable MinGW's own headers when its relative search paths fail."""
    if os.name != "nt":
        return []
    compiler = Path(shutil.which(cc) or cc).resolve(strict=True)
    env = dict(os.environ, PATH=str(compiler.parent) + os.pathsep + os.environ["PATH"])
    def preprocess(flags):
        return subprocess.run([str(compiler), *flags, "-fopenmp", "-x", "c", "-E", "-"],
                              input=b"#include <stdio.h>\n#include <math.h>\n#include <omp.h>\n",
                              env=env, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL).returncode
    if preprocess(extra_flags) == 0:
        return []
    def query(option):
        return subprocess.check_output([str(compiler), option], env=env, text=True).strip()
    triple = query("-dumpmachine")
    if "mingw" not in triple:
        return []
    builtins = Path(query("-print-file-name=include")).resolve()
    runtime = compiler.parent.parent / triple / "include"
    if builtins.is_dir() and runtime.is_dir():
        flags = ["-isystem", str(builtins), "-isystem", str(runtime)]
        if preprocess([*extra_flags, *flags]) == 0:
            print("Using the selected MinGW compiler's relocated system headers.", flush=True)
            return flags
    return []


def build(core, output, cc, jobs, arch, extra_flags=()):
    if jobs < 1:
        raise ValueError("jobs must be positive")
    core = core.resolve()
    helper = core / "tools/inelastic_worker/build_worker.py"
    spec = importlib.util.spec_from_file_location("ocrt_band_worker_builder", helper)
    shared_builder = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(shared_builder)
    with TemporaryDirectory() as tmp:
        overlay = Path(tmp)
        for unit in ("main.c", "rt_solver.c", "rt_ipss.c"):
            shutil.copyfile(core / "src" / unit, overlay / unit)
        subprocess.run(["git", "apply", "--no-index", "--ignore-space-change",
                        "--whitespace=nowarn", str(HERE / "standard.patch")],
                       cwd=overlay, check=True)
        for unit in ("fd_standard.c", "fd_standard.h", "fd_sos.inc"):
            shutil.copyfile(HERE / unit, overlay / unit)
        flags = [*extra_flags, *mingw_header_flags(cc, extra_flags)]
        shared_builder.build(core, output.resolve(), cc, flags, jobs, arch, overlay)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--core", type=Path, default=HERE.parents[1])
    cli.add_argument("--output", type=Path)
    cli.add_argument("--cc", default=os.environ.get("CC", "gcc"))
    cli.add_argument("--jobs", type=int, default=4)
    cli.add_argument("--cc-flag", action="append", default=[])
    cli.add_argument("--arch", default="x86-64-v3" if platform.machine().lower() in
                     ("x86_64", "amd64") else "native")
    args = cli.parse_args()
    output = args.output or args.core / "build" / ("ocrt_rayleigh_fd.exe" if os.name == "nt" else "ocrt_rayleigh_fd")
    build(args.core, output, args.cc, args.jobs, args.arch, args.cc_flag)
