"""Build native OCRT workers with the CPU or double-precision CUDA SOS operator."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import ctypes
from ctypes.util import find_library
import importlib.util
import os
from pathlib import Path
import platform
import re
import shutil
import subprocess
import sys
import sysconfig
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent


def compile_ptx(source, nvrtc, compute):
    """Compile once when building. The resulting binaries only depend on the GPU driver."""
    if not re.fullmatch(r"[0-9]{2,3}", str(compute)):
        raise ValueError("compute must be a numeric CUDA compute capability (for example 75)")
    if nvrtc is None:
        lib = Path(sysconfig.get_path("purelib")) / "nvidia"
        cuda = Path(os.environ.get("CUDA_PATH", "/usr/local/cuda"))
        if os.name == "nt":
            candidates = [*lib.glob("*/bin/nvrtc64_*.dll"), *lib.glob("*/bin/x64/nvrtc64_*.dll"),
                          *cuda.glob("bin/nvrtc64_*.dll"), *cuda.glob("bin/x64/nvrtc64_*.dll")]
        else:
            candidates = [*lib.glob("*/lib/libnvrtc.so*"), *cuda.glob("lib64/libnvrtc.so*"),
                          *cuda.glob("targets/*/lib/libnvrtc.so*")]
        nvrtc = next((path for path in sorted(candidates) if ".alt." not in path.name),
                     find_library("nvrtc"))
    if not nvrtc:
        raise RuntimeError("CUDA NVRTC was not found. Supply its library path with --nvrtc.")
    path = Path(nvrtc)
    dll_dir = os.add_dll_directory(str(path.resolve().parent)) if os.name == "nt" and path.is_file() else None
    try:
        # Some NVRTC releases use LoadLibrary directly for their builtins even when
        # their own DLL was loaded by an absolute path. Keep that sibling loaded.
        builtins = [ctypes.WinDLL(str(p.resolve())) for p in path.parent.glob("nvrtc-builtins*.dll")
                    if ".alt." not in p.name] if dll_dir else []
        api = ctypes.CDLL(str(nvrtc))
        program = ctypes.c_void_p()
        def check(rc):
            if rc:
                raise RuntimeError(f"NVRTC error {rc}")
        check(api.nvrtcCreateProgram(ctypes.byref(program), source.encode(), b"sos.cu", 0, None, None))
        try:
            options = [f"--gpu-architecture=compute_{compute}".encode(), b"--std=c++11", b"--fmad=true"]
            rc = api.nvrtcCompileProgram(program, len(options), (ctypes.c_char_p * len(options))(*options))
            size = ctypes.c_size_t()
            if rc:
                check(api.nvrtcGetProgramLogSize(program, ctypes.byref(size)))
                log = ctypes.create_string_buffer(size.value)
                check(api.nvrtcGetProgramLog(program, log))
                raise RuntimeError(log.value.decode(errors="replace"))
            check(api.nvrtcGetPTXSize(program, ctypes.byref(size)))
            buffer = ctypes.create_string_buffer(size.value)
            check(api.nvrtcGetPTX(program, buffer))
            return buffer.value
        finally:
            api.nvrtcDestroyProgram(ctypes.byref(program))
    finally:
        if dll_dir:
            dll_dir.close()


def one(text, old, new):
    if text.count(old) != 1:
        raise ValueError(f"Unsupported core source layout near {old[:90]!r}; check the GPU overlay.")
    return text.replace(old, new)


def kernel_source(operator):
    """Reuse the native order, signs, and products for all six vector-operator outputs."""
    channels = re.findall(r"\bK_[A-Z_]+\b", operator.split("enum {", 1)[1].split("};", 1)[0])
    if channels[-1] != "K_COMPONENT_COUNT" or len(channels) != 19:
        raise ValueError("Unexpected SOS phase packing")
    loads = re.findall(r"const double ([pr]\d+) = COEF\((particle|molecular), (K_[A-Z_]+)\);", operator)
    if len(loads) != 36:
        raise ValueError("Unexpected SOS phase coefficients")
    coeff = [f"const double {name}={block}[{channels.index(channel)}*width+incoming];"
             for name, block, channel in loads]
    mixing = operator[operator.index("const double ii_same = p0"):operator.index("const double i_up = I_up")]
    contract = operator[operator.index("I_out_up[level] +="):].split("\n            }", 1)[0]
    if contract.count("+=") != 6 or mixing.count("const double") != 18:
        raise ValueError("Unsupported SOS contraction")
    template = (HERE / "sos.cu.in").read_text()
    return one(one(template, "@VECTOR_COEFFICIENTS@", "\n".join(coeff) + "\n" + mixing),
               "@VECTOR_CONTRACTION@", contract.replace("[level]", ""))


def prepare_gpu_sources(core, src, nvrtc=None, compute="75"):
    """Apply the native backend only to an existing private source overlay."""
    core, src = Path(core).resolve(), Path(src).resolve()
    if src == core / "src":
        raise ValueError("The GPU build requires a separate source directory")
    operator_path = src / "rt_sos_operator.c"
    operator = operator_path.read_text(encoding="utf-8")
    ptx = compile_ptx(kernel_source(operator), nvrtc, compute)
    # PTX is ASCII; writing C literals avoids any runtime lookup relative to the current directory.
    ptx_text = ptx.decode("ascii").replace("\\", "\\\\").replace('"', '\\"')
    literal = "\n".join(f'"{line}\\n"' for line in ptx_text.splitlines())
    (src / "sos_ptx.h").write_text("static const char ocrt_sos_ptx[] =\n" + literal + ";\n", encoding="ascii")
    for name in ("gpu_driver.c", "gpu_driver.h", "sos_dispatch.inc"):
        shutil.copy2(HERE / name, src / name)
    operator = one(operator, '#include "rt_sos_operator.h"',
                   '#include "rt_sos_operator.h"\n#include "gpu_driver.h"')
    operator = one(operator, "    ws->sos_kernel_pack_m = m;",
                   "    ocrt_gpu_invalidate_pack();\n    ws->sos_kernel_pack_m = m;")
    operator = one(operator, "int rt_sos_operator_apply_vector(",
                   '#include "sos_dispatch.inc"\n\nint rt_sos_operator_apply_vector(')
    operator = one(operator, "    if (finite_status != 0) return finite_status;",
                   "    if (finite_status != 0) return finite_status;\n"
                   "    return gpu_vector_dispatch(atm,m,ws,I_previous,Q_previous,U_previous,J_I,J_Q,J_U);")
    start, scalar = operator.split("int rt_sos_operator_apply_scalar(", 1)
    scalar = one(scalar, "    const int n_mu = atm->n_mu;", "    return gpu_scalar_dispatch(atm,m,ws,I_previous,J_I);\n"
                 "    const int n_mu = atm->n_mu;")
    operator_path.write_text(start + "int rt_sos_operator_apply_scalar(" + scalar, encoding="utf-8")
    dispatch = src / "rt_inelastic_exec.c"
    text = dispatch.read_text(encoding="utf-8")
    win = """    const wchar_t *explicit_root = _wgetenv(L"OCRT_CORE_ROOT");
    if (explicit_root && *explicit_root) {
        if (wcslen(explicit_root) >= 32768) return 2;
        wcscpy(root, explicit_root);
    }
"""
    posix = """    const char *explicit_root = getenv("OCRT_CORE_ROOT");
    if (explicit_root && *explicit_root) {
        if (strlen(explicit_root) >= sizeof(root)) return 2;
        strcpy(root, explicit_root);
    }
"""
    text = one(text, "    /* Keep the original Unicode", win + "    /* Keep the original Unicode")
    dispatch.write_text(one(text, "    if (snprintf(script", posix + "    if (snprintf(script"), encoding="utf-8")
    # Native fallback paths assume binaries sit directly in build/. A separate
    # GPU binary directory can point to the same data after all normal overrides.
    main = src / "main.c"
    text = main.read_text(encoding="utf-8")
    for marker, folder, init in (
        ('    fprintf(stderr, "error: cannot locate Ahn TSM', "tsm_ahn",
         "ocrt_tsm_try_init(candidate,resolved,cap)"),
        ('    fprintf(stderr,\n            "error: cannot locate OCRT organic', "water_iop",
         "ocrt_organic_try_init(candidate,selected_group,load_all_phyto,resolved,cap)"),
    ):
        text = one(text, marker, """
    const char *install_root=getenv("OCRT_CORE_ROOT");
    if (install_root && install_root[0]) {
        char candidate[2048];
        int n=snprintf(candidate,sizeof(candidate),"%s/inputs/FOLDER",install_root);
        if (n>0 && (size_t)n<sizeof(candidate) && INIT==0) return 0;
    }
""".replace("FOLDER", folder).replace("INIT", init) + marker)
    main.write_text(text, encoding="utf-8")


def patch_worker(core, src, variant):
    for name, patch in ([("rayleigh_fd", "standard.patch")] if variant == "fd" else []) + (
            [("inelastic_worker", "transport.patch")] if variant in ("fd", "inelastic") else []):
        helper = core / "tools" / name
        subprocess.run(["git", "apply", "--no-index", "--ignore-space-change", "--whitespace=nowarn",
                        str(helper / patch)], cwd=src, check=True)
        for unit in helper.iterdir():
            if unit.suffix in (".c", ".h", ".inc"):
                shutil.copy2(unit, src)


def build(args):
    if args.jobs < 1:
        raise ValueError("--jobs must be positive")
    core = args.core.resolve(strict=True)
    gpu = args.backend == "gpu"
    outdir = (args.output_dir or (core / ("build/gpu" if gpu else "build"))).resolve()
    other = (core / ("build" if gpu else "build/gpu")).resolve()
    if outdir == other:
        raise ValueError(f"Choose an output directory separate from the other backend: {other}")
    cc = Path(shutil.which(args.cc) or args.cc).resolve(strict=True)
    env = dict(os.environ, PATH=str(cc.parent) + os.pathsep + os.environ["PATH"])
    helper = core / "tools/rayleigh_fd/build_worker.py"
    spec = importlib.util.spec_from_file_location("ocrt_fd_build", helper)
    portable = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(portable)
    flags = ["-std=c11", "-O3", "-march=" + args.arch, "-ffp-contract=fast", "-fassociative-math",
             "-fno-signed-zeros", "-fno-trapping-math", "-DOCRT_FAST_KERNELS", "-fopenmp",
             *args.cc_flag, *portable.mingw_header_flags(str(cc), args.cc_flag)]
    suffix = ".exe" if os.name == "nt" else ""
    names = {"general": ["ocrt"], "inelastic": ["ocrt_inelastic_rt", "ocrt_rayleigh_band_rt"],
             "fd": ["ocrt_rayleigh_fd"]}
    with TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        base = tmp / "base"
        shutil.copytree(core / "src", base)
        if gpu:
            prepare_gpu_sources(core, base, args.nvrtc, args.compute)
        outdir.mkdir(parents=True, exist_ok=True)
        for variant in dict.fromkeys(args.variants):
            src = tmp / variant
            shutil.copytree(base, src)
            patch_worker(core, src, variant)
            units = sorted(src.rglob("*.c"))
            if os.name == "nt":
                units.append(core / "ocrt_win_compat.c")
            def compile_unit(job):
                i, unit = job
                obj = src / f"{i}.o"
                subprocess.run([str(cc), *flags, "-I", str(src), "-c", str(unit), "-o", str(obj)],
                               check=True, env=env)
                return str(obj)
            with ThreadPoolExecutor(args.jobs) as pool:
                objects = list(pool.map(compile_unit, enumerate(units)))
            binary = tmp / (names[variant][0] + suffix)
            subprocess.run([str(cc), *flags, *objects, "-lm", *(["-static"] if os.name == "nt" else ["-ldl"]),
                            "-o", str(binary)], check=True, env=env)
            for name in names[variant]:
                destination = outdir / (name + suffix)
                with TemporaryDirectory(dir=outdir) as stage:
                    staged = Path(stage) / destination.name
                    shutil.copy2(binary, staged)
                    os.replace(staged, destination)
                print(f"Built {destination}", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--backend", choices=("gpu","cpu"), default="gpu",
                        help="Default: CUDA. Select cpu to build the original reference workers without CUDA.")
    parser.add_argument("--core", type=Path, default=HERE.parents[1])
    parser.add_argument("--output-dir", type=Path)
    parser.add_argument("--cc", default=os.environ.get("CC", "gcc"))
    parser.add_argument("--cc-flag", action="append", default=[])
    parser.add_argument("--jobs", type=int, default=4)
    parser.add_argument("--arch", default="x86-64-v3" if platform.machine().lower() in ("amd64","x86_64") else "native")
    parser.add_argument("--nvrtc", help="Path to NVIDIA NVRTC library (needed at build time)")
    parser.add_argument("--compute", default="75", help="PTX target capability without punctuation")
    parser.add_argument("--variants", nargs="+", choices=("general","inelastic","fd"), default=("general","inelastic","fd"))
    build(parser.parse_args())
