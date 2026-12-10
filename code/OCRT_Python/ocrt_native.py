"""Python access to the native OCRT solver and its production workflows."""
from __future__ import annotations

import argparse
import os
from pathlib import Path
import subprocess
import sys


MODES = ("native", "hyperspectral", "inelastic", "rayleigh-fd", "rayleigh-fd-high", "rayleigh-srf")


def option_value(args, name):
    """Look only in driver options, ahead of the native scene delimiter."""
    value = None
    for i, token in enumerate(args):
        if token == "--":
            break
        if token.startswith(name + "="):
            value = token[len(name) + 1:]
        elif token == name and i + 1 < len(args):
            value = args[i + 1]
    return value


def make_command(mode, args, *, core, bin_dir, backend, cwd, env, keep_worker_defaults):
    suffix = ".exe" if os.name == "nt" else ""
    engine = bin_dir / ("ocrt" + suffix)
    # The distribution's build_win.bat names the CPU executable after its target.
    if backend == "cpu" and os.name == "nt" and not engine.exists():
        bat_engine = bin_dir / "ocrt_x86-64-v3.exe"
        if bat_engine.is_file():
            engine = bat_engine
    def check_gpu_build(path):
        # The installed CUDA driver adapter embeds this diagnostic in every linked worker.
        # This also detects a CPU worker mistakenly copied beside a GPU main executable.
        if backend == "gpu" and path.is_file() and b"OCRT_GPU_STATS device=" not in path.read_bytes():
            raise ValueError(f"The executable does not contain the OCRT CUDA backend: {path}")

    if mode == "inelastic" or (mode in ("native", "hyperspectral")
                                and option_value(args, "--inelastic") not in (None, "none")
                                and "--plan-only" not in args):
        check_gpu_build(bin_dir / ("ocrt_inelastic_rt" + suffix))
    if mode == "native":
        check_gpu_build(engine)
        return [str(engine), *args]
    driver_args = []
    scripts = core / "scripts"
    examples = core.parents[1] / "docs/manual/examples"

    def executable(flag, name, *, relative_to, required=False):
        if keep_worker_defaults and not required:
            return
        expected = engine if name == "ocrt" else bin_dir / (name + suffix)
        check_gpu_build(expected)
        supplied = option_value(args, flag)
        if supplied is None:
            driver_args.extend([flag, str(expected)])
        elif backend == "gpu" and (relative_to / supplied).resolve() != expected.resolve():
            raise ValueError(f"{flag} must select {expected} for this GPU run. "
                             "Use --bin-dir to select another GPU build.")

    if mode in ("hyperspectral", "inelastic"):
        hyper = mode == "hyperspectral"
        driver = scripts / ("run_hyperspectral.py" if hyper else "run_inelastic.py")
        flag = "--ocrt-root" if hyper else "--root"
        if option_value(args, flag) is None:
            driver_args.extend([flag, str(core)])
        executable("--exe" if hyper else "--engine", "ocrt", relative_to=core if hyper else cwd, required=True)
    elif mode == "rayleigh-fd":
        driver = examples / "rayleigh_hyperspectral.py"
        legacy_options = {"--gas-free", "--mean-cross-sections", "--reuse-mean-dir",
                          "--band-worker", "--groups", "--band-layers", "--exe"}
        flags = {s.split("=", 1)[0] for s in args}
        profile = option_value(args, "--profile") or ("r38" if flags & legacy_options else "standard")
        if profile == "r38":
            executable("--exe", "ocrt", relative_to=core)
            if not flags.intersection({"--gas-free", "--mean-cross-sections"}):
                executable("--band-worker", "ocrt_rayleigh_band_rt", relative_to=core)
        else:
            executable("--fd-worker", "ocrt_rayleigh_fd", relative_to=core)
    elif mode == "rayleigh-fd-high":
        high_fd = core.parent / "OCRT_Python/high_fd"
        driver = (cwd / env.get("OCRT_HIGH_FD_DIR", str(high_fd))) / "generate_fd.py"
        for flag, value in (("--precision", "high"), ("--backend", backend)):
            supplied = option_value(args, flag)
            if supplied is None:
                driver_args.extend([flag, value])
            elif supplied != value:
                raise ValueError(f"This workflow requires {flag} {value}.")
        if option_value(args, "--core") is None:
            driver_args.extend(["--core", str(core)])
    elif mode == "rayleigh-srf":
        driver = examples / "rayleigh_sensor_band.py"
        executable("--worker", "ocrt_rayleigh_band_rt", relative_to=cwd)
    else:
        raise ValueError(f"Unknown OCRT workflow {mode!r}")
    if not driver.is_file():
        raise FileNotFoundError(driver)
    return [sys.executable, "-B", "-X", "utf8", str(driver), *driver_args, *args]


def run(args, *, backend="gpu", core=None, bin_dir=None, mode="native", **subprocess_options):
    """Run the original parser/workflow and return its CompletedProcess, output and status."""
    if backend not in ("gpu", "cpu"):
        raise ValueError("Select backend gpu or cpu.")
    args = list(map(str, args))
    cwd = Path(subprocess_options.get("cwd") or Path.cwd()).resolve()
    root_flag = {"hyperspectral": "--ocrt-root", "inelastic": "--root", "rayleigh-fd-high": "--core"}.get(mode)
    workflow_root = option_value(args, root_flag) if root_flag else None
    if core and workflow_root and (cwd / core).resolve() != (cwd / workflow_root).resolve():
        raise ValueError(f"--core and {root_flag} select different OCRT installations.")
    process_env = subprocess_options.pop("env", None)
    env = dict(os.environ if process_env is None else process_env)
    core = (cwd / (core or workflow_root or env.get("OCRT_CORE_ROOT")
                   or Path(__file__).resolve().parents[1] / "OCRT_C")).resolve()
    if not (core / "inputs").is_dir():
        raise ValueError(f"OCRT_C inputs missing under {core}. Set --core or OCRT_CORE_ROOT.")
    keep_worker_defaults = backend == "cpu" and bin_dir is None
    if bin_dir is None:
        bin_dir = (env.get("OCRT_GPU_BIN_DIR") or core / "build/gpu") if backend == "gpu" else core / "build"
    bin_dir = (cwd / bin_dir).resolve()
    command = make_command(mode, args, core=core, bin_dir=bin_dir, backend=backend, cwd=cwd, env=env,
                           keep_worker_defaults=keep_worker_defaults)
    if mode == "native" and not Path(command[0]).is_file():
        raise FileNotFoundError(f"{backend.upper()} executable missing: {command[0]}")
    env["OCRT_CORE_ROOT"] = str(core)
    env.setdefault("OCRT_PYTHON", sys.executable)
    return subprocess.run(command, env=env, **subprocess_options)


def main(argv=None):
    parser = argparse.ArgumentParser(add_help=False, allow_abbrev=False, description=__doc__,
        usage="%(prog)s [--backend gpu|cpu] [--core OCRT_C] [--bin-dir DIR] [WORKFLOW] [original options]")
    parser.add_argument("--backend", choices=("gpu", "cpu"), default="gpu")
    parser.add_argument("--core", metavar="OCRT_C", help="Default: sibling OCRT_C directory or OCRT_CORE_ROOT.")
    parser.add_argument("--bin-dir", metavar="DIR", help="Directory containing native executables of the chosen build.")
    parser.add_argument("--launcher-help", action="help", help="Show the Python launcher help. --help shows original help.")
    parser.epilog = "Workflows: " + ", ".join(MODES) + ". Native is the default."
    tokens = list(sys.argv[1:] if argv is None else argv)
    i = 0
    while i < len(tokens):
        token = tokens[i].split("=", 1)[0]
        if token not in {"--backend", "--core", "--bin-dir", "--launcher-help"}:
            break
        i += 1 if "=" in tokens[i] or token == "--launcher-help" else 2
    options = parser.parse_args(tokens[:i])
    rest = tokens[i:]
    mode = rest.pop(0) if rest and rest[0] in MODES else "native"
    if mode == "native" and rest[:1] == ["--"]:
        rest = rest[1:]
    try:
        return run(rest, backend=options.backend, core=options.core, bin_dir=options.bin_dir, mode=mode).returncode
    except (OSError, ValueError) as exc:
        parser.exit(2, f"error: {exc}\n")


if __name__ == "__main__":
    raise SystemExit(main())
