"""Build only the standalone source library. Requires MSVC or a C11 compiler."""
from pathlib import Path
from tempfile import TemporaryDirectory
import argparse
import os
import shutil
import subprocess
import sys

ROOT = Path(__file__).resolve().parent


def msvc_environment():
    if shutil.which("cl"):
        return os.environ.copy()
    base = Path(os.environ["ProgramFiles(x86)"])
    vswhere = base / "Microsoft Visual Studio/Installer/vswhere.exe"
    install = subprocess.check_output([
        str(vswhere), "-latest", "-products", "*", "-requires",
        "Microsoft.VisualStudio.Component.VC.Tools.x86.x64", "-property", "installationPath",
    ], text=True).strip()
    if not install:
        raise RuntimeError("The MSVC x64 C/C++ tools are required")
    setup = Path(install) / "VC/Auxiliary/Build/vcvars64.bat"
    lines = subprocess.check_output(f'cmd.exe /d /s /c ""{setup}" >nul && set"',
                                    text=True, errors="replace")
    env = dict(line.split("=", 1) for line in lines.splitlines() if "=" in line and not line.startswith("="))
    return {key.upper(): value for key, value in env.items()}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=ROOT / "lib")
    out = parser.parse_args().output.resolve()
    out.mkdir(parents=True, exist_ok=True)
    src = ROOT / "native/ocrt_inelastic.c"
    client = ROOT / "tests/native_source.c"
    with TemporaryDirectory(dir=out) as tmp:
        if os.name == "nt":
            name = "ocrt_inelastic.dll"
            env = msvc_environment()
            compiler = shutil.which("cl.exe", path=env["PATH"])
            if not compiler:
                raise RuntimeError("cl.exe is missing from the MSVC environment")
            subprocess.run([compiler, "/nologo", "/LD", "/O2", "/fp:precise", "/W4",
                            "/std:c11", "/DOI_BUILD", str(src), "/link", "/OUT:" + name],
                           cwd=tmp, env=env, check=True)
            subprocess.run([compiler, "/nologo", "/W4", "/std:c11", str(client), "ocrt_inelastic.lib"],
                           cwd=tmp, env=env, check=True)
            subprocess.run([str(Path(tmp) / "native_source.exe")], cwd=tmp, check=True)
        else:
            name = "libocrt_inelastic." + ("dylib" if sys.platform == "darwin" else "so")
            mode = "-dynamiclib" if sys.platform == "darwin" else "-shared"
            subprocess.run([os.environ.get("CC", "cc"), "-std=c11", "-O2", "-Wall",
                            "-Wextra", "-fPIC", mode, str(src), "-lm", "-o", name],
                           cwd=tmp, check=True)
            subprocess.run([os.environ.get("CC", "cc"), "-std=c11", str(client), "-L.",
                            "-locrt_inelastic", "-lm", "-o", "native_source"], cwd=tmp, check=True)
            env = os.environ.copy()
            variable = "DYLD_LIBRARY_PATH" if sys.platform == "darwin" else "LD_LIBRARY_PATH"
            env[variable] = os.pathsep.join([tmp, env.get(variable, "")])
            subprocess.run([str(Path(tmp) / "native_source")], cwd=tmp, env=env, check=True)
        os.replace(Path(tmp) / name, out / name)
        if os.name == "nt":
            os.replace(Path(tmp) / "ocrt_inelastic.lib", out / "ocrt_inelastic.lib")
    print(out / name)


if __name__ == "__main__":
    main()
