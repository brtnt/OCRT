"""Compare low-level scalar/vector binary64 arrays with the local C reference."""
import argparse
import importlib.util
import json
import os
from pathlib import Path
import shutil
import re
import subprocess
from tempfile import TemporaryDirectory
from build_gpu import HERE, prepare_gpu_sources


def run(args):
    cc = str(Path(shutil.which(args.cc) or args.cc).resolve(strict=True))
    core = args.core.resolve()
    spec = importlib.util.spec_from_file_location("fd_build", core / "tools/rayleigh_fd/build_worker.py")
    helper = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(helper)
    flags = ["-std=c11","-O3","-march=x86-64-v3","-ffp-contract=fast","-fassociative-math",
             "-fno-signed-zeros","-fno-trapping-math","-fopenmp",*helper.mingw_header_flags(cc, [])]
    env = dict(os.environ, PATH=str(Path(cc).parent) + os.pathsep + os.environ["PATH"], OCRT_GPU_STATS="1")
    with TemporaryDirectory() as temp:
        src = Path(temp) / "src"
        shutil.copytree(core / "src", src)
        prepare_gpu_sources(core, src, args.nvrtc)
        cpu = Path(temp) / "cpu.o"
        rename = ["-Drt_sos_operator_prepare=ref_prepare", "-Drt_sos_operator_apply_scalar=ref_scalar",
                  "-Drt_sos_operator_apply_vector=ref_vector"]
        subprocess.run([cc,*flags,*rename,"-I",str(core/"src"),"-c",str(core/"src/rt_sos_operator.c"),
                        "-o",str(cpu)],env=env,check=True)
        exe = Path(temp) / ("test.exe" if os.name == "nt" else "test")
        subprocess.run([cc,*flags,"-I",str(src),str(src/"rt_sos_operator.c"),str(src/"gpu_driver.c"),
                        str(HERE/"test_operator.c"),str(cpu),"-o",str(exe),"-lm",
                        *(["-static"] if os.name == "nt" else ["-ldl"])],env=env,check=True)
        result=subprocess.run([str(exe)],check=True,env=env,capture_output=True,text=True)
        print(result.stdout.strip())
        print(result.stderr.strip())
        match=re.search(r'OCRT_GPU_STATS device="([^"]+)" vector_launches=(\d+) scalar_launches=(\d+)',
                        result.stderr)
        if not match or int(match[2])!=14 or int(match[3])!=14:
            raise RuntimeError("Expected 14 scalar and 14 vector GPU launches")
        if args.output:
            report=json.loads(result.stdout)
            report.update(device=match[1], vector_launches=int(match[2]), scalar_launches=int(match[3]))
            args.output.write_text(json.dumps(report,indent=2)+"\n",encoding="utf-8")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--core",required=True,type=Path)
    p.add_argument("--cc",default="gcc")
    p.add_argument("--nvrtc")
    p.add_argument("--output",type=Path)
    run(p.parse_args())
