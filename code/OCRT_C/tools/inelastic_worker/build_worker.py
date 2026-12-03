"""Build the native inelastic worker against this checkout's operational C solver."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import os
import shutil
import subprocess
from tempfile import TemporaryDirectory


HERE=Path(__file__).resolve().parent


def build(core,output,compiler,extra_flags,jobs,architecture,source_overlay):
    compiler=shutil.which(compiler) or compiler
    env=dict(os.environ,PATH=str(Path(compiler).parent)+os.pathsep+os.environ["PATH"])
    flags=["-std=c11","-O3","-march="+architecture,"-ffp-contract=fast",
           "-fassociative-math","-fno-signed-zeros","-fno-trapping-math",
           "-DOCRT_FAST_KERNELS","-fopenmp",*extra_flags]
    with TemporaryDirectory() as tmp:
        root=Path(tmp)
        src=root/"src"
        shutil.copytree(core/"src",src)
        if source_overlay:
            shutil.copytree(source_overlay,src,dirs_exist_ok=True)
        subprocess.run(["git","apply","--no-index","--ignore-space-change","--whitespace=nowarn",
                        str(HERE/"transport.patch")],cwd=src,check=True)
        for p in HERE.iterdir():
            if p.suffix in (".c",".h"):shutil.copyfile(p,src/p.name)
        units=sorted(src.rglob("*.c"))
        if os.name=="nt":
            units.append(core/"ocrt_win_compat.c")
        def compile_unit(job):
            i,unit=job
            obj=root/f"{i}.o"
            subprocess.run([compiler,*flags,"-I",str(src),"-c",str(unit),"-o",str(obj)],env=env,check=True)
            return str(obj)
        with ThreadPoolExecutor(jobs) as pool:
            objects=list(pool.map(compile_unit,enumerate(units)))
        output.parent.mkdir(parents=True,exist_ok=True)
        linked=root/output.name
        subprocess.run([compiler,*flags,*objects,"-lm",*(["-static"] if os.name=="nt" else []),
                        "-o",str(linked)],env=env,check=True)
        shutil.copyfile(linked,output)
        print(f"Built {output} from {len(objects)} compilation units",flush=True)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--core",type=Path,default=HERE.parents[1])
    p.add_argument("--output",type=Path)
    p.add_argument("--source-overlay",type=Path,help="Overlay staged public src/ files for a pre-install build")
    p.add_argument("--cc",default=os.environ.get("CC","gcc"))
    p.add_argument("--cc-flag",action="append",default=[])
    p.add_argument("--jobs",type=int,default=4)
    p.add_argument("--arch",default="x86-64-v3")
    args=p.parse_args()
    filename="ocrt_inelastic_rt.exe" if os.name=="nt" else "ocrt_inelastic_rt"
    build(args.core.resolve(),(args.output or args.core/"build"/filename).resolve(),
          args.cc,args.cc_flag,args.jobs,args.arch,args.source_overlay)
