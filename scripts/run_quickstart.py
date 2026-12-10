"""Build if needed and run one 555 nm polarized TOA case from a source checkout."""
import argparse
import math
import os
from pathlib import Path
import shutil
import subprocess
import sys


ROOT = Path(__file__).resolve().parents[1]
CORE = ROOT / 'code' / 'OCRT_C'
LAUNCHER = ROOT / 'code' / 'OCRT_Python' / 'ocrt_native.py'
SCENE = ['--surface', 'black_fresnel_ocean', '--aod-555', '0', '--wind-speed', '3',
         '--pressure', '1013.25', '--wavelength', '555', '--sza', '40', '--vza', '30',
         '--raa', '90']


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--gpu', action='store_true', help='Run the same case on an NVIDIA GPU.')
    args = parser.parse_args()
    backend = 'gpu' if args.gpu else 'cpu'
    bindir = CORE / 'build' / ('gpu' if args.gpu else '')
    engine = bindir / ('ocrt.exe' if os.name == 'nt' else 'ocrt')
    python = [sys.executable, '-B', '-X', 'utf8']
    if not engine.is_file():
        if shutil.which(os.environ.get('CC', 'gcc')) is None:
            parser.exit(2, 'A C compiler is needed for the first run. Put GCC with OpenMP on PATH '
                        '(MinGW-w64 on Windows), or set CC to the gcc executable.\n')
        print(f'Building the {backend.upper()} solver for this computer...', flush=True)
        build = subprocess.run([*python, str(CORE/'tools/gpu_backend/build_gpu.py'), '--backend', backend,
                                '--variants', 'general', '--arch', 'native'], cwd=CORE)
        if build.returncode:
            return build.returncode
    command = [*python, str(LAUNCHER), '--core', str(CORE), '--backend', backend,
               '--bin-dir', str(bindir), *SCENE]
    result = subprocess.run(command, cwd=CORE, capture_output=True, encoding='utf8', errors='replace')
    if result.returncode:
        sys.stderr.write(result.stdout + result.stderr)
        return result.returncode
    fields = dict(word.split('=', 1) for word in result.stdout.split() if '=' in word)
    keys = ['TOA_rho_I', 'TOA_rho_Q', 'TOA_rho_U']
    if fields.get('conv') != '1' or not all(k in fields and math.isfinite(float(fields[k])) for k in keys):
        sys.stderr.write(result.stdout + result.stderr)
        raise SystemExit('Expected a converged solution with three finite TOA reflectances.')
    print(f'555 nm | {backend.upper()} | SZA 40 deg, VZA 30 deg, RAA 90 deg')
    for k in keys:
        print(f'{k} = {fields[k]}')
    return 0


if __name__ == '__main__':
    sys.exit(main())
