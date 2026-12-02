"""Run the class-based fit in a new output directory; preserve the input results."""
from pathlib import Path
import argparse
import shutil
import subprocess

parser = argparse.ArgumentParser()
parser.add_argument('--input-directory', type=Path, required=True)
parser.add_argument('--output-directory', type=Path, required=True)
parser.add_argument('--source', choices=['gaussian', 'resonance'], default='resonance')
parser.add_argument('--long-lived', type=float, required=True)
args = parser.parse_args()
source = args.input_directory.resolve()
out = args.output_directory.resolve()
if out == source:
    parser.error('Choose a new output directory to preserve the input fit.')
if any((out / name).exists() for name in ['result.json', 'fit_result.root']):
    parser.error('The output directory already contains fit results.')
for name in ['inputs.root', 'radial_wavefunction_legendre.bin', 'gaussian_seed.txt']:
    if not (source / name).is_file():
        parser.error('Missing input: ' + str(source / name))
out.mkdir(parents=True, exist_ok=True)
for name in ['inputs.root', 'radial_wavefunction_legendre.bin']:
    target = out / name
    if not target.exists():
        target.symlink_to(source / name)
shutil.copy2(source / 'gaussian_seed.txt', out / 'gaussian_seed.txt')
base = Path(__file__).resolve().parents[1]
build = base / 'build'
subprocess.run(['cmake', '-S', str(base), '-B', str(build)], check=True)
subprocess.run(['cmake', '--build', str(build), '--target', 'fit_CATS3D_Spherical', '--parallel', '2'], check=True)
with (out / 'fit.log').open('w') as stream:
    subprocess.run([str(build / 'bin/fit_CATS3D_Spherical'), str(out), args.source,
                    str(args.long_lived)], stdout=stream, stderr=stream, check=True)
print(out / 'fit_result.root')
