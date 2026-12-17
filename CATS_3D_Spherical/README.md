# CATS_3D_Spherical

For **Gaussian fits from raw hSE/hME**, use [fit/raw_counts/run.py](fit/raw_counts/run.py).
It reads the measured bin edges directly (including 51 bins over ±0.2 GeV/c)
and performs a new baseline pre-fit for every input pair.

The three modules use the same installed `CATS3D_Spherical` class. Numerical implementation lives in `../CATS/CATS3D_Spherical.h`, `.cpp`, and `CATS3D_SphericalKernel.cpp`; it is compiled into `../install/lib/libCATS.dylib`. The original Cartesian/adaptive CATS3D class and old fit results remain available.

```
CATS_3D_Spherical/
  kernel_calculation/  # unchanged binary kernel generation
  direct_cf/           # fixed-parameter core CF, without fitting
  fit/       # ROOT input preparation, baseline, PML, Minuit
  build/bin/           # compiled executables
```

## Build

The installed CATS library must first include the new class. From CATS_install:

```sh
cmake -S install/CMake -B install/CMake
cmake --build install/CMake --target CATS --parallel 2
cmake --install install/CMake
```

Then from this package directory:

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --parallel 2
```

Binaries: `build/bin/build_kernel_CATS3D_Spherical`, `build/bin/direct_cf_CATS3D_Spherical`, `build/bin/fit_CATS3D_Spherical`, and `build/bin/fit_CATS3D_Spherical_rawCounts`.

## 1. Kernel calculation

```sh
mkdir -p cache
build/bin/build_kernel_CATS3D_Spherical cache
```

Creates the legacy `kernel_PW16.bin`, `kernel_PW64.bin`, `kernel_PW96.bin` and `kernel_audit.json`. Use PW96 for the current calculation. Existing caches can be used directly, with no conversion. Each binary is exactly 4,037,760 bytes: 701 q nodes x 80 radial nodes x 9 angular coefficients x sizeof(double). There is no header or new metadata inserted into the binary. Index ordering and interpolation are unchanged. See kernel_calculation/README.md.

## 2. Direct CF

```sh
mkdir -p results
build/bin/direct_cf_CATS3D_Spherical \
  --kernel cache/kernel_PW96.bin --output results/direct_resonance.root \
  --source resonance --rout 7.44930956057511 --rside 5.7789682049717 \
  --rlong 7.33544373123537 --rho 0.385227962151749 \
  --resonance-fraction 0.80 --ctau 5 --mc 20000000 --seed 117
```

Fixed parameters, no fitting. This entry writes **core CF only**, without lambda dilution, baseline or smearing. Output includes `hCk3D`, `gCF_out`, `gCF_side`, `gCF_long`, source parameters and definitions. The class itself also exposes lambda, response and normalization setters; those are used by the fit module. Set `--source gaussian` for the Gaussian calculation. EPOS input defaults point to the existing CATS_3D/inputs/EPOS_data PR/RR files; override with `--pr` and `--rr`.

## 3. Fit

### Native raw counts (Gaussian)

Follow the [raw-count instructions](fit/raw_counts/README.md) to check the input
or run the baseline and source fits. The following prepared-input example uses
a different workflow.

### Legacy prepared inputs

Prepare inputs in a NEW output directory with the wrapper:

```sh
python3 fit/run.py \
  --input-directory ../CATS_3D/fit/results/resonance80_ctau5_fullRange_fineSmearing_fit_20261202/mt02to04 \
  --output-directory "$PWD/results/fit_mt02to04" \
  --source resonance --long-lived 0.15
```

For mT 0.4-1.5 use the mt04to15 input directory and `--long-lived 0.122`. Use `--source gaussian` for the Gaussian branch. The current resonance adapter sets short-lived resonance 80%, mean ctau5fm, 20M source samples, seed117; these are library setters in the adapter constructor.

The wrapper links existing input distributions/cache read-only through symlinks, copies the proposal seed, builds the target and writes new results. It refuses to overwrite an existing fit result. Alternatively run `build/bin/fit_CATS3D_Spherical INPUT_DIRECTORY resonance 0.15` in an independently prepared directory.

## Numerical contract

Both source branches call `CATS3D_Spherical::KillTheCat()`. This performs source integration, harmonic kernel convolution, lambda multiplication, optional three-axis response and normalization. Baseline, Data SE/ME, profile-Poisson likelihood and Minuit stay in the fit adapter. Source integration is the original 80r x 48cos(theta) x 64phi grid; kernel angular Lmax16, wave PW96; truth and reco grids 200^3 at 2 MeV/c. No adaptive-grid method, interaction, phase convention, cache format, source model, response or likelihood was changed in this reorganization.

Validation reports: `../CATS/spherical_validation/kernel_equivalence.json`, `kernel_equivalence_installed.json`, `CF_equivalence.json`, `CF_equivalence_installed.json`, `direct_CF_equivalence.json`. The generator reproduces the old caches byte-for-byte; the refactored fit reproduces both mT bins and both source branches to floating precision. The production library has also been checked independently after installation. No full refit is needed merely to reorganize these identical numerical operations.

## External inputs

Raw Data, EPOS ROOT inputs, generated kernels and build outputs are not part of this source upload. The resonance adapter defaults to `CATS_3D/inputs/EPOS_data/resonance_PR.root` and `resonance_RR.root` relative to the repository. Override them with `CATS3D_RESO_PR` and `CATS3D_RESO_RR`; the direct-CF program also accepts `--pr`/`--rr`. Prepared fit inputs must be supplied separately as described above.
