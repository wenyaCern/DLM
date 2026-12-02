# CATS3D_Spherical

A fixed-grid spherical implementation of the current pi+ pi+ Gaussian/resonance calculation, located beside CATS3D. It is an independent class, not a subclass or replacement of the Cartesian/adaptive CATS3D implementation.

## Public entry point

```cpp
#include "CATS3D_Spherical.h"
CATS3D_Spherical kitty;
kitty.SetKernelFileName("radial_wavefunction_legendre.bin");
kitty.SetSourceMode(CATS3D_Spherical::sResonance);
kitty.SetResonanceInputFiles("resonance_PR.root", "resonance_RR.root");
kitty.SetResonanceFraction(0.80);
kitty.SetResonanceMeanCtau(5.0); // fm
kitty.SetSourceMcIterations(20000000);
kitty.SetSourceSeed(117);
kitty.SetSourceReferenceParameters(Rout0, Rside0, Rlong0, rho0);
kitty.SetAnaSource(Rout, Rside, Rlong, rho);
// Optional: SetLambdaGrid, SetResponseMatrix for all three axes,
// and SetNormalizationWeights, exactly as prepared by the existing fit adapter.
kitty.KillTheCat();
double C = kitty.GetCorrFun(10.0, 10.0, 10.0); // MeV/c; reconstructed CF
// Unsmeared, undiluted core CF:
double Ccore = kitty.GetCoreCorrFun(10.0, 10.0, 10.0);
```

Integer GetCorrFun arguments select zero-based fine bins; floating arguments are q components in MeV/c. All source lengths and proper c*tau are fm. Lambda is a supplied 200^3 float array, including the long-lived pair correction once. Response arrays use the original row-major truth*200+reco convention and column normalization. With no response matrices, response is identity. With no normalization weights the normalization is one. Baseline, observed SE/ME, likelihood, Minuit and ROOT plots remain outside the class.

## Unchanged numerical pipeline

1. Source: correlated Gaussian core, or native EPOS PR/RP/RR transforms plus exponential propagation. Resonance mother masses come from m1/m2; no single effective mass is introduced.
2. Resonance integration uses the same fixed source draws, seed and Gaussian density-ratio weights as the latest standalone fit. The full source density is recalculated at each trial; no radius interpolation or fixed-CF template.
3. Source integration: 80 Gauss-Legendre radial nodes in 0-80 fm, 48 Gauss-Legendre cos(theta) nodes, 64 uniform phi points. Same even-l/even-m real-harmonic subspace (81 coefficients).
4. Wavefunction kernel: same internal PW96, angular Lmax16 and conventions of the previous standalone generator. In particular no new Coulomb phase, normalization or interaction has been inserted during this refactor.
5. Same 200^3 signed Cartesian truth grid (-199,-197,...,199 MeV/c), lambda multiplication, three factorized response multiplications and normalization-weight summation. The same 2 MeV/c reconstructed grid is returned.
6. Existing ROOT/Minuit adapter applies the unchanged fixed baseline and evaluates the raw 3D SE/ME profile-Poisson likelihood at original geometric Data-bin centers.

## Kernel cache contract -- deliberately unchanged

The existing cache is read directly; it is not converted or rewritten when loaded.

- No file header, metadata prefix, compression or ROOT wrapping.
- Native binary double values, eight bytes each.
- Exactly 701 q-magnitude nodes (0:0.5:350 MeV/c), 80 radial nodes and nine L coefficients (0,2,...,16).
- Flat index: `(iq*80+ir)*9+iL`.
- Total size: 701*80*9*8 = 4,037,760 bytes.
- Same endpoint initialization, Legendre-integral convention and q interpolation as the standalone calculation.

`CATS3D_Spherical::BuildKernelCaches(directory)` encapsulates the previous generator and emits the same kernel_PW16.bin, kernel_PW64.bin, kernel_PW96.bin and kernel_audit.json. The equivalence test compares actual file bytes and hashes, not just file sizes. Current PW96 SHA256: `64676fb19baf8751a610f116aa6db9d3e9925d4f5ffc2080c487d4b415bea361`.

## Files and build

- CATS3D_Spherical.h/.cpp: class API and source/convolution/response implementation.
- CATS3D_SphericalKernel.cpp: unchanged kernel-generator operations behind a static method.
- ../CATS_3D_Spherical/fit/fit_CATS3D_Spherical.cpp: thin ROOT/Minuit adapter; this calls KillTheCat() at every trial.
- ../install/CMake/CMakeLists.txt: compiles the new sources into libCATS and installs the public header.
- ../CATS_3D/other/build_config/CMakeLists.txt: fit_CATS3D_Spherical executable target.

The DLM source header grants this class friendship to access the existing private sampling methods. Its layout and existing methods are unchanged; the former diagnostic header that exposed all private members is no longer used.

Build/install the library with the existing install/CMake build. Build the new fit_CATS3D_Spherical target with CATS_3D/fit/spherical/CMakeLists.txt (the existing full CATS_3D build configuration also has this target). Run:

```
fit_CATS3D_Spherical INPUT_DIRECTORY resonance 0.15
fit_CATS3D_Spherical INPUT_DIRECTORY gaussian 0.15
```

Use 0.122 for the 0.4-1.5 mT interval. INPUT_DIRECTORY contains the existing inputs.root, radial_wavefunction_legendre.bin and gaussian_seed.txt. Run in a new directory: the adapter writes fit_result.root, initial_model.root and result.json. The `--evaluate-only` argument additionally accepts evaluation_parameters.txt and writes evaluation_model.root/evaluation.json without refitting.

Validation artifacts are in spherical_validation/: kernel_equivalence.json, CF_equivalence.json, logs and validate.py. Original fitted results are not overwritten.

Minimal adapter build:

```
cmake -S ../CATS_3D/fit/spherical -B ../CATS_3D/other/build_spherical
cmake --build ../CATS_3D/other/build_spherical --parallel 2
```

The fit/spherical/run.py wrapper prepares a new output directory and uses this minimal build. It links the installed libCATS directly.

## Three-module package

The canonical executables live under ../CATS_3D_Spherical/: kernel_calculation/, direct_cf/, fit/. Build that directory with CMake; binaries are in build/bin. Earlier CATS_3D paths remain compatibility launchers/includes and share the same implementation. See ../CATS_3D_Spherical/README.md.
