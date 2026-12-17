# Gaussian spherical fit from native raw hSE/hME

Run the commands below from the repository root. The launcher requires PyROOT, NumPy,
CMake, ROOT/Minuit and the installed CATS library matching this repository.

Each invocation reads one selected raw-count TH3 pair (`hSE`, `hME`), computes
SE/ME exposure from the actual native-bin centres, performs a **new baseline
pre-fit**, fixes that baseline, and fits Rout, Rside, Rlong and rho_os. Previous
baseline files are never accepted as inputs. Use a new output directory for each
run or bootstrap replica. A consumed one-use ticket prevents direct executable
reruns from silently reusing the baseline.

## Check without fitting

```sh
python3 CATS_3D_Spherical/fit/raw_counts/run.py \
  --raw-input /path/to/CF_cent10to30_piPlus_Bplus_mT0p2to0p4_qn0_phi000to015deg.root \
  --lambda-file /path/to/lambda_gen_kstar_twoMt_allCentralities_bothCharges.root \
  --lambda-object piPlus_cent10to30/hLambdaGen_mt1 \
  --smearing-file /path/to/smearing_piPlus_200Bins.root \
  --smearing-group mt02to04 --long-lived 0.15 --check-input
```

This mode reads inputs and validates axes, counts, Sumw2, empty flow bins,
calibration ranges and response columns. It performs **no minimization**, creates
no output directory, and does not construct or evaluate the spherical model.

## Run (fresh baseline followed by source fit)

Use the same arguments, replace `--check-input` with:

```sh
  --kernel /path/to/radial_wavefunction_legendre.bin \
  --output-directory /path/to/NEW_fit_directory
```

The PW96 kernel is an additional required input (4037760 bytes); build it using
the package's kernel_calculation tool if unavailable. The launcher builds the
fit executable, or accepts `--binary /absolute/path/to/fit_CATS3D_Spherical_rawCounts`.
Raw inputs and calibration files are read only. Intermediate inputs, baseline
parameters/covariance, provenance, source result and logs go in the new output.
The raw-input entry point uses a Gaussian source.

## Selections and conventions

- SE and ME must have identical ordinary native OSL axes within +/-0.2 GeV/c;
  51 equal bins spanning this range have width 7.843 MeV/c. The adapter also
  handles 20, 30 and variable-width bins without rebinning the counts. Inputs must be
  unweighted Poisson counts with Sumw2 equal to counts and no flow contribution.
- Exposure is sum(SE)/sum(ME) where 0.12 <= |q| < 0.18 GeV/c and
  |q_side| > |q_out| + 0.04 GeV/c, selected using native-bin centres.
- Every run fits the baseline alone to raw SE/ME using the joint Poisson
  deviance, with 0.08 <= max(|q_i|) <= 0.20 GeV/c. No Coulomb/QS enters this step.
  The polynomial has constant, linear and diagonal quadratic terms, centred on
  arithmetic means of the populated pre-fit bins. It multiplies
  `1 - A(q_out) exp[-(q_side-k*q_out)^2/(2*w_side^2)-q_long^2/(2*w_long^2)]`,
  with `A=A0+(Aedge-A0)*(q_out/0.20)^2`. Polynomial cross terms and long tilt
  are zero. The 12 free parameters and covariance are saved; failed convergence
  or a nonpositive extrapolated baseline stops the source fit.
- Source-fit bins satisfy |q_out|, |q_side|, |q_long| < 0.12 GeV/c. Only the
  out-side source cross term is fitted; no boost convention changes are made.
- The 2 MeV internal model is averaged over each native data bin using geometric
  cell-overlap weights (uniform density within each native bin). The baseline is
  evaluated at the native-bin centre. The selected ME supplies normalization
  populations, distributed with the same overlap weights. The spherical class
  normalizes the smeared femtoscopic shape once; the fixed baseline multiplies
  this shape. No response-derived 20-bin marginal weighting remains.
- Responses have truth on X and reco on Y, 200 uniform bins over +/-0.2 GeV/c.
  Each reco column is normalized over truth including truth flow bins; only
  ordinary truth bins contribute the smeared excess above unity, matching the
  existing boundary convention. Out/side/long responses are applied separately.
- Lambda is interpolated at k*=|q|/2 and multiplied by `(1-long-lived)^2` once.
  Use `hLambdaGen_mt1`, `mt02to04`, 0.15 for 0.2--0.4 GeV/c^2. For both
  0.4--0.7 and 0.7--1.5 use `hLambdaGen_mt2`, `mt04to15`, 0.100413.
  The available piPlus_cent10to30 calibration is shared by the separate
  10--20 and 20--30 datasets; it is not a finer-centrality calibration.
- Source HESSE errors are conditional on the fitted baseline. To propagate
  baseline fluctuations, run the entire launcher anew for every replica.

Run deterministic adapter checks with `python3 CATS_3D_Spherical/fit/raw_counts/test_raw_input.py`.
