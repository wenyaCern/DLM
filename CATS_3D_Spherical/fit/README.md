# Fit

For raw `hSE` and `hME`, see [Gaussian fits with a fresh baseline pre-fit](raw_counts/README.md).

## Legacy prepared inputs

Entry: fit_CATS3D_Spherical.cpp, with a preparation/build/run wrapper run.py.

The adapter preserves the former standalone fit's input preparation, response normalization, geometric-bin point interpolation, lambda interpolation/long-lived correction, normalization weights, fixed baseline multiplication, raw 3D SE/ME profile-Poisson likelihood and Minuit/HESSE procedure. It delegates the source/convolution/response sequence to CATS3D_Spherical::KillTheCat at each trial.

Inputs: inputs.root, radial_wavefunction_legendre.bin, gaussian_seed.txt. ROOT object names are unchanged: data, same, mixed, background_at_mean, meanout, meanside, meanlong, lambda_gen, exposure, responseout, responseside, responselong, initial_parameters. The mean* objects in these current inputs contain original geometric Data-bin centers.

Fit parameters: Gaussian core Rout, Rside, Rlong and out-side rho. Fixed source parameters in the current adapter constructor: short-lived resonance80%, mean proper ctau5fm,20M source draws,seed117. Source reference parameters come from gaussian_seed.txt; importance weighting changes the source at every trial, without interpolating radii. Baseline, lambda and long-lived pair correction remain fixed. The final radii describe the pre-decay core.

Full cube[-0.2,0.2]^3GeV/c,8000Data boxes; same PW96/L16 cache and2MeV truth/reco grid. Low-mT long-lived fraction0.15; high-mT0.122, passed explicitly on the CLI. Errors are conditional HESSE errors, not bootstrap or model/MC systematic uncertainties.

Run `python3 fit/run.py --help` from the package root. The wrapper always requires a separate output directory and preserves old fit results. The C++ adapter also supports `--evaluate-only` with evaluation_parameters.txt, used by the numerical equivalence checks.
