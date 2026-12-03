# Farm CF bootstrap: 50 existing paired replicas

This version uses external inputs and commits source/configuration only. No ROOT files, binary kernel, ME quadrature, build products or fit results belong in git.

## Physics and tasks

0–10% pi+pi+, Bplus; mT [0.2,0.4) and [0.4,1.5) GeV/c^2; SE qn0 and qn4. Each existing replica sums raw phi [0,23,11,12]. ME sums source qn0–4 for the same replica. There are four nominal reference fits and 4 x 50 = 200 bootstrap fits. The original replica IDs and SE/ME pairing are retained; this code does not generate or resample replicas.

Formal CATS fit: no boost, phase-included kernel, Gaussian Rout/Rside/Rlong/rhoOS, fixed lambda_gen(q), long-lived fractions 0.15 / 0.122. Each replica refits baseline before the femto fit. The original 20 MeV data grid, fine 2 MeV model/reco grid, response, PML, normalization and ME-weighted model averaging are retained. Results use sample SD/covariance (`ddof=1`), not SD/sqrt(50); finite fits are retained without clipping. Paired coarse SE/ME fluctuations are included; fixed fine-ME quadrature, purity, fraction, lambda and MC uncertainties are not resampled.

Compact input labels are storage labels: phi0 already contains FOUR phi bins; high-mT storage mt1 already contains raw mt1+mt2; mixed3d storage qn0 already contains all five source qn. Do not merge these again. Config me_qn_indices=[0] reads the already-integrated ME.

## External input directory

Set FARM_INPUT_ROOT to the CATS_3D_Spherical directory from the separately uploaded input pack. For the previously supplied ZIP, that is:

```
/path/to/bootstrap_transfer_cent0to10_50replicas/CATS_install/CATS_3D_Spherical
```

Required relative paths (validated against config/input_requirements_cent0to10.json):

```
kernel_calculation/kernel_PW96_coulombPhase.bin
inputs/smearing_200Bins.root
inputs/formal_cent0to10/lambda_gen_cent0-10%_piPlus_afterDcaCut.root
farm/shared/{me_box_weights.bin,fine_me_slices.bin,manifest.json}
farm/bootstrap_inputs_cent0to10/{nominal.root,replica_001.root,...,replica_050.root,manifest.json}
```

Input files are read-only; results are written under the git checkout's farm/results directory. No local macOS path is required by this configuration.

## Compile and run with screen

Activate your farm ROOT/PyROOT, GSL, OpenMP, CMake, OpenBLAS and NumPy environment. Python must import ROOT and numpy. On Linux, BLAS is linked before GSL reference CBLAS to use the optimized implementation. The model/cache/kernel calculation logic is unchanged.

From the repository root:

```bash
cd CATS_3D_Spherical/farm
screen -S cfboot50
# Load the site's ROOT/compiler/BLAS environment inside this screen if necessary.
export FARM_INPUT_ROOT=/path/on/farm/CATS_3D_Spherical
export FARM_BUILD_JOBS=4
python3 -c 'import ROOT, numpy; print(ROOT.gROOT.GetVersion())'
python3 check_inputs.py
bash build.sh -DBLA_VENDOR=OpenBLAS
python3 run_folded_bootstrap.py --replicas 50 --workers 4 --dry-run
python3 -u run_folded_bootstrap.py --replicas 50 --workers 4 > bootstrap50.log 2>&1
```

Detach: Ctrl-A then D. Reattach: screen -r cfboot50. Run on a farm allocation/compute node, with workers matching allocated CPU/RAM. Conservatively allow about 3 cores and 8 GB RAM per fit. BLAS threads default to 1 to avoid oversubscription. Each fit reconstructs its own momentum cache; input files are shared read-only.

The runner verifies external inputs, completes four nominal fits, then initializes each bootstrap fit from its matching nominal result. Baseline is refit per replica. Completed tasks are skipped on restart and per-task locks prevent duplicates. Only run one queue wrapper per output directory. No replica plots or replica CF ROOTs are produced; numerical nominal ROOTs and per-replica parameter JSONs are retained.

```bash
tail -f bootstrap50.log
cat results/run_status.json
cat results/summary_n050/summary.json
```

Final summary and replica table: results/summary_n050/{summary.json,replica_parameters.csv}. Per-fit baseline parameters remain in each parameters.json for later fit-band uncertainty analysis. This task does not apply count-based scaling to other bins. The external input pack includes reference and target SE count tables for that later step.

Other centralities require their own paired compact counts, lambda, response and updated configuration/checksums. They are not represented by these 0–10% inputs.
