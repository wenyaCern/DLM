# Direct CF

Entry: direct_cf.cpp. Run `../build/bin/direct_cf_CATS3D_Spherical --help` from this directory for arguments (or use build/bin from the package root).

Set the kernel file, Gaussian/resonance source, Rout/Rside/Rlong/rho, short-lived resonance probability and mean proper ctau. The program calls KillTheCat once, with no minimizer. Resonance mother momenta/masses are loaded from existing EPOS PR/RR trees. Defaults are 80% short-lived resonance, ctau5fm, 20M throws and seed117 if the resonance branch is selected.

The executable deliberately outputs undiluted, unsmeared core CF: lambda=1, identity response, no baseline or normalization selection. hCk3D has200^3 bins of2MeV/c over[-200,200]MeV/c. ROOT axes are written inGeV/c. Three continuous graphs use the same harmonic model with the other q components fixed at+10MeV/c; they are not interpolated from coarse Data bins. The class interface is inMeV/c.
