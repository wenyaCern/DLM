# Kernel calculation

Entry: build_kernel.cpp -> CATS3D_Spherical::BuildKernelCaches(outputDirectory).
The directory must already exist. Build through the package-level CMakeLists.

No new file format: raw native-endian doubles, no header, index `(iq*80+ir)*9+iL`.
q magnitude: 701 nodes, 0 to350 MeV/c in0.5MeV/c steps. Relative wave momentum k=q/2.
r: 80 Gauss-Legendre nodes in0-80fm. L=0,2,...,16. Angular projection uses128 Gauss-Legendre cos(q,r) nodes. The nine entries retain the original Legendre-integral convention, not a newly normalized coefficient convention.

The same stabilized regular Coulomb functions, pion mass/charge, even partial waves, Bose symmetrization, q=0 initialization and PW16/PW64/PW96 cutoffs are retained. The existing Coulomb-phase convention is not silently modified. Generated cache bytes were checked against the previous generator and again through the installed libCATS.
