add_executable(fit_CATS3D_Spherical fit_CATS3D_Spherical.cpp)
configure_spherical_target(fit_CATS3D_Spherical)

# Gaussian fits with native hSE/hME binning and a fresh baseline pre-fit.
add_executable(fit_CATS3D_Spherical_rawCounts raw_counts/fit_CATS3D_Spherical.cpp)
configure_spherical_target(fit_CATS3D_Spherical_rawCounts)
