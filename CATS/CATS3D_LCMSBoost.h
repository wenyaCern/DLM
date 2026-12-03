#ifndef CATS3D_LCMSBOOST_H
#define CATS3D_LCMSBOOST_H
#include <array>

// Independent Lorentz transformations along the OSL out direction.
// Four-vector order: (time/energy, out, side, long). Use c=1 and consistent units.
class CATS3D_LCMSBoost {
  public:
    using FourVector = std::array<double, 4>;
    static double Gamma(double betaT);
    static FourVector ToPRF(const FourVector &lcms, double betaT);
    static FourVector ToLCMS(const FourVector &prf, double betaT);
    // Identical on-shell particles: q0_LCMS=betaT*qout_LCMS, q0_PRF=0.
    static std::array<double, 3> RelativeMomentumToPRF(double qout, double qside, double qlong,
                                                       double betaT);
    // Mother flight four-displacement from momentum, mass and sampled proper c*tau.
    static FourVector MotherFlight(const std::array<double, 3> &momentum, double mass,
                                   double properCtau);
};
#endif
