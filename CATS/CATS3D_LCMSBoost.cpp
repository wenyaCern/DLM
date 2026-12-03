#include "CATS3D_LCMSBoost.h"
#include <cmath>
#include <stdexcept>

double CATS3D_LCMSBoost::Gamma(double beta) {
    if (!std::isfinite(beta) || std::abs(beta) >= 1)
        throw std::invalid_argument("Boost requires finite |betaT|<1");
    return 1 / std::sqrt(1 - beta * beta);
}
CATS3D_LCMSBoost::FourVector CATS3D_LCMSBoost::ToPRF(const FourVector &x, double beta) {
    double gamma = Gamma(beta);
    if (beta == 0)
        return x;
    return {{gamma * (x[0] - beta * x[1]), gamma * (x[1] - beta * x[0]), x[2], x[3]}};
}
CATS3D_LCMSBoost::FourVector CATS3D_LCMSBoost::ToLCMS(const FourVector &x, double beta) {
    return ToPRF(x, -beta);
}
std::array<double, 3> CATS3D_LCMSBoost::RelativeMomentumToPRF(double qo, double qs, double ql,
                                                              double beta) {
    double gamma = Gamma(beta);
    if (beta == 0)
        return {{qo, qs, ql}};
    return {{qo / gamma, qs, ql}};
}
CATS3D_LCMSBoost::FourVector CATS3D_LCMSBoost::MotherFlight(const std::array<double, 3> &p,
                                                            double mass, double proper) {
    if (!(mass > 0) || !(proper >= 0) || !std::isfinite(mass) || !std::isfinite(proper))
        throw std::invalid_argument("Invalid mother flight mass/proper ctau");
    double energy = std::sqrt(mass * mass + p[0] * p[0] + p[1] * p[1] + p[2] * p[2]);
    return {
        {energy / mass * proper, p[0] / mass * proper, p[1] / mass * proper, p[2] / mass * proper}};
}
