#include "CATS3D_Spherical.h"
#include "CATSconstants.h"
#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cmath>
#include <fstream>
#include <gsl/gsl_errno.h>
#include <gsl/gsl_sf_coulomb.h>
#include <gsl/gsl_sf_gamma.h>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <thread>
#include <vector>
namespace {
constexpr int NR = 80, NU = 128, NQ = 701, LM = 16, PW = 96;
const double pi = acos(-1.);
void gauss(int n, std::vector<double> &x, std::vector<double> &w) {
    x.resize(n);
    w.resize(n);
    for (int i = 0; i < (n + 1) / 2; i++) {
        double a = cos(pi * (i + .75) / (n + .5)), dp = 0;
        for (int it = 0; it < 60; it++) {
            double p0 = 1, p1 = a;
            for (int l = 2; l <= n; l++) {
                double p2 = ((2 * l - 1) * a * p1 - (l - 1) * p0) / l;
                p0 = p1;
                p1 = p2;
            }
            dp = n * (a * p1 - p0) / (a * a - 1);
            double b = a - p1 / dp;
            if (fabs(a - b) < 1e-15) {
                a = b;
                break;
            }
            a = b;
        }
        x[i] = -a;
        x[n - 1 - i] = a;
        w[i] = w[n - 1 - i] = 2 / ((1 - a * a) * dp * dp);
    }
}
double Fstable(int l, double eta, double rho) {
    if (l <= rho + 12) {
        double f = 0, over = 0;
        int status = gsl_sf_coulomb_wave_F_array(l, 0, eta, rho, &f, &over);
        if (std::isfinite(f) && over == 0 && status == 0)
            return f;
    }
    gsl_sf_result lg, arg;
    gsl_sf_lngamma_complex_e(l + 1, eta, &lg, &arg);
    long double logc = l * logl(2.L) - acosl(-1.L) * eta / 2 + lg.val - lgammal(2 * l + 2), t0 = 1,
                t1 = (long double)eta * rho / (l + 1), sum = t0 + t1;
    int tiny = 0;
    for (int n = 2; n < 2000; n++) {
        long double t = (2 * (long double)eta * rho * t1 - (long double)rho * rho * t0) /
                        (n * (n + 2.L * l + 1));
        sum += t;
        t0 = t1;
        t1 = t;
        if (fabsl(t) < 1e-24L * std::max(fabsl(sum), 1e-100L))
            tiny++;
        else
            tiny = 0;
        if (tiny >= 8)
            break;
    }
    return (double)(expl(logc + (l + 1) * logl(rho)) * sum);
}
} // namespace
void CATS3D_Spherical::BuildKernelCaches(const std::string &dir) {
    gsl_set_error_handler_off();
    std::vector<double> r, rw, u, uw;
    gauss(NR, r, rw);
    gauss(NU, u, uw);
    for (auto &v : r)
        v = 40 * (v + 1);
    std::vector<double> P(NU * (PW + 1));
    for (int i = 0; i < NU; i++) {
        P[i * (PW + 1)] = 1;
        P[i * (PW + 1) + 1] = u[i];
        for (int l = 2; l <= PW; l++)
            P[i * (PW + 1) + l] =
                ((2 * l - 1) * u[i] * P[i * (PW + 1) + l - 1] - (l - 1) * P[i * (PW + 1) + l - 2]) /
                l;
    }
    std::vector<double> K[3];
    for (auto &v : K) {
        v.assign(size_t(NQ) * NR * 9, 0);
        for (int j = 0; j < NR; j++)
            v[j * 9] = -2;
    }
    std::atomic<int> next{1};
    std::atomic<int> bad{0};
    auto start = std::chrono::steady_clock::now();
    auto work = [&]() {
        int iq;
        while ((iq = next++) < NQ) {
            double q = .5 * iq, k = q / 2, eta = .5 * Mass_Pic * AlphaFS / k;
            for (int j = 0; j < NR; j++) {
                double kr = k * r[j] * FmToNu, fac[PW + 1]{};
                for (int l = 0; l <= PW; l += 2) {
                    double f = Fstable(l, eta, kr);
                    if (!std::isfinite(f))
                        bad++;
                    fac[l] = (2 * l + 1) * (l % 4 == 0 ? 1 : -1) * f / kr;
                }
                for (int i = 0; i < NU; i++) {
                    double amp[3] = {};
                    for (int l = 0; l <= PW; l += 2) {
                        double v = fac[l] * P[i * (PW + 1) + l];
                        if (l <= 16)
                            amp[0] += v;
                        if (l <= 64)
                            amp[1] += v;
                        amp[2] += v;
                    }
                    for (int a = 0; a < 3; a++) {
                        double W = 2 * amp[a] * amp[a] - 1;
                        if (!std::isfinite(W))
                            bad++;
                        for (int L = 0; L <= LM; L += 2)
                            K[a][(size_t(iq) * NR + j) * 9 + L / 2] +=
                                uw[i] * W * P[i * (PW + 1) + L];
                    }
                }
            }
            if (iq % 100 == 0)
                std::cerr << "q=" << q << " MeV, elapsed="
                          << std::chrono::duration<double>(std::chrono::steady_clock::now() - start)
                                 .count()
                          << " s\n";
        }
    };
    std::vector<std::thread> threads;
    for (int i = 0; i < 3; i++)
        threads.emplace_back(work);
    for (auto &t : threads)
        t.join();
    if (bad) {
        std::cerr << "NONFINITE " << bad << "\n";
        throw std::runtime_error("Nonfinite kernel value");
    }
    int cuts[] = {16, 64, 96};
    for (int a = 0; a < 3; a++) {
        std::ofstream o(dir + "/kernel_PW" + std::to_string(cuts[a]) + ".bin", std::ios::binary);
        o.write((char *)K[a].data(), K[a].size() * sizeof(double));
    }
    std::ofstream a(dir + "/kernel_audit.json");
    a << "{\"nonfinite\":" << bad
      << ",\"q_points\":701,\"q_step_MeV\":0.5,\"r_nodes\":80,\"r_max_fm\":80,\"angular_quadrature_"
         "nodes\":128,\"kernel_Lmax\":16,\"wavefunction_partial_waves\":[16,64,96]}\n";
    std::cerr << "COMPLETE\n";
    return;
}
