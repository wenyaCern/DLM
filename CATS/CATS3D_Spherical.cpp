#include "CATS3D_Spherical.h"
#include "CATS3D_LCMSBoost.h"
#include "DLM_Random.h"
#include "DLM_Source.h"
#include <TFile.h>
#include <TString.h>
#include <TTree.h>
#include <TVector3.h>
#ifdef __APPLE__
#include <Accelerate/Accelerate.h>
#else
#include <gsl/gsl_cblas.h>
#endif
#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <iostream>
#include <memory>
#include <stdexcept>
#include <thread>
#include <vector>
struct ResonanceLoaderConfig {
    TString ResonancePRFileName, ResonanceRRFileName;
    TString ResonancePRTreeName = "EPOS_PrimReson_LCMS", ResonanceRRTreeName = "EPOS_Reson_LCMS";
    double ResonanceWeight1 = .8, ResonanceWeight2 = .8, ResonanceDefaultTauFm = 5.;
    unsigned ResonanceMaxPairs = 0;
};
namespace {

bool HasBranch(TTree *tree, const char *name) { return tree && tree->GetBranch(name); }

void RequireBranch(TTree *tree, const char *name) {
    if (!HasBranch(tree, name)) {
        throw std::runtime_error(Form("LoadCATS3DResonanceSource: missing branch '%s'", name));
    }
}

unsigned LoadResonancePR(DLM_CleverReso3D &source, const ResonanceLoaderConfig &cfg,
                         const TString &fileName, const TString &treeName) {
    TFile fin(fileName, "READ");
    if (fin.IsZombie()) {
        throw std::runtime_error(Form("LoadResonancePR: cannot open '%s'", fileName.Data()));
    }

    TTree *tree = dynamic_cast<TTree *>(fin.Get(treeName));
    if (!tree) {
        throw std::runtime_error(Form("LoadResonancePR: missing TTree '%s'", treeName.Data()));
    }

    const char *needed[] = {"mother_pdg2",
                            "motherInDaughterLCMS_pOut2",
                            "motherInDaughterLCMS_pSide2",
                            "motherInDaughterLCMS_pLong2",
                            "m2",
                            "oS_dot_oD",
                            "sS_dot_oD",
                            "oS_dot_sD",
                            "sS_dot_sD",
                            "longScale"};
    for (const char *branch : needed)
        RequireBranch(tree, branch);

    std::vector<int> *motherPdg2 = nullptr;
    std::vector<double> *pOut2 = nullptr;
    std::vector<double> *pSide2 = nullptr;
    std::vector<double> *pLong2 = nullptr;
    std::vector<double> *m2 = nullptr;
    std::vector<double> *oS_dot_oD = nullptr;
    std::vector<double> *sS_dot_oD = nullptr;
    std::vector<double> *oS_dot_sD = nullptr;
    std::vector<double> *sS_dot_sD = nullptr;
    std::vector<double> *longScale = nullptr;

    tree->SetBranchAddress("mother_pdg2", &motherPdg2);
    tree->SetBranchAddress("motherInDaughterLCMS_pOut2", &pOut2);
    tree->SetBranchAddress("motherInDaughterLCMS_pSide2", &pSide2);
    tree->SetBranchAddress("motherInDaughterLCMS_pLong2", &pLong2);
    tree->SetBranchAddress("m2", &m2);
    tree->SetBranchAddress("oS_dot_oD", &oS_dot_oD);
    tree->SetBranchAddress("sS_dot_oD", &sS_dot_oD);
    tree->SetBranchAddress("oS_dot_sD", &oS_dot_sD);
    tree->SetBranchAddress("sS_dot_sD", &sS_dot_sD);
    tree->SetBranchAddress("longScale", &longScale);

    unsigned loaded = 0;
    const Long64_t nEntries = tree->GetEntries();

    for (Long64_t iEntry = 0; iEntry < nEntries; ++iEntry) {
        tree->GetEntry(iEntry);
        if (!motherPdg2 || !pOut2 || !pSide2 || !pLong2 || !m2 || !oS_dot_oD || !sS_dot_oD ||
            !oS_dot_sD || !sS_dot_sD || !longScale)
            continue;

        const size_t nPairs =
            std::min({motherPdg2->size(), pOut2->size(), pSide2->size(), pLong2->size(), m2->size(),
                      oS_dot_oD->size(), sS_dot_oD->size(), oS_dot_sD->size(), sS_dot_sD->size(),
                      longScale->size()});

        for (size_t iPair = 0; iPair < nPairs; ++iPair) {
            source.AddBGT_PR(TVector3(pOut2->at(iPair), pSide2->at(iPair), pLong2->at(iPair)),
                             m2->at(iPair), cfg.ResonanceDefaultTauFm, oS_dot_oD->at(iPair),
                             sS_dot_oD->at(iPair), oS_dot_sD->at(iPair), sS_dot_sD->at(iPair),
                             longScale->at(iPair));
            ++loaded;
            if (cfg.ResonanceMaxPairs && loaded >= cfg.ResonanceMaxPairs)
                return loaded;
        }
    }

    return loaded;
}

unsigned LoadResonanceRR(DLM_CleverReso3D &source, const ResonanceLoaderConfig &cfg,
                         const TString &fileName, const TString &treeName) {
    TFile fin(fileName, "READ");
    if (fin.IsZombie()) {
        throw std::runtime_error(Form("LoadResonanceRR: cannot open '%s'", fileName.Data()));
    }

    TTree *tree = dynamic_cast<TTree *>(fin.Get(treeName));
    if (!tree) {
        throw std::runtime_error(Form("LoadResonanceRR: missing TTree '%s'", treeName.Data()));
    }

    const char *needed[] = {"mother_pdg1",
                            "motherInDaughterLCMS_pOut1",
                            "motherInDaughterLCMS_pSide1",
                            "motherInDaughterLCMS_pLong1",
                            "m1",
                            "mother_pdg2",
                            "motherInDaughterLCMS_pOut2",
                            "motherInDaughterLCMS_pSide2",
                            "motherInDaughterLCMS_pLong2",
                            "m2",
                            "oS_dot_oD",
                            "sS_dot_oD",
                            "oS_dot_sD",
                            "sS_dot_sD",
                            "longScale"};
    for (const char *branch : needed)
        RequireBranch(tree, branch);

    std::vector<int> *motherPdg1 = nullptr;
    std::vector<double> *pOut1 = nullptr;
    std::vector<double> *pSide1 = nullptr;
    std::vector<double> *pLong1 = nullptr;
    std::vector<double> *m1 = nullptr;
    std::vector<int> *motherPdg2 = nullptr;
    std::vector<double> *pOut2 = nullptr;
    std::vector<double> *pSide2 = nullptr;
    std::vector<double> *pLong2 = nullptr;
    std::vector<double> *m2 = nullptr;
    std::vector<double> *oS_dot_oD = nullptr;
    std::vector<double> *sS_dot_oD = nullptr;
    std::vector<double> *oS_dot_sD = nullptr;
    std::vector<double> *sS_dot_sD = nullptr;
    std::vector<double> *longScale = nullptr;

    tree->SetBranchAddress("mother_pdg1", &motherPdg1);
    tree->SetBranchAddress("motherInDaughterLCMS_pOut1", &pOut1);
    tree->SetBranchAddress("motherInDaughterLCMS_pSide1", &pSide1);
    tree->SetBranchAddress("motherInDaughterLCMS_pLong1", &pLong1);
    tree->SetBranchAddress("m1", &m1);
    tree->SetBranchAddress("mother_pdg2", &motherPdg2);
    tree->SetBranchAddress("motherInDaughterLCMS_pOut2", &pOut2);
    tree->SetBranchAddress("motherInDaughterLCMS_pSide2", &pSide2);
    tree->SetBranchAddress("motherInDaughterLCMS_pLong2", &pLong2);
    tree->SetBranchAddress("m2", &m2);
    tree->SetBranchAddress("oS_dot_oD", &oS_dot_oD);
    tree->SetBranchAddress("sS_dot_oD", &sS_dot_oD);
    tree->SetBranchAddress("oS_dot_sD", &oS_dot_sD);
    tree->SetBranchAddress("sS_dot_sD", &sS_dot_sD);
    tree->SetBranchAddress("longScale", &longScale);

    unsigned loaded = 0;
    const Long64_t nEntries = tree->GetEntries();

    for (Long64_t iEntry = 0; iEntry < nEntries; ++iEntry) {
        tree->GetEntry(iEntry);
        if (!motherPdg1 || !pOut1 || !pSide1 || !pLong1 || !m1 || !motherPdg2 || !pOut2 ||
            !pSide2 || !pLong2 || !m2 || !oS_dot_oD || !sS_dot_oD || !oS_dot_sD || !sS_dot_sD ||
            !longScale)
            continue;

        const size_t nPairs =
            std::min({motherPdg1->size(), pOut1->size(), pSide1->size(), pLong1->size(), m1->size(),
                      motherPdg2->size(), pOut2->size(), pSide2->size(), pLong2->size(), m2->size(),
                      oS_dot_oD->size(), sS_dot_oD->size(), oS_dot_sD->size(), sS_dot_sD->size(),
                      longScale->size()});

        for (size_t iPair = 0; iPair < nPairs; ++iPair) {
            source.AddBGT_RR(TVector3(pOut1->at(iPair), pSide1->at(iPair), pLong1->at(iPair)),
                             m1->at(iPair), cfg.ResonanceDefaultTauFm,
                             TVector3(pOut2->at(iPair), pSide2->at(iPair), pLong2->at(iPair)),
                             m2->at(iPair), cfg.ResonanceDefaultTauFm, oS_dot_oD->at(iPair),
                             sS_dot_oD->at(iPair), oS_dot_sD->at(iPair), sS_dot_sD->at(iPair),
                             longScale->at(iPair));
            ++loaded;
            if (cfg.ResonanceMaxPairs && loaded >= cfg.ResonanceMaxPairs)
                return loaded;
        }
    }

    return loaded;
}

} // namespace

namespace {
struct Harm {
    int l, m, kind;
    double norm;
};
constexpr int LM = 16, NR = 80, NU = 48, NP = 64, NQ = 701, N = 200;
const size_t NN = size_t(N) * N * N;
const double kPi = std::acos(-1.0);
void leg(int n, std::vector<double> &x, std::vector<double> &w) {
    x.resize(n);
    w.resize(n);
    for (int i = 0; i < (n + 1) / 2; i++) {
        double a = std::cos(kPi * (i + .75) / (n + .5)), p = 0, dp = 0;
        for (int it = 0; it < 50; it++) {
            double p0 = 1, p1 = a;
            for (int l = 2; l <= n; l++) {
                double p2 = ((2 * l - 1) * a * p1 - (l - 1) * p0) / l;
                p0 = p1;
                p1 = p2;
            }
            p = p1;
            dp = n * (a * p - p0) / (a * a - 1);
            double b = a - p / dp;
            if (std::abs(a - b) < 1e-14) {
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

} // namespace
struct CATS3D_Spherical::Impl {

    std::string kernelFile;
    ResonanceLoaderConfig sourceInput;
    SourceMode sourceMode = sGaussian;
    static constexpr int LCMS_NU = 96, LCMS_NP = 256;
    std::vector<double> kernelAngularLCMS, radialScaleLCMS, muLCMS, mwLCMS;
    std::array<double, 4> parameters{{8, 7, 8, 0}}, reference{{8, 7, 8, 0}};
    bool fullGaussian = false, halfGaussianGrid = false;
    std::array<double,2> longitudinalCross{{0,0}};
    bool referenceSet = false, initialized = false, ready = false;
    unsigned long mcIterations = 20000000;
    unsigned seed = 117;
    int H = 0;
    std::vector<Harm> hs;
    std::vector<double> K, rr, rw, mu, mw, Ysource, A;
    std::vector<float> Ygrid, interp, lambda, normweights;
    std::vector<double> delta, zstage, ystage, fine;
    std::vector<unsigned short> qindex;
    std::vector<double> response[3];
    double norm = 1;
    double betaT = 0, gammaT = 1, cDeltaTime = 0;
    std::unique_ptr<DLM_CleverReso3D> LoadResonance() const {
        auto source = std::unique_ptr<DLM_CleverReso3D>(new DLM_CleverReso3D());
        source->SetUpReso(0, sourceInput.ResonanceWeight1);
        source->SetUpReso(1, sourceInput.ResonanceWeight2);
        unsigned PR = 0, RR = 0;
        if (sourceInput.ResonanceWeight1 > 0 && sourceInput.ResonanceWeight1 < 1)
            PR = LoadResonancePR(*source, sourceInput, sourceInput.ResonancePRFileName,
                                 sourceInput.ResonancePRTreeName);
        if (sourceInput.ResonanceWeight1 > 0)
            RR = LoadResonanceRR(*source, sourceInput, sourceInput.ResonanceRRFileName,
                                 sourceInput.ResonanceRRTreeName);
        if ((sourceInput.ResonanceWeight1 > 0 && sourceInput.ResonanceWeight1 < 1 && !PR) ||
            (sourceInput.ResonanceWeight1 > 0 && !RR))
            throw std::runtime_error("Empty resonance kinematic input");
        std::cerr << "CATS3D_Spherical: PR=" << PR << " RR=" << RR
                  << " resonance=" << sourceInput.ResonanceWeight1
                  << " ctau=" << sourceInput.ResonanceDefaultTauFm << " fm\n";
        return source;
    }
    struct SourceThrow {
        float x, y, z, refq;
        unsigned base;
        float wr, wu, wp;
    };
    struct ResonanceSampler {
        std::vector<SourceThrow> draws;
        double reference[4];
        long generated = 20000000;
        double effective = 0, acceptedFraction = 0;
        ResonanceSampler(const double *R, const std::vector<double> &rr,
                         const std::vector<double> &mu, const Impl &owner) {
            for (int i = 0; i < 4; i++)
                reference[i] = R[i];
            generated = owner.mcIterations;
            auto source = owner.LoadResonance();
            DLM_Random rng(owner.seed);
            draws.reserve(generated);
            for (long n = 0; n < generated; n++) {
                double a = rng.Gauss(0, 1), b = rng.Gauss(0, 1), c = rng.Gauss(0, 1);
                TVector3 core(std::sqrt(2.) * R[0] * a,
                              std::sqrt(2.) * R[1] * (R[3] * a + std::sqrt(1 - R[3] * R[3]) * b),
                              std::sqrt(2.) * R[2] * c);
                ResoPair3D pair;
                bool external = false;
                bool ok = source->DrawKernelPair(rng, pair, external);
                // Original no-boost resonance sampling; boost is not supported here.
                TVector3 star = ok && external ? source->BuildRstarFromPair(pair, core, rng) : core;
                double r = star.Mag();
                if (r >= 80 || r < 1e-12)
                    continue;
                double u = star.Z() / r, phi = std::atan2(star.Y(), star.X());
                if (phi < 0)
                    phi += 2 * kPi;
                int ir = std::clamp(int(std::upper_bound(rr.begin(), rr.end(), r) - rr.begin()) - 1,
                                    0, NR - 2),
                    iu = std::clamp(int(std::upper_bound(mu.begin(), mu.end(), u) - mu.begin()) - 1,
                                    0, NU - 2);
                double t = phi * NP / (2 * kPi) - .5;
                int ip = int(std::floor(t));
                double wp = t - ip;
                ip = (ip + NP) % NP;
                draws.push_back(
                    {float(core.X()), float(core.Y()), float(core.Z()),
                     float((a * a + b * b + c * c) / 2), unsigned((ir * NU + iu) * NP + ip),
                     float(std::clamp((r - rr[ir]) / (rr[ir + 1] - rr[ir]), 0., 1.)),
                     float(std::clamp((u - mu[iu]) / (mu[iu + 1] - mu[iu]), 0., 1.)), float(wp)});
                if (n % 5000000 == 0)
                    std::cerr << "source proposal draws " << n << "\n";
            }
            acceptedFraction = double(draws.size()) / generated;
            std::cerr << "Source draws prepared " << draws.size()
                      << " acceptedFraction=" << acceptedFraction << "\n";
        }
        void density(const double *p, const std::vector<double> &rr, const std::vector<double> &rw,
                     const std::vector<double> &mw, std::vector<double> &D, double &norm) {
            std::vector<double> prob(NR * NU * NP, 0);
            double sw = 0, sw2 = 0;
            double rho = p[3];
            for (const auto &t : draws) {
                double x = t.x / p[0], y = t.y / p[1], z = t.z / p[2];
                double q = (x * x - 2 * rho * x * y + y * y) / (4 * (1 - rho * rho)) + z * z / 4;
                double w = std::exp(t.refq - q);
                sw += w;
                sw2 += w * w;
                unsigned ip = t.base % NP;
                double wr = t.wr, wu = t.wu, wp = t.wp;
                for (int a = 0; a < 2; a++)
                    for (int b = 0; b < 2; b++) {
                        unsigned at = t.base + a * NU * NP + b * NP;
                        double v = w * (a ? wr : 1 - wr) * (b ? wu : 1 - wu);
                        prob[at] += v * (1 - wp);
                        prob[at + (ip == NP - 1 ? 1 - NP : 1)] += v * wp;
                    }
            }
            effective = sw * sw / sw2;
            norm = sw;
            for (int r = 0; r < NR; r++)
                for (int u = 0; u < NU; u++)
                    for (int v = 0; v < NP; v++)
                        D[(r * NU + u) * NP + v] = prob[(r * NU + u) * NP + v] /
                                                   (mw[u] * 2 * kPi / NP * rw[r] * rr[r] * rr[r]);
        }
    };

    std::unique_ptr<ResonanceSampler> resonance;
    void basis(double u, double phi, std::vector<double> &out) {
        double P[LM + 1][LM + 1]{};
        P[0][0] = 1;
        double s = std::sqrt(std::max(0., 1 - u * u));
        for (int m = 1; m <= LM; m++)
            P[m][m] = -(2 * m - 1) * s * P[m - 1][m - 1];
        for (int m = 0; m < LM; m++)
            P[m + 1][m] = (2 * m + 1) * u * P[m][m];
        for (int m = 0; m <= LM; m++)
            for (int l = m + 2; l <= LM; l++)
                P[l][m] = ((2 * l - 1) * u * P[l - 1][m] - (l + m - 1) * P[l - 2][m]) / (l - m);
        out.resize(hs.size());
        for (size_t h = 0; h < hs.size(); h++) {
            auto a = hs[h];
            out[h] = a.norm * P[a.l][a.m] *
                     (a.kind == 0   ? 1
                      : a.kind == 1 ? std::cos(a.m * phi)
                                    : std::sin(a.m * phi));
        }
    }

    void BuildMomentumGrid() {
        const bool half=fullGaussian&&halfGaussianGrid;
        std::vector<std::thread> ts;
        for (int t = 0; t < 3; t++)
            ts.emplace_back([&, t]() {
                std::vector<double> Y;
                for (int i = t; i < N; i += 3)
                    for (int j = 0; j < N; j++)
                        for (int k = half?N/2:0; k < N; k++) {
                            size_t n = (size_t(i) * N + j) * N + k;
                            double x = -199 + 2 * i, y = -199 + 2 * j, z = -199 + 2 * k, q;
                            if (betaT != 0)
                                x = CATS3D_LCMSBoost::RelativeMomentumToPRF(x, y, z, betaT)[0];
                            q = std::sqrt(x * x + y * y + z * z);
                            basis(z / q, std::atan2(y, x), Y);
                            size_t at=half?(size_t(i)*N+j)*(N/2)+(k-N/2):n;
                            for (int h = 0; h < H; h++)
                                // Full Gaussian uses contiguous harmonics at each q, avoiding
                                // multi-gigabyte strided reads. Legacy layout stays unchanged.
                                Ygrid[fullGaussian?at*H+h:size_t(h)*NN+n] = Y[h];
                            double iq = q * 2;
                            qindex[n] = std::min(NQ - 2, int(iq));interp[n] = iq - qindex[n];
                            if(half){size_t mirror=(size_t(N-1-i)*N+N-1-j)*N+N-1-k;qindex[mirror]=qindex[n];interp[mirror]=interp[n];}
                        }
            });
        for (auto &t : ts) t.join();
    }
    void BuildLCMSWaveFunctionKernel() {
        // r*=a(n) r_LCMS, n*=B n/a. Integrate the unchanged LCMS density.
        // Cache radius is r*, so d^3r_LCMS = r*^2 dr* dOmega_LCMS/a^3.
        // This is the pullback of the kernel, not a rescaling of source radii.
        leg(LCMS_NU, muLCMS, mwLCMS);
        kernelAngularLCMS.resize(LCMS_NU * LCMS_NP * H);
        radialScaleLCMS.resize(LCMS_NU * LCMS_NP);
        std::vector<double> Y;
        for (int u = 0; u < LCMS_NU; ++u)
            for (int p = 0; p < LCMS_NP; ++p) {
                double phi = 2 * kPi * (p + .5) / LCMS_NP;
                double st = std::sqrt(1 - muLCMS[u] * muLCMS[u]);
                double x = gammaT * st * std::cos(phi), y = st * std::sin(phi), z = muLCMS[u];
                double a = std::sqrt(x*x + y*y + z*z);
                radialScaleLCMS[u * LCMS_NP + p] = a;
                basis(z/a, std::atan2(y, x), Y);
                for (int h = 0; h < H; ++h)
                    kernelAngularLCMS[(u * LCMS_NP + p) * H + h] = Y[h] * mwLCMS[u] * 2*kPi/LCMS_NP;
            }
    }
    void Initialize() {
        if (initialized)
            return;
        if (kernelFile.empty())
            throw std::runtime_error("SetKernelFileName before KillTheCat");
        for (int l = 0; l <= LM; l += 2)
            for (int m = 0; m <= l; m += fullGaussian ? 1 : 2) {
                double n = std::sqrt((2 * l + 1) / (4 * kPi) *
                                     std::exp(std::lgamma(l - m + 1) - std::lgamma(l + m + 1))) *
                           (m ? std::sqrt(2.) : 1.);
                hs.push_back({l, m, m ? 1 : 0, n});
                if (m)
                    hs.push_back({l, m, 2, n});
            }
        H = hs.size();
        std::cerr << "Initialize H=" << H << " signed fine grid200^3\n";
        K.resize(size_t(NQ) * NR * 9);
        std::ifstream fk(kernelFile, std::ios::binary);
        fk.read((char *)K.data(), K.size() * sizeof(double));
        if (!fk)
            throw std::runtime_error("Missing radial CATS kernel");
        leg(NR, rr, rw);
        leg(NU, mu, mw);
        for (int r = 0; r < NR; r++) {
            rr[r] = 40 * (rr[r] + 1);
            rw[r] *= 40;
        }
        Ysource.resize(NU * NP * H);
        std::vector<double> Y;
        for (int u = 0; u < NU; u++)
            for (int p = 0; p < NP; p++) {
                basis(mu[u], 2 * kPi * (p + .5) / NP, Y);
                for (int h = 0; h < H; h++)
                    Ysource[(u * NP + p) * H + h] = Y[h] * mw[u] * 2 * kPi / NP;
            }

        Ygrid.resize(size_t(H) * ((fullGaussian&&halfGaussianGrid)?NN/2:NN));
        interp.resize(NN);
        qindex.resize(NN);
        delta.resize(NN);
        zstage.resize(NN);
        ystage.resize(NN);
        fine.resize(NN);
        if (lambda.empty())
            lambda.assign(NN, 1);
        if (normweights.empty())
            normweights.assign(NN, 0);
        BuildMomentumGrid();
        BuildLCMSWaveFunctionKernel();
        initialized = true;
    }
    void Calculate() {
        Initialize();
        for (int i = 0; i < 3; i++) {
            if (!(parameters[i] > 0))
                throw std::invalid_argument("Source radii must be positive");
        }
        if (std::abs(parameters[3]) >= 1)
            throw std::invalid_argument("Source |rho| must be below 1");
        bool any = false, all = true;
        for (int a = 0; a < 3; a++) {
            any |= !response[a].empty();
            all &= !response[a].empty();
        }
        if (any && !all)
            throw std::runtime_error("Supply either all response axes or none");
        if (betaT != 0 && sourceMode != sGaussian)
            throw std::invalid_argument("LCMS wave-function convolution currently supports Gaussian effective 3D sources only");
        const bool lcms = betaT != 0;
        const int nu = lcms ? LCMS_NU : NU, np = lcms ? LCMS_NP : NP;
        const auto &angles = lcms ? muLCMS : mu;
        const auto &weights = lcms ? mwLCMS : mw;
        const double *par = parameters.data();
        const double aOS=par[3], bOL=longitudinalCross[0], cSL=longitudinalCross[1];
        const double determinant=1+2*aOS*bOL*cSL-aOS*aOS-bOL*bOL-cSL*cSL;
        if(fullGaussian && (sourceMode!=sGaussian || betaT!=0 || !(determinant>1e-8) || std::abs(bOL)>=1 || std::abs(cSL)>=1))
            throw std::invalid_argument("Full Gaussian covariance must be positive definite; Gaussian no-boost only");
        std::vector<double> D(NR * nu * np), S(NR * H, 0);
        A.assign(NQ * H, 0);
        double normS = 0;
        if (sourceMode == sResonance) {
            if (!resonance)
                resonance.reset(
                    new ResonanceSampler(referenceSet ? reference.data() : par, rr, mu, *this));
            resonance->density(par, rr, rw, mw, D, normS);
        } else {
            double rho = par[3];
            for (int r = 0; r < NR; r++)
                for (int u = 0; u < nu; u++)
                    for (int p = 0; p < np; p++) {
                        double phi = 2 * kPi * (p + .5) / np, st = std::sqrt(1 - angles[u] * angles[u]),
                               x = rr[r] * st * std::cos(phi) / par[0],
                               y = rr[r] * st * std::sin(phi) / par[1], z = rr[r] * angles[u] / par[2];
                        double a = lcms ? radialScaleLCMS[u * np + p] : 1.;
                        if (lcms) {
                            x /= a; y /= a; z /= a;
                            // Inverse sampling map for r*=B(r-beta*cDeltaTime):
                            // evaluate the unchanged LCMS density at r=B^-1 r*+beta*cDeltaTime.
                            x += betaT * cDeltaTime / par[0];
                        }

                        double v = std::exp(
                            -(x * x - 2 * rho * x * y + y * y) / (4 * (1 - rho * rho)) - z * z / 4);
                        if(fullGaussian) {
                            const double quadratic=(1-cSL*cSL)*x*x+(1-bOL*bOL)*y*y+(1-aOS*aOS)*z*z
                                +2*(bOL*cSL-aOS)*x*y+2*(aOS*cSL-bOL)*x*z+2*(aOS*bOL-cSL)*y*z;
                            v=std::exp(-quadratic/(4*determinant));
                        }
                        if (lcms)
                            v /= a*a*a; // LCMS volume measure on cached PRF radial nodes.

                        D[(r * nu + u) * np + p] = v;
                        normS += v * weights[u] * 2 * kPi / np * rw[r] * rr[r] * rr[r];
                    }
        }
        cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasNoTrans, NR, H, nu * np, 1., D.data(),
                    nu * np, lcms ? kernelAngularLCMS.data() : Ysource.data(), H, 0., S.data(), H);
        for (int r = 0; r < NR; r++)
            for (int h = 0; h < H; h++)
                S[r * H + h] *= 2 * kPi * rw[r] * rr[r] * rr[r] / normS;
        for (int q = 0; q < NQ; q++)
            for (int r = 0; r < NR; r++)
                for (int h = 0; h < H; h++)
                    A[q * H + h] += K[(size_t(q) * NR + r) * 9 + hs[h].l / 2] * S[r * H + h];
        const bool half=fullGaussian&&halfGaussianGrid;
        const size_t count=half?NN/2:NN;
        std::vector<std::thread> ts;
        for (int t = 0; t < 3; t++)
            ts.emplace_back([&, t]() {
                size_t lo = count * t / 3, hi = count * (t + 1) / 3;
                for (size_t at = lo; at < hi; at++) {
                    size_t n=at,mirror=at;
                    if(half){int i=at/(N*(N/2)),j=(at/(N/2))%N,k=at%(N/2)+N/2;n=(size_t(i)*N+j)*N+k;mirror=(size_t(N-1-i)*N+N-1-j)*N+N-1-k;}
                    int q=qindex[n];double w=interp[n],v=0;
                    for (int h = 0; h < H; h++)
                        v += ((1-w)*A[q*H+h]+w*A[(q+1)*H+h])*Ygrid[fullGaussian?at*H+h:size_t(h)*NN+n];
                    delta[n]=v*lambda[n];
                    if(half)delta[mirror]=v*lambda[mirror];
                }
            });
        for (auto &t : ts) t.join();
        if (response[0].empty()) {
            fine = delta;
        } else {
            cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasNoTrans, N * N, N, N, 1, delta.data(), N,
                        response[2].data(), N, 0, zstage.data(), N);
            for (int i = 0; i < N; i++)
                cblas_dgemm(CblasRowMajor, CblasTrans, CblasNoTrans, N, N, N, 1, response[1].data(),
                            N, zstage.data() + size_t(i) * N * N, N, 0,
                            ystage.data() + size_t(i) * N * N, N);
            cblas_dgemm(CblasRowMajor, CblasTrans, CblasNoTrans, N, N * N, N, 1, response[0].data(),
                        N, ystage.data(), N * N, 0, fine.data(), N * N);
        }
        norm = 1;
        for (size_t n = 0; n < NN; n++)
            norm += fine[n] * normweights[n];
        ready = true;
    }
    void RequireReady() const {
        if (!ready)
            throw std::logic_error("Call KillTheCat after changing configuration");
    }
};
CATS3D_Spherical::CATS3D_Spherical() : impl(new Impl()) {}
CATS3D_Spherical::~CATS3D_Spherical() = default;
void CATS3D_Spherical::SetKernelFileName(const std::string &p) {
    if (impl->initialized && p != impl->kernelFile)
        throw std::logic_error("Kernel cannot be changed after grid initialization");
    impl->kernelFile = p;
    impl->ready = false;
}
void CATS3D_Spherical::SetSourceMode(SourceMode m) {
    if (m != sGaussian && m != sResonance)
        throw std::invalid_argument("Unknown source mode");
    impl->sourceMode = m;
    impl->ready = false;
}
void CATS3D_Spherical::SetAnaSource(double a, double b, double c, double d) {
    impl->parameters = {{a, b, c, d}};
    impl->ready = false;
}
void CATS3D_Spherical::SetGaussianCrossTerms(double rhoOL,double rhoSL) {
    if(!std::isfinite(rhoOL)||!std::isfinite(rhoSL)||std::abs(rhoOL)>=1||std::abs(rhoSL)>=1)
        throw std::invalid_argument("Gaussian correlations must be finite and within (-1,1)");
    if(impl->sourceMode!=sGaussian || impl->betaT!=0)
        throw std::invalid_argument("Full Gaussian cross terms currently require no boost");
    if(!impl->fullGaussian && impl->initialized)
        throw std::logic_error("Enable Gaussian cross terms before first KillTheCat");
    impl->fullGaussian=true;impl->longitudinalCross={{rhoOL,rhoSL}};impl->ready=false;
}
void CATS3D_Spherical::SetGaussianMomentumHalfCache(bool enabled) {
    if(enabled==impl->halfGaussianGrid)return;
    if(impl->initialized)throw std::logic_error("Configure momentum cache before first KillTheCat");
    if(enabled&&(impl->sourceMode!=sGaussian||impl->betaT!=0))throw std::invalid_argument("Half cache currently requires Gaussian no-boost");
    impl->halfGaussianGrid=enabled;
}
void CATS3D_Spherical::SetAnaSource(unsigned i, double v) {
    if (i >= 4)
        throw std::out_of_range("Source parameter index");
    impl->parameters[i] = v;
    impl->ready = false;
}
double CATS3D_Spherical::GetAnaSourcePar(unsigned i) const { return impl->parameters.at(i); }
void CATS3D_Spherical::SetSourceReferenceParameters(double a, double b, double c, double d) {
    if (!(a > 0 && b > 0 && c > 0 && std::abs(d) < 1))
        throw std::invalid_argument("Invalid proposal parameters");
    impl->reference = {{a, b, c, d}};
    impl->referenceSet = true;
    impl->resonance.reset();
    impl->ready = false;
}
void CATS3D_Spherical::SetResonanceInputFiles(const std::string &a, const std::string &b,
                                              const std::string &ta, const std::string &tb) {
    impl->sourceInput.ResonancePRFileName = a.c_str();
    impl->sourceInput.ResonanceRRFileName = b.c_str();
    impl->sourceInput.ResonancePRTreeName = ta.c_str();
    impl->sourceInput.ResonanceRRTreeName = tb.c_str();
    impl->resonance.reset();
    impl->ready = false;
}
void CATS3D_Spherical::SetResonanceFraction(double v) {
    if (v < 0 || v > 1 || !std::isfinite(v))
        throw std::invalid_argument("Resonance fraction must be in [0,1]");
    impl->sourceInput.ResonanceWeight1 = impl->sourceInput.ResonanceWeight2 = v;
    impl->resonance.reset();
    impl->ready = false;
}
void CATS3D_Spherical::SetResonanceMeanCtau(double v) {
    if (!(v >= 0 && std::isfinite(v)))
        throw std::invalid_argument("Invalid ctau");
    impl->sourceInput.ResonanceDefaultTauFm = v;
    impl->resonance.reset();
    impl->ready = false;
}
void CATS3D_Spherical::SetSourceMcIterations(unsigned long n) {
    if (!n)
        throw std::invalid_argument("Source MC count must be nonzero");
    impl->mcIterations = n;
    impl->resonance.reset();
    impl->ready = false;
}
void CATS3D_Spherical::SetSourceSeed(unsigned n) {
    impl->seed = n;
    impl->resonance.reset();
    impl->ready = false;
}
void CATS3D_Spherical::SetTransverseBoost(double beta) {
    double gamma = CATS3D_LCMSBoost::Gamma(beta);
    if (beta < 0)
        throw std::invalid_argument("OSL transverse beta must satisfy 0<=betaT<1");
    if (beta == impl->betaT)
        return;
    impl->betaT = beta;
    impl->gammaT = gamma;
    impl->resonance.reset();
    impl->ready = false;
    if (impl->initialized) {
        impl->BuildMomentumGrid();
        impl->BuildLCMSWaveFunctionKernel();
    }
}
double CATS3D_Spherical::GetTransverseBoost() const { return impl->betaT; }
void CATS3D_Spherical::SetRelativeEmissionTime(double value) {
    if (!std::isfinite(value))
        throw std::invalid_argument("Fixed cDeltaTime must be finite");
    impl->cDeltaTime = value;
    impl->ready = false;
}
double CATS3D_Spherical::GetRelativeEmissionTime() const { return impl->cDeltaTime; }
void CATS3D_Spherical::SetLambdaGrid(const std::vector<float> &v) {
    if (v.size() != NN)
        throw std::invalid_argument("Lambda grid must contain 200^3 cells");
    impl->lambda = v;
    impl->ready = false;
}
void CATS3D_Spherical::SetResponseMatrix(unsigned a, const std::vector<double> &v) {
    if (a >= 3 || v.size() != N * N)
        throw std::invalid_argument("Response must be 200x200, axis0..2");
    impl->response[a] = v;
    impl->ready = false;
}
void CATS3D_Spherical::SetNormalizationWeights(const std::vector<float> &v) {
    if (v.size() != NN)
        throw std::invalid_argument("Normalization grid must contain 200^3 cells");
    impl->normweights = v;
    impl->ready = false;
}
void CATS3D_Spherical::KillTheCat() {
    impl->ready = false;
    impl->Calculate();
}
double CATS3D_Spherical::GetCorrFun(unsigned i, unsigned j, unsigned k) const {
    impl->RequireReady();
    if (i >= N || j >= N || k >= N)
        throw std::out_of_range("q bin index");
    return (1 + impl->fine[(size_t(i) * N + j) * N + k]) / impl->norm;
}
double CATS3D_Spherical::GetCorrFun(int i, int j, int k) const {
    if (i < 0 || j < 0 || k < 0)
        throw std::out_of_range("q bin index");
    return GetCorrFun(unsigned(i), unsigned(j), unsigned(k));
}
double CATS3D_Spherical::GetCorrFun(double x, double y, double z) const {
    impl->RequireReady();
    double q[] = {x, y, z}, w[3];
    int idx[3];
    for (int a = 0; a < 3; a++) {
        double t = std::clamp((q[a] + 199) / 2, 0., 198.999999999);
        idx[a] = int(t);
        w[a] = t - idx[a];
    }
    double v = 0;
    for (int m = 0; m < 8; m++) {
        int i = idx[0] + (m & 1 ? 1 : 0), j = idx[1] + (m & 2 ? 1 : 0),
            k = idx[2] + (m & 4 ? 1 : 0);
        double wt =
            (m & 1 ? w[0] : 1 - w[0]) * (m & 2 ? w[1] : 1 - w[1]) * (m & 4 ? w[2] : 1 - w[2]);
        v += wt * impl->fine[(size_t(i) * N + j) * N + k];
    }
    return (1 + v) / impl->norm;
}
double CATS3D_Spherical::GetCoreCorrFun(double x, double y, double z) const {
    impl->RequireReady();
    if (impl->betaT != 0)
        x = CATS3D_LCMSBoost::RelativeMomentumToPRF(x, y, z, impl->betaT)[0];
    double q = std::sqrt(x * x + y * y + z * z);
    if (q == 0)
        return 0;
    std::vector<double> Y;
    impl->basis(z / q, std::atan2(y, x), Y);
    double t = std::clamp(q * 2, 0., 699.999999999), w = t - int(t), v = 0;
    for (int h = 0; h < impl->H; h++)
        v += ((1 - w) * impl->A[int(t) * impl->H + h] + w * impl->A[(int(t) + 1) * impl->H + h]) *
             Y[h];
    return 1 + v;
}
const std::vector<double> &CATS3D_Spherical::GetSmearedDeltaGrid() const {
    impl->RequireReady();
    return impl->fine;
}
double CATS3D_Spherical::GetNormalization() const {
    impl->RequireReady();
    return impl->norm;
}
double CATS3D_Spherical::GetSourceEffectiveSampleCount() const {
    return impl->resonance ? impl->resonance->effective : 0;
}
double CATS3D_Spherical::GetSourceProposalAcceptance() const {
    return impl->resonance ? impl->resonance->acceptedFraction : 1;
}
