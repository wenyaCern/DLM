// ROOT/Minuit adapter. All source convolution and response application are
// performed by CATS3D_Spherical::KillTheCat(); Data and baseline stay here.
#include "CATS3D_Spherical.h"
#include <TFile.h>
#include <TH1.h>
#include <TH2.h>
#include <TH3.h>
#include <TH3F.h>
#include <TMinuit.h>
#include <TNamed.h>
#include <TParameter.h>
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>
#include <thread>
#include <vector>
#ifndef CATS_REPOSITORY_ROOT
#define CATS_REPOSITORY_ROOT "."
#endif

constexpr int N = 200;
const size_t NN = size_t(N) * N * N;
struct FitCell {
    int index[8];
    double w[8], same, mixed, background;
    int cell;
    bool fit;
};

struct Model {
    CATS3D_Spherical kitty;
    std::string dir;
    double exposure, norm = 1;
    int calls = 0;
    std::vector<double> response[3], coarseValues;
    std::vector<FitCell> points;
    std::chrono::steady_clock::time_point start;
    TH3 *data;
    TFile *input;
    Model(std::string d, double longLived, bool resonanceMode) : dir(d) {
        start = std::chrono::steady_clock::now();
        input = new TFile((dir + "/inputs.root").c_str());
        data = input->Get<TH3>("data");
        auto *same = input->Get<TH3>("same");
        auto *mixed = input->Get<TH3>("mixed");
        auto *bg = input->Get<TH3>("background_at_mean");
        TH3 *means[] = {input->Get<TH3>("meanout"), input->Get<TH3>("meanside"),
                        input->Get<TH3>("meanlong")};
        auto *lh = input->Get<TH1>("lambda_gen");
        exposure = input->Get<TParameter<double>>("exposure")->GetVal();
        const char *names[] = {"out", "side", "long"};
        double recoWeight[3][N];
        for (int a = 0; a < 3; a++) {
            auto *h = input->Get<TH2>((std::string("response") + names[a]).c_str());
            response[a].resize(N * N);
            for (int j = 0; j < N; j++) {
                double total = 0;
                for (int i = 0; i < N + 2; i++)
                    total += h->GetBinContent(i, j + 1);
                recoWeight[a][j] = total;
                for (int i = 0; i < N; i++)
                    response[a][i * N + j] = h->GetBinContent(i + 1, j + 1) / total;
            }
            for (int c = 0; c < 20; c++) {
                double tot = 0;
                for (int j = 10 * c; j < 10 * c + 10; j++)
                    tot += recoWeight[a][j];
                for (int j = 10 * c; j < 10 * c + 10; j++)
                    recoWeight[a][j] /= tot;
            }
        }
        for (int i = 1; i <= 20; i++)
            for (int j = 1; j <= 20; j++)
                for (int k = 1; k <= 20; k++) {
                    FitCell p{};
                    p.same = same->GetBinContent(i, j, k);
                    p.mixed = mixed->GetBinContent(i, j, k);
                    p.background = bg->GetBinContent(i, j, k);
                    p.cell = data->GetBin(i, j, k);
                    p.fit = std::abs(data->GetXaxis()->GetBinCenter(i)) < .2 &&
                            std::abs(data->GetYaxis()->GetBinCenter(j)) < .2 &&
                            std::abs(data->GetZaxis()->GetBinCenter(k)) < .2;
                    double q[3];
                    int idx[3];
                    double w[3];
                    for (int a = 0; a < 3; a++) {
                        q[a] = means[a]->GetBinContent(i, j, k);
                        double t = std::clamp((q[a] + .199) / .002, 0., 198.999999999);
                        idx[a] = int(t);
                        w[a] = t - idx[a];
                    }
                    for (int mask = 0; mask < 8; mask++) {
                        int x = idx[0] + (mask & 1 ? 1 : 0), y = idx[1] + (mask & 2 ? 1 : 0),
                            z = idx[2] + (mask & 4 ? 1 : 0);
                        p.index[mask] = (x * N + y) * N + z;
                        p.w[mask] = (mask & 1 ? w[0] : 1 - w[0]) * (mask & 2 ? w[1] : 1 - w[1]) *
                                    (mask & 4 ? w[2] : 1 - w[2]);
                    }
                    points.push_back(p);
                }
        coarseValues.resize(points.size());
        std::vector<float> lambda(NN), normweights(NN, 0);
        int normbins = 0;
        for (int i = 0; i < 20; i++)
            for (int j = 0; j < 20; j++)
                for (int k = 0; k < 20; k++) {
                    double x = std::abs(-.19 + .02 * i), y = std::abs(-.19 + .02 * j),
                           z = std::abs(-.19 + .02 * k), q = std::sqrt(x * x + y * y + z * z);
                    if (q >= .12 && q < .18 && y > x + .04)
                        normbins++;
                }
        std::vector<std::thread> ts;
        for (int t = 0; t < 3; t++)
            ts.emplace_back([&, t]() {
                for (int i = t; i < N; i += 3)
                    for (int j = 0; j < N; j++)
                        for (int k = 0; k < N; k++) {
                            size_t n = (size_t(i) * N + j) * N + k;
                            double x = -199 + 2 * i, y = -199 + 2 * j, z = -199 + 2 * k,
                                   q = std::sqrt(x * x + y * y + z * z);
                            double ks = q * .0005;
                            int lb = lh->FindFixBin(ks);
                            lb = std::clamp(lb, 1, lh->GetNbinsX());
                            int l2 = ks < lh->GetBinCenter(lb) ? lb - 1 : lb + 1;
                            l2 = std::clamp(l2, 1, lh->GetNbinsX());
                            double val = lh->GetBinContent(lb);
                            if (l2 != lb)
                                val += (lh->GetBinContent(l2) - val) * (ks - lh->GetBinCenter(lb)) /
                                       (lh->GetBinCenter(l2) - lh->GetBinCenter(lb));
                            lambda[n] = val * std::pow(1 - longLived, 2);
                            double X = std::abs(-.19 + .02 * (i / 10)),
                                   Yc = std::abs(-.19 + .02 * (j / 10)),
                                   Z = std::abs(-.19 + .02 * (k / 10)),
                                   Q = std::sqrt(X * X + Yc * Yc + Z * Z);
                            if (Q >= .12 && Q < .18 && Yc > X + .04)
                                normweights[n] = recoWeight[0][i] * recoWeight[1][j] *
                                                 recoWeight[2][k] / normbins;
                        }
            });
        for (auto &t : ts)
            t.join();
        std::cerr << "Model initialized seconds=" << seconds() << "\n";
        kitty.SetKernelFileName(dir + "/radial_wavefunction_legendre.bin");
        kitty.SetSourceMode(resonanceMode ? CATS3D_Spherical::sResonance
                                          : CATS3D_Spherical::sGaussian);
        kitty.SetLambdaGrid(lambda);
        kitty.SetNormalizationWeights(normweights);
        for (unsigned a = 0; a < 3; a++)
            kitty.SetResponseMatrix(a, response[a]);
        if (resonanceMode) {
            kitty.SetResonanceFraction(.8);
            kitty.SetResonanceMeanCtau(5);
            kitty.SetSourceMcIterations(20000000);
            kitty.SetSourceSeed(117);
            const std::string inputBase =
                std::string(CATS_REPOSITORY_ROOT) + "/CATS_3D/inputs/EPOS_data/";
            const char *prOverride = std::getenv("CATS3D_RESO_PR");
            const char *rrOverride = std::getenv("CATS3D_RESO_RR");
            kitty.SetResonanceInputFiles(prOverride ? prOverride : inputBase + "resonance_PR.root",
                                         rrOverride ? rrOverride : inputBase + "resonance_RR.root");
            std::ifstream seed(dir + "/gaussian_seed.txt");
            double p[4];
            for (auto &v : p)
                if (!(seed >> v))
                    throw std::runtime_error("Missing Gaussian reference seed");
            kitty.SetSourceReferenceParameters(p[0], p[1], p[2], p[3]);
        }
    }

    double seconds() {
        return std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
    }
    double evaluate(const double *par) {
        calls++;
        kitty.SetAnaSource(par[0], par[1], par[2], par[3]);
        kitty.KillTheCat();
        norm = kitty.GetNormalization();
        const auto &fine = kitty.GetSmearedDeltaGrid();
        double objective = 0;
        for (size_t ip = 0; ip < points.size(); ip++) {
            auto &p = points[ip];
            double v = 0;
            for (int m = 0; m < 8; m++)
                v += p.w[m] * fine[p.index[m]];
            double model = (1 + v) / norm * p.background;
            coarseValues[ip] = model;
            if (!p.fit || p.same + p.mixed <= 0)
                continue;
            double s = p.same, m = p.mixed, ratio = exposure * model, total = s + m;
            if (!(ratio > 0))
                return 1e30;
            if (s > 0)
                objective += 2 * s * std::log(s * (ratio + 1) / (ratio * total));
            if (m > 0)
                objective += 2 * m * std::log(m * (ratio + 1) / total);
        }
        if (calls % 5 == 1)
            std::cerr << "call " << calls << " seconds=" << seconds() << " R=" << par[0] << ","
                      << par[1] << "," << par[2] << " rho=" << par[3] << " deviance=" << objective
                      << " effectiveSourceN=" << kitty.GetSourceEffectiveSampleCount()
                      << " norm=" << norm << "\n";
        return objective;
    }
    void save(const char *filename, const double *par) {
        evaluate(par);
        const auto &fine = kitty.GetSmearedDeltaGrid();
        TFile o(filename, "RECREATE");
        auto *hh = dynamic_cast<TH3 *>(data->Clone("hCATS3D_best_meanQ"));
        for (size_t i = 0; i < points.size(); i++) {
            hh->SetBinContent(points[i].cell, coarseValues[i]);
            hh->SetBinError(points[i].cell, 0);
        }
        hh->Write();
        data->Write("hDataCk3D");
        auto *hp = new TH1D("parameters", "", 4, 0, 4);
        for (int i = 0; i < 4; i++)
            hp->SetBinContent(i + 1, par[i]);
        hp->Write();
        TH3F hf("hFineSmearedShape", ";qout;qside;qlong", N, -.2, .2, N, -.2, .2, N, -.2, .2);
        for (int i = 0; i < N; i++)
            for (int j = 0; j < N; j++)
                for (int k = 0; k < N; k++)
                    hf.SetBinContent(i + 1, j + 1, k + 1,
                                     (1 + fine[(size_t(i) * N + j) * N + k]) / norm);
        hf.SetDirectory(nullptr);
        hf.Write();
        TNamed(
            "definition",
            "3D raw SE/ME Poisson likelihood; model evaluated at geometric Data-bin centers of "
            "formal 0-10% Data boxes. Short-lived resonance 80%, mean ctau5fm; correlated Gaussian "
            "core radii and rho refitted. Fresh source integration at each radius through exact "
            "Gaussian density-ratio reweighting of 20M fixed native PR/RP/RR kinematic draws; no "
            "radius interpolation; internal wavefunction MaxPw96, l<=16, radial kernel step0.5MeV; "
            "native 2MeV truth/reco factorized response. Fixed prior baseline evaluated at shifted "
            "coordinates, fixed lambda, long=.15. No radius/source interpolation.")
            .Write();
        o.Close();
    }
};
Model *model = nullptr;
void fcn(Int_t &, Double_t *, Double_t &f, Double_t *p, Int_t) { f = model->evaluate(p); }
int main(int argc, char **argv) {
    if (argc < 4) {
        std::cerr << "Usage: fit_CATS3D_Spherical INPUT_DIRECTORY gaussian|resonance "
                     "LONG_LIVED_FRACTION [--evaluate-only]\n";
        return 2;
    }
    const std::string mode = argv[2];
    if (mode != "gaussian" && mode != "resonance")
        throw std::invalid_argument("Source mode");
    double longLived = std::stod(argv[3]);
    if (longLived < 0 || longLived > 1)
        throw std::invalid_argument("Long-lived fraction");
    model = new Model(argv[1], longLived, mode == "resonance");
    auto *h = model->input->Get<TH1>("initial_parameters");
    double par[4];
    for (int i = 0; i < 4; i++)
        par[i] = h->GetBinContent(i + 1);
    std::ifstream seed(model->dir + "/gaussian_seed.txt");
    for (int i = 0; i < 4; i++)
        seed >> par[i];
    double initial = model->evaluate(par);
    if (argc > 4 && std::string(argv[4]) == "--evaluate-only") {
        std::ifstream point(model->dir + "/evaluation_parameters.txt");
        for (auto &v : par)
            if (!(point >> v))
                throw std::runtime_error("Missing evaluation_parameters.txt");
        double value = model->evaluate(par);
        model->save((model->dir + "/evaluation_model.root").c_str(), par);
        std::ofstream report(model->dir + "/evaluation.json");
        report << std::setprecision(17) << "{\"PML\":" << value << ",\"initial_PML\":" << initial
               << ",\"norm\":" << model->norm << "}\n";
        return 0;
    }
    model->save((std::string(argv[1]) + "/initial_model.root").c_str(), par);
    TMinuit minuit(4);
    minuit.SetPrintLevel(1);
    minuit.SetFCN(fcn);
    const char *names[] = {"Rout", "Rside", "Rlong", "rho"};
    for (int i = 0; i < 4; i++)
        minuit.DefineParameter(i, names[i], par[i], i == 3 ? .005 : .03, i == 3 ? -.7 : .5,
                               i == 3 ? .7 : 25);
    Double_t args[2] = {350, .1};
    Int_t status = 0;
    minuit.mnexcm("MIGRAD", args, 2, status);
    int migrad = status;
    args[0] = 150;
    minuit.mnexcm("HESSE", args, 1, status);
    double err[4];
    for (int i = 0; i < 4; i++)
        minuit.GetParameter(i, par[i], err[i]);
    double amin, edm, errdef;
    int nv, np, cov;
    minuit.mnstat(amin, edm, errdef, nv, np, cov);
    model->save((std::string(argv[1]) + "/fit_result.root").c_str(), par);
    std::ofstream out(std::string(argv[1]) + "/result.json");
    out << std::setprecision(15) << "{\n\"initial_deviance\":" << initial
        << ",\n\"deviance\":" << amin << ",\n\"migrad_status\":" << migrad
        << ",\n\"covariance_status\":" << cov << ",\n\"calls\":" << model->calls
        << ",\n\"seconds\":" << model->seconds() << ",\n\"parameters\":[";
    for (int i = 0; i < 4; i++)
        out << (i ? "," : "") << par[i];
    out << "],\n\"errors\":[";
    for (int i = 0; i < 4; i++)
        out << (i ? "," : "") << err[i];
    out << "],\n\"covariance\":[";
    double covariance[16];
    minuit.mnemat(covariance, 4);
    for (int i = 0; i < 16; i++)
        out << (i ? "," : "") << covariance[i];
    out << "]\n}\n";
    std::cerr << "FIT COMPLETE " << model->seconds() << " s\n";
    return 0;
}
