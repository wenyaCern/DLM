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
#include <cstdio>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>
#include <thread>
#include <utility>
#include <vector>

constexpr int N = 200;
const size_t NN = size_t(N) * N * N;
struct FitCell {
    std::vector<int> index;
    std::vector<double> w;
    double same, mixed, background;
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
    Model(std::string d, double longLived) : dir(d) {
        start = std::chrono::steady_clock::now();
        input = new TFile((dir + "/inputs.root").c_str());
        data = input->Get<TH3>("data");
        auto *same = input->Get<TH3>("same");
        auto *mixed = input->Get<TH3>("mixed");
        auto *bg = input->Get<TH3>("background_at_mean");
        auto *lh = input->Get<TH1>("lambda_gen");
        exposure = input->Get<TParameter<double>>("exposure")->GetVal();
        const char *names[] = {"out", "side", "long"};
        for (int a = 0; a < 3; a++) {
            auto *h = input->Get<TH2>((std::string("response") + names[a]).c_str());
            response[a].resize(N * N);
            for (int j = 0; j < N; j++) {
                double total = 0;
                for (int i = 0; i < N + 2; i++)
                    total += h->GetBinContent(i, j + 1);
                for (int i = 0; i < N; i++)
                    response[a][i * N + j] = h->GetBinContent(i + 1, j + 1) / total;
            }
        }
        for (int i = 1; i <= same->GetNbinsX(); i++)
            for (int j = 1; j <= same->GetNbinsY(); j++)
                for (int k = 1; k <= same->GetNbinsZ(); k++) {
                    FitCell p{};
                    p.same = same->GetBinContent(i, j, k);
                    p.mixed = mixed->GetBinContent(i, j, k);
                    p.background = bg->GetBinContent(i, j, k);
                    p.cell = data->GetBin(i, j, k);
                    p.fit = std::abs(data->GetXaxis()->GetBinCenter(i)) < .12 &&
                            std::abs(data->GetYaxis()->GetBinCenter(j)) < .12 &&
                            std::abs(data->GetZaxis()->GetBinCenter(k)) < .12;
                    const TAxis *axes[] = {same->GetXaxis(), same->GetYaxis(), same->GetZaxis()};
                    int bins[] = {i, j, k};
                    std::vector<std::pair<int, double>> overlaps[3];
                    for (int a = 0; a < 3; ++a) {
                        double lo = axes[a]->GetBinLowEdge(bins[a]),
                               hi = axes[a]->GetBinUpEdge(bins[a]);
                        for (int f = 0; f < N; ++f) {
                            double width =
                                std::min(hi, -.2 + .002 * (f + 1)) - std::max(lo, -.2 + .002 * f);
                            if (width > 1e-14)
                                overlaps[a].push_back({f, width / (hi - lo)});
                        }
                    }
                    for (auto x : overlaps[0])
                        for (auto y : overlaps[1])
                            for (auto z : overlaps[2]) {
                                p.index.push_back((x.first * N + y.first) * N + z.first);
                                p.w.push_back(x.second * y.second * z.second);
                            }
                    points.push_back(std::move(p));
                }
        coarseValues.resize(points.size());
        std::vector<float> lambda(NN), normweights(NN, 0);
        auto *nw = input->Get<TH3>("normalization_weights");
        if (!nw || nw->GetNbinsX() != N || nw->GetNbinsY() != N || nw->GetNbinsZ() != N)
            throw std::runtime_error("Missing native-grid normalization weights; use run.py");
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
                            normweights[n] = nw->GetBinContent(i + 1, j + 1, k + 1);
                        }
            });
        for (auto &t : ts)
            t.join();
        std::cerr << "Model initialized seconds=" << seconds() << "\n";
        kitty.SetKernelFileName(dir + "/radial_wavefunction_legendre.bin");
        kitty.SetSourceMode(CATS3D_Spherical::sGaussian);
        kitty.SetLambdaGrid(lambda);
        kitty.SetNormalizationWeights(normweights);
        for (unsigned a = 0; a < 3; a++)
            kitty.SetResponseMatrix(a, response[a]);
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
            for (size_t m = 0; m < p.index.size(); m++)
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
        TNamed("definition",
               "Raw hSE/hME PML; fresh per-run baseline prefit in run.py; Gaussian source with "
               "os cross term; fixed lambda times (1-long-lived)^2; 2 MeV factorized response; "
               "native-bin geometric overlap averaging; ME-weighted normalization wedge; source "
               "fit |q_i|<0.12")
            .Write();
        o.Close();
    }
};
Model *model = nullptr;
void fcn(Int_t &, Double_t *, Double_t &f, Double_t *p, Int_t) { f = model->evaluate(p); }
int main(int argc, char **argv) {
    if (argc < 4) {
        std::cerr << "Usage: fit_CATS3D_Spherical INPUT_DIRECTORY gaussian "
                     "LONG_LIVED_FRACTION [--evaluate-only]\n";
        return 2;
    }
    const std::string mode = argv[2];
    if (mode != "gaussian")
        throw std::invalid_argument("Source mode");
    double longLived = std::stod(argv[3]);
    if (longLived < 0 || longLived >= 1)
        throw std::invalid_argument("Long-lived fraction");
    // A one-use ticket prevents direct reruns from silently reusing an old baseline.
    const std::string ticket = std::string(argv[1]) + "/fresh_baseline.ticket";
    std::ifstream fresh(ticket);
    if (!fresh.good()) {
        std::cerr << "Use fit/raw_counts/run.py: every invocation must perform a fresh baseline "
                     "pre-fit.\n";
        return 2;
    }
    fresh.close();
    if (std::remove(ticket.c_str()) != 0)
        return 2;
    model = new Model(argv[1], longLived);
    auto *h = model->input->Get<TH1>("initial_parameters");
    double par[4];
    for (int i = 0; i < 4; i++)
        par[i] = h->GetBinContent(i + 1);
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
