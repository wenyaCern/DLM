#include "CATS3D_Spherical.h"
#include <TFile.h>
#include <TGraph.h>
#include <TH1D.h>
#include <TH3F.h>
#include <TNamed.h>
#include <algorithm>
#include <cmath>
#include <iostream>
#include <map>
#include <stdexcept>
#include <string>

namespace {
void Usage() {
    std::cout << "Usage: direct_cf_CATS3D_Spherical --kernel FILE --output FILE.root\n"
                 "  [--source gaussian|resonance] [--rout FM] [--rside FM] [--rlong FM]\n"
                 "  [--rho VALUE] [--resonance-fraction 0.8] [--ctau 5]\n"
                 "  [--pr FILE] [--rr FILE] [--mc 20000000] [--seed 117]\n"
                 "Core CF only: no lambda dilution, baseline or smearing.\n"
                 "q-grid: 200^3 signed 2 MeV/c bins in [-200,200] MeV/c.\n";
}
} // namespace

int main(int argc, char **argv) {
    try {
        std::map<std::string, std::string> options;
        for (int i = 1; i < argc; ++i) {
            std::string key = argv[i];
            if (key == "--help") {
                Usage();
                return 0;
            }
            if (i + 1 == argc)
                throw std::invalid_argument("Missing value for " + key);
            if (key != "--kernel" && key != "--output" && key != "--source" && key != "--rout" &&
                key != "--rside" && key != "--rlong" && key != "--rho" &&
                key != "--resonance-fraction" && key != "--ctau" && key != "--pr" &&
                key != "--rr" && key != "--mc" && key != "--seed")
                throw std::invalid_argument("Unknown option " + key);
            options[key] = argv[++i];
        }
        if (!options.count("--kernel") || !options.count("--output")) {
            Usage();
            return 2;
        }
        auto get = [&](const std::string &k, const std::string &fallback) {
            auto i = options.find(k);
            return i == options.end() ? fallback : i->second;
        };
        const std::string mode = get("--source", "gaussian");
        if (mode != "gaussian" && mode != "resonance")
            throw std::invalid_argument("Invalid source mode");
        double rout = std::stod(get("--rout", "8")), rside = std::stod(get("--rside", "7"));
        double rlong = std::stod(get("--rlong", "8")), rho = std::stod(get("--rho", "0"));
        double fraction = std::stod(get("--resonance-fraction", "0.8")),
               ctau = std::stod(get("--ctau", "5"));
        CATS3D_Spherical kitty;
        kitty.SetKernelFileName(options.at("--kernel"));
        kitty.SetSourceMode(mode == "gaussian" ? CATS3D_Spherical::sGaussian
                                               : CATS3D_Spherical::sResonance);
        kitty.SetAnaSource(rout, rside, rlong, rho);
        kitty.SetSourceReferenceParameters(rout, rside, rlong, rho);
        kitty.SetResonanceFraction(fraction);
        kitty.SetResonanceMeanCtau(ctau);
        kitty.SetSourceMcIterations(std::stoul(get("--mc", "20000000")));
        kitty.SetSourceSeed(std::stoul(get("--seed", "117")));
        std::string prefix = std::string(CATS_REPOSITORY_ROOT) + "/CATS_3D/inputs/EPOS_data/";
        kitty.SetResonanceInputFiles(get("--pr", prefix + "resonance_PR.root"),
                                     get("--rr", prefix + "resonance_RR.root"));
        kitty.KillTheCat();
        TFile output(options.at("--output").c_str(), "RECREATE");
        if (output.IsZombie())
            throw std::runtime_error("Cannot create output ROOT file");
        TH3F cf("hCk3D", ";q_{out} (GeV/c);q_{side} (GeV/c);q_{long} (GeV/c)", 200, -.2, .2, 200,
                -.2, .2, 200, -.2, .2);
        for (unsigned i = 0; i < 200; ++i)
            for (unsigned j = 0; j < 200; ++j)
                for (unsigned k = 0; k < 200; ++k)
                    cf.SetBinContent(i + 1, j + 1, k + 1, kitty.GetCorrFun(i, j, k));
        cf.Write();
        const char *axes[] = {"out", "side", "long"};
        for (int a = 0; a < 3; ++a) {
            TGraph line;
            for (int i = 0; i <= 400; ++i) {
                double q[] = {10, 10, 10};
                q[a] = -200 + i;
                line.SetPoint(i, q[a] / 1000, kitty.GetCoreCorrFun(q[0], q[1], q[2]));
            }
            line.Write((std::string("gCF_") + axes[a]).c_str());
        }
        TH1D parameters("source_parameters", "", 6, 0, 6);
        const char *labels[] = {
            "Rout_fm", "Rside_fm", "Rlong_fm", "rho", "resonance_probability", "mean_ctau_fm"};
        double values[] = {rout, rside, rlong, rho, fraction, ctau};
        for (int i = 0; i < 6; ++i) {
            parameters.SetBinContent(i + 1, values[i]);
            parameters.GetXaxis()->SetBinLabel(i + 1, labels[i]);
        }
        parameters.Write();
        TNamed("source_mode", mode.c_str()).Write();
        TNamed("kernel_file", options.at("--kernel").c_str()).Write();
        TNamed("definition",
               "CATS3D_Spherical::KillTheCat; core-only CF, lambda=1, no baseline, identity "
               "response, no data normalization. Same PW96/L16 cache and 80r x 48cos(theta) x "
               "64phi source integration. Slice other components fixed +10 MeV/c. ROOT q axes in "
               "GeV/c; class q arguments MeV/c.")
            .Write();
        output.Close();
        std::cout << options.at("--output") << "\n";
        return 0;
    } catch (const std::exception &e) {
        std::cerr << e.what() << "\n";
        return 1;
    }
}
