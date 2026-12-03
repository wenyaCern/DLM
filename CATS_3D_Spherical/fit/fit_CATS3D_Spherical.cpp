// ROOT/Minuit adapter. All source convolution and response application are
// performed by CATS3D_Spherical::KillTheCat(); Data and baseline stay here.
#include "CATS3D_LCMSBoost.h"
#include "CATS3D_Spherical.h"
#include <TFile.h>
#include <TGraph.h>
#include <TH1D.h>
#include <TH2D.h>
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
#include <cstdint>
#include <array>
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
    mutable bool baselineCached=false;
    mutable std::array<double,16> savedBaseline;
    mutable std::array<double,9> savedBaselineMean;
    std::vector<uint64_t> boxOffsets;
    std::vector<uint32_t> boxIndices;
    std::vector<double> boxWeights, boxBaseline, sliceME;
    int calls = 0;
    bool fullGaussian = false, halfQCache = false;
    int NumParameters() const { return fullGaussian ? 6 : 4; }
    std::vector<double> response[3], coarseValues;
    std::vector<FitCell> points;
    std::chrono::steady_clock::time_point start;
    TH3 *data;
    TFile *input;
    Model(std::string d, double longLived, bool resonanceMode, double betaT) : dir(d) {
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
                            double x = -199 + 2 * i, y = -199 + 2 * j, z = -199 + 2 * k, q;
                            double xPRF = x;
                            if (betaT != 0)
                                xPRF = CATS3D_LCMSBoost::RelativeMomentumToPRF(x, y, z, betaT)[0];
                            q = std::sqrt(xPRF * xPRF + y * y + z * z);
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
        kitty.SetTransverseBoost(betaT);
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

    void SetMEBoxWeights(const std::string &filename) {
        std::ifstream f(filename,std::ios::binary);char magic[8];f.read(magic,8);
        if (std::string(magic,8)!="MEBOXW1\n") throw std::runtime_error("Invalid ME box weights");
        uint64_t count=0;f.read(reinterpret_cast<char*>(&count),8);
        if (count>8000ULL*1728 || count==0) throw std::runtime_error("Invalid ME weight size");
        boxOffsets.resize(8001);boxIndices.resize(count);boxWeights.resize(count);boxBaseline.assign(8000,0);
        f.read(reinterpret_cast<char*>(boxOffsets.data()),8001*8);
        f.read(reinterpret_cast<char*>(boxIndices.data()),count*4);
        f.read(reinterpret_cast<char*>(boxWeights.data()),count*8);
        if (!f || boxOffsets.front()!=0 || boxOffsets.back()!=count) throw std::runtime_error("Incomplete ME weights");
        for (size_t c=0;c<8000;++c) {
            if (boxOffsets[c+1]<boxOffsets[c] || boxOffsets[c+1]>count) throw std::runtime_error("Invalid ME offsets");
            double sum=0;
            for (uint64_t t=boxOffsets[c];t<boxOffsets[c+1];++t) {
                auto n=boxIndices[t];double w=boxWeights[t];
                if(n>=NN || !std::isfinite(w) || w<0) throw std::runtime_error("Invalid ME weight");
                sum+=w;int i=n/(N*N),j=(n/N)%N,k=n%N;
                boxWeights[t]*=Baseline(((-199+2*i)*.001),((-199+2*j)*.001),((-199+2*k)*.001));
                boxBaseline[c]+=boxWeights[t];
            }
            if(std::abs(sum-1)>1e-10) throw std::runtime_error("ME weights not normalized inside box");
        }
    }

    void SetMESliceWeights(const std::string &filename) {
        std::ifstream f(filename,std::ios::binary);char magic[8];f.read(magic,8);
        if(std::string(magic,8)!="MESLICE2")throw std::runtime_error("Invalid ME slice weights");
        sliceME.resize(3*500*50*50);f.read(reinterpret_cast<char*>(sliceME.data()),sliceME.size()*8);
        if(!f)throw std::runtime_error("Incomplete ME slice weights");
    }
    double ObservableAt(double x,double y,double z,bool baselineOnly=false) const {
        double q[]={x,y,z},w[3];int idx[3];
        for(int a=0;a<3;++a){double t=std::clamp((q[a]+.199)/.002,0.,198.999999999);idx[a]=int(t);w[a]=t-idx[a];}
        double sum=0;
        for(int mask=0;mask<8;++mask){int b[3];double weight=1;
            for(int a=0;a<3;++a){bool plus=mask&(1<<a);b[a]=idx[a]+(plus?1:0);weight*=plus?w[a]:1-w[a];}
            double value=Baseline(-.199+.002*b[0],-.199+.002*b[1],-.199+.002*b[2]);
            if(!baselineOnly)value*=kitty.GetCorrFun(b[0],b[1],b[2]);
            sum+=weight*value;
        }return sum;
    }
    void WriteModelSlice(int a) const {
        const char *axes[]={"out","side","long"};TGraph line,background;
        int count=sliceME.empty()?200:500;
        for(int i=0;i<count;++i){double coordinate=sliceME.empty()?-.199+.002*i:-.1996+.0008*i;
            double value=0,base=0,total=0;int other[2],n=0;for(int b=0;b<3;++b)if(b!=a)other[n++]=b;
            int transverse=sliceME.empty()?20:50;
            for(int j=0;j<transverse;++j)for(int k=0;k<transverse;++k){
                double q[3];q[a]=coordinate;q[other[0]]=sliceME.empty()?-.019+.002*j:-.0196+.0008*j;q[other[1]]=sliceME.empty()?-.019+.002*k:-.0196+.0008*k;
                double weight=sliceME.empty()?1:sliceME[((a*500+i)*50+j)*50+k];
                if(!std::isfinite(weight)||weight<0)throw std::runtime_error("Invalid slice ME count");
                total+=weight;value+=weight*ObservableAt(q[0],q[1],q[2]);base+=weight*ObservableAt(q[0],q[1],q[2],true);
            }
            if(!(total>0))throw std::runtime_error("Empty ME slice");
            line.SetPoint(i,coordinate,value/total);background.SetPoint(i,coordinate,base/total);
        }
        line.Write((std::string("CF_fitted_")+axes[a]).c_str(),TObject::kOverwrite);
        background.Write((std::string("Baseline_")+axes[a]).c_str(),TObject::kOverwrite);
    }

    double seconds() {
        return std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
    }
    double evaluate(const double *par) {
        calls++;
        if(fullGaussian) {
            double a=par[3],b=par[4],c=par[5];
            if(!std::isfinite(a+b+c) || 1+2*a*b*c-a*a-b*b-c*c<=1e-5) return 1e30;
            kitty.SetGaussianCrossTerms(b,c);
        }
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
            if (!boxOffsets.empty()) {
                double sum=0;
                for(uint64_t t=boxOffsets[ip];t<boxOffsets[ip+1];++t)
                    sum+=boxWeights[t]*(1+fine[boxIndices[t]]);
                model=sum/norm;
            }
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
    double Baseline(double x, double y, double z) const {
        if (!baselineCached) {
            auto *p=input->Get<TH1>("baseline_parameters");auto *mu=input->Get<TH1>("baseline_basis_mean");
            if(!p||!mu) throw std::runtime_error("Missing baseline parameter records");
            for(int i=0;i<16;++i)savedBaseline[i]=p->GetBinContent(i+1);
            for(int i=0;i<9;++i)savedBaselineMean[i]=mu->GetBinContent(i+1);
            baselineCached=true;
        }
        const auto &p=savedBaseline;double v[]={x,y,z,x*x,y*y,z*z,x*y,x*z,y*z};double smooth=p[0];
        for(int i=0;i<9;++i)smooth+=p[i+1]*(v[i]-savedBaselineMean[i]);
        double amp=p[10]+(p[15]-p[10])*x*x/.04;
        double a=(y-p[11]*x)/p[12],c=(z-p[14]*x)/p[13];
        return smooth*(1-amp*std::exp(-.5*(a*a+c*c)));
    }
    void save(const char *filename, const double *par, const double *errors=nullptr,
              const double *covariance=nullptr) {
        evaluate(par);
        TFile o(filename, "RECREATE");
        auto *fit = dynamic_cast<TH3 *>(data->Clone("CF_fitted"));
        auto *base = dynamic_cast<TH3 *>(data->Clone("Baseline"));
        for (size_t i=0;i<points.size();++i) {
            fit->SetBinContent(points[i].cell,coarseValues[i]);fit->SetBinError(points[i].cell,0);
            base->SetBinContent(points[i].cell,boxOffsets.empty()?points[i].background:boxBaseline[i]);base->SetBinError(points[i].cell,0);
        }
        data->Write("CF_data");fit->Write();base->Write();
        const char *axes[]={"out","side","long"};
        for (int a=0;a<3;++a) {
            TH1D slice((std::string("CF_data_")+axes[a]).c_str(),"",20,-.2,.2);
            TH1D used((std::string("CF_model_used_")+axes[a]).c_str(),"",20,-.2,.2);
            TGraph baselineAverage;
            auto *rawME=input->Get<TH3>("mixed");
            int other[2],nOther=0;for(int b=0;b<3;++b)if(b!=a)other[nOther++]=b;
            for(int i=1;i<=20;++i) {
                double cfSum=0,variance=0,modelSum=0,baseSum=0,sumWeights=0;
                for(int j=10;j<=11;++j)for(int k=10;k<=11;++k) {
                    int bins[3];bins[a]=i;bins[other[0]]=j;bins[other[1]]=k;
                    double w=rawME->GetBinContent(bins[0],bins[1],bins[2]);sumWeights+=w;
                    cfSum+=w*data->GetBinContent(bins[0],bins[1],bins[2]);
                    variance+=w*w*std::pow(data->GetBinError(bins[0],bins[1],bins[2]),2);
                    modelSum+=w*fit->GetBinContent(bins[0],bins[1],bins[2]);baseSum+=w*base->GetBinContent(bins[0],bins[1],bins[2]);
                }
                slice.SetBinContent(i,cfSum/sumWeights);slice.SetBinError(i,std::sqrt(variance)/sumWeights);
                used.SetBinContent(i,modelSum/sumWeights);used.SetBinError(i,0);
                baselineAverage.SetPoint(i-1,slice.GetBinCenter(i),baseSum/sumWeights);
            }
            slice.Write();used.Write();baselineAverage.Write((std::string("Baseline_MEaverage_")+axes[a]).c_str());
            WriteModelSlice(a);
        }
        const int np=NumParameters();
        TH1D hp("parameters","",np,0,np);TH2D cov("parameter_covariance","",np,0,np,np,0,np);
        const char *names[]={"Rout_fm","Rside_fm","Rlong_fm","rho_os","rho_ol","rho_sl"};
        for (int i=0;i<np;++i) {
            hp.SetBinContent(i+1,par[i]);hp.SetBinError(i+1,errors?errors[i]:0);
            hp.GetXaxis()->SetBinLabel(i+1,i==3&&!fullGaussian?"rho":names[i]);
            for (int j=0;j<np;++j) cov.SetBinContent(i+1,j+1,covariance?covariance[np*i+j]:0);
        }
        hp.Write();cov.Write();
        for (const char *name : {"baseline_parameters","baseline_covariance"}) {
            auto *h=input->Get<TH1>(name);if (h) h->Write();
        }
        TParameter<int>("half_q_cache",halfQCache?1:0).Write();
        TParameter<double>("betaT",kitty.GetTransverseBoost()).Write();
        TParameter<double>("cDeltaTimeFm",kitty.GetRelativeEmissionTime()).Write();
        TNamed("PML_model_sampling",boxOffsets.empty()?"Data-bin geometric centers":"ME weighted model average inside every Data3D bin; fine curves are two-axis ME weighted projections over[-0.02,+0.02]GeV/c").Write();
        TNamed("slice_definition",sliceME.empty()?"Other two q coordinates uniformly averaged over [-0.02,0.02] GeV/c; 2MeV nodes":"CF first: raw Data ME weighted projection of four transverse CF bins in [-0.02,0.02]; fine model uses within-bin fine ME shape anchored to raw selected ME totals").Write();
        o.Close();
    }

};
Model *model = nullptr;
void fcn(Int_t &, Double_t *, Double_t &f, Double_t *p, Int_t) { f = model->evaluate(p); }
int main(int argc, char **argv) {
    if (argc < 4) {
        std::cerr << "Usage: fit_CATS3D_Spherical INPUT_DIRECTORY gaussian|resonance "
                     "LONG_LIVED_FRACTION [--beta-t VALUE] [--c-delta-t FM] [--me-bin-weights FILE] [--me-slice-weights FILE] [--gaussian-cross-terms] [--half-q-cache] [--skip-hesse] [--parameters-only] [--evaluate-only]\n";
        return 2;
    }
    const std::string mode = argv[2];
    if (mode != "gaussian" && mode != "resonance")
        throw std::invalid_argument("Source mode");
    double longLived = std::stod(argv[3]);
    if (longLived < 0 || longLived > 1)
        throw std::invalid_argument("Long-lived fraction");
    double betaT = 0, cDeltaTime = 0;
    std::string meWeights, sliceWeights;
    bool evaluateOnly = false, skipHesse = false, parametersOnly = false, fullGaussian=false, halfQCache=false;
    for (int i = 4; i < argc; i++) {
        std::string option = argv[i];
        if (option == "--half-q-cache") halfQCache=true;
        else if (option == "--gaussian-cross-terms") fullGaussian=true;
        else if (option == "--skip-hesse") skipHesse=true;
        else if (option == "--parameters-only") parametersOnly=true;
        else if (option == "--evaluate-only")
            evaluateOnly = true;
        else if (option == "--me-slice-weights" && i + 1 < argc)
            sliceWeights=argv[++i];
        else if (option == "--me-bin-weights" && i + 1 < argc)
            meWeights=argv[++i];
        else if (option == "--c-delta-t" && i + 1 < argc)
            cDeltaTime = std::stod(argv[++i]);
        else if (option == "--beta-t" && i + 1 < argc)
            betaT = std::stod(argv[++i]);
        else
            throw std::invalid_argument("Unknown or incomplete option: " + option);
    }
    if(fullGaussian && (mode!="gaussian" || betaT!=0)) throw std::invalid_argument("Full Gaussian cross terms require Gaussian no-boost");
    if(halfQCache&&!fullGaussian)throw std::invalid_argument("--half-q-cache requires --gaussian-cross-terms");
    CATS3D_LCMSBoost::Gamma(betaT);
    model = new Model(argv[1], longLived, mode == "resonance", betaT);
    model->fullGaussian=fullGaussian;model->halfQCache=halfQCache;
    model->kitty.SetGaussianMomentumHalfCache(halfQCache);
    const int npar=model->NumParameters();
    model->kitty.SetRelativeEmissionTime(cDeltaTime);
    if(!meWeights.empty()) model->SetMEBoxWeights(meWeights);
    if(!sliceWeights.empty()) model->SetMESliceWeights(sliceWeights);
    auto *h = model->input->Get<TH1>("initial_parameters");
    double par[6]{};
    for (int i = 0; i < npar; i++)
        par[i] = i<h->GetNbinsX()?h->GetBinContent(i + 1):0;
    std::ifstream seed(model->dir + "/gaussian_seed.txt");
    for (int i = 0; i < npar; i++)
        seed >> par[i];
    double initial = model->evaluate(par);
    if (evaluateOnly) {
        std::ifstream point(model->dir + "/evaluation_parameters.txt");
        for (int i=0;i<npar;i++)
            if (!(point >> par[i]))
                throw std::runtime_error("Missing evaluation_parameters.txt");
        double value = model->evaluate(par);
        model->save((model->dir + "/evaluation_model.root").c_str(), par);
        std::ofstream report(model->dir + "/evaluation.json");
        report << std::setprecision(17) << "{\"PML\":" << value << ",\"initial_PML\":" << initial
               << ",\"norm\":" << model->norm << "}\n";
        return 0;
    }
    TMinuit minuit(npar);
    minuit.SetPrintLevel(1);
    minuit.SetFCN(fcn);
    const char *names[] = {"Rout", "Rside", "Rlong", "rho_os", "rho_ol", "rho_sl"};
    for (int i = 0; i < npar; i++)
        minuit.DefineParameter(i, i==3&&!fullGaussian?"rho":names[i], par[i], i >= 3 ? .005 : .03, i >= 3 ? -.7 : .5,
                               i >= 3 ? .7 : 25);
    Double_t args[2] = {fullGaussian?600.:350., .1};
    Int_t status = 0;
    minuit.mnexcm("MIGRAD", args, 2, status);
    int migrad = status;
    args[0] = 150;
    if (!skipHesse) minuit.mnexcm("HESSE", args, 1, status);
    double err[6]{};
    for (int i = 0; i < npar; i++)
        minuit.GetParameter(i, par[i], err[i]);
    double amin, edm, errdef;
    int nv, np, cov;
    minuit.mnstat(amin, edm, errdef, nv, np, cov);
    double covariance[36]{};
    minuit.mnemat(covariance, npar);
    if (!parametersOnly) model->save((std::string(argv[1]) + "/fit_result.root").c_str(), par, err, covariance);
    std::ofstream out(std::string(argv[1]) + "/result.json");
    out << std::setprecision(15) << "{\n\"deviance\":" << amin << ",\n\"migrad_status\":" << migrad
        << ",\n\"covariance_status\":" << cov << ",\n\"calls\":" << model->calls
        << ",\n\"seconds\":" << model->seconds() << ",\n\"parameters\":[";
    for (int i = 0; i < npar; i++)
        out << (i ? "," : "") << par[i];
    out << "],\n\"errors\":[";
    for (int i = 0; i < npar; i++)
        out << (i ? "," : "") << err[i];
    out << "],\n\"covariance\":[";
    for (int i = 0; i < npar*npar; i++)
        out << (i ? "," : "") << covariance[i];
    out << "]\n}\n";
    std::cerr << "FIT COMPLETE " << model->seconds() << " s\n";
    return 0;
}
