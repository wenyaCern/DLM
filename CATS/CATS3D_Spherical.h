#ifndef CATS3D_SPHERICAL_H
#define CATS3D_SPHERICAL_H

#include <array>
#include <cstddef>
#include <memory>
#include <string>
#include <vector>

// Fixed-grid spherical implementation of the existing pion-pion calculation.
// Momentum arguments are MeV/c; source lengths are fm. This class does not
// inherit CATS3D and does not change its Cartesian/adaptive implementation.
class CATS3D_Spherical {
  public:
    enum SourceMode { sGaussian = 0, sResonance = 1 };
    CATS3D_Spherical();
    ~CATS3D_Spherical();
    CATS3D_Spherical(const CATS3D_Spherical &) = delete;
    CATS3D_Spherical &operator=(const CATS3D_Spherical &) = delete;

    void SetKernelFileName(const std::string &path);
    void SetSourceMode(SourceMode mode);
    void SetAnaSource(double Rout, double Rside, double Rlong, double rho = 0.0);
    void SetAnaSource(unsigned whichParameter, double value);
    // Opt-in full Gaussian covariance. Configure before the first KillTheCat().
    // rhoOS is the existing rho parameter; these add rhoOL and rhoSL.
    // Uses all m for even l and the complete signed 200^3 momentum cache.
    // Currently supported for Gaussian no-boost only; legacy paths are unchanged.
    void SetGaussianCrossTerms(double rhoOL, double rhoSL);
    // Optional exact q-inversion cache for the full Gaussian; default is full q grid.
    void SetGaussianMomentumHalfCache(bool enabled);

    double GetAnaSourcePar(unsigned whichParameter) const;
    // Fixed proposal for common-random-number integration, not fixed fit radii.
    void SetSourceReferenceParameters(double Rout, double Rside, double Rlong, double rho);
    void SetResonanceInputFiles(const std::string &PR, const std::string &RR,
                                const std::string &PRTree = "EPOS_PrimReson_LCMS",
                                const std::string &RRTree = "EPOS_Reson_LCMS");
    void SetResonanceFraction(double probabilityPerPion);
    void SetResonanceMeanCtau(double ctauFm);
    void SetSourceMcIterations(unsigned long count);
    void SetSourceSeed(unsigned seed);
    // Optional LCMS->PRF transformation; default betaT=0 reproduces the legacy path.
    // Source R/rho and all public q arguments remain defined in LCMS.
    // Gaussian effective 3D source stays in LCMS; cached WF coordinates are mapped to PRF.
    // Nonzero beta currently supports Gaussian only. beta=0 preserves no-boost sources.
    void SetTransverseBoost(double betaT);
    double GetTransverseBoost() const;
    // Fixed signed c*delta-t (fm), coordinate mapping only; no time distribution.
    void SetRelativeEmissionTime(double cDeltaTimeFm);
    double GetRelativeEmissionTime() const;

    // Flat index (out*200+side)*200+long, signed q centers -199:2:199 MeV/c.
    // Lambda grid includes any long-lived pair correction, exactly once.
    void SetLambdaGrid(const std::vector<float> &values);
    // Row-major [truth*200+reco], already normalized over truth for each reco.
    // All three matrices must be supplied, or none (identity response).
    void SetResponseMatrix(unsigned axis, const std::vector<double> &values);
    void SetNormalizationWeights(const std::vector<float> &weights);

    // Source -> harmonic convolution -> lambda -> optional response -> normalization.
    void KillTheCat();
    double GetCorrFun(unsigned out, unsigned side, unsigned longitudinal) const;
    double GetCorrFun(int out, int side, int longitudinal) const;
    double GetCorrFun(double qOutMeV, double qSideMeV, double qLongMeV) const;
    double GetCoreCorrFun(double qOutMeV, double qSideMeV, double qLongMeV) const;
    const std::vector<double> &GetSmearedDeltaGrid() const;
    double GetNormalization() const;
    double GetSourceEffectiveSampleCount() const;
    double GetSourceProposalAcceptance() const;
    static constexpr unsigned GetNumMomBins() { return 200; }
    static constexpr unsigned GetNumRadialNodes() { return 80; }
    static constexpr unsigned GetNumCosThetaNodes() { return 48; }
    static constexpr unsigned GetNumPhiNodes() { return 64; }
    // Produces byte-identical historical PW16/PW64/PW96 cache files and audit.
    static void BuildKernelCaches(const std::string &outputDirectory);

  private:
    struct Impl;
    std::unique_ptr<Impl> impl;
};
#endif
