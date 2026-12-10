/**
 * Analysis stages: validate aligned forest trees -> select events -> apply JEC
 * -> veto MC tails -> fill gen/reference diagnostics -> remove reco jets that
 * fail the configured ID -> fill nominal/systematic reco and response objects.
 *
 * Observable: pTave=(pT1+pT2)/2, eta_dijet=(eta1+eta2)/2. The latter is not
 * the pseudorapidity of the summed dijet four-vector. etaCM is the oriented
 * lab pseudorapidity shifted by 0.465 (see AnalysisContract.h).
 *
 * Histograms store weighted yields, not densities or cross sections by title
 * alone. Sumw2 stores per-fill sum(w^2); repeated smears of one event are
 * correlated and do not constitute independent collision statistics.
 * Full signed-eta histograms are the source for downstream hemisphere folding.
 * Known physics-sensitive limitations are catalogued in review/PHYSICS_REVIEW.md.
 */
#include "TFile.h"
#include "TSystem.h"
#include "TH1.h"
#include "TH2.h"
#include "TH3.h"
#include "TF1.h"
#include "TChain.h"
#include "TTree.h"
#include "TLeaf.h"
#include "TNamed.h"
#include "TVectorD.h"
#include "TMD5.h"
#include "TString.h"
#include "THnSparse.h"

#include "JetCorrector.h"
#include "JetUncertainty.h"
#include "AnalysisContract.h"

#include <iostream>
#include <array>
#include <limits>
#include <cmath>
#include <chrono>
#include <vector>
#include <algorithm>
#include <random>
#include <fstream>
#include <filesystem>
#include <sstream>
#include <string>
#include <stdexcept>
#include <utility>
#include <cstdint>
#include <cstring>

//________________
using analysis_contract::etaCM;
using analysis_contract::etaLab;

const char* RED    = "\033[1;31m";
const char* GREEN  = "\033[1;32m";
const char* RESET  = "\033[0m";

//________________
void usage() {
    std::cout << GREEN << "Usage: ./processForestSimple  [options]\n"
                << "Options:\n"
                << "  <input_file_or_list>  Input ROOT file or file list (default: empty)\n"
                << "  <output_file>         Output ROOT file name (default: empty)\n"
                << "  <0|1|2>               MC type (default 2): 0 - data, 1 - embedding, 2 - pythia\n"
                << "  <0|1>                 Direction (default 1): 0 - p-going, 1 - Pb-going\n"
                << "  <value>               pT-hat sample for pPb MC; unused for pp (default: 50)\n"
                << "  <value>               Trigger ID (default 0): 0 - no trigger (or MB), 1 - jet60, 2 - jet80, 3 - jet100\n"
                << "  <value>               Reco jet selection method (default 2): 0 - no selection, 1 - trkMaxPt/RawPt, 2 - jetIdTightLeptVeto, 3 - jetIdLoose\n"
                << "  <value>               Vertex filter selection (default 0): 0 - dz1p0, 1 - Gplus, 2 - Vtx1\n"
                << "  [pPb|pp]              Collision system (default: pPb)\n"
                << "  [0|1|2]               JER mode: 0 hybrid (default), 1 stochastic, 2 truth-to-pseudo-reco\n"
                << "  [0|1]                 Apply analysis-derived eta dependence to the selected JER mode (default: 0)\n"
                << "  [0|1|2]               Data residual: 0 none, 1 old, 2 new (default); ignored for MC\n"
                << "  [none|auto|<path>]    Smeared-gen response model (default none). auto = aux_files/pPb_8160/smeared_gen/\n"
                << "                        smearedGenModel_<sample>.root relative to the working directory; MC, jet ID 2\n"
                << "                        and hybrid JER mode only\n"
                << RESET;
    exit(EXIT_FAILURE);
}

// Eta shifts for pPb 8.16 TeV collisions, used for etaCM calculation
const int nEtaShifts = 13;
static constexpr std::array<float, nEtaShifts> etaShift{0.460, 0.463, 0.464, 0.465, 0.466, 0.467, 0.468, 0.469, 0.470, 0.475, 0.480, 0.485, 0.490 };
const int nEtaCuts = 8;
static constexpr std::array<float, nEtaCuts> etaCuts{1.5, 1.6, 1.7, 1.8, 1.9, 2.4, 2.5, 3.0};
// Run IDs used for the data-taking-period comparison histograms.
const int nDiagnosticRuns = 5;
const int nDiagnosticRunHistograms = nDiagnosticRuns + 1;
static constexpr std::array<UInt_t, nDiagnosticRuns> diagnosticRunIds{
    285480, 285505, 285517, 285832, 285993
};
static constexpr std::array<float, nDiagnosticRuns> diagnosticRunPileup{
    0.04f, 0.25f, 0.1f, 0.004f, 0.2f
};

// One event-level split is reused by truth, reco, response, miss and fake fills.
// The PRNG restarts per invocation: splitting depends on entry order/file grouping.
bool isFillControlledSample = true;

#ifdef DO_MIXED_PRIOR
// Trial alternative prior for unfolding regularization. The target is an
// equal mixture of two Gaussians, expressed as a ratio to the configured
// nominal Gaussian centered at zero in dijet etaCM.
constexpr double nominalPriorMean = 0.;
constexpr double nominalPriorSigma = 0.9;
constexpr double leftPriorMean = -0.2;
constexpr double leftPriorSigma = 1.2 * nominalPriorSigma;
constexpr double rightPriorMean = 0.5;
constexpr double rightPriorSigma = 0.8 * nominalPriorSigma;
#endif

namespace unfolding_diagnostics {
    enum PairCategory : int {
        kMatchedDirect = 1,
        kMatchedSwapped,
        kGenPassRecoFail,
        kRecoPassGenFail,
        kSelectedPairMismatch,
        kMissingOneRecoReference,
        kMissingBothRecoReferences,
        kNPairCategories
    };
    constexpr int nPairCategories = kNPairCategories - 1;
} // namespace unfolding_diagnostics

std::vector<float> etaBinEdges = {-3.60f, -3.46f, -3.31f, -3.17f, -3.02f, -2.88f, -2.74f, -2.59f, -2.45f, -2.30f, -2.16f, -2.02f, -1.87f, -1.73f, -1.58f, -1.44f, -1.30f, -1.15f, -1.01f, -0.86f, -0.72f, -0.58f, -0.43f, -0.29f, -0.14f, 0.00f, 0.14f, 0.29f, 0.43f, 0.58f, 0.72f, 0.86f, 1.01f, 1.15f, 1.30f, 1.44f, 1.58f, 1.73f, 1.87f, 2.02f, 2.16f, 2.30f, 2.45f, 2.59f, 2.74f, 2.88f, 3.02f, 3.17f, 3.31f, 3.46f, 3.60f};

// Range for the selection
float ptHatRange[2] { 0.f, 8160.f};

// Event info variables. These globals are branch buffers, overwritten by each
// GetEntry; run/lumi/evt also participate in deterministic smearing seeds.
// Event info variables
float ptHat;
Float_t inputEventWeight; // hiEvtAnalyzer/HiTree/weight, used directly for pp MC.
float vz;
UInt_t run;
UInt_t lumi;
ULong64_t evt;
float eventRho{0.f};
// "path; version; input md5" of the loaded JES/JER parametrisation, written to MC outputs.
std::string gJesJerParametrisationProvenance{};

// Skim/event filter variables
int pBeamScrapingFilter;
int pPAprimaryVertexFilter;
int HBHENoiseFilterResultRun2Loose;
int phfCoincFilter;
int pVertexFilterCutdz1p0;
int pVertexFilterCutGplus;
int pVertexFilterCutVtx1;

// Trigger variables
int HLT_PAAK4PFJet60_Eta5p1_v4;
int HLT_PAAK4PFJet80_Eta5p1_v3;
int HLT_PAAK4PFJet100_Eta5p1_v3;

// Maximum number of jets to store info for (adjust as needed)
const int maxJets = 1500;

// Gen jet info
int   nGenJets;           // number of generated jets
float genJetPt[maxJets];  // generated jet pT
float genJetEta[maxJets]; // generated jet eta
float genJetPhi[maxJets]; // generated jet phi

// Reco and ref jet info
int   nRecoJets;                  // number of reconstructed jets

float recoJetPtRaw[maxJets];      // reconstructed jet pT without JEC
float recoJetTrackMaxPt[maxJets]; // reconstructed track pT max in the jet
float recoJetEta[maxJets];        // reconstructed jet eta
float recoJetPhi[maxJets];        // reconstructed jet phi
float recoJetPfNHF[maxJets];      // reconstructed jet neutral hadron fraction
float recoJetPfNEF[maxJets];      // reconstructed jet neutral electromagnetic fraction
float recoJetPfCHF[maxJets];      // reconstructed jet charged hadron fraction
float recoJetPfMUF[maxJets];      // reconstructed jet muon fraction
float recoJetPfCEF[maxJets];      // reconstructed jet charged electromagnetic fraction
int   recoJetPfCHM[maxJets];      // charged-hadron multiplicity (forest jtPfCHM)
int   recoJetPfCEM[maxJets];      // charged-electromagnetic multiplicity
int   recoJetPfNHM[maxJets];      // neutral-hadron multiplicity
int   recoJetPfNEM[maxJets];      // neutral-electromagnetic multiplicity
int   recoJetPfMUM[maxJets];      // muon multiplicity

float refJetPt[maxJets];   // reference jet pT
float refJetEta[maxJets];  // reference jet eta
float refJetPhi[maxJets];  // reference jet phi

//________________
struct JERSmearingFuncVsEta{
    double fPtLow;
    double fPtHigh;
    std::unique_ptr<TF1> fJERSmearFuncVsEta;
};

enum class JERSmearingMode : int {
    Hybrid = 0,
    Stochastic = 1,
    TruthToPseudoReco = 2
};

//________________
// Factorised MC JES and JER per sample (hist_analysis/python/jes_jer_eta.py, which this mirrors):
//   JER(pT,eta) = fJERBase(pTc) * f_JER(eta; pT),  JES(pT,eta) = fJESBase(pTc) * f_JES(eta; pT),
// pTc = pT clamped to vPtClamp. f: slice curves f{JER,JES}VsEta_<i>, interpolated linearly in ln pT
// between the slice mean pT values (vSlicePtMean), with pT further capped per eta at vPtMax
// (linear in eta between vPtMaxEta) and each curve evaluated with eta clamped to its populated
// range [vSliceEtaLow_i, vSliceEtaHigh_i]; |eta| clamped to vEtaClamp. Eta is the detector
// (lab, unflipped) eta of the jet; pT is the jet pT the caller evaluates at.
class JESJERParametrisation {
    public:
        explicit JESJERParametrisation(const std::string &path) : fPath(path) {
            std::unique_ptr<TFile> file(TFile::Open(path.c_str(), "READ"));
            if (!file || file->IsZombie()) {
                throw std::runtime_error("JESJERParametrisation: cannot open " + path);
            }
            auto vector = [&](const char *name) {
                auto *v = dynamic_cast<TVectorD *>(file->Get(name));
                if (!v) throw std::runtime_error(std::string("JESJERParametrisation: missing ") + name + " in " + path);
                return std::vector<double>(v->GetMatrixArray(), v->GetMatrixArray() + v->GetNrows());
            };
            auto function = [&](const std::string &name) {
                auto *f = dynamic_cast<TF1 *>(file->Get(name.c_str()));
                if (!f) throw std::runtime_error("JESJERParametrisation: missing " + name + " in " + path);
                std::unique_ptr<TF1> copy(static_cast<TF1 *>(f->Clone((name + "_" + std::to_string(fInstance)).c_str())));
                return copy;
            };
            fInstance = ++instanceCounter();
            fSlicePtMean = vector("vSlicePtMean");
            fSliceEtaLow = vector("vSliceEtaLow");
            fSliceEtaHigh = vector("vSliceEtaHigh");
            fPtMaxEta = vector("vPtMaxEta");
            fPtMax = vector("vPtMax");
            const std::vector<double> ptClamp = vector("vPtClamp");
            fEtaClamp = vector("vEtaClamp").at(0);
            if (ptClamp.size() != 2 || fSlicePtMean.size() < 2 || fPtMaxEta.size() != fPtMax.size() ||
                fSliceEtaLow.size() != fSlicePtMean.size() || fSliceEtaHigh.size() != fSlicePtMean.size()) {
                throw std::runtime_error("JESJERParametrisation: inconsistent vectors in " + path);
            }
            fPtLow = ptClamp[0];
            fPtHigh = ptClamp[1];
            fJERBase = function("fJERBase");
            fJESBase = function("fJESBase");
            for (size_t i = 0; i < fSlicePtMean.size(); ++i) {
                fJERVsEta.push_back(function("fJERVsEta_" + std::to_string(i)));
                fJESVsEta.push_back(function("fJESVsEta_" + std::to_string(i)));
            }
            // Refuse a parametrisation that is not positive and finite on its whole domain.
            for (int i = 0; i <= 40; ++i) {
                const double pt = fPtLow * std::pow(fPtHigh / fPtLow, i / 40.);
                for (int k = 0; k <= 60; ++k) {
                    const double eta = -fEtaClamp + 2. * fEtaClamp * k / 60.;
                    const double r = jer(pt, eta, true), s = jes(pt, eta);
                    if (!(std::isfinite(r) && r > 0. && std::isfinite(s) && s > 0.)) {
                        throw std::runtime_error("JESJERParametrisation: non-positive JES/JER in " + path);
                    }
                }
            }
            if (auto *version = dynamic_cast<TNamed *>(file->Get("version"))) fVersion = version->GetTitle();
            if (auto *md5 = dynamic_cast<TNamed *>(file->Get("provenance_input_md5"))) fInputMd5 = md5->GetTitle();
        }

        double jer(const double pt, const double eta, const bool useEtaDependence) const {
            const double base = fJERBase->Eval(clampPt(pt));
            return useEtaDependence ? base * factor(fJERVsEta, pt, eta) : base;
        }

        double jes(const double pt, const double eta) const {
            return fJESBase->Eval(clampPt(pt)) * factor(fJESVsEta, pt, eta);
        }

        const std::string &path() const { return fPath; }
        const std::string &version() const { return fVersion; }
        const std::string &inputMd5() const { return fInputMd5; }

    private:
        static int &instanceCounter() { static int counter{0}; return counter; }

        double clampPt(const double pt) const { return std::min(std::max(pt, fPtLow), fPtHigh); }

        double ptCap(const double eta) const {
            if (eta <= fPtMaxEta.front()) return fPtMax.front();
            if (eta >= fPtMaxEta.back()) return fPtMax.back();
            const size_t hi = std::upper_bound(fPtMaxEta.begin(), fPtMaxEta.end(), eta) - fPtMaxEta.begin();
            const size_t lo = hi - 1;
            const double w = (eta - fPtMaxEta[lo]) / (fPtMaxEta[hi] - fPtMaxEta[lo]);
            return (1. - w) * fPtMax[lo] + w * fPtMax[hi];
        }

        double factor(const std::vector<std::unique_ptr<TF1>> &curves, const double pt, const double etaIn) const {
            if (!std::isfinite(pt) || !std::isfinite(etaIn)) return std::numeric_limits<double>::quiet_NaN();
            const double eta = std::min(std::max(etaIn, -fEtaClamp), fEtaClamp);
            const double x = std::log(std::min(clampPt(pt), ptCap(eta)));
            const size_t n = fSlicePtMean.size();
            // hi = clip(searchsorted(xs, x, 'right'), 1, n-1), as in the Python twin.
            size_t hi = 0;
            while (hi < n && std::log(fSlicePtMean[hi]) <= x) ++hi;
            hi = std::min(std::max<size_t>(hi, 1), n - 1);
            const size_t lo = hi - 1;
            const double xLo = std::log(fSlicePtMean[lo]);
            const double xHi = std::log(fSlicePtMean[hi]);
            const double w = std::min(std::max((x - xLo) / (xHi - xLo), 0.), 1.);
            auto value = [&](const size_t j) {
                const double e = std::min(std::max(eta, fSliceEtaLow[j]), fSliceEtaHigh[j]);
                return curves[j]->Eval(e);
            };
            return (1. - w) * value(lo) + w * value(hi);
        }

        std::string fPath;
        std::string fVersion{"unknown"};
        std::string fInputMd5{"unknown"};
        int fInstance{0};
        double fPtLow{30.5};
        double fPtHigh{800.};
        double fEtaClamp{3.};
        std::vector<double> fSlicePtMean, fSliceEtaLow, fSliceEtaHigh, fPtMaxEta, fPtMax;
        std::unique_ptr<TF1> fJERBase, fJESBase;
        std::vector<std::unique_ptr<TF1>> fJERVsEta, fJESVsEta;
};

//________________
// Parametric detector model for the smeared-gen response (pass 2: pT, eta, phi), read from
// aux_files/pPb_8160/smeared_gen/smearedGenModel_<sample>.root and mirroring
// hist_analysis/python/smeared_gen_model.py (EfficiencyModel, CoreModel, TailModel, cb_inverse_cdf):
//   eff(pT, eta) = p0 exp(-(p1 / max(pT, ptMin))^p2), per detector-eta bin;
//   R = pT(reco)/pT(gen) ~ Gaussian core (mu, sigma) with power-law tails (alphaL/R, nL/R),
//       truncated to [0, 2]; mu, sigma at pTc = min(clamp(pT, hCorePtClamp), hCorePtMax[eta]);
//       tails at ln pT clamped to hTailLnPtRange, alpha clamped to [0.5, 5];
//   Delta eta, Delta phi (file version v3, smeared_gen_angular.py): the same core + tails density in
//       t = (Delta - mu) / sigma with mu = d0 + d1 x + d2 x^2 + d3 / pTc, x = ln pTc,
//       sigma = sqrt(N|N|/pTc^2 + S^2/pTc + C^2), pTc = min(clamp(pT, h*PtClamp), h*PtMax[eta]),
//       truncated to h*DeltaRange and, for eta (h*JetEtaMax > 0), to |eta + Delta| <= h*JetEtaMax.
// Eta is the detector (lab, unflipped) eta of the gen jet.
class SmearedGenModel {
    public:
        struct JetParameters {
            double eff{0.}, mu{1.}, sigma{0.1}, alphaL{2.}, nL{5.}, alphaR{2.}, nR{5.};
        };

        explicit SmearedGenModel(const std::string &path) : fPath(path) {
            std::unique_ptr<TFile> file(TFile::Open(path.c_str(), "READ"));
            if (!file || file->IsZombie()) throw std::runtime_error("SmearedGenModel: cannot open " + path);
            auto hist = [&](const char *name) {
                auto *h = dynamic_cast<TH1 *>(file->Get(name));
                if (!h) throw std::runtime_error(std::string("SmearedGenModel: missing ") + name + " in " + path);
                return h;
            };
            auto edges = [](const TH1 *h) {
                std::vector<double> e;
                for (int i = 1; i <= h->GetNbinsX() + 1; ++i) e.push_back(h->GetXaxis()->GetBinLowEdge(i));
                return e;
            };
            auto contents = [](const TH1 *h) {
                std::vector<double> c;
                for (int i = 1; i <= h->GetNbinsX(); ++i) c.push_back(h->GetBinContent(i));
                return c;
            };
            auto sameEdges = [&](const std::vector<double> &reference, const char *name) {
                if (edges(hist(name)) != reference)
                    throw std::runtime_error(std::string("SmearedGenModel: inconsistent binning of ") + name + " in " + path);
                return contents(hist(name));
            };
            fEffEdges = edges(hist("hEffP0"));
            fEffP0 = contents(hist("hEffP0"));
            fEffP1 = sameEdges(fEffEdges, "hEffP1");
            fEffP2 = sameEdges(fEffEdges, "hEffP2");
            fEffPtMin = contents(hist("hEffPtMin")).at(0);
            fCoreEdges = edges(hist("hJesC0"));
            fJesC0 = contents(hist("hJesC0"));
            fJesC1 = sameEdges(fCoreEdges, "hJesC1");
            fJesC2 = sameEdges(fCoreEdges, "hJesC2");
            fJerN = sameEdges(fCoreEdges, "hJerN");
            fJerS = sameEdges(fCoreEdges, "hJerS");
            fJerC = sameEdges(fCoreEdges, "hJerC");
            fCorePtMax = sameEdges(fCoreEdges, "hCorePtMax");
            const std::vector<double> clamp = contents(hist("hCorePtClamp"));
            fCorePtLow = clamp.at(0);
            fCorePtHigh = clamp.at(1);
            fTailEdges = edges(hist("hTailNL"));
            fTailNL = contents(hist("hTailNL"));
            fTailNR = sameEdges(fTailEdges, "hTailNR");
            for (int k = 0; k < 3; ++k) {
                fTailAL[k] = sameEdges(fTailEdges, Form("hTailAL%d", k));
                fTailAR[k] = sameEdges(fTailEdges, Form("hTailAR%d", k));
            }
            const std::vector<double> lnRange = contents(hist("hTailLnPtRange"));
            fLnPtLow = lnRange.at(0);
            fLnPtHigh = lnRange.at(1);
            // Angular part (v3). A v2 file has no angular keys: hist() throws, so pass 1 cannot run silently.
            auto readAngular = [&](const std::string &p, Angular &a) {
                a.edges = edges(hist((p + "MuD0").c_str()));
                a.d[0] = contents(hist((p + "MuD0").c_str()));
                for (int k = 1; k < 4; ++k) a.d[k] = sameEdges(a.edges, (p + "MuD" + std::to_string(k)).c_str());
                a.n = sameEdges(a.edges, (p + "SigN").c_str());
                a.s = sameEdges(a.edges, (p + "SigS").c_str());
                a.c = sameEdges(a.edges, (p + "SigC").c_str());
                a.ptMax = sameEdges(a.edges, (p + "PtMax").c_str());
                const std::vector<double> ptClamp = contents(hist((p + "PtClamp").c_str()));
                a.ptLow = ptClamp.at(0);
                a.ptHigh = ptClamp.at(1);
                a.tailEdges = edges(hist((p + "TailNL").c_str()));
                a.nL = contents(hist((p + "TailNL").c_str()));
                a.nR = sameEdges(a.tailEdges, (p + "TailNR").c_str());
                for (int k = 0; k < 3; ++k) {
                    a.aL[k] = sameEdges(a.tailEdges, (p + "TailAL" + std::to_string(k)).c_str());
                    a.aR[k] = sameEdges(a.tailEdges, (p + "TailAR" + std::to_string(k)).c_str());
                }
                const std::vector<double> ln = contents(hist((p + "TailLnPtRange").c_str()));
                a.lnLow = ln.at(0);
                a.lnHigh = ln.at(1);
                const std::vector<double> range = contents(hist((p + "DeltaRange").c_str()));
                a.deltaLow = range.at(0);
                a.deltaHigh = range.at(1);
                a.jetEtaMax = contents(hist((p + "JetEtaMax").c_str())).at(0);
                if (!(a.ptLow > 0. && a.ptHigh > a.ptLow && a.lnHigh >= a.lnLow && a.deltaHigh > a.deltaLow && a.jetEtaMax >= 0.)) {
                    throw std::runtime_error("SmearedGenModel: invalid angular ranges (" + p + ") in " + path);
                }
            };
            readAngular("hEta", fEta);
            readAngular("hPhi", fPhi);
            if (auto *version = dynamic_cast<TNamed *>(file->Get("modelVersion"))) fVersion = version->GetTitle();
            if (auto *md5 = dynamic_cast<TNamed *>(file->Get("provenance_inputMD5"))) fInputMd5 = md5->GetTitle();
            if (!(fCorePtLow > 0. && fCorePtHigh > fCorePtLow && fLnPtHigh >= fLnPtLow && fEffPtMin > 0.)) {
                throw std::runtime_error("SmearedGenModel: invalid clamp ranges in " + path);
            }
        }

        static size_t row(const std::vector<double> &edges, const double eta) {
            const double x = std::min(std::max(eta, edges.front()), edges.back() - 1e-9);
            const long i = static_cast<long>(std::upper_bound(edges.begin(), edges.end(), x) - edges.begin()) - 1;
            return static_cast<size_t>(std::min(std::max(i, 0L), static_cast<long>(edges.size()) - 2));
        }

        double efficiency(const double pt, const double eta) const {
            const size_t i = row(fEffEdges, eta);
            const double x = std::max(std::max(pt, fEffPtMin), 1e-6);
            return fEffP0[i] * std::exp(-std::pow(fEffP1[i] / x, fEffP2[i]));
        }

        double cappedPt(const double pt, const double eta) const {
            return std::min(std::min(std::max(pt, fCorePtLow), fCorePtHigh), fCorePtMax[row(fCoreEdges, eta)]);
        }

        double mu(const double pt, const double eta) const {
            const size_t i = row(fCoreEdges, eta);
            const double x = std::log(cappedPt(pt, eta));
            return fJesC0[i] + fJesC1[i] * x + fJesC2[i] * x * x;
        }

        double sigma(const double pt, const double eta) const {
            const size_t i = row(fCoreEdges, eta);
            const double p = cappedPt(pt, eta);
            const double n = fJerN[i], s = fJerS[i], c = fJerC[i];
            return std::sqrt(std::max(n * std::abs(n) / (p * p) + s * s / p + c * c, 1e-12));
        }

        void tails(const double pt, const double eta, double &aL, double &nL, double &aR, double &nR) const {
            const size_t i = row(fTailEdges, eta);
            const double x = std::min(std::max(std::log(pt), fLnPtLow), fLnPtHigh);
            aL = std::min(std::max(fTailAL[0][i] + fTailAL[1][i] * x + fTailAL[2][i] * x * x, 0.5), 5.0);
            aR = std::min(std::max(fTailAR[0][i] + fTailAR[1][i] * x + fTailAR[2][i] * x * x, 0.5), 5.0);
            nL = fTailNL[i];
            nR = fTailNR[i];
        }

        JetParameters parameters(const double pt, const double eta) const {
            JetParameters p;
            p.eff = efficiency(pt, eta);
            p.mu = mu(pt, eta);
            p.sigma = sigma(pt, eta);
            tails(pt, eta, p.alphaL, p.nL, p.alphaR, p.nR);
            return p;
        }

        // Angular residual parameters (kind 0 = eta, 1 = phi) and the support [lo, hi] of Delta.
        // lo >= hi means the jet cannot be reconstructed inside the jet-ID eta range.
        JetParameters angular(const int kind, const double pt, const double eta, double &lo, double &hi) const {
            const Angular &a = kind == 0 ? fEta : fPhi;
            const size_t i = row(a.edges, eta);
            const double p = std::min(std::min(std::max(pt, a.ptLow), a.ptHigh), a.ptMax[i]);
            const double x = std::log(p);
            JetParameters q;
            q.eff = 1.;
            q.mu = a.d[0][i] + a.d[1][i] * x + a.d[2][i] * x * x + a.d[3][i] / p;
            q.sigma = std::sqrt(std::max(a.n[i] * std::abs(a.n[i]) / (p * p) + a.s[i] * a.s[i] / p + a.c[i] * a.c[i], 1e-12));
            const size_t t = row(a.tailEdges, eta);
            const double xl = std::min(std::max(std::log(pt), a.lnLow), a.lnHigh);
            q.alphaL = std::min(std::max(a.aL[0][t] + a.aL[1][t] * xl + a.aL[2][t] * xl * xl, 0.5), 5.0);
            q.alphaR = std::min(std::max(a.aR[0][t] + a.aR[1][t] * xl + a.aR[2][t] * xl * xl, 0.5), 5.0);
            q.nL = a.nL[t];
            q.nR = a.nR[t];
            lo = a.deltaLow;
            hi = a.deltaHigh;
            if (a.jetEtaMax > 0.) {
                lo = std::max(lo, -a.jetEtaMax - eta);
                hi = std::min(hi, a.jetEtaMax - eta);
            }
            return q;
        }

        // Closed-form inverse CDF of the core + power-law density truncated to [rMin, rMax].
        static double sampleR(double u, const JetParameters &p, const double rMin = 0., const double rMax = 2.) {
            const double aL = p.alphaL, nL = p.nL, aR = p.alphaR, nR = p.nR;
            const double sqrtHalfPi = std::sqrt(TMath::Pi() / 2.);
            const double erfAL = std::erf(aL / std::sqrt(2.));
            const double iLeft = std::exp(-0.5 * aL * aL) * (nL / aL) / (nL - 1.);
            const double iCore = sqrtHalfPi * (std::erf(aR / std::sqrt(2.)) + erfAL);
            const double iRight = std::exp(-0.5 * aR * aR) * (nR / aR) / (nR - 1.);
            const double total = iLeft + iCore + iRight;
            auto logNorm = [](double a, double n) { return n * std::log(n / a) - 0.5 * a * a; };
            auto rawCdf = [&](double t) {
                if (t < -aL) {
                    return std::exp(logNorm(aL, nL) + (1. - nL) * std::log(std::max(nL / aL - aL - t, 1e-300))) / (nL - 1.);
                }
                if (t <= aR) return iLeft + sqrtHalfPi * (std::erf(t / std::sqrt(2.)) + erfAL);
                return total - std::exp(logNorm(aR, nR) + (1. - nR) * std::log(std::max(nR / aR - aR + t, 1e-300))) / (nR - 1.);
            };
            u = std::min(std::max(u, 1e-15), 1. - 1e-15);
            const double lo = rawCdf((rMin - p.mu) / p.sigma);
            const double hi = rawCdf((rMax - p.mu) / p.sigma);
            const double c = lo + u * (hi - lo);
            double t{0.};
            if (c <= iLeft) {
                t = nL / aL - aL - std::exp((std::log(c * (nL - 1.)) - logNorm(aL, nL)) / (1. - nL));
            }
            else if (c <= iLeft + iCore) {
                const double arg = std::min(std::max((c - iLeft) / sqrtHalfPi - erfAL, -1. + 1e-16), 1. - 1e-16);
                t = std::sqrt(2.) * TMath::ErfInverse(arg);
            }
            else {
                t = std::exp((std::log((total - c) * (nR - 1.)) - logNorm(aR, nR)) / (1. - nR)) - (nR / aR - aR);
            }
            return std::min(std::max(p.mu + p.sigma * t, rMin), rMax);
        }

        const std::string &path() const { return fPath; }
        const std::string &version() const { return fVersion; }
        const std::string &inputMd5() const { return fInputMd5; }

    private:
        struct Angular {
            std::vector<double> edges, n, s, c, ptMax, tailEdges, nL, nR;
            std::array<std::vector<double>, 4> d;
            std::array<std::vector<double>, 3> aL, aR;
            double ptLow{30.5}, ptHigh{800.}, lnLow{0.}, lnHigh{10.}, deltaLow{-0.4}, deltaHigh{0.4}, jetEtaMax{0.};
        };
        std::string fPath;
        std::string fVersion{"unknown"};
        std::string fInputMd5{"unknown"};
        Angular fEta, fPhi;
        std::vector<double> fEffEdges, fEffP0, fEffP1, fEffP2;
        double fEffPtMin{20.};
        std::vector<double> fCoreEdges, fJesC0, fJesC1, fJesC2, fJerN, fJerS, fJerC, fCorePtMax;
        double fCorePtLow{30.5}, fCorePtHigh{800.};
        std::vector<double> fTailEdges, fTailNL, fTailNR;
        std::array<std::vector<double>, 3> fTailAL, fTailAR;
        double fLnPtLow{0.}, fLnPtHigh{10.};
};

// Smeared-gen response configuration (set in main before booking; nullptr = feature off).
std::unique_ptr<SmearedGenModel> gSmearedGenModel{};
std::string gSmearedGenContract{};
// Hash-round offsets of the smeared-gen random streams (normalDeviate). Reserved elsewhere:
// 0 .. nSmearRuns*nGen (gen-dijet smearing), 4000000 + (gen smeared with JES/JER family).
constexpr int kSmearedGenReplicas = 20;
constexpr int kSmearedGenResponseRound = 1000000;
constexpr int kSmearedGenEfficiencyRound = 2000000;
constexpr int kSmearedGenStochasticRound = 3000000;
constexpr int kSmearedGenEtaRound = 5000000;   // pass 2: Delta eta draw
constexpr int kSmearedGenPhiRound = 6000000;   // pass 2: Delta phi draw

//________________
class JERSmearingHelper {
    public:
        /// Constructor
        JERSmearingHelper() {
            fJERSmearFuncVsPt = std::make_unique<TF1>("fJERSmearFuncVsPt", "sqrt( [0]*[0] + [1]*[1]/x )", 30., 800.);
            fJERSmearFuncVsPt->SetParameters(0.04360, 0.81815); // Default parameters (Pb-going direction for pPb 8.16 TeV collisions)
        }

        /// Destructor
        ~JERSmearingHelper() {
            if (fJERSmearFuncVsPt) fJERSmearFuncVsPt.reset();
        }

        /// Set resolution smearing function parameters
        void setJERSmearingFuncVsPtParams(const double &param0, const double &param1) {
            if (!fJERSmearFuncVsPt) throw std::runtime_error("Invalid TF1 passed to JERSmearingHelper");
            fJERSmearFuncVsPt->SetParameters(param0, param1);
        }

        /// Add a JER smearing function for a given pt range
        void addJERSmearingFuncVsEta(const double &ptLow, const double &ptHigh, std::unique_ptr<TF1> fJERSmearFunc) {
            if (!fJERSmearFunc) throw std::runtime_error("Invalid TF1 passed to JERSmearingHelper");
            JERSmearingFuncVsEta jerFunc;
            jerFunc.fPtLow = ptLow;
            jerFunc.fPtHigh = ptHigh;
            jerFunc.fJERSmearFuncVsEta = std::move(fJERSmearFunc);
            fJERSmearFuncVsEtaVec.push_back(std::move(jerFunc));
        }

        /// Return the JER value for given pt and eta
        double evalJERScalingFactorForPtEta(const double &pt, const double &eta) const {
            if ( std::abs(eta) < 0.8 || std::abs(eta) > 2.6 ) {
                return 1.0; // No EXTRA eta multiplier; the base pT resolution still applies
            }
            else {
                for (const auto &jerFunc : fJERSmearFuncVsEtaVec) {
                    if (pt >= jerFunc.fPtLow && pt < jerFunc.fPtHigh) {
                        return jerFunc.fJERSmearFuncVsEta->Eval(eta);
                    }
                }                
            }
            return 1.0; // Return 1 if no matching pt range found
        }
        
        /// Return JER scaling factor for the default, up and down variations. Default is -99 (return 1.0)
        double JERScaleFactorSystematics(const float &eta, const int &variation = -99) const {
            // Implementation for getting JER scaling factors
            if (variation == 0) {
                // Default JER scaling factor
                for (size_t i = 0; i < fJerEtaLow.size(); ++i) {
                    if (eta >= fJerEtaLow[i] && eta < fJerEtaHi[i]) {
                        return fJerDef[i];
                    }
                }
            } 
            else if (variation == -1) {
                // Down variation
                for (size_t i = 0; i < fJerEtaLow.size(); ++i) {
                    if (eta >= fJerEtaLow[i] && eta < fJerEtaHi[i]) {
                        return fJerLow[i];
                    }
                }
            } 
            else if (variation == 1) {
                // Up variation
                for (size_t i = 0; i < fJerEtaLow.size(); ++i) {
                    if (eta >= fJerEtaLow[i] && eta < fJerEtaHi[i]) {
                        return fJerHi[i];
                    }
                }
            }
            else {
                return 1.0; // No variation specified, return 1
            }
            return 1.0; // No scale factor is defined outside the configured eta bins
        }

        // Fractional MC resolution sigma(pT)/pT, distinct from the data/MC SF.
        // Clamp the evaluation point, not the jet momentum, to the fit domain.
        double resolution(const float pt, const float eta, const bool useEtaDependence) const {
            if (fParametrisation) return fParametrisation->jer(pt, eta, useEtaDependence);
            if ( !fJERSmearFuncVsPt ) {
                throw std::runtime_error("JERSmearingHelper: JER smearing function not set.");
            }
            double value{0.};
            if ( pt <= 30.) {
                value = fJERSmearFuncVsPt->Eval(31.);
            }
            else if ( pt >= 800.) {
                value = fJERSmearFuncVsPt->Eval(799.);
            }
            else {
                value = fJERSmearFuncVsPt->Eval(pt);
            }
            if (useEtaDependence) value *= evalJERScalingFactorForPtEta(pt, eta);
            return value;
        }

        /// Hash-based standard-normal draw. The entropy follows the CMS JER
        /// recommendation: jet kinematics, event rho, and event identity. The
        /// round distinguishes optional pseudo-experiment replicas. Because the
        /// JER variation is deliberately absent: all branches share one draw.
        /// The caller freezes the initial jet index before any response sort
        /// and combines it with the replica index to form round.
        double normalDeviate(const float jetPt, const float jetEta, const float rho,
                             const UInt_t runId, const UInt_t lumiId,
                             const ULong64_t eventId, const int round) const {
            auto floatBits = [](const float value) {
                std::uint32_t bits{0};
                std::memcpy(&bits, &value, sizeof(bits));
                return static_cast<std::uint64_t>(bits);
            };
            auto mix = [](std::uint64_t value) {
                value += 0x9e3779b97f4a7c15ULL;
                value = (value ^ (value >> 30)) * 0xbf58476d1ce4e5b9ULL;
                value = (value ^ (value >> 27)) * 0x94d049bb133111ebULL;
                return value ^ (value >> 31);
            };
            std::uint64_t state = mix(eventId);
            state = mix(state ^ (static_cast<std::uint64_t>(runId) << 32) ^ lumiId);
            state = mix(state ^ floatBits(jetPt));
            state = mix(state ^ (floatBits(jetEta) << 1));
            state = mix(state ^ (floatBits(rho) << 2));
            state = mix(state ^ static_cast<std::uint64_t>(round));
            const double u1 = (static_cast<double>((mix(state) >> 11) + 1ULL)) /
                              (static_cast<double>(1ULL << 53) + 1.0);
            const double u2 = (static_cast<double>((mix(state ^ 0xd1b54a32d192ed03ULL) >> 11) + 1ULL)) /
                              (static_cast<double>(1ULL << 53) + 1.0);
            return std::sqrt(-2.0 * std::log(u1)) * std::cos(TMath::TwoPi() * u2);
        }

        float smearRecoMomentum(const float recoPt, const float refPt, const float eta,
                                const double scaleFactor, const bool useEtaDependence,
                                const JERSmearingMode mode, const bool hasGoodGenMatch,
                                const double normal) const {
            // Hybrid rescales an existing reco-truth residual. Stochastic adds
            // only the extra width needed beyond MC; SF<1 cannot sharpen an
            // unmatched jet, so its additional stochastic width is zero.
            // TruthToPseudoReco instead models the FULL resolution around truth.
            const double jer = resolution(recoPt, eta, useEtaDependence);
            double smearedPt{recoPt};
            if (mode == JERSmearingMode::Hybrid && hasGoodGenMatch) {
                smearedPt = refPt + scaleFactor * (recoPt - refPt);
            }
            else if (mode != JERSmearingMode::TruthToPseudoReco) {
                const double extraWidth = jer * std::sqrt(std::max(scaleFactor * scaleFactor - 1.0, 0.0));
                smearedPt = recoPt * (1.0 + normal * extraWidth);
            }
            else {
                smearedPt = refPt * (1.0 + normal * scaleFactor * jer);
            }
            if (!std::isfinite(smearedPt) || smearedPt <= 0.) {
                return mode == JERSmearingMode::TruthToPseudoReco ? refPt : recoPt;
            }
            return static_cast<float>(smearedPt);
        }

        /// Load the per-sample factorised JES/JER (replaces the built-in base TF1 and eta factors).
        void setParametrisation(std::unique_ptr<JESJERParametrisation> parametrisation) {
            fParametrisation = std::move(parametrisation);
        }
        const JESJERParametrisation *parametrisation() const { return fParametrisation.get(); }

        /// MC-level pseudo-reco from truth with the MC JES and eta-dependent JER (no data/MC SF):
        /// pT * (JES + normal * JER). Requires a loaded parametrisation.
        float smearTruthMomentumWithJes(const float refPt, const float eta, const double normal) const {
            if (!fParametrisation) throw std::runtime_error("JERSmearingHelper: no JES/JER parametrisation loaded");
            const double smearedPt = refPt * (fParametrisation->jes(refPt, eta) +
                                              normal * fParametrisation->jer(refPt, eta, true));
            if (!std::isfinite(smearedPt) || smearedPt <= 0.) return refPt;
            return static_cast<float>(smearedPt);
        }

        float smearTruthMomentum(const float refPt, const float eta, const double scaleFactor,
                                 const bool useEtaDependence, const double normal) const {
            const double smearedPt = refPt * (1.0 + normal * scaleFactor * resolution(refPt, eta, useEtaDependence));
            if (!std::isfinite(smearedPt) || smearedPt <= 0.) return refPt;
            return static_cast<float>(smearedPt);
        }

    private:
        // Per-sample factorised JES/JER (MC); when set, resolution() uses it exclusively.
        std::unique_ptr<JESJERParametrisation> fParametrisation;
        // JER as a function of pt for -0.8 < eta < 0.8
        std::unique_ptr<TF1> fJERSmearFuncVsPt;
        // Vector to hold JER smearing functions for different pt and eta ranges
        std::vector<JERSmearingFuncVsEta> fJERSmearFuncVsEtaVec;
        // Data/MC JER scale factors from Summer16_25nsV1b_MC_SF_AK4PF.txt:
        // https://github.com/cms-jet/JRDatabase/blob/master/textFiles/Summer16_25nsV1b_MC/Summer16_25nsV1b_MC_SF_AK4PF.txt
        std::vector<float> fJerEtaLow{-5.191, -3.139, -2.964, -2.853, -2.500, -2.322, -2.043, -1.930, -1.740, -1.305, -1.131, -0.783, -0.522, 0.000, 0.522, 0.783, 1.131, 1.305, 1.740, 1.930, 2.043, 2.322, 2.500, 2.853, 2.964, 3.139};
        std::vector<float> fJerEtaHi{-3.139, -2.964, -2.853, -2.500, -2.322, -2.043, -1.930, -1.740, -1.305, -1.131, -0.783, -0.522, 0.000, 0.522, 0.783, 1.131, 1.305, 1.740, 1.930, 2.043, 2.322, 2.500, 2.853, 2.964, 3.139, 5.191};
        std::vector<float> fJerDef{1.1922, 1.1869, 1.7788, 1.3418, 1.2963, 1.1512, 1.1426, 1.1000, 1.1278, 1.1609, 1.1464, 1.1948, 1.1595, 1.1595, 1.1948, 1.1464, 1.1609, 1.1278, 1.1000, 1.1426, 1.1512, 1.2963, 1.3418, 1.7788, 1.1869, 1.1922};
        std::vector<float> fJerLow{1.0434, 1.0626, 1.578, 1.1327, 1.0592, 1.0372, 1.0212, 0.9921, 1.0292, 1.0584, 1.0832, 1.1296, 1.095, 1.095, 1.1296, 1.0832, 1.0584, 1.0292, 0.9921, 1.0212, 1.0372, 1.0592, 1.1327, 1.578, 1.0626, 1.0434};
        std::vector<float> fJerHi{1.341, 1.3112, 1.9796, 1.5509, 1.5334, 1.2652, 1.264, 1.2079, 1.2264, 1.2634, 1.2096, 1.26, 1.224, 1.224, 1.26, 1.2096, 1.2634, 1.2264, 1.2079, 1.264, 1.2652, 1.5334, 1.5509, 1.9796, 1.3112, 1.341};
};

//________________
struct GenJet {
    float pt;
    float eta;
    float phi;
    float smearedPt;
};

//________________
struct RecoJet {
    float recoPtRaw;
    float recoPt;
    float recoEta;
    float recoPhi;
    float recoPfNHF;
    float recoPfNEF;
    float recoPfCHF;
    float recoPfMUF;
    float recoPfCEF;
    int  recoPfCHM;
    int  recoPfCEM;
    int  recoPfNHM;
    int  recoPfNEM;
    int  recoPfMUM;
    float recoTrackMaxPt;
    float refPt;
    float refEta;
    float refPhi;

    float recoPtJeuUp;
    float recoPtJeuDown;

    // Historical name: in Hybrid/Stochastic modes this is SMEARED RECO pT;
    // only TruthToPseudoReco constructs it around the matched reference pT.
    float refPtSmeared; // unit-SF JER with the base resolution
    float refPtSmearedEta = -1.f; // unit-SF JER with eta-dependent resolution
    float refPtSmearedJerDef = -1.f;
    float refPtSmearedJerUp = -1.f;
    float refPtSmearedJerDown = -1.f;
    // All existing output branches: unit, x2, x0.9, base Down/Def/Up,
    // eta-dependent Down/Def/Up. Cache travels with the jet through sorting.
    std::array<float, 9> jerMomenta{};
    int smearingIndex = -1; // index in initial corrected-pT ordering, before response sorts
};

// Cache every branch from ONE draw before any response-specific sorting.
// The caller supplies a replica draw hashed with the stable initial jet index.
void cacheRecoJetSmearing(RecoJet &jet, const JERSmearingHelper &jer,
                         JERSmearingMode mode, bool useEtaDependentJER,
                         double normal) {
    const bool hasReference = jet.refPt > 0.;
    auto momentum = [&](double sf, bool etaDependent) -> float {
        if (!hasReference && mode == JERSmearingMode::TruthToPseudoReco) return -1.f;
        const double dEta = hasReference ? jet.recoEta - jet.refEta : 0.;
        const double dPhi = hasReference ? std::remainder(
            static_cast<double>(jet.recoPhi - jet.refPhi), TMath::TwoPi()) : 0.;
        const double resolution = jer.resolution(jet.recoPt, jet.recoEta, etaDependent);
        const bool goodMatch = hasReference && std::hypot(dEta, dPhi) < 0.2 &&
            std::abs(jet.recoPt - jet.refPt) < 3.0 * resolution * jet.recoPt;
        return jer.smearRecoMomentum(jet.recoPt, hasReference ? jet.refPt : jet.recoPt,
                                     jet.recoEta, sf, etaDependent, mode, goodMatch, normal);
    };
    jet.refPtSmeared = momentum(1., false);
    jet.refPtSmearedEta = momentum(1., true);
    for (int scale = 0; scale < 9; ++scale) {
        double sf = scale == 1 ? 2. : scale == 2 ? 0.9f : 1.;
        if (scale >= 3) sf = jer.JERScaleFactorSystematics(
            jet.recoEta, (scale == 3 || scale == 6) ? -1 :
                         (scale == 4 || scale == 7) ? 0 : 1);
        jet.jerMomenta[scale] = momentum(sf, useEtaDependentJER || scale >= 6);
    }
    jet.refPtSmearedJerDown = jet.jerMomenta[3];
    jet.refPtSmearedJerDef = jet.jerMomenta[4];
    jet.refPtSmearedJerUp = jet.jerMomenta[5];
}

//________________
/// Find the two highest-pT jets without sorting the full collection.
/// Fall back to the original copy-and-sort behavior when equal or non-finite
/// pT values make the ordering ambiguous.
template <typename Jet, typename GetPt>
std::pair<const Jet*, const Jet*> selectLeadingTwo(const std::vector<Jet> &jets,
                                                   GetPt getPt,
                                                   std::vector<Jet> &sortFallback) {
    const Jet *leading = &jets[0];
    const Jet *subleading = &jets[1];
    if (getPt(*subleading) > getPt(*leading)) {
        std::swap(leading, subleading);
    }

    bool requiresSortFallback = !std::isfinite(getPt(*leading)) || !std::isfinite(getPt(*subleading));
    for (size_t iJet = 2; iJet < jets.size(); ++iJet) {
        const Jet *jet = &jets[iJet];
        const auto pt = getPt(*jet);
        if (!std::isfinite(pt)) requiresSortFallback = true;

        if (pt > getPt(*leading)) {
            subleading = leading;
            leading = jet;
        }
        else if (pt > getPt(*subleading)) {
            subleading = jet;
        }
    }

    const auto leadingPt = getPt(*leading);
    const auto subleadingPt = getPt(*subleading);
    for (const auto &jet : jets) {
        const Jet *jetAddress = &jet;
        if ((jetAddress != leading && getPt(jet) == leadingPt) ||
            (jetAddress != subleading && getPt(jet) == subleadingPt)) {
            requiresSortFallback = true;
            break;
        }
    }

    if (requiresSortFallback) {
        sortFallback.assign(jets.begin(), jets.end());
        std::sort(sortFallback.begin(), sortFallback.end(), [&](const Jet &a, const Jet &b) {
            return getPt(a) > getPt(b);
        });
        return {&sortFallback[0], &sortFallback[1]};
    }

    return {leading, subleading};
}

//________________
/// Define the histograms for the analysis
// Direct-fill diagnostics; Found means two distinct counterparts anywhere in
// the good-reco/gen collection, not necessarily its leading pair.
struct UnfoldingPairHistograms {
    std::unique_ptr<TH2D> hRecoDijetPtEtaCMMatchedGenSelected[nEtaCuts];
    std::unique_ptr<TH2D> hRecoDijetPtEtaCMMatchedGenFound[nEtaCuts];
    std::unique_ptr<TH2D> hGenDijetPtEtaCMSelectedRecoFound[nEtaCuts];
    std::unique_ptr<TH2D> hGenDijetPtEtaCMSelectedRecoNotFound[nEtaCuts];
    std::unique_ptr<TH2D> hGenDijetPtEtaCMMatchedRecoSelected[nEtaCuts];
    std::unique_ptr<TH2D> hRecoDijetPtEtaCMSelectedGenNotFound[nEtaCuts];
};

// Extended truth is the same-event global gen-leading pair, irrespective of
// gen cuts. The category distinguishes outside-fiducial (1) and fiducial (2).
struct ExtendedUnfoldingHistograms {
    std::unique_ptr<THnSparseD> response[nEtaCuts];
    std::unique_ptr<THnSparseD> truth[nEtaCuts];
    std::unique_ptr<THnSparseD> matchedTruth[nEtaCuts];
    std::unique_ptr<THnSparseD> miss[nEtaCuts];
    std::unique_ptr<TH2D> measured[nEtaCuts];
    std::unique_ptr<TH2D> matchedMeasured[nEtaCuts];
    std::unique_ptr<TH2D> fake[nEtaCuts];
};

// Extended response with reco control regions (analysis_contract::dijetRegion).
// Same event, weight, pair (global leading two jets) and measured momenta as
// ExtendedUnfoldingHistograms. Gen region 0..5 (0 = none, 1 = fiducial) on the
// truth side; reco region 1..5 on the measured side (0 = not measured).
struct RegionUnfoldingHistograms {
    std::unique_ptr<THnSparseD> response[nEtaCuts];  // genPt, genEta, genRegion, recoPt, recoEta, recoRegion
    std::unique_ptr<THnSparseD> truth[nEtaCuts];     // genPt, genEta, genRegion (every event with two gen jets)
    std::unique_ptr<THnSparseD> miss[nEtaCuts];      // two gen jets, reco region 0
    std::unique_ptr<TH3D> measured[nEtaCuts];        // recoPt, recoEta, recoRegion
    std::unique_ptr<TH3D> fake[nEtaCuts];            // reco region >= 1 without two gen jets
};

struct Histograms {
    //
    // Event level histograms
    //
    std::unique_ptr<TH1D> hVzRaw;
    std::unique_ptr<TH1D> hPtHatUnweighted;
    std::unique_ptr<TH1D> hPtHat;
    std::unique_ptr<TH1D> hVzUnweighted;
    std::unique_ptr<TH1D> hVz;

    std::unique_ptr<TH2D> hGenDijetPtAveOverPtHatVsPtHat;
    std::unique_ptr<TH2D> hGenDijetPtAveOverPtHatVsPtHatPass;
    std::unique_ptr<TH2D> hGenLeadJetPtOverPtHatVsPtHat;
    std::unique_ptr<TH2D> hGenLeadJetPtOverPtHatVsPtHatPass;
    std::unique_ptr<TH2D> hRecoDijetPtAveOverPtHatVsPtHat;
    std::unique_ptr<TH2D> hRecoDijetPtAveOverPtHatVsPtHatPass;
    std::unique_ptr<TH2D> hRecoLeadJetPtOverPtHatVsPtHat;
    std::unique_ptr<TH2D> hRecoLeadJetPtOverPtHatVsPtHatPass;

    //
    // Gen level histograms
    //

    // Gen jet histograms
    std::unique_ptr<TH2D> hGenInclusiveJetPtEtaLabUnflippedUnweighted;
    std::unique_ptr<TH2D> hGenInclusiveJetPtEtaLabUnflipped;
    std::unique_ptr<TH2D> hGenInclusiveJetPtEtaLab;
    std::unique_ptr<TH2D> hGenInclusiveJetPtEtaCM;
    std::unique_ptr<TH1D> hGenInclusiveJetEtaCMShiftedUnweighted[nEtaShifts];
    std::unique_ptr<TH1D> hGenInclusiveJetEtaCMShifted[nEtaShifts];
    std::unique_ptr<TH2D> hGenInclusiveJetPtEtaStdBins;
    std::unique_ptr<TH2D> hGenInclusiveJetPtPtHat;

    std::unique_ptr<TH3D> hGenInclusiveJetJESDefPtEta;
    std::unique_ptr<TH3D> hGenInclusiveJetJESDefExtraPtEta;
    std::unique_ptr<TH3D> hGenInclusiveJetJESDefDoublePtEta;
    std::unique_ptr<TH3D> hGenInclusiveJetJESDefNinetyPtEta;

    std::unique_ptr<TH2D> hGenInclusiveJetDefPtEtaFlipped;
    std::unique_ptr<TH2D> hGenInclusiveJetDefExtraPtEtaFlipped;
    // Gen jets smeared with the MC JES and eta-dependent JER (no data/MC SF), all gen jets,
    // 10 replicas per jet at weight/10 (directly comparable with hGenInclusiveJetPtEta*).
    std::unique_ptr<TH3D> hGenInclusiveJetJESSmearedJesPtEta;
    std::unique_ptr<TH2D> hGenInclusiveJetSmearedJesPtEtaLabUnflipped;
    std::unique_ptr<TH2D> hGenInclusiveJetSmearedJesPtEtaLab;
    std::unique_ptr<TH2D> hGenInclusiveJetSmearedJesPtEtaCM;
    std::unique_ptr<TH2D> hGenInclusiveJetDefDoublePtEtaFlipped;
    std::unique_ptr<TH2D> hGenInclusiveJetDefNinetyPtEtaFlipped;

    // Gen dijet histograms
    std::unique_ptr<TH1D> hGenDijetPtAve;
    std::unique_ptr<TH1D> hGenDijetEtaCMShiftedUnweighted[nEtaShifts];
    std::unique_ptr<TH1D> hGenDijetEtaCMShifted[nEtaShifts];

    std::unique_ptr<TH2D> hGenDijetPtEtaLabUnflipped;
    std::unique_ptr<TH2D> hGenDijetPtEtaLab;
    std::unique_ptr<TH2D> hGenDijetPtEtaCM;

    std::unique_ptr<TH2D> hGenDijetPtEtaLabArr[nEtaCuts];
    std::unique_ptr<TH2D> hGenDijetPtEtaCMArr[nEtaCuts];
    std::unique_ptr<THnSparseD> hGenDijetPtEtaCMXPbArr[nEtaCuts];
    std::unique_ptr<THnSparseD> hGenDijetPtEtaCMXpArr[nEtaCuts];
    std::unique_ptr<THnSparseD> hGenDijetPtEtaCMXPbOverXpArr[nEtaCuts];
    std::unique_ptr<TH2D> hGenDijetPtEtaCMControlledSampleArr[nEtaCuts];
    std::unique_ptr<TH2D> hGenDijetPtEtaCMStudiedSampleArr[nEtaCuts];
#ifdef DO_MIXED_PRIOR
    std::unique_ptr<TH2D> hGenDijetPtEtaCMMixedPriorArr[nEtaCuts];
#endif

    // Gen dijet smeared histograms
    std::unique_ptr<TH2D> hGenDijetDefPtEtaCMArr[nEtaCuts];
    std::unique_ptr<TH2D> hGenDijetDefExtraPtEtaCMArr[nEtaCuts];
    std::unique_ptr<TH2D> hGenDijetDefDoublePtEtaCMArr[nEtaCuts];
    std::unique_ptr<TH2D> hGenDijetDefNinetyPtEtaCMArr[nEtaCuts];

    ExtendedUnfoldingHistograms unfoldingExtended;
    ExtendedUnfoldingHistograms unfoldingExtendedJerDefExtra;
    // 60/40 split copies of the JerDefExtra family (same per-event flag as the nominal split)
    ExtendedUnfoldingHistograms unfoldingExtendedJerDefExtraControlled;
    ExtendedUnfoldingHistograms unfoldingExtendedJerDefExtraStudied;
    ExtendedUnfoldingHistograms unfoldingExtendedControlled;
    ExtendedUnfoldingHistograms unfoldingExtendedStudied;
    // Reco control-region response (MC); the smeared-gen family has no region counterpart
    RegionUnfoldingHistograms unfoldingRegion;
    RegionUnfoldingHistograms unfoldingRegionJerDefExtra;
    RegionUnfoldingHistograms unfoldingRegionJerDefExtraControlled;
    RegionUnfoldingHistograms unfoldingRegionJerDefExtraStudied;
    RegionUnfoldingHistograms unfoldingRegionControlled;
    RegionUnfoldingHistograms unfoldingRegionStudied;
    // Smeared-gen response (booked and written only when a smeared-gen model is loaded)
    ExtendedUnfoldingHistograms unfoldingExtendedSmearedGen;
    ExtendedUnfoldingHistograms unfoldingExtendedSmearedGenControlled;
    ExtendedUnfoldingHistograms unfoldingExtendedSmearedGenStudied;
    std::unique_ptr<TH3D> hGenInclusiveJetJESSmearedGenModelPtEta;  // pT'/pT_gen per kept pseudo-jet
    std::unique_ptr<TH3D> hGenInclusiveJetDeltaEtaSmearedGenModelPtEta;  // eta'-eta_gen per kept pseudo-jet
    std::unique_ptr<TH3D> hGenInclusiveJetDeltaPhiSmearedGenModelPtEta;  // phi'-phi_gen per kept pseudo-jet
    // Per-jet reco-ref eta/phi residuals (MC, always), input for eta smearing (pass 2)
    std::unique_ptr<TH3D> hRecoInclusiveJetDeltaEtaRefPtEta;
    std::unique_ptr<TH3D> hRecoInclusiveJetDeltaPhiRefPtEta;

    UnfoldingPairHistograms unfoldingPairs;
    UnfoldingPairHistograms unfoldingPairsJerDefExtra;
    UnfoldingPairHistograms unfoldingPairsControlled;
    UnfoldingPairHistograms unfoldingPairsStudied;

    // Unfolding histograms (response matrices and missing histograms)
    std::unique_ptr<THnSparseF> hGenDijetPtEtaCMVsRecoPtEtaCMArr[nEtaCuts];
    std::unique_ptr<THnSparseF> hGenDijetPtEtaCMVsRecoPtEtaCMControlledSampleArr[nEtaCuts];
    std::unique_ptr<THnSparseF> hGenDijetPtEtaCMVsRecoPtEtaCMStudiedSampleArr[nEtaCuts];
    // std::unique_ptr<THnSparseF> hRefDijetPtEtaCMVsRecoPtEtaCMArr[nEtaCuts];
    std::unique_ptr<TH2D> hGenDijetPtEtaCMMissArr[nEtaCuts];
    std::unique_ptr<TH2D> hGenDijetPtEtaCMMissControlledSampleArr[nEtaCuts];
    std::unique_ptr<TH2D> hGenDijetPtEtaCMMissStudiedSampleArr[nEtaCuts];
    std::unique_ptr<TH2D> hRecoDijetPtEtaCMFakeArr[nEtaCuts];
    std::unique_ptr<TH2D> hRecoDijetPtEtaCMFakeControlledSampleArr[nEtaCuts];
    std::unique_ptr<TH2D> hRecoDijetPtEtaCMFakeStudiedSampleArr[nEtaCuts];
    std::unique_ptr<THnSparseF> hGenDijetPtEtaCMVsRecoJerDefExtraPtEtaCMArr[nEtaCuts];
    std::unique_ptr<TH2D> hGenDijetPtEtaCMMissJerDefExtraArr[nEtaCuts];
    std::unique_ptr<TH2D> hRecoDijetPtEtaCMFakeJerDefExtraArr[nEtaCuts];
    std::unique_ptr<TH1D> hUnfoldingPairClassificationArr[nEtaCuts];
    std::unique_ptr<TH1D> hUnfoldingPairClassificationJerDefExtraArr[nEtaCuts];

    //
    // Ref-selected level histograms
    //
    std::unique_ptr<TH2D> hRefSelDijetPtEtaCMArr[nEtaCuts];

    //
    // Reco level histograms
    //

    // Reco jet histograms
    std::unique_ptr<TH2D> hRecoInclusiveJetPtEtaLabUnflippedUnweighted;
    std::unique_ptr<TH2D> hRecoInclusiveJetRawPtEtaLabUnflipped;
    std::unique_ptr<TH2D> hRecoInclusiveJetPtEtaLabUnflipped;
    std::unique_ptr<TH2D> hRecoInclusiveJetPtRawEtaLab;
    std::unique_ptr<TH2D> hRecoInclusiveJetPtEtaLab;
    std::unique_ptr<TH2D> hRecoInclusiveJetPtRawEtaCM;
    std::unique_ptr<TH2D> hRecoInclusiveJetPtEtaCM;
    std::unique_ptr<TH2D> hRecoInclusiveJetTrkMaxPtEtaLabUnflipped;
    std::unique_ptr<TH2D> hRecoInclusiveJetTrkMaxPtRawEtaLab;
    std::unique_ptr<TH2D> hRecoInclusiveJetTrkMaxPtEtaLab;
    std::unique_ptr<TH2D> hRecoInclusiveJetTrkMaxPtRawEtaCM;
    std::unique_ptr<TH2D> hRecoInclusiveJetTrkMaxPtEtaCM;
    std::unique_ptr<TH2D> hRecoInclusiveJetNoSelPtEtaLabUnflipped;
    std::unique_ptr<TH2D> hRecoInclusiveJetNoSelPtRawEtaLab;
    std::unique_ptr<TH2D> hRecoInclusiveJetNoSelPtEtaLab;
    std::unique_ptr<TH2D> hRecoInclusiveJetNoSelPtRawEtaCM;
    std::unique_ptr<TH2D> hRecoInclusiveJetNoSelPtEtaCM;
    // std::unique_ptr<TH1D> hRecoInclusiveJetEtaCMShiftedUnweighted[nEtaShifts];
    // std::unique_ptr<TH1D> hRecoInclusiveJetEtaCMShifted[nEtaShifts];
    std::unique_ptr<TH2D> hRecoInclusiveJetPtEtaStdBins;
    std::unique_ptr<TH3D> hRecoInclusiveJetJESPtEta;
    std::unique_ptr<TH3D> hRecoInclusiveJetJESDefNoSFPtEta;   // JER default variation for reco inclusive jet histograms
    std::unique_ptr<TH3D> hRecoInclusiveJetJESDefDoublePtEta;   // JER default variation for reco inclusive jet histograms
    std::unique_ptr<TH3D> hRecoInclusiveJetJESDefNinetyPtEta;   // JER default variation for reco inclusive jet histograms
    std::unique_ptr<TH3D> hRecoInclusiveJetJESDefPtEta;   // JER default variation for reco inclusive jet histograms
    std::unique_ptr<TH3D> hRecoInclusiveJetJESUpPtEta;    // JER up variation for reco inclusive jet histograms
    std::unique_ptr<TH3D> hRecoInclusiveJetJESDownPtEta;  // JER down variation for reco inclusive jet histograms
    std::unique_ptr<TH2D> hRecoInclusiveJetPtPtHat;

    std::unique_ptr<TH2D> hRecoInclusiveJetPtEtaLabMatched;
    std::unique_ptr<TH2D> hRecoInclusiveJetPtEtaLabUnmatched;

    // Reco dijet histograms
    std::unique_ptr<TH2D> hRecoDijetPtEtaLabUnflipped;
    std::unique_ptr<TH2D> hRecoDijetPtEtaLab;
    std::unique_ptr<TH2D> hRecoDijetPtEtaCM;
    // Data only: reco pT_ave, eta_CM, control region 1..5 (|eta_CM| <= 1.9), JEC-corrected momenta
    std::unique_ptr<TH3D> hRecoDijetPtEtaCMRegion;
    std::unique_ptr<TH2D> hRecoDijetPtEtaCMRunArr[nDiagnosticRunHistograms];
    std::unique_ptr<TH2D> hRecoDijetPtEtaLabArr[nEtaCuts];
    std::unique_ptr<TH2D> hRecoDijetPtEtaCMArr[nEtaCuts];
    std::unique_ptr<TH2D> hRecoDijetPtEtaCMControlledSampleArr[nEtaCuts];
    std::unique_ptr<TH2D> hRecoDijetPtEtaCMStudiedSampleArr[nEtaCuts];
    
    std::unique_ptr<TH2D> hRecoDijetPtEtaCMArrJerDefNoSF[nEtaCuts];             // JER no SF variation for reco dijet histograms
    std::unique_ptr<TH2D> hRecoDijetPtEtaCMArrJerDefDoubleSF[nEtaCuts];         // JER default variation with double SF for reco dijet histograms
    std::unique_ptr<TH2D> hRecoDijetPtEtaCMArrJerDefNinetySF[nEtaCuts];         // JER default variation with 90% SF for reco dijet histograms

    std::unique_ptr<TH2D> hRecoDijetPtEtaCMArrJerUp[nEtaCuts];         // JER up variation for reco dijet histograms
    std::unique_ptr<TH2D> hRecoDijetPtEtaCMArrJerDown[nEtaCuts];       // JER down variation for reco dijet histograms
    std::unique_ptr<TH2D> hRecoDijetPtEtaCMArrJerDef[nEtaCuts];        // JER default variation for reco dijet histograms
    std::unique_ptr<TH2D> hRecoDijetPtEtaCMArrJerDownExtra[nEtaCuts];
    std::unique_ptr<TH2D> hRecoDijetPtEtaCMArrJerDefExtra[nEtaCuts];
    std::unique_ptr<TH2D> hRecoDijetPtEtaCMArrJerUpExtra[nEtaCuts];
    std::unique_ptr<TH2D> hRecoDijetPtEtaCMArrJerDefUnfold[nEtaCuts];        // JER default variation for reco dijet histograms for unfolding
    std::unique_ptr<TH2D> hRecoDijetPtEtaCMJerDefUnfoldControlledSampleArr[nEtaCuts];
    std::unique_ptr<TH2D> hRecoDijetPtEtaCMJerDefUnfoldStudiedSampleArr[nEtaCuts];
    std::unique_ptr<TH2D> hRecoDijetPtEtaCMArrJerDefExtraUnfold[nEtaCuts];

    std::unique_ptr<TH2D> hRecoDijetPtEtaCMArrJeuUp[nEtaCuts];         // JEU up variation for reco dijet histograms
    std::unique_ptr<TH2D> hRecoDijetPtEtaCMArrJeuDown[nEtaCuts];       // JEU down variation for reco dijet histograms

    //
    // Ref level histograms
    //

    // Ref jet histograms
    std::unique_ptr<TH2D> hRefInclusiveJetPtEtaLabUnflipped;
    std::unique_ptr<TH2D> hRefInclusiveJetPtEtaLab;
    std::unique_ptr<TH2D> hRefInclusiveJetPtEtaCM;
    std::unique_ptr<TH2D> hRefInclusiveJetTrkMaxPtEtaLabUnflipped;
    std::unique_ptr<TH2D> hRefInclusiveJetTrkMaxPtEtaLab;
    std::unique_ptr<TH2D> hRefInclusiveJetTrkMaxPtEtaCM;
    std::unique_ptr<TH2D> hRefInclusiveJetNoSelPtEtaLabUnflipped;
    std::unique_ptr<TH2D> hRefInclusiveJetNoSelPtEtaLab;
    std::unique_ptr<TH2D> hRefInclusiveJetNoSelPtEtaCM;
    std::unique_ptr<TH2D> hRefSelInclusiveJetPtEtaLabUnflipped;
    std::unique_ptr<TH2D> hRefSelInclusiveJetPtEtaLab;
    std::unique_ptr<TH2D> hRefSelInclusiveJetPtEtaCM;
    std::unique_ptr<TH2D> hRefSelInclusiveJetTrkMaxPtEtaLabUnflipped;
    std::unique_ptr<TH2D> hRefSelInclusiveJetTrkMaxPtEtaLab;
    std::unique_ptr<TH2D> hRefSelInclusiveJetTrkMaxPtEtaCM;
    std::unique_ptr<TH2D> hRefSelInclusiveJetNoSelPtEtaLabUnflipped;
    std::unique_ptr<TH2D> hRefSelInclusiveJetNoSelPtEtaLab;
    std::unique_ptr<TH2D> hRefSelInclusiveJetNoSelPtEtaCM;
    std::unique_ptr<TH2D> hRefInclusiveJetPtEtaStdBins;

    // Ref dijet histograms

    std::unique_ptr<TH2D> hRefDijetPtEtaLabUnflipped;
    std::unique_ptr<TH2D> hRefDijetPtEtaLab;
    std::unique_ptr<TH2D> hRefDijetPtEtaCM;

    std::unique_ptr<TH2D> hRefDijetPtEtaLabArr[nEtaCuts];
    std::unique_ptr<TH2D> hRecoDijetPtEtaLabPointingResArr[nEtaCuts];
    std::unique_ptr<TH2D> hRefDijetPtEtaLabPointingResArr[nEtaCuts];
    std::unique_ptr<TH2D> hRefDijetPtEtaLabPointingResRefPtAveArr[nEtaCuts];
    std::unique_ptr<TH2D> hRefDijetPtEtaCMArr[nEtaCuts];
    std::unique_ptr<TH2D> hRefDijetPtEtaCMControlledSampleArr[nEtaCuts];
    std::unique_ptr<TH2D> hRefDijetPtEtaCMStudiedSampleArr[nEtaCuts];

    std::unique_ptr<TH2D> hRefDijetPtEtaCMArrJerUp[nEtaCuts];         // JER up variation for ref dijet histograms
    std::unique_ptr<TH2D> hRefDijetPtEtaCMArrJerDown[nEtaCuts];       // JER down variation for ref dijet histograms
    std::unique_ptr<TH2D> hRefDijetPtEtaCMArrJerDef[nEtaCuts];        // JER default variation for ref dijet histograms

    // MC-only pointing diagnostic. Reco and legacy Ref use reconstructed pTave and
    // require a matched dijet pair. Reco applies the acceptance to reconstructed
    // jet eta, while Ref applies it to matched-reference jet eta.
    // RefPtAve retains that Ref population with matched-reference pTave on x.
    std::unique_ptr<TH2D> hRecoDijetPtEtaCMPointingResArr[nEtaCuts];
    std::unique_ptr<TH2D> hRefDijetPtEtaCMPointingResArr[nEtaCuts];
    std::unique_ptr<TH2D> hRefDijetPtEtaCMPointingResRefPtAveArr[nEtaCuts];

};

//________________
/// Vertex-z reweighting functions, one per MC generator and beam direction.
/// Each is a pol8 fit of the MC/Data ratio of unit-normalized post-selection
/// vz shapes (hVzUnweighted) in the stored frame (vz flipped for Pb-going MC and
/// p-going data, see processEvents), derived and validated in
/// hist_analysis/notebooks/02_mc_data_vz_reweighting.ipynb (2026-11-25 outputs,
/// minimum-bias data). Pairings: MC Pb-going <-> data p-going, MC p-going <->
/// data Pb-going. The MC event weight DIVIDES by the function (vzMcWeight).
struct VzWeightParameters {
    const char *label;
    std::array<double, 9> pol8;
};

/// Select the vz function for one invocation; throws for MC configurations
/// without a derived function. Not used for data.
/// @param isPp: pp collision system (official PYTHIA CP5)
/// @param isPythia: mcType 2 (PYTHIA, unembedded); otherwise mcType 1 (embedding)
/// @param isPbGoing: beam direction of the MC sample (isPbGoingDir)
VzWeightParameters vzWeightParameters(bool isPp, bool isPythia, bool isPbGoing) {
    if (isPp) {
        // Official CP5 pp MC: run with mcType 2 and isPbGoing=1 (pp_analyzeMc_cp5tune.py),
        // so its vz is flipped like Pb-going MC; paired with p-going MB data.
        if (!isPythia || !isPbGoing) {
            throw std::runtime_error("No vz weight function for pp MC other than PYTHIA CP5 "
                                     "run as Pb-going (mcType 2, isPbGoingDir 1)");
        }
        return {"pythia_cp5_pp_Pbgoing (vs MB data p-going)",
                {0.8497280749475392, 0.02074413786076992, 0.005471731473209356,
                 0.00016889320633421145, 2.5353078600018786e-05, 3.714187427774461e-07,
                 8.790803944505438e-08, 8.566850809182714e-09, 6.557625467883503e-10}};
    }
    if (isPythia) {
        if (isPbGoing) {
            return {"pythia_pPb_Pbgoing (vs MB data p-going)",
                    {0.846359490718918, -0.0034560624195979868, 0.004367665486367237,
                     2.7790001709449622e-05, 2.7415882912555378e-05, -1.878099741572752e-07,
                     -2.4677942827369378e-08, 2.2910088614227492e-09, 6.813660424752242e-10}};
        }
        return {"pythia_pPb_pgoing (vs MB data Pb-going)",
                {0.8608554772070396, 0.006376100519730658, 0.0034460545561189574,
                 -6.13228061435457e-05, 3.0063034255938733e-05, 2.8483458807605775e-07,
                 -6.144131254977537e-08, -3.4767703158985763e-09, 9.68789465420633e-10}};
    }
    if (isPbGoing) {
        return {"embedding_pPb_Pbgoing (vs MB data p-going)",
                {0.8462114449363278, -0.003287673640693929, 0.004335280579594057,
                 1.9574752415575695e-05, 2.9119618579579574e-05, -8.629671188897458e-08,
                 -4.121484729700038e-08, 1.9699139715554887e-09, 7.254415895772252e-10}};
    }
    return {"embedding_pPb_pgoing (vs MB data Pb-going)",
            {0.8609100105216301, 0.005835656018484983, 0.0033784592452201765,
             -2.0614653687253066e-05, 3.0847592466998955e-05, -2.3465247594913195e-07,
             -5.566971688073187e-08, -1.9135602297293454e-09, 9.387705085127184e-10}};
}

/// Multiplicative MC vz weight 1/f(vz). Call only for selected events
/// (|vz| <= 15 cm); a non-finite or non-positive f is an error, never clamped.
double vzMcWeight(TF1 &fVzWeight, const float &vz) {
    const double value = fVzWeight.Eval(vz);
    if (!std::isfinite(value) || value <= 0.) {
        throw std::runtime_error(Form("Invalid vz weight function value %g at vz = %g cm",
                                      value, static_cast<double>(vz)));
    }
    return 1. / value;
}

//________________
// Event weight calculation: (stored generator weight for pp | legacy pT-hat
// weighting for pPb) times the vz weight 1/fVzWeight(vz).
/// @param ptHat: event pT-hat read from hiEvtAnalyzer/HiTree/pthat
/// @param vz: the z position in the stored (direction-flipped) frame
/// @param fVzWeight: fitted MC/Data vz ratio; the weight divides by it
/// @param eventsInSample: the number of events in the sample (pPb only)
/// @param isPp: use the stored pp MC event weight without normalization
/// @param storedWeight: scalar Float_t weight from hiEvtAnalyzer/HiTree
/// @return the event weight
double eventWeight(const float &ptHat, const float &vz, TF1 &fVzWeight, Long64_t eventsInSample,
                   bool isPp = false, Float_t storedWeight = 1.f) {
    if (isPp) {
        if (!std::isfinite(storedWeight)) {
            throw std::runtime_error("Non-finite hiEvtAnalyzer/HiTree/weight in pp event");
        }
        return storedWeight * vzMcWeight(fVzWeight, vz);
    }

    // P04: eventsInSample is the entries in THIS invocation, before cuts.
    // Splitting one pT-hat sample into separately normalized outputs and adding
    // them changes its total normalization. Use a campaign-level convention
    // before interpreting merged pPb yields as a cross section.
    double genWeight = 1.0;
    const double vzWeight = vzMcWeight(fVzWeight, vz);
    // Half-open lookup intervals [low, high), consistent with isGoodEvent.
    // Legacy per-event cross-section coefficients times reference generated
    // counts. Their provenance/units require campaign validation; this code
    // does not obtain a cross section from the input forest metadata.
    if (ptHat >= 15.0 && ptHat < 30.)       { genWeight = 1.0404701e-06 * 961104 ; }
    else if (ptHat >= 30. && ptHat < 50.)   { genWeight = 7.7966624e-08 * 952110 ; }
    else if (ptHat >= 50. && ptHat < 80.)   { genWeight = 1.0016052e-08 * 952554 ; }
    else if (ptHat >= 80. && ptHat < 120.)  { genWeight = 1.3018269e-09 * 996844 ; }
    else if (ptHat >= 120. && ptHat < 170.)  { genWeight = 2.2648493e-10 * 964681 ; }
    else if (ptHat >= 170. && ptHat < 220.) { genWeight = 4.0879112e-11 * 999260 ; }
    else if (ptHat >= 220. && ptHat < 280.) { genWeight = 1.1898939e-11 * 964336 ; }
    else if (ptHat >= 280. && ptHat < 370.) { genWeight = 3.3364433e-12 * 995036 ; }
    else if (ptHat >= 370. && ptHat < 460.) { genWeight = 7.6612402e-13 * 958160 ; }
    else if (ptHat >= 460. && ptHat < 540.) { genWeight = 2.1341026e-13 * 981427 ; }
    else if (ptHat >= 540.)                  { genWeight = 7.9191586e-14 * 1000000; }
    genWeight /= eventsInSample;

    return genWeight * vzWeight;
}

//________________
/// Check if a reconstructed jet passes the selection criteria
/// @param recoJet: the reconstructed jet object
/// @param jetSelectionMethod: the jet selection method (0 - no selection, 1 - trackMax, 2 - jetIdTightLept, 3 - jetIdLoose)
/// @return true if the jet is good, false otherwise
bool isGoodRecoJet(const RecoJet &recoJet, const int &jetSelectionMethod) {
    // jetSelectionMethod: 0 - no selection, 1 - trackMax, 2 - jetIdTightLept, 3 - jetIdLoose

    bool debug = {false};
    if (debug) {
        std::cout << Form("\nJet parameters: ptRaw = %.2f, ptCorr = %.2f, eta = %.2f, phi = %.2f, NHF = %.3f, NEF = %.3f, CHF = %.3f, MUF = %.3f, CEF = %.3f, CHM = %d, PfCEM = %d, PfNHM = %d, PfNEM = %d, PfMUM = %d, trackMaxPt = %.2f, refPt = %.2f, refEta = %.2f jeuUp = %.2f, jeuDown = %.2f, refPtSmeared = %.2f\n",
                        recoJet.recoPtRaw, recoJet.recoPt, recoJet.recoEta, recoJet.recoPhi,
                        recoJet.recoPfNHF, recoJet.recoPfNEF, recoJet.recoPfCHF,
                        recoJet.recoPfMUF, recoJet.recoPfCEF, recoJet.recoPfCHM,
                        recoJet.recoPfCEM, recoJet.recoPfNHM, recoJet.recoPfNEM,
                        recoJet.recoPfMUM, recoJet.recoTrackMaxPt,
                        recoJet.refPt, recoJet.refEta, 
                        recoJet.recoPtJeuUp, recoJet.recoPtJeuDown, 
                        recoJet.refPtSmeared);
        std::cout << Form("Jet selection method: %d\n", jetSelectionMethod);
    }

    bool isGood = false;
    if (jetSelectionMethod == 0) {
        isGood = true; // No selection, all jets are good
    }
    else if (jetSelectionMethod == 1) {
        isGood = true;
        if ( std::abs(recoJet.recoEta) < 2.4 ) {
            if ( recoJet.recoTrackMaxPt / recoJet.recoPtRaw < 0.01 ) {
                isGood = false;
            }
            if ( recoJet.recoTrackMaxPt / recoJet.recoPtRaw > 0.98 ) {
                isGood = false;
            }
        }
    }
    else if (jetSelectionMethod == 2 || jetSelectionMethod == 3) {
        isGood = true;
        int chargedMult = recoJet.recoPfCHM + recoJet.recoPfCEM + recoJet.recoPfMUM;
        int neutralMult = recoJet.recoPfNHM + recoJet.recoPfNEM;
        int numberOfConstituents = chargedMult + neutralMult;

        float chargedEmFracCut{1.}, neutFracCut{1.};
        if ( jetSelectionMethod == 2 ) { 
            chargedEmFracCut = {0.9f};
            neutFracCut = {0.9f};
        }
        else {
            chargedEmFracCut = {0.99f};
            neutFracCut = {0.99f};
        }

        bool passNHF{false};
        bool passNEF{false};
        bool passNumOfConstituents{true};
        bool passMuonFrac{true};
        bool passChargedFrac{true};
        bool passChargedMult{true};
        bool passChargedEmFrac{true};
        bool passNeutralMult{true};

        if (debug) {
            std::cout << Form("chargedMult: %d, neutralMult: %d\n", chargedMult, neutralMult);
        }

        // Check cuts depending on jet pseudorapdity
        if ( std::abs( recoJet.recoEta ) <= 2.7 ) {
            
            passNHF = ( recoJet.recoPfNHF < neutFracCut ) ? true : false;
            passNEF = ( recoJet.recoPfNEF < neutFracCut ) ? true : false;
            passNumOfConstituents = ( numberOfConstituents > 1 ) ? true : false;

            if (debug) {
                std::cout << Form("|eta|<=2.7 NHF < neutHadronFrac: %4.3f < %4.3f -> %s\n", 
                                  recoJet.recoPfNHF, neutFracCut, 
                                  (passNHF)?Form("%sPASS%s",GREEN,RESET):Form("%sFAIL%s",RED,RESET));
                std::cout << Form("|eta|<=2.7 NEF < neutEMFrac: %4.3f < %4.3f -> %s\n", 
                                  recoJet.recoPfNEF, neutFracCut, 
                                  (passNEF)?Form("%sPASS%s",GREEN,RESET):Form("%sFAIL%s",RED,RESET));
                std::cout << Form("|eta|<=2.7 numOfConstituents > 1: %d > 1 -> %s\n", 
                                  numberOfConstituents, 
                                  (passNumOfConstituents)?Form("%sPASS%s",GREEN,RESET):Form("%sFAIL%s",RED,RESET));
            }

            if ( jetSelectionMethod == 2 ) { 
                passMuonFrac = ( recoJet.recoPfMUF < 0.8 ) ? true : false;
                if (debug) {
                    std::cout << Form("tightJetId |eta|<=2.7 MUF < 0.8: %4.3f < 0.8 -> %s\n", recoJet.recoPfMUF, (passMuonFrac)?Form("%sPASS%s",GREEN,RESET):Form("%sFAIL%s",RED,RESET));
                }
            } // if ( jetSelectionMethod == 2 )

            if( std::abs( recoJet.recoEta ) <= 2.4 ) {
                passChargedFrac = ( recoJet.recoPfCHF > 0 ) ? true : false;
                passChargedMult = ( chargedMult > 0 ) ? true : false;
                passChargedEmFrac = ( recoJet.recoPfCEF < chargedEmFracCut ) ? true : false;
                if (debug) {
                    std::cout << Form("|eta|<=2.4 CHF > 0: %4.3f > 0 -> %s\n", 
                                      recoJet.recoPfCHF, 
                                      (passChargedFrac)?Form("%sPASS%s",GREEN,RESET):Form("%sFAIL%s",RED,RESET));
                    std::cout << Form("|eta|<=2.4 chargedMult > 0: %d > 0 -> %s\n", 
                                      chargedMult, 
                                      (passChargedMult)?Form("%sPASS%s",GREEN,RESET):Form("%sFAIL%s",RED,RESET));
                    std::cout << Form("|eta|<=2.4 CEF < chargedEmFracCut: %4.3f < %4.3f -> %s\n", 
                                      recoJet.recoPfCEF, chargedEmFracCut, 
                                      (passChargedEmFrac)?Form("%sPASS%s",GREEN,RESET):Form("%sFAIL%s",RED,RESET));
                }
            } // if( std::abs( recoJetEta[jetIndex] ) <= 2.4 )

            

        } // if ( std::abs( recoJetEta[jetIndex] ) <= 2.7 )
        else if ( std::abs( recoJet.recoEta ) <= 3.0) {

            passNEF = ( recoJet.recoPfNEF > 0.01 ) ? true : false;
            passNHF = ( recoJet.recoPfNHF < 0.98 ) ? true : false;
            passNeutralMult = ( neutralMult > 2 ) ? true : false;

            if (debug) {
                std::cout << Form("|eta|<=3.0 NEF > 0.01: %4.3f > 0.01 -> %s\n", 
                                  recoJet.recoPfNEF, 
                                  (passNEF)?Form("%sPASS%s",GREEN,RESET):Form("%sFAIL%s",RED,RESET));
                std::cout << Form("|eta|<=3.0 NHF < 0.98: %4.3f < 0.98 -> %s\n", 
                                  recoJet.recoPfNHF, 
                                  (passNHF)?Form("%sPASS%s",GREEN,RESET):Form("%sFAIL%s",RED,RESET));
                std::cout << Form("|eta|<=3.0 neutralMult > 2: %d > 2 -> %s\n", 
                                  neutralMult, 
                                  (passNeutralMult)?Form("%sPASS%s",GREEN,RESET):Form("%sFAIL%s",RED,RESET));
            }

        } // else if ( std::abs( recoJetEta[jetIndex] ) <= 3.0)
        else  {
            // Legacy behavior: passNHF remains false in this branch, so methods
            // 2/3 reject every |eta|>3 jet despite the NEF/multiplicity cuts.
            passNEF = ( recoJet.recoPfNEF < 0.9 ) ? true : false;
            passNeutralMult = (neutralMult > 10 ) ? true : false; // CAUTION: JET MET says it should be >10
            if (debug) {
                std::cout << Form("|eta|>3.0 NEF < 0.9: %4.3f < 0.9 -> %s\n", 
                                  recoJet.recoPfNEF, 
                                  (passNEF)?Form("%sPASS%s",GREEN,RESET):Form("%sFAIL%s",RED,RESET));
                std::cout << Form("|eta|>3.0 neutralMult > 10: %d > 10 -> %s\n", 
                                  neutralMult, 
                                  (passNeutralMult)?Form("%sPASS%s",GREEN,RESET):Form("%sFAIL%s",RED,RESET));
            }
        } // else 

        isGood = passNHF && passNEF && passNumOfConstituents && passMuonFrac && passChargedFrac && 
                 passChargedMult && passChargedEmFrac && passNeutralMult;

        if (debug) {
            std::cout << Form("Jet selection method: %d, isGood: %s\n", 
                              jetSelectionMethod, 
                              (isGood)?Form("%sPASS%s",GREEN,RESET):Form("%sFAIL%s",RED,RESET));
        }

        // std::cout << Form("Jet %d: passNHF: %d, passNEF: %d, passNumOfConstituents: %d, passMuonFrac: %d, passChargedFrac: %d, passChargedMult: %d, passChargedEmFrac: %d, passNeutralMult: %d \t [isGood: %d]\n",
        //                   jetIndex, passNHF, passNEF, passNumOfConstituents, passMuonFrac, passChargedFrac, 
        //                   passChargedMult, passChargedEmFrac, passNeutralMult, isGood);
    } // else if (jetSelectionMethod == 2 || jetSelectionMethod == 3)
    else {
        std::cerr << RED << Form("Invalid jet selection method: %d. No selection will be applied.", jetSelectionMethod) << RESET << std::endl;
        isGood = true;
    }

    return isGood;
}

//________________
/// Wrap the delta phi value to be within the range [-pi, pi]
/// @param phi: the delta phi value to be wrapped
void wrapDeltaPhi(float &phi) {
    while (phi > TMath::Pi()) phi -= TMath::TwoPi();
    while (phi <= -TMath::Pi()) phi += TMath::TwoPi();
}

//________________
/// Calculate the delta phi between two angles, wrapping the result to be within [-pi, pi]
/// @param phi1: the first angle
/// @param phi2: the second angle
/// @return the wrapped delta phi value
float deltaPhi(const float &phi1, const float &phi2) {
    float dPhi = phi1 - phi2;
    wrapDeltaPhi(dPhi);
    return dPhi;
}

//________________
// Create the histograms for the analysis
/// @param hs: the histograms object
/// @param isMc: true if the data is from Monte Carlo, false otherwise
void createHistograms(Histograms &hs, const bool &isMc = false) {


    // Preserve Sumw2 before weighted filling, including sparse response cells.
    // TH2 conventions are usually x=pT, y=eta, but some inclusive response
    // diagnostics use other axes; downstream semantic projections check ranges.
    std::cout << "Creating histograms...";
    // Standard eta binning for L2L3 corrections
    double jetEtaL2L3StdVals[] = { -5.191, -4.889, -4.716, -4.538, -4.363, -4.191, 
                                 -4.013, -3.839, -3.664, -3.489, -3.314, -3.139, 
                                 -2.964, -2.853, -2.650, -2.500, -2.322, -2.172, 
                                 -2.043, -1.930, -1.830, -1.740, -1.653, -1.566, 
                                 -1.479, -1.392, -1.305, -1.218, -1.131, -1.044, 
                                 -0.957, -0.879, -0.783, -0.696, -0.609, -0.522, 
                                 -0.435, -0.348, -0.261, -0.174, -0.087,  0.000, 
                                  0.087,  0.174,  0.261,  0.348,  0.435,  0.522, 
                                  0.609,  0.696,  0.783,  0.879,  0.957,  1.044, 
                                  1.131,  1.218,  1.305,  1.392,  1.479,  1.566, 
                                  1.653,  1.740,  1.830,  1.930,  2.043,  2.172, 
                                  2.322,  2.500,  2.650,  2.853,  2.964,  3.139, 
                                  3.314,  3.489,  3.664,  3.839,  4.013,  4.191, 
                                  4.363,  4.538,  4.716,  4.889,  5.191 };
    int jetEtaL2L3StdBins = sizeof(jetEtaL2L3StdVals)/sizeof(double) - 1;

    // Single jet pt binning
    const int nJetPtBins = 100;
    double jetPtBins[] = { 10., 1010. };
    const int nJetEtaBins = 160;
    double jetEtaBins[] = { -4.0, 4.0 };
    const int nJetJESBins = 50;
    double jetJESBins[] = { 0., 2. };

    // Dijet binning
    const int nDijetPtBins = 100;
    double dijetPtBins[] = { 0., 1000.};
    const int nDijetEtaBins = 72;
    double dijetEtaBins[] = { -3.6, 3.6 };

    const int nDimResponse = 4;
    int responseBins[nDimResponse] = { nDijetPtBins, nDijetEtaBins, nDijetPtBins, nDijetEtaBins };
    double responseBinsMin[nDimResponse] = { dijetPtBins[0], dijetEtaBins[0], dijetPtBins[0], dijetEtaBins[0] };
    double responseBinsMax[nDimResponse] = { dijetPtBins[1], dijetEtaBins[1], dijetPtBins[1], dijetEtaBins[1] };

    //
    // Event level histograms
    //
    hs.hVzRaw = std::make_unique<TH1D>("hVzRaw", 
                                 "vz raw;vz (cm);dN/dvz", 
                                 60, -15., 15.);
    hs.hVzRaw->Sumw2();
    hs.hPtHatUnweighted = std::make_unique<TH1D>("hPtHatUnweighted", 
                                              "#hat{p}_{T} unweighted;#hat{p}_{T} (GeV);dN/d#hat{p}_{T}", 
                                              100, 0., 1000.);
    hs.hPtHatUnweighted->Sumw2();
    hs.hPtHat = std::make_unique<TH1D>("hPtHat", 
                                        "#hat{p}_{T};#hat{p}_{T} (GeV);dN/d#hat{p}_{T}", 
                                        100, 0., 1000.);
    hs.hPtHat->Sumw2();


    hs.hVzUnweighted = std::make_unique<TH1D>("hVzUnweighted", 
                                           "vz unweighted;vz (cm);dN/dvz", 
                                           60, -15., 15.);
    hs.hVzUnweighted->Sumw2();
    hs.hVz = std::make_unique<TH1D>("hVz", 
                                 "vz;vz (cm);dN/dvz", 
                                 60, -15., 15.);
    hs.hVz->Sumw2();

    if (isMc) {

        //
        // Event level histograms
        //
        hs.hGenDijetPtAveOverPtHatVsPtHat = std::make_unique<TH2D>("hGenDijetPtAveOverPtHatVsPtHat", 
                                            "Gen dijet p_{T}^{ave}/#hat{p}_{T} vs #hat{p}_{T};#hat{p}_{T} (GeV);Gen dijet p_{T}^{ave}/#hat{p}_{T}", 
                                            100, 15., 1015.,
                                            200, 0., 4.);
        hs.hGenDijetPtAveOverPtHatVsPtHat->Sumw2();
        hs.hGenDijetPtAveOverPtHatVsPtHatPass = std::make_unique<TH2D>("hGenDijetPtAveOverPtHatVsPtHatPass", 
                                            "Gen dijet p_{T}^{ave}/#hat{p}_{T} vs #hat{p}_{T} (pass selection);#hat{p}_{T} (GeV);Gen dijet p_{T}^{ave}/#hat{p}_{T}", 
                                            100, 15., 1015.,
                                            200, 0., 4.);
        hs.hGenDijetPtAveOverPtHatVsPtHatPass->Sumw2();
        hs.hGenLeadJetPtOverPtHatVsPtHat = std::make_unique<TH2D>("hGenLeadJetPtOverPtHatVsPtHat", 
                                            "Gen leading jet p_{T}/#hat{p}_{T} vs #hat{p}_{T};#hat{p}_{T} (GeV);Gen p_{T}^{lead}/#hat{p}_{T}", 
                                            100, 15., 1015.,
                                            200, 0., 4.);
        hs.hGenLeadJetPtOverPtHatVsPtHat->Sumw2();
        hs.hGenLeadJetPtOverPtHatVsPtHatPass = std::make_unique<TH2D>("hGenLeadJetPtOverPtHatVsPtHatPass", 
                                            "Gen leading jet p_{T}/#hat{p}_{T} vs #hat{p}_{T} (pass selection);#hat{p}_{T} (GeV);Gen p_{T}^{lead}/#hat{p}_{T}", 
                                            100, 15., 1015.,
                                            200, 0., 4.);
        hs.hGenLeadJetPtOverPtHatVsPtHatPass->Sumw2();
        hs.hRecoDijetPtAveOverPtHatVsPtHat = std::make_unique<TH2D>("hRecoDijetPtAveOverPtHatVsPtHat", 
                                            "Reco dijet p_{T}^{ave}/#hat{p}_{T} vs #hat{p}_{T};#hat{p}_{T} (GeV);Reco dijet p_{T}^{ave}/#hat{p}_{T}", 
                                            100, 15., 1015.,
                                            200, 0., 4.);
        hs.hRecoDijetPtAveOverPtHatVsPtHat->Sumw2();
        hs.hRecoDijetPtAveOverPtHatVsPtHatPass = std::make_unique<TH2D>("hRecoDijetPtAveOverPtHatVsPtHatPass", 
                                            "Reco dijet p_{T}^{ave}/#hat{p}_{T} vs #hat{p}_{T} (pass selection);#hat{p}_{T} (GeV);Reco dijet p_{T}^{ave}/#hat{p}_{T}", 
                                            100, 15., 1015.,
                                            200, 0., 4.);
        hs.hRecoDijetPtAveOverPtHatVsPtHatPass->Sumw2();
        hs.hRecoLeadJetPtOverPtHatVsPtHat = std::make_unique<TH2D>("hRecoLeadJetPtOverPtHatVsPtHat", 
                                            "Reco leading jet p_{T}/#hat{p}_{T} vs #hat{p}_{T};#hat{p}_{T} (GeV);Reco p_{T}^{lead}/#hat{p}_{T}", 
                                            100, 15., 1015.,
                                            200, 0., 4.);
        hs.hRecoLeadJetPtOverPtHatVsPtHat->Sumw2();
        hs.hRecoLeadJetPtOverPtHatVsPtHatPass = std::make_unique<TH2D>("hRecoLeadJetPtOverPtHatVsPtHatPass", 
                                            "Reco leading jet p_{T}/#hat{p}_{T} vs #hat{p}_{T} (pass selection);#hat{p}_{T} (GeV);Reco p_{T}^{lead}/#hat{p}_{T}", 
                                            100, 15., 1015.,
                                            200, 0., 4.);
        hs.hRecoLeadJetPtOverPtHatVsPtHatPass->Sumw2();

        //
        // Gen level histograms
        //

        // Gen jet histograms
        hs.hGenInclusiveJetPtEtaLabUnflippedUnweighted = std::make_unique<TH2D>("hGenInclusiveJetPtEtaLabUnflippedUnweighted", 
                                                "Gen jet #eta (lab frame, unflipped, unweighted) vs p_{T};p_{T} (GeV);#eta",
                                                nJetPtBins, jetPtBins[0], jetPtBins[1],
                                                nJetEtaBins, jetEtaBins[0], jetEtaBins[1]);
        hs.hGenInclusiveJetPtEtaLabUnflippedUnweighted->Sumw2();
        hs.hGenInclusiveJetPtEtaLabUnflipped = std::make_unique<TH2D>("hGenInclusiveJetPtEtaLabUnflipped", 
                                                "Gen jet #eta (lab frame, unflipped) vs p_{T};p_{T} (GeV);#eta",
                                                nJetPtBins, jetPtBins[0], jetPtBins[1],
                                                nJetEtaBins, jetEtaBins[0], jetEtaBins[1]);
        hs.hGenInclusiveJetPtEtaLabUnflipped->Sumw2();
        hs.hGenInclusiveJetPtEtaLab = std::make_unique<TH2D>("hGenInclusiveJetPtEtaLab", 
                                                "Gen jet #eta (lab frame) vs p_{T};p_{T} (GeV);#eta", 
                                                nJetPtBins, jetPtBins[0], jetPtBins[1],
                                                nJetEtaBins, jetEtaBins[0], jetEtaBins[1]);
        hs.hGenInclusiveJetPtEtaLab->Sumw2();
        hs.hGenInclusiveJetPtEtaCM = std::make_unique<TH2D>("hGenInclusiveJetPtEtaCM", 
                                                "Gen jet #eta (CM frame) vs p_{T};p_{T} (GeV);#eta_{CM}", 
                                                nJetPtBins, jetPtBins[0], jetPtBins[1],
                                                nJetEtaBins, jetEtaBins[0], jetEtaBins[1]);
        hs.hGenInclusiveJetPtEtaCM->Sumw2();
        hs.hGenInclusiveJetJESSmearedJesPtEta = std::make_unique<TH3D>("hGenInclusiveJetJESSmearedJesPtEta",
                                                "Gen jet smeared with MC JES and #eta-dependent JER;p_{T}^{gen.smeared}/p_{T};p_{T}^{gen} (GeV);#eta",
                                                nJetJESBins, jetJESBins[0], jetJESBins[1],
                                                nJetPtBins, jetPtBins[0], jetPtBins[1],
                                                nJetEtaBins, jetEtaBins[0], jetEtaBins[1]);
        hs.hGenInclusiveJetJESSmearedJesPtEta->Sumw2();
        hs.hGenInclusiveJetSmearedJesPtEtaLabUnflipped = std::make_unique<TH2D>("hGenInclusiveJetSmearedJesPtEtaLabUnflipped",
                                                "Gen jet smeared with MC JES and JER, #eta (lab frame, unflipped) vs p_{T};p_{T}^{gen.smeared} (GeV);#eta",
                                                nJetPtBins, jetPtBins[0], jetPtBins[1],
                                                nJetEtaBins, jetEtaBins[0], jetEtaBins[1]);
        hs.hGenInclusiveJetSmearedJesPtEtaLabUnflipped->Sumw2();
        hs.hGenInclusiveJetSmearedJesPtEtaLab = std::make_unique<TH2D>("hGenInclusiveJetSmearedJesPtEtaLab",
                                                "Gen jet smeared with MC JES and JER, #eta (lab frame) vs p_{T};p_{T}^{gen.smeared} (GeV);#eta",
                                                nJetPtBins, jetPtBins[0], jetPtBins[1],
                                                nJetEtaBins, jetEtaBins[0], jetEtaBins[1]);
        hs.hGenInclusiveJetSmearedJesPtEtaLab->Sumw2();
        hs.hGenInclusiveJetSmearedJesPtEtaCM = std::make_unique<TH2D>("hGenInclusiveJetSmearedJesPtEtaCM",
                                                "Gen jet smeared with MC JES and JER, #eta (CM frame) vs p_{T};p_{T}^{gen.smeared} (GeV);#eta_{CM}",
                                                nJetPtBins, jetPtBins[0], jetPtBins[1],
                                                nJetEtaBins, jetEtaBins[0], jetEtaBins[1]);
        hs.hGenInclusiveJetSmearedJesPtEtaCM->Sumw2();
        for (int iShift{0}; iShift < nEtaShifts; ++iShift) {
            hs.hGenInclusiveJetEtaCMShiftedUnweighted[iShift] = std::make_unique<TH1D>(Form("hGenInclusiveJetEtaCMShiftedUnweighted_%d", iShift), 
                                                Form("Gen jet #eta (CM frame, shifted by %.3f, unweighted);#eta_{CM};dN/d#eta_{CM}", etaShift[iShift]), 
                                                nJetEtaBins, jetEtaBins[0], jetEtaBins[1]);
            hs.hGenInclusiveJetEtaCMShiftedUnweighted[iShift]->Sumw2();
            hs.hGenInclusiveJetEtaCMShifted[iShift] = std::make_unique<TH1D>(Form("hGenInclusiveJetEtaCMShifted_%d", iShift), 
                                                Form("Gen jet #eta (CM frame, shifted by %.3f);#eta_{CM};dN/d#eta_{CM}", etaShift[iShift]), 
                                                nJetEtaBins, jetEtaBins[0], jetEtaBins[1]);
            hs.hGenInclusiveJetEtaCMShifted[iShift]->Sumw2();
        } // for (int iShift{0}; iShift < nEtaShifts; ++iShift) 


        hs.hGenInclusiveJetEtaCMShiftedUnweighted[0] = std::make_unique<TH1D>(Form("hGenInclusiveJetEtaCMShiftedUnweighted_%.3f", etaShift[0]), 
                                                Form("Gen jet #eta (CM frame, shifted by %.3f, unweighted);#eta_{CM};dN/d#eta_{CM}", etaShift[0]), 
                                                nJetEtaBins, jetEtaBins[0], jetEtaBins[1]);
        hs.hGenInclusiveJetEtaCMShiftedUnweighted[0]->Sumw2();
        hs.hGenInclusiveJetEtaCMShifted[0] = std::make_unique<TH1D>(Form("hGenInclusiveJetEtaCMShifted_%.3f", etaShift[0]), 
                                                                    Form("Gen jet #eta (CM frame, shifted by %.3f);#eta_{CM};dN/d#eta_{CM}", etaShift[0]), 
                                                                    nJetEtaBins, jetEtaBins[0], jetEtaBins[1]);
        hs.hGenInclusiveJetEtaCMShifted[0]->Sumw2();
        hs.hGenInclusiveJetPtEtaStdBins = std::make_unique<TH2D>("hGenInclusiveJetPtEtaStdBins", 
                                                                "Gen jet #eta (standard bins) vs p_{T};p_{T} (GeV);#eta",
                                                                nJetPtBins, jetPtBins[0], jetPtBins[1],
                                                                jetEtaL2L3StdBins, jetEtaL2L3StdVals);
        hs.hGenInclusiveJetPtEtaStdBins->Sumw2();
        hs.hGenInclusiveJetPtPtHat = std::make_unique<TH2D>("hGenInclusiveJetPtPtHat", 
                                                            "Gen jet #hat{p}_{T} vs p_{T};p_{T} (GeV);#hat{p}_{T} (GeV)",
                                                            nJetPtBins, jetPtBins[0], jetPtBins[1],
                                                            nJetPtBins, jetPtBins[0], jetPtBins[1]);
        hs.hGenInclusiveJetPtPtHat->Sumw2();

        hs.hGenInclusiveJetJESDefPtEta = std::make_unique<TH3D>("hGenInclusiveJetJESDefPtEta", 
                                                                "Gen jet JES default variation pT vs #eta;p_{T}^{gen.smeared}/p_{T};p_{T}^{gen} (GeV);#eta",
                                                                nJetJESBins, jetJESBins[0], jetJESBins[1],
                                                                nJetPtBins, jetPtBins[0], jetPtBins[1],
                                                                nJetEtaBins, jetEtaBins[0], jetEtaBins[1]);
        hs.hGenInclusiveJetJESDefPtEta->Sumw2();
        hs.hGenInclusiveJetJESDefExtraPtEta = std::make_unique<TH3D>("hGenInclusiveJetJESDefExtraPtEta", 
                                                                "Gen jet JES default variation with extra SF pT vs #eta;p_{T}^{gen.smeared}/p_{T};p_{T}^{gen} (GeV);#eta",
                                                                nJetJESBins, jetJESBins[0], jetJESBins[1],
                                                                nJetPtBins, jetPtBins[0], jetPtBins[1],
                                                                nJetEtaBins, jetEtaBins[0], jetEtaBins[1]);
        hs.hGenInclusiveJetJESDefExtraPtEta->Sumw2();
        hs.hGenInclusiveJetJESDefDoublePtEta = std::make_unique<TH3D>("hGenInclusiveJetJESDefDoublePtEta", 
                                                                "Gen jet JES default variation with double SF pT vs #eta;p_{T}^{gen.smeared}/p_{T};p_{T}^{gen} (GeV);#eta",
                                                                nJetJESBins, jetJESBins[0], jetJESBins[1],
                                                                nJetPtBins, jetPtBins[0], jetPtBins[1],
                                                                nJetEtaBins, jetEtaBins[0], jetEtaBins[1]);
        hs.hGenInclusiveJetJESDefDoublePtEta->Sumw2();
        hs.hGenInclusiveJetJESDefNinetyPtEta = std::make_unique<TH3D>("hGenInclusiveJetJESDefNinetyPtEta", 
                                                                "Gen jet JES default variation with 90%% SF pT vs #eta;p_{T}^{gen.smeared}/p_{T};p_{T}^{gen} (GeV);#eta",
                                                                nJetJESBins, jetJESBins[0], jetJESBins[1],
                                                                nJetPtBins, jetPtBins[0], jetPtBins[1],
                                                                nJetEtaBins, jetEtaBins[0], jetEtaBins[1]);
        hs.hGenInclusiveJetJESDefNinetyPtEta->Sumw2();

        hs.hGenInclusiveJetDefPtEtaFlipped = std::make_unique<TH2D>("hGenInclusiveJetDefPtEtaFlipped", 
                                                "Gen jet pT vs eta (flipped);#eta;p_{T} (GeV)", 
                                                nJetEtaBins, jetEtaBins[0], jetEtaBins[1], 
                                                nJetPtBins, jetPtBins[0], jetPtBins[1]);
        hs.hGenInclusiveJetDefPtEtaFlipped->Sumw2();
        hs.hGenInclusiveJetDefExtraPtEtaFlipped = std::make_unique<TH2D>("hGenInclusiveJetDefExtraPtEtaFlipped", 
                                                "Gen jet pT vs eta (flipped, extra SF);#eta;p_{T} (GeV)", 
                                                nJetEtaBins, jetEtaBins[0], jetEtaBins[1], 
                                                nJetPtBins, jetPtBins[0], jetPtBins[1]);
        hs.hGenInclusiveJetDefExtraPtEtaFlipped->Sumw2();
        hs.hGenInclusiveJetDefDoublePtEtaFlipped = std::make_unique<TH2D>("hGenInclusiveJetDefDoublePtEtaFlipped", 
                                                "Gen jet pT vs eta (flipped, double SF);#eta;p_{T} (GeV)", 
                                                nJetEtaBins, jetEtaBins[0], jetEtaBins[1], 
                                                nJetPtBins, jetPtBins[0], jetPtBins[1]);
        hs.hGenInclusiveJetDefDoublePtEtaFlipped->Sumw2();
        hs.hGenInclusiveJetDefNinetyPtEtaFlipped = std::make_unique<TH2D>("hGenInclusiveJetDefNinetyPtEtaFlipped", 
                                                "Gen jet pT vs eta (flipped, 90%% SF);#eta;p_{T} (GeV)", 
                                                nJetEtaBins, jetEtaBins[0], jetEtaBins[1], 
                                                nJetPtBins, jetPtBins[0], jetPtBins[1]);
        hs.hGenInclusiveJetDefNinetyPtEtaFlipped->Sumw2();
        

        // Gen dijet histograms
        hs.hGenDijetPtAve = std::make_unique<TH1D>("hGenDijetPtAve", 
                                                    "Gen dijet pT average;p_{T}^{ave} (GeV);dN/dp_{T}^{ave}", 
                                                    nDijetPtBins, dijetPtBins[0], dijetPtBins[1]);
        hs.hGenDijetPtAve->Sumw2();
        for (int iShift{0}; iShift < nEtaShifts; ++iShift) {
            hs.hGenDijetEtaCMShiftedUnweighted[iShift] = std::make_unique<TH1D>(Form("hGenDijetEtaCMShiftedUnweighted_%d", iShift), 
                                                                                Form("Gen dijet eta (CM frame, shifted by %.3f, unweighted);#eta;dN/d#eta", etaShift[iShift]), 
                                                                                nDijetEtaBins, dijetEtaBins[0], dijetEtaBins[1]);
            hs.hGenDijetEtaCMShiftedUnweighted[iShift]->Sumw2();
            hs.hGenDijetEtaCMShifted[iShift] = std::make_unique<TH1D>(Form("hGenDijetEtaCMShifted_%d", iShift), 
                                                                        Form("Gen dijet eta (CM frame, shifted by %.3f);#eta;dN/d#eta", etaShift[iShift]), 
                                                                        nDijetEtaBins, dijetEtaBins[0], dijetEtaBins[1]);
            hs.hGenDijetEtaCMShifted[iShift]->Sumw2();
        } // for (int iShift{0}; iShift < nEtaShifts; ++iShift)

        hs.hGenDijetPtEtaLabUnflipped = std::make_unique<TH2D>("hGenDijetPtEtaLabUnflipped", 
                                                               "Gen dijet #eta (lab frame, unflipped) vs p_{T}^{ave};p_{T}^{ave} (GeV);#eta",
                                                               nDijetPtBins, dijetPtBins[0], dijetPtBins[1],
                                                               nDijetEtaBins, dijetEtaBins[0], dijetEtaBins[1]);
        hs.hGenDijetPtEtaLabUnflipped->Sumw2();
        hs.hGenDijetPtEtaLab = std::make_unique<TH2D>("hGenDijetPtEtaLab", 
                                                      "Gen dijet #eta (lab frame) vs p_{T}^{ave};p_{T}^{ave} (GeV);#eta",
                                                      nDijetPtBins, dijetPtBins[0], dijetPtBins[1],
                                                      nDijetEtaBins, dijetEtaBins[0], dijetEtaBins[1]);
        hs.hGenDijetPtEtaLab->Sumw2();
        hs.hGenDijetPtEtaCM = std::make_unique<TH2D>("hGenDijetPtEtaCM", 
                                                     "Gen dijet #eta (CM frame) vs p_{T}^{ave};p_{T}^{ave} (GeV);#eta_{CM}", 
                                                     nDijetPtBins, dijetPtBins[0], dijetPtBins[1],
                                                     nDijetEtaBins, dijetEtaBins[0], dijetEtaBins[1]);
        hs.hGenDijetPtEtaCM->Sumw2();

        // Loop over eta cuts for dijet histograms
        for (int iCut{0}; iCut < nEtaCuts; ++iCut) {
            hs.hGenDijetPtEtaLabArr[iCut] = std::make_unique<TH2D>(Form("hGenDijetPtEtaLab_%d", iCut),
                                                Form("Gen dijet #eta (lab frame, |#eta| < %.1f) vs p_{T}^{ave};p_{T}^{ave} (GeV);#eta", etaCuts[iCut]),
                                                nDijetPtBins, dijetPtBins[0], dijetPtBins[1],
                                                nDijetEtaBins, dijetEtaBins[0], dijetEtaBins[1]);
            hs.hGenDijetPtEtaLabArr[iCut]->Sumw2();
            hs.hGenDijetPtEtaCMArr[iCut] = std::make_unique<TH2D>(Form("hGenDijetPtEtaCM_%d", iCut), 
                                                Form("Gen dijet #eta_{CM} (CM frame, |#eta| < %.1f) vs p_{T}^{ave};p_{T}^{ave} (GeV);#eta_{CM}", etaCuts[iCut]), 
                                                nDijetPtBins, dijetPtBins[0], dijetPtBins[1],
                                                nDijetEtaBins, dijetEtaBins[0], dijetEtaBins[1]);
            hs.hGenDijetPtEtaCMArr[iCut]->Sumw2();
            hs.hGenDijetPtEtaCMControlledSampleArr[iCut] = std::make_unique<TH2D>(Form("hGenDijetPtEtaCMControlledSample_%d", iCut),
                                                Form("Gen dijet #eta_{CM}, controlled sample (|#eta| < %.1f) vs p_{T}^{ave};p_{T}^{ave} (GeV);#eta_{CM}", etaCuts[iCut]),
                                                nDijetPtBins, dijetPtBins[0], dijetPtBins[1],
                                                nDijetEtaBins, dijetEtaBins[0], dijetEtaBins[1]);
            hs.hGenDijetPtEtaCMControlledSampleArr[iCut]->Sumw2();
            hs.hGenDijetPtEtaCMStudiedSampleArr[iCut] = std::make_unique<TH2D>(Form("hGenDijetPtEtaCMStudiedSample_%d", iCut),
                                                Form("Gen dijet #eta_{CM}, studied sample (|#eta| < %.1f) vs p_{T}^{ave};p_{T}^{ave} (GeV);#eta_{CM}", etaCuts[iCut]),
                                                nDijetPtBins, dijetPtBins[0], dijetPtBins[1],
                                                nDijetEtaBins, dijetEtaBins[0], dijetEtaBins[1]);
            hs.hGenDijetPtEtaCMStudiedSampleArr[iCut]->Sumw2();
#ifdef DO_MIXED_PRIOR
            hs.hGenDijetPtEtaCMMixedPriorArr[iCut] = std::make_unique<TH2D>(Form("hGenDijetPtEtaCMMixedPrior_%d", iCut),
                                                Form("Gen dijet mixed prior [#mu_{L}=-0.5, #sigma_{L}=1.2#sigma_{0}; #mu_{R}=+0.7, #sigma_{R}=0.8#sigma_{0}], |#eta| < %.1f;p_{T}^{ave} (GeV);#eta_{CM}", etaCuts[iCut]),
                                                nDijetPtBins, dijetPtBins[0], dijetPtBins[1],
                                                nDijetEtaBins, dijetEtaBins[0], dijetEtaBins[1]);
            hs.hGenDijetPtEtaCMMixedPriorArr[iCut]->Sumw2();
#endif

            // Smearing studies
            hs.hGenDijetDefPtEtaCMArr[iCut] = std::make_unique<TH2D>(Form("hGenDijetDefPtEtaCM_%d", iCut), 
                                                Form("Gen dijet #eta_{CM} (CM frame, |#eta| < %.1f) vs p_{T}^{ave} (def smearing);p_{T}^{ave} (GeV);#eta_{CM}", etaCuts[iCut]), 
                                                nDijetPtBins, dijetPtBins[0], dijetPtBins[1],
                                                nDijetEtaBins, dijetEtaBins[0], dijetEtaBins[1]);
            hs.hGenDijetDefPtEtaCMArr[iCut]->Sumw2();

            hs.hGenDijetDefExtraPtEtaCMArr[iCut] = std::make_unique<TH2D>(Form("hGenDijetDefExtraPtEtaCM_%d", iCut), 
                                                Form("Gen dijet #eta_{CM} (CM frame, |#eta| < %.1f) vs p_{T}^{ave} (extra smearing);p_{T}^{ave} (GeV);#eta_{CM}", etaCuts[iCut]), 
                                                nDijetPtBins, dijetPtBins[0], dijetPtBins[1],
                                                nDijetEtaBins, dijetEtaBins[0], dijetEtaBins[1]);
            hs.hGenDijetDefExtraPtEtaCMArr[iCut]->Sumw2();

            hs.hGenDijetDefDoublePtEtaCMArr[iCut] = std::make_unique<TH2D>(Form("hGenDijetDefDoublePtEtaCM_%d", iCut), 
                                                Form("Gen dijet #eta_{CM} (CM frame, |#eta| < %.1f) vs p_{T}^{ave} (def 2x smearing);p_{T}^{ave} (GeV);#eta_{CM}", etaCuts[iCut]), 
                                                nDijetPtBins, dijetPtBins[0], dijetPtBins[1],
                                                nDijetEtaBins, dijetEtaBins[0], dijetEtaBins[1]);
            hs.hGenDijetDefDoublePtEtaCMArr[iCut]->Sumw2();
            hs.hGenDijetDefNinetyPtEtaCMArr[iCut] = std::make_unique<TH2D>(Form("hGenDijetDefNinetyPtEtaCM_%d", iCut), 
                                                Form("Gen dijet #eta_{CM} (CM frame, |#eta| < %.1f) vs p_{T}^{ave} (def 0.9x smearing);p_{T}^{ave} (GeV);#eta_{CM}", etaCuts[iCut]), 
                                                nDijetPtBins, dijetPtBins[0], dijetPtBins[1],
                                                nDijetEtaBins, dijetEtaBins[0], dijetEtaBins[1]);
            hs.hGenDijetDefNinetyPtEtaCMArr[iCut]->Sumw2();

            // Jet-based massless light-cone x estimates, not incoming parton x.
            auto makeXCorrelation = [&](const char *name, const char *label,
                                        double lowExponent, double highExponent) {
                const int bins[3] = {nDijetPtBins, nDijetEtaBins, 120};
                const double low[3] = {dijetPtBins[0], dijetEtaBins[0], std::pow(10., lowExponent)};
                const double high[3] = {dijetPtBins[1], dijetEtaBins[1], std::pow(10., highExponent)};
                auto histogram = std::make_unique<THnSparseD>(
                    Form("%s_%d", name, iCut),
                    Form("Gen jet-based estimate;p_{T}^{ave} (GeV);#eta_{CM}^{dijet};%s", label),
                    3, bins, low, high);
                double edges[121];
                for (int bin = 0; bin <= 120; ++bin)
                    edges[bin] = std::pow(10., lowExponent + (highExponent - lowExponent) * bin / 120.);
                histogram->SetBinEdges(2, edges);
                histogram->Sumw2();
                return histogram;
            };
            hs.hGenDijetPtEtaCMXPbArr[iCut] = makeXCorrelation("hGenDijetPtEtaCMXPb", "x_{Pb}^{jets}", -5., 1.);
            hs.hGenDijetPtEtaCMXpArr[iCut] = makeXCorrelation("hGenDijetPtEtaCMXp", "x_{p}^{jets}", -5., 1.);
            hs.hGenDijetPtEtaCMXPbOverXpArr[iCut] = makeXCorrelation("hGenDijetPtEtaCMXPbOverXp", "x_{Pb}^{jets}/x_{p}^{jets}", -4., 4.);

            auto createPairDiagnostics = [&](UnfoldingPairHistograms &pairs, const char *suffix) {
                pairs.hRecoDijetPtEtaCMMatchedGenSelected[iCut] = std::make_unique<TH2D>(
                    Form("hRecoDijetPtEtaCMMatchedGenSelected%s_%d", suffix, iCut),
                    "hRecoDijetPtEtaCMMatchedGenSelected;p_{T}^{ave} (GeV);#eta_{CM}",
                    nDijetPtBins, dijetPtBins[0], dijetPtBins[1],
                    nDijetEtaBins, dijetEtaBins[0], dijetEtaBins[1]);
                pairs.hRecoDijetPtEtaCMMatchedGenSelected[iCut]->Sumw2();
                pairs.hRecoDijetPtEtaCMMatchedGenFound[iCut] = std::make_unique<TH2D>(
                    Form("hRecoDijetPtEtaCMMatchedGenFound%s_%d", suffix, iCut),
                    "hRecoDijetPtEtaCMMatchedGenFound;p_{T}^{ave} (GeV);#eta_{CM}",
                    nDijetPtBins, dijetPtBins[0], dijetPtBins[1],
                    nDijetEtaBins, dijetEtaBins[0], dijetEtaBins[1]);
                pairs.hRecoDijetPtEtaCMMatchedGenFound[iCut]->Sumw2();
                pairs.hGenDijetPtEtaCMSelectedRecoFound[iCut] = std::make_unique<TH2D>(
                    Form("hGenDijetPtEtaCMSelectedRecoFound%s_%d", suffix, iCut),
                    "hGenDijetPtEtaCMSelectedRecoFound;p_{T}^{ave} (GeV);#eta_{CM}",
                    nDijetPtBins, dijetPtBins[0], dijetPtBins[1],
                    nDijetEtaBins, dijetEtaBins[0], dijetEtaBins[1]);
                pairs.hGenDijetPtEtaCMSelectedRecoFound[iCut]->Sumw2();
                pairs.hGenDijetPtEtaCMSelectedRecoNotFound[iCut] = std::make_unique<TH2D>(
                    Form("hGenDijetPtEtaCMSelectedRecoNotFound%s_%d", suffix, iCut),
                    "hGenDijetPtEtaCMSelectedRecoNotFound;p_{T}^{ave} (GeV);#eta_{CM}",
                    nDijetPtBins, dijetPtBins[0], dijetPtBins[1],
                    nDijetEtaBins, dijetEtaBins[0], dijetEtaBins[1]);
                pairs.hGenDijetPtEtaCMSelectedRecoNotFound[iCut]->Sumw2();
                pairs.hGenDijetPtEtaCMMatchedRecoSelected[iCut] = std::make_unique<TH2D>(
                    Form("hGenDijetPtEtaCMMatchedRecoSelected%s_%d", suffix, iCut),
                    "hGenDijetPtEtaCMMatchedRecoSelected;p_{T}^{ave} (GeV);#eta_{CM}",
                    nDijetPtBins, dijetPtBins[0], dijetPtBins[1],
                    nDijetEtaBins, dijetEtaBins[0], dijetEtaBins[1]);
                pairs.hGenDijetPtEtaCMMatchedRecoSelected[iCut]->Sumw2();
                pairs.hRecoDijetPtEtaCMSelectedGenNotFound[iCut] = std::make_unique<TH2D>(
                    Form("hRecoDijetPtEtaCMSelectedGenNotFound%s_%d", suffix, iCut),
                    "hRecoDijetPtEtaCMSelectedGenNotFound;p_{T}^{ave} (GeV);#eta_{CM}",
                    nDijetPtBins, dijetPtBins[0], dijetPtBins[1],
                    nDijetEtaBins, dijetEtaBins[0], dijetEtaBins[1]);
                pairs.hRecoDijetPtEtaCMSelectedGenNotFound[iCut]->Sumw2();
            };
            createPairDiagnostics(hs.unfoldingPairs, "");
            createPairDiagnostics(hs.unfoldingPairsJerDefExtra, "JerDefExtra");
            createPairDiagnostics(hs.unfoldingPairsControlled, "ControlledSample");
            createPairDiagnostics(hs.unfoldingPairsStudied, "StudiedSample");

            auto createExtended = [&](ExtendedUnfoldingHistograms &extended, const char *suffix) {
                const int bins5[5] = {nDijetPtBins, nDijetEtaBins, nDijetPtBins, nDijetEtaBins, 2};
                const double low5[5] = {dijetPtBins[0], dijetEtaBins[0], dijetPtBins[0], dijetEtaBins[0], .5};
                const double high5[5] = {dijetPtBins[1], dijetEtaBins[1], dijetPtBins[1], dijetEtaBins[1], 2.5};
                const int bins3[3] = {nDijetPtBins, nDijetEtaBins, 2};
                const double low3[3] = {dijetPtBins[0], dijetEtaBins[0], .5};
                const double high3[3] = {dijetPtBins[1], dijetEtaBins[1], 2.5};
                extended.response[iCut] = std::make_unique<THnSparseD>(
                    Form("hUnfoldingExtendedResponse%s_%d", suffix, iCut),
                    "Same-event leading-pair response;Gen p_{T}^{ave} (GeV);Gen #eta_{CM};Reco p_{T}^{ave} (GeV);Reco #eta_{CM};Truth fiducial category",
                    5, bins5, low5, high5);
                extended.response[iCut]->Sumw2();
                extended.response[iCut]->GetAxis(4)->SetBinLabel(1, "Outside fiducial");
                extended.response[iCut]->GetAxis(4)->SetBinLabel(2, "Fiducial");
                extended.truth[iCut] = std::make_unique<THnSparseD>(
                    Form("hUnfoldingExtendedTruth%s_%d", suffix, iCut),
                    "Extended Truth;Gen p_{T}^{ave} (GeV);Gen #eta_{CM};Truth fiducial category",
                    3, bins3, low3, high3);
                extended.truth[iCut]->Sumw2();
                extended.truth[iCut]->GetAxis(2)->SetBinLabel(1, "Outside fiducial");
                extended.truth[iCut]->GetAxis(2)->SetBinLabel(2, "Fiducial");
                extended.matchedTruth[iCut] = std::make_unique<THnSparseD>(
                    Form("hUnfoldingExtendedMatchedTruth%s_%d", suffix, iCut),
                    "Extended MatchedTruth;Gen p_{T}^{ave} (GeV);Gen #eta_{CM};Truth fiducial category",
                    3, bins3, low3, high3);
                extended.matchedTruth[iCut]->Sumw2();
                extended.matchedTruth[iCut]->GetAxis(2)->SetBinLabel(1, "Outside fiducial");
                extended.matchedTruth[iCut]->GetAxis(2)->SetBinLabel(2, "Fiducial");
                extended.miss[iCut] = std::make_unique<THnSparseD>(
                    Form("hUnfoldingExtendedMiss%s_%d", suffix, iCut),
                    "Extended Miss;Gen p_{T}^{ave} (GeV);Gen #eta_{CM};Truth fiducial category",
                    3, bins3, low3, high3);
                extended.miss[iCut]->Sumw2();
                extended.miss[iCut]->GetAxis(2)->SetBinLabel(1, "Outside fiducial");
                extended.miss[iCut]->GetAxis(2)->SetBinLabel(2, "Fiducial");
                extended.measured[iCut] = std::make_unique<TH2D>(
                    Form("hUnfoldingExtendedMeasured%s_%d", suffix, iCut),
                    "Extended Measured;Reco p_{T}^{ave} (GeV);Reco #eta_{CM}",
                    nDijetPtBins, dijetPtBins[0], dijetPtBins[1],
                    nDijetEtaBins, dijetEtaBins[0], dijetEtaBins[1]);
                extended.measured[iCut]->Sumw2();
                extended.matchedMeasured[iCut] = std::make_unique<TH2D>(
                    Form("hUnfoldingExtendedMatchedMeasured%s_%d", suffix, iCut),
                    "Extended MatchedMeasured;Reco p_{T}^{ave} (GeV);Reco #eta_{CM}",
                    nDijetPtBins, dijetPtBins[0], dijetPtBins[1],
                    nDijetEtaBins, dijetEtaBins[0], dijetEtaBins[1]);
                extended.matchedMeasured[iCut]->Sumw2();
                extended.fake[iCut] = std::make_unique<TH2D>(
                    Form("hUnfoldingExtendedFake%s_%d", suffix, iCut),
                    "Extended Fake;Reco p_{T}^{ave} (GeV);Reco #eta_{CM}",
                    nDijetPtBins, dijetPtBins[0], dijetPtBins[1],
                    nDijetEtaBins, dijetEtaBins[0], dijetEtaBins[1]);
                extended.fake[iCut]->Sumw2();
            };
            createExtended(hs.unfoldingExtended, "");
            createExtended(hs.unfoldingExtendedJerDefExtra, "JerDefExtra");
            createExtended(hs.unfoldingExtendedControlled, "ControlledSample");
            createExtended(hs.unfoldingExtendedStudied, "StudiedSample");
            createExtended(hs.unfoldingExtendedJerDefExtraControlled, "JerDefExtraControlledSample");
            createExtended(hs.unfoldingExtendedJerDefExtraStudied, "JerDefExtraStudiedSample");

            // Control-region family: region axes are integer-centred (gen 0..5, reco 1..5).
            auto createRegion = [&](RegionUnfoldingHistograms &region, const char *suffix) {
                const int nGenRegions = analysis_contract::kNDijetRegions + 1;
                const int nRecoRegions = analysis_contract::kNDijetRegions;
                const int bins6[6] = {nDijetPtBins, nDijetEtaBins, nGenRegions, nDijetPtBins, nDijetEtaBins, nRecoRegions};
                const double low6[6] = {dijetPtBins[0], dijetEtaBins[0], -.5, dijetPtBins[0], dijetEtaBins[0], .5};
                const double high6[6] = {dijetPtBins[1], dijetEtaBins[1], nGenRegions - .5,
                                          dijetPtBins[1], dijetEtaBins[1], nRecoRegions + .5};
                const int bins3[3] = {nDijetPtBins, nDijetEtaBins, nGenRegions};
                const double low3[3] = {dijetPtBins[0], dijetEtaBins[0], -.5};
                const double high3[3] = {dijetPtBins[1], dijetEtaBins[1], nGenRegions - .5};
                region.response[iCut] = std::make_unique<THnSparseD>(
                    Form("hUnfoldingRegionResponse%s_%d", suffix, iCut),
                    "Same-event leading-pair response with control regions;Gen p_{T}^{ave} (GeV);Gen #eta_{CM};Gen region;Reco p_{T}^{ave} (GeV);Reco #eta_{CM};Reco region",
                    6, bins6, low6, high6);
                region.response[iCut]->Sumw2();
                region.truth[iCut] = std::make_unique<THnSparseD>(
                    Form("hUnfoldingRegionTruth%s_%d", suffix, iCut),
                    "Region Truth;Gen p_{T}^{ave} (GeV);Gen #eta_{CM};Gen region", 3, bins3, low3, high3);
                region.truth[iCut]->Sumw2();
                region.miss[iCut] = std::make_unique<THnSparseD>(
                    Form("hUnfoldingRegionMiss%s_%d", suffix, iCut),
                    "Region Miss;Gen p_{T}^{ave} (GeV);Gen #eta_{CM};Gen region", 3, bins3, low3, high3);
                region.miss[iCut]->Sumw2();
                region.measured[iCut] = std::make_unique<TH3D>(
                    Form("hUnfoldingRegionMeasured%s_%d", suffix, iCut),
                    "Region Measured;Reco p_{T}^{ave} (GeV);Reco #eta_{CM};Reco region",
                    nDijetPtBins, dijetPtBins[0], dijetPtBins[1], nDijetEtaBins, dijetEtaBins[0], dijetEtaBins[1],
                    nRecoRegions, .5, nRecoRegions + .5);
                region.measured[iCut]->Sumw2();
                region.fake[iCut] = std::make_unique<TH3D>(
                    Form("hUnfoldingRegionFake%s_%d", suffix, iCut),
                    "Region Fake;Reco p_{T}^{ave} (GeV);Reco #eta_{CM};Reco region",
                    nDijetPtBins, dijetPtBins[0], dijetPtBins[1], nDijetEtaBins, dijetEtaBins[0], dijetEtaBins[1],
                    nRecoRegions, .5, nRecoRegions + .5);
                region.fake[iCut]->Sumw2();
            };
            createRegion(hs.unfoldingRegion, "");
            createRegion(hs.unfoldingRegionJerDefExtra, "JerDefExtra");
            createRegion(hs.unfoldingRegionControlled, "ControlledSample");
            createRegion(hs.unfoldingRegionStudied, "StudiedSample");
            createRegion(hs.unfoldingRegionJerDefExtraControlled, "JerDefExtraControlledSample");
            createRegion(hs.unfoldingRegionJerDefExtraStudied, "JerDefExtraStudiedSample");
            if (gSmearedGenModel) {
                createExtended(hs.unfoldingExtendedSmearedGen, "SmearedGen");
                createExtended(hs.unfoldingExtendedSmearedGenControlled, "SmearedGenControlledSample");
                createExtended(hs.unfoldingExtendedSmearedGenStudied, "SmearedGenStudiedSample");
            }

            // Response matrix and missing dijets histograms
            hs.hGenDijetPtEtaCMVsRecoPtEtaCMArr[iCut] = std::make_unique<THnSparseF>(Form("hGenDijetPtEtaCMVsRecoPtEtaCM_%d", iCut), 
                                                            Form("Gen dijet #eta_{CM} vs Reco dijet #eta_{CM} vs Gen dijet p_{T}^{ave} vs Reco dijet p_{T}^{ave};Gen p_{T}^{ave} (GeV);Gen #eta_{CM};Reco p_{T}^{ave} (GeV);Reco #eta_{CM}"), 
                                                            nDimResponse, responseBins, responseBinsMin, responseBinsMax);
            hs.hGenDijetPtEtaCMVsRecoPtEtaCMArr[iCut]->Sumw2();
            hs.hGenDijetPtEtaCMVsRecoPtEtaCMControlledSampleArr[iCut] = std::make_unique<THnSparseF>(
                                                            Form("hGenDijetPtEtaCMVsRecoPtEtaCMControlledSample_%d", iCut),
                                                            "Controlled-sample gen dijet vs reco dijet response;Gen p_{T}^{ave} (GeV);Gen #eta_{CM};Reco p_{T}^{ave} (GeV);Reco #eta_{CM}",
                                                            nDimResponse, responseBins, responseBinsMin, responseBinsMax);
            hs.hGenDijetPtEtaCMVsRecoPtEtaCMControlledSampleArr[iCut]->Sumw2();
            hs.hGenDijetPtEtaCMVsRecoPtEtaCMStudiedSampleArr[iCut] = std::make_unique<THnSparseF>(
                                                            Form("hGenDijetPtEtaCMVsRecoPtEtaCMStudiedSample_%d", iCut),
                                                            "Studied-sample gen dijet vs reco dijet response;Gen p_{T}^{ave} (GeV);Gen #eta_{CM};Reco p_{T}^{ave} (GeV);Reco #eta_{CM}",
                                                            nDimResponse, responseBins, responseBinsMin, responseBinsMax);
            hs.hGenDijetPtEtaCMVsRecoPtEtaCMStudiedSampleArr[iCut]->Sumw2();
            // hs.hRefDijetPtEtaCMVsRecoPtEtaCMArr[iCut] = std::make_unique<THnSparseF>(Form("hRefDijetPtEtaCMVsRecoPtEtaCM_%d", iCut),
            //                                                 "Reference-matched dijet response;Ref p_{T}^{ave} (GeV);Ref #eta_{CM};Reco p_{T}^{ave} (GeV);Reco #eta_{CM}",
            //                                                 nDimResponse, responseBins, responseBinsMin, responseBinsMax);
            // hs.hRefDijetPtEtaCMVsRecoPtEtaCMArr[iCut]->Sumw2();
            hs.hGenDijetPtEtaCMMissArr[iCut] = std::make_unique<TH2D>(Form("hGenDijetPtEtaCMMiss_%d", iCut), 
                                                                Form("Gen dijet #eta_{CM} (CM frame, |#eta| < %.1f) vs p_{T}^{ave};p_{T}^{ave} (GeV);#eta_{CM}", etaCuts[iCut]), 
                                                                nDijetPtBins, dijetPtBins[0], dijetPtBins[1],
                                                                nDijetEtaBins, dijetEtaBins[0], dijetEtaBins[1]);
            hs.hGenDijetPtEtaCMMissArr[iCut]->Sumw2();
            hs.hGenDijetPtEtaCMMissControlledSampleArr[iCut] = std::make_unique<TH2D>(Form("hGenDijetPtEtaCMMissControlledSample_%d", iCut),
                                                                Form("Controlled-sample gen dijet miss (|#eta| < %.1f);p_{T}^{ave} (GeV);#eta_{CM}", etaCuts[iCut]),
                                                                nDijetPtBins, dijetPtBins[0], dijetPtBins[1],
                                                                nDijetEtaBins, dijetEtaBins[0], dijetEtaBins[1]);
            hs.hGenDijetPtEtaCMMissControlledSampleArr[iCut]->Sumw2();
            hs.hGenDijetPtEtaCMMissStudiedSampleArr[iCut] = std::make_unique<TH2D>(Form("hGenDijetPtEtaCMMissStudiedSample_%d", iCut),
                                                                Form("Studied-sample gen dijet miss (|#eta| < %.1f);p_{T}^{ave} (GeV);#eta_{CM}", etaCuts[iCut]),
                                                                nDijetPtBins, dijetPtBins[0], dijetPtBins[1],
                                                                nDijetEtaBins, dijetEtaBins[0], dijetEtaBins[1]);
            hs.hGenDijetPtEtaCMMissStudiedSampleArr[iCut]->Sumw2();
            hs.hRecoDijetPtEtaCMFakeArr[iCut] = std::make_unique<TH2D>(Form("hRecoDijetPtEtaCMFake_%d", iCut),
                                                                Form("Unmatched reco dijet #eta_{CM} (CM frame, |#eta| < %.1f) vs p_{T}^{ave};p_{T}^{ave} (GeV);#eta_{CM}", etaCuts[iCut]),
                                                                nDijetPtBins, dijetPtBins[0], dijetPtBins[1],
                                                                nDijetEtaBins, dijetEtaBins[0], dijetEtaBins[1]);
            hs.hRecoDijetPtEtaCMFakeArr[iCut]->Sumw2();
            hs.hRecoDijetPtEtaCMFakeControlledSampleArr[iCut] = std::make_unique<TH2D>(Form("hRecoDijetPtEtaCMFakeControlledSample_%d", iCut),
                                                                Form("Controlled-sample unmatched reco dijet (|#eta| < %.1f);p_{T}^{ave} (GeV);#eta_{CM}", etaCuts[iCut]),
                                                                nDijetPtBins, dijetPtBins[0], dijetPtBins[1],
                                                                nDijetEtaBins, dijetEtaBins[0], dijetEtaBins[1]);
            hs.hRecoDijetPtEtaCMFakeControlledSampleArr[iCut]->Sumw2();
            hs.hRecoDijetPtEtaCMFakeStudiedSampleArr[iCut] = std::make_unique<TH2D>(Form("hRecoDijetPtEtaCMFakeStudiedSample_%d", iCut),
                                                                Form("Studied-sample unmatched reco dijet (|#eta| < %.1f);p_{T}^{ave} (GeV);#eta_{CM}", etaCuts[iCut]),
                                                                nDijetPtBins, dijetPtBins[0], dijetPtBins[1],
                                                                nDijetEtaBins, dijetEtaBins[0], dijetEtaBins[1]);
            hs.hRecoDijetPtEtaCMFakeStudiedSampleArr[iCut]->Sumw2();
            hs.hGenDijetPtEtaCMVsRecoJerDefExtraPtEtaCMArr[iCut] = std::make_unique<THnSparseF>(
                Form("hGenDijetPtEtaCMVsRecoJerDefExtraPtEtaCM_%d", iCut),
                "Gen dijet vs reco dijet with eta-dependent default JER;Gen p_{T}^{ave} (GeV);Gen #eta_{CM};Reco p_{T}^{ave} (GeV);Reco #eta_{CM}",
                nDimResponse, responseBins, responseBinsMin, responseBinsMax);
            hs.hGenDijetPtEtaCMVsRecoJerDefExtraPtEtaCMArr[iCut]->Sumw2();
            hs.hGenDijetPtEtaCMMissJerDefExtraArr[iCut] = std::make_unique<TH2D>(
                Form("hGenDijetPtEtaCMMissJerDefExtra_%d", iCut),
                Form("Gen dijet miss for eta-dependent default JER (|#eta| < %.1f);p_{T}^{ave} (GeV);#eta_{CM}", etaCuts[iCut]),
                nDijetPtBins, dijetPtBins[0], dijetPtBins[1],
                nDijetEtaBins, dijetEtaBins[0], dijetEtaBins[1]);
            hs.hGenDijetPtEtaCMMissJerDefExtraArr[iCut]->Sumw2();
            hs.hRecoDijetPtEtaCMFakeJerDefExtraArr[iCut] = std::make_unique<TH2D>(
                Form("hRecoDijetPtEtaCMFakeJerDefExtra_%d", iCut),
                Form("Reco dijet fake for eta-dependent default JER (|#eta| < %.1f);p_{T}^{ave} (GeV);#eta_{CM}", etaCuts[iCut]),
                nDijetPtBins, dijetPtBins[0], dijetPtBins[1],
                nDijetEtaBins, dijetEtaBins[0], dijetEtaBins[1]);
            hs.hRecoDijetPtEtaCMFakeJerDefExtraArr[iCut]->Sumw2();
            hs.hUnfoldingPairClassificationArr[iCut] = std::make_unique<TH1D>(
                Form("hUnfoldingPairClassification_%d", iCut),
                Form("Unfolding pair classification (|#eta| < %.1f);Pair category;Weighted events", etaCuts[iCut]),
                unfolding_diagnostics::nPairCategories, 0.5,
                unfolding_diagnostics::nPairCategories + 0.5);
            hs.hUnfoldingPairClassificationArr[iCut]->Sumw2();

            auto *classificationAxis = hs.hUnfoldingPairClassificationArr[iCut]->GetXaxis();
            classificationAxis->SetBinLabel(unfolding_diagnostics::kMatchedDirect, "Matched direct");
            classificationAxis->SetBinLabel(unfolding_diagnostics::kMatchedSwapped, "Matched swapped");
            classificationAxis->SetBinLabel(unfolding_diagnostics::kGenPassRecoFail, "Gen pass, reco fail");
            classificationAxis->SetBinLabel(unfolding_diagnostics::kRecoPassGenFail, "Reco pass, gen fail");
            classificationAxis->SetBinLabel(unfolding_diagnostics::kSelectedPairMismatch, "Selected-pair mismatch");
            classificationAxis->SetBinLabel(unfolding_diagnostics::kMissingOneRecoReference, "Missing one reco reference");
            classificationAxis->SetBinLabel(unfolding_diagnostics::kMissingBothRecoReferences, "Missing both reco references");
            hs.hUnfoldingPairClassificationJerDefExtraArr[iCut] = std::make_unique<TH1D>(
                Form("hUnfoldingPairClassificationJerDefExtra_%d", iCut),
                Form("Unfolding pair classification for eta-dependent default JER (|#eta| < %.1f);Pair category;Weighted events", etaCuts[iCut]),
                unfolding_diagnostics::nPairCategories, 0.5,
                unfolding_diagnostics::nPairCategories + 0.5);
            hs.hUnfoldingPairClassificationJerDefExtraArr[iCut]->Sumw2();
            auto *extraClassificationAxis = hs.hUnfoldingPairClassificationJerDefExtraArr[iCut]->GetXaxis();
            for (int category = 1; category <= unfolding_diagnostics::nPairCategories; ++category) {
                extraClassificationAxis->SetBinLabel(category, classificationAxis->GetBinLabel(category));
            }
        } // for (int iCut{0}; iCut < nEtaCuts; ++iCut)



        //
        // Ref level histograms
        //

        // Ref jet histograms
        hs.hRefInclusiveJetPtEtaLabUnflipped = std::make_unique<TH2D>("hRefInclusiveJetPtEtaLabUnflipped", 
                                                                      "Ref jet #eta (lab frame, unflipped) vs p_{T};p_{T} (GeV);#eta;", 
                                                                      nJetPtBins, jetPtBins[0], jetPtBins[1],
                                                                      nJetEtaBins, jetEtaBins[0], jetEtaBins[1]);
        hs.hRefInclusiveJetPtEtaLabUnflipped->Sumw2();
        hs.hRefInclusiveJetPtEtaLab = std::make_unique<TH2D>("hRefInclusiveJetPtEtaLab", 
                                                              "Ref jet #eta (lab frame) vs p_{T};p_{T} (GeV);#eta;", 
                                                              nJetPtBins, jetPtBins[0], jetPtBins[1],
                                                              nJetEtaBins, jetEtaBins[0], jetEtaBins[1]);
        hs.hRefInclusiveJetPtEtaLab->Sumw2();
        hs.hRefInclusiveJetPtEtaCM = std::make_unique<TH2D>("hRefInclusiveJetPtEtaCM", 
                                                              "Ref jet #eta (CM frame) vs p_{T};p_{T} (GeV);#eta_{CM};", 
                                                              nJetPtBins, jetPtBins[0], jetPtBins[1],
                                                              nJetEtaBins, jetEtaBins[0], jetEtaBins[1]);
        hs.hRefInclusiveJetPtEtaCM->Sumw2();
        hs.hRefInclusiveJetTrkMaxPtEtaLabUnflipped = std::make_unique<TH2D>("hRefInclusiveJetTrkMaxPtEtaLabUnflipped", 
                                                                      "Ref jet track max p_{T} (lab frame, unflipped) vs jet p_{T} (TrkMax selection);p_{T}^{jet} (GeV);#eta;", 
                                                                      nJetPtBins, jetPtBins[0], jetPtBins[1],
                                                                      nJetEtaBins, jetEtaBins[0], jetEtaBins[1]);
        hs.hRefInclusiveJetTrkMaxPtEtaLabUnflipped->Sumw2();
        hs.hRefInclusiveJetTrkMaxPtEtaLab = std::make_unique<TH2D>("hRefInclusiveJetTrkMaxPtEtaLab", 
                                                                    "Ref jet track max p_{T} (lab frame) vs jet p_{T} (TrkMax selection);p_{T}^{jet} (GeV);#eta;", 
                                                                    nJetPtBins, jetPtBins[0], jetPtBins[1],
                                                                    nJetEtaBins, jetEtaBins[0], jetEtaBins[1]);
        hs.hRefInclusiveJetTrkMaxPtEtaLab->Sumw2();
        hs.hRefInclusiveJetTrkMaxPtEtaCM = std::make_unique<TH2D>("hRefInclusiveJetTrkMaxPtEtaCM", 
                                                                    "Ref jet track max p_{T} (CM frame) vs jet p_{T} (TrkMax selection);p_{T}^{jet} (GeV);#eta_{CM};", 
                                                                    nJetPtBins, jetPtBins[0], jetPtBins[1],
                                                                    nJetEtaBins, jetEtaBins[0], jetEtaBins[1]);
        hs.hRefInclusiveJetTrkMaxPtEtaCM->Sumw2();
        hs.hRefInclusiveJetPtEtaStdBins = std::make_unique<TH2D>("hRefInclusiveJetPtEtaStdBins", 
                                                                "Ref jet #eta (standard bins) vs p_{T};p_{T} (GeV);#eta;",
                                                                nJetPtBins, jetPtBins[0], jetPtBins[1],
                                                                jetEtaL2L3StdBins, jetEtaL2L3StdVals);
        hs.hRefInclusiveJetPtEtaStdBins->Sumw2();
        hs.hRefInclusiveJetNoSelPtEtaLabUnflipped = std::make_unique<TH2D>("hRefInclusiveJetNoSelPtEtaLabUnflipped", 
                                                                      "Ref jet #eta (lab frame, unflipped) vs p_{T} (no selection);p_{T} (GeV);#eta;", 
                                                                      nJetPtBins, jetPtBins[0], jetPtBins[1],
                                                                      nJetEtaBins, jetEtaBins[0], jetEtaBins[1]);
        hs.hRefInclusiveJetNoSelPtEtaLabUnflipped->Sumw2();
        hs.hRefInclusiveJetNoSelPtEtaLab = std::make_unique<TH2D>("hRefInclusiveJetNoSelPtEtaLab", 
                                                              "Ref jet #eta (lab frame) vs p_{T} (no selection);p_{T} (GeV);#eta;", 
                                                              nJetPtBins, jetPtBins[0], jetPtBins[1],
                                                              nJetEtaBins, jetEtaBins[0], jetEtaBins[1]);
        hs.hRefInclusiveJetNoSelPtEtaLab->Sumw2();
        hs.hRefInclusiveJetNoSelPtEtaCM = std::make_unique<TH2D>("hRefInclusiveJetNoSelPtEtaCM", 
                                                              "Ref jet #eta (CM frame) vs p_{T} (no selection);p_{T} (GeV);#eta_{CM};", 
                                                              nJetPtBins, jetPtBins[0], jetPtBins[1],
                                                              nJetEtaBins, jetEtaBins[0], jetEtaBins[1]);
        hs.hRefInclusiveJetNoSelPtEtaCM->Sumw2();

        auto makeRefSelInclusiveJetHistogram = [&](const char *name, const char *title) {
            auto histogram = std::make_unique<TH2D>(
                name, title, nJetPtBins, jetPtBins[0], jetPtBins[1],
                nJetEtaBins, jetEtaBins[0], jetEtaBins[1]);
            histogram->Sumw2();
            return histogram;
        };
        hs.hRefSelInclusiveJetPtEtaLabUnflipped = makeRefSelInclusiveJetHistogram(
            "hRefSelInclusiveJetPtEtaLabUnflipped", "Ref-selected jet #eta (lab frame, unflipped) vs p_{T};p_{T} (GeV);#eta");
        hs.hRefSelInclusiveJetPtEtaLab = makeRefSelInclusiveJetHistogram(
            "hRefSelInclusiveJetPtEtaLab", "Ref-selected jet #eta (lab frame) vs p_{T};p_{T} (GeV);#eta");
        hs.hRefSelInclusiveJetPtEtaCM = makeRefSelInclusiveJetHistogram(
            "hRefSelInclusiveJetPtEtaCM", "Ref-selected jet #eta (CM frame) vs p_{T};p_{T} (GeV);#eta_{CM}");
        hs.hRefSelInclusiveJetTrkMaxPtEtaLabUnflipped = makeRefSelInclusiveJetHistogram(
            "hRefSelInclusiveJetTrkMaxPtEtaLabUnflipped", "Ref-selected jet #eta (lab frame, unflipped) vs p_{T} (TrkMax);p_{T} (GeV);#eta");
        hs.hRefSelInclusiveJetTrkMaxPtEtaLab = makeRefSelInclusiveJetHistogram(
            "hRefSelInclusiveJetTrkMaxPtEtaLab", "Ref-selected jet #eta (lab frame) vs p_{T} (TrkMax);p_{T} (GeV);#eta");
        hs.hRefSelInclusiveJetTrkMaxPtEtaCM = makeRefSelInclusiveJetHistogram(
            "hRefSelInclusiveJetTrkMaxPtEtaCM", "Ref-selected jet #eta (CM frame) vs p_{T} (TrkMax);p_{T} (GeV);#eta_{CM}");
        hs.hRefSelInclusiveJetNoSelPtEtaLabUnflipped = makeRefSelInclusiveJetHistogram(
            "hRefSelInclusiveJetNoSelPtEtaLabUnflipped", "Ref-selected jet #eta (lab frame, unflipped) vs p_{T} (NoSel);p_{T} (GeV);#eta");
        hs.hRefSelInclusiveJetNoSelPtEtaLab = makeRefSelInclusiveJetHistogram(
            "hRefSelInclusiveJetNoSelPtEtaLab", "Ref-selected jet #eta (lab frame) vs p_{T} (NoSel);p_{T} (GeV);#eta");
        hs.hRefSelInclusiveJetNoSelPtEtaCM = makeRefSelInclusiveJetHistogram(
            "hRefSelInclusiveJetNoSelPtEtaCM", "Ref-selected jet #eta (CM frame) vs p_{T} (NoSel);p_{T} (GeV);#eta_{CM}");

        // Ref dijet histograms

        hs.hRefDijetPtEtaLabUnflipped = std::make_unique<TH2D>("hRefDijetPtEtaLabUnflipped", 
                                                               "Ref dijet #eta (lab frame, unflipped) vs p_{T}^{ave} (|#eta_{CM}^{jet}|<1.9);p_{T}^{ave} (GeV);#eta", 
                                                               nDijetPtBins, dijetPtBins[0], dijetPtBins[1],
                                                               nDijetEtaBins, dijetEtaBins[0], dijetEtaBins[1]);
        hs.hRefDijetPtEtaLabUnflipped->Sumw2();
        hs.hRefDijetPtEtaLab = std::make_unique<TH2D>("hRefDijetPtEtaLab", 
                                                      "Ref dijet #eta (lab frame) vs p_{T}^{ave} (|#eta_{CM}^{jet}|<1.9);p_{T}^{ave} (GeV);#eta", 
                                                      nDijetPtBins, dijetPtBins[0], dijetPtBins[1],
                                                      nDijetEtaBins, dijetEtaBins[0], dijetEtaBins[1]);
        hs.hRefDijetPtEtaLab->Sumw2();
        hs.hRefDijetPtEtaCM = std::make_unique<TH2D>("hRefDijetPtEtaCM", 
                                                     "Ref dijet #eta (CM frame) vs p_{T}^{ave} (|#eta_{CM}^{jet}|<1.9);p_{T}^{ave} (GeV);#eta_{CM}", 
                                                     nDijetPtBins, dijetPtBins[0], dijetPtBins[1],
                                                     nDijetEtaBins, dijetEtaBins[0], dijetEtaBins[1]);
        hs.hRefDijetPtEtaCM->Sumw2();

        for (int iCut{0}; iCut < nEtaCuts; ++iCut) {
            hs.hRefDijetPtEtaLabArr[iCut] = std::make_unique<TH2D>(Form("hRefDijetPtEtaLab_%d", iCut),
                                            Form("Ref dijet #eta (lab frame, |#eta| < %.1f) vs p_{T}^{ave};p_{T}^{ave} (GeV);#eta", etaCuts[iCut]),
                                            nDijetPtBins, dijetPtBins[0], dijetPtBins[1],
                                            nDijetEtaBins, dijetEtaBins[0], dijetEtaBins[1]);
            hs.hRefDijetPtEtaLabArr[iCut]->Sumw2();
            hs.hRecoDijetPtEtaLabPointingResArr[iCut] = std::make_unique<TH2D>(Form("hRecoDijetPtEtaLabPointingRes_%d", iCut),
                                            Form("Reco dijet #eta (lab frame, matched pair, |#eta^{reco}| < %.1f) vs reco p_{T}^{ave} (pointing resolution);p_{T}^{ave} (GeV);#eta", etaCuts[iCut]),
                                            nDijetPtBins, dijetPtBins[0], dijetPtBins[1],
                                            nDijetEtaBins, dijetEtaBins[0], dijetEtaBins[1]);
            hs.hRecoDijetPtEtaLabPointingResArr[iCut]->Sumw2();
            hs.hRefDijetPtEtaLabPointingResArr[iCut] = std::make_unique<TH2D>(Form("hRefDijetPtEtaLabPointingRes_%d", iCut),
                                            Form("Ref dijet #eta (lab frame, |#eta| < %.1f) vs p_{T}^{ave} (pointing resolution);p_{T}^{ave} (GeV);#eta", etaCuts[iCut]),
                                            nDijetPtBins, dijetPtBins[0], dijetPtBins[1],
                                            nDijetEtaBins, dijetEtaBins[0], dijetEtaBins[1]);
            hs.hRefDijetPtEtaLabPointingResArr[iCut]->Sumw2();
            hs.hRefDijetPtEtaLabPointingResRefPtAveArr[iCut] = std::make_unique<TH2D>(Form("hRefDijetPtEtaLabPointingResRefPtAve_%d", iCut),
                                            Form("Ref dijet #eta (lab frame, |#eta| < %.1f) vs ref p_{T}^{ave} (pointing resolution);p_{T}^{ave,ref} (GeV);#eta", etaCuts[iCut]),
                                            nDijetPtBins, dijetPtBins[0], dijetPtBins[1],
                                            nDijetEtaBins, dijetEtaBins[0], dijetEtaBins[1]);
            hs.hRefDijetPtEtaLabPointingResRefPtAveArr[iCut]->Sumw2();
            hs.hRefDijetPtEtaCMArr[iCut] = std::make_unique<TH2D>(Form("hRefDijetPtEtaCM_%d", iCut), 
                                                Form("Ref dijet #eta_{CM} (CM frame, |#eta| < %.1f) vs p_{T}^{ave};p_{T}^{ave} (GeV);#eta_{CM}", etaCuts[iCut]), 
                                                nDijetPtBins, dijetPtBins[0], dijetPtBins[1],
                                                nDijetEtaBins, dijetEtaBins[0], dijetEtaBins[1]);
            hs.hRefDijetPtEtaCMArr[iCut]->Sumw2();
            hs.hRefDijetPtEtaCMControlledSampleArr[iCut] = std::make_unique<TH2D>(Form("hRefDijetPtEtaCMControlledSample_%d", iCut),
                                                Form("Ref dijet #eta_{CM}, controlled sample (|#eta| < %.1f) vs reco p_{T}^{ave};p_{T}^{ave} (GeV);#eta_{CM}", etaCuts[iCut]),
                                                nDijetPtBins, dijetPtBins[0], dijetPtBins[1],
                                                nDijetEtaBins, dijetEtaBins[0], dijetEtaBins[1]);
            hs.hRefDijetPtEtaCMControlledSampleArr[iCut]->Sumw2();
            hs.hRefDijetPtEtaCMStudiedSampleArr[iCut] = std::make_unique<TH2D>(Form("hRefDijetPtEtaCMStudiedSample_%d", iCut),
                                                Form("Ref dijet #eta_{CM}, studied sample (|#eta| < %.1f) vs reco p_{T}^{ave};p_{T}^{ave} (GeV);#eta_{CM}", etaCuts[iCut]),
                                                nDijetPtBins, dijetPtBins[0], dijetPtBins[1],
                                                nDijetEtaBins, dijetEtaBins[0], dijetEtaBins[1]);
            hs.hRefDijetPtEtaCMStudiedSampleArr[iCut]->Sumw2();

            hs.hRefDijetPtEtaCMArrJerUp[iCut] = std::make_unique<TH2D>(Form("hRefDijetPtEtaCMJerUp_%d", iCut),
                                            Form("Ref dijet #eta_{CM} (CM frame, |#eta| < %.1f) vs p_{T}^{ave} (JER up);p_{T}^{ave} (GeV);#eta_{CM}", etaCuts[iCut]),
                                            nDijetPtBins, dijetPtBins[0], dijetPtBins[1],
                                            nDijetEtaBins, dijetEtaBins[0], dijetEtaBins[1]);
            hs.hRefDijetPtEtaCMArrJerUp[iCut]->Sumw2();
            hs.hRefDijetPtEtaCMArrJerDown[iCut] = std::make_unique<TH2D>(Form("hRefDijetPtEtaCMJerDown_%d", iCut),
                                            Form("Ref dijet #eta_{CM} (CM frame, |#eta| < %.1f) vs p_{T}^{ave} (JER down);p_{T}^{ave} (GeV);#eta_{CM}", etaCuts[iCut]),
                                            nDijetPtBins, dijetPtBins[0], dijetPtBins[1],
                                            nDijetEtaBins, dijetEtaBins[0], dijetEtaBins[1]);
            hs.hRefDijetPtEtaCMArrJerDown[iCut]->Sumw2();
            hs.hRefDijetPtEtaCMArrJerDef[iCut] = std::make_unique<TH2D>(Form("hRefDijetPtEtaCMJerDef_%d", iCut),
                                            Form("Ref dijet #eta_{CM} (CM frame, |#eta| < %.1f) vs p_{T}^{ave} (JER default);p_{T}^{ave} (GeV);#eta_{CM}", etaCuts[iCut]),
                                            nDijetPtBins, dijetPtBins[0], dijetPtBins[1],
                                            nDijetEtaBins, dijetEtaBins[0], dijetEtaBins[1]);
            hs.hRefDijetPtEtaCMArrJerDef[iCut]->Sumw2();
            hs.hRecoDijetPtEtaCMPointingResArr[iCut] = std::make_unique<TH2D>(Form("hRecoDijetPtEtaCMPointingRes_%d", iCut),
                                            Form("Reco dijet #eta_{CM} (matched pair, |#eta^{reco}| < %.1f) vs reco p_{T}^{ave} (pointing resolution);p_{T}^{ave} (GeV);#eta_{CM}", etaCuts[iCut]),
                                            nDijetPtBins, dijetPtBins[0], dijetPtBins[1],
                                            nDijetEtaBins, dijetEtaBins[0], dijetEtaBins[1]);
            hs.hRecoDijetPtEtaCMPointingResArr[iCut]->Sumw2();
            hs.hRefDijetPtEtaCMPointingResArr[iCut] = std::make_unique<TH2D>(Form("hRefDijetPtEtaCMPointingRes_%d", iCut),
                                            Form("Ref dijet #eta_{CM} (CM frame, |#eta^{ref}| < %.1f) vs reco p_{T}^{ave} (pointing resolution);p_{T}^{ave} (GeV);#eta_{CM}", etaCuts[iCut]),
                                            nDijetPtBins, dijetPtBins[0], dijetPtBins[1],
                                            nDijetEtaBins, dijetEtaBins[0], dijetEtaBins[1]);
            hs.hRefDijetPtEtaCMPointingResArr[iCut]->Sumw2();
            hs.hRefDijetPtEtaCMPointingResRefPtAveArr[iCut] = std::make_unique<TH2D>(Form("hRefDijetPtEtaCMPointingResRefPtAve_%d", iCut),
                                            Form("Ref dijet #eta_{CM} (CM frame, |#eta^{ref}| < %.1f) vs ref p_{T}^{ave} (pointing resolution);p_{T}^{ave,ref} (GeV);#eta_{CM}", etaCuts[iCut]),
                                            nDijetPtBins, dijetPtBins[0], dijetPtBins[1],
                                            nDijetEtaBins, dijetEtaBins[0], dijetEtaBins[1]);
            hs.hRefDijetPtEtaCMPointingResRefPtAveArr[iCut]->Sumw2();
        } // for (int iCut{0}; iCut < nEtaCuts; ++iCut)

        //
        // Ref-selected level histograms
        //

        // Loop over eta cuts for dijet histograms
        for (int iCut{0}; iCut < nEtaCuts; ++iCut) {
            hs.hRefSelDijetPtEtaCMArr[iCut] = std::make_unique<TH2D>(Form("hRefSelDijetPtEtaCM_%d", iCut), 
                                                Form("Ref-selected dijet #eta_{CM} (CM frame, |#eta| < %.1f) vs p_{T}^{ave};p_{T}^{ave} (GeV);#eta_{CM}", etaCuts[iCut]), 
                                                nDijetPtBins, dijetPtBins[0], dijetPtBins[1],
                                                nDijetEtaBins, dijetEtaBins[0], dijetEtaBins[1]);
            hs.hRefSelDijetPtEtaCMArr[iCut]->Sumw2();
        } // for (int iCut{0}; iCut < nEtaCuts; ++iCut)
    } // if (fIsMC)


    //
    // Reco level histograms
    //

    // Reco jet histograms
    hs.hRecoInclusiveJetPtEtaLabUnflippedUnweighted = std::make_unique<TH2D>("hRecoInclusiveJetPtEtaLabUnflippedUnweighted", 
                                                                    "Reco jet #eta (lab frame, unflipped, unweighted) vs p_{T};p_{T} (GeV);#eta", 
                                                                    nJetPtBins, jetPtBins[0], jetPtBins[1],
                                                                    nJetEtaBins, jetEtaBins[0], jetEtaBins[1]);
    hs.hRecoInclusiveJetPtEtaLabUnflippedUnweighted->Sumw2();
    hs.hRecoInclusiveJetPtEtaLabUnflipped = std::make_unique<TH2D>("hRecoInclusiveJetPtEtaLabUnflipped", 
                                                                    "Reco jet #eta (lab frame, unflipped) vs p_{T};p_{T} (GeV);#eta", 
                                                                    nJetPtBins, jetPtBins[0], jetPtBins[1],
                                                                    nJetEtaBins, jetEtaBins[0], jetEtaBins[1]);
    hs.hRecoInclusiveJetPtEtaLabUnflipped->Sumw2();
    hs.hRecoInclusiveJetPtEtaLab = std::make_unique<TH2D>("hRecoInclusiveJetPtEtaLab", 
                                                          "Reco jet #eta (lab frame) vs p_{T};p_{T} (GeV);#eta", 
                                                          nJetPtBins, jetPtBins[0], jetPtBins[1],
                                                          nJetEtaBins, jetEtaBins[0], jetEtaBins[1]);
    hs.hRecoInclusiveJetPtEtaLab->Sumw2();
    hs.hRecoInclusiveJetPtRawEtaLab = std::make_unique<TH2D>("hRecoInclusiveJetPtRawEtaLab",
                                                          "Reco jet #eta (lab frame) vs p_{T}^{raw};p_{T}^{raw} (GeV);#eta",
                                                          nJetPtBins, jetPtBins[0], jetPtBins[1],
                                                          nJetEtaBins, jetEtaBins[0], jetEtaBins[1]);
    hs.hRecoInclusiveJetPtRawEtaLab->Sumw2();
    hs.hRecoInclusiveJetPtEtaCM = std::make_unique<TH2D>("hRecoInclusiveJetPtEtaCM", 
                                                          "Reco jet #eta (CM frame) vs p_{T};p_{T} (GeV);#eta_{CM}", 
                                                          nJetPtBins, jetPtBins[0], jetPtBins[1],
                                                          nJetEtaBins, jetEtaBins[0], jetEtaBins[1]);
    hs.hRecoInclusiveJetPtEtaCM->Sumw2();
    hs.hRecoInclusiveJetPtRawEtaCM = std::make_unique<TH2D>("hRecoInclusiveJetPtRawEtaCM",
                                                          "Reco jet #eta (CM frame) vs p_{T}^{raw};p_{T}^{raw} (GeV);#eta_{CM}",
                                                          nJetPtBins, jetPtBins[0], jetPtBins[1],
                                                          nJetEtaBins, jetEtaBins[0], jetEtaBins[1]);
    hs.hRecoInclusiveJetPtRawEtaCM->Sumw2();
    hs.hRecoInclusiveJetTrkMaxPtEtaLabUnflipped = std::make_unique<TH2D>("hRecoInclusiveJetTrkMaxPtEtaLabUnflipped", 
                                                                        "Reco jet #eta (lab frame, unflipped) vs p_{T} (TrkMax selection);p_{T} (GeV);#eta", 
                                                                        nJetPtBins, jetPtBins[0], jetPtBins[1],
                                                                        nJetEtaBins, jetEtaBins[0], jetEtaBins[1]);
    hs.hRecoInclusiveJetTrkMaxPtEtaLabUnflipped->Sumw2();
    hs.hRecoInclusiveJetTrkMaxPtEtaLab = std::make_unique<TH2D>("hRecoInclusiveJetTrkMaxPtEtaLab", 
                                                                    "Reco jet #eta (lab frame) vs p_{T} (TrkMax selection);p_{T} (GeV);#eta", 
                                                                    nJetPtBins, jetPtBins[0], jetPtBins[1],
                                                                    nJetEtaBins, jetEtaBins[0], jetEtaBins[1]);
    hs.hRecoInclusiveJetTrkMaxPtEtaLab->Sumw2();
    hs.hRecoInclusiveJetTrkMaxPtRawEtaLab = std::make_unique<TH2D>("hRecoInclusiveJetTrkMaxPtRawEtaLab",
                                                                    "Reco jet #eta (lab frame) vs p_{T}^{raw} (TrkMax selection);p_{T}^{raw} (GeV);#eta",
                                                                    nJetPtBins, jetPtBins[0], jetPtBins[1],
                                                                    nJetEtaBins, jetEtaBins[0], jetEtaBins[1]);
    hs.hRecoInclusiveJetTrkMaxPtRawEtaLab->Sumw2();
    hs.hRecoInclusiveJetTrkMaxPtEtaCM = std::make_unique<TH2D>("hRecoInclusiveJetTrkMaxPtEtaCM", 
                                                                    "Reco jet #eta (CM frame) vs p_{T} (TrkMax selection);p_{T} (GeV);#eta_{CM}", 
                                                                    nJetPtBins, jetPtBins[0], jetPtBins[1],
                                                                    nJetEtaBins, jetEtaBins[0], jetEtaBins[1]);
    hs.hRecoInclusiveJetTrkMaxPtEtaCM->Sumw2();
    hs.hRecoInclusiveJetTrkMaxPtRawEtaCM = std::make_unique<TH2D>("hRecoInclusiveJetTrkMaxPtRawEtaCM",
                                                                    "Reco jet #eta (CM frame) vs p_{T}^{raw} (TrkMax selection);p_{T}^{raw} (GeV);#eta_{CM}",
                                                                    nJetPtBins, jetPtBins[0], jetPtBins[1],
                                                                    nJetEtaBins, jetEtaBins[0], jetEtaBins[1]);
    hs.hRecoInclusiveJetTrkMaxPtRawEtaCM->Sumw2();
    hs.hRecoInclusiveJetNoSelPtEtaLabUnflipped = std::make_unique<TH2D>("hRecoInclusiveJetNoSelPtEtaLabUnflipped", 
                                                                    "Reco jet #eta (lab frame, unflipped) vs p_{T} (no selection);p_{T} (GeV);#eta", 
                                                                    nJetPtBins, jetPtBins[0], jetPtBins[1],
                                                                    nJetEtaBins, jetEtaBins[0], jetEtaBins[1]);
    hs.hRecoInclusiveJetNoSelPtEtaLabUnflipped->Sumw2();
    hs.hRecoInclusiveJetNoSelPtEtaLab = std::make_unique<TH2D>("hRecoInclusiveJetNoSelPtEtaLab", 
                                                                    "Reco jet #eta (lab frame) vs p_{T} (no selection);p_{T} (GeV);#eta", 
                                                                    nJetPtBins, jetPtBins[0], jetPtBins[1],
                                                                    nJetEtaBins, jetEtaBins[0], jetEtaBins[1]);
    hs.hRecoInclusiveJetNoSelPtEtaLab->Sumw2();
    hs.hRecoInclusiveJetNoSelPtRawEtaLab = std::make_unique<TH2D>("hRecoInclusiveJetNoSelPtRawEtaLab",
                                                                    "Reco jet #eta (lab frame) vs p_{T}^{raw} (no selection);p_{T}^{raw} (GeV);#eta",
                                                                    nJetPtBins, jetPtBins[0], jetPtBins[1],
                                                                    nJetEtaBins, jetEtaBins[0], jetEtaBins[1]);
    hs.hRecoInclusiveJetNoSelPtRawEtaLab->Sumw2();
    hs.hRecoInclusiveJetNoSelPtEtaCM = std::make_unique<TH2D>("hRecoInclusiveJetNoSelPtEtaCM", 
                                                                    "Reco jet #eta (CM frame) vs p_{T} (no selection);p_{T} (GeV);#eta_{CM}", 
                                                                    nJetPtBins, jetPtBins[0], jetPtBins[1],
                                                                    nJetEtaBins, jetEtaBins[0], jetEtaBins[1]);
    hs.hRecoInclusiveJetNoSelPtEtaCM->Sumw2();
    hs.hRecoInclusiveJetNoSelPtRawEtaCM = std::make_unique<TH2D>("hRecoInclusiveJetNoSelPtRawEtaCM",
                                                                    "Reco jet #eta (CM frame) vs p_{T}^{raw} (no selection);p_{T}^{raw} (GeV);#eta_{CM}",
                                                                    nJetPtBins, jetPtBins[0], jetPtBins[1],
                                                                    nJetEtaBins, jetEtaBins[0], jetEtaBins[1]);
    hs.hRecoInclusiveJetNoSelPtRawEtaCM->Sumw2();
    // for (int iShift{0}; iShift < nEtaShifts; ++iShift) {
    //     hs.hRecoInclusiveJetEtaCMShiftedUnweighted[iShift] = std::make_unique<TH1D>(Form("hRecoInclusiveJetEtaCMShiftedUnweighted_%d", iShift), 
    //                                           Form("Reco jet #eta (CM frame, shifted by %.3f, unweighted);#eta_{CM};dN/d#eta_{CM}", etaShift[iShift]), 
    //                                           nJetEtaBins, jetEtaBins[0], jetEtaBins[1]);
    //     hs.hRecoInclusiveJetEtaCMShiftedUnweighted[iShift]->Sumw2();
    //     hs.hRecoInclusiveJetEtaCMShifted[iShift] = std::make_unique<TH1D>(Form("hRecoInclusiveJetEtaCMShifted_%d", iShift), 
    //                                           Form("Reco jet #eta (CM frame, shifted by %.3f);#eta_{CM};dN/d#eta_{CM}", etaShift[iShift]), 
    //                                           nJetEtaBins, jetEtaBins[0], jetEtaBins[1]);
    //     hs.hRecoInclusiveJetEtaCMShifted[iShift]->Sumw2();
    // } // for (int iShift{0}; iShift < nEtaShifts; ++iShift)

    hs.hRecoInclusiveJetPtEtaStdBins = std::make_unique<TH2D>("hRecoInclusiveJetPtEtaStdBins", 
                                                            "Reco jet #eta (standard bins) vs p_{T};p_{T} (GeV);#eta",
                                                            nJetPtBins, jetPtBins[0], jetPtBins[1],
                                                            jetEtaL2L3StdBins, jetEtaL2L3StdVals);
    hs.hRecoInclusiveJetPtEtaStdBins->Sumw2();
    hs.hRecoInclusiveJetPtPtHat = std::make_unique<TH2D>("hRecoInclusiveJetPtPtHat", 
                                                            "Reco jet #hat{p}_{T} vs p_{T};p_{T} (GeV);#hat{p}_{T} (GeV)",
                                                            nJetPtBins, jetPtBins[0], jetPtBins[1],
                                                            nJetPtBins, jetPtBins[0], jetPtBins[1]);
    hs.hRecoInclusiveJetPtPtHat->Sumw2();

    if (isMc) {
        hs.hRecoInclusiveJetPtEtaLabMatched = std::make_unique<TH2D>("hRecoInclusiveJetPtEtaLabMatched", 
                                                                    "Reco jet #eta (lab frame) vs p_{T} (matched to ref);p_{T} (GeV);#eta", 
                                                                    nJetPtBins, jetPtBins[0], jetPtBins[1],
                                                                    nJetEtaBins, jetEtaBins[0], jetEtaBins[1]);
        hs.hRecoInclusiveJetPtEtaLabMatched->Sumw2();
        hs.hRecoInclusiveJetPtEtaLabUnmatched = std::make_unique<TH2D>("hRecoInclusiveJetPtEtaLabUnmatched", 
                                                                    "Reco jet #eta (lab frame) vs p_{T} (unmatched to ref);p_{T} (GeV);#eta", 
                                                                    nJetPtBins, jetPtBins[0], jetPtBins[1],
                                                                    nJetEtaBins, jetEtaBins[0], jetEtaBins[1]);
        hs.hRecoInclusiveJetPtEtaLabUnmatched->Sumw2();
        hs.hRecoInclusiveJetJESPtEta = std::make_unique<TH3D>("hRecoInclusiveJetJESPtEta", 
                                                                    "Reco jet JES (reco/ref) vs pT vs #eta (standard bins);p_{T}^{reco}/p_{T}^{ref};p_{T} (GeV);#eta",
                                                                    nJetJESBins, jetJESBins[0], jetJESBins[1],
                                                                    nJetPtBins, jetPtBins[0], jetPtBins[1],
                                                                    nJetEtaBins, jetEtaBins[0], jetEtaBins[1]);
        hs.hRecoInclusiveJetJESPtEta->Sumw2();
        {
            // Delta (reco - ref) eta and phi vs ref pT and ref eta (lab, unflipped), for eta smearing.
            const int nDelta = 160, nRefEta = 104;
            std::vector<double> deltaEdges(nDelta + 1), refEtaEdges(nRefEta + 1);
            for (int i = 0; i <= nDelta; ++i) deltaEdges[i] = -0.4 + 0.8 * i / nDelta;
            for (int i = 0; i <= nRefEta; ++i) refEtaEdges[i] = -5.2 + 10.4 * i / nRefEta;
            const std::vector<double> refPtEdges{10., 30., 50., 80., 100., 120., 150., 180., 220., 280., 350., 450., 540., 1010.};
            hs.hRecoInclusiveJetDeltaEtaRefPtEta = std::make_unique<TH3D>("hRecoInclusiveJetDeltaEtaRefPtEta",
                "Matched reco jet #eta^{reco} - #eta^{ref} vs ref p_{T} vs ref #eta (lab, unflipped);#eta^{reco}-#eta^{ref};p_{T}^{ref} (GeV);#eta^{ref}",
                nDelta, deltaEdges.data(), static_cast<int>(refPtEdges.size()) - 1, refPtEdges.data(), nRefEta, refEtaEdges.data());
            hs.hRecoInclusiveJetDeltaEtaRefPtEta->Sumw2();
            hs.hRecoInclusiveJetDeltaPhiRefPtEta = std::make_unique<TH3D>("hRecoInclusiveJetDeltaPhiRefPtEta",
                "Matched reco jet #phi^{reco} - #phi^{ref} (wrapped) vs ref p_{T} vs ref #eta (lab, unflipped);#phi^{reco}-#phi^{ref};p_{T}^{ref} (GeV);#eta^{ref}",
                nDelta, deltaEdges.data(), static_cast<int>(refPtEdges.size()) - 1, refPtEdges.data(), nRefEta, refEtaEdges.data());
            hs.hRecoInclusiveJetDeltaPhiRefPtEta->Sumw2();
            if (gSmearedGenModel) {
                // Twins of the two residual histograms for the smeared-gen pseudo-jets (same axes).
                hs.hGenInclusiveJetDeltaEtaSmearedGenModelPtEta = std::make_unique<TH3D>("hGenInclusiveJetDeltaEtaSmearedGenModelPtEta",
                    "Smeared-gen pseudo-jet #eta' - #eta^{gen} (kept jets, weight/20 per replica);#eta'-#eta^{gen};p_{T}^{gen} (GeV);#eta^{gen} (lab, unflipped)",
                    nDelta, deltaEdges.data(), static_cast<int>(refPtEdges.size()) - 1, refPtEdges.data(), nRefEta, refEtaEdges.data());
                hs.hGenInclusiveJetDeltaEtaSmearedGenModelPtEta->Sumw2();
                hs.hGenInclusiveJetDeltaPhiSmearedGenModelPtEta = std::make_unique<TH3D>("hGenInclusiveJetDeltaPhiSmearedGenModelPtEta",
                    "Smeared-gen pseudo-jet #phi' - #phi^{gen} (wrapped; kept jets, weight/20 per replica);#phi'-#phi^{gen};p_{T}^{gen} (GeV);#eta^{gen} (lab, unflipped)",
                    nDelta, deltaEdges.data(), static_cast<int>(refPtEdges.size()) - 1, refPtEdges.data(), nRefEta, refEtaEdges.data());
                hs.hGenInclusiveJetDeltaPhiSmearedGenModelPtEta->Sumw2();
            }
        }
        if (gSmearedGenModel) {
            hs.hGenInclusiveJetJESSmearedGenModelPtEta = std::make_unique<TH3D>("hGenInclusiveJetJESSmearedGenModelPtEta",
                "Smeared-gen pseudo-jet p_{T}'/p_{T}^{gen} (kept jets, weight/20 per replica);p_{T}'/p_{T}^{gen};p_{T}^{gen} (GeV);#eta^{gen}",
                nJetJESBins, jetJESBins[0], jetJESBins[1],
                nJetPtBins, jetPtBins[0], jetPtBins[1],
                nJetEtaBins, jetEtaBins[0], jetEtaBins[1]);
            hs.hGenInclusiveJetJESSmearedGenModelPtEta->Sumw2();
        }

        hs.hRecoInclusiveJetJESDefNoSFPtEta = std::make_unique<TH3D>("hRecoInclusiveJetJESDefNoSFPtEta", 
                                                                    "Reco jet JES default (reco/ref) vs pT vs #eta (standard bins, no scaling);p_{T}^{reco}/p_{T}^{ref};p_{T} (GeV);#eta",
                                                                    nJetJESBins, jetJESBins[0], jetJESBins[1],
                                                                    nJetPtBins, jetPtBins[0], jetPtBins[1],
                                                                    nJetEtaBins, jetEtaBins[0], jetEtaBins[1]);
        hs.hRecoInclusiveJetJESDefNoSFPtEta->Sumw2();
        hs.hRecoInclusiveJetJESDefDoublePtEta = std::make_unique<TH3D>("hRecoInclusiveJetJESDefDoublePtEta", 
                                                                    "Reco jet JES default (reco/ref) vs pT vs #eta (standard bins, double scaling);p_{T}^{reco}/p_{T}^{ref};p_{T} (GeV);#eta",
                                                                    nJetJESBins, jetJESBins[0], jetJESBins[1],
                                                                    nJetPtBins, jetPtBins[0], jetPtBins[1],
                                                                    nJetEtaBins, jetEtaBins[0], jetEtaBins[1]);
        hs.hRecoInclusiveJetJESDefDoublePtEta->Sumw2();
        hs.hRecoInclusiveJetJESDefNinetyPtEta = std::make_unique<TH3D>("hRecoInclusiveJetJESDefNinetyPtEta", 
                                                                    "Reco jet JES default (reco/ref) vs pT vs #eta (standard bins, 90% scaling);p_{T}^{reco}/p_{T}^{ref};p_{T} (GeV);#eta",
                                                                    nJetJESBins, jetJESBins[0], jetJESBins[1],
                                                                    nJetPtBins, jetPtBins[0], jetPtBins[1],
                                                                    nJetEtaBins, jetEtaBins[0], jetEtaBins[1]);
        hs.hRecoInclusiveJetJESDefNinetyPtEta->Sumw2();
        hs.hRecoInclusiveJetJESDefPtEta = std::make_unique<TH3D>("hRecoInclusiveJetJESDefPtEta", 
                                                                    "Reco jet JES default (reco/ref) vs pT vs #eta (standard bins);p_{T}^{reco}/p_{T}^{ref};p_{T} (GeV);#eta",
                                                                    nJetJESBins, jetJESBins[0], jetJESBins[1],
                                                                    nJetPtBins, jetPtBins[0], jetPtBins[1],
                                                                    nJetEtaBins, jetEtaBins[0], jetEtaBins[1]);
        hs.hRecoInclusiveJetJESDefPtEta->Sumw2();
        hs.hRecoInclusiveJetJESUpPtEta = std::make_unique<TH3D>("hRecoInclusiveJetJESUpPtEta", 
                                                                    "Reco jet JES up (reco/ref) vs pT vs #eta (standard bins);p_{T}^{reco}/p_{T}^{ref};p_{T} (GeV);#eta",
                                                                    nJetJESBins, jetJESBins[0], jetJESBins[1],
                                                                    nJetPtBins, jetPtBins[0], jetPtBins[1],
                                                                    nJetEtaBins, jetEtaBins[0], jetEtaBins[1]);
        hs.hRecoInclusiveJetJESUpPtEta->Sumw2();
        hs.hRecoInclusiveJetJESDownPtEta = std::make_unique<TH3D>("hRecoInclusiveJetJESDownPtEta", 
                                                                        "Reco jet JES down (reco/ref) vs pT vs #eta (standard bins);p_{T}^{reco}/p_{T}^{ref};p_{T} (GeV);#eta",
                                                                        nJetJESBins, jetJESBins[0], jetJESBins[1],
                                                                        nJetPtBins, jetPtBins[0], jetPtBins[1],
                                                                        nJetEtaBins, jetEtaBins[0], jetEtaBins[1]);
        hs.hRecoInclusiveJetJESDownPtEta->Sumw2();
    }

    // Reco dijet histograms

    hs.hRecoDijetPtEtaLabUnflipped = std::make_unique<TH2D>("hRecoDijetPtEtaLabUnflipped", 
                                                            "Reco dijet #eta (lab frame, unflipped) vs p_{T}^{ave} (with |#eta_{CM}^{jet}|<1.9);p_{T}^{ave} (GeV);#eta",
                                                            nDijetPtBins, dijetPtBins[0], dijetPtBins[1],
                                                            nDijetEtaBins, dijetEtaBins[0], dijetEtaBins[1]);
    hs.hRecoDijetPtEtaLabUnflipped->Sumw2();
    hs.hRecoDijetPtEtaLab = std::make_unique<TH2D>("hRecoDijetPtEtaLab", 
                                                   "Reco dijet #eta (lab frame) vs p_{T}^{ave} (with |#eta_{CM}^{jet}|<1.9);p_{T}^{ave} (GeV);#eta",
                                                   nDijetPtBins, dijetPtBins[0], dijetPtBins[1],
                                                   nDijetEtaBins, dijetEtaBins[0], dijetEtaBins[1]);
    hs.hRecoDijetPtEtaLab->Sumw2();
    hs.hRecoDijetPtEtaCM = std::make_unique<TH2D>("hRecoDijetPtEtaCM", 
                                                  "Reco dijet #eta_{CM} (CM frame) vs p_{T}^{ave} (with |#eta_{CM}^{jet}|<1.9);p_{T}^{ave} (GeV);#eta_{CM}",
                                                  nDijetPtBins, dijetPtBins[0], dijetPtBins[1],
                                                  nDijetEtaBins, dijetEtaBins[0], dijetEtaBins[1]);
    hs.hRecoDijetPtEtaCM->Sumw2();

    hs.hRecoInclusiveJetRawPtEtaLabUnflipped = std::make_unique<TH2D>(
            "hRecoInclusiveJetRawPtEtaLabUnflipped",
            "Selected reco jet #eta (lab frame, unflipped) vs raw p_{T};raw p_{T} (GeV);#eta",
            nJetPtBins, jetPtBins[0], jetPtBins[1],
            nJetEtaBins, jetEtaBins[0], jetEtaBins[1]);
    hs.hRecoInclusiveJetRawPtEtaLabUnflipped->Sumw2();

    hs.hRecoDijetPtEtaCMRegion = std::make_unique<TH3D>(
        "hRecoDijetPtEtaCMRegion",
        "Reco dijet #eta_{CM} vs p_{T}^{ave} vs control region (data, |#eta_{CM}^{jet}|<1.9);p_{T}^{ave} (GeV);#eta_{CM}^{dijet};Reco region",
        nDijetPtBins, dijetPtBins[0], dijetPtBins[1],
        nDijetEtaBins, dijetEtaBins[0], dijetEtaBins[1],
        analysis_contract::kNDijetRegions, .5, analysis_contract::kNDijetRegions + .5);
    hs.hRecoDijetPtEtaCMRegion->Sumw2();
    hs.hRecoDijetPtEtaCMRunArr[nDiagnosticRuns] = std::make_unique<TH2D>(
        "hRecoDijetPtEtaCMRunIntegrated",
        "Reco dijet #eta_{CM} vs p_{T}^{ave}, all runs (|#eta_{CM}^{jet}|<1.9);p_{T}^{ave} (GeV);#eta_{CM}^{dijet}",
        nDijetPtBins, dijetPtBins[0], dijetPtBins[1],
        nDijetEtaBins, dijetEtaBins[0], dijetEtaBins[1]);
    hs.hRecoDijetPtEtaCMRunArr[nDiagnosticRuns]->Sumw2();
    for (int iRun{0}; iRun < nDiagnosticRuns; ++iRun) {
        hs.hRecoDijetPtEtaCMRunArr[iRun] = std::make_unique<TH2D>(
            Form("hRecoDijetPtEtaCMRun_%u", diagnosticRunIds[iRun]),
            Form("Reco dijet #eta_{CM} vs p_{T}^{ave}, run %u (PU %.3g, |#eta_{CM}^{jet}|<1.9);p_{T}^{ave} (GeV);#eta_{CM}^{dijet}",
                 diagnosticRunIds[iRun], diagnosticRunPileup[iRun]),
            nDijetPtBins, dijetPtBins[0], dijetPtBins[1],
            nDijetEtaBins, dijetEtaBins[0], dijetEtaBins[1]);
        hs.hRecoDijetPtEtaCMRunArr[iRun]->Sumw2();
    }

    for (int iCut{0}; iCut < nEtaCuts; ++iCut) {
        hs.hRecoDijetPtEtaLabArr[iCut] = std::make_unique<TH2D>(Form("hRecoDijetPtEtaLab_%d", iCut),
                                            Form("Reco dijet #eta (lab frame, |#eta| < %.1f) vs p_{T}^{ave};p_{T}^{ave} (GeV);#eta", etaCuts[iCut]),
                                            nDijetPtBins, dijetPtBins[0], dijetPtBins[1],
                                            nDijetEtaBins, dijetEtaBins[0], dijetEtaBins[1]);
        hs.hRecoDijetPtEtaLabArr[iCut]->Sumw2();
        hs.hRecoDijetPtEtaCMArr[iCut] = std::make_unique<TH2D>(Form("hRecoDijetPtEtaCM_%d", iCut), 
                                            Form("Reco dijet #eta_{CM} (CM frame, |#eta| < %.1f) vs p_{T}^{ave};p_{T}^{ave} (GeV);#eta_{CM}", etaCuts[iCut]), 
                                            nDijetPtBins, dijetPtBins[0], dijetPtBins[1],
                                            nDijetEtaBins, dijetEtaBins[0], dijetEtaBins[1]);
        hs.hRecoDijetPtEtaCMArr[iCut]->Sumw2();

        if (isMc) {
            hs.hRecoDijetPtEtaCMControlledSampleArr[iCut] = std::make_unique<TH2D>(Form("hRecoDijetPtEtaCMControlledSample_%d", iCut),
                                                Form("Reco dijet #eta_{CM}, controlled sample (|#eta| < %.1f) vs p_{T}^{ave};p_{T}^{ave} (GeV);#eta_{CM}", etaCuts[iCut]),
                                                nDijetPtBins, dijetPtBins[0], dijetPtBins[1],
                                                nDijetEtaBins, dijetEtaBins[0], dijetEtaBins[1]);
            hs.hRecoDijetPtEtaCMControlledSampleArr[iCut]->Sumw2();
            hs.hRecoDijetPtEtaCMStudiedSampleArr[iCut] = std::make_unique<TH2D>(Form("hRecoDijetPtEtaCMStudiedSample_%d", iCut),
                                                Form("Reco dijet #eta_{CM}, studied sample (|#eta| < %.1f) vs p_{T}^{ave};p_{T}^{ave} (GeV);#eta_{CM}", etaCuts[iCut]),
                                                nDijetPtBins, dijetPtBins[0], dijetPtBins[1],
                                                nDijetEtaBins, dijetEtaBins[0], dijetEtaBins[1]);
            hs.hRecoDijetPtEtaCMStudiedSampleArr[iCut]->Sumw2();
            hs.hRecoDijetPtEtaCMArrJerDefNoSF[iCut] = std::make_unique<TH2D>(Form("hRecoDijetPtEtaCMJerDefNoSF_%d", iCut), 
                                            Form("Reco dijet #eta_{CM} (CM frame, |#eta| < %.1f) vs p_{T}^{ave} (JER no SF);p_{T}^{ave} (GeV);#eta_{CM}", etaCuts[iCut]), 
                                            nDijetPtBins, dijetPtBins[0], dijetPtBins[1],
                                            nDijetEtaBins, dijetEtaBins[0], dijetEtaBins[1]);
            hs.hRecoDijetPtEtaCMArrJerDefNoSF[iCut]->Sumw2();
            hs.hRecoDijetPtEtaCMArrJerDefDoubleSF[iCut] = std::make_unique<TH2D>(Form("hRecoDijetPtEtaCMJerDefDoubleSF_%d", iCut), 
                                            Form("Reco dijet #eta_{CM} (CM frame, |#eta| < %.1f) vs p_{T}^{ave} (JER default, double SF);p_{T}^{ave} (GeV);#eta_{CM}", etaCuts[iCut]), 
                                            nDijetPtBins, dijetPtBins[0], dijetPtBins[1],
                                            nDijetEtaBins, dijetEtaBins[0], dijetEtaBins[1]);
            hs.hRecoDijetPtEtaCMArrJerDefDoubleSF[iCut]->Sumw2();
            hs.hRecoDijetPtEtaCMArrJerDefNinetySF[iCut] = std::make_unique<TH2D>(Form("hRecoDijetPtEtaCMJerDefNinetySF_%d", iCut), 
                                            Form("Reco dijet #eta_{CM} (CM frame, |#eta| < %.1f) vs p_{T}^{ave} (JER default, 90%% SF);p_{T}^{ave} (GeV);#eta_{CM}", etaCuts[iCut]), 
                                            nDijetPtBins, dijetPtBins[0], dijetPtBins[1],
                                            nDijetEtaBins, dijetEtaBins[0], dijetEtaBins[1]);
            hs.hRecoDijetPtEtaCMArrJerDefNinetySF[iCut]->Sumw2();

            hs.hRecoDijetPtEtaCMArrJerUp[iCut] = std::make_unique<TH2D>(Form("hRecoDijetPtEtaCMJerUp_%d", iCut), 
                                            Form("Reco dijet #eta_{CM} (CM frame, |#eta| < %.1f) vs p_{T}^{ave} (JER up);p_{T}^{ave} (GeV);#eta_{CM}", etaCuts[iCut]), 
                                            nDijetPtBins, dijetPtBins[0], dijetPtBins[1],
                                            nDijetEtaBins, dijetEtaBins[0], dijetEtaBins[1]);
            hs.hRecoDijetPtEtaCMArrJerUp[iCut]->Sumw2();
            hs.hRecoDijetPtEtaCMArrJerDown[iCut] = std::make_unique<TH2D>(Form("hRecoDijetPtEtaCMJerDown_%d", iCut), 
                                            Form("Reco dijet #eta_{CM} (CM frame, |#eta| < %.1f) vs p_{T}^{ave} (JER down);p_{T}^{ave} (GeV);#eta_{CM}", etaCuts[iCut]), 
                                            nDijetPtBins, dijetPtBins[0], dijetPtBins[1],
                                            nDijetEtaBins, dijetEtaBins[0], dijetEtaBins[1]);
            hs.hRecoDijetPtEtaCMArrJerDown[iCut]->Sumw2();
            hs.hRecoDijetPtEtaCMArrJerDef[iCut] = std::make_unique<TH2D>(Form("hRecoDijetPtEtaCMJerDef_%d", iCut), 
                                            Form("Reco dijet #eta_{CM} (CM frame, |#eta| < %.1f) vs p_{T}^{ave} (JER default);p_{T}^{ave} (GeV);#eta_{CM}", etaCuts[iCut]), 
                                            nDijetPtBins, dijetPtBins[0], dijetPtBins[1],
                                            nDijetEtaBins, dijetEtaBins[0], dijetEtaBins[1]);
            hs.hRecoDijetPtEtaCMArrJerDef[iCut]->Sumw2();

            auto makeRecoJerExtraHistogram = [&](const char *variation, const char *title,
                                               std::unique_ptr<TH2D> *fullArr) {
                fullArr[iCut] = std::make_unique<TH2D>(
                    Form("hRecoDijetPtEtaCM%s_%d", variation, iCut),
                    Form("Reco dijet #eta_{CM} (CM frame, |#eta| < %.1f) vs p_{T}^{ave} (%s);p_{T}^{ave} (GeV);#eta_{CM}", etaCuts[iCut], title),
                    nDijetPtBins, dijetPtBins[0], dijetPtBins[1],
                    nDijetEtaBins, dijetEtaBins[0], dijetEtaBins[1]);
                fullArr[iCut]->Sumw2();
            };
            makeRecoJerExtraHistogram("JerDownExtra", "JER down with eta-dependent scaling",
                hs.hRecoDijetPtEtaCMArrJerDownExtra);
            makeRecoJerExtraHistogram("JerDefExtra", "JER default with eta-dependent scaling",
                hs.hRecoDijetPtEtaCMArrJerDefExtra);
            makeRecoJerExtraHistogram("JerUpExtra", "JER up with eta-dependent scaling",
                hs.hRecoDijetPtEtaCMArrJerUpExtra);
            makeRecoJerExtraHistogram("JerDefExtraUnfold", "JER default with eta-dependent scaling, unfolding",
                hs.hRecoDijetPtEtaCMArrJerDefExtraUnfold);

            hs.hRecoDijetPtEtaCMArrJerDefUnfold[iCut] = std::make_unique<TH2D>(Form("hRecoDijetPtEtaCMJerDefUnfold_%d", iCut), 
                                            Form("Reco dijet #eta_{CM} (CM frame, |#eta| < %.1f) vs p_{T}^{ave} (JER default, unfolding);p_{T}^{ave} (GeV);#eta_{CM}", etaCuts[iCut]), 
                                            nDijetPtBins, dijetPtBins[0], dijetPtBins[1],
                                            nDijetEtaBins, dijetEtaBins[0], dijetEtaBins[1]);
            hs.hRecoDijetPtEtaCMArrJerDefUnfold[iCut]->Sumw2();
            hs.hRecoDijetPtEtaCMJerDefUnfoldControlledSampleArr[iCut] = std::make_unique<TH2D>(
                                            Form("hRecoDijetPtEtaCMJerDefUnfoldControlledSample_%d", iCut),
                                            Form("Reco dijet #eta_{CM}, controlled sample (JER default, unfolding, |#eta| < %.1f);p_{T}^{ave} (GeV);#eta_{CM}", etaCuts[iCut]),
                                            nDijetPtBins, dijetPtBins[0], dijetPtBins[1],
                                            nDijetEtaBins, dijetEtaBins[0], dijetEtaBins[1]);
            hs.hRecoDijetPtEtaCMJerDefUnfoldControlledSampleArr[iCut]->Sumw2();
            hs.hRecoDijetPtEtaCMJerDefUnfoldStudiedSampleArr[iCut] = std::make_unique<TH2D>(
                                            Form("hRecoDijetPtEtaCMJerDefUnfoldStudiedSample_%d", iCut),
                                            Form("Reco dijet #eta_{CM}, studied sample (JER default, unfolding, |#eta| < %.1f);p_{T}^{ave} (GeV);#eta_{CM}", etaCuts[iCut]),
                                            nDijetPtBins, dijetPtBins[0], dijetPtBins[1],
                                            nDijetEtaBins, dijetEtaBins[0], dijetEtaBins[1]);
            hs.hRecoDijetPtEtaCMJerDefUnfoldStudiedSampleArr[iCut]->Sumw2();

        } // if (isMc)

        if (!isMc) {
            hs.hRecoDijetPtEtaCMArrJeuUp[iCut] = std::make_unique<TH2D>(Form("hRecoDijetPtEtaCMJeuUp_%d", iCut), 
                                            Form("Reco dijet #eta_{CM} (CM frame, |#eta| < %.1f) vs p_{T}^{ave} (JEU up);p_{T}^{ave} (GeV);#eta_{CM}", etaCuts[iCut]), 
                                            nDijetPtBins, dijetPtBins[0], dijetPtBins[1],
                                            nDijetEtaBins, dijetEtaBins[0], dijetEtaBins[1]);
            hs.hRecoDijetPtEtaCMArrJeuUp[iCut]->Sumw2();
            hs.hRecoDijetPtEtaCMArrJeuDown[iCut] = std::make_unique<TH2D>(Form("hRecoDijetPtEtaCMJeuDown_%d", iCut), 
                                            Form("Reco dijet #eta_{CM} (CM frame, |#eta| < %.1f) vs p_{T}^{ave} (JEU down);p_{T}^{ave} (GeV);#eta_{CM}", etaCuts[iCut]), 
                                            nDijetPtBins, dijetPtBins[0], dijetPtBins[1],
                                            nDijetEtaBins, dijetEtaBins[0], dijetEtaBins[1]);
            hs.hRecoDijetPtEtaCMArrJeuDown[iCut]->Sumw2();
        } // if (!isMc)
    } // for (int iCut{0}; iCut < nEtaCuts; ++iCut)


    std::cout << GREEN << "\t[DONE]" << RESET << std::endl;
} // for (int iCut{0}; iCut < nEtaCuts; ++iCut)

//________________
/// Set up the chains for the different trees
/// @param input: the input file or file list
/// @param hltTree: the HLT tree
/// @param eventTree: the event tree
/// @param skimTree: the skim tree
/// @param jetTree: the jet tree
void setupChains(const TString &input, TChain &hltTree, TChain &eventTree, TChain &skimTree, TChain &jetTree, bool isMc = false, bool isPp = false) {

    auto failInput = [](const std::string &message) {
        std::cerr << RED << "ERROR: " << message << RESET << std::endl;
        std::exit(EXIT_FAILURE);
    };

    bool rhoLayoutEstablished = false;
    std::string expectedRhoBranch;

    auto addInputFile = [&](const std::string &file) -> bool {
        std::unique_ptr<TFile> inputFile(TFile::Open(file.c_str()));
        if (!inputFile || inputFile->IsZombie() || inputFile->GetNkeys() == 0) {
            std::cerr << RED << "SKIPPING INPUT FILE: cannot open usable ROOT file: "
                      << file << RESET << std::endl;
            return false;
        }

        // Friends are read by entry number, not joined by run/lumi/evt. All
        // required trees must represent the same event ordering in each file.
        const std::array<const char *, 4> requiredTrees{
            "hltanalysis/HltTree",
            "hiEvtAnalyzer/HiTree",
            "skimanalysis/HltTree",
            "ak4PFJetAnalyzer/t"
        };
        for (const char *treeName : requiredTrees) {
            if (!inputFile->Get(treeName)) {
                std::cerr << RED << "SKIPPING INPUT FILE: missing required tree "
                          << treeName << ": " << file << RESET << std::endl;
                return false;
            }
        }
        const auto expectedEntries = inputFile->Get<TTree>(requiredTrees[0]);
        if (!expectedEntries) failInput("Expected TTree " + std::string(requiredTrees[0]) + " in " + file);
        for (const char *treeName : requiredTrees) {
            const auto *tree = inputFile->Get<TTree>(treeName);
            if (!tree) failInput("Expected TTree " + std::string(treeName) + " in " + file);
            if (tree->GetEntries() != expectedEntries->GetEntries()) {
                failInput("Tree entry-count mismatch in " + file + ": " + treeName +
                          " has " + std::to_string(tree->GetEntries()) + ", expected " +
                          std::to_string(expectedEntries->GetEntries()));
            }
        }
        auto *rhoEvents = inputFile->Get<TTree>("hiEvtAnalyzer/HiTree");
        if (!rhoEvents) failInput("Missing event TTree in " + file);
        const std::string rhoBranch = rhoEvents->GetBranch("rho") ? "rho"
            : (rhoEvents->GetBranch("fixedGridRhoFastjetAll") ? "fixedGridRhoFastjetAll" : "");
        if (!rhoBranch.empty()) {
            const auto *leaf = rhoEvents->GetLeaf(rhoBranch.c_str());
            if (!leaf || std::string(leaf->GetTypeName()) != "Float_t" ||
                leaf->GetLeafCount() || leaf->GetLenStatic() != 1 ||
                std::strchr(leaf->GetTitle(), '[')) {
                failInput("Expected scalar Float_t hiEvtAnalyzer/HiTree/" + rhoBranch + " in " + file);
            }
        }
        if (rhoLayoutEstablished && rhoBranch != expectedRhoBranch) {
            failInput("Inconsistent rho layout in " + file + ": expected " +
                      (expectedRhoBranch.empty() ? "no rho branch" : expectedRhoBranch) +
                      ", found " + (rhoBranch.empty() ? "no rho branch" : rhoBranch));
        }
        expectedRhoBranch = rhoBranch;
        rhoLayoutEstablished = true;
        if (isMc) {
            auto *events = inputFile->Get<TTree>("hiEvtAnalyzer/HiTree");
            if (!events) failInput("Missing event TTree in " + file);
            const std::vector<const char *> requiredBranches = isPp
                ? std::vector<const char *>{"pthat", "weight"}
                : std::vector<const char *>{"pthat"};
            for (const char *name : requiredBranches) {
                const auto *leaf = events->GetLeaf(name);
                if (!leaf || std::string(leaf->GetTypeName()) != "Float_t" ||
                    leaf->GetLeafCount() != nullptr || leaf->GetLenStatic() != 1) {
                    failInput("Expected scalar Float_t hiEvtAnalyzer/HiTree/" +
                              std::string(name) + " in " + file);
                }
            }
        }
        inputFile->Close();

        if (hltTree.Add(file.c_str()) == 0 ||
            eventTree.Add(file.c_str()) == 0 ||
            skimTree.Add(file.c_str()) == 0 ||
            jetTree.Add(file.c_str()) == 0) {
            failInput("Failed to add input ROOT file to every chain: " + file);
        }
        std::cout << Form("Adding file to chain: %s\n", file.c_str());
        return true;
    };

    if ( input.Length() <= 0 ) {
        failInput("No input ROOT file or file list was provided");
    }

    Int_t nFiles = 0;
    Int_t nFilesSkipped = 0;
    if ( input.EndsWith(".root") ) {
        if (addInputFile(input.Data())) {
            nFiles = 1;
        }
        else {
            nFilesSkipped = 1;
        }
    }
    else {
        std::ifstream inputStream(input.Data());
        if (!inputStream) {
            failInput("Cannot open input file list: " + std::string(input.Data()));
        }

        std::string line;
        while (std::getline(inputStream, line)) {
            std::istringstream fields(line);
            std::string file;
            fields >> file;
            if (file.empty() || file[0] == '#') continue;
            if (file.find(".root") == std::string::npos ||
                file.find("Forest") == std::string::npos) {
                failInput("Invalid HiForest entry in input list: " + line);
            }
            if (addInputFile(file)) {
                ++nFiles;
            }
            else {
                ++nFilesSkipped;
            }
        }
    }

    std::cout << Form("Input file summary: accepted=%d skipped=%d\n",
                      nFiles, nFilesSkipped);
    if (nFiles == 0) {
        failInput("No usable input ROOT files remain");
    }

    const Long64_t hltEntries = hltTree.GetEntries();
    if (hltEntries <= 0 || eventTree.GetEntries() != hltEntries ||
        skimTree.GetEntries() != hltEntries || jetTree.GetEntries() != hltEntries) {
        failInput("Input chains are empty or have inconsistent entry counts");
    }

    // Connect chains between each other
    hltTree.AddFriend(&eventTree);
    hltTree.AddFriend(&skimTree);
    hltTree.AddFriend(&jetTree);
}

//________________
/// Set up the branches for the main tree
/// @param mainTree: the main tree
/// @param isMc: true if the data is from Monte Carlo, false otherwise
void setupBranches(TChain &mainTree, TChain &eventTree, const bool &isMc, bool isPp) {

    std::cout << "Setting up branches...";

    //
    // Disable all branches first
    //
    mainTree.SetBranchStatus("*", 0);

    //
    // Enable only the branches needed for this analysis
    //

    // Event level branches
    mainTree.SetBranchStatus("vz", 1);
    mainTree.SetBranchStatus("run", 1);
    mainTree.SetBranchStatus("lumi", 1);
    mainTree.SetBranchStatus("evt", 1);
    if (eventTree.GetBranch("rho")) mainTree.SetBranchStatus("rho", 1);
    else if (eventTree.GetBranch("fixedGridRhoFastjetAll"))
        mainTree.SetBranchStatus("fixedGridRhoFastjetAll", 1);
    if (isMc) {
        // Register statuses on the master chain so LoadTree preserves them on friends.
        mainTree.SetBranchStatus("pthat", 1);
        if (isPp) mainTree.SetBranchStatus("weight", 1);
    }

    if (!isPp) {
        // Enable skim/event filter branches
        mainTree.SetBranchStatus("pBeamScrapingFilter", 1);
        mainTree.SetBranchStatus("pPAprimaryVertexFilter", 1);
        mainTree.SetBranchStatus("HBHENoiseFilterResultRun2Loose", 1);
        mainTree.SetBranchStatus("phfCoincFilter", 1);
        mainTree.SetBranchStatus("pVertexFilterCutdz1p0", 1);
        mainTree.SetBranchStatus("pVertexFilterCutGplus", 1);
        mainTree.SetBranchStatus("pVertexFilterCutVtx1", 1);
    }

    if (!isMc) {
        // Trigger branches
        mainTree.SetBranchStatus("HLT_PAAK4PFJet60_Eta5p1_v4", 1);
        mainTree.SetBranchStatus("HLT_PAAK4PFJet80_Eta5p1_v3", 1);
        mainTree.SetBranchStatus("HLT_PAAK4PFJet100_Eta5p1_v3", 1);
    }

    // Jet level branches
    if (isMc) {
        mainTree.SetBranchStatus("ngen", 1);
        mainTree.SetBranchStatus("genpt", 1);
        mainTree.SetBranchStatus("geneta", 1);
        mainTree.SetBranchStatus("genphi", 1);
    }

    mainTree.SetBranchStatus("nref", 1);
    mainTree.SetBranchStatus("rawpt", 1);
    mainTree.SetBranchStatus("trackMax", 1);
    mainTree.SetBranchStatus("jteta", 1);
    mainTree.SetBranchStatus("jtphi", 1);
    mainTree.SetBranchStatus("jtPfNHF", 1);
    mainTree.SetBranchStatus("jtPfNEF", 1);
    mainTree.SetBranchStatus("jtPfCHF", 1);
    mainTree.SetBranchStatus("jtPfMUF", 1);
    mainTree.SetBranchStatus("jtPfCEF", 1);
    mainTree.SetBranchStatus("jtPfCHM", 1);
    mainTree.SetBranchStatus("jtPfCEM", 1);
    mainTree.SetBranchStatus("jtPfNHM", 1);
    mainTree.SetBranchStatus("jtPfNEM", 1);
    mainTree.SetBranchStatus("jtPfMUM", 1);

    if (isMc) {
        mainTree.SetBranchStatus("refpt", 1);
        mainTree.SetBranchStatus("refeta", 1);
        mainTree.SetBranchStatus("refphi", 1);
    }

    // Set branch addresses
    mainTree.SetBranchAddress("vz", &vz);
    if (isMc) {
        // Bind on the event tree explicitly: pp also has a pthat jet-tree branch.
        if (eventTree.SetBranchAddress("pthat", &ptHat) < 0 ||
            (isPp && eventTree.SetBranchAddress("weight", &inputEventWeight) < 0)) {
            throw std::runtime_error("Failed to bind MC event branches in hiEvtAnalyzer/HiTree");
        }
    }
    if (eventTree.SetBranchAddress("run", &run) < 0 ||
        eventTree.SetBranchAddress("lumi", &lumi) < 0 ||
        eventTree.SetBranchAddress("evt", &evt) < 0) {
        throw std::runtime_error("Missing run/lumi/evt in hiEvtAnalyzer/HiTree; deterministic JER smearing requires EventID");
    }
    const char *rhoBranch = nullptr;
    if (eventTree.GetBranch("rho")) rhoBranch = "rho";
    else if (eventTree.GetBranch("fixedGridRhoFastjetAll")) rhoBranch = "fixedGridRhoFastjetAll";
    if (rhoBranch) {
        if (eventTree.SetBranchAddress(rhoBranch, &eventRho) < 0) {
            throw std::runtime_error(std::string("Failed to bind hiEvtAnalyzer/HiTree/") + rhoBranch);
        }
    }
    else {
        eventRho = 0.f;
        std::cerr << "[WARNING] No event-rho branch found; deterministic JER hash uses rho=0." << std::endl;
    }

    if (!isPp) {
        mainTree.SetBranchAddress("pBeamScrapingFilter", &pBeamScrapingFilter);
        mainTree.SetBranchAddress("pPAprimaryVertexFilter", &pPAprimaryVertexFilter);
        mainTree.SetBranchAddress("HBHENoiseFilterResultRun2Loose", &HBHENoiseFilterResultRun2Loose);
        mainTree.SetBranchAddress("phfCoincFilter", &phfCoincFilter);
        mainTree.SetBranchAddress("pVertexFilterCutdz1p0", &pVertexFilterCutdz1p0);
        mainTree.SetBranchAddress("pVertexFilterCutGplus", &pVertexFilterCutGplus);
        mainTree.SetBranchAddress("pVertexFilterCutVtx1", &pVertexFilterCutVtx1);
    }

    if (!isMc) {
        mainTree.SetBranchAddress("HLT_PAAK4PFJet60_Eta5p1_v4", &HLT_PAAK4PFJet60_Eta5p1_v4);
        mainTree.SetBranchAddress("HLT_PAAK4PFJet80_Eta5p1_v3", &HLT_PAAK4PFJet80_Eta5p1_v3);
        mainTree.SetBranchAddress("HLT_PAAK4PFJet100_Eta5p1_v3", &HLT_PAAK4PFJet100_Eta5p1_v3);
    }

    if (isMc) {
        mainTree.SetBranchAddress("ngen",   &nGenJets);
        mainTree.SetBranchAddress("genpt",  &genJetPt);
        mainTree.SetBranchAddress("geneta", &genJetEta);
        mainTree.SetBranchAddress("genphi", &genJetPhi);
    }

    mainTree.SetBranchAddress("nref",     &nRecoJets);
    mainTree.SetBranchAddress("rawpt",    &recoJetPtRaw);
    mainTree.SetBranchAddress("trackMax", &recoJetTrackMaxPt);
    mainTree.SetBranchAddress("jteta",    &recoJetEta);
    mainTree.SetBranchAddress("jtphi",    &recoJetPhi);
    mainTree.SetBranchAddress("jtPfNHF",  &recoJetPfNHF);
    mainTree.SetBranchAddress("jtPfNEF",  &recoJetPfNEF);
    mainTree.SetBranchAddress("jtPfCHF",  &recoJetPfCHF);
    mainTree.SetBranchAddress("jtPfMUF",  &recoJetPfMUF);
    mainTree.SetBranchAddress("jtPfCEF",  &recoJetPfCEF);
    mainTree.SetBranchAddress("jtPfCHM",  &recoJetPfCHM);
    mainTree.SetBranchAddress("jtPfCEM",  &recoJetPfCEM);
    mainTree.SetBranchAddress("jtPfNHM",  &recoJetPfNHM);
    mainTree.SetBranchAddress("jtPfNEM",  &recoJetPfNEM);
    mainTree.SetBranchAddress("jtPfMUM",  &recoJetPfMUM);

    if (isMc) {
        mainTree.SetBranchAddress("refpt", &refJetPt);
        mainTree.SetBranchAddress("refeta", &refJetEta);
        mainTree.SetBranchAddress("refphi", &refJetPhi);
    }

    std::cout << GREEN << "\t[DONE]" << RESET << std::endl;
}

//________________
void setupInput(const TString &input, TChain &hltTree, TChain &eventTree, TChain &skimTree, TChain &jetTree, const bool &isMc, bool isPp = false) {
    setupChains(input, hltTree, eventTree, skimTree, jetTree, isMc, isPp);
    setupBranches(hltTree, eventTree, isMc, isPp);
}

//________________
/// Set the pT hat range for a given MC sample
/// @param ptHatSample: the pPb pT-hat sample; unused for pp
void setPtHatRange(const int &ptHatSample) {
    std::cout << "Setting pT hat range for sample " << ptHatSample;
    if (ptHatSample == 15)       { ptHatRange[0] = 15.; ptHatRange[1] = 30.; }
    else if (ptHatSample == 30)  { ptHatRange[0] = 30.; ptHatRange[1] = 50.; }
    else if (ptHatSample == 50)  { ptHatRange[0] = 50.; ptHatRange[1] = 80.; }
    else if (ptHatSample == 80)  { ptHatRange[0] = 80.; ptHatRange[1] = 120.; }
    else if (ptHatSample == 120) { ptHatRange[0] = 120.; ptHatRange[1] = 170.; }
    else if (ptHatSample == 170) { ptHatRange[0] = 170.; ptHatRange[1] = 220.; }
    else if (ptHatSample == 220) { ptHatRange[0] = 220.; ptHatRange[1] = 280.; }
    else if (ptHatSample == 280) { ptHatRange[0] = 280.; ptHatRange[1] = 370.; }
    else if (ptHatSample == 370) { ptHatRange[0] = 370.; ptHatRange[1] = 460.; }
    else if (ptHatSample == 460) { ptHatRange[0] = 460.; ptHatRange[1] = 540.; }
    else if (ptHatSample == 540) { ptHatRange[0] = 540.; ptHatRange[1] = 8160.; }
    std::cout << Form(": [%.1f, %.1f)", ptHatRange[0], ptHatRange[1]) << std::endl;
}

//________________
/// Check if event passes selection criteria
/// @param isPbGoing: true if Pb is going in the positive direction, false otherwise
/// @param isMc: true if the event is from Monte Carlo, false otherwise
/// @param triggerId: the trigger ID (0 - MB, 1 - Jet60, 2 - Jet80, 3 - Jet100)
/// @return true if the event is good, false otherwise
bool passesVertexFilter(const int &vertexFilterSelection) {
    if (vertexFilterSelection == 0) return pVertexFilterCutdz1p0 == 1;
    if (vertexFilterSelection == 1) return pVertexFilterCutGplus == 1;
    if (vertexFilterSelection == 2) return pVertexFilterCutVtx1 == 1;
    return false;
}

bool isGoodEvent(const bool &isPbGoing, const bool &isMc, const int &triggerId,
                 const int &vertexFilterSelection, bool isPp = false) {

    // MC bypasses HLT, but retains pPb skim cuts; pp uses only vz and HLT.
    // triggerId=0 means no explicit HLT requirement, not a checked MB trigger.
    // pPb sample cuts and weight lookup both use [low, high), assigning each
    // shared pT-hat boundary to the sample beginning at that value.
    bool goodTrigger{false};
    if (isMc) {
        if (!isPp && (ptHat < ptHatRange[0] || ptHat >= ptHatRange[1])) {
            return false;
        }
        goodTrigger = {true};
    }
    else {
        if (triggerId == 0) {
            goodTrigger = {true};
        }
        else if ( triggerId == 1 && HLT_PAAK4PFJet60_Eta5p1_v4 == 1 ) {
            goodTrigger = {true};
        }
        else if ( triggerId == 2 && HLT_PAAK4PFJet80_Eta5p1_v3 == 1 ) {
            goodTrigger = {true};
        }
        else if ( triggerId == 3 && HLT_PAAK4PFJet100_Eta5p1_v3 == 1 ) {
            goodTrigger = {true};
        }
    }

    if (isPp) return std::abs(vz) <= 15. && goodTrigger;

    return ( ( std::abs(vz) <= 15. ) && 
             ( pBeamScrapingFilter == 1 ) && 
             ( pPAprimaryVertexFilter == 1 ) && 
             ( HBHENoiseFilterResultRun2Loose == 1 ) && 
             ( phfCoincFilter == 1 ) && 
             passesVertexFilter(vertexFilterSelection) &&
             goodTrigger );
}

//________________
void loadGenJets(std::vector<GenJet> &genJets) {
    // Clear the vector before filling it
    genJets.clear();

    for (int iGenJet{0}; iGenJet < nGenJets; ++iGenJet) {
        GenJet genJet{genJetPt[iGenJet], genJetEta[iGenJet], genJetPhi[iGenJet], -1.f};
        genJets.push_back(genJet);
    }

    // Sort the genJets vector in descending order of pT
    std::sort(genJets.begin(), genJets.end(), [](const GenJet &a, const GenJet &b) { return a.pt > b.pt; });
}

//________________
void loadRecoJets(std::vector<RecoJet> &recoJets, JetCorrector &jec, const bool &isMc) {
    // Clear the vector before filling it
    recoJets.clear();
    float recoJetPtCorr{0.};

    // Loop over reco jets and add them to the vector, applying necessary corrections and selections
    for (int iRecoJet{0}; iRecoJet < nRecoJets; ++iRecoJet) {

        // Recompute corrected pT from rawpt using the configured text files;
        // the forest's corrected jtpt is not the momentum used here. Eta/phi
        // remain detector coordinates for calibration lookup and jet ID.
        // Retrieve the raw pT and apply JEC to get the corrected pT
        jec.SetJetPT( recoJetPtRaw[iRecoJet] );
        jec.SetJetEta( recoJetEta[iRecoJet] );
        jec.SetJetPhi( recoJetPhi[iRecoJet] );
        recoJetPtCorr = jec.GetCorrectedPT();

        // Here we may precut reconstructed jets
        // if ( jec.GetCorrectedPT() < 10. ) { continue; } // Precut at 10 GeV to save computational time

        // Create reco jet object and add it to the vector
        const float refPt = isMc ? refJetPt[iRecoJet] : -1.f;
        const float refEta = isMc ? refJetEta[iRecoJet] : 0.f;
        const float refPhi = isMc ? refJetPhi[iRecoJet] : 0.f;
        RecoJet recoJet{recoJetPtRaw[iRecoJet], recoJetPtCorr, 
                        recoJetEta[iRecoJet], recoJetPhi[iRecoJet],
                        recoJetPfNHF[iRecoJet], recoJetPfNEF[iRecoJet], recoJetPfCHF[iRecoJet], 
                        recoJetPfMUF[iRecoJet], recoJetPfCEF[iRecoJet], recoJetPfCHM[iRecoJet], 
                        recoJetPfCEM[iRecoJet], recoJetPfNHM[iRecoJet], recoJetPfNEM[iRecoJet], 
                        recoJetPfMUM[iRecoJet], recoJetTrackMaxPt[iRecoJet], 
                        refPt, refEta, refPhi,
                        -1., -1.,                  // JeuUp, JeuDown
                        -1.,                       // refPtSmeared
                        };

        recoJets.push_back(recoJet);
    } // for (int iRecoJet{0}; iRecoJet < nRecoJets; ++iRecoJet)

    // Sort the recoJets vector in descending order of pT
    std::sort(recoJets.begin(), recoJets.end(), [](const RecoJet &a, const RecoJet &b) { return a.recoPt > b.recoPt; });
}

//________________
void fillOverweightHistograms(std::vector<GenJet> &genJets, std::vector<RecoJet> &recoJets, const double &weight, 
                              Histograms &hs, const bool &isPythia, bool &isGenOverweight, bool &isRecoOverweight) {
    
    // Tail veto acts on the whole event before configured reco jet ID and
    // before gen/reco fiducial dijet cuts. It is an MC sample-cleaning model,
    // not a detector efficiency; all downstream physics histograms inherit it.
    isGenOverweight = {false};
    isRecoOverweight = {false};

    double c0{0.}, c1{0.}, c2{0.}, c3{0.}, c4{0.};
    double d0{0.}, d1{0.}, d2{0.}, d3{0.}, d4{0.};

    float genDijetPtAve{0.};
    if ( genJets.size() >= 2) {
        genDijetPtAve = 0.5 * (genJets[0].pt + genJets[1].pt);
        hs.hGenDijetPtAveOverPtHatVsPtHat->Fill(ptHat, genDijetPtAve / ptHat, weight);
        hs.hGenLeadJetPtOverPtHatVsPtHat->Fill(ptHat, genJets[0].pt / ptHat, weight);
        if (isPythia) { // >0.5% overweight
            c0 = 1.1397348; c1 = 0.12215761; c2 = 0.0025413349; c3 = 0.1221576; c4 = 0.0025413349;
        }
        else { // >0.5% overweight
            c0 = 1.1333168; c1 = 0.12438097; c2 = 0.0023870616; c3 = 0.12438097; c4 = 0.0023870616;
        }
        
        if (genDijetPtAve / ptHat > (c0 + c1 * std::exp(-c2 * ptHat) + c3 * std::exp(-c4 * ptHat))) {
            isGenOverweight = {true};
        }
    }

    float recoDijetPtAve{0.};
    if ( recoJets.size() >= 1 ) {

        if (isPythia) { // >0.5% overweight
            c0 = 1.1486378; c1 = 0.11949062; c2 = 0.0025387593; c3 = 0.11949062; c4 = 0.0025387593;
            d0 = 1.2134125; d1 = 0.54101789; d2 = 0.0013676456; d3 = 0.32960156; d4 = 0.02549354;
        }
        else { // >0.5% overweight
            c0 = 1.135187; c1 = 1.7571184; c2 = 0.093903768; c3 = 0.25480253; c4 = 0.0022177174;
            d0 = 1.296563; d1 = 0.51835045; d2 = 0.0020646687; d3 = 0.99496387; d4 = 0.05675552;
        }

        hs.hRecoLeadJetPtOverPtHatVsPtHat->Fill(ptHat, recoJets[0].recoPt / ptHat, weight);
        if (recoJets[0].recoPt / ptHat > (d0 + d1 * std::exp(-d2 * ptHat) + d3 * std::exp(-d4 * ptHat))) {
            isRecoOverweight = {true};
        }

        if (recoJets.size() >= 2) {
            recoDijetPtAve = 0.5 * (recoJets[0].recoPt + recoJets[1].recoPt);
            hs.hRecoDijetPtAveOverPtHatVsPtHat->Fill(ptHat, recoDijetPtAve / ptHat, weight);
            if (recoDijetPtAve / ptHat > (c0 + c1 * std::exp(-c2 * ptHat) + c3 * std::exp(-c4 * ptHat))) {
                isRecoOverweight = {true};
            }
        }
    }

    if (!isGenOverweight && !isRecoOverweight) {
        if (genJets.size() >= 2) {
            hs.hGenDijetPtAveOverPtHatVsPtHatPass->Fill(ptHat, genDijetPtAve / ptHat, weight);
            hs.hGenLeadJetPtOverPtHatVsPtHatPass->Fill(ptHat, genJets[0].pt / ptHat, weight);
        }
        if (!recoJets.empty()) {
            hs.hRecoLeadJetPtOverPtHatVsPtHatPass->Fill(ptHat, recoJets[0].recoPt / ptHat, weight);
            if (recoJets.size() >= 2) {
                hs.hRecoDijetPtAveOverPtHatVsPtHatPass->Fill(ptHat, recoDijetPtAve / ptHat, weight);
            }
            
        }   
    }
}

//________________
void calculateScaleSmearing(float &ptDef, const float &eta) {
    float scaleFactor = 1.f;
    // if ( 30.f < ptDef && ptDef < 50.f ) {
    //     // Find bin for the given eta
    //     // scaleFactor = jesValues_pt_30_50(iBin)
    // }
    // else if ( 50.f <= ptDef && ptDef < 80.f ) {
    //     // scaleFactor = 1.01f; // 1% up
    // }
    // else if ( 80.f <= ptDef && ptDef < 120.f ) {
    //     // scaleFactor = 1.005f; // 0.5% up
    // }
    ptDef *= scaleFactor;
}

//________________
void processGenJets(const bool isPp, const bool &isPbGoing, const bool &isMc, const double &weight,
                    std::vector<GenJet> &genJets, Histograms &hs, const double &ptHat,
                    const JERSmearingHelper *jerHelper = nullptr) {

    float genJetEtaLabFlipped{0.};
    float genJetEtaCM{0.};
    float pt{0.};
    
    // Loop over gen jets and fill histograms
    for (const auto &genJet : genJets) {
        pt = genJet.pt;
        genJetEtaLabFlipped = etaLab(genJet.eta, isPbGoing, isMc, isPp);
        genJetEtaCM = etaCM(genJet.eta, analysis_contract::kNominalEtaShift, isPbGoing, isMc, isPp);

        hs.hGenInclusiveJetPtEtaLabUnflippedUnweighted->Fill(pt, genJet.eta, 1.);
        hs.hGenInclusiveJetPtEtaLabUnflipped->Fill(pt, genJet.eta, weight);
        hs.hGenInclusiveJetPtEtaLab->Fill(pt, genJetEtaLabFlipped, weight);
        hs.hGenInclusiveJetPtEtaCM->Fill(pt, genJetEtaCM, weight);

        for (int iShift{0}; iShift < nEtaShifts; ++iShift) {
            genJetEtaCM = etaCM(genJet.eta, etaShift[iShift], isPbGoing, isMc, isPp);
            hs.hGenInclusiveJetEtaCMShiftedUnweighted[iShift]->Fill( genJetEtaCM, 1.); // Unweighted
            hs.hGenInclusiveJetEtaCMShifted[iShift]->Fill(genJetEtaCM, weight);
        } // for (int iShift{0}; iShift < nEtaShifts; ++iShift)

        hs.hGenInclusiveJetPtEtaStdBins->Fill(pt, genJet.eta, weight);
        hs.hGenInclusiveJetPtPtHat->Fill(pt, ptHat, weight);
    } // for (const auto &genJet : genJets)

    // Gen jets smeared with the MC JES and eta-dependent JER (factorised per-sample
    // parametrisation). Every gen jet, kSmearedJesReplicas replicas at weight/replicas.
    // Random stream: hash round 4e6 + replica*nJets + jet index (distinct from other streams).
    if (jerHelper && jerHelper->parametrisation() && hs.hGenInclusiveJetSmearedJesPtEtaLab) {
        constexpr int kSmearedJesReplicas = 10;
        constexpr int kSmearedJesRoundOffset = 4000000;
        const double replicaWeight = weight / kSmearedJesReplicas;
        const int nJets = static_cast<int>(genJets.size());
        for (int iRep = 0; iRep < kSmearedJesReplicas; ++iRep) {
            for (int iJet = 0; iJet < nJets; ++iJet) {
                const auto &genJet = genJets[iJet];
                const double normal = jerHelper->normalDeviate(genJet.pt, genJet.eta, eventRho, run, lumi, evt,
                                                               kSmearedJesRoundOffset + iRep * nJets + iJet);
                const float smearedPt = jerHelper->smearTruthMomentumWithJes(genJet.pt, genJet.eta, normal);
                hs.hGenInclusiveJetJESSmearedJesPtEta->Fill(smearedPt / genJet.pt, genJet.pt, genJet.eta, replicaWeight);
                hs.hGenInclusiveJetSmearedJesPtEtaLabUnflipped->Fill(smearedPt, genJet.eta, replicaWeight);
                hs.hGenInclusiveJetSmearedJesPtEtaLab->Fill(smearedPt, etaLab(genJet.eta, isPbGoing, isMc, isPp), replicaWeight);
                hs.hGenInclusiveJetSmearedJesPtEtaCM->Fill(smearedPt,
                    etaCM(genJet.eta, analysis_contract::kNominalEtaShift, isPbGoing, isMc, isPp), replicaWeight);
            }
        }
    }

    // Let's do a little cleanup of the genJets vector
    // for (auto it = genJets.begin(); it != genJets.end(); ) {
    //     if ( it->pt < 20.f || std::abs(it->eta) > 3.0 ) {
    //         it = genJets.erase(it);  // returns iterator to next element
    //     } 
    //     else {
    //         ++it;
    //     }
    // } // for (auto it = genJets.begin(); it != genJets.end(); ) {
}

//________________
void processGenDijets(const bool isPp, const bool &isPbGoing, const bool &isMc, const double &weight,
                      std::vector<GenJet> &genJets, Histograms &hs,
                      JERSmearingHelper *fJERSmearingHelper) {

    // Must be at least 2 jets to form a dijet system
    if (genJets.size() < 2) return;

    // Perform initial sorting of gen jets by pT in descending order
    std::sort(genJets.begin(), genJets.end(), [](const GenJet &a, const GenJet &b) { return a.pt > b.pt; });

    const auto &leadingJet = genJets[0];
    const auto &subleadingJet = genJets[1];
    if (leadingJet.pt >= 50.f && subleadingJet.pt >= 40.) {
        float dphi = deltaPhi(leadingJet.phi, subleadingJet.phi);
        if (std::abs(dphi) >= TMath::TwoPi() / 3.) {
            float dijetPtAve = 0.5f * (leadingJet.pt + subleadingJet.pt);
            float leadEtaLabUnflipped = leadingJet.eta;
            float leadEtaLabFlipped = etaLab(leadingJet.eta, isPbGoing, isMc, isPp);
            float leadEtaCM = etaCM(leadingJet.eta, analysis_contract::kNominalEtaShift, isPbGoing, isMc, isPp);
            float subleadEtaLabUnflipped = subleadingJet.eta;
            float subleadEtaLabFlipped = etaLab(subleadingJet.eta, isPbGoing, isMc, isPp);
            float subleadEtaCM = etaCM(subleadingJet.eta, analysis_contract::kNominalEtaShift, isPbGoing, isMc, isPp);

            if (std::abs(leadEtaCM) <= 1.9 && std::abs(subleadEtaCM) <= 1.9) {
                float dijetEtaLabUnflipped = 0.5f * (leadEtaLabUnflipped + subleadEtaLabUnflipped);
                float dijetEtaLabFlipped = 0.5f * (leadEtaLabFlipped + subleadEtaLabFlipped);
                float dijetEtaCM = 0.5f * (leadEtaCM + subleadEtaCM);

                hs.hGenDijetPtEtaLabUnflipped->Fill(dijetPtAve, dijetEtaLabUnflipped, weight);
                hs.hGenDijetPtEtaLab->Fill(dijetPtAve, dijetEtaLabFlipped, weight);
                hs.hGenDijetPtEtaCM->Fill(dijetPtAve, dijetEtaCM, weight);
            } // if (std::abs(leadEtaCM) <= 1.9 && std::abs(subleadEtaCM) <= 1.9)

            // Verify forward/backward dijet etaCM bias due to the eta shift
            for (int iShift = 0; iShift < nEtaShifts; ++iShift) {
                float leadingEtaCMShifted = etaCM(leadingJet.eta, etaShift[iShift], isPbGoing, isMc, isPp);
                float subleadingEtaCMShifted = etaCM(subleadingJet.eta, etaShift[iShift], isPbGoing, isMc, isPp);
                float dijetEtaCMShifted = 0.5 * (leadingEtaCMShifted + subleadingEtaCMShifted);
                
                if (std::abs(leadingEtaCMShifted) > 1.9 || std::abs(subleadingEtaCMShifted) > 1.9) continue;

                // if (dijetPtAve < 60. || dijetPtAve > 80.) continue;
                hs.hGenDijetEtaCMShiftedUnweighted[iShift]->Fill(dijetEtaCMShifted);
                hs.hGenDijetEtaCMShifted[iShift]->Fill(dijetEtaCMShifted, weight);
            } // for (int iShift = 0; iShift < nEtaShifts; ++iShift)
        } // if (std::abs(dphi) >= TMath::TwoPi() / 3.)
    } // if (leadingJet.pt >= 50.f && subleadingJet.pt >= 40.)

    // Re-select the leading pair for each pT accessor so nominal and smeared
    // generator distributions use the same thresholds and angular selection.
    std::vector<GenJet> genJetSortFallback;
    genJetSortFallback.reserve(genJets.size());
    auto fillGenDijetSystematic = [&](auto getPt,
                                      std::unique_ptr<TH2D> *genFullArr) {
        const auto [leadingJetPtr, subleadingJetPtr] = selectLeadingTwo(genJets, getPt, genJetSortFallback);
        const auto &leadingJetSyst = *leadingJetPtr;
        const auto &subleadingJetSyst = *subleadingJetPtr;
        if (getPt(leadingJetSyst) < 50.f || getPt(subleadingJetSyst) < 40.f) return;
        float systDphi = deltaPhi(leadingJetSyst.phi, subleadingJetSyst.phi);
        if (std::abs(systDphi) < TMath::TwoPi() / 3.) return;

        float systDijetPtAve = 0.5f * (getPt(leadingJetSyst) + getPt(subleadingJetSyst));
        float leadEtaCM = etaCM(leadingJetSyst.eta, analysis_contract::kNominalEtaShift, isPbGoing, isMc, isPp);
        float subleadEtaCM = etaCM(subleadingJetSyst.eta, analysis_contract::kNominalEtaShift, isPbGoing, isMc, isPp);
        float systDijetEtaCM = 0.5f * (leadEtaCM + subleadEtaCM);

#ifdef DO_MIXED_PRIOR
        auto gaussianRatio = [](double eta, double targetMean, double targetSigma) {
            const double nominalPull = (eta - nominalPriorMean) / nominalPriorSigma;
            const double targetPull = (eta - targetMean) / targetSigma;
            return (nominalPriorSigma / targetSigma) *
                   std::exp(0.5 * (nominalPull * nominalPull - targetPull * targetPull));
        };
        const double mixedPriorWeight = 0.5 * gaussianRatio(
                                                systDijetEtaCM, leftPriorMean, leftPriorSigma) +
                                        0.5 * gaussianRatio(
                                                systDijetEtaCM, rightPriorMean, rightPriorSigma);
#endif

        // Loop over eta cuts and fill the corresponding histograms
        for (int iCut{0}; iCut < nEtaCuts; ++iCut) {

            if (std::abs(leadEtaCM) > etaCuts[iCut] || std::abs(subleadEtaCM) > etaCuts[iCut]) continue;

            genFullArr[iCut]->Fill(systDijetPtAve, systDijetEtaCM, weight);
            if (genFullArr == hs.hGenDijetPtEtaCMArr) {
                // LO massless two-jet estimators, not generator-record Bjorken
                // x: higher-order radiation, jet masses and eta vs y enter as
                // approximations. For pp, the historical xPb name means the
                // negative-z proton estimator; there is no Pb beam.
                // Both supported collision systems use sqrt(sNN) = 8.16 TeV.
                const double xp = (leadingJetSyst.pt * std::exp(leadEtaCM) +
                                   subleadingJetSyst.pt * std::exp(subleadEtaCM)) / 8160.;
                const double xPb = (leadingJetSyst.pt * std::exp(-leadEtaCM) +
                                    subleadingJetSyst.pt * std::exp(-subleadEtaCM)) / 8160.;
                const double valuesPb[3] = {systDijetPtAve, systDijetEtaCM, xPb};
                const double valuesP[3] = {systDijetPtAve, systDijetEtaCM, xp};
                const double valuesRatio[3] = {systDijetPtAve, systDijetEtaCM, xPb / xp};
                hs.hGenDijetPtEtaCMXPbArr[iCut]->Fill(valuesPb, weight);
                hs.hGenDijetPtEtaCMXpArr[iCut]->Fill(valuesP, weight);
                hs.hGenDijetPtEtaCMXPbOverXpArr[iCut]->Fill(valuesRatio, weight);
                auto *sampleArr = isFillControlledSample
                    ? hs.hGenDijetPtEtaCMControlledSampleArr
                    : hs.hGenDijetPtEtaCMStudiedSampleArr;
                sampleArr[iCut]->Fill(systDijetPtAve, systDijetEtaCM, weight);
#ifdef DO_MIXED_PRIOR
                hs.hGenDijetPtEtaCMMixedPriorArr[iCut]->Fill(
                    systDijetPtAve, systDijetEtaCM, weight * mixedPriorWeight);
#endif
            }
        } // for (int iCut{0}; iCut < nEtaCuts; ++iCut)
    };

    // Fill dijet histograms for systematic variations in lab frame (etaLab)
    auto fillGenDijetLabSystematic = [&](auto getPt,
                                         std::unique_ptr<TH2D> *genFullArr) {
        const auto [leadingJetPtr, subleadingJetPtr] = selectLeadingTwo(genJets, getPt, genJetSortFallback);
        const auto &leadingJetSyst = *leadingJetPtr;
        const auto &subleadingJetSyst = *subleadingJetPtr;
        // pT cuts for systematic variations (can be adjusted as needed)
        if (getPt(leadingJetSyst) < 50.f || getPt(subleadingJetSyst) < 40.f) return;
        float systDphi = deltaPhi(leadingJetSyst.phi, subleadingJetSyst.phi);
        if (std::abs(systDphi) < TMath::TwoPi() / 3.) return;

        float systDijetPtAve = 0.5f * (getPt(leadingJetSyst) + getPt(subleadingJetSyst));
        float leadEtaLab = etaLab(leadingJetSyst.eta, isPbGoing, isMc, isPp);
        float subleadEtaLab = etaLab(subleadingJetSyst.eta, isPbGoing, isMc, isPp);
        float systDijetEtaLab = 0.5f * (leadEtaLab + subleadEtaLab);

        // Loop over eta cuts and fill the corresponding histograms
        for (int iCut{0}; iCut < nEtaCuts; ++iCut) {
            if (std::abs(leadEtaLab) > etaCuts[iCut] || std::abs(subleadEtaLab) > etaCuts[iCut]) continue;
            genFullArr[iCut]->Fill(systDijetPtAve, systDijetEtaLab, weight);
        } // for (int iCut{0}; iCut < nEtaCuts; ++iCut)
    };
    
    //
    // Gen level dijet histograms (no smearing, no extra scale factors)
    //
    fillGenDijetSystematic(
        [](const GenJet &jet) { return jet.pt; },
        hs.hGenDijetPtEtaCMArr
    );

    fillGenDijetLabSystematic(
        [](const GenJet &jet) { return jet.pt; },
        hs.hGenDijetPtEtaLabArr
    );

    //
    // Smear gen jets and fill smeared-gen histograms for several extraScale factors.
    //

    // Number of smearing iterations (runs) per scale.
    // Diagnostic replicas carry the full event weight (no 1/nSmearRuns).
    // Dijet spectra receive 20 fills/event, inclusive diagnostics only 10.
    // Compare normalized shapes or account explicitly for these multiplicities;
    // Sumw2 alone does not encode correlations between same-event replicas.
    int nSmearRuns = 20; // adjust as needed

    // Scale index map: 0: 1.0f (Default), 1: 2.0f (Double), 2: 0.9f (Ninety), 3: 1.0f (Extra/eta-dependent)
    const std::array<float, 4> extraScales = {1.0f, 2.0f, 0.9f, 1.0f};

    // The draw is independent of scale. Preserve the existing sorted-jet
    // identity and replica seed, and reuse its double value in all four families.
    std::vector<double> normalCache(static_cast<size_t>(nSmearRuns) * genJets.size());
    for (int iRun = 0; iRun < nSmearRuns; ++iRun) {
        for (size_t iJet = 0; iJet < genJets.size(); ++iJet) {
            const auto &jet = genJets[iJet];
            normalCache[static_cast<size_t>(iRun) * genJets.size() + iJet] =
                fJERSmearingHelper->normalDeviate(
                    jet.pt, jet.eta, eventRho, run, lumi, evt,
                    iRun * static_cast<int>(genJets.size()) + static_cast<int>(iJet));
        }
    }

    for (int iScale = 0; iScale < static_cast<int>(extraScales.size()); ++iScale) {
        float extraScale = extraScales[iScale];
        // Choose the target histogram arrays based on the scale index
        std::unique_ptr<TH2D> *fullArr{nullptr};
        float genJetEtaLabFlipped = {-999.f};

        if (iScale == 0) {  // x1.0f (Default)
            fullArr = hs.hGenDijetDefPtEtaCMArr;
        }
        else if (iScale == 1) {  // x2.0f (Double)
            fullArr = hs.hGenDijetDefDoublePtEtaCMArr;
        }
        else if (iScale == 2) {  // x0.9f (Ninety)
            fullArr = hs.hGenDijetDefNinetyPtEtaCMArr;
        }
        else if (iScale == 3) {  // x1.0f (Extra/eta-dependent)
            fullArr = hs.hGenDijetDefExtraPtEtaCMArr;
        }

        // If any of the target histogram arrays weren't created, skip this scale
        if (!fullArr) continue;

        for (int iRun = 0; iRun < nSmearRuns; ++iRun) {
            // Apply smearing to each gen jet and store in smearedPt
            for (size_t iJet = 0; iJet < genJets.size(); ++iJet) {
                auto &jet = genJets[iJet];
                jet.smearedPt = jet.pt;
                genJetEtaLabFlipped = etaLab(jet.eta, isPbGoing, isMc, isPp);

                // std::cout << "gen jet pt: " << jet.pt << ", eta: " << jet.eta << ", smeared pt: " << jet.smearedPt;

                const double normal = normalCache[static_cast<size_t>(iRun) * genJets.size() + iJet];
                jet.smearedPt = fJERSmearingHelper->smearTruthMomentum(
                    jet.pt, jet.eta, extraScale, iScale == 3, normal);

                // std::cout << ", smeared pt after smearing: " << jet.smearedPt << std::endl;

                // Fill histograms for the first 10 smearing runs to avoid overfilling
                if (iRun > 9) continue;

                if (iScale == 0 && hs.hGenInclusiveJetJESDefPtEta) {  // x1.0f (Default)
                    hs.hGenInclusiveJetJESDefPtEta->Fill(jet.smearedPt / jet.pt, jet.pt, jet.eta, weight);
                    hs.hGenInclusiveJetDefPtEtaFlipped->Fill(genJetEtaLabFlipped, jet.smearedPt, weight);
                }
                else if (iScale == 1 && hs.hGenInclusiveJetJESDefDoublePtEta) {  // x2.0f (Double)
                    hs.hGenInclusiveJetJESDefDoublePtEta->Fill(jet.smearedPt / jet.pt, jet.pt, jet.eta, weight);
                    hs.hGenInclusiveJetDefDoublePtEtaFlipped->Fill(genJetEtaLabFlipped, jet.smearedPt, weight);
                }
                else if (iScale == 2 && hs.hGenInclusiveJetJESDefNinetyPtEta) {  // x0.9f (Ninety)
                    hs.hGenInclusiveJetJESDefNinetyPtEta->Fill(jet.smearedPt / jet.pt, jet.pt, jet.eta, weight);
                    hs.hGenInclusiveJetDefNinetyPtEtaFlipped->Fill(genJetEtaLabFlipped, jet.smearedPt, weight);
                }
                else if (iScale == 3 && hs.hGenInclusiveJetJESDefExtraPtEta) {  // x1.0f (Extra/eta-dependent)
                    hs.hGenInclusiveJetJESDefExtraPtEta->Fill(jet.smearedPt / jet.pt, jet.pt, jet.eta, weight);
                    hs.hGenInclusiveJetDefExtraPtEtaFlipped->Fill(genJetEtaLabFlipped, jet.smearedPt, weight);
                }
            } // for (auto &jet : genJets)

            // Fill histograms using smeared pT accessor
            fillGenDijetSystematic(
                [](const GenJet &jet) { return jet.smearedPt; },
                fullArr
            );
        } // for runs
    } // for iScale
}

//________________
void prepareUnfolding(const bool isPp, const bool &isPbGoing, const bool &isMc, const double &weight,
                      std::vector<GenJet> &genJets, std::vector<RecoJet> &recoJets, 
                      std::unique_ptr<THnSparseF> *responseArr,
                      std::unique_ptr<TH2D> *missArr,
                      std::unique_ptr<TH2D> *fakeArr,
                      std::unique_ptr<TH1D> *classificationArr,
                      std::unique_ptr<THnSparseF> *controlledResponseArr = nullptr,
                      std::unique_ptr<TH2D> *controlledMissArr = nullptr,
                      std::unique_ptr<TH2D> *controlledFakeArr = nullptr,
                      std::unique_ptr<THnSparseF> *studiedResponseArr = nullptr,
                      std::unique_ptr<TH2D> *studiedMissArr = nullptr,
                      std::unique_ptr<TH2D> *studiedFakeArr = nullptr,
                      int jerVariation = -1,
                      UnfoldingPairHistograms *pairHistograms = nullptr,
                      UnfoldingPairHistograms *controlledPairHistograms = nullptr,
                      UnfoldingPairHistograms *studiedPairHistograms = nullptr,
                      ExtendedUnfoldingHistograms *extendedHistograms = nullptr,
                      ExtendedUnfoldingHistograms *controlledExtendedHistograms = nullptr,
                      ExtendedUnfoldingHistograms *studiedExtendedHistograms = nullptr,
                      RegionUnfoldingHistograms *regionHistograms = nullptr,
                      RegionUnfoldingHistograms *controlledRegionHistograms = nullptr,
                      RegionUnfoldingHistograms *studiedRegionHistograms = nullptr) {

    if (!isMc) return; // Only prepare unfolding for MC
    
    // Lambda function to compute the squared delta R between two jets
    auto deltaR2 = [&](float eta1, float phi1, float eta2, float phi2) {
        float dEta = eta1 - eta2;
        float dPhi = deltaPhi(phi1, phi2);
        return dEta * dEta + dPhi * dPhi;
    };

    // Lambda function to check if a pair of jets passes the dijet selection criteria
    auto goodPair = [](float leadPt, float subleadPt, float leadEtaCM, float subleadEtaCM, float dphi, float etaCut) {
        return analysis_contract::passesDijetSelection(
            leadPt, subleadPt, leadEtaCM, subleadEtaCM, dphi, etaCut);
    };

    // Sort gen jets by pT in descending order to identify leading and subleading jets
    std::sort(genJets.begin(), genJets.end(), [&](const GenJet &a, const GenJet &b) {
            return a.pt > b.pt;
    });

    // Cached momenta and stable draw identities travel with jets through sorting.
    // The default accessor preserves direct helper calls with refPtSmeared.
    auto measuredPt = [jerVariation](const RecoJet &jet) {
        return jerVariation < 0 ? jet.refPtSmeared : jet.jerMomenta[jerVariation];
    };
    // Sort reco jets by the caller-prepared smeared pT so the selected measured
    // dijet matches the response, miss, fake, and classification outputs for
    // the requested JER variation.
    std::sort(recoJets.begin(), recoJets.end(), [&](const RecoJet &a, const RecoJet &b) {
        return measuredPt(a) > measuredPt(b);
    });

    //
    // Process gen-level (truth) leading and subleading jets and dijet properties
    //

    GenJet genLeadingJet{};
    GenJet genSubleadingJet{};

    float genLeadingJetPt = {-99.f};
    float genLeadingJetEtaCM = {-99.f};
    float genLeadingJetPhi = {0.f};

    float genSubleadingJetPt = {-99.f};
    float genSubleadingJetEtaCM = {-99.f};
    float genSubleadingJetPhi = {0.f};

    float genDijetPtAve = {-99.f};
    float genDijetEtaCM = {-99.f};
    float genDijetDeltaPhi = {0.f};

    bool has2genJets = (genJets.size() >= 2);

    // Truth-level (gen) leading and subleading jets and dijet properties
    // If both leading and subleading gen jets pass the selection criteria, 
    // compute their properties and call truth distribution
    if (has2genJets) {
        genLeadingJet = genJets[0];
        genSubleadingJet = genJets[1];

        genLeadingJetPt = genLeadingJet.pt;
        genLeadingJetEtaCM = etaCM(genLeadingJet.eta,
                                   analysis_contract::kNominalEtaShift,
                                   isPbGoing, isMc, isPp);
        genLeadingJetPhi = genLeadingJet.phi;

        genSubleadingJetPt = genSubleadingJet.pt;
        genSubleadingJetEtaCM = etaCM(genSubleadingJet.eta,
                                      analysis_contract::kNominalEtaShift,
                                      isPbGoing, isMc, isPp);
        genSubleadingJetPhi = genSubleadingJet.phi;

        genDijetPtAve = 0.5 * (genLeadingJetPt + genSubleadingJetPt);
        genDijetEtaCM = 0.5 * (genLeadingJetEtaCM + genSubleadingJetEtaCM);
        genDijetDeltaPhi = deltaPhi(genLeadingJetPhi, genSubleadingJetPhi);
    } // if (has2genJets)

    //
    // Process reco-level (reconstructed) leading and subleading jets and dijet properties
    //
    RecoJet recoLeadingJet;
    RecoJet recoSubleadingJet;

    bool directMatching = {false};
    bool swapMatching = {false};
    bool goodMatching = {false};
    bool hasRecoReferenceMatches = {false};
    int nRecoReferenceMatches = {0};

    bool has2recoJets = (recoJets.size() >= 2);
    float recoLeadingJetPt = {-99.f};
    float recoLeadingJetEtaCM = {-99.f};
    float recoLeadingJetPhi = {0.f};

    float recoSubleadingJetPt = {-99.f};
    float recoSubleadingJetEtaCM = {-99.f};
    float recoSubleadingJetPhi = {0.f};

    float recoDijetPtAve = {-99.f};
    float recoDijetEtaCM = {-99.f};
    float recoDijetDeltaPhi = {0.f};

    // If both leading and subleading reco jets pass the selection criteria, 
    // compute their properties and call reco (measured) distribution
    if (has2recoJets) {
        // Get leading and subleading reco jets
        recoLeadingJet = recoJets[0];
        recoSubleadingJet = recoJets[1];

        recoLeadingJetPt = measuredPt(recoLeadingJet);
        recoLeadingJetEtaCM = etaCM(recoLeadingJet.recoEta,
                                    analysis_contract::kNominalEtaShift,
                                    isPbGoing, isMc, isPp);
        recoLeadingJetPhi = recoLeadingJet.recoPhi;

        recoSubleadingJetPt = measuredPt(recoSubleadingJet);
        recoSubleadingJetEtaCM = etaCM(recoSubleadingJet.recoEta,
                                       analysis_contract::kNominalEtaShift,
                                       isPbGoing, isMc, isPp);
        recoSubleadingJetPhi = recoSubleadingJet.recoPhi;

        recoDijetPtAve = 0.5 * (recoLeadingJetPt + recoSubleadingJetPt);
        recoDijetEtaCM = 0.5 * (recoLeadingJetEtaCM + recoSubleadingJetEtaCM);
        recoDijetDeltaPhi = deltaPhi(recoLeadingJetPhi, recoSubleadingJetPhi);

        nRecoReferenceMatches = static_cast<int>(recoLeadingJet.refPt > 0.f) +
                                static_cast<int>(recoSubleadingJet.refPt > 0.f);
        hasRecoReferenceMatches = nRecoReferenceMatches == 2;

        // Define the deltaR cut for matching
        if (has2genJets && hasRecoReferenceMatches) {
            constexpr float deltaRCut2 = analysis_contract::kDijetMatchDeltaR *
                                         analysis_contract::kDijetMatchDeltaR;
            directMatching = (deltaR2(recoLeadingJet.recoEta, recoLeadingJetPhi, genLeadingJet.eta, genLeadingJetPhi) < deltaRCut2) &&
                             (deltaR2(recoSubleadingJet.recoEta, recoSubleadingJetPhi, genSubleadingJet.eta, genSubleadingJetPhi) < deltaRCut2);
            swapMatching = (deltaR2(recoLeadingJet.recoEta, recoLeadingJetPhi, genSubleadingJet.eta, genSubleadingJetPhi) < deltaRCut2) &&
                           (deltaR2(recoSubleadingJet.recoEta, recoSubleadingJetPhi, genLeadingJet.eta, genLeadingJetPhi) < deltaRCut2);
            goodMatching = directMatching || swapMatching;
        } // if (has2genJets && hasRecoReferenceMatches)
    } // if (has2recoJets)

    // Existence of an injective two-jet correspondence. Requiring distinct
    // indices prevents one jet inside both cones from counting as two jets.
    auto distinctCounterparts = [](const auto &jets, auto matchMask) {
        int firstA = -1, firstB = -1;
        int countA = 0, countB = 0;
        for (size_t i = 0; i < jets.size(); ++i) {
            const int mask = matchMask(jets[i]);
            if (mask & 1) { if (firstA < 0) firstA = static_cast<int>(i); ++countA; }
            if (mask & 2) { if (firstB < 0) firstB = static_cast<int>(i); ++countB; }
        }
        return countA > 0 && countB > 0 &&
               (firstA != firstB || countA > 1 || countB > 1);
    };
    constexpr float matchCut2 = analysis_contract::kDijetMatchDeltaR *
                                analysis_contract::kDijetMatchDeltaR;
    const bool truthRecoFound = has2genJets && distinctCounterparts(recoJets, [&](const RecoJet &jet) {
        if (jet.refPt <= 0.f) return 0;
        return (deltaR2(jet.recoEta, jet.recoPhi, genLeadingJet.eta, genLeadingJet.phi) < matchCut2 ? 1 : 0) |
               (deltaR2(jet.recoEta, jet.recoPhi, genSubleadingJet.eta, genSubleadingJet.phi) < matchCut2 ? 2 : 0);
    });
    const bool recoGenFound = has2recoJets && hasRecoReferenceMatches &&
        distinctCounterparts(genJets, [&](const GenJet &jet) {
            return (deltaR2(jet.eta, jet.phi, recoLeadingJet.recoEta, recoLeadingJet.recoPhi) < matchCut2 ? 1 : 0) |
                   (deltaR2(jet.eta, jet.phi, recoSubleadingJet.recoEta, recoSubleadingJet.recoPhi) < matchCut2 ? 2 : 0);
        });

    for (int iCut{0}; iCut < nEtaCuts; ++iCut) {

        // Explicitly list the conditions for each category to avoid ambiguity 
        // and ensure clarity in the unfolding diagnostics

        // Gen (truth) dijet passes selection
        const bool genPairPass = has2genJets && goodPair(
            genLeadingJetPt, genSubleadingJetPt,
            genLeadingJetEtaCM, genSubleadingJetEtaCM,
            genDijetDeltaPhi, etaCuts[iCut]);
        // Reco (measured) dijet passes selection
        const bool recoPairPass = has2recoJets && goodPair(
            recoLeadingJetPt, recoSubleadingJetPt,
            recoLeadingJetEtaCM, recoSubleadingJetEtaCM,
            recoDijetDeltaPhi, etaCuts[iCut]);

        // Event-level response, deliberately independent of jet matching.
        // Truth includes every available global gen-leading pair, not only
        // pairs that produced selected reco; otherwise inefficiency is lost.
        auto fillExtended = [&](ExtendedUnfoldingHistograms *extended) {
            if (!extended) return;
            const double truthPoint[3] = {genDijetPtAve, genDijetEtaCM, genPairPass ? 2. : 1.};
            if (has2genJets) {
                extended->truth[iCut]->Fill(truthPoint, weight);
                if (recoPairPass) {
                    const double responsePoint[5] = {genDijetPtAve, genDijetEtaCM,
                        recoDijetPtAve, recoDijetEtaCM, truthPoint[2]};
                    extended->response[iCut]->Fill(responsePoint, weight);
                    extended->matchedTruth[iCut]->Fill(truthPoint, weight);
                    extended->matchedMeasured[iCut]->Fill(recoDijetPtAve, recoDijetEtaCM, weight);
                } else {
                    extended->miss[iCut]->Fill(truthPoint, weight);
                }
            }
            if (recoPairPass) {
                extended->measured[iCut]->Fill(recoDijetPtAve, recoDijetEtaCM, weight);
                if (!has2genJets) extended->fake[iCut]->Fill(recoDijetPtAve, recoDijetEtaCM, weight);
            }
        };
        fillExtended(extendedHistograms);
        fillExtended(isFillControlledSample ? controlledExtendedHistograms : studiedExtendedHistograms);

        // Control-region family: the same pair and momenta as fillExtended, classified by
        // analysis_contract::dijetRegion at gen and reco level. Gen region 1 == genPairPass and
        // reco region 1 == recoPairPass, so its (genRegion, recoRegion = 1) slice reproduces the
        // extended response (category 2 = gen region 1, category 1 = gen regions 0, 2-5).
        const int genRegion = has2genJets ? analysis_contract::dijetRegion(
            genLeadingJetPt, genSubleadingJetPt, genLeadingJetEtaCM, genSubleadingJetEtaCM,
            genDijetDeltaPhi, etaCuts[iCut]) : 0;
        const int recoRegion = has2recoJets ? analysis_contract::dijetRegion(
            recoLeadingJetPt, recoSubleadingJetPt, recoLeadingJetEtaCM, recoSubleadingJetEtaCM,
            recoDijetDeltaPhi, etaCuts[iCut]) : 0;
        auto fillRegion = [&](RegionUnfoldingHistograms *region) {
            if (!region) return;
            const double truthPoint[3] = {genDijetPtAve, genDijetEtaCM, static_cast<double>(genRegion)};
            if (has2genJets) {
                region->truth[iCut]->Fill(truthPoint, weight);
                if (recoRegion > 0) {
                    const double responsePoint[6] = {genDijetPtAve, genDijetEtaCM, static_cast<double>(genRegion),
                        recoDijetPtAve, recoDijetEtaCM, static_cast<double>(recoRegion)};
                    region->response[iCut]->Fill(responsePoint, weight);
                } else {
                    region->miss[iCut]->Fill(truthPoint, weight);
                }
            }
            if (recoRegion > 0) {
                region->measured[iCut]->Fill(recoDijetPtAve, recoDijetEtaCM, recoRegion, weight);
                if (!has2genJets) region->fake[iCut]->Fill(recoDijetPtAve, recoDijetEtaCM, recoRegion, weight);
            }
        };
        fillRegion(regionHistograms);
        fillRegion(isFillControlledSample ? controlledRegionHistograms : studiedRegionHistograms);

        // Check if both gen and reco dijets pass selection
        const bool bothPairsPass = genPairPass && recoPairPass;
        // Check if the reco dijet matches the gen dijet (either direct or swapped)
        const bool matchedPair = bothPairsPass && goodMatching;
        // Exclusive subdivisions of the existing miss/fake definitions.
        // "Found" includes counterparts displaced from the leading pair.
        auto fillPairDiagnostics = [&](UnfoldingPairHistograms *pairs) {
            if (!pairs) return;
            if (matchedPair) {
                pairs->hGenDijetPtEtaCMMatchedRecoSelected[iCut]->Fill(genDijetPtAve, genDijetEtaCM, weight);
                pairs->hRecoDijetPtEtaCMMatchedGenSelected[iCut]->Fill(recoDijetPtAve, recoDijetEtaCM, weight);
            } else {
                if (genPairPass) {
                    auto &histogram = truthRecoFound
                        ? pairs->hGenDijetPtEtaCMSelectedRecoFound[iCut]
                        : pairs->hGenDijetPtEtaCMSelectedRecoNotFound[iCut];
                    histogram->Fill(genDijetPtAve, genDijetEtaCM, weight);
                }
                if (recoPairPass) {
                    auto &histogram = recoGenFound
                        ? pairs->hRecoDijetPtEtaCMMatchedGenFound[iCut]
                        : pairs->hRecoDijetPtEtaCMSelectedGenNotFound[iCut];
                    histogram->Fill(recoDijetPtAve, recoDijetEtaCM, weight);
                }
            }
        };
        fillPairDiagnostics(pairHistograms);
        fillPairDiagnostics(isFillControlledSample ? controlledPairHistograms : studiedPairHistograms);
        // Check if the composition of the reco dijet has changed compared to the gen dijet
        const bool pairCompositionChanged = bothPairsPass &&
                                            hasRecoReferenceMatches &&
                                            !goodMatching;
        // Check if one or both reco jets are missing a reference match
        const bool missingOneRecoReference = bothPairsPass &&
                                             nRecoReferenceMatches == 1;
        // Check if both reco jets are missing reference matches
        const bool missingBothRecoReferences = bothPairsPass &&
                                               nRecoReferenceMatches == 0;

        // Determine the category for unfolding diagnostics
        int pairCategory = 0;
        if (matchedPair) {
            pairCategory = directMatching
                ? unfolding_diagnostics::kMatchedDirect
                : unfolding_diagnostics::kMatchedSwapped;
        }
        else if (pairCompositionChanged) {
            pairCategory = unfolding_diagnostics::kSelectedPairMismatch;
        }
        else if (missingOneRecoReference) {
            pairCategory = unfolding_diagnostics::kMissingOneRecoReference;
        }
        else if (missingBothRecoReferences) {
            pairCategory = unfolding_diagnostics::kMissingBothRecoReferences;
        }
        else if (genPairPass) {
            pairCategory = unfolding_diagnostics::kGenPassRecoFail;
        }
        else if (recoPairPass) {
            pairCategory = unfolding_diagnostics::kRecoPassGenFail;
        }

        if (pairCategory != 0 && classificationArr) {
            classificationArr[iCut]->Fill(pairCategory, weight);
        }

        // Axis contract: [gen pTave, gen eta, reco pTave, reco eta]. Both
        // selected pairs must match directly or with swapped leading roles.
        // A selected but mismatched pair contributes BOTH a truth miss and a
        // reco fake, while classification gets exactly one category entry.
        // Fill the response matrix for matched pairs, and fill the appropriate 
        // histograms for gen-only or reco-only pairs
        if (matchedPair) {
            const double response[4] = {
                genDijetPtAve, genDijetEtaCM, recoDijetPtAve, recoDijetEtaCM
            };
            responseArr[iCut]->Fill(response, weight);
            if (controlledResponseArr && studiedResponseArr) {
                auto *sampleResponseArr = isFillControlledSample
                    ? controlledResponseArr
                    : studiedResponseArr;
                sampleResponseArr[iCut]->Fill(response, weight);
            }
        }
        else if (genPairPass) {
            missArr[iCut]->Fill(
                genDijetPtAve, genDijetEtaCM, weight);
            if (controlledMissArr && studiedMissArr) {
                auto *sampleMissArr = isFillControlledSample
                    ? controlledMissArr
                    : studiedMissArr;
                sampleMissArr[iCut]->Fill(genDijetPtAve, genDijetEtaCM, weight);
            }
        }

        if (recoPairPass && !matchedPair) {
            fakeArr[iCut]->Fill(
                recoDijetPtAve, recoDijetEtaCM, weight);
            if (controlledFakeArr && studiedFakeArr) {
                auto *sampleFakeArr = isFillControlledSample
                    ? controlledFakeArr
                    : studiedFakeArr;
                sampleFakeArr[iCut]->Fill(recoDijetPtAve, recoDijetEtaCM, weight);
            }
        }

    } // for (int iCut{0}; iCut < nEtaCuts; ++iCut)
}


//________________
void processRecoJets(const bool isPp, const bool &isPbGoing, const bool &isMc, const double &weight,
                     std::vector<RecoJet> &recoJets, Histograms &hs,
                     JetUncertainty &jeu,
                     const int &jetSelectionMethod, const double &ptHat) {
    
    float recoJetEtaLabFlipped{0.};
    float recoJetEtaCM{0.};
    float refJetEtaLabFlipped{0.};
    float refJetEtaCM{0.};
    bool  hasMatchingGenJet{false};

    // Loop over reconstructed jets
    for (auto it = recoJets.begin(); it != recoJets.end(); ) {

        // Reference to the current reco jet
        auto &recoJet = *it;

        hasMatchingGenJet = (recoJet.refPt > 0.f);
        recoJetEtaLabFlipped = etaLab(recoJet.recoEta, isPbGoing, isMc, isPp);
        recoJetEtaCM = etaCM(recoJet.recoEta, analysis_contract::kNominalEtaShift, isPbGoing, isMc, isPp);
        if (hasMatchingGenJet) {
            refJetEtaLabFlipped = etaLab(recoJet.refEta, isPbGoing, isMc, isPp);
            refJetEtaCM = etaCM(recoJet.refEta, analysis_contract::kNominalEtaShift, isPbGoing, isMc, isPp);
        }

        // Acceptance for reco jets without any selection applied
        if ( isGoodRecoJet(recoJet, 0) ) {
            hs.hRecoInclusiveJetNoSelPtEtaLabUnflipped->Fill(recoJet.recoPt, recoJet.recoEta, weight);
            hs.hRecoInclusiveJetNoSelPtEtaLab->Fill(recoJet.recoPt, recoJetEtaLabFlipped, weight);
            hs.hRecoInclusiveJetNoSelPtRawEtaLab->Fill(recoJet.recoPtRaw, recoJetEtaLabFlipped, weight);
            hs.hRecoInclusiveJetNoSelPtEtaCM->Fill(recoJet.recoPt, recoJetEtaCM, weight);
            hs.hRecoInclusiveJetNoSelPtRawEtaCM->Fill(recoJet.recoPtRaw, recoJetEtaCM, weight);
            if (hasMatchingGenJet) {
                hs.hRefInclusiveJetNoSelPtEtaLabUnflipped->Fill(recoJet.recoPt, recoJet.refEta, weight);
                hs.hRefInclusiveJetNoSelPtEtaLab->Fill(recoJet.recoPt, refJetEtaLabFlipped, weight);
                hs.hRefInclusiveJetNoSelPtEtaCM->Fill(recoJet.recoPt, refJetEtaCM, weight);
                hs.hRefSelInclusiveJetNoSelPtEtaLabUnflipped->Fill(recoJet.refPt, recoJet.refEta, weight);
                hs.hRefSelInclusiveJetNoSelPtEtaLab->Fill(recoJet.refPt, refJetEtaLabFlipped, weight);
                hs.hRefSelInclusiveJetNoSelPtEtaCM->Fill(recoJet.refPt, refJetEtaCM, weight);
            }
        }
        // Acceptance for reco jets with trkMax selection applied
        if ( isGoodRecoJet(recoJet, 1) ) {
            hs.hRecoInclusiveJetTrkMaxPtEtaLabUnflipped->Fill(recoJet.recoPt, recoJet.recoEta, weight);
            hs.hRecoInclusiveJetTrkMaxPtEtaLab->Fill(recoJet.recoPt, recoJetEtaLabFlipped, weight);
            hs.hRecoInclusiveJetTrkMaxPtRawEtaLab->Fill(recoJet.recoPtRaw, recoJetEtaLabFlipped, weight);
            hs.hRecoInclusiveJetTrkMaxPtEtaCM->Fill(recoJet.recoPt, recoJetEtaCM, weight);
            hs.hRecoInclusiveJetTrkMaxPtRawEtaCM->Fill(recoJet.recoPtRaw, recoJetEtaCM, weight);
            if (hasMatchingGenJet) {
                hs.hRefInclusiveJetTrkMaxPtEtaLabUnflipped->Fill(recoJet.recoPt, recoJet.refEta, weight);
                hs.hRefInclusiveJetTrkMaxPtEtaLab->Fill(recoJet.recoPt, refJetEtaLabFlipped, weight);
                hs.hRefInclusiveJetTrkMaxPtEtaCM->Fill(recoJet.recoPt, refJetEtaCM, weight);
                hs.hRefSelInclusiveJetTrkMaxPtEtaLabUnflipped->Fill(recoJet.refPt, recoJet.refEta, weight);
                hs.hRefSelInclusiveJetTrkMaxPtEtaLab->Fill(recoJet.refPt, refJetEtaLabFlipped, weight);
                hs.hRefSelInclusiveJetTrkMaxPtEtaCM->Fill(recoJet.refPt, refJetEtaCM, weight);
            }
        }
        // This inclusive family always uses method 2, independently of the
        // runtime method used to prune the collection for dijets below.
        // Acceptance for reco jets with jetId selection applied
        if ( isGoodRecoJet(recoJet, 2) ) {
            hs.hRecoInclusiveJetPtEtaLabUnflipped->Fill(recoJet.recoPt, recoJet.recoEta,  weight);
            hs.hRecoInclusiveJetPtEtaLab->Fill(recoJet.recoPt, recoJetEtaLabFlipped, weight);
            hs.hRecoInclusiveJetPtRawEtaLab->Fill(recoJet.recoPtRaw, recoJetEtaLabFlipped, weight);
            hs.hRecoInclusiveJetPtEtaCM->Fill(recoJet.recoPt, recoJetEtaCM, weight);
            hs.hRecoInclusiveJetPtRawEtaCM->Fill(recoJet.recoPtRaw, recoJetEtaCM, weight);
            if (hasMatchingGenJet) {
                hs.hRefInclusiveJetPtEtaLabUnflipped->Fill(recoJet.recoPt, recoJet.refEta, weight);
                hs.hRefInclusiveJetPtEtaLab->Fill(recoJet.recoPt, refJetEtaLabFlipped, weight);
                hs.hRefInclusiveJetPtEtaCM->Fill(recoJet.recoPt, refJetEtaCM, weight);
                hs.hRefSelInclusiveJetPtEtaLabUnflipped->Fill(recoJet.refPt, recoJet.refEta, weight);
                hs.hRefSelInclusiveJetPtEtaLab->Fill(recoJet.refPt, refJetEtaLabFlipped, weight);
                hs.hRefSelInclusiveJetPtEtaCM->Fill(recoJet.refPt, refJetEtaCM, weight);
            }   
        }

        // Remove reco jets that do not pass the selection criteria based on the specified method
        if ( !isGoodRecoJet(recoJet, jetSelectionMethod) ) {
            it = recoJets.erase(it);  // returns iterator to next element
            continue;
        } 
        else {
            ++it;
        }

        // Fill after the configured jet selection so the raw and corrected
        // histograms contain the same selected jet population.
        hs.hRecoInclusiveJetRawPtEtaLabUnflipped->Fill(recoJet.recoPtRaw, recoJet.recoEta, weight);

        // std::cout << Form("Jet: eta = %.2f, phi = %.2f, rawPt = %.1f, recoPt = %.1f", 
        //                   recoJet.recoEta, recoJet.recoPhi, recoJet.recoRawPt, recoJet.recoPt) << std::endl;
        hs.hRecoInclusiveJetPtEtaLabUnflippedUnweighted->Fill(recoJet.recoPt, recoJet.recoEta, 1.);
        hs.hRecoInclusiveJetPtEtaStdBins->Fill(recoJet.recoPt, recoJet.recoEta, weight);

        // for (int iShift{0}; iShift < nEtaShifts; ++iShift) {
        //     recoJetEtaCM = etaCM(recoJet.recoEta, etaShift[iShift], isPbGoing, isMc, isPp);
        //     hs.hRecoInclusiveJetEtaCMShiftedUnweighted[iShift]->Fill( recoJetEtaCM, 1.); // Unweighted
        //     hs.hRecoInclusiveJetEtaCMShifted[iShift]->Fill(recoJetEtaCM, weight);
        // } // for (int iShift{0}; iShift < nEtaShifts; ++iShift)

        // Fill histograms for MC jets with and without matching gen jets
        if (isMc) {
            if (hasMatchingGenJet) {
                // Fill histograms for reco jets with matching gen jets
                hs.hRecoInclusiveJetPtPtHat->Fill(recoJet.recoPt, ptHat, weight);
                // Fill histograms for reco jets with matching gen jets (efficiency calculation)
                hs.hRecoInclusiveJetPtEtaLabMatched->Fill(recoJet.recoPt, recoJetEtaLabFlipped, weight);
                // Fill histogram for JES and JER extraction
                hs.hRecoInclusiveJetJESPtEta->Fill(recoJet.recoPt / recoJet.refPt, recoJet.refPt, recoJet.refEta, weight);
                hs.hRecoInclusiveJetDeltaEtaRefPtEta->Fill(recoJet.recoEta - recoJet.refEta, recoJet.refPt, recoJet.refEta, weight);
                hs.hRecoInclusiveJetDeltaPhiRefPtEta->Fill(
                    std::remainder(static_cast<double>(recoJet.recoPhi - recoJet.refPhi), TMath::TwoPi()),
                    recoJet.refPt, recoJet.refEta, weight);

                // Fill reference jet histograms
                hs.hRefInclusiveJetPtEtaStdBins->Fill(recoJet.refPt, recoJet.refEta, weight);
            } // if (hasMatchingGenJet)
            else {
                // Fill histograms for reco jets without matching gen jets (fake rate calculation)
                hs.hRecoInclusiveJetPtEtaLabUnmatched->Fill(recoJet.recoPt, recoJetEtaLabFlipped, weight);
            }
        } // if (isMc )

        // Perform JEU calculations
        if ( !isMc ) {
            jeu.SetJetPT( recoJet.recoPt );
            jeu.SetJetEta( recoJet.recoEta );
            jeu.SetJetPhi( recoJet.recoPhi );
            recoJet.recoPtJeuUp = recoJet.recoPt * (1. + jeu.GetUncertainty().first);
            recoJet.recoPtJeuDown = recoJet.recoPt * (1. - jeu.GetUncertainty().second);
        } // if ( !isMc )
    } // for (auto it = recoJets.begin(); it != recoJets.end();

}

//________________
void processRecoDijets(const bool isPp, const bool &isPbGoing, const bool &isMc, const double &eventWeight,
                       std::vector<RecoJet> &recoJets, std::vector<GenJet> &genJets,
                       Histograms &hs,
                       JERSmearingHelper *fJERSmearingHelper,
                       const JERSmearingMode jerSmearingMode,
                       const bool useEtaDependentJER) {
    // Use the same weight as inclusive Gen for the unfolding populations.
    // Keep the historical precision for the other Reco dijet templates.
    const float weight = static_cast<float>(eventWeight);

    // std::cout << "processRecoDijets input parameters:" << std::endl;
    // std::cout << "  isPbGoing: " << (isPbGoing ? "true" : "false") << std::endl;
    // std::cout << "  isMc: " << (isMc ? "true" : "false") << std::endl;
    // std::cout << "  weight: " << weight << std::endl;
    // std::cout << "  recoJets.size(): " << recoJets.size() << std::endl;
    // std::cout << "  genJets.size(): " << genJets.size() << std::endl;
    // std::cout << "  hs: " << &hs << std::endl;
    // std::cout << "  fJERSmearingHelper: " << fJERSmearingHelper << std::endl;

    // With fewer than two selected reco jets, no momentum variation can form
    // a measured pair. Still account for a selected truth pair as a miss in
    // BOTH response families, once per event (not once per smearing replica).
    // prepareUnfolding guards the absent pair before inspecting its momenta.
    if (recoJets.size() < 2) {
        if (isMc) {
            prepareUnfolding(isPp, isPbGoing, isMc, eventWeight, genJets, recoJets,
                             hs.hGenDijetPtEtaCMVsRecoPtEtaCMArr,
                             hs.hGenDijetPtEtaCMMissArr,
                             hs.hRecoDijetPtEtaCMFakeArr,
                             hs.hUnfoldingPairClassificationArr,
                             hs.hGenDijetPtEtaCMVsRecoPtEtaCMControlledSampleArr,
                             hs.hGenDijetPtEtaCMMissControlledSampleArr,
                             hs.hRecoDijetPtEtaCMFakeControlledSampleArr,
                             hs.hGenDijetPtEtaCMVsRecoPtEtaCMStudiedSampleArr,
                             hs.hGenDijetPtEtaCMMissStudiedSampleArr,
                             hs.hRecoDijetPtEtaCMFakeStudiedSampleArr, -1,
                             &hs.unfoldingPairs, &hs.unfoldingPairsControlled, &hs.unfoldingPairsStudied,
                             &hs.unfoldingExtended, &hs.unfoldingExtendedControlled, &hs.unfoldingExtendedStudied,
                             &hs.unfoldingRegion, &hs.unfoldingRegionControlled, &hs.unfoldingRegionStudied);
            prepareUnfolding(isPp, isPbGoing, isMc, eventWeight, genJets, recoJets,
                             hs.hGenDijetPtEtaCMVsRecoJerDefExtraPtEtaCMArr,
                             hs.hGenDijetPtEtaCMMissJerDefExtraArr,
                             hs.hRecoDijetPtEtaCMFakeJerDefExtraArr,
                             hs.hUnfoldingPairClassificationJerDefExtraArr,
                             nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, -1,
                             &hs.unfoldingPairsJerDefExtra, nullptr, nullptr,
                             &hs.unfoldingExtendedJerDefExtra, &hs.unfoldingExtendedJerDefExtraControlled,
                             &hs.unfoldingExtendedJerDefExtraStudied,
                             &hs.unfoldingRegionJerDefExtra, &hs.unfoldingRegionJerDefExtraControlled,
                             &hs.unfoldingRegionJerDefExtraStudied);
        }
        return;
    }

    std::sort(recoJets.begin(), recoJets.end(), [](const RecoJet &a, const RecoJet &b) { return a.recoPt > b.recoPt; });

    const auto& leadingJet = recoJets[0];
    const auto& subleadingJet = recoJets[1];
    // Data only: same JEC-corrected pair as hRecoDijetPtEtaCM, classified into the
    // control regions (region 1 reproduces the hRecoDijetPtEtaCM selection). MC uses
    // the smeared momenta of hUnfoldingRegionMeasured instead, so it is not filled here.
    if (!isMc) {
        const float leadEtaCM = etaCM(leadingJet.recoEta, analysis_contract::kNominalEtaShift, isPbGoing, isMc, isPp);
        const float subleadEtaCM = etaCM(subleadingJet.recoEta, analysis_contract::kNominalEtaShift, isPbGoing, isMc, isPp);
        const int region = analysis_contract::dijetRegion(
            leadingJet.recoPt, subleadingJet.recoPt, leadEtaCM, subleadEtaCM,
            deltaPhi(leadingJet.recoPhi, subleadingJet.recoPhi), analysis_contract::kNominalJetEtaMax);
        if (region > 0) {
            hs.hRecoDijetPtEtaCMRegion->Fill(0.5f * (leadingJet.recoPt + subleadingJet.recoPt),
                                             0.5f * (leadEtaCM + subleadEtaCM), region, weight);
        }
    }
    if (leadingJet.recoPt >= 50.f && subleadingJet.recoPt >= 40.f) {
        float dphi = deltaPhi(leadingJet.recoPhi, subleadingJet.recoPhi);
        if (std::abs(dphi) >= TMath::TwoPi() / 3.) {
            float recoDijetPtAve = 0.5f * (leadingJet.recoPt + subleadingJet.recoPt);
            float recoLeadEtaLabUnflipped = leadingJet.recoEta;
            float recoLeadEtaLab = etaLab(leadingJet.recoEta, isPbGoing, isMc, isPp);
            float recoLeadEtaCM = etaCM(leadingJet.recoEta, analysis_contract::kNominalEtaShift, isPbGoing, isMc, isPp);
            float recoSubleadEtaLabUnflipped = subleadingJet.recoEta;
            float recoSubleadEtaLab = etaLab(subleadingJet.recoEta, isPbGoing, isMc, isPp);
            float recoSubleadEtaCM = etaCM(subleadingJet.recoEta, analysis_contract::kNominalEtaShift, isPbGoing, isMc, isPp);
            if (std::abs(recoLeadEtaCM) <= 1.9 && std::abs(recoSubleadEtaCM) <= 1.9) {
                float dijetEtaLabUnflipped = 0.5f * (recoLeadEtaLabUnflipped + recoSubleadEtaLabUnflipped);
                float dijetEtaLab = 0.5f * (recoLeadEtaLab + recoSubleadEtaLab);
                float dijetEtaCM = 0.5f * (recoLeadEtaCM + recoSubleadEtaCM);

                hs.hRecoDijetPtEtaLabUnflipped->Fill(recoDijetPtAve, dijetEtaLabUnflipped, weight);
                hs.hRecoDijetPtEtaLab->Fill(recoDijetPtAve, dijetEtaLab, weight);
                hs.hRecoDijetPtEtaCM->Fill(recoDijetPtAve, dijetEtaCM, weight);

                if (!isMc) {
                    hs.hRecoDijetPtEtaCMRunArr[nDiagnosticRuns]->Fill(
                        recoDijetPtAve, dijetEtaCM, weight);
                    for (int iRun{0}; iRun < nDiagnosticRuns; ++iRun) {
                        if (run == diagnosticRunIds[iRun]) {
                            hs.hRecoDijetPtEtaCMRunArr[iRun]->Fill(
                                recoDijetPtAve, dijetEtaCM, weight);
                            break;
                        }
                    }
                }

                if (leadingJet.refPt > 0. && subleadingJet.refPt > 0.) {
                    float refLeadEtaLabUnflipped = leadingJet.refEta;
                    float refLeadEtaLab = etaLab(leadingJet.refEta, isPbGoing, isMc, isPp);
                    float refLeadEtaCM = etaCM(leadingJet.refEta, analysis_contract::kNominalEtaShift, isPbGoing, isMc, isPp);
                    float refSubleadEtaLabUnflipped = subleadingJet.refEta;
                    float refSubleadEtaLab = etaLab(subleadingJet.refEta, isPbGoing, isMc, isPp);
                    float refSubleadEtaCM = etaCM(subleadingJet.refEta, analysis_contract::kNominalEtaShift, isPbGoing, isMc, isPp);
                    
                    float refDijetEtaLabUnflipped = 0.5f * (refLeadEtaLabUnflipped + refSubleadEtaLabUnflipped);
                    float refDijetEtaLab = 0.5f * (refLeadEtaLab + refSubleadEtaLab);
                    float refDijetEtaCM = 0.5f * (refLeadEtaCM + refSubleadEtaCM);

                    hs.hRefDijetPtEtaLabUnflipped->Fill(recoDijetPtAve, refDijetEtaLabUnflipped, weight);
                    hs.hRefDijetPtEtaLab->Fill(recoDijetPtAve, refDijetEtaLab, weight);
                    hs.hRefDijetPtEtaCM->Fill(recoDijetPtAve, refDijetEtaCM, weight);
                } // if (leadingJet.refPt > 0. && subleadingJet.refPt > 0.)
            } // if (std::abs(recoLeadEtaCM) <= 1.9 && std::abs(recoSubleadEtaCM) <= 1.9)
        } // if (std::abs(dphi) >= TMath::TwoPi() / 3.)
    } // if (leadingJet.recoPt >= 50.f && subleadingJet.recoPt >= 40.f)

    // fillRecoDijetSystematic:
    // - `getPt`: callable taking `const RecoJet&` and returning the pT value
    //   used for ordering and dijet pT calculations (float-like).
    // - Finds the two highest-pT jets without sorting the full collection.
    // - Applies pT (lead >= 50, sublead >= 40) and |Δφ| >= 2π/3 cuts, computes
    //   the dijet pT average using `getPt`, and fills the provided per-eta-cut
    //   full 2D histograms; analysis folds hemispheres from these.
    // - Matched-reference arrays retain the selected reconstructed pTave on x
    //   and use reference dijet eta on y. Pointing arrays instead apply each
    //   eta acceptance to the reference jets.
    // - Passing different accessors (e.g. `recoPt`, `recoPtJerUp`) lets this
    //   lambda fill nominal and systematic variations without duplicating code.
    // Re-selection allows pT rank changes and threshold migrations, including
    // events that fail nominal pT but pass a variation. Acceptance is imposed
    // AFTER choosing the pair; no replacement by lower-ranked in-range jets.
    std::vector<RecoJet> recoJetSortFallback;
    recoJetSortFallback.reserve(recoJets.size());
    auto fillRecoDijetSystematic = [&](auto getPt,
                                       std::unique_ptr<TH2D> *recoFullArr,
                                       std::unique_ptr<TH2D> *refFullArr = nullptr,
                                       std::unique_ptr<TH2D> *recoFullArrPointing = nullptr,
                                       std::unique_ptr<TH2D> *refFullArrPointing = nullptr) {
        const bool isUnfoldingInput = recoFullArr == hs.hRecoDijetPtEtaCMArrJerDefUnfold ||
                                      recoFullArr == hs.hRecoDijetPtEtaCMArrJerDefExtraUnfold;
        const auto [leadingJetPtr, subleadingJetPtr] = selectLeadingTwo(recoJets, getPt, recoJetSortFallback);
        const auto &leadingJetSyst = *leadingJetPtr;
        const auto &subleadingJetSyst = *subleadingJetPtr;
        // pT cuts for systematic variations (can be adjusted as needed)
        if (getPt(leadingJetSyst) < 50.f || getPt(subleadingJetSyst) < 40.f) return; 
        float systDphi = deltaPhi(leadingJetSyst.recoPhi, subleadingJetSyst.recoPhi);
        if (std::abs(systDphi) < TMath::TwoPi() / 3.) return;

        float systDijetPtAve = 0.5f * (getPt(leadingJetSyst) + getPt(subleadingJetSyst));
        float leadEtaCM = etaCM(leadingJetSyst.recoEta, analysis_contract::kNominalEtaShift, isPbGoing, isMc, isPp);
        float subleadEtaCM = etaCM(subleadingJetSyst.recoEta, analysis_contract::kNominalEtaShift, isPbGoing, isMc, isPp);
        float systDijetEtaCM = 0.5f * (leadEtaCM + subleadEtaCM);

        bool  leadHasRef = (leadingJetSyst.refPt > 0.);
        bool  subleadHasRef = (subleadingJetSyst.refPt > 0.);
        bool  hasRefPair = (leadHasRef && subleadHasRef);
        float refLeadEtaCM = 0.;
        float refSubleadEtaCM = 0.;
        float refDijetEtaCM = 0.;
        const float refDijetPtAve = 0.5f * (leadingJetSyst.refPt + subleadingJetSyst.refPt);

        if (hasRefPair) {
            refLeadEtaCM = etaCM(leadingJetSyst.refEta, analysis_contract::kNominalEtaShift, isPbGoing, isMc, isPp);
            refSubleadEtaCM = etaCM(subleadingJetSyst.refEta, analysis_contract::kNominalEtaShift, isPbGoing, isMc, isPp);
            refDijetEtaCM = 0.5f * (refLeadEtaCM + refSubleadEtaCM);
        }

        // Loop over eta cuts and fill the corresponding histograms
        for (int iCut{0}; iCut < nEtaCuts; ++iCut) {

            // Standard dijet processing
            if (std::abs(leadEtaCM) <= etaCuts[iCut] && std::abs(subleadEtaCM) <= etaCuts[iCut]) {
                // Fill reco dijet histograms
                recoFullArr[iCut]->Fill(systDijetPtAve, systDijetEtaCM,
                                        isUnfoldingInput ? eventWeight : weight);

                // Systematic calls reuse this helper; split only the nominal MC sample.
                if (isMc && recoFullArr == hs.hRecoDijetPtEtaCMArr) {
                    auto *sampleArr = isFillControlledSample
                        ? hs.hRecoDijetPtEtaCMControlledSampleArr
                        : hs.hRecoDijetPtEtaCMStudiedSampleArr;
                    sampleArr[iCut]->Fill(systDijetPtAve, systDijetEtaCM, weight);
                }
                if (isMc && recoFullArr == hs.hRecoDijetPtEtaCMArrJerDefUnfold) {
                    auto *sampleArr = isFillControlledSample
                        ? hs.hRecoDijetPtEtaCMJerDefUnfoldControlledSampleArr
                        : hs.hRecoDijetPtEtaCMJerDefUnfoldStudiedSampleArr;
                    sampleArr[iCut]->Fill(systDijetPtAve, systDijetEtaCM, eventWeight);
                }

                // Fill ref dijet histograms (if a ref pair is available)
                if (refFullArr && hasRefPair) {
                    refFullArr[iCut]->Fill(systDijetPtAve, refDijetEtaCM, weight);
                    if (refFullArr == hs.hRefDijetPtEtaCMArr) {
                        auto *sampleArr = isFillControlledSample
                            ? hs.hRefDijetPtEtaCMControlledSampleArr
                            : hs.hRefDijetPtEtaCMStudiedSampleArr;
                        sampleArr[iCut]->Fill(systDijetPtAve, refDijetEtaCM, weight);
                    }
                }

            } // if (std::abs(leadEtaCM) < etaCuts[iCut] && std::abs(subleadEtaCM) < etaCuts[iCut])

            // Pointing resolution histograms for reference jets (if available)
            if (hasRefPair && recoFullArrPointing && refFullArrPointing) {
                // Reco and legacy Ref use reco pTave; the new Ref uses matched ref pTave.
                // Apply each acceptance in the
                // coordinate system whose dijet eta is being filled.
                if (std::abs(leadEtaCM) <= etaCuts[iCut] && std::abs(subleadEtaCM) <= etaCuts[iCut]) {
                    recoFullArrPointing[iCut]->Fill(systDijetPtAve, systDijetEtaCM, weight);
                }
                if (std::abs(refLeadEtaCM) <= etaCuts[iCut] && std::abs(refSubleadEtaCM) <= etaCuts[iCut]) {
                    refFullArrPointing[iCut]->Fill(systDijetPtAve, refDijetEtaCM, weight);
                    hs.hRefDijetPtEtaCMPointingResRefPtAveArr[iCut]->Fill(refDijetPtAve, refDijetEtaCM, weight);
                }
            } // if (hasRefPair && recoFullArrPointing && refFullArrPointing)
        } // for (int iCut{0}; iCut < nEtaCuts; ++iCut)
    };

    auto fillRecoDijetLabSystematic = [&](auto getPt,
                                       std::unique_ptr<TH2D> *recoFullArr,
                                       std::unique_ptr<TH2D> *refFullArr = nullptr,
                                       std::unique_ptr<TH2D> *recoFullArrPointing = nullptr,
                                       std::unique_ptr<TH2D> *refFullArrPointing = nullptr) {
        const auto [leadingJetPtr, subleadingJetPtr] = selectLeadingTwo(recoJets, getPt, recoJetSortFallback);
        const auto &leadingJetSyst = *leadingJetPtr;
        const auto &subleadingJetSyst = *subleadingJetPtr;
        if (getPt(leadingJetSyst) < 50.f || getPt(subleadingJetSyst) < 40.f) return;
        float systDphi = deltaPhi(leadingJetSyst.recoPhi, subleadingJetSyst.recoPhi);
        if (std::abs(systDphi) < TMath::TwoPi() / 3.) return;

        float systDijetPtAve = 0.5f * (getPt(leadingJetSyst) + getPt(subleadingJetSyst));
        float leadEtaLab = etaLab(leadingJetSyst.recoEta, isPbGoing, isMc, isPp);
        float subleadEtaLab = etaLab(subleadingJetSyst.recoEta, isPbGoing, isMc, isPp);
        float systDijetEtaLab = 0.5f * (leadEtaLab + subleadEtaLab);

        bool  leadHasRef = (leadingJetSyst.refPt > 0.);
        bool  subleadHasRef = (subleadingJetSyst.refPt > 0.);
        bool  hasRefPair = (leadHasRef && subleadHasRef);
        float refLeadEtaLab = 0.;
        float refSubleadEtaLab = 0.;
        float refDijetEtaLab = 0.;
        const float refDijetPtAve = 0.5f * (leadingJetSyst.refPt + subleadingJetSyst.refPt);

        if (hasRefPair) {
            refLeadEtaLab = etaLab(leadingJetSyst.refEta, isPbGoing, isMc, isPp);
            refSubleadEtaLab = etaLab(subleadingJetSyst.refEta, isPbGoing, isMc, isPp);
            refDijetEtaLab = 0.5f * (refLeadEtaLab + refSubleadEtaLab);
        }

        // Loop over eta cuts and fill the corresponding histograms
        for (int iCut{0}; iCut < nEtaCuts; ++iCut) {

            if (std::abs(leadEtaLab) <= etaCuts[iCut] && std::abs(subleadEtaLab) <= etaCuts[iCut]) {
                // Fill reco dijet histograms
                recoFullArr[iCut]->Fill(systDijetPtAve, systDijetEtaLab, weight);

                // Fill ref dijet histograms (if a ref pair is available)
                if (refFullArr && hasRefPair) {
                    refFullArr[iCut]->Fill(systDijetPtAve, refDijetEtaLab, weight);
                }
            } // if (std::abs(leadEtaLab) < etaCuts[iCut] && std::abs(subleadEtaLab) < etaCuts[iCut])

            if (hasRefPair && recoFullArrPointing && refFullArrPointing) {
                if (std::abs(leadEtaLab) <= etaCuts[iCut] && std::abs(subleadEtaLab) <= etaCuts[iCut]) {
                    recoFullArrPointing[iCut]->Fill(systDijetPtAve, systDijetEtaLab, weight);
                }
                if (std::abs(refLeadEtaLab) <= etaCuts[iCut] && std::abs(refSubleadEtaLab) <= etaCuts[iCut]) {
                    refFullArrPointing[iCut]->Fill(systDijetPtAve, refDijetEtaLab, weight);
                    hs.hRefDijetPtEtaLabPointingResRefPtAveArr[iCut]->Fill(refDijetPtAve, refDijetEtaLab, weight);
                }
            } // if (hasRefPair && recoFullArrPointing && refFullArrPointing)

        } // for (int iCut{0}; iCut < nEtaCuts; ++iCut)
    }; // auto fillRecoDijetLabSystematic

    // Fill nominal dijet histograms
    if (isMc) {
        fillRecoDijetSystematic([](const RecoJet &jet) { return jet.recoPt; },
                                hs.hRecoDijetPtEtaCMArr,
                                hs.hRefDijetPtEtaCMArr,
                                hs.hRecoDijetPtEtaCMPointingResArr,
                                hs.hRefDijetPtEtaCMPointingResArr);

        fillRecoDijetLabSystematic([](const RecoJet &jet) { return jet.recoPt; },
                                    hs.hRecoDijetPtEtaLabArr,
                                    hs.hRefDijetPtEtaLabArr,
                                    hs.hRecoDijetPtEtaLabPointingResArr,
                                    hs.hRefDijetPtEtaLabPointingResArr);
    }
    else {
        fillRecoDijetSystematic([](const RecoJet &jet) { return jet.recoPt; },
                                hs.hRecoDijetPtEtaCMArr);

        fillRecoDijetSystematic([](const RecoJet &jet) { return jet.recoPtJeuUp; },
                                hs.hRecoDijetPtEtaCMArrJeuUp);

        fillRecoDijetSystematic([](const RecoJet &jet) { return jet.recoPtJeuDown; },
                                hs.hRecoDijetPtEtaCMArrJeuDown);
        fillRecoDijetLabSystematic([](const RecoJet &jet) { return jet.recoPt; },
                                    hs.hRecoDijetPtEtaLabArr);
    }

    // Fill JER systematic dijet histograms if requested
    if (isMc) {

        // Diagnostic templates receive full event weight in each replica;
        // they are replica-summed yields. The unfolding response below uses
        // only iIter=0 and therefore counts each event once.
        // Number of iterations for smearing
        const int nSmearRounds = jerSmearingMode == JERSmearingMode::TruthToPseudoReco ? 10 : 1;
        // Freeze identity before the first response sort, including later replicas.
        for (size_t i = 0; i < recoJets.size(); ++i)
            recoJets[i].smearingIndex = static_cast<int>(i);

        for (int iIter = 0; iIter < nSmearRounds; ++iIter) {
            for (auto &jet : recoJets) {
                const double normal = fJERSmearingHelper->normalDeviate(
                    jet.recoPt, jet.recoEta, eventRho, run, lumi, evt,
                    iIter * static_cast<int>(recoJets.size()) + jet.smearingIndex);
                cacheRecoJetSmearing(jet, *fJERSmearingHelper, jerSmearingMode,
                                    useEtaDependentJER, normal);
            }
            for (int iScale = 0; iScale < 9; ++iScale) {
                for (auto &recoJet : recoJets) {
                    const bool hasReference = recoJet.refPt > 0.;
                    // Retain at most the first ten diagnostic replicas; the
                    // official Hybrid/Stochastic modes execute only iIter=0.
                    if (iIter > 9) continue; 

                    if (!hasReference) continue;
                    if (iScale == 0) { // JER def no SF (x1.0)
                        hs.hRecoInclusiveJetJESDefNoSFPtEta->Fill(recoJet.jerMomenta[iScale] / recoJet.refPt, recoJet.refPt, recoJet.refEta, weight);
                    }
                    if (iScale == 1) { // JER def double SF (x2.0)
                        hs.hRecoInclusiveJetJESDefDoublePtEta->Fill(recoJet.jerMomenta[iScale] / recoJet.refPt, recoJet.refPt, recoJet.refEta, weight);
                    }
                    if (iScale == 2) { // JER def ninety SF (x0.9)
                        hs.hRecoInclusiveJetJESDefNinetyPtEta->Fill(recoJet.jerMomenta[iScale] / recoJet.refPt, recoJet.refPt, recoJet.refEta, weight);
                    }
                    if (iScale == 3) { // JER down
                        hs.hRecoInclusiveJetJESDownPtEta->Fill(recoJet.jerMomenta[iScale] / recoJet.refPt, recoJet.refPt, recoJet.refEta, weight);
                    }   
                    if (iScale == 4) { // JER def
                        hs.hRecoInclusiveJetJESDefPtEta->Fill(recoJet.jerMomenta[iScale] / recoJet.refPt, recoJet.refPt, recoJet.refEta, weight);
                    }
                    if (iScale == 5) { // JER up
                        hs.hRecoInclusiveJetJESUpPtEta->Fill(recoJet.jerMomenta[iScale] / recoJet.refPt, recoJet.refPt, recoJet.refEta, weight);
                    }
                } // for (const auto &recoJet : recoJets)

                if (iScale == 0) { // JER def no SF (x1.0)
                    fillRecoDijetSystematic([iScale](const RecoJet &jet) { return jet.jerMomenta[iScale]; },
                                            hs.hRecoDijetPtEtaCMArrJerDefNoSF);
                }
                else if (iScale == 1) { // JER def double SF (x2.0)
                    fillRecoDijetSystematic([iScale](const RecoJet &jet) { return jet.jerMomenta[iScale]; },
                                            hs.hRecoDijetPtEtaCMArrJerDefDoubleSF);
                }
                else if (iScale == 2) { // JER def ninety SF (x0.9)
                    fillRecoDijetSystematic([iScale](const RecoJet &jet) { return jet.jerMomenta[iScale]; },
                                            hs.hRecoDijetPtEtaCMArrJerDefNinetySF);
                }
                else if (iScale == 3) { // JER down
                    fillRecoDijetSystematic([iScale](const RecoJet &jet) { return jet.jerMomenta[iScale]; },
                                            hs.hRecoDijetPtEtaCMArrJerDown,
                                            hs.hRefDijetPtEtaCMArrJerDown);
                }
                else if (iScale == 4) { // JER def
                    fillRecoDijetSystematic([iScale](const RecoJet &jet) { return jet.jerMomenta[iScale]; },
                                            hs.hRecoDijetPtEtaCMArrJerDef,
                                            hs.hRefDijetPtEtaCMArrJerDef);

                    // For the first iteration, fill the nominal histograms with the default 
                    // JER smearing for unfolding purposes
                    if (iIter == 0) {
                        fillRecoDijetSystematic([iScale](const RecoJet &jet) { return jet.jerMomenta[iScale]; },
                                                hs.hRecoDijetPtEtaCMArrJerDefUnfold);
                        prepareUnfolding(isPp, isPbGoing, isMc, eventWeight, genJets, recoJets,
                                         hs.hGenDijetPtEtaCMVsRecoPtEtaCMArr,
                                         hs.hGenDijetPtEtaCMMissArr,
                                         hs.hRecoDijetPtEtaCMFakeArr,
                                         hs.hUnfoldingPairClassificationArr,
                                         hs.hGenDijetPtEtaCMVsRecoPtEtaCMControlledSampleArr,
                                         hs.hGenDijetPtEtaCMMissControlledSampleArr,
                                         hs.hRecoDijetPtEtaCMFakeControlledSampleArr,
                                         hs.hGenDijetPtEtaCMVsRecoPtEtaCMStudiedSampleArr,
                                         hs.hGenDijetPtEtaCMMissStudiedSampleArr,
                                         hs.hRecoDijetPtEtaCMFakeStudiedSampleArr, iScale,
                                         &hs.unfoldingPairs, &hs.unfoldingPairsControlled, &hs.unfoldingPairsStudied,
                                         &hs.unfoldingExtended, &hs.unfoldingExtendedControlled, &hs.unfoldingExtendedStudied,
                             &hs.unfoldingRegion, &hs.unfoldingRegionControlled, &hs.unfoldingRegionStudied);
                    }
                }
                else if (iScale == 5) { // JER up
                    fillRecoDijetSystematic([iScale](const RecoJet &jet) { return jet.jerMomenta[iScale]; },
                                            hs.hRecoDijetPtEtaCMArrJerUp,
                                            hs.hRefDijetPtEtaCMArrJerUp);
                }
                else if (iScale == 6) { // JER down with eta-dependent scaling
                    fillRecoDijetSystematic([iScale](const RecoJet &jet) { return jet.jerMomenta[iScale]; },
                                            hs.hRecoDijetPtEtaCMArrJerDownExtra);
                }
                else if (iScale == 7) { // JER default with eta-dependent scaling
                    fillRecoDijetSystematic([iScale](const RecoJet &jet) { return jet.jerMomenta[iScale]; },
                                            hs.hRecoDijetPtEtaCMArrJerDefExtra);
                    if (iIter == 0) {
                        fillRecoDijetSystematic([iScale](const RecoJet &jet) { return jet.jerMomenta[iScale]; },
                                                hs.hRecoDijetPtEtaCMArrJerDefExtraUnfold);
                        prepareUnfolding(isPp, isPbGoing, isMc, eventWeight, genJets, recoJets,
                                         hs.hGenDijetPtEtaCMVsRecoJerDefExtraPtEtaCMArr,
                                         hs.hGenDijetPtEtaCMMissJerDefExtraArr,
                                         hs.hRecoDijetPtEtaCMFakeJerDefExtraArr,
                                         hs.hUnfoldingPairClassificationJerDefExtraArr,
                                         nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, iScale,
                                         &hs.unfoldingPairsJerDefExtra, nullptr, nullptr,
                                         &hs.unfoldingExtendedJerDefExtra, &hs.unfoldingExtendedJerDefExtraControlled,
                             &hs.unfoldingExtendedJerDefExtraStudied,
                             &hs.unfoldingRegionJerDefExtra, &hs.unfoldingRegionJerDefExtraControlled,
                             &hs.unfoldingRegionJerDefExtraStudied);
                    }
                }
                else if (iScale == 8) { // JER up with eta-dependent scaling
                    fillRecoDijetSystematic([iScale](const RecoJet &jet) { return jet.jerMomenta[iScale]; },
                                            hs.hRecoDijetPtEtaCMArrJerUpExtra);
                }
            } // for (int iScale = 0; iScale < 9; ++iScale)
        } // for (int iIter = 0; iIter < nSmearRounds; ++iIter)

    } // if (isMc)
}

//________________
void processRefDijets(const bool isPp, const bool &isPbGoing, const bool &isMc, const float &weight,
                       std::vector<RecoJet> &recoJets, Histograms &hs) {

    // std::cout << "processRefDijets input parameters:" << std::endl;
    // std::cout << "  isPbGoing: " << (isPbGoing ? "true" : "false") << std::endl;
    // std::cout << "  isMc: " << (isMc ? "true" : "false") << std::endl;
    // std::cout << "  weight: " << weight << std::endl;
    // std::cout << "  recoJets.size(): " << recoJets.size() << std::endl;

    // Must be at least 2 jets to form a dijet system
    if (recoJets.size() < 2) return;

    // fillRefDijetSystematic:
    // - `getPt`: callable taking `const RecoJet&` and returning the pT value
    //   used for ordering and dijet pT calculations (float-like).
    // - Finds the two highest-pT jets without sorting the full collection.
    // - Applies pT (lead >= 50, sublead >= 40) and |Δφ| >= 2π/3 cuts, computes
    //   the dijet pT average using `getPt`, and fills the provided per-eta-cut
    //   corresponding reference-level 2D histograms.
    std::vector<RecoJet> refJetSortFallback;
    refJetSortFallback.reserve(recoJets.size());
    auto fillRefDijetSystematic = [&](auto getPt,
                                       std::unique_ptr<TH2D> *refFullArr) {
        const auto [leadingJetPtr, subleadingJetPtr] = selectLeadingTwo(recoJets, getPt, refJetSortFallback);
        const auto &leadingJetSyst = *leadingJetPtr;
        const auto &subleadingJetSyst = *subleadingJetPtr;
        // pT cuts for systematic variations (can be adjusted as needed)
        if (getPt(leadingJetSyst) < 50.f || getPt(subleadingJetSyst) < 40.f) return; 
        float systDphi = deltaPhi(leadingJetSyst.refPhi, subleadingJetSyst.refPhi);
        if (std::abs(systDphi) < TMath::TwoPi() / 3.) return;

        float systDijetPtAve = 0.5f * (getPt(leadingJetSyst) + getPt(subleadingJetSyst));
        float leadEtaCM = etaCM(leadingJetSyst.refEta, analysis_contract::kNominalEtaShift, isPbGoing, isMc, isPp);
        float subleadEtaCM = etaCM(subleadingJetSyst.refEta, analysis_contract::kNominalEtaShift, isPbGoing, isMc, isPp);
        float systDijetEtaCM = 0.5f * (leadEtaCM + subleadEtaCM);

        // Loop over eta cuts and fill the corresponding histograms
        for (int iCut{0}; iCut < nEtaCuts; ++iCut) {

            if (std::abs(leadEtaCM) > etaCuts[iCut] || std::abs(subleadEtaCM) > etaCuts[iCut]) continue;
            refFullArr[iCut]->Fill(systDijetPtAve, systDijetEtaCM, weight);
        } // for (int iCut{0}; iCut < nEtaCuts; ++iCut)
    };

    // RefSel is the matched-reference collection BEFORE configured reco ID
    // pruning (see processEvents order). It is not an independent inclusive
    // generator sample and should not be interpreted as a truth efficiency.
    // Fill nominal dijet histograms
    fillRefDijetSystematic([](const RecoJet &jet) { return jet.refPt; },
                           hs.hRefSelDijetPtEtaCMArr);
}

//________________
// Compare names once at startup. This intentionally does not resolve symlinks
// or identify hard links; the caller supplies distinct input/output locations.
void validateInputOutputPaths(const TString &input, const TString &output) {
    auto normalized = [](const TString &name) -> std::string {
        if (name.Contains("://")) return name.Data();
        TString expanded(name);
        if (gSystem->ExpandPathName(expanded)) {
            throw std::runtime_error("Cannot expand path: " + std::string(name.Data()));
        }
        return std::filesystem::absolute(expanded.Data()).lexically_normal().string();
    };
    const auto destination = normalized(output);
    auto check = [&](const TString &source) {
        if (normalized(source) == destination) {
            throw std::runtime_error("Output path matches input path: " + std::string(source.Data()));
        }
    };
    check(input);
    if (input.EndsWith(".root")) return;
    std::ifstream files(input.Data());
    std::string line;
    while (std::getline(files, line)) {
        std::istringstream fields(line);
        std::string file;
        fields >> file;
        if (!file.empty() && file[0] != '#') check(TString(file));
    }
}

// Check local destinations before processing; ROOT handles remote URL creation.
void validateOutputPath(const TString &name) {
    if (name.Contains("://")) return;
    TString expanded(name);
    if (gSystem->ExpandPathName(expanded)) {
        throw std::runtime_error("Cannot expand output path: " + std::string(name.Data()));
    }
    const std::string parent = gSystem->DirName(expanded.Data());
    void *directory = gSystem->OpenDirectory(parent.c_str());
    if (!directory) {
        throw std::runtime_error("Output directory does not exist or is inaccessible: " + parent);
    }
    gSystem->FreeDirectory(directory);
    if (gSystem->AccessPathName(parent.c_str(), kWritePermission)) {
        throw std::runtime_error("Output directory is not writable: " + parent);
    }
}

void writeOutput(TString &oFileName, Histograms &hs, const bool &isMc,
                 const JERSmearingMode jerSmearingMode,
                 const bool useEtaDependentJER) {

    std::cout << "Writing output to file: " << oFileName.Data();
    // Output file
    int compressionSetting = 208; // LZMA compression
    // TFile *fOut = TFile::Open( oFileName.Data(), "RECREATE", "", compressionSetting);
    auto fOut = std::unique_ptr<TFile>( TFile::Open( oFileName.Data(), "RECREATE", "", compressionSetting) );
    if (!fOut || fOut->IsZombie() || !fOut->IsWritable() || !fOut->cd()) {
        throw std::runtime_error("Cannot create writable ROOT output file: " + std::string(oFileName.Data()));
    }
    auto writeChecked = [&](auto &&object) {
        if (object.Write() <= 0 || fOut->TestBit(TFile::kWriteError)) {
            throw std::runtime_error("Failed writing ROOT object " + std::string(object.GetName()) +
                                     " to " + oFileName.Data());
        }
    };
    if (isMc) {
        const char *jerModeName = jerSmearingMode == JERSmearingMode::Hybrid
            ? "hybrid"
            : (jerSmearingMode == JERSmearingMode::Stochastic
                ? "stochastic"
                : "truth-to-pseudo-reco");
        writeChecked(TNamed("unfoldingExtendedContract",
               "v1: same-event global leading gen/reco pairs; no geometric matching; "
               "truth category 1=outside fiducial,2=fiducial; "
               "response axes=genPt,genEta,recoPt,recoEta,truthCategory; "
               "truth/miss axes=genPt,genEta,truthCategory; preserve coordinate flow bins"));
        writeChecked(TNamed("unfoldingRegionContract",
               "v1: extended response with control regions; same pair, weight, momenta and controlled/studied "
               "routing as unfoldingExtended; region (analysis_contract::dijetRegion, same |eta_CM| and dphi as "
               "the signal region): 0 none, 1 signal (lead>=50,sub>=40), 2 lead>=50 & 35<=sub<40, "
               "3 lead>=50 & 30<=sub<35, 4 40<=lead<50 & sub>=35, 5 40<=lead<50 & 30<=sub<35; "
               "response axes=genPt,genEta,genRegion(0..5),recoPt,recoEta,recoRegion(1..5); "
               "truth/miss axes=genPt,genEta,genRegion; measured/fake=recoPt,recoEta,recoRegion; "
               "no smeared-gen counterpart"));
        writeChecked(TNamed("jerSmearingMode", jerModeName));
        writeChecked(TNamed("useEtaDependentJER", useEtaDependentJER ? "true" : "false"));
        if (gSmearedGenModel) {
            writeChecked(TNamed("unfoldingExtendedSmearedGenContract", gSmearedGenContract.c_str()));
        }
        if (!gJesJerParametrisationProvenance.empty()) {
            writeChecked(TNamed("jesJerParametrisation", gJesJerParametrisationProvenance.c_str()));
        }
    }

    //
    // Event level histograms
    //
    writeChecked(*hs.hVzRaw);
    writeChecked(*hs.hPtHatUnweighted);
    writeChecked(*hs.hPtHat);
    writeChecked(*hs.hVzUnweighted);
    writeChecked(*hs.hVz);

    //
    // Gen level histograms
    //
    if (isMc) {
        // Event histograms
        writeChecked(*hs.hGenDijetPtAveOverPtHatVsPtHat);
        writeChecked(*hs.hGenDijetPtAveOverPtHatVsPtHatPass);
        writeChecked(*hs.hGenLeadJetPtOverPtHatVsPtHat);
        writeChecked(*hs.hGenLeadJetPtOverPtHatVsPtHatPass);
        writeChecked(*hs.hRecoDijetPtAveOverPtHatVsPtHat);
        writeChecked(*hs.hRecoDijetPtAveOverPtHatVsPtHatPass);
        writeChecked(*hs.hRecoLeadJetPtOverPtHatVsPtHat);
        writeChecked(*hs.hRecoLeadJetPtOverPtHatVsPtHatPass);

        // Gen jets
        writeChecked(*hs.hGenInclusiveJetPtEtaLabUnflippedUnweighted);
        writeChecked(*hs.hGenInclusiveJetPtEtaLabUnflipped);
        writeChecked(*hs.hGenInclusiveJetPtEtaLab);
        writeChecked(*hs.hGenInclusiveJetPtEtaCM);
        writeChecked(*hs.hGenInclusiveJetJESSmearedJesPtEta);
        writeChecked(*hs.hGenInclusiveJetSmearedJesPtEtaLabUnflipped);
        writeChecked(*hs.hGenInclusiveJetSmearedJesPtEtaLab);
        writeChecked(*hs.hGenInclusiveJetSmearedJesPtEtaCM);
        for (int iShift = 0; iShift < nEtaShifts; ++iShift) {
            writeChecked(*hs.hGenInclusiveJetEtaCMShiftedUnweighted[iShift]);
            writeChecked(*hs.hGenInclusiveJetEtaCMShifted[iShift]);
        }
        writeChecked(*hs.hGenInclusiveJetPtEtaStdBins);
        writeChecked(*hs.hGenInclusiveJetPtPtHat);

        // Gen dijets
        writeChecked(*hs.hGenDijetPtAve);
        for (int iShift = 0; iShift < nEtaShifts; ++iShift) {
            writeChecked(*hs.hGenDijetEtaCMShiftedUnweighted[iShift]);
            writeChecked(*hs.hGenDijetEtaCMShifted[iShift]);
        }

        writeChecked(*hs.hGenDijetPtEtaLabUnflipped);
        writeChecked(*hs.hGenDijetPtEtaLab);
        writeChecked(*hs.hGenDijetPtEtaCM);

        for (int iCut{0}; iCut < nEtaCuts; ++iCut) {
            writeChecked(*hs.hGenDijetPtEtaLabArr[iCut]);
            writeChecked(*hs.hGenDijetPtEtaCMArr[iCut]);
            writeChecked(*hs.hGenDijetPtEtaCMXPbArr[iCut]);
            writeChecked(*hs.hGenDijetPtEtaCMXpArr[iCut]);
            writeChecked(*hs.hGenDijetPtEtaCMXPbOverXpArr[iCut]);
            writeChecked(*hs.hGenDijetPtEtaCMControlledSampleArr[iCut]);
            writeChecked(*hs.hGenDijetPtEtaCMStudiedSampleArr[iCut]);
#ifdef DO_MIXED_PRIOR
            writeChecked(*hs.hGenDijetPtEtaCMMixedPriorArr[iCut]);
#endif

            // Smearing studies
            writeChecked(*hs.hGenDijetDefPtEtaCMArr[iCut]);
            writeChecked(*hs.hGenDijetDefExtraPtEtaCMArr[iCut]);
            writeChecked(*hs.hGenDijetDefDoublePtEtaCMArr[iCut]);
            writeChecked(*hs.hGenDijetDefNinetyPtEtaCMArr[iCut]);

            for (auto *extended : {&hs.unfoldingExtended, &hs.unfoldingExtendedJerDefExtra,
                                   &hs.unfoldingExtendedControlled, &hs.unfoldingExtendedStudied,
                                   &hs.unfoldingExtendedJerDefExtraControlled,
                                   &hs.unfoldingExtendedJerDefExtraStudied}) {
                writeChecked(*extended->response[iCut]);
                writeChecked(*extended->truth[iCut]);
                writeChecked(*extended->matchedTruth[iCut]);
                writeChecked(*extended->miss[iCut]);
                writeChecked(*extended->measured[iCut]);
                writeChecked(*extended->matchedMeasured[iCut]);
                writeChecked(*extended->fake[iCut]);
            }

            for (auto *region : {&hs.unfoldingRegion, &hs.unfoldingRegionJerDefExtra,
                                 &hs.unfoldingRegionControlled, &hs.unfoldingRegionStudied,
                                 &hs.unfoldingRegionJerDefExtraControlled,
                                 &hs.unfoldingRegionJerDefExtraStudied}) {
                writeChecked(*region->response[iCut]);
                writeChecked(*region->truth[iCut]);
                writeChecked(*region->miss[iCut]);
                writeChecked(*region->measured[iCut]);
                writeChecked(*region->fake[iCut]);
            }

            if (gSmearedGenModel) {
                for (auto *extended : {&hs.unfoldingExtendedSmearedGen, &hs.unfoldingExtendedSmearedGenControlled,
                                       &hs.unfoldingExtendedSmearedGenStudied}) {
                    writeChecked(*extended->response[iCut]);
                    writeChecked(*extended->truth[iCut]);
                    writeChecked(*extended->matchedTruth[iCut]);
                    writeChecked(*extended->miss[iCut]);
                    writeChecked(*extended->measured[iCut]);
                    writeChecked(*extended->matchedMeasured[iCut]);
                    writeChecked(*extended->fake[iCut]);
                }
            }

            for (auto *pairs : {&hs.unfoldingPairs, &hs.unfoldingPairsJerDefExtra,
                                &hs.unfoldingPairsControlled, &hs.unfoldingPairsStudied}) {
                writeChecked(*pairs->hRecoDijetPtEtaCMMatchedGenSelected[iCut]);
                writeChecked(*pairs->hRecoDijetPtEtaCMMatchedGenFound[iCut]);
                writeChecked(*pairs->hGenDijetPtEtaCMSelectedRecoFound[iCut]);
                writeChecked(*pairs->hGenDijetPtEtaCMSelectedRecoNotFound[iCut]);
                writeChecked(*pairs->hGenDijetPtEtaCMMatchedRecoSelected[iCut]);
                writeChecked(*pairs->hRecoDijetPtEtaCMSelectedGenNotFound[iCut]);
            }

            // Response matrix 
            writeChecked(*hs.hGenDijetPtEtaCMVsRecoPtEtaCMArr[iCut]);
            writeChecked(*hs.hGenDijetPtEtaCMVsRecoPtEtaCMControlledSampleArr[iCut]);
            writeChecked(*hs.hGenDijetPtEtaCMVsRecoPtEtaCMStudiedSampleArr[iCut]);
            // hs.hRefDijetPtEtaCMVsRecoPtEtaCMArr[iCut]->Write();
            writeChecked(*hs.hGenDijetPtEtaCMMissArr[iCut]);
            writeChecked(*hs.hGenDijetPtEtaCMMissControlledSampleArr[iCut]);
            writeChecked(*hs.hGenDijetPtEtaCMMissStudiedSampleArr[iCut]);
            writeChecked(*hs.hRecoDijetPtEtaCMFakeArr[iCut]);
            writeChecked(*hs.hRecoDijetPtEtaCMFakeControlledSampleArr[iCut]);
            writeChecked(*hs.hRecoDijetPtEtaCMFakeStudiedSampleArr[iCut]);
            writeChecked(*hs.hGenDijetPtEtaCMVsRecoJerDefExtraPtEtaCMArr[iCut]);
            writeChecked(*hs.hGenDijetPtEtaCMMissJerDefExtraArr[iCut]);
            writeChecked(*hs.hRecoDijetPtEtaCMFakeJerDefExtraArr[iCut]);
            writeChecked(*hs.hUnfoldingPairClassificationArr[iCut]);
            writeChecked(*hs.hUnfoldingPairClassificationJerDefExtraArr[iCut]);
        }

        writeChecked(*hs.hGenInclusiveJetJESDefPtEta);
        writeChecked(*hs.hGenInclusiveJetJESDefExtraPtEta);
        writeChecked(*hs.hGenInclusiveJetJESDefDoublePtEta);
        writeChecked(*hs.hGenInclusiveJetJESDefNinetyPtEta);

        writeChecked(*hs.hGenInclusiveJetDefPtEtaFlipped);
        writeChecked(*hs.hGenInclusiveJetDefExtraPtEtaFlipped);
        writeChecked(*hs.hGenInclusiveJetDefDoublePtEtaFlipped);
        writeChecked(*hs.hGenInclusiveJetDefNinetyPtEtaFlipped);

        //
        // Ref level histograms
        //
        
        // Ref jets
        writeChecked(*hs.hRefInclusiveJetNoSelPtEtaLabUnflipped);
        writeChecked(*hs.hRefInclusiveJetNoSelPtEtaLab);
        writeChecked(*hs.hRefInclusiveJetNoSelPtEtaCM);
        writeChecked(*hs.hRefInclusiveJetTrkMaxPtEtaLabUnflipped);
        writeChecked(*hs.hRefInclusiveJetTrkMaxPtEtaLab);
        writeChecked(*hs.hRefInclusiveJetTrkMaxPtEtaCM);
        writeChecked(*hs.hRefInclusiveJetPtEtaLabUnflipped);
        writeChecked(*hs.hRefInclusiveJetPtEtaLab);
        writeChecked(*hs.hRefInclusiveJetPtEtaCM);
        writeChecked(*hs.hRefSelInclusiveJetNoSelPtEtaLabUnflipped);
        writeChecked(*hs.hRefSelInclusiveJetNoSelPtEtaLab);
        writeChecked(*hs.hRefSelInclusiveJetNoSelPtEtaCM);
        writeChecked(*hs.hRefSelInclusiveJetTrkMaxPtEtaLabUnflipped);
        writeChecked(*hs.hRefSelInclusiveJetTrkMaxPtEtaLab);
        writeChecked(*hs.hRefSelInclusiveJetTrkMaxPtEtaCM);
        writeChecked(*hs.hRefSelInclusiveJetPtEtaLabUnflipped);
        writeChecked(*hs.hRefSelInclusiveJetPtEtaLab);
        writeChecked(*hs.hRefSelInclusiveJetPtEtaCM);

        writeChecked(*hs.hRefInclusiveJetPtEtaStdBins);

        // Ref dijets
        writeChecked(*hs.hRefDijetPtEtaLabUnflipped);
        writeChecked(*hs.hRefDijetPtEtaLab);
        writeChecked(*hs.hRefDijetPtEtaCM);

        for (int iCut{0}; iCut < nEtaCuts; ++iCut) {

            //
            // Ref level histograms
            //
            writeChecked(*hs.hRefDijetPtEtaLabArr[iCut]);
            writeChecked(*hs.hRecoDijetPtEtaLabPointingResArr[iCut]);
            writeChecked(*hs.hRefDijetPtEtaLabPointingResArr[iCut]);
            writeChecked(*hs.hRefDijetPtEtaLabPointingResRefPtAveArr[iCut]);
            writeChecked(*hs.hRefDijetPtEtaCMArr[iCut]);
            writeChecked(*hs.hRefDijetPtEtaCMControlledSampleArr[iCut]);
            writeChecked(*hs.hRefDijetPtEtaCMStudiedSampleArr[iCut]);

            //
            // Ref-selected level histograms
            //
            writeChecked(*hs.hRefSelDijetPtEtaCMArr[iCut]);
        }

    } // if (isMc)

    //
    // Reco level histograms
    //
    
    // Reco jets
    writeChecked(*hs.hRecoInclusiveJetNoSelPtEtaLabUnflipped);
    writeChecked(*hs.hRecoInclusiveJetNoSelPtEtaLab);
    writeChecked(*hs.hRecoInclusiveJetNoSelPtRawEtaLab);
    writeChecked(*hs.hRecoInclusiveJetNoSelPtEtaCM);
    writeChecked(*hs.hRecoInclusiveJetNoSelPtRawEtaCM);
    writeChecked(*hs.hRecoInclusiveJetTrkMaxPtEtaLabUnflipped);
    writeChecked(*hs.hRecoInclusiveJetTrkMaxPtEtaLab);
    writeChecked(*hs.hRecoInclusiveJetTrkMaxPtRawEtaLab);
    writeChecked(*hs.hRecoInclusiveJetTrkMaxPtEtaCM);
    writeChecked(*hs.hRecoInclusiveJetTrkMaxPtRawEtaCM);
    writeChecked(*hs.hRecoInclusiveJetPtEtaLabUnflippedUnweighted);
    writeChecked(*hs.hRecoInclusiveJetPtEtaLabUnflipped);
    writeChecked(*hs.hRecoInclusiveJetPtEtaLab);
    writeChecked(*hs.hRecoInclusiveJetPtRawEtaLab);
    writeChecked(*hs.hRecoInclusiveJetPtEtaCM);
    writeChecked(*hs.hRecoInclusiveJetPtRawEtaCM);

    // for (int iShift = 0; iShift < nEtaShifts; ++iShift) {
    //     hs.hRecoInclusiveJetEtaCMShiftedUnweighted[iShift]->Write();
    //     hs.hRecoInclusiveJetEtaCMShifted[iShift]->Write();
    // }
    writeChecked(*hs.hRecoInclusiveJetPtEtaStdBins);
    if (isMc) {
        writeChecked(*hs.hRecoInclusiveJetJESPtEta);
        writeChecked(*hs.hRecoInclusiveJetDeltaEtaRefPtEta);
        writeChecked(*hs.hRecoInclusiveJetDeltaPhiRefPtEta);
        if (hs.hGenInclusiveJetJESSmearedGenModelPtEta) writeChecked(*hs.hGenInclusiveJetJESSmearedGenModelPtEta);
        if (hs.hGenInclusiveJetDeltaEtaSmearedGenModelPtEta) writeChecked(*hs.hGenInclusiveJetDeltaEtaSmearedGenModelPtEta);
        if (hs.hGenInclusiveJetDeltaPhiSmearedGenModelPtEta) writeChecked(*hs.hGenInclusiveJetDeltaPhiSmearedGenModelPtEta);
        writeChecked(*hs.hRecoInclusiveJetPtEtaLabMatched);
        writeChecked(*hs.hRecoInclusiveJetPtEtaLabUnmatched);
        writeChecked(*hs.hRecoInclusiveJetJESDefNoSFPtEta);
        writeChecked(*hs.hRecoInclusiveJetJESDefDoublePtEta);
        writeChecked(*hs.hRecoInclusiveJetJESDefNinetyPtEta);
        writeChecked(*hs.hRecoInclusiveJetJESDefPtEta);
        writeChecked(*hs.hRecoInclusiveJetJESUpPtEta);
        writeChecked(*hs.hRecoInclusiveJetJESDownPtEta);
        writeChecked(*hs.hRecoInclusiveJetPtPtHat);
    }
    
    // Reco dijets
    writeChecked(*hs.hRecoDijetPtEtaLabUnflipped);
    writeChecked(*hs.hRecoDijetPtEtaLab);
    writeChecked(*hs.hRecoDijetPtEtaCM);
    if (!isMc) writeChecked(*hs.hRecoDijetPtEtaCMRegion);
    writeChecked(*hs.hRecoInclusiveJetRawPtEtaLabUnflipped);
    if (!isMc) {
        for (int iRun{0}; iRun < nDiagnosticRunHistograms; ++iRun) {
            writeChecked(*hs.hRecoDijetPtEtaCMRunArr[iRun]);
        }
    }

    for (int iCut{0}; iCut < nEtaCuts; ++iCut) {
        writeChecked(*hs.hRecoDijetPtEtaLabArr[iCut]);
        writeChecked(*hs.hRecoDijetPtEtaCMArr[iCut]);
        if (isMc) {
            writeChecked(*hs.hRecoDijetPtEtaCMControlledSampleArr[iCut]);
            writeChecked(*hs.hRecoDijetPtEtaCMStudiedSampleArr[iCut]);
            // Reco
            if (hs.hRecoDijetPtEtaCMArrJerDefNoSF[iCut]) writeChecked(*hs.hRecoDijetPtEtaCMArrJerDefNoSF[iCut]);
            if (hs.hRecoDijetPtEtaCMArrJerDefDoubleSF[iCut]) writeChecked(*hs.hRecoDijetPtEtaCMArrJerDefDoubleSF[iCut]);
            if (hs.hRecoDijetPtEtaCMArrJerDefNinetySF[iCut]) writeChecked(*hs.hRecoDijetPtEtaCMArrJerDefNinetySF[iCut]);
            if (hs.hRecoDijetPtEtaCMArrJerUp[iCut]) writeChecked(*hs.hRecoDijetPtEtaCMArrJerUp[iCut]);
            if (hs.hRecoDijetPtEtaCMArrJerDown[iCut]) writeChecked(*hs.hRecoDijetPtEtaCMArrJerDown[iCut]);
            if (hs.hRecoDijetPtEtaCMArrJerDef[iCut]) writeChecked(*hs.hRecoDijetPtEtaCMArrJerDef[iCut]);
            if (hs.hRecoDijetPtEtaCMArrJerDownExtra[iCut]) writeChecked(*hs.hRecoDijetPtEtaCMArrJerDownExtra[iCut]);
            if (hs.hRecoDijetPtEtaCMArrJerDefExtra[iCut]) writeChecked(*hs.hRecoDijetPtEtaCMArrJerDefExtra[iCut]);
            if (hs.hRecoDijetPtEtaCMArrJerUpExtra[iCut]) writeChecked(*hs.hRecoDijetPtEtaCMArrJerUpExtra[iCut]);
            if (hs.hRecoDijetPtEtaCMArrJerDefUnfold[iCut]) writeChecked(*hs.hRecoDijetPtEtaCMArrJerDefUnfold[iCut]);
            if (hs.hRecoDijetPtEtaCMJerDefUnfoldControlledSampleArr[iCut]) writeChecked(*hs.hRecoDijetPtEtaCMJerDefUnfoldControlledSampleArr[iCut]);
            if (hs.hRecoDijetPtEtaCMJerDefUnfoldStudiedSampleArr[iCut]) writeChecked(*hs.hRecoDijetPtEtaCMJerDefUnfoldStudiedSampleArr[iCut]);
            if (hs.hRecoDijetPtEtaCMArrJerDefExtraUnfold[iCut]) writeChecked(*hs.hRecoDijetPtEtaCMArrJerDefExtraUnfold[iCut]);
            // Ref
            if (hs.hRefDijetPtEtaCMArrJerUp[iCut]) writeChecked(*hs.hRefDijetPtEtaCMArrJerUp[iCut]);
            if (hs.hRefDijetPtEtaCMArrJerDown[iCut]) writeChecked(*hs.hRefDijetPtEtaCMArrJerDown[iCut]);
            if (hs.hRefDijetPtEtaCMArrJerDef[iCut]) writeChecked(*hs.hRefDijetPtEtaCMArrJerDef[iCut]);
            if (hs.hRecoDijetPtEtaCMPointingResArr[iCut]) writeChecked(*hs.hRecoDijetPtEtaCMPointingResArr[iCut]);
            if (hs.hRefDijetPtEtaCMPointingResArr[iCut]) writeChecked(*hs.hRefDijetPtEtaCMPointingResArr[iCut]);
            if (hs.hRefDijetPtEtaCMPointingResRefPtAveArr[iCut]) writeChecked(*hs.hRefDijetPtEtaCMPointingResRefPtAveArr[iCut]);
        }

        if (!isMc) {
            if (hs.hRecoDijetPtEtaCMArrJeuUp[iCut]) writeChecked(*hs.hRecoDijetPtEtaCMArrJeuUp[iCut]);
            if (hs.hRecoDijetPtEtaCMArrJeuDown[iCut]) writeChecked(*hs.hRecoDijetPtEtaCMArrJeuDown[iCut]);
        }
    }

    fOut->Flush();
    if (fOut->TestBit(TFile::kWriteError)) {
        throw std::runtime_error("Failed flushing ROOT output file: " + std::string(oFileName.Data()));
    }
    fOut->Close();
    if (fOut->TestBit(TFile::kWriteError)) {
        throw std::runtime_error("Failed closing ROOT output file: " + std::string(oFileName.Data()));
    }
    std::cout << GREEN << "\t[DONE]" << RESET << std::endl;
}

//________________
/// Smeared-gen extended response (pass 2: pT, eta, phi). Truth is the same global gen-leading
/// pair, weight and controlled/studied flag as the nominal extended response
/// (prepareUnfolding::fillExtended); genJets is already sorted by pT. Each of
/// kSmearedGenReplicas replicas keeps every gen jet with the model efficiency, draws Delta eta
/// (truncated to |eta'| <= 3, the jet-ID range) and Delta phi from the model, draws its response R,
/// and applies the nominal hybrid JER smearing (jerMomenta[4]: Def SF and resolution at eta',
/// matched/unmatched branch via smearRecoMomentum, pT part of the match only) with R*pT as reco
/// and pT as ref. Model parameters use gen pT and gen eta. Passing replicas are grouped by measured bin and filled once
/// per bin with weight w*k/N (exact Sumw2 for same-event replicas in the native binning).
void fillSmearedGenResponse(const bool isPp, const bool isPbGoing, const bool isMc, const double weight,
                            const std::vector<GenJet> &genJets, Histograms &hs,
                            const JERSmearingHelper &jer, const bool useEtaDependentJER) {
    if (!gSmearedGenModel || !isMc || genJets.size() < 2) return;
    const SmearedGenModel &model = *gSmearedGenModel;
    const int nJets = static_cast<int>(genJets.size());

    // Truth: identical expressions (and float precision) to prepareUnfolding.
    const float genLeadingJetPt = genJets[0].pt;
    const float genSubleadingJetPt = genJets[1].pt;
    const float genLeadingJetEtaCM = etaCM(genJets[0].eta, analysis_contract::kNominalEtaShift, isPbGoing, isMc, isPp);
    const float genSubleadingJetEtaCM = etaCM(genJets[1].eta, analysis_contract::kNominalEtaShift, isPbGoing, isMc, isPp);
    const float genDijetPtAve = 0.5 * (genLeadingJetPt + genSubleadingJetPt);
    const float genDijetEtaCM = 0.5 * (genLeadingJetEtaCM + genSubleadingJetEtaCM);
    const float genDijetDeltaPhi = deltaPhi(genJets[0].phi, genJets[1].phi);

    // Per-jet model parameters (gen pT, gen eta), computed once.
    std::vector<SmearedGenModel::JetParameters> parameters(nJets), etaParameters(nJets), phiParameters(nJets);
    std::vector<double> etaLow(nJets), etaHigh(nJets), phiLow(nJets), phiHigh(nJets);
    for (int i = 0; i < nJets; ++i) {
        parameters[i] = model.parameters(genJets[i].pt, genJets[i].eta);
        etaParameters[i] = model.angular(0, genJets[i].pt, genJets[i].eta, etaLow[i], etaHigh[i]);
        phiParameters[i] = model.angular(1, genJets[i].pt, genJets[i].eta, phiLow[i], phiHigh[i]);
    }
    auto uniform = [](double z) { return 0.5 * std::erfc(-z / std::sqrt(2.)); };

    // Reco pair per replica: (pass per cut, ptAve, etaCM)
    struct ReplicaPair { bool valid{false}; float ptAve{0.f}; float etaCM{0.f}; std::array<bool, nEtaCuts> pass{}; };
    std::array<ReplicaPair, kSmearedGenReplicas> replicas{};
    std::vector<float> smearedPt(nJets), smearedEta(nJets), smearedPhi(nJets), smearedEtaCM(nJets);
    std::vector<char> kept(nJets);
    const double replicaWeight = weight / kSmearedGenReplicas;
    for (int r = 0; r < kSmearedGenReplicas; ++r) {
        int nKept{0};
        for (int i = 0; i < nJets; ++i) {
            const auto &jet = genJets[i];
            const int round = r * nJets + i;
            kept[i] = 0;
            const double uEff = uniform(jer.normalDeviate(jet.pt, jet.eta, eventRho, run, lumi, evt,
                                                          kSmearedGenEfficiencyRound + round));
            if (!(uEff < parameters[i].eff)) continue;
            // Gen eta beyond the jet-ID reach (|eta| > 3.4): no reconstructable eta' exists.
            if (!(etaLow[i] < etaHigh[i])) continue;
            const double uEta = uniform(jer.normalDeviate(jet.pt, jet.eta, eventRho, run, lumi, evt,
                                                          kSmearedGenEtaRound + round));
            const double dEta = SmearedGenModel::sampleR(uEta, etaParameters[i], etaLow[i], etaHigh[i]);
            const double uPhi = uniform(jer.normalDeviate(jet.pt, jet.eta, eventRho, run, lumi, evt,
                                                          kSmearedGenPhiRound + round));
            const double dPhi = SmearedGenModel::sampleR(uPhi, phiParameters[i], phiLow[i], phiHigh[i]);
            smearedEta[i] = static_cast<float>(jet.eta + dEta);
            smearedPhi[i] = static_cast<float>(std::remainder(static_cast<double>(jet.phi) + dPhi, TMath::TwoPi()));
            smearedEtaCM[i] = etaCM(smearedEta[i], analysis_contract::kNominalEtaShift, isPbGoing, isMc, isPp);
            const double uResponse = uniform(jer.normalDeviate(jet.pt, jet.eta, eventRho, run, lumi, evt,
                                                               kSmearedGenResponseRound + round));
            const double response = SmearedGenModel::sampleR(uResponse, parameters[i]);
            const float rawPt = static_cast<float>(response * jet.pt);
            // As cacheRecoJetSmearing for jerMomenta[4]: resolution and SF at the (pseudo-)reco eta.
            const double resolution = jer.resolution(rawPt, smearedEta[i], useEtaDependentJER);
            const double scaleFactor = jer.JERScaleFactorSystematics(smearedEta[i], 0);
            const bool goodMatch = std::abs(rawPt - jet.pt) < 3.0 * resolution * rawPt;
            const double normal = jer.normalDeviate(jet.pt, jet.eta, eventRho, run, lumi, evt,
                                                    kSmearedGenStochasticRound + round);
            smearedPt[i] = jer.smearRecoMomentum(rawPt, jet.pt, smearedEta[i], scaleFactor, useEtaDependentJER,
                                                 JERSmearingMode::Hybrid, goodMatch, normal);
            kept[i] = 1;
            ++nKept;
            if (hs.hGenInclusiveJetJESSmearedGenModelPtEta)
                hs.hGenInclusiveJetJESSmearedGenModelPtEta->Fill(smearedPt[i] / jet.pt, jet.pt, jet.eta, replicaWeight);
            if (hs.hGenInclusiveJetDeltaEtaSmearedGenModelPtEta)
                hs.hGenInclusiveJetDeltaEtaSmearedGenModelPtEta->Fill(dEta, jet.pt, jet.eta, replicaWeight);
            if (hs.hGenInclusiveJetDeltaPhiSmearedGenModelPtEta)
                hs.hGenInclusiveJetDeltaPhiSmearedGenModelPtEta->Fill(
                    std::remainder(static_cast<double>(smearedPhi[i]) - static_cast<double>(jet.phi), TMath::TwoPi()),
                    jet.pt, jet.eta, replicaWeight);
        }
        if (nKept < 2) continue;
        // Leading two kept pseudo-jets by smeared pT; ties resolved by the lower index (gen order).
        int lead = -1, sub = -1;
        for (int i = 0; i < nJets; ++i) {
            if (!kept[i]) continue;
            if (lead < 0 || smearedPt[i] > smearedPt[lead]) { sub = lead; lead = i; }
            else if (sub < 0 || smearedPt[i] > smearedPt[sub]) { sub = i; }
        }
        auto &pair = replicas[r];
        pair.valid = true;
        pair.ptAve = 0.5 * (smearedPt[lead] + smearedPt[sub]);
        pair.etaCM = 0.5 * (smearedEtaCM[lead] + smearedEtaCM[sub]);
        const float dphi = deltaPhi(smearedPhi[lead], smearedPhi[sub]);
        for (int iCut = 0; iCut < nEtaCuts; ++iCut) {
            pair.pass[iCut] = analysis_contract::passesDijetSelection(
                smearedPt[lead], smearedPt[sub], smearedEtaCM[lead], smearedEtaCM[sub], dphi, etaCuts[iCut]);
        }
    }

    for (int iCut = 0; iCut < nEtaCuts; ++iCut) {
        const bool genPairPass = analysis_contract::passesDijetSelection(
            genLeadingJetPt, genSubleadingJetPt, genLeadingJetEtaCM, genSubleadingJetEtaCM,
            genDijetDeltaPhi, etaCuts[iCut]);
        const double truthPoint[3] = {genDijetPtAve, genDijetEtaCM, genPairPass ? 2. : 1.};
        // Group passing replicas by measured bin (identical binning to the response reco axes).
        std::vector<std::pair<int, int>> binCount;   // (global bin, k)
        std::vector<std::pair<float, float>> binPoint;
        int nPass{0};
        const TH2D *binning = hs.unfoldingExtendedSmearedGen.measured[iCut].get();
        for (const auto &pair : replicas) {
            if (!pair.valid || !pair.pass[iCut]) continue;
            ++nPass;
            const int bin = binning->FindFixBin(pair.ptAve, pair.etaCM);
            auto found = std::find_if(binCount.begin(), binCount.end(), [bin](const auto &e) { return e.first == bin; });
            if (found == binCount.end()) { binCount.emplace_back(bin, 1); binPoint.emplace_back(pair.ptAve, pair.etaCM); }
            else ++found->second;
        }
        auto fill = [&](ExtendedUnfoldingHistograms &extended) {
            extended.truth[iCut]->Fill(truthPoint, weight);
            for (size_t b = 0; b < binCount.size(); ++b) {
                const double w = weight * binCount[b].second / kSmearedGenReplicas;
                const double responsePoint[5] = {genDijetPtAve, genDijetEtaCM, binPoint[b].first, binPoint[b].second, truthPoint[2]};
                extended.response[iCut]->Fill(responsePoint, w);
                extended.matchedMeasured[iCut]->Fill(binPoint[b].first, binPoint[b].second, w);
                extended.measured[iCut]->Fill(binPoint[b].first, binPoint[b].second, w);
            }
            if (nPass > 0) extended.matchedTruth[iCut]->Fill(truthPoint, weight * nPass / kSmearedGenReplicas);
            if (nPass < kSmearedGenReplicas)
                extended.miss[iCut]->Fill(truthPoint, weight * (kSmearedGenReplicas - nPass) / kSmearedGenReplicas);
        };
        fill(hs.unfoldingExtendedSmearedGen);
        fill(isFillControlledSample ? hs.unfoldingExtendedSmearedGenControlled : hs.unfoldingExtendedSmearedGenStudied);
    }
}

//________________
void processEvents(const bool isPp, const bool &isPbGoing, const bool &isMc, const bool &isPythia, TChain &mainTree,
                   JetCorrector &jec, JetUncertainty &jeu,
                   Histograms &hs,
                   const int &triggerId, const int &jetSelectionMethod,
                   const int &vertexFilterSelection,
                   const JERSmearingMode jerSmearingMode,
                   const bool useEtaDependentJER) {

    std::cout << "Start event processing..." << std::endl;

    // Vz weight function for MC: pol8 fit of the MC/Data ratio of normalized
    // minimum-bias vz shapes, specific to generator and beam direction. The
    // event weight divides by it (vzMcWeight). Data events never use it.
    auto fVzWeight = std::make_unique<TF1>("fVzWeight", "pol8", -15.1, 15.1);
    fVzWeight->SetParameter(0, 1.);  // unit function (unused) for data
    if (isMc) {
        const VzWeightParameters vzParameters = vzWeightParameters(isPp, isPythia, isPbGoing);
        fVzWeight->SetParameters(vzParameters.pol8.data());
        std::cout << "Vz weight function: " << vzParameters.label << ", pol8 parameters:";
        for (double value : vzParameters.pol8) std::cout << Form(" %.17g", value);
        std::cout << std::endl;
    }

    // JER smearing helper for calculating the smearing factor based on eta and pT
    auto fJerSmearingHelper = std::make_unique<JERSmearingHelper>();

    // MC JES/JER: per-sample factorised parametrisation derived in 02_mc_jet_JES_JER.ipynb
    // (hist_analysis/python/jes_jer_eta.py). It replaces the former built-in base TF1 and
    // gaus+gaus+pol2 eta factors (see git history) for all MC samples.
    std::string jesJerParametrisationPath{"none (data)"};
    if (isMc) {
        const std::string sample = isPp ? std::string("pythia_cp5_pp")
                                        : std::string(isPythia ? "pythia_" : "embedding_") + (isPbGoing ? "Pbgoing" : "pgoing");
        jesJerParametrisationPath = "aux_files/pPb_8160/smeared_gen/jesJerEta_" + sample + ".root";
        fJerSmearingHelper->setParametrisation(std::make_unique<JESJERParametrisation>(jesJerParametrisationPath));
        gJesJerParametrisationProvenance = jesJerParametrisationPath + "; " +
            fJerSmearingHelper->parametrisation()->version() + "; input md5 " +
            fJerSmearingHelper->parametrisation()->inputMd5();
        std::cout << "JES/JER parametrisation: " << gJesJerParametrisationProvenance << std::endl;
    }

    // auto fJERSmearVsEtaFunc = std::make_unique<TF1>("fJERSmearVsEtaFunc", "gaus(0) + gaus(3) + pol2(6)", -2.6, 2.6);
    // fJERSmearVsEtaFunc->SetParameters(0.280798, -1.42826, 0.240604, 0.350327, 1.41888, 0.260303, 1.00702, -0.0255149, -0.032875);

    int nEventsProcessed{0};
    int nGoodEvents{0};
    bool isGenOverweight{false};
    bool isRecoOverweight{false};
    double weight{1.};

    // Vectors to hold gen and reco jets collections in the current event
    std::vector<GenJet> genJets{};
    std::vector<RecoJet> recoJets{};

    int printEvery{100000};
    Long64_t nextPrintAt{printEvery};
    auto startTime = std::chrono::steady_clock::now();

    // ROOT fills fixed-size jet arrays during GetEntry.  Reject a chain whose
    // count branches can exceed their capacity before reading any event.
    auto validateJetCount = [&](const char *branchName) {
        const double minimum = mainTree.GetMinimum(branchName);
        const double maximum = mainTree.GetMaximum(branchName);
        if (!std::isfinite(minimum) || !std::isfinite(maximum) ||
            minimum < 0. || maximum > static_cast<double>(maxJets)) {
            throw std::runtime_error(Form(
                "Invalid %s range [%.0f, %.0f]; fixed jet-array capacity is %d",
                branchName, minimum, maximum, maxJets));
        }
        std::cout << Form("Validated %s range: [%.0f, %.0f] (capacity %d)\n",
                          branchName, minimum, maximum, maxJets);
    };
    validateJetCount("nref");
    if (isMc) validateJetCount("ngen");

    // Reproducible split within an invocation; restarting on multiple files
    // repeats the split sequence and changes its relation to event identity.
    Long64_t nEntries = mainTree.GetEntries();
    std::mt19937 sampleSplitGenerator(0x5eed1234u);
    std::bernoulli_distribution fillControlledSample(0.60);
    for (Long64_t iEntry = 0; iEntry < nEntries; ++iEntry) {

        if (isMc) {
            isFillControlledSample = fillControlledSample(sampleSplitGenerator);
        }

        const Long64_t bytesRead = mainTree.GetEntry(iEntry);
        if (bytesRead <= 0) {
            const TFile *currentFile = mainTree.GetFile();
            throw std::runtime_error(Form(
                "Failed to read chain entry %lld from tree %d, file %s",
                iEntry,
                mainTree.GetTreeNumber(),
                currentFile ? currentFile->GetName() : "<unknown>"));
        }
        nEventsProcessed++;
        Long64_t entriesPassed = iEntry + 1;
        if ((entriesPassed >= nextPrintAt) || (entriesPassed == nEntries)) {
            auto now = std::chrono::steady_clock::now();
            std::chrono::duration<double> elapsed = now - startTime;
            double elapsedSeconds = elapsed.count();
            double etaSeconds = 0.0;
            if (entriesPassed > 0 && entriesPassed < nEntries) {
                etaSeconds = elapsedSeconds * static_cast<double>(nEntries - entriesPassed) / static_cast<double>(entriesPassed);
            }

            Long64_t elapsedTotalSeconds = static_cast<Long64_t>(std::llround(elapsedSeconds));
            Long64_t elapsedMinutes = elapsedTotalSeconds / 60;
            Long64_t elapsedRemainingSeconds = elapsedTotalSeconds % 60;

            Long64_t etaTotalSeconds = static_cast<Long64_t>(std::llround(etaSeconds));
            Long64_t etaMinutes = etaTotalSeconds / 60;
            Long64_t etaRemainingSeconds = etaTotalSeconds % 60;

            std::cout << Form("Processed %lld / %lld entries | elapsed %lldm:%llds | ETA %lldm:%llds",
                              entriesPassed, nEntries,
                              elapsedMinutes, elapsedRemainingSeconds,
                              etaMinutes, etaRemainingSeconds) << std::endl;

            nextPrintAt += printEvery;
        }

        // P05: unlike etaLab/etaCM this legacy vz transform has no pp guard.
        // pp uses an even |vz| cut and stored weights, so selection is unchanged,
        // but its signed vertex diagnostics still depend on isPbGoing.
        // Flip vz to properly account for the p-going and Pb-going directions
        // in data and MC. Definition is proton beam going in +z direction
        if (isMc) {
            if (isPbGoing) vz = -vz; 
        }
        else {
            if (!isPbGoing) vz = -vz; 
        }

        hs.hVzRaw->Fill(vz, 1.);

        // std::cout << "\n========================================\n";
        // std::cout << Form("Event: %d ptHat = %.1f GeV, vz = %.2f cm", iEntry, ptHat, vz) << std::endl;
        // std::cout << Form("%.1f <= ptHat <= %.1f ? %s", ptHatRange[0], ptHatRange[1], 
        //                  (ptHat >= ptHatRange[0] && ptHat <= ptHatRange[1]) ? "true" : "false") << std::endl;
        // std::cout << Form("|vz| <= 15 cm ? %s", (std::abs(vz) <= 15.) ? "true" : "false") << std::endl;

        // Check the event is satisfies basic event selection
        if (!isGoodEvent(isPbGoing, isMc, triggerId, vertexFilterSelection, isPp)) continue;

        if ( isMc ) {
            weight = eventWeight(ptHat, vz, *fVzWeight, nEntries, isPp, inputEventWeight);
        }

        // Load reconstructed jets
        loadRecoJets(recoJets, jec, isMc);

        if (isMc) {
            // Load generated jets
            loadGenJets( genJets );
            // Fill histograms for overweight events and skip them
            fillOverweightHistograms(genJets, recoJets, weight, hs, isPythia, isGenOverweight, isRecoOverweight);
            if (isGenOverweight) continue;
            if (isRecoOverweight) continue;
        } // if ( isMc )

        nGoodEvents++;

        hs.hPtHatUnweighted->Fill(ptHat, 1.);
        hs.hPtHat->Fill(ptHat, weight);
        hs.hVzUnweighted->Fill(vz, 1.);
        hs.hVz->Fill(vz, weight);

        //
        // Gen level processing
        //
        if (isMc) {
            processGenJets(isPp, isPbGoing, isMc, weight, genJets, hs, ptHat, fJerSmearingHelper.get());
            processGenDijets(isPp, isPbGoing, isMc, weight, genJets, hs, fJerSmearingHelper.get());
            processRefDijets(isPp, isPbGoing, isMc, weight, recoJets, hs);
        }

        //
        // Reco level processing
        //
        processRecoJets(isPp, isPbGoing, isMc, weight, recoJets, hs, jeu, jetSelectionMethod, ptHat);
        processRecoDijets(isPp, isPbGoing, isMc, weight, recoJets, genJets, hs,
                          fJerSmearingHelper.get(), jerSmearingMode, useEtaDependentJER);
        if (isMc && gSmearedGenModel) {
            fillSmearedGenResponse(isPp, isPbGoing, isMc, weight, genJets, hs, *fJerSmearingHelper,
                                   useEtaDependentJER);
        }
    } // for (Long64_t iEntry = 0; iEntry < nEntries; ++iEntry)

    std::cout << Form("Processed %d events, of which %d passed selection.", nEventsProcessed, nGoodEvents) << std::endl;
}

//________________
/**
    List of input parameters for the analysis
    
    input: input file name (or file list)
    output: output file name
    mcType (default 2): 0 - data, 1 - embedding, 2 - pythia
    isPbGoingDir (default 1): 0 - p-going, 1 - Pb-going
    ptHatSample (default 50): pPb MC sample boundary; unused for pp
    triggerId (default 0): 0 - no trigger (or MB), 1 - jet60, 2 - jet80, 3 - jet100
    recoJetSelMethod (default 2): 0 - no selection, 1 - trkMaxPt/RawPt, 2 - jetIdTightLeptVeto, 3 - jetIdLoose
    vertexFilterSelection (default 0): 0 - dz1p0, 1 - Gplus, 2 - Vtx1
    collisionSystem (default pPb): pPb or pp; controls eta frames, MC branches, weights, and event cuts
    jerSmearingMode (default 0): 0 - CMS hybrid, 1 - CMS stochastic, 2 - truth-to-pseudo-reco diagnostic
    useEtaDependentJER (default 0): 0 - central pT-dependent resolution, 1 - multiply by the fitted eta shape
    residualMode (default 2): data only, 0 - none, 1 - old, 2 - new residual
*/
#if defined(__CINT__) || defined(__CLING__)
void processForestSimple( const char* input = "", const char* output = "", 
                          int mcType = 2, int isPbGoingDir = 1, int ptHatSample = 50,
                          int triggerId = 0, int recoJetSelMethod = 2,
                          int vertexFilterSelection = 0, const char* collisionSystem = "pPb",
                          int jerSmearingMode = 0, int useEtaDependentJER = 0, int residualMode = 2,
                          const char* smearedGenModel = "" ) {

    const char *path2auxFiles = "./aux_files/pPb_8160";
#else
int main(int argc, char* argv[]) {

    const char* input = "";
    const char* output = "";
    int mcType = {2};
    int isPbGoingDir = {1};
    int ptHatSample = {50};
    int triggerId = {0};
    int recoJetSelMethod = {2};
    int vertexFilterSelection = {0};
    const char* collisionSystem = "pPb";
    int jerSmearingMode = {0};
    int useEtaDependentJER = {0};
    int residualMode = {2};
    const char* smearedGenModel = "";

    if (argc < 9 || argc > 14) {
        std::cerr << RED << "Incorrect number of input parameters. Terminating." << RESET << std::endl;
        usage();
    }

    input = argv[1];
    output = argv[2];
    mcType = std::atoi(argv[3]); 
    isPbGoingDir = std::atoi(argv[4]);
    ptHatSample = std::atoi(argv[5]);
    triggerId = std::atoi(argv[6]);
    recoJetSelMethod = std::atoi(argv[7]);
    vertexFilterSelection = std::atoi(argv[8]);
    if (argc == 10) collisionSystem = argv[9];
    if (argc >= 11) {
        collisionSystem = argv[9];
        jerSmearingMode = std::atoi(argv[10]);
    }
    if (argc >= 12) useEtaDependentJER = std::atoi(argv[11]);

    if (argc >= 13) {
        const std::string value(argv[12]);
        if (value != "0" && value != "1" && value != "2") {
            std::cerr << RED << "Invalid residualMode. Must be 0 (none), 1 (old), or 2 (new)." << RESET << std::endl;
            usage();
        }
        residualMode = std::atoi(argv[12]);
    }
    if (argc == 14) smearedGenModel = argv[13];

    const char *path2auxFiles = "./aux_files/pPb_8160";
#endif

    try {
    if (collisionSystem == nullptr ||
        (std::string(collisionSystem) != "pPb" && std::string(collisionSystem) != "pp")) {
        std::cerr << RED << "Invalid collisionSystem. Must be pPb or pp." << RESET << std::endl;
        usage();
    }
    const bool isPp = std::string(collisionSystem) == "pp";

    // Validate input parameters
    if (mcType < 0 || mcType > 2) {
        std::cerr << RED << "Invalid mcType parameter. Must be 0 (data), 1 (embedding), or 2 (pythia). Terminating." << RESET << std::endl;
        usage();
    }
    if (isPbGoingDir < 0 || isPbGoingDir > 1) {
        std::cerr << RED << "Invalid isPbGoingDir parameter. Must be 0 (p-going) or 1 (Pb-going). Terminating." << RESET << std::endl;
        usage();
    }
    if (triggerId < 0 || triggerId > 3) {
        std::cerr << RED << "Invalid triggerId parameter. Must be 0 (no trigger/MB), 1 (jet60), 2 (jet80), or 3 (jet100). Terminating." << RESET << std::endl;
        usage();
    }
    if (recoJetSelMethod < 0 || recoJetSelMethod > 3) {
        std::cerr << RED << "Invalid recoJetSelMethod parameter. Must be 0 (no selection), 1 (trkMaxPt/RawPt), 2 (jetIdTightLeptVeto), or 3 (jetIdLoose). Terminating." << RESET << std::endl;
        usage();
    }
    if (vertexFilterSelection < 0 || vertexFilterSelection > 2) {
        std::cerr << RED << "Invalid vertexFilterSelection parameter. Must be 0 (dz1p0), 1 (Gplus), or 2 (Vtx1). Terminating." << RESET << std::endl;
        usage();
    }
    if (jerSmearingMode < 0 || jerSmearingMode > 2) {
        std::cerr << RED << "Invalid jerSmearingMode. Must be 0 (hybrid), 1 (stochastic), or 2 (truth-to-pseudo-reco)." << RESET << std::endl;
        usage();
    }
    if (useEtaDependentJER < 0 || useEtaDependentJER > 1) {
        std::cerr << RED << "Invalid useEtaDependentJER. Must be 0 or 1." << RESET << std::endl;
        usage();
    }

    if (residualMode < 0 || residualMode > 2) {
        std::cerr << RED << "Invalid residualMode. Must be 0 (none), 1 (old), or 2 (new)." << RESET << std::endl;
        usage();
    }

    bool isMc = (mcType != 0);
    bool isPythia = ((mcType != 0) && (mcType == 2));
    // Select by sample type, not the Boolean MC flag. Standalone PYTHIA
    // (including pp MC) uses the direction-specific pPb Unembedded payload.
    bool isEmbedding = (mcType == 1);
    bool isPbGoing = (isPbGoingDir == 1);

    // Define the standard eta bins for L2L3 corrections
    TString generator = isPythia ? "pythia" : "embedding";
    TString tag = isPythia ? "unembedded" : "embedded";
    TString directionStr = isPbGoing ? "Pbgoing" : "pgoing";

    std::vector< std::string > fJECFileNames;
    std::string fJEUFileName;

    // The correction family is selected by MC/direction, not collisionSystem:
    // pp currently reuses these pPb calibrations (P05). A pp physics comparison
    // requires establishing that this is the intended calibration convention.
    if (isMc) {
        if (isPbGoingDir) {
            if (isEmbedding) {
                // PYTHIA+EPOS (embedding)
                fJECFileNames.push_back( Form("%s/JEC/Autumn16_HI_pPb_Pbgoing_Embedded_MC_L2Relative_AK4PF.txt", path2auxFiles) );
            }
            else {
                // PYTHIA
                fJECFileNames.push_back( Form("%s/JEC/Autumn16_HI_pPb_Pbgoing_Unembedded_MC_L2Relative_AK4PF.txt", path2auxFiles) );
            }
        }
        else {
            if (isEmbedding) {
                // PYTHIA+EPOS (embedding)
                fJECFileNames.push_back( Form("%s/JEC/Autumn16_HI_pPb_pgoing_Embedded_MC_L2Relative_AK4PF.txt", path2auxFiles) );
            }
            else {
                // PYTHIA
                fJECFileNames.push_back( Form("%s/JEC/Autumn16_HI_pPb_pgoing_Unembedded_MC_L2Relative_AK4PF.txt", path2auxFiles) );
            }
        }
    }
    else {
        if (isPbGoingDir) { // Remember to flip to p-going for data
            fJECFileNames.push_back( Form("%s/JEC/Autumn16_HI_pPb_pgoing_Embedded_MC_L2Relative_AK4PF.txt", path2auxFiles) );
        }
        else {
            fJECFileNames.push_back( Form("%s/JEC/Autumn16_HI_pPb_Pbgoing_Embedded_MC_L2Relative_AK4PF.txt", path2auxFiles) );
        }
        // Residuals apply after L2; mode 0 retains L2 without any residual.
        if (residualMode == 1) {
            fJECFileNames.push_back( Form("%s/JEC/Summer16_23Sep2016HV4_DATA_L2L3Residual_AK4PF.txt", path2auxFiles) );
        }
        else if (residualMode == 2) {
            fJECFileNames.push_back( Form("%s/JEC/Summer16_07Aug2017GH_V11_DATA_L2L3Residual_AK4PF.txt", path2auxFiles) );
        }
        
        // JEU (Jet Energy Uncertainty)
        fJEUFileName = Form("%s/JEC/Summer16_23Sep2016HV4_DATA_Uncertainty_AK4PF.txt", path2auxFiles);
    } // else


    // Set pT hat range for MC samples
    if (isMc && !isPp) setPtHatRange(ptHatSample);

    // Setup input filename
    TString fname;
    if (input == nullptr || input[0] == '\0') {
        fname = Form("~/cernbox/ana/pPb8160/%s/%s/forest/HiForestSkim_pPb_MC_pthat%d_%s_%s.root", 
                     generator.Data(), directionStr.Data(), ptHatSample, directionStr.Data(), tag.Data());
    }
    else {
        fname = input;
    }
 
    // Setup output filename
    TString oFileName;
    if (output == nullptr || output[0] == '\0') {
        const char *residualSuffix = !isMc && residualMode != 2
            ? (residualMode == 1 ? "_oldResiduals" : "_noResiduals") : "";
        oFileName = Form("macro/eta_shift/%s_%s_ptHat%d%s.root", generator.Data(), directionStr.Data(), ptHatSample, residualSuffix);
    }
    else {
        oFileName = output;
    }

    validateInputOutputPaths(fname, oFileName);
    validateOutputPath(oFileName);

    // Print code input parameters here
    std::cout << "Collision system: " << collisionSystem << std::endl;
    std::cout << "Code input parameters:" << std::endl;
    std::cout << "  generator: " << GREEN << generator.Data() << RESET << std::endl;
    std::cout << "  direction: " << GREEN << directionStr.Data() << RESET << std::endl;
    std::cout << "  tag: " << GREEN << tag.Data() << RESET << std::endl;
    std::cout << "  ptHatSample: " << GREEN << ptHatSample << RESET << std::endl;
    std::cout << "  isMc: " << GREEN << (isMc?"true":"false") << RESET << std::endl;
    std::cout << "  isPbGoing: " << GREEN << (isPbGoing?"true":"false") << RESET << std::endl;
    std::cout << "  mcType: " << GREEN << (mcType?"MC":"Data") << RESET << std::endl;
    std::cout << "  isPythia: " << GREEN << (isPythia?"true":"false") << RESET << std::endl;
    std::cout << "  input override: " << GREEN << (input?input:"(null)") << RESET << std::endl;
    std::cout << "  output override: " << GREEN << (output?output:"(null)") << RESET << std::endl;
    std::cout << "  triggerId: " << GREEN << triggerId << RESET << std::endl;
    std::cout << "  recoJetSelMethod: " << GREEN << recoJetSelMethod << RESET << std::endl;
    const std::array<const char *, 3> jerModeNames{"hybrid", "stochastic", "truth-to-pseudo-reco"};
    std::cout << "  JER smearing mode: " << GREEN << jerModeNames[jerSmearingMode] << RESET << std::endl;
    std::cout << "  JER eta dependence: " << GREEN << (useEtaDependentJER ? "enabled" : "disabled") << RESET << std::endl;
    std::cout << "  data residual mode: " << residualMode << (isMc ? " (ignored for MC)" : " (0=none, 1=old, 2=new)") << std::endl;
    std::cout << "  JEC files:" << std::endl;
    for (const auto &fn : fJECFileNames) std::cout << "    " << GREEN << fn.c_str() << RESET << std::endl;

    // TFile *f = TFile::Open( fname );
    auto mainTree = std::make_unique<TChain>("hltanalysis/HltTree");
    auto eventTree = std::make_unique<TChain>("hiEvtAnalyzer/HiTree");
    auto skimTree = std::make_unique<TChain>("skimanalysis/HltTree");
    auto jetTree = std::make_unique<TChain>("ak4PFJetAnalyzer/t");
    setupInput(fname, *mainTree, *eventTree, *skimTree, *jetTree, isMc, isPp);

    // Smeared-gen response model (optional; must be known before booking).
    {
        const std::string modelArgument = smearedGenModel ? smearedGenModel : "";
        if (!modelArgument.empty() && modelArgument != "none") {
            if (!isMc) {
                std::cout << "Smeared-gen model ignored: data input." << std::endl;
            }
            else if (recoJetSelMethod != 2) {
                std::cout << "NOTICE: smeared-gen response disabled for recoJetSelMethod " << recoJetSelMethod
                          << " (model derived for jet ID method 2); processing as without the model." << std::endl;
            }
            else {
                if (jerSmearingMode != 0) {
                    throw std::runtime_error("Smeared-gen response requires jerSmearingMode 0 (hybrid)");
                }
                const std::string sample = isPp ? std::string("pythia_cp5_pp")
                    : std::string(isPythia ? "pythia_" : "embedding_") + (isPbGoing ? "Pbgoing" : "pgoing");
                const std::string modelPath = modelArgument == "auto"
                    ? "aux_files/pPb_8160/smeared_gen/smearedGenModel_" + sample + ".root" : modelArgument;
                gSmearedGenModel = std::make_unique<SmearedGenModel>(modelPath);
                std::unique_ptr<TMD5> md5(TMD5::FileChecksum(modelPath.c_str()));
                gSmearedGenContract = "v2 (pass 2: pT, eta, phi): model " + modelPath + "; model md5 " +
                    (md5 ? std::string(md5->AsString()) : std::string("unknown")) + "; " + gSmearedGenModel->version() +
                    "; model input md5 " + gSmearedGenModel->inputMd5() + "; sample " + sample +
                    "; replicas " + std::to_string(kSmearedGenReplicas) +
                    "; hash rounds response " + std::to_string(kSmearedGenResponseRound) +
                    " efficiency " + std::to_string(kSmearedGenEfficiencyRound) +
                    " stochastic " + std::to_string(kSmearedGenStochasticRound) +
                    " eta " + std::to_string(kSmearedGenEtaRound) + " phi " + std::to_string(kSmearedGenPhiRound) +
                    "; JER resolution and SF Def at eta', hybrid branch via smearRecoMomentum (goodMatch: pT term only, no dR term)" +
                    "; jerSmearingMode " + std::to_string(jerSmearingMode) +
                    "; useEtaDependentJER " + std::to_string(useEtaDependentJER) +
                    "; recoJetSelMethod " + std::to_string(recoJetSelMethod) +
                    "; eta and phi smearing on: Delta eta, Delta phi from the model at gen pT and gen eta, drawn independently of R" +
                    ", Delta eta truncated to |eta'| <= 3 (jet-ID range; the efficiency holds the loss)" +
                    "; truth = nominal extended truth; measured filled once per bin with w*k/N" +
                    "; limitations: no fake/UE jets, R/Delta eta/Delta phi independent, low-pT (30-50 GeV) pT model narrow," +
                    " parameters fitted on the same MC, w*k/N exact only in native bins";
                std::cout << "Smeared-gen response model: " << modelPath << " (" << gSmearedGenModel->version() << ")" << std::endl;
            }
        }
    }

    ///////////////////////
    // Create histograms //
    ///////////////////////
    Histograms hs;
    createHistograms(hs, isMc);

    //////////////////////////////////
    // Setup Jet Energy Corrections //
    //////////////////////////////////
    auto jec = std::make_unique<JetCorrector>(fJECFileNames);
    auto jeu = std::make_unique<JetUncertainty>(fJEUFileName);

    //////////////////////////////
    //        Processing        //
    //////////////////////////////

    std::cout << Form("%s%s%s %s%s%s direction, ptHat%d sample, number of entries:%s %lld %s", 
                       GREEN, (mcType ? ( (isPythia) ? "Pythia" : "Embedding") : "Data" ), RESET,
                       GREEN, (isPbGoing ? "Pb-going" : "p-going"), RESET,
                       ptHatSample, 
                       GREEN, mainTree->GetEntries(), RESET) << std::endl;

    // Process the events
    processEvents(isPp, isPbGoing, isMc, isPythia, *mainTree, *jec, *jeu, hs,
                  triggerId, recoJetSelMethod, vertexFilterSelection,
                  static_cast<JERSmearingMode>(jerSmearingMode), useEtaDependentJER != 0);

    // Write output
    writeOutput(oFileName, hs, isMc, static_cast<JERSmearingMode>(jerSmearingMode),
                useEtaDependentJER != 0);
    } catch (const std::exception &error) {
        std::cerr << RED << "ERROR: " << error.what() << RESET << std::endl;
#if defined(__CINT__) || defined(__CLING__)
        throw;
#else
        return EXIT_FAILURE;
#endif
    }
}
