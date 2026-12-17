#ifndef DDBAR_ANA_COMMON_H
#define DDBAR_ANA_COMMON_H

// ============================================================================
// ddbar_ana_common.h
// Helpers shared by the D0-D0bar ROOT analysis macros
//   analyze_DDbar.C, analyze_DDbar_pTgroups.C, plot_cms_y_study.C
//
// Header-only: everything is `inline` inside namespace ddbar_ana and the file has an
// include guard, so the macros can be compiled with ACLiC and loaded into ONE session:
//   root -l -b -q -e '.L analyze_DDbar.C+' -e '.L analyze_DDbar_pTgroups.C+'
//                 -e '.L plot_cms_y_study.C+'
// Keep this file in the same directory as the macros.
// ============================================================================

#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <map>
#include <set>
#include <string>
#include <sys/stat.h>
#include <utility>
#include <vector>

#include "TFile.h"
#include "TH1.h"
#include "TH1D.h"
#include "TLatex.h"
#include "TLorentzVector.h"
#include "TMath.h"
#include "TRandom3.h"
#include "TString.h"
#include "TSystem.h"
#include "TTree.h"
#include "TVector3.h"
#include "TVirtualPad.h"

namespace ddbar_ana {

// ============================================================================
// 1. D0 -> K- pi+ kinematics and the two-track acceptance toy
// ============================================================================

constexpr double kMassD0 = 1.86484;   // GeV/c^2
constexpr double kMassK  = 0.493677;  // GeV/c^2
constexpr double kMassPi = 0.139570;  // GeV/c^2

// Momentum of the K and the pi in the D0 rest frame [GeV/c].
inline double d0KpiPStar() {
    return std::sqrt((kMassD0 * kMassD0 - (kMassK + kMassPi) * (kMassK + kMassPi)) *
                     (kMassD0 * kMassD0 - (kMassK - kMassPi) * (kMassK - kMassPi))) / (2.0 * kMassD0);
}

// The toy is active if at least one track cut is requested (a cut <= 0 means "not applied").
inline bool trackToyEnabled(float trk_eta_max, float trk_pt_min) {
    return trk_eta_max > 0.0f || trk_pt_min > 0.0f;
}

// One random isotropic D0 -> K- pi+ decay (spin 0, D0 rest frame), boosted to the lab frame of
// a D0 with (pt, y, phi). Returns whether both daughter tracks pass the requested cuts:
//   trk_eta_max > 0 : |eta_K| < trk_eta_max  and |eta_pi| < trk_eta_max
//   trk_pt_min  > 0 : pT_K    > trk_pt_min   and pT_pi    > trk_pt_min  (strict, as in
//                     plot_cms_y_study.C)
// Exactly two random numbers are drawn per call whatever the cuts, so the default
// trk_pt_min = 0 reproduces the historical |eta_trk|-only toy exactly.
// NOTE: plot_cms_y_study.C ALWAYS requires pT_trk > 0.7 GeV/c in its (deterministic) acceptance
//       maps, whereas this toy applies NO track-pT cut unless trk_pt_min > 0 is requested.
inline bool passD0KpiTrackCuts(float pt, float y, float phi, float trk_eta_max, float trk_pt_min,
                               TRandom3& rng) {
    const double pstar = d0KpiPStar();
    const double mt = std::hypot(kMassD0, static_cast<double>(pt));
    TLorentzVector pD(pt * std::cos(phi), pt * std::sin(phi), mt * std::sinh(y), mt * std::cosh(y));

    const double costh = rng.Uniform(-1.0, 1.0);
    const double sinth = std::sqrt(std::max(0.0, 1.0 - costh * costh));
    const double phis  = rng.Uniform(0.0, 2.0 * TMath::Pi());
    const double px = pstar * sinth * std::cos(phis);
    const double py = pstar * sinth * std::sin(phis);
    const double pz = pstar * costh;

    TLorentzVector k(px, py, pz, std::hypot(kMassK, pstar));
    TLorentzVector pi(-px, -py, -pz, std::hypot(kMassPi, pstar));
    const TVector3 bv = pD.BoostVector();
    k.Boost(bv);
    pi.Boost(bv);
    if (trk_eta_max > 0.0f &&
        !((std::fabs(k.Eta()) < trk_eta_max) && (std::fabs(pi.Eta()) < trk_eta_max))) {
        return false;
    }
    if (trk_pt_min > 0.0f && !((k.Pt() > trk_pt_min) && (pi.Pt() > trk_pt_min))) {
        return false;
    }
    return true;
}

// Per-event cache: a D0 that enters several pairs of the same event gets ONE decay.
struct CachedD0Decay {
    int pid;
    float pt;
    float y;
    float phi;
    bool pass;
};

inline bool evalOrLookupD0(std::vector<CachedD0Decay>& cache, int pid, float pt, float y,
                           float phi, float trk_eta_max, float trk_pt_min, TRandom3& rng) {
    for (const auto& d : cache) {
        if (d.pid == pid && d.pt == pt && d.y == y && d.phi == phi) return d.pass;
    }
    const bool ok = passD0KpiTrackCuts(pt, y, phi, trk_eta_max, trk_pt_min, rng);
    cache.push_back({pid, pt, y, phi, ok});
    return ok;
}

// Event boundaries in TTree "ddbar" (needed to reset the per-event D0 decay cache):
//   kIevt : 'ievt' branch present -> a new event starts whenever ievt changes.
//   kND0  : no 'ievt' but 'nD0'   -> DDbar writes all nD0*(nD0-1)/2 pairs of an event
//           consecutively, so counting pairs gives the exact boundaries (valid for UNSKIMMED
//           trees; an nD0 change inside a block, or nD0 < 2, is counted as a desync).
//   kNone : neither branch        -> boundaries unknown: callers must disable the toy.
// Call newEvent() for EVERY entry, right after GetEntry() and before any selection.
class PairEventTracker {
public:
    enum Mode { kNone = 0, kIevt = 1, kND0 = 2 };

    PairEventTracker() = default;
    PairEventTracker(const PairEventTracker&) = delete;             // branch addresses point
    PairEventTracker& operator=(const PairEventTracker&) = delete;  // into this object

    Mode connect(TTree* t) {
        mode_ = kNone;
        if (t && t->GetBranch("ievt") && t->SetBranchAddress("ievt", &ievt_) >= 0) {
            mode_ = kIevt;
        } else if (t && t->GetBranch("nD0") && t->SetBranchAddress("nD0", &nD0_) >= 0) {
            mode_ = kND0;
        }
        return mode_;
    }

    // True if the current entry is the first pair of a new event.
    bool newEvent() {
        if (mode_ == kIevt) {
            if (first_ || ievt_ != prevIevt_) {
                first_ = false;
                prevIevt_ = ievt_;
                ++nEvents_;
                return true;
            }
            return false;
        }
        if (mode_ == kND0) {
            if (pairsLeft_ > 0 && nD0_ == blockND0_) {
                --pairsLeft_;
                return false;
            }
            if (pairsLeft_ > 0) ++nDesync_;  // nD0 changed before the block was complete
            blockND0_ = nD0_;
            if (nD0_ >= 2) {
                pairsLeft_ = static_cast<Long64_t>(nD0_) * (nD0_ - 1) / 2 - 1;
            } else {
                pairsLeft_ = 0;
                ++nDesync_;                  // a pair needs at least two D0 mesons
            }
            ++nEvents_;
            return true;
        }
        return false;
    }

    Mode mode() const { return mode_; }
    const char* modeName() const {
        return mode_ == kIevt ? "ievt branch"
             : mode_ == kND0  ? "nD0 pair counting (no ievt branch)"
                              : "unknown (no ievt/nD0 branch)";
    }
    Long64_t nEvents() const { return nEvents_; }
    Long64_t nDesync() const { return nDesync_; }
    bool lastBlockIncomplete() const { return mode_ == kND0 && pairsLeft_ > 0; }

private:
    Mode mode_ = kNone;
    Int_t ievt_ = -1;
    Int_t prevIevt_ = -1;
    bool first_ = true;
    Int_t nD0_ = 0;
    Int_t blockND0_ = -1;
    Long64_t pairsLeft_ = 0;
    Long64_t nEvents_ = 0;
    Long64_t nDesync_ = 0;
};

// Text for plot labels, e.g. "|#eta_{trk}|<2.4, p_{T,trk}>0.7 GeV/c" (spaced: "... < 2.4, ...").
// Empty if no track cut is applied.
inline std::string trackCutText(float trk_eta_max, float trk_pt_min, bool spaced) {
    const char* lt = spaced ? " < " : "<";
    const char* gt = spaced ? " > " : ">";
    std::string s;
    if (trk_eta_max > 0.0f) s += TString::Format("|#eta_{trk}|%s%.1f", lt, trk_eta_max).Data();
    if (trk_pt_min > 0.0f) {
        if (!s.empty()) s += ", ";
        s += TString::Format("p_{T,trk}%s%.3g GeV/c", gt, trk_pt_min).Data();
    }
    return s;
}

// Same for stdout, e.g. "|eta_trk| < 2.4, pT_trk > 0.7 GeV/c".
inline std::string trackCutTextPlain(float trk_eta_max, float trk_pt_min) {
    std::string s;
    if (trk_eta_max > 0.0f) s += TString::Format("|eta_trk| < %.1f", trk_eta_max).Data();
    if (trk_pt_min > 0.0f) {
        if (!s.empty()) s += ", ";
        s += TString::Format("pT_trk > %.3g GeV/c", trk_pt_min).Data();
    }
    return s;
}

// ============================================================================
// 2. Pair observables
// ============================================================================

// delta_phi range of all histograms: [-pi/2, 3pi/2), the range DDbar.C stores in the tree.
inline double dphiRangeLow() { return -0.5 * TMath::Pi(); }
inline double dphiRangeHigh() { return 1.5 * TMath::Pi(); }
inline bool inDphiRange(double x) { return x >= dphiRangeLow() && x < dphiRangeHigh(); }

// Wrap a finite angle difference into [-pi/2, 3pi/2). Values already inside are unchanged.
inline double wrapDeltaPhi(double x) {
    const double lo = dphiRangeLow();
    const double hi = dphiRangeHigh();
    if (x >= lo && x < hi) return x;
    const double twoPi = 2.0 * TMath::Pi();
    double w = std::fmod(x - lo, twoPi);
    if (w < 0.0) w += twoPi;
    w += lo;
    if (w >= hi) w = std::nextafter(hi, lo);
    if (w < lo) w = lo;
    return w;
}

// xT = pt2/pt1 is in (0, 1]; xT = 1 is filled just below 1 so that it lands in the last bin.
inline double xTForFill(float xT) {
    return (xT >= 1.0f) ? std::nextafter(1.0, 0.0) : static_cast<double>(xT);
}

// True if two paths refer to the same existing file (or are identical strings), used to prevent
// opening `outfile` with "RECREATE" on top of `infile`.
inline bool sameFilePath(const char* a, const char* b) {
    if (!a || !b) return false;
    if (std::string(a) == std::string(b)) return true;
    struct stat sa, sb;
    if (stat(a, &sa) == 0 && stat(b, &sb) == 0) {
        return sa.st_dev == sb.st_dev && sa.st_ino == sb.st_ino;
    }
    return false;
}

// ============================================================================
// 3. Histogram helpers
// ============================================================================

inline TH1D* bookRawHist(const char* name, const char* title, int nbins, double xmin, double xmax) {
    TH1D* h = new TH1D(name, title, nbins, xmin, xmax);
    h->SetDirectory(nullptr);
    h->Sumw2();
    return h;
}

inline void divideByBinWidth(TH1D* h) {
    for (int i = 1; i <= h->GetNbinsX(); ++i) {
        const double w = h->GetBinWidth(i);
        if (w <= 0.0) continue;
        h->SetBinContent(i, h->GetBinContent(i) / w);
        h->SetBinError(i, h->GetBinError(i) / w);
    }
}

// (1/N) dN/dX
inline TH1D* makeNormalized(const TH1D* src, const char* name, const char* ytitle) {
    TH1D* h = static_cast<TH1D*>(src->Clone(name));
    h->SetDirectory(nullptr);
    h->GetYaxis()->SetTitle(ytitle);
    const double integral = h->Integral();
    if (integral > 0.0) {
        h->Scale(1.0 / integral);
        divideByBinWidth(h);
    } else if (h->GetEntries() != 0.0 || integral < 0.0) {
        // Non-positive integral (e.g. OS - SS fluctuation in a sparse slice): probability density
        // is undefined, so clear rather than leaving unnormalized counts under a density title.
        h->Reset("ICESM");
    }
    return h;
}

// dsigma/dX = dN/dX / L_int
inline TH1D* makeCrossSection(const TH1D* src, const char* name, const char* ytitle, double lumi_ub_inv) {
    TH1D* h = static_cast<TH1D*>(src->Clone(name));
    h->SetDirectory(nullptr);
    h->GetYaxis()->SetTitle(ytitle);
    if (lumi_ub_inv > 0.0) {
        h->Scale(1.0 / lumi_ub_inv);
        divideByBinWidth(h);
    }
    return h;
}

// (1/N_evt) dN/dX
inline TH1D* makePerEvent(const TH1D* src, const char* name, const char* ytitle, double nAccepted) {
    TH1D* h = static_cast<TH1D*>(src->Clone(name));
    h->SetDirectory(nullptr);
    h->GetYaxis()->SetTitle(ytitle);
    if (nAccepted > 0.0) {
        h->Scale(1.0 / nAccepted);
        divideByBinWidth(h);
    }
    return h;
}

// Single signature for all macros: always pass the marker size explicitly
// (analyze_DDbar.C plots use 0.9; the pT-group plots use their own sizes).
inline void styleHist(TH1* h, int color, int marker, int lstyle, int lwidth, double msize) {
    h->SetLineColor(color);
    h->SetMarkerColor(color);
    h->SetMarkerStyle(marker);
    h->SetMarkerSize(msize);
    h->SetLineStyle(lstyle);
    h->SetLineWidth(lwidth);
}

inline double findPositiveMin(const std::vector<TH1D*>& hists) {
    double minPos = 1e30;
    for (const TH1D* h : hists) {
        if (!h) continue;
        for (int b = 1; b <= h->GetNbinsX(); ++b) {
            const double val = h->GetBinContent(b);
            if (val > 0.0 && val < minPos) minPos = val;
        }
    }
    return (minPos < 1e29) ? minPos : 1e-8;
}

// Number of in-range bins with negative content.
inline int countNegativeBins(const TH1* h) {
    if (!h) return 0;
    int n = 0;
    for (int b = 1; b <= h->GetNbinsX(); ++b) {
        if (h->GetBinContent(b) < 0.0) ++n;
    }
    return n;
}

// Warn (stdout) about negative bins, e.g. in OS - SS subtracted histograms. The histogram
// itself is never modified. Returns the number of negative bins.
inline int warnNegativeBins(const TH1* h, const char* context = nullptr) {
    const int n = countNegativeBins(h);
    if (n > 0) {
        int minBin = 1;
        for (int b = 1; b <= h->GetNbinsX(); ++b) {
            if (h->GetBinContent(b) < h->GetBinContent(minBin)) minBin = b;
        }
        std::cout << "Warning: " << h->GetName();
        if (context && context[0]) std::cout << " (" << context << ")";
        std::cout << " has " << n << " negative bin(s) out of " << h->GetNbinsX()
                  << " (minimum " << h->GetBinContent(minBin) << " +- " << h->GetBinError(minBin)
                  << " at x = " << h->GetBinCenter(minBin)
                  << "). Kept unchanged in the output file; log-scale plots cannot show them."
                  << std::endl;
    }
    return n;
}

// Lowest (content - error) over the negative bins, 0 if there are none.
inline double lowestNegativeEdge(const TH1* h) {
    double low = 0.0;
    if (!h) return low;
    for (int b = 1; b <= h->GetNbinsX(); ++b) {
        const double c = h->GetBinContent(b);
        if (c < 0.0) low = std::min(low, c - h->GetBinError(b));
    }
    return low;
}

// DISPLAY-ONLY copy for LOG-scale pads: negative bins are emptied (content = error = 0) so that
// they are omitted explicitly (callers add a note) instead of being dropped silently by the log
// axis. Never write the returned clone to an output file.
inline TH1D* makeLogDisplayClone(const TH1D* src, const char* name, int* nNegative = nullptr) {
    TH1D* h = static_cast<TH1D*>(src->Clone(name));
    h->SetDirectory(nullptr);
    int n = 0;
    for (int b = 1; b <= h->GetNbinsX(); ++b) {
        if (h->GetBinContent(b) < 0.0) {
            h->SetBinContent(b, 0.0);
            h->SetBinError(b, 0.0);
            ++n;
        }
    }
    if (nNegative) *nNegative = n;
    return h;
}

// Draw NDC text with the attributes of `tex`, shrinking the text size (never enlarging it) so
// that the text spans at most maxWidthNDC of the current pad width. Returns the size used.
// Callers pass the room up to the frame's right edge, maxWidthNDC = 1 - rightMargin - x, so
// that long labels never run into the canvas edge. Text that fits is drawn unchanged (batch PNG
// renderings at the requested size were never wider than TLatex::GetXsize()). Shrunk text came
// out up to ~3.5% wider than the linear prediction (TrueType sizes are rounded to whole pixels:
// 0.5 px of a ~13 px font), hence the 5% margin when shrinking.
inline double drawLatexFitted(TLatex& tex, double x, double y, const std::string& text,
                              double maxWidthNDC) {
    const double kWidthSafety = 1.05;
    const double size0 = tex.GetTextSize();
    double size = size0;
    if (gPad && maxWidthNDC > 0.0 && !text.empty()) {
        TLatex probe(x, y, text.c_str());
        probe.SetNDC();
        probe.SetTextFont(tex.GetTextFont());
        probe.SetTextSize(size0);
        const double padWidth = gPad->GetX2() - gPad->GetX1();
        const double w = (padWidth > 0.0) ? probe.GetXsize() / padWidth : 0.0;
        if (w > maxWidthNDC) size = size0 * maxWidthNDC / (kWidthSafety * w);
    }
    tex.SetTextSize(size);
    tex.DrawLatex(x, y, text.c_str());
    tex.SetTextSize(size0);
    return size;
}

// ============================================================================
// 4. Run metadata: hRunInfo (hadd-summed TH1D) + optional per-job TTree "jobinfo"
// ============================================================================

struct RunInfo {
    // ---- values used by the macros ---------------------------------------------
    double nAccepted   = 0.0;    // accepted events (per-event normalisation)
    double sigmaGen_mb = 0.0;    // generated cross section [mb]
    double sigmaErr_mb = -1.0;   // its statistical uncertainty [mb]; < 0 if unknown
    double nJobs       = 0.0;
    double eCM_GeV     = 0.0;    // 0 if unknown
    std::string sigmaSource = "none";

    // ---- raw hRunInfo content -------------------------------------------------------
    bool   hasHist         = false;
    double histNAccepted   = 0.0;
    double histSigmaSum_mb = 0.0;
    double histNJobs       = 0.0;
    double histECMSum_GeV  = 0.0;
    double histSigma_mb    = 0.0;  // histSigmaSum_mb / histNJobs

    // ---- per-job TTree "jobinfo" (one entry per job; hadd concatenates entries) ----
    bool     hasJobInfo          = false;  // tree present and readable
    bool     jobInfoConsistent   = false;  // agrees with hRunInfo (entries, nAccepted, sums)
    Long64_t jobEntries          = 0;
    Long64_t jobSumAccepted      = 0;
    Long64_t jobSumPairs         = -1;     // -1: branch absent
    Long64_t jobSumFailed        = -1;     // -1: branch absent
    double   jobSigmaSum_mb      = 0.0;
    double   jobSigmaWeighted_mb = 0.0;    // sum(sigma_i * nAccepted_i) / sum(nAccepted_i)
    double   jobSigmaErr_mb      = -1.0;   // sqrt(sum((nAccepted_i * err_i)^2)) / sum(nAccepted_i)
    double   jobECMSum_GeV       = 0.0;
    std::string process;                   // raw value, "mixed" if not unique
    std::string tune;                      // raw value, "mixed" if not unique
    double   pTHatMin_GeV        = -1.0;   // -1 if unknown or not unique
    int      useEvtGen           = -1;     // 1 on, 0 off, -1 unknown or mixed
    std::vector<std::string> pythiaVersions;  // distinct, e.g. "8.312"
    std::vector<std::string> codeVersions;    // distinct git hashes
    int      nConfigs            = 0;      // distinct (process, tune, eCM, pTHatMin, EvtGen)
    int      nDuplicateSeedJobs  = 0;      // jobs repeating the seed of an identical configuration

    // ---- plot labels (TLatex) -----------------------------------------------------
    std::string processLabel;           // "SoftQCD", "HardQCD (#hat{p}_{T} > 5 GeV)", ...
    std::string tuneLabel;              // "CP5", ...
    std::string evtgenLabel;            // "+ EvtGen" or ""
    std::string labelSource = "none";   // "jobinfo", "file name" or "none"
    double eCMFromName_GeV = 0.0;       // "<N>GeV" token of the file name (labels only)

    bool hasLumi() const { return nAccepted > 0.0 && sigmaGen_mb > 0.0; }
    // Integrated luminosity [ub^-1] (1 mb = 1e3 ub).
    double lumiInvUb() const { return hasLumi() ? nAccepted / (sigmaGen_mb * 1.0e3) : 0.0; }
    // Energy for labels: run metadata first, then the file-name token; 0 if unknown.
    double labelECM_GeV() const { return eCM_GeV > 0.0 ? eCM_GeV : eCMFromName_GeV; }
    // e.g. "SoftQCD CP5", "HardQCD (#hat{p}_{T} > 5 GeV) Monash + EvtGen"; "" if unknown.
    std::string generatorLabel() const {
        std::string s;
        for (const std::string* p : {&processLabel, &tuneLabel, &evtgenLabel}) {
            if (p->empty()) continue;
            if (!s.empty()) s += " ";
            s += *p;
        }
        return s;
    }
};

namespace detail {

inline std::string toLower(std::string s) {
    for (char& c : s) c = static_cast<char>(std::tolower(static_cast<unsigned char>(c)));
    return s;
}

// '_' starts a subscript in TLatex: show unknown raw strings with spaces instead.
inline std::string latexSafe(std::string s) {
    std::replace(s.begin(), s.end(), '_', ' ');
    return s;
}

inline void addUnique(std::vector<std::string>& v, const std::string& s) {
    if (std::find(v.begin(), v.end(), s) == v.end()) v.push_back(s);
}

inline std::string join(const std::vector<std::string>& v, const char* sep) {
    std::string s;
    for (std::size_t i = 0; i < v.size(); ++i) {
        if (i) s += sep;
        s += v[i];
    }
    return s;
}

inline const char* warnLine() {
    return "**********************************************************************************";
}

}  // namespace detail

// "PYTHIA8 <generator label> pp<energy>", e.g. "PYTHIA8 SoftQCD CP5 pp #sqrt{s} = 5.36 TeV".
// ecmFormat (printf format taking the energy in TeV, e.g. " #sqrt{s} = %.2f TeV") is appended
// only if the energy is known; unknown generator settings are omitted.
inline std::string pythiaPPLabel(const RunInfo& ri, const char* ecmFormat) {
    std::string s = "PYTHIA8 ";
    const std::string gen = ri.generatorLabel();
    if (!gen.empty()) s += gen + " ";
    s += "pp";
    const double ecm = ri.labelECM_GeV();
    if (ecm > 0.0 && ecmFormat && ecmFormat[0]) s += TString::Format(ecmFormat, ecm / 1000.0).Data();
    return s;
}

// Plot label for a DDbar process name.
inline std::string processLabelFor(const std::string& proc, double pTHatMin) {
    if (proc == "SoftQCD_Nondiff_ON") return "SoftQCD";
    if (proc == "HardQCD_ON") {
        return pTHatMin > 0.0 ? TString::Format("HardQCD (#hat{p}_{T} > %g GeV)", pTHatMin).Data()
                              : std::string("HardQCD");
    }
    if (proc == "HardQCD_ccbar") {
        return pTHatMin > 0.0 ? TString::Format("HardQCD c#bar{c} (#hat{p}_{T} > %g GeV)", pTHatMin).Data()
                              : std::string("HardQCD c#bar{c}");
    }
    return detail::latexSafe(proc);
}

// Fallback labels from tokens of the file name (no jobinfo), e.g.
// "ddbar_SoftQCD_CP5_5360GeV.root" or "..._5.36TeV.root" -> "SoftQCD", "CP5", 5360 GeV.
// Unknown tokens are omitted.
inline void labelsFromFileName(const std::string& path, RunInfo& ri) {
    std::string base = gSystem->BaseName(path.c_str());
    const std::size_t ext = detail::toLower(base).rfind(".root");
    if (ext != std::string::npos) base.erase(ext);

    std::vector<std::string> tok;
    std::string cur;
    for (std::size_t i = 0; i < base.size(); ++i) {
        const unsigned char uc = static_cast<unsigned char>(base[i]);
        const bool decDot = (base[i] == '.' && i > 0 && i + 1 < base.size() &&
                             std::isdigit(static_cast<unsigned char>(base[i - 1])) &&
                             std::isdigit(static_cast<unsigned char>(base[i + 1])));
        if (std::isalnum(uc) || decDot) {
            cur += base[i];
        } else if (!cur.empty()) {
            tok.push_back(cur);
            cur.clear();
        }
    }
    if (!cur.empty()) tok.push_back(cur);

    static const char* const kTunes[] = {"Monash", "CUETP8M1", "CR0", "CR2", "CP5"};
    std::string proc, tune;
    bool hasEvtGen = false;
    double ecm = 0.0;
    for (std::size_t i = 0; i < tok.size(); ++i) {
        const std::string t = detail::toLower(tok[i]);
        if (proc.empty()) {
            if (t == "hardqcd") {
                const bool ccbar = (i + 1 < tok.size() && detail::toLower(tok[i + 1]) == "ccbar");
                proc = ccbar ? "HardQCD c#bar{c}" : "HardQCD";
            } else if (t == "softqcd") {
                proc = "SoftQCD";
            }
        }
        if (tune.empty()) {
            for (const char* tn : kTunes) {
                if (t == detail::toLower(tn)) {
                    tune = tn;
                    break;
                }
            }
        }
        if (t == "evtgen") hasEvtGen = true;
        if (ecm <= 0.0 && t.size() > 3) {
            const std::string unit = t.substr(t.size() - 3);
            std::string num = t.substr(0, t.size() - 3);
            // Allow "5.36tev" and "5p36tev" in addition to integer "5360gev".
            for (std::size_t k = 1; k + 1 < num.size(); ++k) {
                if (num[k] == 'p' && std::isdigit(static_cast<unsigned char>(num[k - 1])) &&
                    std::isdigit(static_cast<unsigned char>(num[k + 1]))) {
                    num[k] = '.';
                }
            }
            if ((unit == "gev" || unit == "tev") && !num.empty() &&
                num.find_first_not_of("0123456789.") == std::string::npos &&
                std::count(num.begin(), num.end(), '.') <= 1) {
                char* end = nullptr;
                const double v = std::strtod(num.c_str(), &end);
                if (end != num.c_str() && *end == '\0' && std::isfinite(v) && v > 0.0) {
                    ecm = (unit == "tev") ? 1000.0 * v : v;
                }
            }
        }
    }
    ri.processLabel = proc;
    ri.tuneLabel = tune;
    ri.evtgenLabel = hasEvtGen ? "+ EvtGen" : "";
    ri.labelSource = (proc.empty() && tune.empty() && !hasEvtGen) ? "none" : "file name";
    ri.eCMFromName_GeV = ecm;
}

// Reads TTree "jobinfo" into ri (summary, warnings, labels). Leaves ri.hasJobInfo = false if the
// tree is unusable. nTreeEntries = entries of TTree "ddbar" (cross-check of sum(nPairs)).
inline void readJobInfo(TTree* jt, RunInfo& ri, Long64_t nTreeEntries) {
    static const char* const kRequired[] = {"seed", "nAccepted", "sigmaGen_mb", "eCM_GeV",
                                            "pTHatMin_GeV", "useEvtGen", "process", "tune"};
    for (const char* b : kRequired) {
        if (!jt->GetBranch(b)) {
            std::cout << "Warning: TTree 'jobinfo' has no branch '" << b << "' -> jobinfo ignored." << std::endl;
            return;
        }
    }
    const Long64_t n = jt->GetEntries();
    if (n <= 0) {
        std::cout << "Warning: TTree 'jobinfo' is empty -> jobinfo ignored." << std::endl;
        return;
    }

    Int_t seed = 0;
    Long64_t nAcc = 0, nPairs = 0, nFailed = 0;
    Double_t sigma = 0.0, sigmaErr = 0.0, ecm = 0.0, pthat = 0.0, pyver = 0.0;
    Bool_t evtgen = kFALSE;
    char process[256] = {0};
    char tune[256] = {0};
    char codever[256] = {0};

    const bool hasErr = jt->GetBranch("sigmaErr_mb") != nullptr;
    const bool hasPairs = jt->GetBranch("nPairs") != nullptr;
    const bool hasFailed = jt->GetBranch("nFailed") != nullptr;
    const bool hasPyVer = jt->GetBranch("pythiaVersion") != nullptr;
    const bool hasCode = jt->GetBranch("codeVersion") != nullptr;

    // Typed overloads check the leaf types (seed/I, nAccepted/L, .../D, useEvtGen/O); the /C
    // leaves are read into char buffers through the untyped (void*) overload.
    bool ok = true;
    ok &= jt->SetBranchAddress("seed", &seed) >= 0;
    ok &= jt->SetBranchAddress("nAccepted", &nAcc) >= 0;
    ok &= jt->SetBranchAddress("sigmaGen_mb", &sigma) >= 0;
    ok &= jt->SetBranchAddress("eCM_GeV", &ecm) >= 0;
    ok &= jt->SetBranchAddress("pTHatMin_GeV", &pthat) >= 0;
    ok &= jt->SetBranchAddress("useEvtGen", &evtgen) >= 0;
    ok &= jt->SetBranchAddress("process", static_cast<void*>(process)) >= 0;
    ok &= jt->SetBranchAddress("tune", static_cast<void*>(tune)) >= 0;
    if (hasErr) ok &= jt->SetBranchAddress("sigmaErr_mb", &sigmaErr) >= 0;
    if (hasPairs) ok &= jt->SetBranchAddress("nPairs", &nPairs) >= 0;
    if (hasFailed) ok &= jt->SetBranchAddress("nFailed", &nFailed) >= 0;
    if (hasPyVer) ok &= jt->SetBranchAddress("pythiaVersion", &pyver) >= 0;
    if (hasCode) ok &= jt->SetBranchAddress("codeVersion", static_cast<void*>(codever)) >= 0;
    if (!ok) {
        std::cout << "Warning: unexpected branch types in TTree 'jobinfo' -> jobinfo ignored." << std::endl;
        jt->ResetBranchAddresses();
        return;
    }

    struct ProcKey {
        std::string proc;
        double pthat;
    };
    std::vector<ProcKey> procs;
    std::vector<std::string> tunes;
    std::vector<double> pthats;
    std::map<std::string, Long64_t> cfgCount;                        // config -> number of jobs
    std::vector<std::string> cfgOrder;                               // first-appearance order
    std::map<std::string, std::map<Int_t, std::vector<Long64_t>>> seedJobs;  // config -> seed -> jobs
    Long64_t sumAcc = 0, sumPairs = 0, sumFailed = 0;
    double sumSigma = 0.0, sumSigmaN = 0.0, sumErr2 = 0.0, sumECM = 0.0;
    int nOn = 0, nOff = 0;

    for (Long64_t j = 0; j < n; ++j) {
        if (jt->GetEntry(j) <= 0) {
            std::cout << "Warning: cannot read entry " << j << " of TTree 'jobinfo' -> jobinfo ignored." << std::endl;
            jt->ResetBranchAddresses();
            return;
        }
        process[sizeof(process) - 1] = '\0';
        tune[sizeof(tune) - 1] = '\0';
        codever[sizeof(codever) - 1] = '\0';

        sumAcc += nAcc;
        sumPairs += nPairs;
        sumFailed += nFailed;
        sumSigma += sigma;
        sumSigmaN += sigma * static_cast<double>(nAcc);
        const double errN = sigmaErr * static_cast<double>(nAcc);
        sumErr2 += errN * errN;
        sumECM += ecm;
        if (evtgen) ++nOn; else ++nOff;

        bool seenProc = false;
        for (const auto& pk : procs) seenProc |= (pk.proc == process && pk.pthat == pthat);
        if (!seenProc) procs.push_back({process, pthat});
        detail::addUnique(tunes, tune);
        if (std::find(pthats.begin(), pthats.end(), pthat) == pthats.end()) pthats.push_back(pthat);
        if (hasPyVer) detail::addUnique(ri.pythiaVersions, TString::Format("%.3f", pyver).Data());
        if (hasCode) detail::addUnique(ri.codeVersions, codever[0] ? codever : "(empty)");

        const std::string cfg = TString::Format("process=%s, tune=%s, eCM=%g GeV, pTHatMin=%g GeV, EvtGen=%s",
                                                process, tune, ecm, pthat, evtgen ? "on" : "off").Data();
        if (cfgCount[cfg]++ == 0) cfgOrder.push_back(cfg);
        // PYTHIA Random:seed < 0 selects the (fixed) default seed: all negative values are equal.
        seedJobs[cfg][seed < 0 ? -1 : seed].push_back(j);
    }
    jt->ResetBranchAddresses();  // the local buffers go out of scope

    ri.hasJobInfo = true;
    ri.jobEntries = n;
    ri.jobSumAccepted = sumAcc;
    ri.jobSumPairs = hasPairs ? sumPairs : -1;
    ri.jobSumFailed = hasFailed ? sumFailed : -1;
    ri.jobSigmaSum_mb = sumSigma;
    ri.jobSigmaWeighted_mb = (sumAcc > 0) ? sumSigmaN / static_cast<double>(sumAcc) : 0.0;
    ri.jobSigmaErr_mb = (hasErr && sumAcc > 0) ? std::sqrt(sumErr2) / static_cast<double>(sumAcc) : -1.0;
    ri.jobECMSum_GeV = sumECM;
    ri.nConfigs = static_cast<int>(cfgOrder.size());

    std::vector<std::string> procNames;
    for (const auto& pk : procs) detail::addUnique(procNames, pk.proc);
    ri.process = (procNames.size() == 1) ? procNames[0] : "mixed";
    ri.tune = (tunes.size() == 1) ? tunes[0] : "mixed";
    ri.pTHatMin_GeV = (pthats.size() == 1) ? pthats[0] : -1.0;
    ri.useEvtGen = (nOn == 0) ? 0 : (nOff == 0 ? 1 : -1);

    // Labels from jobinfo.
    std::vector<std::string> procLabels, tuneLabels;
    for (const auto& pk : procs) detail::addUnique(procLabels, processLabelFor(pk.proc, pk.pthat));
    for (const auto& t : tunes) detail::addUnique(tuneLabels, detail::latexSafe(t));
    ri.processLabel = detail::join(procLabels, " / ");
    ri.tuneLabel = detail::join(tuneLabels, "/");
    ri.evtgenLabel = (nOn == 0) ? "" : (nOff == 0 ? "+ EvtGen" : "+ EvtGen (some jobs)");
    ri.labelSource = "jobinfo";

    // Identical seed + identical configuration => identical events => double counting.
    std::vector<std::string> dupLines;
    for (const auto& cfg : cfgOrder) {
        for (const auto& sj : seedJobs[cfg]) {
            // Random:seed = 0 means a time-based seed in PYTHIA 8: not a reproducible duplicate.
            if (sj.second.size() < 2 || sj.first == 0) continue;
            // (sj.first == -1 stands for "negative seed" = PYTHIA's default seed)
            ri.nDuplicateSeedJobs += static_cast<int>(sj.second.size()) - 1;
            std::string jobs;
            for (std::size_t k = 0; k < sj.second.size(); ++k) {
                if (k) jobs += ",";
                jobs += TString::Format("%lld", static_cast<long long>(sj.second[k])).Data();
            }
            dupLines.push_back(TString::Format("seed %d used by %zu jobs (jobinfo entries %s) [%s]",
                                               sj.first, sj.second.size(), jobs.c_str(), cfg.c_str()).Data());
        }
    }
    if (!dupLines.empty()) {
        std::cout << detail::warnLine() << "\n"
                  << "WARNING: DUPLICATE RANDOM SEEDS in TTree 'jobinfo' for identical generator settings:\n";
        const std::size_t nShow = std::min<std::size_t>(dupLines.size(), 20);
        for (std::size_t k = 0; k < nShow; ++k) std::cout << "  " << dupLines[k] << "\n";
        if (dupLines.size() > nShow) std::cout << "  ... (" << dupLines.size() - nShow << " more)\n";
        std::cout << "  Identical seeds reproduce identical events: the merged sample DOUBLE COUNTS them\n"
                  << "  (" << ri.nDuplicateSeedJobs << " redundant job(s); statistical errors are underestimated).\n"
                  << "  Regenerate the affected jobs with unique seeds.\n"
                  << detail::warnLine() << std::endl;
    }
    if (cfgOrder.size() > 1) {
        std::cout << detail::warnLine() << "\n"
                  << "WARNING: the file mixes " << cfgOrder.size() << " generator configurations (hadd of different runs?):\n";
        for (const auto& cfg : cfgOrder) std::cout << "  " << cfgCount[cfg] << " job(s): " << cfg << "\n";
        std::cout << "  Cross-section normalisation and plot labels describe the MIX, not one setup.\n"
                  << detail::warnLine() << std::endl;
    }
    if (ri.codeVersions.size() > 1) {
        std::cout << "Note: jobs were produced with different code versions: "
                  << detail::join(ri.codeVersions, ", ") << std::endl;
    }
    if (hasPairs && nTreeEntries >= 0 && sumPairs != nTreeEntries) {
        std::cout << "Warning: sum of jobinfo nPairs (" << sumPairs << ") != entries of TTree 'ddbar' ("
                  << nTreeEntries << "): skimmed, truncated or partially merged file?" << std::endl;
    }
}

// Reads hRunInfo and (if present) jobinfo from an open file. Normalisation:
//  - hRunInfo only (all older files): nAccepted = bin 1, sigma = bin 2 / nJobs, eCM = bin 4 / nJobs.
//  - jobinfo consistent with hRunInfo (entries == nJobs, sum nAccepted, sum sigma, sum eCM agree):
//    sigma = nAccepted-weighted mean sum(sigma_i n_i)/sum(n_i) (correct for unequal job sizes).
//  - jobinfo inconsistent: warning, hRunInfo values are used.
//  - jobinfo without hRunInfo: jobinfo sums are used (warning).
// Labels come from jobinfo; without it from the file-name tokens.
inline RunInfo readRunInfo(TFile* f, const std::string& infile, Long64_t nTreeEntries) {
    RunInfo ri;
    labelsFromFileName(infile, ri);  // fallback; replaced below if jobinfo is usable
    if (!f) return ri;

    TH1* h = dynamic_cast<TH1*>(f->Get("hRunInfo"));
    if (h && h->GetNbinsX() >= 4) {
        ri.hasHist = true;
        ri.histNAccepted = h->GetBinContent(1);
        ri.histSigmaSum_mb = h->GetBinContent(2);
        ri.histNJobs = h->GetBinContent(3);
        ri.histECMSum_GeV = h->GetBinContent(4);
        ri.nAccepted = ri.histNAccepted;
        ri.nJobs = ri.histNJobs;
        if (ri.histNJobs > 0.0) {
            ri.histSigma_mb = ri.histSigmaSum_mb / ri.histNJobs;
            ri.sigmaGen_mb = ri.histSigma_mb;
            ri.eCM_GeV = ri.histECMSum_GeV / ri.histNJobs;
        }
        ri.sigmaSource = "hRunInfo (sum/nJobs)";
    } else if (h) {
        std::cout << "Warning: hRunInfo has fewer than 4 bins -> ignored." << std::endl;
    }

    TTree* jt = dynamic_cast<TTree*>(f->Get("jobinfo"));
    if (jt) {
        const RunInfo backup = ri;
        readJobInfo(jt, ri, nTreeEntries);
        if (!ri.hasJobInfo) {
            ri = backup;  // unusable jobinfo: keep hRunInfo + file-name labels
            return ri;
        }
    } else {
        return ri;
    }

    if (ri.hasHist) {
        std::vector<std::string> why;
        if (ri.jobEntries != std::llround(ri.histNJobs)) {
            why.push_back(TString::Format("jobinfo has %lld entries but hRunInfo nJobs = %g",
                                          static_cast<long long>(ri.jobEntries), ri.histNJobs).Data());
        }
        if (ri.jobSumAccepted != std::llround(ri.histNAccepted)) {
            why.push_back(TString::Format("sum of jobinfo nAccepted = %lld but hRunInfo nAccepted = %.0f",
                                          static_cast<long long>(ri.jobSumAccepted), ri.histNAccepted).Data());
        }
        if (std::fabs(ri.jobSigmaSum_mb - ri.histSigmaSum_mb) > 1e-6 * std::max(1.0, std::fabs(ri.histSigmaSum_mb))) {
            why.push_back(TString::Format("sum of jobinfo sigmaGen = %.9g mb but hRunInfo sum = %.9g mb",
                                          ri.jobSigmaSum_mb, ri.histSigmaSum_mb).Data());
        }
        if (std::fabs(ri.jobECMSum_GeV - ri.histECMSum_GeV) > 1e-6 * std::max(1.0, std::fabs(ri.histECMSum_GeV))) {
            why.push_back(TString::Format("sum of jobinfo eCM = %.9g GeV but hRunInfo sum = %.9g GeV",
                                          ri.jobECMSum_GeV, ri.histECMSum_GeV).Data());
        }
        ri.jobInfoConsistent = why.empty();
        if (ri.jobInfoConsistent && ri.jobSumAccepted > 0 && ri.jobSigmaWeighted_mb > 0.0) {
            ri.sigmaGen_mb = ri.jobSigmaWeighted_mb;
            ri.sigmaErr_mb = ri.jobSigmaErr_mb;
            ri.sigmaSource = "jobinfo (nAccepted-weighted mean)";
        } else {
            std::cout << detail::warnLine() << "\n"
                      << "WARNING: TTree 'jobinfo' is inconsistent with hRunInfo:\n";
            for (const auto& w : why) std::cout << "  " << w << "\n";
            if (why.empty()) std::cout << "  no usable nAccepted/sigmaGen in jobinfo\n";
            std::cout << "  -> normalisation falls back to hRunInfo (sigma = sum/nJobs = " << ri.histSigma_mb
                      << " mb).\n"
                      << detail::warnLine() << std::endl;
        }
    } else {
        ri.jobInfoConsistent = true;
        ri.nAccepted = static_cast<double>(ri.jobSumAccepted);
        ri.nJobs = static_cast<double>(ri.jobEntries);
        ri.sigmaGen_mb = ri.jobSigmaWeighted_mb;
        ri.sigmaErr_mb = ri.jobSigmaErr_mb;
        ri.eCM_GeV = ri.jobECMSum_GeV / static_cast<double>(ri.jobEntries);
        ri.sigmaSource = "jobinfo (nAccepted-weighted mean; no hRunInfo)";
        std::cout << "Warning: hRunInfo missing; normalisation taken from TTree 'jobinfo'." << std::endl;
    }
    return ri;
}

// Summary lines (normalisation source, generator configuration, provenance) for stdout.
inline void printRunInfoDetails(const RunInfo& ri, std::ostream& os = std::cout) {
    os << "Normalization    : ";
    if (ri.hasLumi()) {
        os << TString::Format("sigmaGen = %.6g", ri.sigmaGen_mb).Data();
        if (ri.sigmaErr_mb >= 0.0) os << TString::Format(" +- %.2g", ri.sigmaErr_mb).Data();
        os << " mb from " << ri.sigmaSource;
        if (ri.hasJobInfo && ri.hasHist) {
            os << TString::Format(" | hRunInfo sum/nJobs = %.6g mb | jobinfo weighted mean = %.6g mb",
                                  ri.histSigma_mb, ri.jobSigmaWeighted_mb).Data();
        }
    } else if (ri.nAccepted > 0.0) {
        os << "nAccepted only (no cross section)";
    } else {
        os << "none (no hRunInfo / jobinfo)";
    }
    os << "\n";
    const std::string gen = ri.generatorLabel();
    os << "Generator label  : " << (gen.empty() ? "(unknown)" : gen) << "  [from " << ri.labelSource << "]\n";
    if (ri.hasJobInfo) {
        os << "jobinfo          : " << ri.jobEntries << " job(s), process " << ri.process << ", tune " << ri.tune
           << ", pTHatMin " << (ri.pTHatMin_GeV >= 0.0 ? TString::Format("%g GeV", ri.pTHatMin_GeV).Data() : "mixed")
           << ", EvtGen " << (ri.useEvtGen == 1 ? "on" : (ri.useEvtGen == 0 ? "off" : "mixed"))
           << ", PYTHIA " << (ri.pythiaVersions.empty() ? "?" : detail::join(ri.pythiaVersions, "/"))
           << ", code " << (ri.codeVersions.empty() ? "?" : detail::join(ri.codeVersions, "/"));
        if (ri.jobSumFailed >= 0) os << ", nFailed " << ri.jobSumFailed;
        if (ri.nDuplicateSeedJobs > 0) os << "  [" << ri.nDuplicateSeedJobs << " DUPLICATE-SEED job(s)!]";
        if (ri.nConfigs > 1) os << "  [" << ri.nConfigs << " MIXED configurations!]";
        os << "\n";
    } else {
        os << "jobinfo          : not present (older DDbar output)\n";
    }
    os.flush();
}

}  // namespace ddbar_ana

#endif  // DDBAR_ANA_COMMON_H
