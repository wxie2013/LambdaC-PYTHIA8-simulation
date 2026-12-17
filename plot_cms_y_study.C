// ============================================================================
// plot_cms_y_study.C
// CMS-like D0 -> K- pi+ two-track acceptance vs the D0 rapidity, and what a wider D0
// rapidity window buys for prompt D0-D0bar pairs.
//
//   root -l -b -q 'plot_cms_y_study.C+("output/ddbar_SoftQCD_CP5_5360GeV.root","figures/cms_acceptance")'
//
// Figure 1 (analytic; CMS_D0_Kpi_acceptance_vs_y.{pdf,png}): single-D0 acceptance vs |y(D0)|,
//          2D acceptance map and the efficiency weight w = 1/eps_acc.
// Figure 2 (needs the DDbar output; CMS_DDbar_pair_yield_neff_vs_ymax.{pdf,png}): pair-yield
//          gain and effective statistical power N_eff = (sum w)^2 / sum w^2 vs the D0 rapidity
//          cut y_max (|y1|, |y2| < y_max) for prompt OS same-hard-scattering correlated pairs
//          (category > 0) with pT,lead >= p1 and pT,sub >= p2 (the "(p1, p2) GeV/c" groups).
//
// Track acceptance used HERE (solid curves, the 2D map and ALL pair weights):
//     |eta_K|, |eta_pi| < 2.4   AND   pT_K, pT_pi > 0.7 GeV/c,
// integrated deterministically over a (cos theta*, phi*) grid of the isotropic decay.
// The dashed curves of Figure 1 (a) drop the track-pT cut (pT_trk > 0).
// NOTE: the |eta_trk| toy of analyze_DDbar.C / analyze_DDbar_pTgroups.C applies ONLY the
//       |eta_trk| < trk_eta_max cut by default (one random decay per D0), i.e. it corresponds
//       to the DASHED curves. Pass their optional trailing argument trk_pt_min = 0.7 to apply
//       the same pT_trk > 0.7 GeV/c cut as used here.
//
// The text annotations are computed from the curves / the input file (no hard-coded
// conclusions); the numbers are also printed to stdout. The input file is validated first:
// a missing or unreadable file / tree / branch prints an error and returns without output.
// Needs ddbar_ana_common.h (same directory as this macro).
// ============================================================================

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <limits>
#include <string>
#include <vector>

#include "TCanvas.h"
#include "TFile.h"
#include "TGraph.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TLatex.h"
#include "TLegend.h"
#include "TLine.h"
#include "TLorentzVector.h"
#include "TMath.h"
#include "TPad.h"
#include "TROOT.h"
#include "TString.h"
#include "TStyle.h"
#include "TSystem.h"
#include "TTree.h"

#include "ddbar_ana_common.h"

// Named namespace (not an anonymous one): cling merges anonymous namespaces of all macros
// loaded into one session, which made identically named helpers clash.
namespace cms_ystudy_detail {

// CMS-like track cuts of this study (see the file header).
constexpr double kTrkEtaMax   = 2.4;
constexpr double kTrkPtMinCMS = 0.7;  // GeV/c

// Two-track acceptance of D0 -> K- pi+ for a D0 with (ptD, |y|), averaged over a grid of
// isotropic decay angles: |eta_K|, |eta_pi| < kTrkEtaMax and pT_K, pT_pi > ptTrkMin (strict).
double calcAcc(double ptD, double absY, double ptTrkMin, int nCos = 120, int nPhi = 60) {
    using ddbar_ana::kMassD0;
    using ddbar_ana::kMassK;
    using ddbar_ana::kMassPi;
    const double pStar = ddbar_ana::d0KpiPStar();
    const double mt = std::hypot(kMassD0, ptD);
    TLorentzVector pD;
    pD.SetPxPyPzE(ptD, 0.0, mt * std::sinh(absY), mt * std::cosh(absY));
    const TVector3 bv = pD.BoostVector();

    const double eK  = std::hypot(kMassK, pStar);
    const double ePi = std::hypot(kMassPi, pStar);

    long pass = 0;
    const long tot = static_cast<long>(nCos) * nPhi;
    for (int ic = 0; ic < nCos; ++ic) {
        const double costh = -1.0 + 2.0 * (ic + 0.5) / nCos;
        const double sinth = std::sqrt(std::max(0.0, 1.0 - costh * costh));
        for (int ip = 0; ip < nPhi; ++ip) {
            const double phis = TMath::Pi() * (ip + 0.5) / nPhi;
            const double px = pStar * sinth * std::cos(phis);
            const double py = pStar * sinth * std::sin(phis);
            const double pz = pStar * costh;
            TLorentzVector k(px, py, pz, eK);
            TLorentzVector pi(-px, -py, -pz, ePi);
            k.Boost(bv);
            pi.Boost(bv);
            if (std::fabs(k.Eta()) < kTrkEtaMax && std::fabs(pi.Eta()) < kTrkEtaMax &&
                k.Pt() > ptTrkMin && pi.Pt() > ptTrkMin) {
                ++pass;
            }
        }
    }
    return static_cast<double>(pass) / static_cast<double>(tot);
}

void drawVLines(double ymin, double ymax, std::vector<TObject*>& owned) {
    const double xs[3] = {1.0, 2.0, 2.4};
    const int cols[3]  = {kGray + 2, kGreen + 3, kRed + 1};
    const int lsty[3]  = {3, 2, 2};
    for (int i = 0; i < 3; ++i) {
        TLine* ln = new TLine(xs[i], ymin, xs[i], ymax);
        owned.push_back(ln);
        ln->SetLineColor(cols[i]);
        ln->SetLineStyle(lsty[i]);
        ln->SetLineWidth(2);
        ln->Draw();
    }
}

double notANumber() { return std::numeric_limits<double>::quiet_NaN(); }

// First x (scanning upwards) at which f drops below fMin, linearly interpolated between the
// neighbouring grid points. Returns x[0] if f(x[0]) < fMin already, NaN if f never drops below.
double firstDropBelow(const std::vector<double>& x, const std::vector<double>& f, double fMin) {
    const std::size_t n = std::min(x.size(), f.size());
    for (std::size_t i = 0; i < n; ++i) {
        if (f[i] < fMin) {
            if (i == 0) return x[0];
            const double d = f[i - 1] - f[i];
            const double frac = (d > 0.0) ? (f[i - 1] - fMin) / d : 1.0;
            return x[i - 1] + frac * (x[i] - x[i - 1]);
        }
    }
    return notANumber();
}

// First x (scanning upwards) at which f reaches fMin, linearly interpolated. Returns x[0] if
// f(x[0]) >= fMin already, NaN if never.
double firstRiseAbove(const std::vector<double>& x, const std::vector<double>& f, double fMin) {
    const std::size_t n = std::min(x.size(), f.size());
    for (std::size_t i = 0; i < n; ++i) {
        if (f[i] >= fMin) {
            if (i == 0) return x[0];
            const double d = f[i] - f[i - 1];
            const double frac = (d > 0.0) ? (fMin - f[i - 1]) / d : 1.0;
            return x[i - 1] + frac * (x[i] - x[i - 1]);
        }
    }
    return notANumber();
}

std::string fmtNum(const char* fmt, double v) {
    return std::isfinite(v) ? std::string(TString::Format(fmt, v).Data()) : std::string("n/a");
}

// "a" or "a - b" (min and max of the finite values, printed with fmt); "n/a" if none.
std::string rangeText(const std::vector<double>& v, const char* fmt) {
    double lo = std::numeric_limits<double>::infinity();
    double hi = -lo;
    for (double x : v) {
        if (!std::isfinite(x)) continue;
        lo = std::min(lo, x);
        hi = std::max(hi, x);
    }
    if (!(lo <= hi)) return "n/a";
    const std::string a = fmtNum(fmt, lo);
    const std::string b = fmtNum(fmt, hi);
    return (a == b) ? a : a + " - " + b;
}

} // namespace cms_ystudy_detail

void plot_cms_y_study(
    const char* infile = "output/ddbar_SoftQCD_CP5_5360GeV.root",
    const char* outdir = "figures/cms_acceptance"
) {
    using namespace cms_ystudy_detail;

    // =========================================================================
    // Open and validate the input first (Figure 2 needs it): fail gracefully.
    // =========================================================================
    if (!infile || !infile[0] || !outdir || !outdir[0]) {
        std::cerr << "plot_cms_y_study: ERROR: empty input file or output directory name." << std::endl;
        return;
    }
    TFile* fin = TFile::Open(infile, "READ");
    if (!fin || fin->IsZombie()) {
        std::cerr << "plot_cms_y_study: ERROR: cannot open input file '" << infile
                  << "' -> no figures produced." << std::endl;
        delete fin;
        return;
    }
    TTree* t = nullptr;
    fin->GetObject("ddbar", t);
    if (!t) {
        std::cerr << "plot_cms_y_study: ERROR: TTree 'ddbar' not found in '" << infile
                  << "' -> no figures produced." << std::endl;
        fin->Close();
        delete fin;
        return;
    }
    const char* const requiredBranches[] = {"pt1", "pt2", "y1", "y2", "is_OS", "bhadr_decay1",
                                            "bhadr_decay2", "category", "same_hard_scattering"};
    std::string missing;
    for (const char* b : requiredBranches) {
        if (!t->GetBranch(b)) missing += (missing.empty() ? "" : ", ") + std::string(b);
    }
    if (!missing.empty()) {
        std::cerr << "plot_cms_y_study: ERROR: TTree 'ddbar' in '" << infile << "' lacks branch(es) "
                  << missing << " -> no figures produced." << std::endl;
        fin->Close();
        delete fin;
        return;
    }
    Float_t pt1 = 0.f, pt2 = 0.f, y1 = 0.f, y2 = 0.f;
    Bool_t is_OS = kFALSE, b1 = kFALSE, b2 = kFALSE, same_hard = kFALSE;
    Int_t cat = 0;
    // Typed SetBranchAddress calls check the leaf types (pt/y: /F, flags: /O, category: /I).
    const Int_t branchStatus[] = {
        t->SetBranchAddress("pt1", &pt1), t->SetBranchAddress("pt2", &pt2),
        t->SetBranchAddress("y1", &y1),   t->SetBranchAddress("y2", &y2),
        t->SetBranchAddress("is_OS", &is_OS),
        t->SetBranchAddress("bhadr_decay1", &b1), t->SetBranchAddress("bhadr_decay2", &b2),
        t->SetBranchAddress("category", &cat),
        t->SetBranchAddress("same_hard_scattering", &same_hard)};
    for (Int_t st : branchStatus) {
        if (st < 0) {
            std::cerr << "plot_cms_y_study: ERROR: unexpected branch types in TTree 'ddbar' of '" << infile
                      << "' -> no figures produced." << std::endl;
            t->ResetBranchAddresses();
            fin->Close();
            delete fin;
            return;
        }
    }
    gROOT->cd();  // all histograms / graphs below live in memory, not in the input file
    const ddbar_ana::RunInfo ri = ddbar_ana::readRunInfo(fin, infile, t->GetEntries());

    gSystem->mkdir(outdir, kTRUE);
    if (gSystem->AccessPathName(outdir)) {
        std::cerr << "plot_cms_y_study: ERROR: cannot create output directory '" << outdir << "'." << std::endl;
        t->ResetBranchAddresses();
        fin->Close();
        delete fin;
        return;
    }

    gROOT->SetBatch(kTRUE);
    gStyle->SetOptStat(0);
    gStyle->SetPalette(kBird);
    const std::string odir(outdir);

    const int nYBins = 50;
    const double yMaxGrid = 2.50;

    struct PtSlice { double ptRep; const char* label; int color; int marker; };
    const std::vector<PtSlice> slices = {
        {1.45, "p_{T} = 1.5 GeV/c", kRed + 1,     20},
        {2.45, "p_{T} = 2.5 GeV/c", kOrange + 7,  21},
        {3.80, "p_{T} = 3.8 GeV/c", kGreen + 2,   22},
        {6.50, "p_{T} = 6.5 GeV/c", kBlue + 1,    23},
        {12.0, "p_{T} = 12 GeV/c",  kViolet + 1,  33}
    };

    std::vector<TObject*> owned;  // deleted after SaveAs so repeat calls in one session do not leak

    TCanvas* c1 = new TCanvas("c_cms_acc", "CMS D0->Kpi acceptance vs |y(D0)|", 1900, 630);
    c1->Divide(3, 1, 0.006, 0.01);

    // --- Panel 1: 1D Acceptance vs |y(D0)| ---
    c1->cd(1);
    gPad->SetLeftMargin(0.14);
    gPad->SetRightMargin(0.04);
    gPad->SetTopMargin(0.10);
    gPad->SetBottomMargin(0.13);
    gPad->SetGridy(1);

    TH1D* f1 = new TH1D("f1", ";|y(D^{0})|;D^{0} #rightarrow K^{#minus}#pi^{+} two-track acceptance #varepsilon_{acc}", nYBins, 0.0, yMaxGrid);
    f1->SetDirectory(nullptr);
    owned.push_back(f1);
    f1->SetMinimum(0.0);
    f1->SetMaximum(1.42);
    f1->GetXaxis()->SetTitleSize(0.048);
    f1->GetYaxis()->SetTitleSize(0.046);
    f1->GetXaxis()->SetLabelSize(0.042);
    f1->GetYaxis()->SetLabelSize(0.042);
    f1->GetYaxis()->SetTitleOffset(1.35);
    f1->Draw("AXIS");
    drawVLines(0.0, 1.05, owned);

    TLegend* leg1 = new TLegend(0.16, 0.72, 0.94, 0.88);
    owned.push_back(leg1);
    leg1->SetNColumns(2);
    leg1->SetBorderSize(0);
    leg1->SetFillStyle(0);
    leg1->SetTextSize(0.032);

    std::vector<double> yGrid(nYBins, 0.0);                                    // bin centres
    std::vector<std::vector<double>> acc07(slices.size(), std::vector<double>(nYBins, 0.0));
    std::vector<TGraph*> grs_w;
    for (size_t s = 0; s < slices.size(); ++s) {
        TGraph* gSolid = new TGraph(nYBins);
        TGraph* gDash  = new TGraph(nYBins);
        owned.push_back(gSolid);
        owned.push_back(gDash);
        std::vector<double> wy, ww;
        for (int b = 0; b < nYBins; ++b) {
            const double y = (b + 0.5) * (yMaxGrid / nYBins);
            const double a07 = calcAcc(slices[s].ptRep, y, kTrkPtMinCMS);
            const double a00 = calcAcc(slices[s].ptRep, y, 0.0);
            yGrid[b] = y;
            acc07[s][b] = a07;
            gSolid->SetPoint(b, y, a07);
            gDash->SetPoint(b, y, a00);
            if (a07 > 0.002) {
                wy.push_back(y);
                ww.push_back(1.0 / a07);
            }
        }
        gSolid->SetLineColor(slices[s].color);
        gSolid->SetLineWidth(3);
        gSolid->Draw("L SAME");

        gDash->SetLineColor(slices[s].color);
        gDash->SetLineWidth(2);
        gDash->SetLineStyle(2);
        if (s == 0 || s == 2) gDash->Draw("L SAME");

        TGraph* gW = new TGraph(static_cast<int>(wy.size()), wy.data(), ww.data());
        owned.push_back(gW);
        gW->SetLineColor(slices[s].color);
        gW->SetLineWidth(3);
        grs_w.push_back(gW);

        leg1->AddEntry(gSolid, slices[s].label, "l");
    }
    TGraph* dummyDash = new TGraph();
    owned.push_back(dummyDash);
    dummyDash->SetLineColor(kBlack);
    dummyDash->SetLineStyle(2);
    dummyDash->SetLineWidth(2);
    leg1->AddEntry(dummyDash, "Dashed: p_{T,trk} > 0", "l");
    leg1->Draw();

    TLatex tx;
    tx.SetNDC();
    tx.SetTextFont(42);
    tx.SetTextSize(0.037);
    tx.DrawLatex(0.14, 0.92, "(a) Single-D^{0} acceptance (solid: |#eta_{K,#pi}|<2.4, p_{T,trk}>0.7)");
    tx.SetTextSize(0.031);
    tx.SetTextColor(kGray + 2);
    tx.DrawLatex(0.42, 0.66, "|y|=1.0");
    tx.SetTextColor(kGreen + 3);
    tx.DrawLatex(0.71, 0.66, "|y|=2.0");
    tx.SetTextColor(kRed + 1);
    tx.DrawLatex(0.84, 0.66, "|y|=2.4");

    // --- Panel 2: 2D Acceptance Map ---
    c1->cd(2);
    gPad->SetLeftMargin(0.12);
    gPad->SetRightMargin(0.18);
    gPad->SetTopMargin(0.10);
    gPad->SetBottomMargin(0.13);

    const int nPtBins2D = 44;
    TH2D* h2Acc = new TH2D(
        "h2Acc",
        ";|y(D^{0})|;p_{T}(D^{0}) [GeV/c];#varepsilon_{acc} (|#eta_{K,#pi}|<2.4, p_{T,trk}>0.7 GeV/c)",
        nYBins, 0.0, yMaxGrid,
        nPtBins2D, 1.0, 12.0
    );
    h2Acc->SetDirectory(nullptr);
    owned.push_back(h2Acc);
    for (int ix = 1; ix <= nYBins; ++ix) {
        const double y = h2Acc->GetXaxis()->GetBinCenter(ix);
        for (int iy = 1; iy <= nPtBins2D; ++iy) {
            const double pt = h2Acc->GetYaxis()->GetBinCenter(iy);
            h2Acc->SetBinContent(ix, iy, calcAcc(pt, y, kTrkPtMinCMS, 90, 45));
        }
    }
    h2Acc->SetMinimum(0.0);
    h2Acc->SetMaximum(1.0);
    h2Acc->GetXaxis()->SetTitleSize(0.048);
    h2Acc->GetYaxis()->SetTitleSize(0.048);
    h2Acc->GetZaxis()->SetTitleSize(0.042);
    h2Acc->GetXaxis()->SetLabelSize(0.042);
    h2Acc->GetYaxis()->SetLabelSize(0.042);
    h2Acc->GetZaxis()->SetLabelSize(0.038);
    h2Acc->GetYaxis()->SetTitleOffset(1.12);
    h2Acc->GetZaxis()->SetTitleOffset(1.22);
    h2Acc->Draw("COLZ");

    TH2D* h2Cont = static_cast<TH2D*>(h2Acc->Clone("h2Cont"));
    h2Cont->SetDirectory(nullptr);
    owned.push_back(h2Cont);
    const double levels[4] = {0.05, 0.20, 0.50, 0.75};
    h2Cont->SetContour(4, levels);
    h2Cont->SetLineColor(kBlack);
    h2Cont->SetLineWidth(2);
    h2Cont->SetLineStyle(2);
    h2Cont->Draw("CONT3 SAME");
    drawVLines(1.0, 12.0, owned);

    tx.SetTextColor(kBlack);
    tx.SetTextSize(0.037);
    tx.DrawLatex(0.12, 0.92, "(b) 2D acceptance & 5%, 20%, 50%, 75% contours");

    // --- Panel 3: Correction Weight 1 / eps_acc vs |y(D0)| ---
    c1->cd(3);
    gPad->SetLeftMargin(0.14);
    gPad->SetRightMargin(0.04);
    gPad->SetTopMargin(0.10);
    gPad->SetBottomMargin(0.13);
    gPad->SetLogy(1);
    gPad->SetGridy(1);

    TH1D* f3 = new TH1D("f3", ";|y(D^{0})|;Single-D^{0} efficiency weight  w = 1 / #varepsilon_{acc}", nYBins, 0.0, yMaxGrid);
    f3->SetDirectory(nullptr);
    owned.push_back(f3);
    f3->SetMinimum(1.0);
    f3->SetMaximum(500.0);
    f3->GetXaxis()->SetTitleSize(0.048);
    f3->GetYaxis()->SetTitleSize(0.046);
    f3->GetXaxis()->SetLabelSize(0.042);
    f3->GetYaxis()->SetLabelSize(0.042);
    f3->GetYaxis()->SetTitleOffset(1.32);
    f3->Draw("AXIS");
    drawVLines(1.0, 500.0, owned);

    for (TGraph* gW : grs_w) gW->Draw("L SAME");

    // Weight thresholds computed from the curves (was the hard-coded claim "Diverges for
    // |y(D0)| > 2.1 at low pT"): |y| above which w = 1/eps_acc exceeds wThr[i].
    const double wThr[3] = {2.0, 10.0, 100.0};
    std::vector<std::vector<double>> yAboveW(slices.size(), std::vector<double>(3, 0.0));
    for (size_t s = 0; s < slices.size(); ++s) {
        for (int i = 0; i < 3; ++i) yAboveW[s][i] = firstDropBelow(yGrid, acc07[s], 1.0 / wThr[i]);
    }
    const size_t sLow = 0;  // lowest-pT slice
    std::string wText;
    if (std::isfinite(yAboveW[sLow][1])) {
        wText = TString::Format("w > %g for |y(D^{0})| > %.2f at %s", wThr[1], yAboveW[sLow][1], slices[sLow].label).Data();
    } else {
        wText = TString::Format("w < %g for all |y(D^{0})| < %.1f at %s", wThr[1], yMaxGrid, slices[sLow].label).Data();
    }

    tx.SetTextColor(kBlack);
    tx.SetTextSize(0.037);
    tx.DrawLatex(0.14, 0.92, "(c) Weight blow-up w = 1/#varepsilon_{acc} near tracker edge");
    tx.SetTextSize(0.034);
    tx.DrawLatex(0.17, 0.81, "Pair weight = w_{1} #times w_{2}  (variance #propto w_{1}^{2} w_{2}^{2})");
    ddbar_ana::drawLatexFitted(tx, 0.17, 0.73, wText, 0.78);

    c1->SaveAs((odir + "/CMS_D0_Kpi_acceptance_vs_y.pdf").c_str());
    c1->SaveAs((odir + "/CMS_D0_Kpi_acceptance_vs_y.png").c_str());

    const std::ios_base::fmtflags oldFlags = std::cout.flags();
    const std::streamsize oldPrec = std::cout.precision();
    std::cout << "\nplot_cms_y_study: Figure 1 acceptance model (|eta_K,pi| < " << kTrkEtaMax
              << ", pT_K,pi > " << kTrkPtMinCMS << " GeV/c; deterministic decay-angle grid)\n"
              << "  |y(D0)| above which the weight w = 1/eps_acc exceeds 2 / 10 / 100"
              << " (interpolated on the " << nYBins << "-point |y| grid; n/a = never below |y| = "
              << yMaxGrid << "):\n";
    std::cout << "    " << std::left << std::setw(18) << "pT(D0) [GeV/c]" << std::right << std::setw(16)
              << "eps(|y|=" + fmtNum("%.3f", yGrid[0]) + ")" << std::setw(10) << "w>2" << std::setw(10) << "w>10"
              << std::setw(10) << "w>100" << "\n";
    for (size_t s = 0; s < slices.size(); ++s) {
        std::cout << "    " << std::left << std::setw(18) << fmtNum("%.2f", slices[s].ptRep) << std::right
                  << std::setw(16) << fmtNum("%.3f", acc07[s][0]) << std::setw(10) << fmtNum("%.2f", yAboveW[s][0])
                  << std::setw(10) << fmtNum("%.2f", yAboveW[s][1]) << std::setw(10) << fmtNum("%.2f", yAboveW[s][2])
                  << "\n";
    }
    std::cout << "  Panel (c) text: \"" << wText << "\"" << std::endl;

    // =========================================================================
    // Pair lookup & Figure 2
    // =========================================================================
    const int nYTab = 60, nPtTab = 100;
    std::vector<double> accTab(nYTab * nPtTab, 0.0);
    for (int iy = 0; iy < nYTab; ++iy) {
        const double y = (iy + 0.5) * (2.4 / nYTab);
        for (int ip = 0; ip < nPtTab; ++ip) {
            const double pt = 1.0 + (ip + 0.5) * 0.2;
            accTab[iy * nPtTab + ip] = calcAcc(pt, y, kTrkPtMinCMS, 80, 40);
        }
    }
    auto lookupAcc = [&](double pt, double absY) -> double {
        if (absY >= 2.4) return 0.0;
        int iy = std::clamp(static_cast<int>(absY / (2.4 / nYTab)), 0, nYTab - 1);
        int ip = std::clamp(static_cast<int>((pt - 1.0) / 0.2), 0, nPtTab - 1);
        return accTab[iy * nPtTab + ip];
    };

    struct Grp { float p1, p2; const char* name; int color; int marker; };
    const std::vector<Grp> grps = {
        {5.0f,  1.0f, "(5, 1) GeV/c",  kRed + 1,    20},
        {5.0f,  2.0f, "(5, 2) GeV/c",  kOrange + 7, 21},
        {3.0f,  3.0f, "(3, 3) GeV/c",  kGreen + 2,  22},
        {6.0f,  3.0f, "(6, 3) GeV/c",  kBlue + 1,   23},
        {10.0f, 1.0f, "(10, 1) GeV/c", kMagenta + 1,24},
        {10.0f, 3.0f, "(10, 3) GeV/c", kViolet + 1, 33}
    };

    const int nCuts = 15;
    std::vector<double> yCuts(nCuts);
    for (int k = 0; k < nCuts; ++k) yCuts[k] = 1.0 + 0.1 * k;
    const int kRef20 = 10;          // y_max = 2.0
    const int kLast  = nCuts - 1;   // y_max = 2.4

    std::vector<std::vector<double>> nTru(grps.size(), std::vector<double>(nCuts, 0.0));
    std::vector<std::vector<double>> nRec(grps.size(), std::vector<double>(nCuts, 0.0));
    std::vector<std::vector<double>> sumW(grps.size(), std::vector<double>(nCuts, 0.0));
    std::vector<std::vector<double>> sumW2(grps.size(), std::vector<double>(nCuts, 0.0));

    const Long64_t nEnt = t->GetEntries();
    for (Long64_t i = 0; i < nEnt; ++i) {
        t->GetEntry(i);
        if (!is_OS || b1 || b2 || !same_hard || cat <= 0) continue;
        if (pt1 >= 100.0f || pt2 >= 100.0f) continue;
        const double ay = std::max(std::fabs(y1), std::fabs(y2));
        if (ay >= 2.4) continue;

        const double ep = lookupAcc(pt1, std::fabs(y1)) * lookupAcc(pt2, std::fabs(y2));
        for (size_t g = 0; g < grps.size(); ++g) {
            if (pt1 < grps[g].p1 || pt2 < grps[g].p2) continue;
            for (int k = 0; k < nCuts; ++k) {
                if (ay >= yCuts[k]) continue;
                nTru[g][k] += 1.0;
                nRec[g][k] += ep;
                if (ep > 1e-4) {
                    sumW[g][k]  += 1.0;
                    sumW2[g][k] += 1.0 / ep;
                }
            }
        }
    }

    // Groups without pairs in the reference window |y| < 1.0 cannot be normalised: skip them.
    std::vector<bool> grpOK(grps.size(), true);
    std::vector<std::vector<double>> nEff(grps.size(), std::vector<double>(nCuts, 0.0));
    for (size_t g = 0; g < grps.size(); ++g) {
        grpOK[g] = nTru[g][0] > 0.0 && nRec[g][0] > 0.0 && sumW2[g][0] > 0.0;
        if (!grpOK[g]) {
            std::cout << "Warning: plot_cms_y_study: no usable pairs for group " << grps[g].name
                      << " at |y| < 1.0 -> group not drawn." << std::endl;
            continue;
        }
        for (int k = 0; k < nCuts; ++k) {
            nEff[g][k] = (sumW2[g][k] > 0.0) ? (sumW[g][k] * sumW[g][k]) / sumW2[g][k] : 0.0;
        }
    }

    // Numbers behind the Figure 2 annotations (were hard-coded claims before).
    std::vector<double> reco95(grps.size(), notANumber());     // y_max where reco = 95% of reco(2.4)
    std::vector<int>    kPeak(grps.size(), -1);                // argmax_k N_eff
    std::vector<double> yPeakOK, endRatioOK, reco95OK;         // over the drawable groups
    bool anyPeakInside = false;
    for (size_t g = 0; g < grps.size(); ++g) {
        if (!grpOK[g]) continue;
        std::vector<double> frac(nCuts, 0.0);
        for (int k = 0; k < nCuts; ++k) frac[k] = nRec[g][k] / nRec[g][kLast];
        reco95[g] = firstRiseAbove(yCuts, frac, 0.95);
        int kp = 0;
        for (int k = 1; k < nCuts; ++k) {
            if (nEff[g][k] > nEff[g][kp]) kp = k;
        }
        kPeak[g] = kp;
        if (kp < kLast) anyPeakInside = true;
        yPeakOK.push_back(yCuts[kp]);
        endRatioOK.push_back(nEff[g][kp] > 0.0 ? nEff[g][kLast] / nEff[g][kp] : notANumber());
        reco95OK.push_back(reco95[g]);
    }

    TCanvas* c2 = new TCanvas("c_cms_pair", "CMS DDbar pair gain and N_eff vs y_max", 1480, 640);
    c2->Divide(2, 1, 0.01, 0.01);

    // --- Panel 1 ---
    c2->cd(1);
    gPad->SetLeftMargin(0.14);
    gPad->SetRightMargin(0.04);
    gPad->SetTopMargin(0.10);
    gPad->SetBottomMargin(0.13);
    gPad->SetGridy(1);

    TH1D* fp1 = new TH1D("fp1", ";Max D^{0} rapidity cut  y_{max}  (|y_{1,2}(D^{0})| < y_{max});Pair yield relative to |y(D^{0})| < 1.0", 14, 1.0, 2.4);
    fp1->SetDirectory(nullptr);
    owned.push_back(fp1);
    fp1->SetMinimum(0.8);
    fp1->SetMaximum(4.3);
    fp1->GetXaxis()->SetTitleSize(0.046);
    fp1->GetYaxis()->SetTitleSize(0.046);
    fp1->GetXaxis()->SetLabelSize(0.042);
    fp1->GetYaxis()->SetLabelSize(0.042);
    fp1->GetYaxis()->SetTitleOffset(1.30);
    fp1->Draw("AXIS");

    TLine* lv20_a = new TLine(2.0, 0.8, 2.0, 4.3);
    owned.push_back(lv20_a);
    lv20_a->SetLineColor(kGreen + 3); lv20_a->SetLineStyle(2); lv20_a->SetLineWidth(2); lv20_a->Draw();

    TLegend* leg2 = new TLegend(0.17, 0.52, 0.65, 0.87);
    owned.push_back(leg2);
    leg2->SetBorderSize(0);
    leg2->SetFillStyle(0);
    leg2->SetTextSize(0.033);

    for (size_t g = 0; g < grps.size(); ++g) {
        if (!grpOK[g]) continue;
        TGraph* gRec = new TGraph(nCuts);
        TGraph* gTru = new TGraph(nCuts);
        owned.push_back(gRec);
        owned.push_back(gTru);
        for (int k = 0; k < nCuts; ++k) {
            gRec->SetPoint(k, yCuts[k], nRec[g][k] / nRec[g][0]);
            gTru->SetPoint(k, yCuts[k], nTru[g][k] / nTru[g][0]);
        }
        gRec->SetLineColor(grps[g].color);
        gRec->SetMarkerColor(grps[g].color);
        gRec->SetMarkerStyle(grps[g].marker);
        gRec->SetMarkerSize(0.9);
        gRec->SetLineWidth(3);
        gRec->Draw("LP SAME");

        if (g == 0 || g == 2) {
            gTru->SetLineColor(grps[g].color);
            gTru->SetLineStyle(2);
            gTru->SetLineWidth(2);
            gTru->Draw("L SAME");
        }
        leg2->AddEntry(gRec, Form("%s (reco K#pi)", grps[g].name), "lp");
    }
    TGraph* dumTru = new TGraph();
    owned.push_back(dumTru);
    dumTru->SetLineColor(kBlack); dumTru->SetLineStyle(2); dumTru->SetLineWidth(2);
    leg2->AddEntry(dumTru, "Dashed: generator truth D^{0}#bar{D}^{0}", "l");
    leg2->Draw();

    tx.SetTextColor(kBlack);
    tx.SetTextSize(0.037);
    tx.DrawLatex(0.14, 0.92, "(a) Truth D^{0}#bar{D}^{0} vs. reconstructable (K#pi)(K#pi) pair gain");
    tx.SetTextSize(0.033);
    tx.SetTextColor(kGreen + 3);
    // Computed (was the hard-coded claim "Reco plateaus above y_max ~ 2.0").
    if (!reco95OK.empty()) {
        ddbar_ana::drawLatexFitted(tx, 0.46, 0.255, "Reco reaches 95% of its y_{max} = 2.4 yield", 0.50);
        ddbar_ana::drawLatexFitted(tx, 0.46, 0.195, "at y_{max} #approx " + rangeText(reco95OK, "%.2f"), 0.50);
    }

    // --- Panel 2 ---
    c2->cd(2);
    gPad->SetLeftMargin(0.14);
    gPad->SetRightMargin(0.04);
    gPad->SetTopMargin(0.10);
    gPad->SetBottomMargin(0.13);
    gPad->SetGridy(1);

    TH1D* fp2 = new TH1D("fp2", ";Max D^{0} rapidity cut  y_{max}  (|y_{1,2}(D^{0})| < y_{max});Effective statistical power  N_{eff}(y_{max}) / N_{eff}(1.0)", 14, 1.0, 2.4);
    fp2->SetDirectory(nullptr);
    owned.push_back(fp2);
    fp2->SetMinimum(0.5);
    fp2->SetMaximum(3.1);
    fp2->GetXaxis()->SetTitleSize(0.046);
    fp2->GetYaxis()->SetTitleSize(0.046);
    fp2->GetXaxis()->SetLabelSize(0.042);
    fp2->GetYaxis()->SetLabelSize(0.042);
    fp2->GetYaxis()->SetTitleOffset(1.30);
    fp2->Draw("AXIS");

    TLine* lv20_b = new TLine(2.0, 0.5, 2.0, 3.1);
    owned.push_back(lv20_b);
    lv20_b->SetLineColor(kGreen + 3); lv20_b->SetLineStyle(2); lv20_b->SetLineWidth(2); lv20_b->Draw();

    TLegend* leg3 = new TLegend(0.17, 0.60, 0.55, 0.87);
    owned.push_back(leg3);
    leg3->SetBorderSize(0);
    leg3->SetFillStyle(0);
    leg3->SetTextSize(0.033);

    for (size_t g = 0; g < grps.size(); ++g) {
        if (!grpOK[g]) continue;
        TGraph* gNeff = new TGraph(nCuts);
        owned.push_back(gNeff);
        const double baseNeff = nEff[g][0];
        for (int k = 0; k < nCuts; ++k) {
            gNeff->SetPoint(k, yCuts[k], nEff[g][k] / baseNeff);
        }
        gNeff->SetLineColor(grps[g].color);
        gNeff->SetMarkerColor(grps[g].color);
        gNeff->SetMarkerStyle(grps[g].marker);
        gNeff->SetMarkerSize(0.9);
        gNeff->SetLineWidth(3);
        gNeff->Draw("LP SAME");
        leg3->AddEntry(gNeff, grps[g].name, "lp");
    }
    leg3->Draw();

    tx.SetTextColor(kBlack);
    tx.SetTextSize(0.037);
    tx.DrawLatex(0.14, 0.92, "(b) Efficiency-weighted statistical power N_{eff} = (#Sigmaw)^{2}/#Sigmaw^{2}");
    tx.SetTextSize(0.033);
    tx.SetTextColor(kRed + 1);
    // Computed from the N_eff curves (was the hard-coded claim "N_eff peaks at y_max ~ 2.0 - 2.1,
    // then plunges at 2.3 - 2.4").
    double minEndRatio = 1.0;
    for (double r : endRatioOK) {
        if (std::isfinite(r)) minEndRatio = std::min(minEndRatio, r);
    }
    if (!yPeakOK.empty()) {
        if (anyPeakInside) {
            ddbar_ana::drawLatexFitted(tx, 0.41, 0.34, "N_{eff} peaks at y_{max} #approx " + rangeText(yPeakOK, "%.1f") + ",", 0.55);
            ddbar_ana::drawLatexFitted(tx, 0.41, 0.27, "N_{eff}(y_{max} = 2.4) = " + rangeText(endRatioOK, "%.2f") + " #times peak", 0.55);
            if (minEndRatio < 0.995) {
                ddbar_ana::drawLatexFitted(tx, 0.41, 0.20, "(large 1/(#varepsilon_{1}#varepsilon_{2}) edge weights)", 0.55);
            }
        } else {
            ddbar_ana::drawLatexFitted(tx, 0.41, 0.34, "N_{eff} still rising at y_{max} = 2.4", 0.55);
        }
    }

    c2->SaveAs((odir + "/CMS_DDbar_pair_yield_neff_vs_ymax.pdf").c_str());
    c2->SaveAs((odir + "/CMS_DDbar_pair_yield_neff_vs_ymax.png").c_str());

    std::cout << "\nplot_cms_y_study: Figure 2 (" << infile << ", " << nEnt << " pairs read; prompt OS"
              << " same-hard-scattering correlated pairs, |y1,2(D0)| < y_max;\n"
              << "  reco = sum of eps1*eps2 with the pT_trk > " << kTrkPtMinCMS << " GeV/c acceptance;"
              << " gains relative to y_max = 1.0; N_eff = (sum w)^2 / sum w^2):\n";
    ddbar_ana::printRunInfoDetails(ri);
    std::cout << "    " << std::left << std::setw(15) << "group" << std::right << std::setw(12) << "N_true(1.0)"
              << std::setw(11) << "reco(2.0)" << std::setw(11) << "reco(2.4)" << std::setw(12) << "truth(2.4)"
              << std::setw(15) << "reco95%@y_max" << std::setw(14) << "Neff peak@" << std::setw(13) << "Neff(peak)"
              << std::setw(17) << "Neff(2.4)/peak" << "\n";
    for (size_t g = 0; g < grps.size(); ++g) {
        std::cout << "    " << std::left << std::setw(15) << grps[g].name << std::right;
        if (!grpOK[g]) {
            std::cout << std::setw(12) << nTru[g][0] << "   (no usable pairs: not drawn)\n";
            continue;
        }
        const int kp = kPeak[g];
        std::cout << std::setw(12) << std::fixed << std::setprecision(0) << nTru[g][0]
                  << std::setw(11) << fmtNum("%.3f", nRec[g][kRef20] / nRec[g][0])
                  << std::setw(11) << fmtNum("%.3f", nRec[g][kLast] / nRec[g][0])
                  << std::setw(12) << fmtNum("%.3f", nTru[g][kLast] / nTru[g][0])
                  << std::setw(15) << fmtNum("%.2f", reco95[g])
                  << std::setw(14) << fmtNum("%.1f", yCuts[kp])
                  << std::setw(13) << fmtNum("%.3f", nEff[g][kp] / nEff[g][0])
                  << std::setw(17) << fmtNum("%.3f", nEff[g][kLast] / nEff[g][kp]) << "\n";
    }
    std::cout.flags(oldFlags);
    std::cout.precision(oldPrec);
    std::cout << "  (columns: reco/truth = yield(y_max)/yield(1.0); reco95%@y_max = y_max where the reco yield"
              << " reaches 95% of its y_max = 2.4 value;\n"
              << "   Neff peak@ = y_max of the N_eff maximum; Neff(peak) = N_eff(peak)/N_eff(1.0))" << std::endl;
    std::cout << "  Panel (a) text: reco 95% at y_max ~ " << rangeText(reco95OK, "%.2f") << "\n"
              << "  Panel (b) text: N_eff peak at y_max ~ " << rangeText(yPeakOK, "%.1f")
              << ", N_eff(2.4)/N_eff(peak) = " << rangeText(endRatioOK, "%.2f")
              << (anyPeakInside ? "" : " (no peak below 2.4: still rising)") << std::endl;
    std::cout << "  Figures written to " << odir << "/" << std::endl;

    delete c2;
    delete c1;
    for (TObject* obj : owned) delete obj;
    t->ResetBranchAddresses();
    fin->Close();
    delete fin;
}
