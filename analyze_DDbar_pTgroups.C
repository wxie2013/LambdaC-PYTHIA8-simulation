// analyze_DDbar_pTgroups.C
// Same-scattering / scattering-origin D0-D0bar delta_phi and xT distributions (per accepted event
// and differential cross section dsigma/dX), for a list of (pT,lead, pT,sub) threshold groups,
// from TTree "ddbar" written by DDbar.C. Needs ddbar_ana_common.h (shared helpers) in the same
// directory.
#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <string>
#include <vector>

#include "TCanvas.h"
#include "TFile.h"
#include "TH1D.h"
#include "TLatex.h"
#include "TLegend.h"
#include "TMath.h"
#include "TPad.h"
#include "TROOT.h"
#include "TRandom3.h"
#include "TStyle.h"
#include "TSystem.h"
#include "TTree.h"

#include "ddbar_ana_common.h"

// Macro-specific helpers. This is a NAMED namespace (not an anonymous one) so that this macro,
// analyze_DDbar.C and plot_cms_y_study.C can be compiled with ACLiC and loaded into one ROOT
// session without clashing definitions.
namespace ana_ptgroups_detail {

using namespace ddbar_ana;

struct PtGroupSpec {
    float pt1_min;
    float pt2_min;
    std::string tag;
    std::string label;
};

// Set of derived differential distributions for one pT group: either per-event yields
// (1/N_evt) dN/dX (`pe`) or differential cross sections dsigma/dX (`xs`, in ub/rad or ub).
struct DerivedSet {
    TH1D* dphi_os = nullptr;
    TH1D* dphi_corr = nullptr;
    TH1D* dphi_ss = nullptr;
    TH1D* dphi_sub = nullptr;
    TH1D* dphi_cat0 = nullptr;
    TH1D* dphi_cat1 = nullptr;
    TH1D* dphi_cat2 = nullptr;
    TH1D* dphi_cat3 = nullptr;
    TH1D* dphi_mpi = nullptr;
    TH1D* dphi_diff = nullptr;
    TH1D* dphi_samesys = nullptr;
    TH1D* dphi_other = nullptr;

    TH1D* xT_os = nullptr;
    TH1D* xT_corr = nullptr;
    TH1D* xT_ss = nullptr;
    TH1D* xT_sub = nullptr;
    TH1D* xT_cat0 = nullptr;
    TH1D* xT_cat1 = nullptr;
    TH1D* xT_cat2 = nullptr;
    TH1D* xT_cat3 = nullptr;
    TH1D* xT_mpi = nullptr;
    TH1D* xT_diff = nullptr;
    TH1D* xT_samesys = nullptr;
    TH1D* xT_other = nullptr;
};

struct GroupHists {
    TH1D* dphi_os = nullptr;
    TH1D* dphi_corr = nullptr;
    TH1D* dphi_ss = nullptr;
    TH1D* dphi_cat0 = nullptr;
    TH1D* dphi_cat1 = nullptr;
    TH1D* dphi_cat2 = nullptr;
    TH1D* dphi_cat3 = nullptr;
    // Scattering-origin decomposition of prompt OS pairs:
    //   corr  (A): same parton system AND same ccbar vertex (category > 0)
    //   mpi   (A'): subset of A whose system is a secondary MPI (parton_sys > 0)
    //   diff  (B): c and cbar from different MPI scatterings (parton_sys1 != parton_sys2, both >= 0)
    //   samesys (C1): same parton system but c and cbar from different ccbar pairs
    //                 (e.g. extra g->ccbar in that scattering's shower; category == 0)
    //   other (C2): remainder (beam-remnant / unresolved charm)
    TH1D* dphi_mpi = nullptr;
    TH1D* dphi_diff = nullptr;
    TH1D* dphi_samesys = nullptr;
    TH1D* dphi_other = nullptr;

    TH1D* xT_os = nullptr;
    TH1D* xT_corr = nullptr;
    TH1D* xT_ss = nullptr;
    TH1D* xT_cat0 = nullptr;
    TH1D* xT_cat1 = nullptr;
    TH1D* xT_cat2 = nullptr;
    TH1D* xT_cat3 = nullptr;
    TH1D* xT_mpi = nullptr;
    TH1D* xT_diff = nullptr;
    TH1D* xT_samesys = nullptr;
    TH1D* xT_other = nullptr;

    DerivedSet pe;  // (1/N_evt) dN/dX
    DerivedSet xs;  // dsigma/dX [ub/rad or ub], populated when luminosity is available
};

inline const char* yAxisTitle(bool isDphi, bool isXsec) {
    if (isXsec) return isDphi ? "d#sigma/d#Delta#phi [#mub/rad]" : "d#sigma/dx_{T} [#mub]";
    return isDphi ? "(1/N_{evt}) dN/d#Delta#phi [rad^{-1}]" : "(1/N_{evt}) dN/dx_{T}";
}

// Default (pT,lead, pT,sub) groups in GeV/c, in the pt_groups string format "lead:sub,...".
const char* defaultPtGroups() { return "3:3,6:3,5:1,5:2,5:3,10:1,10:2,10:3"; }

// One group: pT,lead >= pt1_min and pT,sub >= pt2_min. Histogram tag e.g. "pt5_2" ("pt2p5_1").
PtGroupSpec makePtGroup(float pt1_min, float pt2_min) {
    PtGroupSpec s;
    s.pt1_min = pt1_min;
    s.pt2_min = pt2_min;
    s.tag = TString::Format("pt%g_%g", pt1_min, pt2_min).Data();
    std::replace(s.tag.begin(), s.tag.end(), '.', 'p');
    s.label = TString::Format("p_{T,lead}#geq%g, p_{T,sub}#geq%g GeV/c", pt1_min, pt2_min).Data();
    return s;
}

bool parsePtValue(const std::string& s, float& v) {
    const char* begin = s.c_str();
    char* end = nullptr;
    const double d = std::strtod(begin, &end);
    if (end == begin) return false;
    while (*end != '\0' && std::isspace(static_cast<unsigned char>(*end))) ++end;
    if (*end != '\0' || !std::isfinite(d) || d < 0.0) return false;
    v = static_cast<float>(d);
    return true;
}

// Parses "lead:sub,lead:sub,..." (GeV/c, values >= 0). Empty items are ignored.
bool parsePtGroups(const std::string& spec, std::vector<PtGroupSpec>& groups) {
    groups.clear();
    std::size_t start = 0;
    while (start <= spec.size()) {
        std::size_t stop = spec.find(',', start);
        if (stop == std::string::npos) stop = spec.size();
        std::string item = spec.substr(start, stop - start);
        start = stop + 1;
        const std::size_t first = item.find_first_not_of(" \t");
        if (first == std::string::npos) continue;
        item = item.substr(first, item.find_last_not_of(" \t") - first + 1);

        const std::size_t colon = item.find(':');
        float pt1 = 0.0f, pt2 = 0.0f;
        if (colon == std::string::npos || item.find(':', colon + 1) != std::string::npos ||
            !parsePtValue(item.substr(0, colon), pt1) || !parsePtValue(item.substr(colon + 1), pt2)) {
            std::cerr << "Error: malformed pT group '" << item << "' in pt_groups = \"" << spec
                      << "\" (expected \"lead:sub,lead:sub,...\" with values >= 0 in GeV/c)" << std::endl;
            return false;
        }
        const PtGroupSpec g = makePtGroup(pt1, pt2);
        for (const auto& o : groups) {
            if (o.tag == g.tag) {
                std::cerr << "Error: duplicate pT group '" << item << "' in pt_groups = \"" << spec << "\"" << std::endl;
                return false;
            }
        }
        if (pt2 > pt1) {
            std::cout << "Note: pT group (" << pt1 << ", " << pt2 << "): the subleading cut is above the leading cut;"
                      << " since pT,lead >= pT,sub the leading cut is redundant." << std::endl;
        }
        groups.push_back(g);
    }
    if (groups.empty()) {
        std::cerr << "Error: no pT group in pt_groups = \"" << spec << "\"" << std::endl;
        return false;
    }
    return true;
}

// Pad layout for nGroups panels (at least 2 pads: pad 2 carries the info text).
// 8 groups -> 4 x 2 (the historical layout).
void gridLayout(std::size_t nGroups, int& nx, int& ny) {
    const int nPads = std::max(2, static_cast<int>(nGroups));
    nx = std::min(nPads, static_cast<int>(std::ceil(std::sqrt(2.0 * nPads))));
    ny = (nPads + nx - 1) / nx;
}

// Generator / selection / track-cut text in the second pad of the grid canvases.
void drawGridInfo(TVirtualPad* pad, const RunInfo& ri, const char* selection, float y_max,
                  float trk_eta_max, float trk_pt_min) {
    if (!pad) return;
    pad->cd();
    TLatex info;
    info.SetNDC();
    info.SetTextFont(42);
    info.SetTextSize(0.039);
    const double x0 = 0.19;
    const double maxW = 1.0 - pad->GetRightMargin() - x0;  // up to the frame's right edge
    drawLatexFitted(info, x0, 0.80, pythiaPPLabel(ri, " %.2f TeV"), maxW);
    info.DrawLatex(x0, 0.73, TString::Format("%s D^{0}#bar{D}^{0}, |y| < %.1f", selection, y_max).Data());
    const std::string trk = trackCutText(trk_eta_max, trk_pt_min, true);
    if (!trk.empty()) drawLatexFitted(info, x0, 0.66, "D^{0}#rightarrowK#pi, " + trk, maxW);
}

void drawGridCanvas(
    const char* cname,
    const char* ctitle,
    const std::vector<PtGroupSpec>& groups,
    const std::vector<GroupHists>& gh,
    bool isDphi,
    const RunInfo& ri,
    float y_max,
    const std::string& out_base,
    float trk_eta_max,
    float trk_pt_min,
    bool isXsec = false
) {
    int nx = 4, ny = 2;
    gridLayout(groups.size(), nx, ny);
    TCanvas* c = new TCanvas(cname, ctitle, 450 * nx, 475 * ny);
    c->Divide(nx, ny, 0.008, 0.012);

    std::vector<TH1*> cleanup;
    std::vector<TLegend*> leg_cleanup;

    for (std::size_t g = 0; g < groups.size(); ++g) {
        c->cd(static_cast<int>(g + 1));
        gPad->SetLeftMargin(0.16);
        gPad->SetRightMargin(0.04);
        gPad->SetTopMargin(0.12);
        gPad->SetBottomMargin(0.14);

        const DerivedSet& ds = isXsec ? gh[g].xs : gh[g].pe;
        TH1D* h_tot = isDphi ? ds.dphi_corr : ds.xT_corr;
        TH1D* h_c1  = isDphi ? ds.dphi_cat1 : ds.xT_cat1;
        TH1D* h_c2  = isDphi ? ds.dphi_cat2 : ds.xT_cat2;
        TH1D* h_c3  = isDphi ? ds.dphi_cat3 : ds.xT_cat3;
        TH1D* h_sub = isDphi ? ds.dphi_sub  : ds.xT_sub;

        styleHist(h_tot, kBlack, 20, 1, 2, 0.75);
        styleHist(h_c1, kRed + 1, 21, 1, 2, 0.70);
        styleHist(h_c2, kBlue + 1, 22, 1, 2, 0.70);
        styleHist(h_c3, kGreen + 2, 23, 1, 2, 0.70);
        styleHist(h_sub, kGray + 2, 25, 3, 2, 0.65);

        const double n_os_ss = isDphi
            ? (gh[g].dphi_os->GetEntries() + gh[g].dphi_ss->GetEntries())
            : (gh[g].xT_os->GetEntries() + gh[g].xT_ss->GetEntries());

        double ymax = std::max(h_tot->GetMaximum(), h_sub->GetMaximum());
        if (ymax <= 0.0) ymax = 1e-6;
        // Linear axis starting at 0, lowered only if the drawn OS - SS curve has negative bins
        // (they would otherwise be hidden below the frame).
        double ymin = 0.0;
        if (n_os_ss > 0) {
            const double low = lowestNegativeEdge(h_sub);
            if (low < 0.0) ymin = 1.15 * low;
        }

        TH1D* frame = static_cast<TH1D*>(h_tot->Clone(TString::Format("%s_frame_%zu", cname, g).Data()));
        frame->SetDirectory(nullptr);
        frame->SetTitle("");
        frame->GetXaxis()->SetTitle(isDphi ? "#Delta#phi [rad]" : "x_{T} = p_{T,sub} / p_{T,lead}");
        frame->GetYaxis()->SetTitle(yAxisTitle(isDphi, isXsec));
        frame->GetXaxis()->SetTitleSize(0.052);
        frame->GetYaxis()->SetTitleSize(0.048);
        frame->GetXaxis()->SetLabelSize(0.045);
        frame->GetYaxis()->SetLabelSize(0.042);
        frame->GetYaxis()->SetTitleOffset(1.55);
        frame->GetYaxis()->SetMaxDigits(3);
        frame->SetMinimum(ymin);
        frame->SetMaximum(ymax * 1.70);
        frame->Draw("AXIS");
        cleanup.push_back(frame);

        h_tot->Draw("E1 SAME");
        if (h_c1->GetEntries() > 0) h_c1->Draw("HIST E1 SAME");
        if (h_c2->GetEntries() > 0) h_c2->Draw("HIST E1 SAME");
        if (h_c3->GetEntries() > 0) h_c3->Draw("HIST E1 SAME");
        if (n_os_ss > 0) h_sub->Draw("HIST E1 SAME");

        TLatex tex;
        tex.SetNDC();
        tex.SetTextFont(42);
        tex.SetTextSize(0.044);
        tex.SetTextAlign(31);
        tex.DrawLatex(0.95, 0.915, groups[g].label.c_str());

        if (g == 0) {
            TLegend* leg = new TLegend(0.18, 0.62, 0.68, 0.88);
            leg->SetBorderSize(0);
            leg->SetFillStyle(0);
            leg->SetTextSize(0.036);
            leg->AddEntry(h_tot, "Same-scat. OS (cat>0)", "lp");
            leg->AddEntry(h_c1, "FCR", "lp");
            leg->AddEntry(h_c2, "FEX", "lp");
            leg->AddEntry(h_c3, "GSP", "lp");
            leg->AddEntry(h_sub, "Prompt OS - SS", "lp");
            leg->Draw();
            leg_cleanup.push_back(leg);
        }
    }
    drawGridInfo(c->cd(2), ri, "Same-scat.", y_max, trk_eta_max, trk_pt_min);

    c->SaveAs((out_base + ".pdf").c_str());
    c->SaveAs((out_base + ".png").c_str());

    for (TH1* f : cleanup) delete f;
    for (TLegend* l : leg_cleanup) delete l;
    delete c;
}

// Grid of (A) same-scattering, (B) different-MPI-scattering, (C) other, and their sum.
void drawScatteringGridCanvas(
    const char* cname,
    const char* ctitle,
    const std::vector<PtGroupSpec>& groups,
    const std::vector<GroupHists>& gh,
    bool isDphi,
    const RunInfo& ri,
    float y_max,
    const std::string& out_base,
    float trk_eta_max,
    float trk_pt_min,
    bool isXsec = false
) {
    int nx = 4, ny = 2;
    gridLayout(groups.size(), nx, ny);
    TCanvas* c = new TCanvas(cname, ctitle, 450 * nx, 475 * ny);
    c->Divide(nx, ny, 0.008, 0.012);

    std::vector<TH1*> cleanup;
    std::vector<TLegend*> leg_cleanup;

    for (std::size_t g = 0; g < groups.size(); ++g) {
        c->cd(static_cast<int>(g + 1));
        gPad->SetLeftMargin(0.16);
        gPad->SetRightMargin(0.04);
        gPad->SetTopMargin(0.12);
        gPad->SetBottomMargin(0.14);

        const DerivedSet& ds = isXsec ? gh[g].xs : gh[g].pe;
        TH1D* h_all   = isDphi ? ds.dphi_os      : ds.xT_os;
        TH1D* h_same  = isDphi ? ds.dphi_corr    : ds.xT_corr;
        TH1D* h_mpi   = isDphi ? ds.dphi_mpi     : ds.xT_mpi;
        TH1D* h_diff  = isDphi ? ds.dphi_diff    : ds.xT_diff;
        TH1D* h_ssys  = isDphi ? ds.dphi_samesys : ds.xT_samesys;
        TH1D* h_other = isDphi ? ds.dphi_other   : ds.xT_other;

        styleHist(h_all, kBlack, 20, 1, 2, 0.75);
        styleHist(h_same, kRed + 1, 21, 1, 2, 0.70);
        styleHist(h_mpi, kRed - 7, 25, 2, 2, 0.60);
        styleHist(h_diff, kBlue + 1, 22, 1, 2, 0.70);
        styleHist(h_ssys, kMagenta + 1, 26, 1, 2, 0.60);
        styleHist(h_other, kGray + 2, 24, 3, 2, 0.60);

        double ymax = h_all->GetMaximum();
        if (ymax <= 0.0) ymax = 1e-6;

        TH1D* frame = static_cast<TH1D*>(h_all->Clone(TString::Format("%s_frame_%zu", cname, g).Data()));
        frame->SetDirectory(nullptr);
        frame->SetTitle("");
        frame->GetXaxis()->SetTitle(isDphi ? "#Delta#phi [rad]" : "x_{T} = p_{T,sub} / p_{T,lead}");
        frame->GetYaxis()->SetTitle(yAxisTitle(isDphi, isXsec));
        frame->GetXaxis()->SetTitleSize(0.052);
        frame->GetYaxis()->SetTitleSize(0.048);
        frame->GetXaxis()->SetLabelSize(0.045);
        frame->GetYaxis()->SetLabelSize(0.042);
        frame->GetYaxis()->SetTitleOffset(1.55);
        frame->GetYaxis()->SetMaxDigits(3);
        frame->SetMinimum(0.0);
        frame->SetMaximum(ymax * 1.80);
        frame->Draw("AXIS");
        cleanup.push_back(frame);

        h_all->Draw("E1 SAME");
        if (h_same->GetEntries() > 0) h_same->Draw("HIST E1 SAME");
        if (h_mpi->GetEntries() > 0) h_mpi->Draw("HIST SAME");
        if (h_diff->GetEntries() > 0) h_diff->Draw("HIST E1 SAME");
        if (h_ssys->GetEntries() > 0) h_ssys->Draw("HIST SAME");
        if (h_other->GetEntries() > 0) h_other->Draw("HIST SAME");

        TLatex tex;
        tex.SetNDC();
        tex.SetTextFont(42);
        tex.SetTextSize(0.044);
        tex.SetTextAlign(31);
        tex.DrawLatex(0.95, 0.915, groups[g].label.c_str());

        if (g == 0) {
            TLegend* leg = new TLegend(0.18, 0.56, 0.72, 0.88);
            leg->SetBorderSize(0);
            leg->SetFillStyle(0);
            leg->SetTextSize(0.032);
            leg->AddEntry(h_all, "All prompt OS = A + B + C1 + C2", "lp");
            leg->AddEntry(h_same, "A: same hard scat., same c#bar{c} pair", "lp");
            leg->AddEntry(h_mpi, "  A in secondary MPI", "l");
            leg->AddEntry(h_diff, "B: different MPI scatterings", "lp");
            leg->AddEntry(h_ssys, "C1: same scat., diff. c#bar{c} pairs", "l");
            leg->AddEntry(h_other, "C2: beam remnant / unresolved", "l");
            leg->Draw();
            leg_cleanup.push_back(leg);
        }
    }
    drawGridInfo(c->cd(2), ri, "Prompt", y_max, trk_eta_max, trk_pt_min);

    c->SaveAs((out_base + ".pdf").c_str());
    c->SaveAs((out_base + ".png").c_str());

    for (TH1* f : cleanup) delete f;
    for (TLegend* l : leg_cleanup) delete l;
    delete c;
}

// Overlay of all pT groups. which = 0: (A) same hard scattering; which = 1: (B) different MPI scatterings.
void drawOverlayCanvas(
    const char* cname,
    const char* ctitle,
    const std::vector<PtGroupSpec>& groups,
    const std::vector<GroupHists>& gh,
    bool isDphi,
    const RunInfo& ri,
    float y_max,
    const std::string& out_base,
    int which,
    float trk_eta_max,
    float trk_pt_min,
    bool isXsec = false
) {
    TCanvas* c = new TCanvas(cname, ctitle, 900, 680);
    c->SetLeftMargin(0.14);
    c->SetRightMargin(0.05);
    c->SetTopMargin(0.09);
    c->SetBottomMargin(0.12);
    c->SetLogy(1);

    // Colours and markers cycle for more than 8 groups (the marker pattern shifts on every
    // cycle, so colour/marker combinations stay distinct).
    static const int kColors[8]  = {kBlack, kRed + 1, kBlue + 1, kGreen + 2, kMagenta + 1, kOrange + 7, kCyan + 2, kViolet + 1};
    static const int kMarkers[8] = {20, 21, 22, 23, 24, 25, 26, 32};
    const std::size_t nStyles = sizeof(kColors) / sizeof(kColors[0]);

    std::vector<TH1D*> curves;
    curves.reserve(groups.size());
    double ymax = 0.0;
    int nNegShown = 0;
    for (std::size_t g = 0; g < groups.size(); ++g) {
        const DerivedSet& ds = isXsec ? gh[g].xs : gh[g].pe;
        TH1D* src = (which == 1) ? (isDphi ? ds.dphi_diff : ds.xT_diff)
                                 : (isDphi ? ds.dphi_corr : ds.xT_corr);
        // Log-scale DISPLAY copy: negative bins (if any) are emptied and reported instead of
        // being dropped silently; the histograms written to the output file are untouched.
        int nNeg = 0;
        TH1D* h = makeLogDisplayClone(src, TString::Format("%s_ov_%zu", cname, g).Data(), &nNeg);
        if (nNeg > 0) {
            std::cout << "Note: " << src->GetName() << " has " << nNeg
                      << " negative bin(s), not shown on the log-scale plot " << out_base << std::endl;
            nNegShown += nNeg;
        }
        styleHist(h, kColors[g % nStyles], kMarkers[(g + g / nStyles) % nStyles], 1, 2, 0.95);
        if (h->GetMaximum() > ymax) ymax = h->GetMaximum();
        curves.push_back(h);
    }

    const double ymin = std::max(findPositiveMin(curves) * 0.4, 1e-12);
    if (ymax <= ymin) ymax = ymin * 100.0;
    const int nLegRows = static_cast<int>((groups.size() + 3) / 4);
    const double headroom = std::max(16.0, std::pow(16.0, 0.5 * nLegRows));  // 16 for <= 8 groups

    TH1D* frame = static_cast<TH1D*>(curves[0]->Clone(TString::Format("%s_frame", cname).Data()));
    frame->SetDirectory(nullptr);
    frame->SetTitle("");
    frame->GetXaxis()->SetTitle(isDphi ? "#Delta#phi [rad]" : "x_{T} = p_{T,subleading} / p_{T,leading}");
    frame->GetYaxis()->SetTitle(yAxisTitle(isDphi, isXsec));
    frame->GetXaxis()->SetTitleSize(0.045);
    frame->GetYaxis()->SetTitleSize(0.045);
    frame->GetYaxis()->SetTitleOffset(1.35);
    frame->SetMinimum(ymin);
    frame->SetMaximum(ymax * headroom);
    frame->Draw("AXIS");

    for (TH1D* h : curves) {
        if (h->GetEntries() > 0) h->Draw("E1 SAME");
    }

    const double legY1 = 0.89 - 0.07 * nLegRows;
    TLegend* leg = new TLegend(0.16, legY1, 0.93, 0.89);
    leg->SetNColumns(4);
    leg->SetBorderSize(0);
    leg->SetFillStyle(0);
    leg->SetTextSize(0.029);
    for (std::size_t g = 0; g < groups.size(); ++g) {
        leg->AddEntry(curves[g], TString::Format("(%g, %g)", groups[g].pt1_min, groups[g].pt2_min).Data(), "lp");
    }
    leg->Draw();

    if (nNegShown > 0) {
        TLatex note;
        note.SetNDC();
        note.SetTextFont(42);
        note.SetTextSize(0.026);
        note.DrawLatex(0.17, legY1 - 0.04, "Negative bins not shown (log scale)");
    }

    TLatex header;
    header.SetNDC();
    header.SetTextFont(42);
    header.SetTextSize(trackToyEnabled(trk_eta_max, trk_pt_min) ? 0.030 : 0.033);
    std::string header_text = pythiaPPLabel(ri, " #sqrt{s}=%.2f TeV");
    header_text += TString::Format(", %s Prompt D^{0}#bar{D}^{0}, |y|<%.1f",
                                   (which == 1 ? "Diff.-MPI-scat." : "Same-scat."), y_max).Data();
    const std::string trk = trackCutText(trk_eta_max, trk_pt_min, false);
    if (!trk.empty()) header_text += ", " + trk;
    const double header_x = 0.14;  // shrink (never enlarge) to end at the frame's right edge at the latest
    drawLatexFitted(header, header_x, 0.935, header_text, 1.0 - c->GetRightMargin() - header_x);

    c->SaveAs((out_base + ".pdf").c_str());
    c->SaveAs((out_base + ".png").c_str());

    for (TH1D* h : curves) delete h;
    delete frame;
    delete leg;
    delete c;
}

}  // namespace ana_ptgroups_detail

// Arguments:
//   infile, outfile   input DDbar ROOT file (needs hRunInfo or jobinfo) / output histogram file
//   y_max             |y(D0)| < y_max for both D0
//   pt_max            pT < pt_max for both D0 [GeV/c]
//   plot_dir          directory for the grid / overlay plots (.pdf, .png)
//   trk_eta_max       > 0: D0 -> K- pi+ toy, both daughters need |eta_trk| < trk_eta_max
//   trk_pt_min        > 0: the toy also requires pT_trk > trk_pt_min [GeV/c] for both daughters.
//                     Default 0 = no track-pT cut (historical behaviour). NOTE: plot_cms_y_study.C
//                     always uses pT_trk > 0.7 GeV/c; pass trk_pt_min = 0.7 to match it.
//   pt_groups         "lead:sub,lead:sub,..." pT thresholds in GeV/c (pairs kept if
//                     pT,lead >= lead and pT,sub >= sub); "" = default
//                     "3:3,6:3,5:1,5:2,5:3,10:1,10:2,10:3". Any number of groups is supported.
void analyze_DDbar_pTgroups(
    const char* infile = "output/ddbar_SoftQCD_CP5_5360GeV.root",
    const char* outfile = "root_file/DDbar_dphi_xT_CP5_5360GeV_pTgroups.root",
    float y_max = 1.0,
    float pt_max = 100.0,
    const char* plot_dir = "figures",
    float trk_eta_max = -1.0,
    float trk_pt_min = 0.0,
    const char* pt_groups = ""
) {
    using namespace ddbar_ana;
    using namespace ana_ptgroups_detail;

    gROOT->SetBatch(kTRUE);
    gStyle->SetOptStat(0);

    if (!infile || !infile[0] || !outfile || !outfile[0]) {
        std::cerr << "Error: infile and outfile must be non-empty" << std::endl;
        return;
    }
    if (sameFilePath(infile, outfile)) {
        std::cerr << "Error: infile and outfile refer to the same file (" << outfile
                  << "); refusing to overwrite input" << std::endl;
        return;
    }
    if (!(std::isfinite(y_max) && y_max > 0.0f && std::isfinite(pt_max) && pt_max > 0.0f)) {
        std::cerr << "Error: invalid kinematic cuts (need y_max > 0 and pt_max > 0)" << std::endl;
        return;
    }

    const bool custom_groups = (pt_groups && pt_groups[0] != '\0');
    std::vector<PtGroupSpec> groups;
    if (!parsePtGroups(custom_groups ? std::string(pt_groups) : std::string(defaultPtGroups()), groups)) {
        return;
    }

    TFile* f_in = TFile::Open(infile, "READ");
    if (!f_in || f_in->IsZombie()) {
        std::cerr << "Error: cannot open input file " << infile << std::endl;
        delete f_in;
        return;
    }

    TTree* ddbar = dynamic_cast<TTree*>(f_in->Get("ddbar"));
    if (!ddbar) {
        std::cerr << "Error: TTree 'ddbar' not found in " << infile << std::endl;
        f_in->Close();
        delete f_in;
        return;
    }

    // Run metadata: hRunInfo and, for newer DDbar outputs, the per-job TTree "jobinfo".
    const RunInfo ri = readRunInfo(f_in, infile, ddbar->GetEntries());
    if (!ri.hasHist && !ri.hasJobInfo) {
        std::cerr << "Error: TH1D 'hRunInfo' (or TTree 'jobinfo') missing in " << infile << std::endl;
        f_in->Close();
        delete f_in;
        return;
    }
    const double nAccepted = ri.nAccepted;
    const double nJobs = ri.nJobs;
    const double sigmaGen_mb = ri.sigmaGen_mb;
    const double eCM_GeV = ri.eCM_GeV;
    const bool has_lumi = ri.hasLumi();
    const double L_ub_inv = ri.lumiInvUb();  // nAccepted / (sigmaGen [mb] * 1e3) [ub^-1]
    if (nAccepted <= 0.0) {
        std::cerr << "Error: invalid nAccepted (" << nAccepted << ") in hRunInfo/jobinfo" << std::endl;
        f_in->Close();
        delete f_in;
        return;
    }
    TH1D* hRunInfo = dynamic_cast<TH1D*>(f_in->Get("hRunInfo"));  // copied to the output file

    const int nDphiBins = 24;
    const double dphiMin = -0.5 * TMath::Pi();
    const double dphiMax = 1.5 * TMath::Pi();
    const int nXTBins = 10;
    const double xTMin = 0.0;
    const double xTMax = 1.0;

    std::vector<GroupHists> gh(groups.size());
    for (std::size_t g = 0; g < groups.size(); ++g) {
        const char* t = groups[g].tag.c_str();
        gh[g].dphi_os   = bookRawHist(Form("h_dphi_%s_OS_prompt", t), ";#Delta#phi [rad];Pairs", nDphiBins, dphiMin, dphiMax);
        gh[g].dphi_corr = bookRawHist(Form("h_dphi_%s_OS_prompt_corr", t), ";#Delta#phi [rad];Pairs", nDphiBins, dphiMin, dphiMax);
        gh[g].dphi_ss   = bookRawHist(Form("h_dphi_%s_SS_prompt", t), ";#Delta#phi [rad];Pairs", nDphiBins, dphiMin, dphiMax);
        gh[g].dphi_cat0 = bookRawHist(Form("h_dphi_%s_OS_prompt_cat0", t), ";#Delta#phi [rad];Pairs", nDphiBins, dphiMin, dphiMax);
        gh[g].dphi_cat1 = bookRawHist(Form("h_dphi_%s_OS_prompt_cat1", t), ";#Delta#phi [rad];Pairs", nDphiBins, dphiMin, dphiMax);
        gh[g].dphi_cat2 = bookRawHist(Form("h_dphi_%s_OS_prompt_cat2", t), ";#Delta#phi [rad];Pairs", nDphiBins, dphiMin, dphiMax);
        gh[g].dphi_cat3 = bookRawHist(Form("h_dphi_%s_OS_prompt_cat3", t), ";#Delta#phi [rad];Pairs", nDphiBins, dphiMin, dphiMax);
        gh[g].dphi_mpi  = bookRawHist(Form("h_dphi_%s_OS_prompt_samehard_MPI", t), ";#Delta#phi [rad];Pairs", nDphiBins, dphiMin, dphiMax);
        gh[g].dphi_diff = bookRawHist(Form("h_dphi_%s_OS_prompt_diffMPI", t), ";#Delta#phi [rad];Pairs", nDphiBins, dphiMin, dphiMax);
        gh[g].dphi_samesys = bookRawHist(Form("h_dphi_%s_OS_prompt_samesys_diffpair", t), ";#Delta#phi [rad];Pairs", nDphiBins, dphiMin, dphiMax);
        gh[g].dphi_other = bookRawHist(Form("h_dphi_%s_OS_prompt_other", t), ";#Delta#phi [rad];Pairs", nDphiBins, dphiMin, dphiMax);

        gh[g].xT_os   = bookRawHist(Form("h_xT_%s_OS_prompt", t), ";x_{T};Pairs", nXTBins, xTMin, xTMax);
        gh[g].xT_corr = bookRawHist(Form("h_xT_%s_OS_prompt_corr", t), ";x_{T};Pairs", nXTBins, xTMin, xTMax);
        gh[g].xT_ss   = bookRawHist(Form("h_xT_%s_SS_prompt", t), ";x_{T};Pairs", nXTBins, xTMin, xTMax);
        gh[g].xT_cat0 = bookRawHist(Form("h_xT_%s_OS_prompt_cat0", t), ";x_{T};Pairs", nXTBins, xTMin, xTMax);
        gh[g].xT_cat1 = bookRawHist(Form("h_xT_%s_OS_prompt_cat1", t), ";x_{T};Pairs", nXTBins, xTMin, xTMax);
        gh[g].xT_cat2 = bookRawHist(Form("h_xT_%s_OS_prompt_cat2", t), ";x_{T};Pairs", nXTBins, xTMin, xTMax);
        gh[g].xT_cat3 = bookRawHist(Form("h_xT_%s_OS_prompt_cat3", t), ";x_{T};Pairs", nXTBins, xTMin, xTMax);
        gh[g].xT_mpi  = bookRawHist(Form("h_xT_%s_OS_prompt_samehard_MPI", t), ";x_{T};Pairs", nXTBins, xTMin, xTMax);
        gh[g].xT_diff = bookRawHist(Form("h_xT_%s_OS_prompt_diffMPI", t), ";x_{T};Pairs", nXTBins, xTMin, xTMax);
        gh[g].xT_samesys = bookRawHist(Form("h_xT_%s_OS_prompt_samesys_diffpair", t), ";x_{T};Pairs", nXTBins, xTMin, xTMax);
        gh[g].xT_other = bookRawHist(Form("h_xT_%s_OS_prompt_other", t), ";x_{T};Pairs", nXTBins, xTMin, xTMax);
    }

    Int_t pid1 = 0, pid2 = 0;
    Float_t pt1 = 0.0f, pt2 = 0.0f, y1 = 0.0f, y2 = 0.0f;
    Float_t phi1 = 0.0f, phi2 = 0.0f, xT = 0.0f, delta_phi = 0.0f;
    Bool_t is_OS = kFALSE, bhadr_decay1 = kFALSE, bhadr_decay2 = kFALSE;
    Bool_t same_hard_scattering = kFALSE;
    Int_t category = 0;

    if (ddbar->GetBranch("pid1")) ddbar->SetBranchAddress("pid1", &pid1);
    if (ddbar->GetBranch("pid2")) ddbar->SetBranchAddress("pid2", &pid2);
    ddbar->SetBranchAddress("pt1", &pt1);
    ddbar->SetBranchAddress("pt2", &pt2);
    ddbar->SetBranchAddress("y1", &y1);
    ddbar->SetBranchAddress("y2", &y2);
    ddbar->SetBranchAddress("phi1", &phi1);
    ddbar->SetBranchAddress("phi2", &phi2);
    ddbar->SetBranchAddress("xT", &xT);
    ddbar->SetBranchAddress("is_OS", &is_OS);
    ddbar->SetBranchAddress("bhadr_decay1", &bhadr_decay1);
    ddbar->SetBranchAddress("bhadr_decay2", &bhadr_decay2);
    ddbar->SetBranchAddress("category", &category);

    // delta_phi: use the stored branch (DDbar.C computes it in double precision and maps it into
    // [-pi/2, 3pi/2)); it is recomputed from phi1 - phi2 only for old trees without the branch.
    const bool has_dphi_branch = (ddbar->GetBranch("delta_phi") != nullptr);
    if (has_dphi_branch) {
        ddbar->SetBranchAddress("delta_phi", &delta_phi);
    } else {
        std::cout << "Warning: TTree 'ddbar' has no 'delta_phi' branch -> delta_phi recomputed from phi1 - phi2."
                  << std::endl;
    }

    const bool has_same_hard_branch = (ddbar->GetBranch("same_hard_scattering") != nullptr);
    if (has_same_hard_branch) {
        ddbar->SetBranchAddress("same_hard_scattering", &same_hard_scattering);
    }
    Int_t parton_sys1 = -1, parton_sys2 = -1;
    const bool has_sys_branches =
        (ddbar->GetBranch("parton_sys1") != nullptr && ddbar->GetBranch("parton_sys2") != nullptr);
    if (has_sys_branches) {
        ddbar->SetBranchAddress("parton_sys1", &parton_sys1);
        ddbar->SetBranchAddress("parton_sys2", &parton_sys2);
    } else {
        std::cerr << "Warning: parton_sys1/2 branches missing (old-format file); "
                  << "different-MPI (B) and C1/C2 contributions cannot be separated." << std::endl;
    }

    // Optional D0 -> K- pi+ two-track acceptance toy (passD0KpiTrackCuts in ddbar_ana_common.h):
    // |eta_trk| < trk_eta_max (if > 0) and pT_trk > trk_pt_min (if > 0) for both daughters.
    // Unlike plot_cms_y_study.C (pT_trk > 0.7 GeV/c always), the default applies NO track-pT cut.
    // Each D0 must get ONE decay per event, so the decay cache is reset at event boundaries,
    // taken from the 'ievt' branch or, if absent, from nD0 pair counting.
    bool use_trk_toy = trackToyEnabled(trk_eta_max, trk_pt_min);
    PairEventTracker evt_tracker;
    if (use_trk_toy && evt_tracker.connect(ddbar) == PairEventTracker::kNone) {
        std::cout << detail::warnLine() << "\n"
                  << "WARNING: TTree 'ddbar' has neither an 'ievt' nor an 'nD0' branch: event boundaries are\n"
                  << "  unknown and the per-event D0 decay cache cannot be reset.\n"
                  << "  -> D0->Kpi track-acceptance toy DISABLED (|eta_trk| / pT_trk cuts NOT applied).\n"
                  << detail::warnLine() << std::endl;
        use_trk_toy = false;
    }
    const float eff_trk_eta_max = use_trk_toy ? trk_eta_max : -1.0f;  // cuts actually applied
    const float eff_trk_pt_min = use_trk_toy ? trk_pt_min : 0.0f;

    TRandom3 rng(12345);
    std::vector<CachedD0Decay> evt_d0_cache;

    const Long64_t nEntries = ddbar->GetEntries();
    Long64_t nDphiWrapped = 0;  // stored delta_phi outside [-pi/2, 3pi/2), re-wrapped (expected: 0)
    Long64_t nDphiInvalid = 0;  // non-finite delta_phi, pair skipped (expected: 0)
    for (Long64_t i = 0; i < nEntries; ++i) {
        ddbar->GetEntry(i);
        // Event boundary -> new D0 decays (must be checked for EVERY entry, before any selection).
        if (use_trk_toy && evt_tracker.newEvent()) evt_d0_cache.clear();

        if (bhadr_decay1 || bhadr_decay2) continue;
        if (std::fabs(y1) >= y_max || std::fabs(y2) >= y_max) continue;
        if (pt1 >= pt_max || pt2 >= pt_max) continue;
        if (use_trk_toy) {
            const bool ok1 = evalOrLookupD0(evt_d0_cache, pid1, pt1, y1, phi1, trk_eta_max, trk_pt_min, rng);
            const bool ok2 = evalOrLookupD0(evt_d0_cache, pid2, pt2, y2, phi2, trk_eta_max, trk_pt_min, rng);
            if (!ok1 || !ok2) continue;
        }

        // delta_phi in [-pi/2, 3pi/2): stored value, guarded so that it is always inside the
        // histogram range (values already inside are used unchanged).
        const double dphi_raw = has_dphi_branch ? static_cast<double>(delta_phi)
                                                : static_cast<double>(phi1) - static_cast<double>(phi2);
        if (!std::isfinite(dphi_raw)) {
            ++nDphiInvalid;
            continue;
        }
        const double dphi = wrapDeltaPhi(dphi_raw);
        if (has_dphi_branch && dphi != dphi_raw) ++nDphiWrapped;
        const Double_t xT_fill = xTForFill(xT);  // xT = 1 goes into the last bin
        const bool same_hard_flag = has_same_hard_branch ? (same_hard_scattering != 0) : true;

        for (std::size_t g = 0; g < groups.size(); ++g) {
            if (pt1 < groups[g].pt1_min || pt2 < groups[g].pt2_min) continue;  // keep pT >= cut
            if (is_OS) {
                gh[g].dphi_os->Fill(dphi);
                gh[g].xT_os->Fill(xT_fill);
                const bool is_same_scat = same_hard_flag && category > 0;                 // A
                const bool is_diff_mpi = has_sys_branches && parton_sys1 >= 0 && parton_sys2 >= 0
                                         && parton_sys1 != parton_sys2;                  // B
                if (is_same_scat) {
                    gh[g].dphi_corr->Fill(dphi);
                    gh[g].xT_corr->Fill(xT_fill);
                    if (has_sys_branches && parton_sys1 > 0) {
                        gh[g].dphi_mpi->Fill(dphi);
                        gh[g].xT_mpi->Fill(xT_fill);
                    }
                } else if (is_diff_mpi) {
                    gh[g].dphi_diff->Fill(dphi);
                    gh[g].xT_diff->Fill(xT_fill);
                } else if (has_same_hard_branch && same_hard_scattering && category == 0) { // C1
                    gh[g].dphi_samesys->Fill(dphi);
                    gh[g].xT_samesys->Fill(xT_fill);
                } else {                                                                  // C2
                    gh[g].dphi_other->Fill(dphi);
                    gh[g].xT_other->Fill(xT_fill);
                }
                if (category == 0 || !same_hard_flag) {
                    gh[g].dphi_cat0->Fill(dphi);
                    gh[g].xT_cat0->Fill(xT_fill);
                } else if (category == 1) {
                    gh[g].dphi_cat1->Fill(dphi);
                    gh[g].xT_cat1->Fill(xT_fill);
                } else if (category == 2) {
                    gh[g].dphi_cat2->Fill(dphi);
                    gh[g].xT_cat2->Fill(xT_fill);
                } else if (category == 3) {
                    gh[g].dphi_cat3->Fill(dphi);
                    gh[g].xT_cat3->Fill(xT_fill);
                }
            } else {
                gh[g].dphi_ss->Fill(dphi);
                gh[g].xT_ss->Fill(xT_fill);
            }
        }
    }

    // Build OS - SS, per-event (1/Nevt) dN/dX (`pe`), and differential cross section dsigma/dX
    // (`xs`, when luminosity is available) histograms. OS - SS bins can be negative (statistical
    // fluctuations): they are kept unchanged in the output file and reported below.
    auto buildDerivedSet = [&](std::size_t g, TH1D* dphi_sub, TH1D* xT_sub, const char* suf,
                               const char* yd, const char* yx, double denom, DerivedSet& out) {
        const char* t = groups[g].tag.c_str();
        out.dphi_os      = makePerEvent(gh[g].dphi_os,      Form("h_dphi_%s_OS_prompt_%s", t, suf), yd, denom);
        out.dphi_corr    = makePerEvent(gh[g].dphi_corr,    Form("h_dphi_%s_OS_prompt_corr_%s", t, suf), yd, denom);
        out.dphi_ss      = makePerEvent(gh[g].dphi_ss,      Form("h_dphi_%s_SS_prompt_%s", t, suf), yd, denom);
        out.dphi_sub     = makePerEvent(dphi_sub,           Form("h_dphi_%s_OS_sub_SS_prompt_%s", t, suf), yd, denom);
        out.dphi_cat0    = makePerEvent(gh[g].dphi_cat0,    Form("h_dphi_%s_OS_prompt_cat0_%s", t, suf), yd, denom);
        out.dphi_cat1    = makePerEvent(gh[g].dphi_cat1,    Form("h_dphi_%s_OS_prompt_cat1_%s", t, suf), yd, denom);
        out.dphi_cat2    = makePerEvent(gh[g].dphi_cat2,    Form("h_dphi_%s_OS_prompt_cat2_%s", t, suf), yd, denom);
        out.dphi_cat3    = makePerEvent(gh[g].dphi_cat3,    Form("h_dphi_%s_OS_prompt_cat3_%s", t, suf), yd, denom);
        out.dphi_mpi     = makePerEvent(gh[g].dphi_mpi,     Form("h_dphi_%s_OS_prompt_samehard_MPI_%s", t, suf), yd, denom);
        out.dphi_diff    = makePerEvent(gh[g].dphi_diff,    Form("h_dphi_%s_OS_prompt_diffMPI_%s", t, suf), yd, denom);
        out.dphi_samesys = makePerEvent(gh[g].dphi_samesys, Form("h_dphi_%s_OS_prompt_samesys_diffpair_%s", t, suf), yd, denom);
        out.dphi_other   = makePerEvent(gh[g].dphi_other,   Form("h_dphi_%s_OS_prompt_other_%s", t, suf), yd, denom);

        out.xT_os        = makePerEvent(gh[g].xT_os,        Form("h_xT_%s_OS_prompt_%s", t, suf), yx, denom);
        out.xT_corr      = makePerEvent(gh[g].xT_corr,      Form("h_xT_%s_OS_prompt_corr_%s", t, suf), yx, denom);
        out.xT_ss        = makePerEvent(gh[g].xT_ss,        Form("h_xT_%s_SS_prompt_%s", t, suf), yx, denom);
        out.xT_sub       = makePerEvent(xT_sub,             Form("h_xT_%s_OS_sub_SS_prompt_%s", t, suf), yx, denom);
        out.xT_cat0      = makePerEvent(gh[g].xT_cat0,      Form("h_xT_%s_OS_prompt_cat0_%s", t, suf), yx, denom);
        out.xT_cat1      = makePerEvent(gh[g].xT_cat1,      Form("h_xT_%s_OS_prompt_cat1_%s", t, suf), yx, denom);
        out.xT_cat2      = makePerEvent(gh[g].xT_cat2,      Form("h_xT_%s_OS_prompt_cat2_%s", t, suf), yx, denom);
        out.xT_cat3      = makePerEvent(gh[g].xT_cat3,      Form("h_xT_%s_OS_prompt_cat3_%s", t, suf), yx, denom);
        out.xT_mpi       = makePerEvent(gh[g].xT_mpi,       Form("h_xT_%s_OS_prompt_samehard_MPI_%s", t, suf), yx, denom);
        out.xT_diff      = makePerEvent(gh[g].xT_diff,      Form("h_xT_%s_OS_prompt_diffMPI_%s", t, suf), yx, denom);
        out.xT_samesys   = makePerEvent(gh[g].xT_samesys,   Form("h_xT_%s_OS_prompt_samesys_diffpair_%s", t, suf), yx, denom);
        out.xT_other     = makePerEvent(gh[g].xT_other,     Form("h_xT_%s_OS_prompt_other_%s", t, suf), yx, denom);
    };

    std::vector<TH1D*> extra_hists;
    for (std::size_t g = 0; g < groups.size(); ++g) {
        const char* t = groups[g].tag.c_str();
        TH1D* dphi_sub = static_cast<TH1D*>(gh[g].dphi_os->Clone(Form("h_dphi_%s_OS_sub_SS_prompt", t)));
        dphi_sub->SetDirectory(nullptr);
        dphi_sub->Add(gh[g].dphi_ss, -1.0);
        TH1D* xT_sub = static_cast<TH1D*>(gh[g].xT_os->Clone(Form("h_xT_%s_OS_sub_SS_prompt", t)));
        xT_sub->SetDirectory(nullptr);
        xT_sub->Add(gh[g].xT_ss, -1.0);
        extra_hists.push_back(dphi_sub);
        extra_hists.push_back(xT_sub);

        buildDerivedSet(g, dphi_sub, xT_sub, "perevt", yAxisTitle(true, false), yAxisTitle(false, false), nAccepted, gh[g].pe);
        if (has_lumi) {
            buildDerivedSet(g, dphi_sub, xT_sub, "xsec", yAxisTitle(true, true), yAxisTitle(false, true), L_ub_inv, gh[g].xs);
        }
    }

    const std::ios_base::fmtflags cout_flags = std::cout.flags();
    const std::streamsize cout_prec = std::cout.precision();
    const std::string trk_cuts_plain = trackCutTextPlain(eff_trk_eta_max, eff_trk_pt_min);

    // Print summary table (Same-Scattering Prompt OS: category > 0 = FCR + FEX + GSP).
    std::cout << "\n==================== D0-D0bar Same-Scattering pT-Group Summary ====================" << std::endl;
    std::cout << "Input file : " << infile << std::endl;
    std::cout << "Run info   : eCM = " << eCM_GeV << " GeV, nAccepted = " << static_cast<Long64_t>(nAccepted)
              << ", sigmaGen = " << sigmaGen_mb << " mb, nJobs = " << nJobs << std::endl;
    printRunInfoDetails(ri);
    std::cout << "Cuts       : Same-scattering Prompt (is_OS && !bhadr_decay1 && !bhadr_decay2 && same_hard_scattering && category>0), |y1,y2| < " << y_max
              << ", pt < " << pt_max << " GeV/c"
              << (trk_cuts_plain.empty() ? std::string() : ", D0->Kpi " + trk_cuts_plain)
              << std::endl;
    std::cout << "pT groups  : " << groups.size() << (custom_groups ? " (custom):" : " (default):");
    for (const auto& grp : groups) std::cout << " (" << grp.pt1_min << "," << grp.pt2_min << ")";
    std::cout << "  [pT,lead >= first, pT,sub >= second, GeV/c]" << std::endl;
    if (trackToyEnabled(trk_eta_max, trk_pt_min)) {
        if (use_trk_toy) {
            std::cout << "Track toy  : D0 decay cache reset per event from " << evt_tracker.modeName()
                      << " (" << evt_tracker.nEvents() << " events)" << std::endl;
            if (evt_tracker.nDesync() > 0 || evt_tracker.lastBlockIncomplete()) {
                std::cout << "Warning: nD0 pair counting found " << evt_tracker.nDesync()
                          << " inconsistent event block(s)"
                          << (evt_tracker.lastBlockIncomplete() ? " and an incomplete last event" : "")
                          << " (skimmed/filtered tree?): event boundaries may be approximate." << std::endl;
            }
        } else {
            std::cout << "Track toy  : DISABLED (no ievt/nD0 branch to find event boundaries)" << std::endl;
        }
    }
    std::cout << "delta_phi  : "
              << (has_dphi_branch ? "stored 'delta_phi' branch" : "recomputed from phi1 - phi2 (no 'delta_phi' branch)")
              << " (" << nDphiWrapped << " re-wrapped into [-pi/2, 3pi/2), " << nDphiInvalid
              << " non-finite skipped)" << std::endl;
    std::cout << std::left << std::setw(10) << "Group"
              << std::right << std::setw(9) << "Corr_OS"
              << std::setw(9) << "OS-SS"
              << std::setw(10) << "Excl_Unc"
              << std::setw(13) << "Yield/Evt"
              << std::setw(12) << "Sigma_A[ub]"
              << std::setw(8) << "FCR%"
              << std::setw(8) << "FEX%"
              << std::setw(8) << "GSP%"
              << std::setw(9) << "<dphi>"
              << std::setw(8) << "<xT>" << std::endl;

    for (std::size_t g = 0; g < groups.size(); ++g) {
        const double ncorr = gh[g].dphi_corr->GetEntries();
        const double nos = gh[g].dphi_os->GetEntries();
        const double nss = gh[g].dphi_ss->GetEntries();
        const double nunc = gh[g].dphi_cat0->GetEntries();
        auto pct = [ncorr](const TH1D* h) { return (ncorr > 0.0) ? (100.0 * h->GetEntries() / ncorr) : 0.0; };
        std::cout << std::left << std::setw(10) << TString::Format("(%g,%g)", groups[g].pt1_min, groups[g].pt2_min).Data()
                  << std::right << std::setw(9) << static_cast<Long64_t>(ncorr)
                  << std::setw(9) << static_cast<Long64_t>(nos - nss)
                  << std::setw(10) << static_cast<Long64_t>(nunc)
                  << std::scientific << std::setprecision(2) << std::setw(13) << (ncorr / nAccepted)
                  << std::fixed << std::setprecision(2) << std::setw(12) << (has_lumi ? (ncorr / L_ub_inv) : 0.0)
                  << std::setprecision(1)
                  << std::setw(8) << pct(gh[g].dphi_cat1)
                  << std::setw(8) << pct(gh[g].dphi_cat2)
                  << std::setw(8) << pct(gh[g].dphi_cat3)
                  << std::setprecision(2) << std::setw(9) << gh[g].dphi_corr->GetMean()
                  << std::setw(8) << gh[g].xT_corr->GetMean() << std::endl;
    }
    std::cout << "===================================================================================\n" << std::endl;

    // Scattering-origin decomposition of all prompt OS pairs.
    std::cout << "=========== Prompt OS decomposition by scattering origin (pairs, % of prompt OS) ===========" << std::endl;
    std::cout << "A = same hard scattering (same parton system & same ccbar pair), A_MPI = part of A in a secondary MPI" << std::endl;
    std::cout << "B = c and cbar from different MPI scatterings" << std::endl;
    std::cout << "C1 = same scattering but different ccbar pairs, C2 = beam-remnant / unresolved charm" << std::endl;
    std::cout << std::left << std::setw(10) << "Group"
              << std::right << std::setw(10) << "All_OS"
              << std::setw(13) << "Sigma_OS[ub]"
              << std::setw(16) << "A"
              << std::setw(16) << "A_MPI"
              << std::setw(16) << "B"
              << std::setw(16) << "C1"
              << std::setw(16) << "C2"
              << std::setw(10) << "<dphi>_A"
              << std::setw(10) << "<dphi>_B" << std::endl;
    for (std::size_t g = 0; g < groups.size(); ++g) {
        const double nos = gh[g].dphi_os->GetEntries();
        auto cell = [nos](const TH1D* h) {
            const double n = h->GetEntries();
            return std::string(TString::Format("%lld(%.1f%%)", static_cast<long long>(n), (nos > 0.0 ? 100.0 * n / nos : 0.0)).Data());
        };
        std::cout << std::left << std::setw(10) << TString::Format("(%g,%g)", groups[g].pt1_min, groups[g].pt2_min).Data()
                  << std::right << std::setw(10) << static_cast<Long64_t>(nos)
                  << std::fixed << std::setprecision(2) << std::setw(13) << (has_lumi ? (nos / L_ub_inv) : 0.0)
                  << std::setw(16) << cell(gh[g].dphi_corr)
                  << std::setw(16) << cell(gh[g].dphi_mpi)
                  << std::setw(16) << cell(gh[g].dphi_diff)
                  << std::setw(16) << cell(gh[g].dphi_samesys)
                  << std::setw(16) << cell(gh[g].dphi_other)
                  << std::setw(10) << gh[g].dphi_corr->GetMean()
                  << std::setw(10) << gh[g].dphi_diff->GetMean() << std::endl;
    }
    std::cout << "=============================================================================================\n" << std::endl;
    std::cout.flags(cout_flags);
    std::cout.precision(cout_prec);

    // Negative OS - SS bins (kept unchanged in the output file; the _perevt versions share them).
    int nNegSub = 0;
    for (std::size_t g = 0; g < groups.size(); ++g) {
        nNegSub += warnNegativeBins(extra_hists[2 * g], groups[g].label.c_str());
        nNegSub += warnNegativeBins(extra_hists[2 * g + 1], groups[g].label.c_str());
    }
    if (nNegSub == 0) std::cout << "Prompt OS - SS: no negative bins in any pT group." << std::endl;

    auto forEachDerived = [](DerivedSet& ds, auto fn) {
        fn(ds.dphi_mpi); fn(ds.dphi_diff); fn(ds.dphi_samesys); fn(ds.dphi_other);
        fn(ds.xT_mpi);   fn(ds.xT_diff);   fn(ds.xT_samesys);   fn(ds.xT_other);
        fn(ds.dphi_os);  fn(ds.dphi_corr); fn(ds.dphi_ss);      fn(ds.dphi_sub);
        fn(ds.dphi_cat0); fn(ds.dphi_cat1); fn(ds.dphi_cat2);   fn(ds.dphi_cat3);
        fn(ds.xT_os);    fn(ds.xT_corr);   fn(ds.xT_ss);        fn(ds.xT_sub);
        fn(ds.xT_cat0);  fn(ds.xT_cat1);   fn(ds.xT_cat2);     fn(ds.xT_cat3);
    };

    auto freeAllHists = [&]() {
        for (auto& h : gh) {
            delete h.dphi_os;   delete h.dphi_corr;   delete h.dphi_ss;
            delete h.dphi_cat0; delete h.dphi_cat1; delete h.dphi_cat2; delete h.dphi_cat3;
            delete h.xT_os;     delete h.xT_corr;     delete h.xT_ss;
            delete h.xT_cat0;   delete h.xT_cat1;   delete h.xT_cat2;   delete h.xT_cat3;
            delete h.dphi_mpi;  delete h.dphi_diff;   delete h.dphi_samesys; delete h.dphi_other;
            delete h.xT_mpi;    delete h.xT_diff;     delete h.xT_samesys;   delete h.xT_other;
            forEachDerived(h.pe, [](TH1D* p) { delete p; });
            forEachDerived(h.xs, [](TH1D* p) { delete p; });
        }
        for (TH1D* h : extra_hists) delete h;
    };

    // Write output ROOT file.
    const std::string outdir = gSystem->DirName(outfile);
    if (!outdir.empty() && outdir != ".") {
        gSystem->mkdir(outdir.c_str(), kTRUE);
    }
    TFile* f_out = TFile::Open(outfile, "RECREATE");
    if (!f_out || f_out->IsZombie()) {
        std::cerr << "Error: cannot create output file " << outfile << std::endl;
        delete f_out;
        freeAllHists();
        f_in->Close();
        delete f_in;
        return;
    }
    f_out->cd();
    bool outWriteErr = false;
    auto writeHist = [&](TH1* h) {
        if (h && h->Write("", TObject::kOverwrite) <= 0) outWriteErr = true;
    };
    if (hRunInfo) {
        TH1D* hRunCopy = static_cast<TH1D*>(hRunInfo->Clone("hRunInfo"));
        writeHist(hRunCopy);
        delete hRunCopy;
    }

    for (auto& h : gh) {
        writeHist(h.dphi_os);   writeHist(h.dphi_corr);   writeHist(h.dphi_ss);
        writeHist(h.dphi_cat0); writeHist(h.dphi_cat1); writeHist(h.dphi_cat2); writeHist(h.dphi_cat3);
        writeHist(h.xT_os);     writeHist(h.xT_corr);     writeHist(h.xT_ss);
        writeHist(h.xT_cat0);   writeHist(h.xT_cat1);   writeHist(h.xT_cat2);   writeHist(h.xT_cat3);
        writeHist(h.dphi_mpi);  writeHist(h.dphi_diff);  writeHist(h.dphi_samesys);  writeHist(h.dphi_other);
        writeHist(h.xT_mpi);    writeHist(h.xT_diff);    writeHist(h.xT_samesys);    writeHist(h.xT_other);
        forEachDerived(h.pe, writeHist);
        if (has_lumi) forEachDerived(h.xs, writeHist);
    }
    for (TH1D* h : extra_hists) writeHist(h);
    outWriteErr = outWriteErr || f_out->TestBit(TFile::kWriteError) || f_out->IsZombie();
    f_out->Close();
    outWriteErr = outWriteErr || f_out->TestBit(TFile::kWriteError);
    delete f_out;
    if (outWriteErr) {
        std::cerr << "Error: failed while writing histograms to " << outfile << " (disk full or I/O error)"
                  << std::endl;
    }

    // Generate plots (labels: generator setup from jobinfo / file name, effective track cuts).
    // Both per-event (1/N_evt dN/dX) and differential cross-section (dsigma/dX, *_xsec) sets are saved.
    gSystem->mkdir(plot_dir, kTRUE);
    const std::string pdir(plot_dir);
    const float te = eff_trk_eta_max;
    const float tp = eff_trk_pt_min;
    drawGridCanvas("c_dphi_grid", "D0-D0bar delta_phi pT groups", groups, gh, true, ri, y_max, pdir + "/DDbar_dphi_pTgroups_grid", te, tp, false);
    drawGridCanvas("c_xT_grid", "D0-D0bar xT pT groups", groups, gh, false, ri, y_max, pdir + "/DDbar_xT_pTgroups_grid", te, tp, false);
    drawOverlayCanvas("c_dphi_ov", "D0-D0bar delta_phi overlay", groups, gh, true, ri, y_max, pdir + "/DDbar_dphi_pTgroups_overlay", 0, te, tp, false);
    drawOverlayCanvas("c_xT_ov", "D0-D0bar xT overlay", groups, gh, false, ri, y_max, pdir + "/DDbar_xT_pTgroups_overlay", 0, te, tp, false);
    drawScatteringGridCanvas("c_dphi_scat", "D0-D0bar delta_phi by scattering origin", groups, gh, true, ri, y_max, pdir + "/DDbar_dphi_pTgroups_scattering_grid", te, tp, false);
    drawScatteringGridCanvas("c_xT_scat", "D0-D0bar xT by scattering origin", groups, gh, false, ri, y_max, pdir + "/DDbar_xT_pTgroups_scattering_grid", te, tp, false);
    if (has_sys_branches) {
        drawOverlayCanvas("c_dphi_ov_diff", "D0-D0bar delta_phi overlay (diff. MPI)", groups, gh, true, ri, y_max, pdir + "/DDbar_dphi_pTgroups_overlay_diffMPI", 1, te, tp, false);
        drawOverlayCanvas("c_xT_ov_diff", "D0-D0bar xT overlay (diff. MPI)", groups, gh, false, ri, y_max, pdir + "/DDbar_xT_pTgroups_overlay_diffMPI", 1, te, tp, false);
    }

    if (has_lumi) {
        drawGridCanvas("c_dphi_grid_xs", "D0-D0bar dsigma/d(delta_phi) pT groups", groups, gh, true, ri, y_max, pdir + "/DDbar_dphi_pTgroups_grid_xsec", te, tp, true);
        drawGridCanvas("c_xT_grid_xs", "D0-D0bar dsigma/dxT pT groups", groups, gh, false, ri, y_max, pdir + "/DDbar_xT_pTgroups_grid_xsec", te, tp, true);
        drawOverlayCanvas("c_dphi_ov_xs", "D0-D0bar dsigma/d(delta_phi) overlay", groups, gh, true, ri, y_max, pdir + "/DDbar_dphi_pTgroups_overlay_xsec", 0, te, tp, true);
        drawOverlayCanvas("c_xT_ov_xs", "D0-D0bar dsigma/dxT overlay", groups, gh, false, ri, y_max, pdir + "/DDbar_xT_pTgroups_overlay_xsec", 0, te, tp, true);
        drawScatteringGridCanvas("c_dphi_scat_xs", "D0-D0bar dsigma/d(delta_phi) by scattering origin", groups, gh, true, ri, y_max, pdir + "/DDbar_dphi_pTgroups_scattering_grid_xsec", te, tp, true);
        drawScatteringGridCanvas("c_xT_scat_xs", "D0-D0bar dsigma/dxT by scattering origin", groups, gh, false, ri, y_max, pdir + "/DDbar_xT_pTgroups_scattering_grid_xsec", te, tp, true);
        if (has_sys_branches) {
            drawOverlayCanvas("c_dphi_ov_diff_xs", "D0-D0bar dsigma/d(delta_phi) overlay (diff. MPI)", groups, gh, true, ri, y_max, pdir + "/DDbar_dphi_pTgroups_overlay_diffMPI_xsec", 1, te, tp, true);
            drawOverlayCanvas("c_xT_ov_diff_xs", "D0-D0bar dsigma/dxT overlay (diff. MPI)", groups, gh, false, ri, y_max, pdir + "/DDbar_xT_pTgroups_overlay_diffMPI_xsec", 1, te, tp, true);
        }
    }

    freeAllHists();
    f_in->Close();
    delete f_in;
}
