#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <string>
#include <vector>

#include "TCanvas.h"
#include "TFile.h"
#include "TH1D.h"
#include "TLatex.h"
#include "TLegend.h"
#include "TLorentzVector.h"
#include "TMath.h"
#include "TPad.h"
#include "TROOT.h"
#include "TRandom3.h"
#include "TStyle.h"
#include "TSystem.h"
#include "TTree.h"

namespace {

constexpr float upper_limit = TMath::Pi();
constexpr float lower_limit = -TMath::Pi();

float transition_phi(float& D0del_phi) {
    // Confine delta_phi to [-pi/2, 3*pi/2).
    if (D0del_phi > upper_limit) {
        D0del_phi = D0del_phi - 2 * TMath::Pi();
    }
    if (D0del_phi < lower_limit) {
        D0del_phi = 2 * TMath::Pi() + D0del_phi;
    }
    if (D0del_phi < -0.5 * TMath::Pi() && D0del_phi >= -1 * TMath::Pi()) {
        D0del_phi = 2 * TMath::Pi() + D0del_phi;
    }
    // Float-rounding guards at both boundaries of [-pi/2, 3*pi/2).
    if (D0del_phi < -0.5 * TMath::Pi()) {
        D0del_phi = 2 * TMath::Pi() + D0del_phi;
    }
    if (D0del_phi >= 1.5 * TMath::Pi()) {
        D0del_phi = std::nextafter(static_cast<float>(1.5 * TMath::Pi()), 0.0f);
    }
    return D0del_phi;
}

// Isotropic 2-body D0 -> K- pi+ decay in D0 rest frame (spin-0 pseudoscalar).
bool passD0KpiTrackEta(float pt, float y, float phi, float trk_eta_max, TRandom3& rng) {
    constexpr double mD = 1.86484, mK = 0.493677, mPi = 0.139570;
    const double pstar = std::sqrt((mD * mD - (mK + mPi) * (mK + mPi)) *
                                   (mD * mD - (mK - mPi) * (mK - mPi))) / (2.0 * mD);
    const double mt = std::hypot(mD, static_cast<double>(pt));
    TLorentzVector pD(pt * std::cos(phi), pt * std::sin(phi), mt * std::sinh(y), mt * std::cosh(y));

    const double costh = rng.Uniform(-1.0, 1.0);
    const double sinth = std::sqrt(std::max(0.0, 1.0 - costh * costh));
    const double phis  = rng.Uniform(0.0, 2.0 * TMath::Pi());
    const double px = pstar * sinth * std::cos(phis);
    const double py = pstar * sinth * std::sin(phis);
    const double pz = pstar * costh;

    TLorentzVector k(px, py, pz, std::hypot(mK, pstar));
    TLorentzVector pi(-px, -py, -pz, std::hypot(mPi, pstar));
    const TVector3 bv = pD.BoostVector();
    k.Boost(bv);
    pi.Boost(bv);
    return (std::fabs(k.Eta()) < trk_eta_max) && (std::fabs(pi.Eta()) < trk_eta_max);
}

struct CachedD0Decay {
    int pid;
    float pt;
    float y;
    float phi;
    bool pass;
};

bool evalOrLookupD0(
    std::vector<CachedD0Decay>& cache,
    int pid, float pt, float y, float phi,
    float trk_eta_max, TRandom3& rng
) {
    for (const auto& d : cache) {
        if (d.pid == pid && d.pt == pt && d.y == y && d.phi == phi) return d.pass;
    }
    const bool ok = passD0KpiTrackEta(pt, y, phi, trk_eta_max, rng);
    cache.push_back({pid, pt, y, phi, ok});
    return ok;
}

struct PtGroupSpec {
    float pt1_min;
    float pt2_min;
    std::string tag;
    std::string label;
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

    // Derived per-event densities (1/Nevt) dN/dX
    TH1D* dphi_os_pe = nullptr;
    TH1D* dphi_corr_pe = nullptr;
    TH1D* dphi_ss_pe = nullptr;
    TH1D* dphi_sub_pe = nullptr;
    TH1D* dphi_cat0_pe = nullptr;
    TH1D* dphi_cat1_pe = nullptr;
    TH1D* dphi_cat2_pe = nullptr;
    TH1D* dphi_cat3_pe = nullptr;
    TH1D* dphi_mpi_pe = nullptr;
    TH1D* dphi_diff_pe = nullptr;
    TH1D* dphi_samesys_pe = nullptr;
    TH1D* dphi_other_pe = nullptr;

    TH1D* xT_os_pe = nullptr;
    TH1D* xT_corr_pe = nullptr;
    TH1D* xT_ss_pe = nullptr;
    TH1D* xT_sub_pe = nullptr;
    TH1D* xT_cat0_pe = nullptr;
    TH1D* xT_cat1_pe = nullptr;
    TH1D* xT_cat2_pe = nullptr;
    TH1D* xT_cat3_pe = nullptr;
    TH1D* xT_mpi_pe = nullptr;
    TH1D* xT_diff_pe = nullptr;
    TH1D* xT_samesys_pe = nullptr;
    TH1D* xT_other_pe = nullptr;
};

void divideByBinWidth(TH1D* h) {
    for (int i = 1; i <= h->GetNbinsX(); ++i) {
        const double w = h->GetBinWidth(i);
        if (w <= 0.0) continue;
        h->SetBinContent(i, h->GetBinContent(i) / w);
        h->SetBinError(i, h->GetBinError(i) / w);
    }
}

TH1D* bookRawHist(const char* name, const char* title, int nbins, double xmin, double xmax) {
    TH1D* h = new TH1D(name, title, nbins, xmin, xmax);
    h->SetDirectory(nullptr);
    h->Sumw2();
    return h;
}

TH1D* makePerEvent(const TH1D* src, const char* name, const char* ytitle, double nAccepted) {
    TH1D* h = static_cast<TH1D*>(src->Clone(name));
    h->SetDirectory(nullptr);
    h->GetYaxis()->SetTitle(ytitle);
    if (nAccepted > 0.0) {
        h->Scale(1.0 / nAccepted);
        divideByBinWidth(h);
    }
    return h;
}

void styleHist(TH1D* h, int color, int marker, int lstyle = 1, int lwidth = 2, float msize = 0.85) {
    h->SetLineColor(color);
    h->SetMarkerColor(color);
    h->SetMarkerStyle(marker);
    h->SetMarkerSize(msize);
    h->SetLineStyle(lstyle);
    h->SetLineWidth(lwidth);
}

double findPositiveMin(const std::vector<TH1D*>& hists) {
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

void drawGridCanvas(
    const char* cname,
    const char* ctitle,
    const std::vector<PtGroupSpec>& groups,
    const std::vector<GroupHists>& gh,
    bool isDphi,
    double eCM_GeV,
    float y_max,
    const std::string& out_base,
    float trk_eta_max = -1.0f
) {
    TCanvas* c = new TCanvas(cname, ctitle, 1800, 950);
    c->Divide(4, 2, 0.008, 0.012);

    std::vector<TH1*> cleanup;
    std::vector<TLegend*> leg_cleanup;

    for (std::size_t g = 0; g < groups.size(); ++g) {
        c->cd(static_cast<int>(g + 1));
        gPad->SetLeftMargin(0.16);
        gPad->SetRightMargin(0.04);
        gPad->SetTopMargin(0.12);
        gPad->SetBottomMargin(0.14);

        TH1D* h_tot = isDphi ? gh[g].dphi_corr_pe : gh[g].xT_corr_pe;
        TH1D* h_c1  = isDphi ? gh[g].dphi_cat1_pe : gh[g].xT_cat1_pe;
        TH1D* h_c2  = isDphi ? gh[g].dphi_cat2_pe : gh[g].xT_cat2_pe;
        TH1D* h_c3  = isDphi ? gh[g].dphi_cat3_pe : gh[g].xT_cat3_pe;
        TH1D* h_sub = isDphi ? gh[g].dphi_sub_pe  : gh[g].xT_sub_pe;

        styleHist(h_tot, kBlack, 20, 1, 2, 0.75);
        styleHist(h_c1, kRed + 1, 21, 1, 2, 0.70);
        styleHist(h_c2, kBlue + 1, 22, 1, 2, 0.70);
        styleHist(h_c3, kGreen + 2, 23, 1, 2, 0.70);
        styleHist(h_sub, kGray + 2, 25, 3, 2, 0.65);

        double ymax = std::max(h_tot->GetMaximum(), h_sub->GetMaximum());
        if (ymax <= 0.0) ymax = 1e-6;

        TH1D* frame = static_cast<TH1D*>(h_tot->Clone(Form("%s_frame_%zu", cname, g)));
        frame->SetDirectory(nullptr);
        frame->SetTitle("");
        frame->GetXaxis()->SetTitle(isDphi ? "#Delta#phi [rad]" : "x_{T} = p_{T,sub} / p_{T,lead}");
        frame->GetYaxis()->SetTitle(isDphi ? "(1/N_{evt}) dN/d#Delta#phi [rad^{-1}]" : "(1/N_{evt}) dN/dx_{T}");
        frame->GetXaxis()->SetTitleSize(0.052);
        frame->GetYaxis()->SetTitleSize(0.048);
        frame->GetXaxis()->SetLabelSize(0.045);
        frame->GetYaxis()->SetLabelSize(0.042);
        frame->GetYaxis()->SetTitleOffset(1.55);
        frame->GetYaxis()->SetMaxDigits(3);
        frame->SetMinimum(0.0);
        frame->SetMaximum(ymax * 1.70);
        frame->Draw("AXIS");
        cleanup.push_back(frame);

        h_tot->Draw("E1 SAME");
        if (h_c1->GetEntries() > 0) h_c1->Draw("HIST E1 SAME");
        if (h_c2->GetEntries() > 0) h_c2->Draw("HIST E1 SAME");
        if (h_c3->GetEntries() > 0) h_c3->Draw("HIST E1 SAME");
        const double n_os_ss = isDphi
            ? (gh[g].dphi_os->GetEntries() + gh[g].dphi_ss->GetEntries())
            : (gh[g].xT_os->GetEntries() + gh[g].xT_ss->GetEntries());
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
        if (g == 1) {
            TLatex info;
            info.SetNDC();
            info.SetTextFont(42);
            info.SetTextSize(0.039);
            info.DrawLatex(0.19, 0.80, Form("PYTHIA8 CP5 pp %.2f TeV", eCM_GeV / 1000.0));
            info.DrawLatex(0.19, 0.73, Form("Same-scat. D^{0}#bar{D}^{0}, |y| < %.1f", y_max));
            if (trk_eta_max > 0.0f) {
                info.DrawLatex(0.19, 0.66, Form("D^{0}#rightarrowK#pi, |#eta_{trk}| < %.1f", trk_eta_max));
            }
        }
    }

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
    double eCM_GeV,
    float y_max,
    const std::string& out_base,
    float trk_eta_max = -1.0f
) {
    TCanvas* c = new TCanvas(cname, ctitle, 1800, 950);
    c->Divide(4, 2, 0.008, 0.012);

    std::vector<TH1*> cleanup;
    std::vector<TLegend*> leg_cleanup;

    for (std::size_t g = 0; g < groups.size(); ++g) {
        c->cd(static_cast<int>(g + 1));
        gPad->SetLeftMargin(0.16);
        gPad->SetRightMargin(0.04);
        gPad->SetTopMargin(0.12);
        gPad->SetBottomMargin(0.14);

        TH1D* h_all   = isDphi ? gh[g].dphi_os_pe    : gh[g].xT_os_pe;
        TH1D* h_same  = isDphi ? gh[g].dphi_corr_pe  : gh[g].xT_corr_pe;
        TH1D* h_mpi   = isDphi ? gh[g].dphi_mpi_pe   : gh[g].xT_mpi_pe;
        TH1D* h_diff  = isDphi ? gh[g].dphi_diff_pe  : gh[g].xT_diff_pe;
        TH1D* h_ssys  = isDphi ? gh[g].dphi_samesys_pe : gh[g].xT_samesys_pe;
        TH1D* h_other = isDphi ? gh[g].dphi_other_pe : gh[g].xT_other_pe;

        styleHist(h_all, kBlack, 20, 1, 2, 0.75);
        styleHist(h_same, kRed + 1, 21, 1, 2, 0.70);
        styleHist(h_mpi, kRed - 7, 25, 2, 2, 0.60);
        styleHist(h_diff, kBlue + 1, 22, 1, 2, 0.70);
        styleHist(h_ssys, kMagenta + 1, 26, 1, 2, 0.60);
        styleHist(h_other, kGray + 2, 24, 3, 2, 0.60);

        double ymax = h_all->GetMaximum();
        if (ymax <= 0.0) ymax = 1e-6;

        TH1D* frame = static_cast<TH1D*>(h_all->Clone(Form("%s_frame_%zu", cname, g)));
        frame->SetDirectory(nullptr);
        frame->SetTitle("");
        frame->GetXaxis()->SetTitle(isDphi ? "#Delta#phi [rad]" : "x_{T} = p_{T,sub} / p_{T,lead}");
        frame->GetYaxis()->SetTitle(isDphi ? "(1/N_{evt}) dN/d#Delta#phi [rad^{-1}]" : "(1/N_{evt}) dN/dx_{T}");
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
        if (g == 1) {
            TLatex info;
            info.SetNDC();
            info.SetTextFont(42);
            info.SetTextSize(0.039);
            info.DrawLatex(0.19, 0.80, Form("PYTHIA8 CP5 pp %.2f TeV", eCM_GeV / 1000.0));
            info.DrawLatex(0.19, 0.73, Form("Prompt D^{0}#bar{D}^{0}, |y| < %.1f", y_max));
            if (trk_eta_max > 0.0f) {
                info.DrawLatex(0.19, 0.66, Form("D^{0}#rightarrowK#pi, |#eta_{trk}| < %.1f", trk_eta_max));
            }
        }
    }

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
    double eCM_GeV,
    float y_max,
    const std::string& out_base,
    int which = 0,
    float trk_eta_max = -1.0f
) {
    TCanvas* c = new TCanvas(cname, ctitle, 900, 680);
    c->SetLeftMargin(0.14);
    c->SetRightMargin(0.05);
    c->SetTopMargin(0.09);
    c->SetBottomMargin(0.12);
    c->SetLogy(1);

    const int colors[8]  = {kBlack, kRed + 1, kBlue + 1, kGreen + 2, kMagenta + 1, kOrange + 7, kCyan + 2, kViolet + 1};
    const int markers[8] = {20, 21, 22, 23, 24, 25, 26, 32};

    std::vector<TH1D*> curves;
    curves.reserve(groups.size());
    double ymax = 0.0;
    for (std::size_t g = 0; g < groups.size(); ++g) {
        TH1D* src = (which == 1) ? (isDphi ? gh[g].dphi_diff_pe : gh[g].xT_diff_pe)
                                 : (isDphi ? gh[g].dphi_corr_pe : gh[g].xT_corr_pe);
        TH1D* h = static_cast<TH1D*>(src->Clone(Form("%s_ov_%zu", cname, g)));
        h->SetDirectory(nullptr);
        styleHist(h, colors[g], markers[g], 1, 2, 0.95);
        if (h->GetMaximum() > ymax) ymax = h->GetMaximum();
        curves.push_back(h);
    }

    const double ymin = std::max(findPositiveMin(curves) * 0.4, 1e-9);
    if (ymax <= ymin) ymax = ymin * 100.0;

    TH1D* frame = static_cast<TH1D*>(curves[0]->Clone(Form("%s_frame", cname)));
    frame->SetDirectory(nullptr);
    frame->SetTitle("");
    frame->GetXaxis()->SetTitle(isDphi ? "#Delta#phi [rad]" : "x_{T} = p_{T,subleading} / p_{T,leading}");
    frame->GetYaxis()->SetTitle(isDphi ? "(1/N_{evt}) dN/d#Delta#phi [rad^{-1}]" : "(1/N_{evt}) dN/dx_{T}");
    frame->GetXaxis()->SetTitleSize(0.045);
    frame->GetYaxis()->SetTitleSize(0.045);
    frame->GetYaxis()->SetTitleOffset(1.35);
    frame->SetMinimum(ymin);
    frame->SetMaximum(ymax * 16.0);
    frame->Draw("AXIS");

    for (TH1D* h : curves) {
        if (h->GetEntries() > 0) h->Draw("E1 SAME");
    }

    TLegend* leg = new TLegend(0.16, 0.75, 0.93, 0.89);
    leg->SetNColumns(4);
    leg->SetBorderSize(0);
    leg->SetFillStyle(0);
    leg->SetTextSize(0.029);
    for (std::size_t g = 0; g < groups.size(); ++g) {
        leg->AddEntry(curves[g], Form("(%.0f, %.0f)", groups[g].pt1_min, groups[g].pt2_min), "lp");
    }
    leg->Draw();

    TLatex header;
    header.SetNDC();
    header.SetTextFont(42);
    header.SetTextSize(trk_eta_max > 0.0f ? 0.030 : 0.033);
    const std::string trk_str = (trk_eta_max > 0.0f) ? Form(", |#eta_{trk}|<%.1f", trk_eta_max) : "";
    header.DrawLatex(
        0.14, 0.935,
        Form("PYTHIA8 SoftQCD CP5 pp #sqrt{s}=%.2f TeV, %s Prompt D^{0}#bar{D}^{0}, |y|<%.1f%s",
             eCM_GeV / 1000.0, (which == 1 ? "Diff.-MPI-scat." : "Same-scat."), y_max, trk_str.c_str())
    );

    c->SaveAs((out_base + ".pdf").c_str());
    c->SaveAs((out_base + ".png").c_str());

    for (TH1D* h : curves) delete h;
    delete frame;
    delete leg;
    delete c;
}

}  // namespace

void analyze_DDbar_pTgroups(
    const char* infile = "output/ddbar_SoftQCD_CP5_5360GeV.root",
    const char* outfile = "root_file/DDbar_dphi_xT_CP5_5360GeV_pTgroups.root",
    float y_max = 1.0,
    float pt_max = 100.0,
    const char* plot_dir = "figures",
    float trk_eta_max = -1.0
) {
    gROOT->SetBatch(kTRUE);
    gStyle->SetOptStat(0);

    TFile* f_in = TFile::Open(infile, "READ");
    if (!f_in || f_in->IsZombie()) {
        std::cerr << "Error: cannot open input file " << infile << std::endl;
        return;
    }

    TTree* ddbar = dynamic_cast<TTree*>(f_in->Get("ddbar"));
    if (!ddbar) {
        std::cerr << "Error: TTree 'ddbar' not found in " << infile << std::endl;
        f_in->Close();
        delete f_in;
        return;
    }

    TH1D* hRunInfo = dynamic_cast<TH1D*>(f_in->Get("hRunInfo"));
    if (!hRunInfo || hRunInfo->GetNbinsX() < 4) {
        std::cerr << "Error: TH1D 'hRunInfo' missing in " << infile << std::endl;
        f_in->Close();
        delete f_in;
        return;
    }

    const double nAccepted = hRunInfo->GetBinContent(1);
    const double nJobs = hRunInfo->GetBinContent(3);
    const double sigmaGen_mb = (nJobs > 0.0) ? (hRunInfo->GetBinContent(2) / nJobs) : 0.0;
    const double eCM_GeV = (nJobs > 0.0) ? (hRunInfo->GetBinContent(4) / nJobs) : 5360.0;
    if (nAccepted <= 0.0) {
        std::cerr << "Error: invalid nAccepted (" << nAccepted << ") in hRunInfo" << std::endl;
        f_in->Close();
        delete f_in;
        return;
    }

    const std::vector<PtGroupSpec> groups = {
        {3.0f,  3.0f, "pt3_3",  "p_{T,lead}>3, p_{T,sub}>3 GeV/c"},
        {6.0f,  3.0f, "pt6_3",  "p_{T,lead}>6, p_{T,sub}>3 GeV/c"},
        {5.0f,  1.0f, "pt5_1",  "p_{T,lead}>5, p_{T,sub}>1 GeV/c"},
        {5.0f,  2.0f, "pt5_2",  "p_{T,lead}>5, p_{T,sub}>2 GeV/c"},
        {5.0f,  3.0f, "pt5_3",  "p_{T,lead}>5, p_{T,sub}>3 GeV/c"},
        {10.0f, 1.0f, "pt10_1", "p_{T,lead}>10, p_{T,sub}>1 GeV/c"},
        {10.0f, 2.0f, "pt10_2", "p_{T,lead}>10, p_{T,sub}>2 GeV/c"},
        {10.0f, 3.0f, "pt10_3", "p_{T,lead}>10, p_{T,sub}>3 GeV/c"}
    };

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

    Int_t pid1 = 0, pid2 = 0, ievt = -1;
    Float_t pt1 = 0.0f, pt2 = 0.0f, y1 = 0.0f, y2 = 0.0f;
    Float_t phi1 = 0.0f, phi2 = 0.0f, xT = 0.0f;
    Bool_t is_OS = kFALSE, bhadr_decay1 = kFALSE, bhadr_decay2 = kFALSE;
    Bool_t same_hard_scattering = kFALSE;
    Int_t category = 0;

    if (ddbar->GetBranch("pid1")) ddbar->SetBranchAddress("pid1", &pid1);
    if (ddbar->GetBranch("pid2")) ddbar->SetBranchAddress("pid2", &pid2);
    if (ddbar->GetBranch("ievt")) ddbar->SetBranchAddress("ievt", &ievt);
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

    TRandom3 rng(12345);
    Int_t prev_ievt = -999999;
    std::vector<CachedD0Decay> evt_d0_cache;

    const Long64_t nEntries = ddbar->GetEntries();
    for (Long64_t i = 0; i < nEntries; ++i) {
        ddbar->GetEntry(i);
        if (trk_eta_max > 0.0f && ievt != prev_ievt) {
            evt_d0_cache.clear();
            prev_ievt = ievt;
        }
        if (bhadr_decay1 || bhadr_decay2) continue;
        if (std::fabs(y1) >= y_max || std::fabs(y2) >= y_max) continue;
        if (pt1 >= pt_max || pt2 >= pt_max) continue;
        if (trk_eta_max > 0.0f) {
            const bool ok1 = evalOrLookupD0(evt_d0_cache, pid1, pt1, y1, phi1, trk_eta_max, rng);
            const bool ok2 = evalOrLookupD0(evt_d0_cache, pid2, pt2, y2, phi2, trk_eta_max, rng);
            if (!ok1 || !ok2) continue;
        }

        Float_t dphi = phi1 - phi2;
        transition_phi(dphi);
        const Double_t xT_fill = (xT >= 1.0f) ? std::nextafter(1.0, 0.0) : static_cast<Double_t>(xT);
        const bool same_hard_flag = has_same_hard_branch ? (same_hard_scattering != 0) : true;

        for (std::size_t g = 0; g < groups.size(); ++g) {
            if (pt1 < groups[g].pt1_min || pt2 < groups[g].pt2_min) continue;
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

    // Build OS - SS and (1/Nevt) dN/dX histograms.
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

        const char* yd = "(1/N_{evt}) dN/d#Delta#phi [rad^{-1}]";
        const char* yx = "(1/N_{evt}) dN/dx_{T}";
        gh[g].dphi_os_pe   = makePerEvent(gh[g].dphi_os,   Form("h_dphi_%s_OS_prompt_perevt", t), yd, nAccepted);
        gh[g].dphi_corr_pe = makePerEvent(gh[g].dphi_corr, Form("h_dphi_%s_OS_prompt_corr_perevt", t), yd, nAccepted);
        gh[g].dphi_ss_pe   = makePerEvent(gh[g].dphi_ss,   Form("h_dphi_%s_SS_prompt_perevt", t), yd, nAccepted);
        gh[g].dphi_sub_pe  = makePerEvent(dphi_sub,        Form("h_dphi_%s_OS_sub_SS_prompt_perevt", t), yd, nAccepted);
        gh[g].dphi_cat0_pe = makePerEvent(gh[g].dphi_cat0, Form("h_dphi_%s_OS_prompt_cat0_perevt", t), yd, nAccepted);
        gh[g].dphi_cat1_pe = makePerEvent(gh[g].dphi_cat1, Form("h_dphi_%s_OS_prompt_cat1_perevt", t), yd, nAccepted);
        gh[g].dphi_cat2_pe = makePerEvent(gh[g].dphi_cat2, Form("h_dphi_%s_OS_prompt_cat2_perevt", t), yd, nAccepted);
        gh[g].dphi_cat3_pe = makePerEvent(gh[g].dphi_cat3, Form("h_dphi_%s_OS_prompt_cat3_perevt", t), yd, nAccepted);
        gh[g].dphi_mpi_pe  = makePerEvent(gh[g].dphi_mpi,  Form("h_dphi_%s_OS_prompt_samehard_MPI_perevt", t), yd, nAccepted);
        gh[g].dphi_diff_pe = makePerEvent(gh[g].dphi_diff, Form("h_dphi_%s_OS_prompt_diffMPI_perevt", t), yd, nAccepted);
        gh[g].dphi_samesys_pe = makePerEvent(gh[g].dphi_samesys, Form("h_dphi_%s_OS_prompt_samesys_diffpair_perevt", t), yd, nAccepted);
        gh[g].dphi_other_pe = makePerEvent(gh[g].dphi_other, Form("h_dphi_%s_OS_prompt_other_perevt", t), yd, nAccepted);

        gh[g].xT_os_pe   = makePerEvent(gh[g].xT_os,   Form("h_xT_%s_OS_prompt_perevt", t), yx, nAccepted);
        gh[g].xT_corr_pe = makePerEvent(gh[g].xT_corr, Form("h_xT_%s_OS_prompt_corr_perevt", t), yx, nAccepted);
        gh[g].xT_ss_pe   = makePerEvent(gh[g].xT_ss,   Form("h_xT_%s_SS_prompt_perevt", t), yx, nAccepted);
        gh[g].xT_sub_pe  = makePerEvent(xT_sub,        Form("h_xT_%s_OS_sub_SS_prompt_perevt", t), yx, nAccepted);
        gh[g].xT_cat0_pe = makePerEvent(gh[g].xT_cat0, Form("h_xT_%s_OS_prompt_cat0_perevt", t), yx, nAccepted);
        gh[g].xT_cat1_pe = makePerEvent(gh[g].xT_cat1, Form("h_xT_%s_OS_prompt_cat1_perevt", t), yx, nAccepted);
        gh[g].xT_cat2_pe = makePerEvent(gh[g].xT_cat2, Form("h_xT_%s_OS_prompt_cat2_perevt", t), yx, nAccepted);
        gh[g].xT_cat3_pe = makePerEvent(gh[g].xT_cat3, Form("h_xT_%s_OS_prompt_cat3_perevt", t), yx, nAccepted);
        gh[g].xT_mpi_pe  = makePerEvent(gh[g].xT_mpi,  Form("h_xT_%s_OS_prompt_samehard_MPI_perevt", t), yx, nAccepted);
        gh[g].xT_diff_pe = makePerEvent(gh[g].xT_diff, Form("h_xT_%s_OS_prompt_diffMPI_perevt", t), yx, nAccepted);
        gh[g].xT_samesys_pe = makePerEvent(gh[g].xT_samesys, Form("h_xT_%s_OS_prompt_samesys_diffpair_perevt", t), yx, nAccepted);
        gh[g].xT_other_pe = makePerEvent(gh[g].xT_other, Form("h_xT_%s_OS_prompt_other_perevt", t), yx, nAccepted);
    }

    // Print summary table (Same-Scattering Prompt OS: category > 0 = FCR + FEX + GSP).
    std::cout << "\n==================== D0-D0bar Same-Scattering pT-Group Summary ====================" << std::endl;
    std::cout << "Input file : " << infile << std::endl;
    std::cout << "Run info   : eCM = " << eCM_GeV << " GeV, nAccepted = " << static_cast<Long64_t>(nAccepted)
              << ", sigmaGen = " << sigmaGen_mb << " mb, nJobs = " << nJobs << std::endl;
    std::cout << "Cuts       : Same-scattering Prompt (is_OS && !bhadr_decay1 && !bhadr_decay2 && same_hard_scattering && category>0), |y1,y2| < " << y_max
              << ", pt < " << pt_max << " GeV/c"
              << (trk_eta_max > 0.0f ? Form(", D0->Kpi |eta_trk| < %.1f", trk_eta_max) : "")
              << std::endl;
    std::cout << std::left << std::setw(10) << "Group"
              << std::right << std::setw(9) << "Corr_OS"
              << std::setw(9) << "OS-SS"
              << std::setw(10) << "Excl_Unc"
              << std::setw(13) << "Yield/Evt"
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
        std::cout << std::left << std::setw(10) << Form("(%.0f,%.0f)", groups[g].pt1_min, groups[g].pt2_min)
                  << std::right << std::setw(9) << static_cast<Long64_t>(ncorr)
                  << std::setw(9) << static_cast<Long64_t>(nos - nss)
                  << std::setw(10) << static_cast<Long64_t>(nunc)
                  << std::scientific << std::setprecision(2) << std::setw(13) << (ncorr / nAccepted)
                  << std::fixed << std::setprecision(1)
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
            return std::string(Form("%lld(%.1f%%)", static_cast<long long>(n), (nos > 0.0 ? 100.0 * n / nos : 0.0)));
        };
        std::cout << std::left << std::setw(10) << Form("(%.0f,%.0f)", groups[g].pt1_min, groups[g].pt2_min)
                  << std::right << std::setw(10) << static_cast<Long64_t>(nos)
                  << std::setw(16) << cell(gh[g].dphi_corr)
                  << std::setw(16) << cell(gh[g].dphi_mpi)
                  << std::setw(16) << cell(gh[g].dphi_diff)
                  << std::setw(16) << cell(gh[g].dphi_samesys)
                  << std::setw(16) << cell(gh[g].dphi_other)
                  << std::fixed << std::setprecision(2)
                  << std::setw(10) << gh[g].dphi_corr->GetMean()
                  << std::setw(10) << gh[g].dphi_diff->GetMean() << std::endl;
    }
    std::cout << "=============================================================================================\n" << std::endl;

    // Write output ROOT file.
    const std::string outdir = gSystem->DirName(outfile);
    if (!outdir.empty() && outdir != ".") {
        gSystem->mkdir(outdir.c_str(), kTRUE);
    }
    TFile* f_out = TFile::Open(outfile, "RECREATE");
    if (!f_out || f_out->IsZombie()) {
        std::cerr << "Error: cannot create output file " << outfile << std::endl;
        f_in->Close();
        delete f_in;
        return;
    }
    f_out->cd();
    TH1D* hRunCopy = static_cast<TH1D*>(hRunInfo->Clone("hRunInfo"));
    hRunCopy->Write();
    delete hRunCopy;

    for (const auto& h : gh) {
        h.dphi_os->Write();   h.dphi_corr->Write();   h.dphi_ss->Write();
        h.dphi_cat0->Write(); h.dphi_cat1->Write(); h.dphi_cat2->Write(); h.dphi_cat3->Write();
        h.xT_os->Write();     h.xT_corr->Write();     h.xT_ss->Write();
        h.xT_cat0->Write();   h.xT_cat1->Write();   h.xT_cat2->Write();   h.xT_cat3->Write();
        h.dphi_mpi->Write();  h.dphi_diff->Write();  h.dphi_samesys->Write();  h.dphi_other->Write();
        h.xT_mpi->Write();    h.xT_diff->Write();    h.xT_samesys->Write();    h.xT_other->Write();
        h.dphi_mpi_pe->Write(); h.dphi_diff_pe->Write(); h.dphi_samesys_pe->Write(); h.dphi_other_pe->Write();
        h.xT_mpi_pe->Write();   h.xT_diff_pe->Write();   h.xT_samesys_pe->Write();   h.xT_other_pe->Write();

        h.dphi_os_pe->Write();   h.dphi_corr_pe->Write();   h.dphi_ss_pe->Write();   h.dphi_sub_pe->Write();
        h.dphi_cat0_pe->Write(); h.dphi_cat1_pe->Write(); h.dphi_cat2_pe->Write(); h.dphi_cat3_pe->Write();
        h.xT_os_pe->Write();     h.xT_corr_pe->Write();     h.xT_ss_pe->Write();     h.xT_sub_pe->Write();
        h.xT_cat0_pe->Write();   h.xT_cat1_pe->Write();   h.xT_cat2_pe->Write();   h.xT_cat3_pe->Write();
    }
    for (TH1D* h : extra_hists) h->Write();
    f_out->Close();
    delete f_out;

    // Generate plots.
    gSystem->mkdir(plot_dir, kTRUE);
    const std::string pdir(plot_dir);
    drawGridCanvas("c_dphi_grid", "D0-D0bar delta_phi pT groups", groups, gh, true, eCM_GeV, y_max, pdir + "/DDbar_dphi_pTgroups_grid", trk_eta_max);
    drawGridCanvas("c_xT_grid", "D0-D0bar xT pT groups", groups, gh, false, eCM_GeV, y_max, pdir + "/DDbar_xT_pTgroups_grid", trk_eta_max);
    drawOverlayCanvas("c_dphi_ov", "D0-D0bar delta_phi overlay", groups, gh, true, eCM_GeV, y_max, pdir + "/DDbar_dphi_pTgroups_overlay", 0, trk_eta_max);
    drawOverlayCanvas("c_xT_ov", "D0-D0bar xT overlay", groups, gh, false, eCM_GeV, y_max, pdir + "/DDbar_xT_pTgroups_overlay", 0, trk_eta_max);
    drawScatteringGridCanvas("c_dphi_scat", "D0-D0bar delta_phi by scattering origin", groups, gh, true, eCM_GeV, y_max, pdir + "/DDbar_dphi_pTgroups_scattering_grid", trk_eta_max);
    drawScatteringGridCanvas("c_xT_scat", "D0-D0bar xT by scattering origin", groups, gh, false, eCM_GeV, y_max, pdir + "/DDbar_xT_pTgroups_scattering_grid", trk_eta_max);
    if (has_sys_branches) {
        drawOverlayCanvas("c_dphi_ov_diff", "D0-D0bar delta_phi overlay (diff. MPI)", groups, gh, true, eCM_GeV, y_max, pdir + "/DDbar_dphi_pTgroups_overlay_diffMPI", 1, trk_eta_max);
        drawOverlayCanvas("c_xT_ov_diff", "D0-D0bar xT overlay (diff. MPI)", groups, gh, false, eCM_GeV, y_max, pdir + "/DDbar_xT_pTgroups_overlay_diffMPI", 1, trk_eta_max);
    }

    for (auto& h : gh) {
        delete h.dphi_os;   delete h.dphi_corr;   delete h.dphi_ss;
        delete h.dphi_cat0; delete h.dphi_cat1; delete h.dphi_cat2; delete h.dphi_cat3;
        delete h.xT_os;     delete h.xT_corr;     delete h.xT_ss;
        delete h.xT_cat0;   delete h.xT_cat1;   delete h.xT_cat2;   delete h.xT_cat3;
        delete h.dphi_os_pe;   delete h.dphi_corr_pe;   delete h.dphi_ss_pe;   delete h.dphi_sub_pe;
        delete h.dphi_cat0_pe; delete h.dphi_cat1_pe; delete h.dphi_cat2_pe; delete h.dphi_cat3_pe;
        delete h.xT_os_pe;     delete h.xT_corr_pe;     delete h.xT_ss_pe;     delete h.xT_sub_pe;
        delete h.xT_cat0_pe;   delete h.xT_cat1_pe;   delete h.xT_cat2_pe;   delete h.xT_cat3_pe;
        delete h.dphi_mpi; delete h.dphi_diff; delete h.dphi_samesys; delete h.dphi_other;
        delete h.xT_mpi;   delete h.xT_diff;   delete h.xT_samesys;   delete h.xT_other;
        delete h.dphi_mpi_pe; delete h.dphi_diff_pe; delete h.dphi_samesys_pe; delete h.dphi_other_pe;
        delete h.xT_mpi_pe;   delete h.xT_diff_pe;   delete h.xT_samesys_pe;   delete h.xT_other_pe;
    }
    for (TH1D* h : extra_hists) delete h;
    f_in->Close();
    delete f_in;
}
