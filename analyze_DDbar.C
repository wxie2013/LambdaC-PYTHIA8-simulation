#include <cmath>
#include <iomanip>
#include <iostream>
#include <string>
#include <vector>

#include "TCanvas.h"
#include "TFile.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TLatex.h"
#include "TLegend.h"
#include "TLorentzVector.h"
#include "TMath.h"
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

void divideByBinWidth(TH1D* h) {
    for (int i = 1; i <= h->GetNbinsX(); ++i) {
        const double w = h->GetBinWidth(i);
        if (w <= 0.0) continue;
        h->SetBinContent(i, h->GetBinContent(i) / w);
        h->SetBinError(i, h->GetBinError(i) / w);
    }
}

TH1D* makeNormalized(const TH1D* src, const char* name, const char* ytitle) {
    TH1D* h = static_cast<TH1D*>(src->Clone(name));
    h->SetDirectory(nullptr);
    h->GetYaxis()->SetTitle(ytitle);
    const double integral = h->Integral();
    if (integral > 0.0) {
        h->Scale(1.0 / integral);
        divideByBinWidth(h);
    }
    return h;
}

TH1D* makeCrossSection(const TH1D* src, const char* name, const char* ytitle, double lumi_ub_inv) {
    TH1D* h = static_cast<TH1D*>(src->Clone(name));
    h->SetDirectory(nullptr);
    h->GetYaxis()->SetTitle(ytitle);
    if (lumi_ub_inv > 0.0) {
        h->Scale(1.0 / lumi_ub_inv);
        divideByBinWidth(h);
    }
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

void styleHist(TH1D* h, int color, int marker, int lstyle = 1, int lwidth = 2) {
    h->SetLineColor(color);
    h->SetMarkerColor(color);
    h->SetMarkerStyle(marker);
    h->SetMarkerSize(0.9);
    h->SetLineStyle(lstyle);
    h->SetLineWidth(lwidth);
}

void drawObservableCanvas(
    const char* cname,
    const char* ctitle,
    TH1D* h_total,
    TH1D* h_cat1,
    TH1D* h_cat2,
    TH1D* h_cat3,
    TH1D* h_cat0,
    TH1D* h_ss,
    const char* xtitle,
    const char* ytitle,
    const std::string& header_label,
    const std::string& out_base
) {
    TCanvas* c = new TCanvas(cname, ctitle, 850, 650);
    c->SetLeftMargin(0.13);
    c->SetRightMargin(0.05);
    c->SetTopMargin(0.08);
    c->SetBottomMargin(0.12);

    styleHist(h_total, kBlack, 20, 1, 2);
    styleHist(h_cat1, kRed + 1, 21, 1, 2);
    styleHist(h_cat2, kBlue + 1, 22, 1, 2);
    styleHist(h_cat3, kGreen + 2, 23, 1, 2);
    styleHist(h_cat0, kMagenta + 1, 24, 2, 2);
    styleHist(h_ss, kGray + 2, 25, 3, 2);

    double ymax = std::max(h_total->GetMaximum(), h_ss->GetMaximum());
    if (ymax <= 0.0) ymax = 1.0;

    TH1D* frame = static_cast<TH1D*>(h_total->Clone((std::string(cname) + "_frame").c_str()));
    frame->SetDirectory(nullptr);
    frame->SetTitle("");
    frame->GetXaxis()->SetTitle(xtitle);
    frame->GetYaxis()->SetTitle(ytitle);
    frame->GetXaxis()->SetTitleSize(0.045);
    frame->GetYaxis()->SetTitleSize(0.045);
    frame->GetYaxis()->SetTitleOffset(1.3);
    frame->SetMinimum(0.0);
    frame->SetMaximum(ymax * 1.35);
    frame->Draw("AXIS");

    h_total->Draw("E1 SAME");
    if (h_cat1->GetEntries() > 0) h_cat1->Draw("HIST E1 SAME");
    if (h_cat2->GetEntries() > 0) h_cat2->Draw("HIST E1 SAME");
    if (h_cat3->GetEntries() > 0) h_cat3->Draw("HIST E1 SAME");
    if (h_cat0->GetEntries() > 0) h_cat0->Draw("HIST E1 SAME");
    if (h_ss->GetEntries() > 0) h_ss->Draw("HIST E1 SAME");

    TLegend* leg = new TLegend(0.16, 0.62, 0.56, 0.89);
    leg->SetBorderSize(0);
    leg->SetFillStyle(0);
    leg->SetTextSize(0.032);
    leg->AddEntry(h_total, "Prompt OS (D^{0}#bar{D}^{0})", "lp");
    leg->AddEntry(h_cat1, "FCR (Flavor Creation)", "lp");
    leg->AddEntry(h_cat2, "FEX (Flavor Excitation)", "lp");
    leg->AddEntry(h_cat3, "GSP (Gluon Splitting)", "lp");
    leg->AddEntry(h_cat0, "Uncorrelated OS", "lp");
    leg->AddEntry(h_ss, "Prompt SS (D^{0}D^{0} + #bar{D}^{0}#bar{D}^{0})", "lp");
    leg->Draw();

    TLatex latex;
    latex.SetNDC();
    latex.SetTextFont(42);
    latex.SetTextSize(0.033);
    latex.DrawLatex(0.15, 0.935, header_label.c_str());

    c->SaveAs((out_base + ".pdf").c_str());
    c->SaveAs((out_base + ".png").c_str());

    delete frame;
    delete leg;
    delete c;
}

}  // namespace

void analyze_DDbar(
    const char* infile = "oo.root",
    const char* outfile = "root_file/DDbar_dphi_xT.root",
    float pt1_min = 2.0,
    float pt2_min = 2.0,
    float pt_max = 100.0,
    float y_max = 1.0,
    bool save_plots = true,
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

    // Read optional hadd-safe metadata histogram.
    double nAccepted = 0.0;
    double sigmaGen_mb = 0.0;
    double nJobs = 0.0;
    double eCM_GeV = 0.0;
    double L_ub_inv = 0.0;
    bool has_lumi = false;

    TH1D* hRunInfo = dynamic_cast<TH1D*>(f_in->Get("hRunInfo"));
    if (hRunInfo && hRunInfo->GetNbinsX() >= 4) {
        nAccepted = hRunInfo->GetBinContent(1);
        const double sigma_sum = hRunInfo->GetBinContent(2);
        nJobs = hRunInfo->GetBinContent(3);
        const double ecm_sum = hRunInfo->GetBinContent(4);
        if (nJobs > 0.0) {
            sigmaGen_mb = sigma_sum / nJobs;
            eCM_GeV = ecm_sum / nJobs;
        }
        if (nAccepted > 0.0 && sigmaGen_mb > 0.0) {
            // 1 mb = 1e3 ub
            L_ub_inv = nAccepted / (sigmaGen_mb * 1.0e3);
            has_lumi = true;
        }
    }

    // Connect tree branches.
    Int_t pid1 = 0, pid2 = 0, ievt = -1;
    Float_t pt1 = 0.0f, pt2 = 0.0f, y1 = 0.0f, y2 = 0.0f;
    Float_t phi1 = 0.0f, phi2 = 0.0f, xT = 0.0f;
    Bool_t is_OS = kFALSE;
    Bool_t bhadr_decay1 = kFALSE, bhadr_decay2 = kFALSE;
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
    }

    const int nDphiBins = 32;
    const double dphiMin = -0.5 * TMath::Pi();
    const double dphiMax = 1.5 * TMath::Pi();

    const int nXTBins = 20;
    const double xTMin = 0.0;
    const double xTMax = 1.0;

    // Book raw count histograms.
    TH1D* h_dphi_OS_prompt = new TH1D("h_dphi_OS_prompt", "Prompt OS #Delta#phi;#Delta#phi [rad];Pairs", nDphiBins, dphiMin, dphiMax);
    TH1D* h_dphi_OS_prompt_corr = new TH1D("h_dphi_OS_prompt_corr", "Same-scattering Prompt OS #Delta#phi (cat>0);#Delta#phi [rad];Pairs", nDphiBins, dphiMin, dphiMax);
    TH1D* h_dphi_OS_prompt_samehard = new TH1D("h_dphi_OS_prompt_samehard", "Same-hard-scattering Prompt OS #Delta#phi;#Delta#phi [rad];Pairs", nDphiBins, dphiMin, dphiMax);
    TH1D* h_dphi_SS_prompt = new TH1D("h_dphi_SS_prompt", "Prompt SS #Delta#phi;#Delta#phi [rad];Pairs", nDphiBins, dphiMin, dphiMax);
    TH1D* h_dphi_OS_incl = new TH1D("h_dphi_OS_incl", "Inclusive OS #Delta#phi;#Delta#phi [rad];Pairs", nDphiBins, dphiMin, dphiMax);
    TH1D* h_dphi_OS_nonprompt = new TH1D("h_dphi_OS_nonprompt", "Non-prompt OS #Delta#phi;#Delta#phi [rad];Pairs", nDphiBins, dphiMin, dphiMax);
    TH1D* h_dphi_OS_prompt_cat0 = new TH1D("h_dphi_OS_prompt_cat0", "Prompt OS Uncorrelated #Delta#phi;#Delta#phi [rad];Pairs", nDphiBins, dphiMin, dphiMax);
    TH1D* h_dphi_OS_prompt_cat1 = new TH1D("h_dphi_OS_prompt_cat1", "Prompt OS FCR #Delta#phi;#Delta#phi [rad];Pairs", nDphiBins, dphiMin, dphiMax);
    TH1D* h_dphi_OS_prompt_cat2 = new TH1D("h_dphi_OS_prompt_cat2", "Prompt OS FEX #Delta#phi;#Delta#phi [rad];Pairs", nDphiBins, dphiMin, dphiMax);
    TH1D* h_dphi_OS_prompt_cat3 = new TH1D("h_dphi_OS_prompt_cat3", "Prompt OS GSP #Delta#phi;#Delta#phi [rad];Pairs", nDphiBins, dphiMin, dphiMax);
    TH1D* h_dphi_OS_prompt_samehard_MPI = new TH1D("h_dphi_OS_prompt_samehard_MPI", "Same-scattering (secondary MPI) Prompt OS #Delta#phi;#Delta#phi [rad];Pairs", nDphiBins, dphiMin, dphiMax);
    TH1D* h_dphi_OS_prompt_diffMPI = new TH1D("h_dphi_OS_prompt_diffMPI", "Different-MPI-scattering Prompt OS #Delta#phi;#Delta#phi [rad];Pairs", nDphiBins, dphiMin, dphiMax);
    TH1D* h_dphi_OS_prompt_samesys_diffpair = new TH1D("h_dphi_OS_prompt_samesys_diffpair", "Same scattering, different c#bar{c} pairs Prompt OS #Delta#phi;#Delta#phi [rad];Pairs", nDphiBins, dphiMin, dphiMax);
    TH1D* h_dphi_OS_prompt_other = new TH1D("h_dphi_OS_prompt_other", "Other (beam remnant/unresolved) Prompt OS #Delta#phi;#Delta#phi [rad];Pairs", nDphiBins, dphiMin, dphiMax);

    TH1D* h_xT_OS_prompt = new TH1D("h_xT_OS_prompt", "Prompt OS x_{T};x_{T} = p_{T,2}/p_{T,1};Pairs", nXTBins, xTMin, xTMax);
    TH1D* h_xT_OS_prompt_corr = new TH1D("h_xT_OS_prompt_corr", "Same-scattering Prompt OS x_{T} (cat>0);x_{T} = p_{T,2}/p_{T,1};Pairs", nXTBins, xTMin, xTMax);
    TH1D* h_xT_OS_prompt_samehard = new TH1D("h_xT_OS_prompt_samehard", "Same-hard-scattering Prompt OS x_{T};x_{T} = p_{T,2}/p_{T,1};Pairs", nXTBins, xTMin, xTMax);
    TH1D* h_xT_SS_prompt = new TH1D("h_xT_SS_prompt", "Prompt SS x_{T};x_{T} = p_{T,2}/p_{T,1};Pairs", nXTBins, xTMin, xTMax);
    TH1D* h_xT_OS_incl = new TH1D("h_xT_OS_incl", "Inclusive OS x_{T};x_{T} = p_{T,2}/p_{T,1};Pairs", nXTBins, xTMin, xTMax);
    TH1D* h_xT_OS_nonprompt = new TH1D("h_xT_OS_nonprompt", "Non-prompt OS x_{T};x_{T} = p_{T,2}/p_{T,1};Pairs", nXTBins, xTMin, xTMax);
    TH1D* h_xT_OS_prompt_cat0 = new TH1D("h_xT_OS_prompt_cat0", "Prompt OS Uncorrelated x_{T};x_{T} = p_{T,2}/p_{T,1};Pairs", nXTBins, xTMin, xTMax);
    TH1D* h_xT_OS_prompt_cat1 = new TH1D("h_xT_OS_prompt_cat1", "Prompt OS FCR x_{T};x_{T} = p_{T,2}/p_{T,1};Pairs", nXTBins, xTMin, xTMax);
    TH1D* h_xT_OS_prompt_cat2 = new TH1D("h_xT_OS_prompt_cat2", "Prompt OS FEX x_{T};x_{T} = p_{T,2}/p_{T,1};Pairs", nXTBins, xTMin, xTMax);
    TH1D* h_xT_OS_prompt_cat3 = new TH1D("h_xT_OS_prompt_cat3", "Prompt OS GSP x_{T};x_{T} = p_{T,2}/p_{T,1};Pairs", nXTBins, xTMin, xTMax);
    TH1D* h_xT_OS_prompt_samehard_MPI = new TH1D("h_xT_OS_prompt_samehard_MPI", "Same-scattering (secondary MPI) Prompt OS x_{T};x_{T} = p_{T,2}/p_{T,1};Pairs", nXTBins, xTMin, xTMax);
    TH1D* h_xT_OS_prompt_diffMPI = new TH1D("h_xT_OS_prompt_diffMPI", "Different-MPI-scattering Prompt OS x_{T};x_{T} = p_{T,2}/p_{T,1};Pairs", nXTBins, xTMin, xTMax);
    TH1D* h_xT_OS_prompt_samesys_diffpair = new TH1D("h_xT_OS_prompt_samesys_diffpair", "Same scattering, different c#bar{c} pairs Prompt OS x_{T};x_{T} = p_{T,2}/p_{T,1};Pairs", nXTBins, xTMin, xTMax);
    TH1D* h_xT_OS_prompt_other = new TH1D("h_xT_OS_prompt_other", "Other (beam remnant/unresolved) Prompt OS x_{T};x_{T} = p_{T,2}/p_{T,1};Pairs", nXTBins, xTMin, xTMax);

    TH2D* h2_dphi_xT_OS_prompt = new TH2D(
        "h2_dphi_xT_OS_prompt",
        "Prompt OS #Delta#phi vs x_{T};#Delta#phi [rad];x_{T} = p_{T,2}/p_{T,1}",
        nDphiBins, dphiMin, dphiMax,
        nXTBins, xTMin, xTMax
    );

    std::vector<TH1*> all_raw = {
        h_dphi_OS_prompt, h_dphi_OS_prompt_corr, h_dphi_OS_prompt_samehard, h_dphi_SS_prompt, h_dphi_OS_incl, h_dphi_OS_nonprompt,
        h_dphi_OS_prompt_cat0, h_dphi_OS_prompt_cat1, h_dphi_OS_prompt_cat2, h_dphi_OS_prompt_cat3,
        h_xT_OS_prompt, h_xT_OS_prompt_corr, h_xT_OS_prompt_samehard, h_xT_SS_prompt, h_xT_OS_incl, h_xT_OS_nonprompt,
        h_xT_OS_prompt_cat0, h_xT_OS_prompt_cat1, h_xT_OS_prompt_cat2, h_xT_OS_prompt_cat3,
        h_dphi_OS_prompt_samehard_MPI, h_dphi_OS_prompt_diffMPI, h_dphi_OS_prompt_samesys_diffpair, h_dphi_OS_prompt_other,
        h_xT_OS_prompt_samehard_MPI, h_xT_OS_prompt_diffMPI, h_xT_OS_prompt_samesys_diffpair, h_xT_OS_prompt_other,
        h2_dphi_xT_OS_prompt
    };
    for (TH1* h : all_raw) {
        h->SetDirectory(nullptr);
        h->Sumw2();
    }

    TRandom3 rng(12345);
    Int_t prev_ievt = -999999;
    std::vector<CachedD0Decay> evt_d0_cache;

    Long64_t nEntries = ddbar->GetEntries();
    Long64_t nPassCuts = 0;
    for (Long64_t i = 0; i < nEntries; ++i) {
        ddbar->GetEntry(i);
        if (trk_eta_max > 0.0f && ievt != prev_ievt) {
            evt_d0_cache.clear();
            prev_ievt = ievt;
        }

        if (pt1 < pt1_min || pt2 < pt2_min || pt1 >= pt_max || pt2 >= pt_max) continue;
        if (std::fabs(y1) >= y_max || std::fabs(y2) >= y_max) continue;
        if (trk_eta_max > 0.0f) {
            const bool ok1 = evalOrLookupD0(evt_d0_cache, pid1, pt1, y1, phi1, trk_eta_max, rng);
            const bool ok2 = evalOrLookupD0(evt_d0_cache, pid2, pt2, y2, phi2, trk_eta_max, rng);
            if (!ok1 || !ok2) continue;
        }
        ++nPassCuts;

        const bool is_prompt = (!bhadr_decay1 && !bhadr_decay2);
        const bool is_same_hard = has_same_hard_branch ? (same_hard_scattering != 0) : (category > 0);

        Float_t dphi = phi1 - phi2;
        transition_phi(dphi);
        const Double_t xT_fill = (xT >= 1.0f) ? std::nextafter(1.0, 0.0) : static_cast<Double_t>(xT);

        if (is_OS) {
            h_dphi_OS_incl->Fill(dphi);
            h_xT_OS_incl->Fill(xT_fill);

            if (is_prompt) {
                h_dphi_OS_prompt->Fill(dphi);
                h_xT_OS_prompt->Fill(xT_fill);
                h2_dphi_xT_OS_prompt->Fill(dphi, xT_fill);
                if (is_same_hard) {
                    h_dphi_OS_prompt_samehard->Fill(dphi);
                    h_xT_OS_prompt_samehard->Fill(xT_fill);
                }
                if (is_same_hard && category > 0) {
                    h_dphi_OS_prompt_corr->Fill(dphi);
                    h_xT_OS_prompt_corr->Fill(xT_fill);
                    if (has_sys_branches && parton_sys1 > 0) {
                        h_dphi_OS_prompt_samehard_MPI->Fill(dphi);
                        h_xT_OS_prompt_samehard_MPI->Fill(xT_fill);
                    }
                } else if (has_sys_branches && parton_sys1 >= 0 && parton_sys2 >= 0
                           && parton_sys1 != parton_sys2) {
                    h_dphi_OS_prompt_diffMPI->Fill(dphi);
                    h_xT_OS_prompt_diffMPI->Fill(xT_fill);
                } else if (has_same_hard_branch && same_hard_scattering && category == 0) {
                    h_dphi_OS_prompt_samesys_diffpair->Fill(dphi);
                    h_xT_OS_prompt_samesys_diffpair->Fill(xT_fill);
                } else {
                    h_dphi_OS_prompt_other->Fill(dphi);
                    h_xT_OS_prompt_other->Fill(xT_fill);
                }

                if (category == 0 || !is_same_hard) {
                    h_dphi_OS_prompt_cat0->Fill(dphi);
                    h_xT_OS_prompt_cat0->Fill(xT_fill);
                } else if (is_same_hard && category == 1) {
                    h_dphi_OS_prompt_cat1->Fill(dphi);
                    h_xT_OS_prompt_cat1->Fill(xT_fill);
                } else if (is_same_hard && category == 2) {
                    h_dphi_OS_prompt_cat2->Fill(dphi);
                    h_xT_OS_prompt_cat2->Fill(xT_fill);
                } else if (is_same_hard && category == 3) {
                    h_dphi_OS_prompt_cat3->Fill(dphi);
                    h_xT_OS_prompt_cat3->Fill(xT_fill);
                }
            } else {
                h_dphi_OS_nonprompt->Fill(dphi);
                h_xT_OS_nonprompt->Fill(xT_fill);
            }
        } else {
            if (is_prompt) {
                h_dphi_SS_prompt->Fill(dphi);
                h_xT_SS_prompt->Fill(xT_fill);
            }
        }
    }

    // OS - SS background-subtracted prompt distributions.
    TH1D* h_dphi_OS_sub_SS_prompt = static_cast<TH1D*>(h_dphi_OS_prompt->Clone("h_dphi_OS_sub_SS_prompt"));
    h_dphi_OS_sub_SS_prompt->SetDirectory(nullptr);
    h_dphi_OS_sub_SS_prompt->SetTitle("Prompt (OS - SS) #Delta#phi;#Delta#phi [rad];Pairs");
    h_dphi_OS_sub_SS_prompt->Add(h_dphi_SS_prompt, -1.0);

    TH1D* h_xT_OS_sub_SS_prompt = static_cast<TH1D*>(h_xT_OS_prompt->Clone("h_xT_OS_sub_SS_prompt"));
    h_xT_OS_sub_SS_prompt->SetDirectory(nullptr);
    h_xT_OS_sub_SS_prompt->SetTitle("Prompt (OS - SS) x_{T};x_{T} = p_{T,2}/p_{T,1};Pairs");
    h_xT_OS_sub_SS_prompt->Add(h_xT_SS_prompt, -1.0);

    // Self-normalized probability density histograms: (1/N) dN/dX.
    std::vector<TH1D*> derived_hists = {
        h_dphi_OS_sub_SS_prompt,
        h_xT_OS_sub_SS_prompt,
        makeNormalized(h_dphi_OS_prompt, "h_dphi_OS_prompt_norm", "(1/N) dN/d#Delta#phi [rad^{-1}]"),
        makeNormalized(h_dphi_OS_prompt_corr, "h_dphi_OS_prompt_corr_norm", "(1/N) dN/d#Delta#phi [rad^{-1}]"),
        makeNormalized(h_dphi_OS_prompt_samehard, "h_dphi_OS_prompt_samehard_norm", "(1/N) dN/d#Delta#phi [rad^{-1}]"),
        makeNormalized(h_dphi_SS_prompt, "h_dphi_SS_prompt_norm", "(1/N) dN/d#Delta#phi [rad^{-1}]"),
        makeNormalized(h_dphi_OS_sub_SS_prompt, "h_dphi_OS_sub_SS_prompt_norm", "(1/N) dN/d#Delta#phi [rad^{-1}]"),
        makeNormalized(h_dphi_OS_incl, "h_dphi_OS_incl_norm", "(1/N) dN/d#Delta#phi [rad^{-1}]"),
        makeNormalized(h_dphi_OS_nonprompt, "h_dphi_OS_nonprompt_norm", "(1/N) dN/d#Delta#phi [rad^{-1}]"),
        makeNormalized(h_dphi_OS_prompt_cat0, "h_dphi_OS_prompt_cat0_norm", "(1/N) dN/d#Delta#phi [rad^{-1}]"),
        makeNormalized(h_dphi_OS_prompt_cat1, "h_dphi_OS_prompt_cat1_norm", "(1/N) dN/d#Delta#phi [rad^{-1}]"),
        makeNormalized(h_dphi_OS_prompt_cat2, "h_dphi_OS_prompt_cat2_norm", "(1/N) dN/d#Delta#phi [rad^{-1}]"),
        makeNormalized(h_dphi_OS_prompt_cat3, "h_dphi_OS_prompt_cat3_norm", "(1/N) dN/d#Delta#phi [rad^{-1}]"),
        makeNormalized(h_xT_OS_prompt, "h_xT_OS_prompt_norm", "(1/N) dN/dx_{T}"),
        makeNormalized(h_xT_OS_prompt_corr, "h_xT_OS_prompt_corr_norm", "(1/N) dN/dx_{T}"),
        makeNormalized(h_xT_OS_prompt_samehard, "h_xT_OS_prompt_samehard_norm", "(1/N) dN/dx_{T}"),
        makeNormalized(h_xT_SS_prompt, "h_xT_SS_prompt_norm", "(1/N) dN/dx_{T}"),
        makeNormalized(h_xT_OS_sub_SS_prompt, "h_xT_OS_sub_SS_prompt_norm", "(1/N) dN/dx_{T}"),
        makeNormalized(h_xT_OS_incl, "h_xT_OS_incl_norm", "(1/N) dN/dx_{T}"),
        makeNormalized(h_xT_OS_nonprompt, "h_xT_OS_nonprompt_norm", "(1/N) dN/dx_{T}"),
        makeNormalized(h_xT_OS_prompt_cat0, "h_xT_OS_prompt_cat0_norm", "(1/N) dN/dx_{T}"),
        makeNormalized(h_xT_OS_prompt_cat1, "h_xT_OS_prompt_cat1_norm", "(1/N) dN/dx_{T}"),
        makeNormalized(h_xT_OS_prompt_cat2, "h_xT_OS_prompt_cat2_norm", "(1/N) dN/dx_{T}"),
        makeNormalized(h_xT_OS_prompt_cat3, "h_xT_OS_prompt_cat3_norm", "(1/N) dN/dx_{T}")
    };

    // Differential cross section histograms [ub / rad or ub] when luminosity is available.
    TH1D* h_dphi_OS_prompt_xsec = nullptr;
    TH1D* h_dphi_SS_prompt_xsec = nullptr;
    TH1D* h_dphi_OS_sub_SS_prompt_xsec = nullptr;
    TH1D* h_dphi_OS_prompt_cat0_xsec = nullptr;
    TH1D* h_dphi_OS_prompt_cat1_xsec = nullptr;
    TH1D* h_dphi_OS_prompt_cat2_xsec = nullptr;
    TH1D* h_dphi_OS_prompt_cat3_xsec = nullptr;

    TH1D* h_xT_OS_prompt_xsec = nullptr;
    TH1D* h_xT_SS_prompt_xsec = nullptr;
    TH1D* h_xT_OS_sub_SS_prompt_xsec = nullptr;
    TH1D* h_xT_OS_prompt_cat0_xsec = nullptr;
    TH1D* h_xT_OS_prompt_cat1_xsec = nullptr;
    TH1D* h_xT_OS_prompt_cat2_xsec = nullptr;
    TH1D* h_xT_OS_prompt_cat3_xsec = nullptr;

    if (has_lumi) {
        h_dphi_OS_prompt_xsec = makeCrossSection(h_dphi_OS_prompt, "h_dphi_OS_prompt_xsec", "d#sigma/d#Delta#phi [#mub/rad]", L_ub_inv);
        h_dphi_SS_prompt_xsec = makeCrossSection(h_dphi_SS_prompt, "h_dphi_SS_prompt_xsec", "d#sigma/d#Delta#phi [#mub/rad]", L_ub_inv);
        h_dphi_OS_sub_SS_prompt_xsec = makeCrossSection(h_dphi_OS_sub_SS_prompt, "h_dphi_OS_sub_SS_prompt_xsec", "d#sigma/d#Delta#phi [#mub/rad]", L_ub_inv);
        h_dphi_OS_prompt_cat0_xsec = makeCrossSection(h_dphi_OS_prompt_cat0, "h_dphi_OS_prompt_cat0_xsec", "d#sigma/d#Delta#phi [#mub/rad]", L_ub_inv);
        h_dphi_OS_prompt_cat1_xsec = makeCrossSection(h_dphi_OS_prompt_cat1, "h_dphi_OS_prompt_cat1_xsec", "d#sigma/d#Delta#phi [#mub/rad]", L_ub_inv);
        h_dphi_OS_prompt_cat2_xsec = makeCrossSection(h_dphi_OS_prompt_cat2, "h_dphi_OS_prompt_cat2_xsec", "d#sigma/d#Delta#phi [#mub/rad]", L_ub_inv);
        h_dphi_OS_prompt_cat3_xsec = makeCrossSection(h_dphi_OS_prompt_cat3, "h_dphi_OS_prompt_cat3_xsec", "d#sigma/d#Delta#phi [#mub/rad]", L_ub_inv);

        h_xT_OS_prompt_xsec = makeCrossSection(h_xT_OS_prompt, "h_xT_OS_prompt_xsec", "d#sigma/dx_{T} [#mub]", L_ub_inv);
        h_xT_SS_prompt_xsec = makeCrossSection(h_xT_SS_prompt, "h_xT_SS_prompt_xsec", "d#sigma/dx_{T} [#mub]", L_ub_inv);
        h_xT_OS_sub_SS_prompt_xsec = makeCrossSection(h_xT_OS_sub_SS_prompt, "h_xT_OS_sub_SS_prompt_xsec", "d#sigma/dx_{T} [#mub]", L_ub_inv);
        h_xT_OS_prompt_cat0_xsec = makeCrossSection(h_xT_OS_prompt_cat0, "h_xT_OS_prompt_cat0_xsec", "d#sigma/dx_{T} [#mub]", L_ub_inv);
        h_xT_OS_prompt_cat1_xsec = makeCrossSection(h_xT_OS_prompt_cat1, "h_xT_OS_prompt_cat1_xsec", "d#sigma/dx_{T} [#mub]", L_ub_inv);
        h_xT_OS_prompt_cat2_xsec = makeCrossSection(h_xT_OS_prompt_cat2, "h_xT_OS_prompt_cat2_xsec", "d#sigma/dx_{T} [#mub]", L_ub_inv);
        h_xT_OS_prompt_cat3_xsec = makeCrossSection(h_xT_OS_prompt_cat3, "h_xT_OS_prompt_cat3_xsec", "d#sigma/dx_{T} [#mub]", L_ub_inv);

        derived_hists.insert(derived_hists.end(), {
            h_dphi_OS_prompt_xsec, h_dphi_SS_prompt_xsec, h_dphi_OS_sub_SS_prompt_xsec,
            makeCrossSection(h_dphi_OS_prompt_corr, "h_dphi_OS_prompt_corr_xsec", "d#sigma/d#Delta#phi [#mub/rad]", L_ub_inv),
            makeCrossSection(h_dphi_OS_prompt_samehard, "h_dphi_OS_prompt_samehard_xsec", "d#sigma/d#Delta#phi [#mub/rad]", L_ub_inv),
            h_dphi_OS_prompt_cat0_xsec, h_dphi_OS_prompt_cat1_xsec, h_dphi_OS_prompt_cat2_xsec, h_dphi_OS_prompt_cat3_xsec,
            h_xT_OS_prompt_xsec, h_xT_SS_prompt_xsec, h_xT_OS_sub_SS_prompt_xsec,
            makeCrossSection(h_xT_OS_prompt_corr, "h_xT_OS_prompt_corr_xsec", "d#sigma/dx_{T} [#mub]", L_ub_inv),
            makeCrossSection(h_xT_OS_prompt_samehard, "h_xT_OS_prompt_samehard_xsec", "d#sigma/dx_{T} [#mub]", L_ub_inv),
            h_xT_OS_prompt_cat0_xsec, h_xT_OS_prompt_cat1_xsec, h_xT_OS_prompt_cat2_xsec, h_xT_OS_prompt_cat3_xsec
        });
    }

    if (nAccepted > 0.0) {
        derived_hists.insert(derived_hists.end(), {
            makePerEvent(h_dphi_OS_prompt, "h_dphi_OS_prompt_perevt", "(1/N_{evt}) dN/d#Delta#phi [rad^{-1}]", nAccepted),
            makePerEvent(h_dphi_OS_prompt_corr, "h_dphi_OS_prompt_corr_perevt", "(1/N_{evt}) dN/d#Delta#phi [rad^{-1}]", nAccepted),
            makePerEvent(h_dphi_OS_prompt_samehard, "h_dphi_OS_prompt_samehard_perevt", "(1/N_{evt}) dN/d#Delta#phi [rad^{-1}]", nAccepted),
            makePerEvent(h_dphi_SS_prompt, "h_dphi_SS_prompt_perevt", "(1/N_{evt}) dN/d#Delta#phi [rad^{-1}]", nAccepted),
            makePerEvent(h_dphi_OS_sub_SS_prompt, "h_dphi_OS_sub_SS_prompt_perevt", "(1/N_{evt}) dN/d#Delta#phi [rad^{-1}]", nAccepted),
            makePerEvent(h_dphi_OS_prompt_cat0, "h_dphi_OS_prompt_cat0_perevt", "(1/N_{evt}) dN/d#Delta#phi [rad^{-1}]", nAccepted),
            makePerEvent(h_dphi_OS_prompt_cat1, "h_dphi_OS_prompt_cat1_perevt", "(1/N_{evt}) dN/d#Delta#phi [rad^{-1}]", nAccepted),
            makePerEvent(h_dphi_OS_prompt_cat2, "h_dphi_OS_prompt_cat2_perevt", "(1/N_{evt}) dN/d#Delta#phi [rad^{-1}]", nAccepted),
            makePerEvent(h_dphi_OS_prompt_cat3, "h_dphi_OS_prompt_cat3_perevt", "(1/N_{evt}) dN/d#Delta#phi [rad^{-1}]", nAccepted),
            makePerEvent(h_xT_OS_prompt, "h_xT_OS_prompt_perevt", "(1/N_{evt}) dN/dx_{T}", nAccepted),
            makePerEvent(h_xT_OS_prompt_corr, "h_xT_OS_prompt_corr_perevt", "(1/N_{evt}) dN/dx_{T}", nAccepted),
            makePerEvent(h_xT_OS_prompt_samehard, "h_xT_OS_prompt_samehard_perevt", "(1/N_{evt}) dN/dx_{T}", nAccepted),
            makePerEvent(h_xT_SS_prompt, "h_xT_SS_prompt_perevt", "(1/N_{evt}) dN/dx_{T}", nAccepted),
            makePerEvent(h_xT_OS_sub_SS_prompt, "h_xT_OS_sub_SS_prompt_perevt", "(1/N_{evt}) dN/dx_{T}", nAccepted),
            makePerEvent(h_xT_OS_prompt_cat0, "h_xT_OS_prompt_cat0_perevt", "(1/N_{evt}) dN/dx_{T}", nAccepted),
            makePerEvent(h_xT_OS_prompt_cat1, "h_xT_OS_prompt_cat1_perevt", "(1/N_{evt}) dN/dx_{T}", nAccepted),
            makePerEvent(h_xT_OS_prompt_cat2, "h_xT_OS_prompt_cat2_perevt", "(1/N_{evt}) dN/dx_{T}", nAccepted),
            makePerEvent(h_xT_OS_prompt_cat3, "h_xT_OS_prompt_cat3_perevt", "(1/N_{evt}) dN/dx_{T}", nAccepted),
            makePerEvent(h_dphi_OS_prompt_samehard_MPI, "h_dphi_OS_prompt_samehard_MPI_perevt", "(1/N_{evt}) dN/d#Delta#phi [rad^{-1}]", nAccepted),
            makePerEvent(h_dphi_OS_prompt_diffMPI, "h_dphi_OS_prompt_diffMPI_perevt", "(1/N_{evt}) dN/d#Delta#phi [rad^{-1}]", nAccepted),
            makePerEvent(h_dphi_OS_prompt_samesys_diffpair, "h_dphi_OS_prompt_samesys_diffpair_perevt", "(1/N_{evt}) dN/d#Delta#phi [rad^{-1}]", nAccepted),
            makePerEvent(h_dphi_OS_prompt_other, "h_dphi_OS_prompt_other_perevt", "(1/N_{evt}) dN/d#Delta#phi [rad^{-1}]", nAccepted),
            makePerEvent(h_xT_OS_prompt_samehard_MPI, "h_xT_OS_prompt_samehard_MPI_perevt", "(1/N_{evt}) dN/dx_{T}", nAccepted),
            makePerEvent(h_xT_OS_prompt_diffMPI, "h_xT_OS_prompt_diffMPI_perevt", "(1/N_{evt}) dN/dx_{T}", nAccepted),
            makePerEvent(h_xT_OS_prompt_samesys_diffpair, "h_xT_OS_prompt_samesys_diffpair_perevt", "(1/N_{evt}) dN/dx_{T}", nAccepted),
            makePerEvent(h_xT_OS_prompt_other, "h_xT_OS_prompt_other_perevt", "(1/N_{evt}) dN/dx_{T}", nAccepted)
        });
    }

    // Print summary report.
    const double n_os_prompt = h_dphi_OS_prompt->GetEntries();
    const double n_ss_prompt = h_dphi_SS_prompt->GetEntries();
    const double n_os_nonprompt = h_dphi_OS_nonprompt->GetEntries();
    const double n_cat0 = h_dphi_OS_prompt_cat0->GetEntries();
    const double n_cat1 = h_dphi_OS_prompt_cat1->GetEntries();
    const double n_cat2 = h_dphi_OS_prompt_cat2->GetEntries();
    const double n_cat3 = h_dphi_OS_prompt_cat3->GetEntries();
    auto pct = [n_os_prompt](double c) {
        return (n_os_prompt > 0.0) ? (100.0 * c / n_os_prompt) : 0.0;
    };

    std::cout << "\n==================== D0-D0bar Analysis Summary ====================" << std::endl;
    std::cout << "Input file       : " << infile << std::endl;
    if (has_lumi) {
        std::cout << "Run metadata     : eCM = " << eCM_GeV << " GeV, nAccepted = " << nAccepted
                  << ", sigmaGen = " << sigmaGen_mb << " mb, L_int = " << L_ub_inv << " ub^-1"
                  << " (nJobs = " << nJobs << ")" << std::endl;
    } else {
        std::cout << "Run metadata     : hRunInfo not present (cross-section normalization skipped)" << std::endl;
    }
    std::cout << "Kinematic cuts   : pt1 >= " << pt1_min << ", pt2 >= " << pt2_min
              << ", pt < " << pt_max << " GeV/c, |y1,y2| < " << y_max
              << (trk_eta_max > 0.0f ? Form(", D0->Kpi |eta_trk| < %.1f", trk_eta_max) : "")
              << std::endl;
    std::cout << "Total tree pairs : " << nEntries << "  | Passing cuts: " << nPassCuts << std::endl;
    std::cout << "OS prompt pairs  : " << n_os_prompt
              << "  | SS prompt pairs: " << n_ss_prompt
              << "  | OS non-prompt pairs: " << n_os_nonprompt << std::endl;
    std::cout << std::fixed << std::setprecision(2);
    std::cout << "Prompt OS categories:" << std::endl;
    std::cout << "  Uncorrelated (0): " << static_cast<Long64_t>(n_cat0) << " (" << pct(n_cat0) << "%)"
              << "  <dphi>=" << h_dphi_OS_prompt_cat0->GetMean()
              << "  <xT>=" << h_xT_OS_prompt_cat0->GetMean() << std::endl;
    std::cout << "  FCR          (1): " << static_cast<Long64_t>(n_cat1) << " (" << pct(n_cat1) << "%)"
              << "  <dphi>=" << h_dphi_OS_prompt_cat1->GetMean()
              << "  <xT>=" << h_xT_OS_prompt_cat1->GetMean() << std::endl;
    std::cout << "  FEX          (2): " << static_cast<Long64_t>(n_cat2) << " (" << pct(n_cat2) << "%)"
              << "  <dphi>=" << h_dphi_OS_prompt_cat2->GetMean()
              << "  <xT>=" << h_xT_OS_prompt_cat2->GetMean() << std::endl;
    std::cout << "  GSP          (3): " << static_cast<Long64_t>(n_cat3) << " (" << pct(n_cat3) << "%)"
              << "  <dphi>=" << h_dphi_OS_prompt_cat3->GetMean()
              << "  <xT>=" << h_xT_OS_prompt_cat3->GetMean() << std::endl;
    std::cout << "Prompt OS total  : <dphi> = " << h_dphi_OS_prompt->GetMean()
              << " rad, <xT> = " << h_xT_OS_prompt->GetMean() << std::endl;
    const double n_same = h_dphi_OS_prompt_corr->GetEntries();
    const double n_same_mpi = h_dphi_OS_prompt_samehard_MPI->GetEntries();
    const double n_diff = h_dphi_OS_prompt_diffMPI->GetEntries();
    const double n_ssys = h_dphi_OS_prompt_samesys_diffpair->GetEntries();
    const double n_other = h_dphi_OS_prompt_other->GetEntries();
    std::cout << "Prompt OS by scattering origin" << (has_sys_branches ? ":" : " (parton_sys branches missing; B/C not separable):") << std::endl;
    std::cout << "  A same hard scattering : " << static_cast<Long64_t>(n_same) << " (" << pct(n_same) << "%)"
              << "  of which secondary MPI: " << static_cast<Long64_t>(n_same_mpi) << " (" << pct(n_same_mpi) << "%)"
              << "  <dphi>=" << h_dphi_OS_prompt_corr->GetMean() << std::endl;
    std::cout << "  B different MPI scat.  : " << static_cast<Long64_t>(n_diff) << " (" << pct(n_diff) << "%)"
              << "  <dphi>=" << h_dphi_OS_prompt_diffMPI->GetMean() << std::endl;
    std::cout << "  C1 same scat, diff pair: " << static_cast<Long64_t>(n_ssys) << " (" << pct(n_ssys) << "%)" << std::endl;
    std::cout << "  C2 beam rem./unresolved: " << static_cast<Long64_t>(n_other) << " (" << pct(n_other) << "%)" << std::endl;
    std::cout << "===================================================================\n" << std::endl;

    // Ensure output parent directory exists and write ROOT histograms.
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
    if (hRunInfo) {
        TH1D* hRunCopy = static_cast<TH1D*>(hRunInfo->Clone("hRunInfo"));
        hRunCopy->Write();
        delete hRunCopy;
    }
    for (TH1* h : all_raw) h->Write();
    for (TH1D* h : derived_hists) h->Write();
    f_out->Close();
    delete f_out;

    // Save summary plots if requested.
    if (save_plots) {
        gSystem->mkdir(plot_dir, kTRUE);

        std::string header = Form(
            "PYTHIA8 pp #sqrt{s} = %.2f TeV, p_{T1}>%.1f, p_{T2}>%.1f GeV/c, |y|<%.1f%s",
            (eCM_GeV > 0.0 ? eCM_GeV / 1000.0 : 5.36), pt1_min, pt2_min, y_max,
            (trk_eta_max > 0.0f ? Form(", |#eta_{trk}|<%.1f", trk_eta_max) : "")
        );

        TH1D* p_dphi_tot = has_lumi ? h_dphi_OS_prompt_xsec : h_dphi_OS_prompt;
        TH1D* p_dphi_cat1 = has_lumi ? h_dphi_OS_prompt_cat1_xsec : h_dphi_OS_prompt_cat1;
        TH1D* p_dphi_cat2 = has_lumi ? h_dphi_OS_prompt_cat2_xsec : h_dphi_OS_prompt_cat2;
        TH1D* p_dphi_cat3 = has_lumi ? h_dphi_OS_prompt_cat3_xsec : h_dphi_OS_prompt_cat3;
        TH1D* p_dphi_cat0 = has_lumi ? h_dphi_OS_prompt_cat0_xsec : h_dphi_OS_prompt_cat0;
        TH1D* p_dphi_ss = has_lumi ? h_dphi_SS_prompt_xsec : h_dphi_SS_prompt;
        const char* y_dphi = has_lumi ? "d#sigma/d#Delta#phi [#mub/rad]" : "Pairs";

        drawObservableCanvas(
            "c_ddbar_dphi", "D0-D0bar delta_phi",
            p_dphi_tot, p_dphi_cat1, p_dphi_cat2, p_dphi_cat3, p_dphi_cat0, p_dphi_ss,
            "#Delta#phi [rad]", y_dphi, header, std::string(plot_dir) + "/DDbar_dphi"
        );

        TH1D* p_xT_tot = has_lumi ? h_xT_OS_prompt_xsec : h_xT_OS_prompt;
        TH1D* p_xT_cat1 = has_lumi ? h_xT_OS_prompt_cat1_xsec : h_xT_OS_prompt_cat1;
        TH1D* p_xT_cat2 = has_lumi ? h_xT_OS_prompt_cat2_xsec : h_xT_OS_prompt_cat2;
        TH1D* p_xT_cat3 = has_lumi ? h_xT_OS_prompt_cat3_xsec : h_xT_OS_prompt_cat3;
        TH1D* p_xT_cat0 = has_lumi ? h_xT_OS_prompt_cat0_xsec : h_xT_OS_prompt_cat0;
        TH1D* p_xT_ss = has_lumi ? h_xT_SS_prompt_xsec : h_xT_SS_prompt;
        const char* y_xT = has_lumi ? "d#sigma/dx_{T} [#mub]" : "Pairs";

        drawObservableCanvas(
            "c_ddbar_xT", "D0-D0bar xT",
            p_xT_tot, p_xT_cat1, p_xT_cat2, p_xT_cat3, p_xT_cat0, p_xT_ss,
            "x_{T} = p_{T,subleading} / p_{T,leading}", y_xT, header, std::string(plot_dir) + "/DDbar_xT"
        );
    }

    for (TH1* h : all_raw) delete h;
    for (TH1D* h : derived_hists) delete h;
    f_in->Close();
    delete f_in;
}
