#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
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
#include "TStyle.h"
#include "TSystem.h"
#include "TTree.h"

namespace {

constexpr double kMD0 = 1.86484;
constexpr double kMK  = 0.493677;
constexpr double kMPi = 0.139570;
const double kPStar = std::sqrt((kMD0*kMD0 - (kMK+kMPi)*(kMK+kMPi)) *
                                (kMD0*kMD0 - (kMK-kMPi)*(kMK-kMPi))) / (2.0 * kMD0);

double calcAcc(double ptD, double absY, double ptTrkMin, int nCos = 120, int nPhi = 60) {
    const double mt = std::hypot(kMD0, ptD);
    TLorentzVector pD;
    pD.SetPxPyPzE(ptD, 0.0, mt * std::sinh(absY), mt * std::cosh(absY));
    const TVector3 bv = pD.BoostVector();

    const double eK  = std::hypot(kMK, kPStar);
    const double ePi = std::hypot(kMPi, kPStar);

    long pass = 0;
    const long tot = static_cast<long>(nCos) * nPhi;
    for (int ic = 0; ic < nCos; ++ic) {
        const double costh = -1.0 + 2.0 * (ic + 0.5) / nCos;
        const double sinth = std::sqrt(std::max(0.0, 1.0 - costh * costh));
        for (int ip = 0; ip < nPhi; ++ip) {
            const double phis = TMath::Pi() * (ip + 0.5) / nPhi;
            const double px = kPStar * sinth * std::cos(phis);
            const double py = kPStar * sinth * std::sin(phis);
            const double pz = kPStar * costh;
            TLorentzVector k(px, py, pz, eK);
            TLorentzVector pi(-px, -py, -pz, ePi);
            k.Boost(bv);
            pi.Boost(bv);
            if (std::fabs(k.Eta()) < 2.4 && std::fabs(pi.Eta()) < 2.4 &&
                k.Pt() > ptTrkMin && pi.Pt() > ptTrkMin) {
                ++pass;
            }
        }
    }
    return static_cast<double>(pass) / static_cast<double>(tot);
}

void drawVLines(double ymin, double ymax) {
    const double xs[3] = {1.0, 2.0, 2.4};
    const int cols[3]  = {kGray + 2, kGreen + 3, kRed + 1};
    const int lsty[3]  = {3, 2, 2};
    for (int i = 0; i < 3; ++i) {
        TLine* ln = new TLine(xs[i], ymin, xs[i], ymax);
        ln->SetLineColor(cols[i]);
        ln->SetLineStyle(lsty[i]);
        ln->SetLineWidth(2);
        ln->Draw();
    }
}

} // namespace

void plot_cms_y_study(
    const char* infile = "output/ddbar_SoftQCD_CP5_5360GeV.root",
    const char* outdir = "figures/cms_acceptance"
) {
    gROOT->SetBatch(kTRUE);
    gStyle->SetOptStat(0);
    gStyle->SetPalette(kBird);
    gSystem->mkdir(outdir, kTRUE);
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
    f1->SetMinimum(0.0);
    f1->SetMaximum(1.42);
    f1->GetXaxis()->SetTitleSize(0.048);
    f1->GetYaxis()->SetTitleSize(0.046);
    f1->GetXaxis()->SetLabelSize(0.042);
    f1->GetYaxis()->SetLabelSize(0.042);
    f1->GetYaxis()->SetTitleOffset(1.35);
    f1->Draw("AXIS");
    drawVLines(0.0, 1.05);

    TLegend* leg1 = new TLegend(0.16, 0.72, 0.94, 0.88);
    leg1->SetNColumns(2);
    leg1->SetBorderSize(0);
    leg1->SetFillStyle(0);
    leg1->SetTextSize(0.032);

    std::vector<TGraph*> grs_w;
    for (size_t s = 0; s < slices.size(); ++s) {
        TGraph* gSolid = new TGraph(nYBins);
        TGraph* gDash  = new TGraph(nYBins);
        std::vector<double> wy, ww;
        for (int b = 0; b < nYBins; ++b) {
            const double y = (b + 0.5) * (yMaxGrid / nYBins);
            const double a07 = calcAcc(slices[s].ptRep, y, 0.7);
            const double a00 = calcAcc(slices[s].ptRep, y, 0.0);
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
        gW->SetLineColor(slices[s].color);
        gW->SetLineWidth(3);
        grs_w.push_back(gW);

        leg1->AddEntry(gSolid, slices[s].label, "l");
    }
    TGraph* dummyDash = new TGraph();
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
    for (int ix = 1; ix <= nYBins; ++ix) {
        const double y = h2Acc->GetXaxis()->GetBinCenter(ix);
        for (int iy = 1; iy <= nPtBins2D; ++iy) {
            const double pt = h2Acc->GetYaxis()->GetBinCenter(iy);
            h2Acc->SetBinContent(ix, iy, calcAcc(pt, y, 0.7, 90, 45));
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
    const double levels[4] = {0.05, 0.20, 0.50, 0.75};
    h2Cont->SetContour(4, levels);
    h2Cont->SetLineColor(kBlack);
    h2Cont->SetLineWidth(2);
    h2Cont->SetLineStyle(2);
    h2Cont->Draw("CONT3 SAME");
    drawVLines(1.0, 12.0);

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
    f3->SetMinimum(1.0);
    f3->SetMaximum(500.0);
    f3->GetXaxis()->SetTitleSize(0.048);
    f3->GetYaxis()->SetTitleSize(0.046);
    f3->GetXaxis()->SetLabelSize(0.042);
    f3->GetYaxis()->SetLabelSize(0.042);
    f3->GetYaxis()->SetTitleOffset(1.32);
    f3->Draw("AXIS");
    drawVLines(1.0, 500.0);

    for (TGraph* gW : grs_w) gW->Draw("L SAME");

    tx.SetTextColor(kBlack);
    tx.SetTextSize(0.037);
    tx.DrawLatex(0.14, 0.92, "(c) Weight blow-up w = 1/#varepsilon_{acc} near tracker edge");
    tx.SetTextSize(0.034);
    tx.DrawLatex(0.17, 0.81, "Pair weight = w_{1} #times w_{2}  (variance #propto w_{1}^{2} w_{2}^{2})");
    tx.DrawLatex(0.17, 0.73, "Diverges for |y(D^{0})| > 2.1 at low p_{T}");

    c1->SaveAs((odir + "/CMS_D0_Kpi_acceptance_vs_y.pdf").c_str());
    c1->SaveAs((odir + "/CMS_D0_Kpi_acceptance_vs_y.png").c_str());

    // =========================================================================
    // Pair lookup & Figure 2
    // =========================================================================
    const int nYTab = 60, nPtTab = 100;
    std::vector<double> accTab(nYTab * nPtTab, 0.0);
    for (int iy = 0; iy < nYTab; ++iy) {
        const double y = (iy + 0.5) * (2.4 / nYTab);
        for (int ip = 0; ip < nPtTab; ++ip) {
            const double pt = 1.0 + (ip + 0.5) * 0.2;
            accTab[iy * nPtTab + ip] = calcAcc(pt, y, 0.7, 80, 40);
        }
    }
    auto lookupAcc = [&](double pt, double absY) -> double {
        if (absY >= 2.4) return 0.0;
        int iy = std::clamp(static_cast<int>(absY / (2.4 / nYTab)), 0, nYTab - 1);
        int ip = std::clamp(static_cast<int>((pt - 1.0) / 0.2), 0, nPtTab - 1);
        return accTab[iy * nPtTab + ip];
    };

    TFile* fin = TFile::Open(infile, "READ");
    TTree* t = dynamic_cast<TTree*>(fin->Get("ddbar"));
    Float_t pt1, pt2, y1, y2;
    Bool_t is_OS, b1, b2, same_hard;
    Int_t cat;
    t->SetBranchAddress("pt1", &pt1); t->SetBranchAddress("pt2", &pt2);
    t->SetBranchAddress("y1", &y1);   t->SetBranchAddress("y2", &y2);
    t->SetBranchAddress("is_OS", &is_OS);
    t->SetBranchAddress("bhadr_decay1", &b1); t->SetBranchAddress("bhadr_decay2", &b2);
    t->SetBranchAddress("category", &cat);
    t->SetBranchAddress("same_hard_scattering", &same_hard);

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
    fp1->SetMinimum(0.8);
    fp1->SetMaximum(4.3);
    fp1->GetXaxis()->SetTitleSize(0.046);
    fp1->GetYaxis()->SetTitleSize(0.046);
    fp1->GetXaxis()->SetLabelSize(0.042);
    fp1->GetYaxis()->SetLabelSize(0.042);
    fp1->GetYaxis()->SetTitleOffset(1.30);
    fp1->Draw("AXIS");

    TLine* lv20_a = new TLine(2.0, 0.8, 2.0, 4.3);
    lv20_a->SetLineColor(kGreen + 3); lv20_a->SetLineStyle(2); lv20_a->SetLineWidth(2); lv20_a->Draw();

    TLegend* leg2 = new TLegend(0.17, 0.52, 0.65, 0.87);
    leg2->SetBorderSize(0);
    leg2->SetFillStyle(0);
    leg2->SetTextSize(0.033);

    for (size_t g = 0; g < grps.size(); ++g) {
        TGraph* gRec = new TGraph(nCuts);
        TGraph* gTru = new TGraph(nCuts);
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
    dumTru->SetLineColor(kBlack); dumTru->SetLineStyle(2); dumTru->SetLineWidth(2);
    leg2->AddEntry(dumTru, "Dashed: generator truth D^{0}#bar{D}^{0}", "l");
    leg2->Draw();

    tx.SetTextColor(kBlack);
    tx.SetTextSize(0.037);
    tx.DrawLatex(0.14, 0.92, "(a) Truth D^{0}#bar{D}^{0} vs. reconstructable (K#pi)(K#pi) pair gain");
    tx.SetTextSize(0.033);
    tx.SetTextColor(kGreen + 3);
    tx.DrawLatex(0.46, 0.20, "Reco plateaus above y_{max} #approx 2.0");

    // --- Panel 2 ---
    c2->cd(2);
    gPad->SetLeftMargin(0.14);
    gPad->SetRightMargin(0.04);
    gPad->SetTopMargin(0.10);
    gPad->SetBottomMargin(0.13);
    gPad->SetGridy(1);

    TH1D* fp2 = new TH1D("fp2", ";Max D^{0} rapidity cut  y_{max}  (|y_{1,2}(D^{0})| < y_{max});Effective statistical power  N_{eff}(y_{max}) / N_{eff}(1.0)", 14, 1.0, 2.4);
    fp2->SetMinimum(0.5);
    fp2->SetMaximum(3.1);
    fp2->GetXaxis()->SetTitleSize(0.046);
    fp2->GetYaxis()->SetTitleSize(0.046);
    fp2->GetXaxis()->SetLabelSize(0.042);
    fp2->GetYaxis()->SetLabelSize(0.042);
    fp2->GetYaxis()->SetTitleOffset(1.30);
    fp2->Draw("AXIS");

    TLine* lv20_b = new TLine(2.0, 0.5, 2.0, 3.1);
    lv20_b->SetLineColor(kGreen + 3); lv20_b->SetLineStyle(2); lv20_b->SetLineWidth(2); lv20_b->Draw();

    TLegend* leg3 = new TLegend(0.17, 0.60, 0.55, 0.87);
    leg3->SetBorderSize(0);
    leg3->SetFillStyle(0);
    leg3->SetTextSize(0.033);

    for (size_t g = 0; g < grps.size(); ++g) {
        TGraph* gNeff = new TGraph(nCuts);
        const double baseNeff = (sumW[g][0] * sumW[g][0]) / sumW2[g][0];
        for (int k = 0; k < nCuts; ++k) {
            const double neff = (sumW[g][k] * sumW[g][k]) / sumW2[g][k];
            gNeff->SetPoint(k, yCuts[k], neff / baseNeff);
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
    tx.DrawLatex(0.41, 0.34, "N_{eff} peaks at y_{max} #approx 2.0 - 2.1,");
    tx.DrawLatex(0.41, 0.27, "then plunges at 2.3 - 2.4 due to");
    tx.DrawLatex(0.41, 0.20, "large 1/(#varepsilon_{1}#varepsilon_{2}) edge weights!");

    c2->SaveAs((odir + "/CMS_DDbar_pair_yield_neff_vs_ymax.pdf").c_str());
    c2->SaveAs((odir + "/CMS_DDbar_pair_yield_neff_vs_ymax.png").c_str());

    fin->Close();
    delete fin;
}
