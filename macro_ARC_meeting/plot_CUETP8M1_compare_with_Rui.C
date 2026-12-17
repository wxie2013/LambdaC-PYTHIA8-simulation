{
  const char* rf = gSystem->AccessPathName("root_file") ? "../root_file" : "root_file";
  const char* fg = gSystem->AccessPathName("macro_ARC_meeting/figure") ? "figure" : "macro_ARC_meeting/figure";
  gSystem->mkdir(fg, kTRUE);

  TFile f0(TString::Format("%s/Bhadron_y7_weight_1b1events_09082019_fit.root", rf));
  TFile f1(TString::Format("%s/FONLL_Bhadron_y7.root", rf));
  TFile f2(TString::Format("%s/cross_CUETP8M1_HardQCD_ON_5B_EvtGen.root", rf));
  TFile f3(TString::Format("%s/inc_bhadron_weight_CUETP8M1_HardQCD_ON_5B_EvtGen.root", rf));
  if (f0.IsZombie() || f1.IsZombie() || f2.IsZombie() || f3.IsZombie()) return;

  TH1* h_Bhadron_pt_y7 = dynamic_cast<TH1*>(f0.Get("h_Bhadron_pt_y7"));
  TH1* hB = dynamic_cast<TH1*>(f2.Get("hB"));
  TGraph* hB_fonll = dynamic_cast<TGraph*>(f1.Get("FONLL_Bhadrons_crosssection"));
  TH1* hweight = dynamic_cast<TH1*>(f3.Get("hweight"));
  TGraphErrors* Bhadron_ptweight = dynamic_cast<TGraphErrors*>(f0.Get("Bhadron_ptweight"));
  if (!h_Bhadron_pt_y7 || !hB || !hB_fonll || !hweight || !Bhadron_ptweight) return;

  h_Bhadron_pt_y7 = static_cast<TH1*>(h_Bhadron_pt_y7->Clone());
  hB = static_cast<TH1*>(hB->Clone());
  hB_fonll = static_cast<TGraph*>(hB_fonll->Clone());
  hweight = static_cast<TH1*>(hweight->Clone());
  hweight->SetLineColor(2);
  Bhadron_ptweight = static_cast<TGraphErrors*>(Bhadron_ptweight->Clone());

  TCanvas* c1 = new TCanvas("c1", "", 1400, 500);
  c1->Divide(2, 1);
  c1->cd(1);
  gPad->SetLogy(1);
  hB_fonll->GetXaxis()->SetRangeUser(0, 100);
  hB_fonll->Draw("acp");
  hB_fonll->SetMaximum(1e9);
  h_Bhadron_pt_y7->Draw("same");
  hB->SetLineColor(2);
  hB->Draw("same");

  c1->cd(2);
  Bhadron_ptweight->SetMaximum(1);
  Bhadron_ptweight->SetMinimum(0);
  Bhadron_ptweight->Draw("acp");
  hweight->Draw("same");

  c1->SaveAs(TString::Format("%s/compare_with_Rui.gif", fg));
}
