{
  const char* rf = gSystem->AccessPathName("root_file") ? "../root_file" : "root_file";
  const char* fg = gSystem->AccessPathName("macro_ARC_meeting/figure") ? "figure" : "macro_ARC_meeting/figure";
  gSystem->mkdir(fg, kTRUE);

  TFile f1(TString::Format("%s/cross_CUETP8M1_HardQCD_ON_5B_EvtGen.root", rf));
  TFile f2(TString::Format("%s/cross_CUETP8M1_soft_nonDiffractive_ON_1B_EvtGen.root", rf));
  if (f1.IsZombie() || f2.IsZombie()) return;

  TH1* hB_hard = dynamic_cast<TH1*>(f1.Get("hB"));
  TH1* hB_soft = dynamic_cast<TH1*>(f2.Get("hB"));
  if (!hB_hard || !hB_soft) return;
  hB_hard = static_cast<TH1*>(hB_hard->Clone("hB_hard"));
  hB_soft = static_cast<TH1*>(hB_soft->Clone("hB_soft"));

  hB_hard->SetLineColor(1);
  hB_soft->SetLineColor(2);

  hB_hard->SetLineWidth(2);
  hB_soft->SetLineWidth(2);

  TCanvas* c1 = new TCanvas("c1", "", 700, 500);
  gPad->SetLogy(1);
  hB_hard->Draw("");
  hB_soft->Draw("same");

  c1->SaveAs(TString::Format("%s/HardQCD_softQCD.gif", fg));
}
