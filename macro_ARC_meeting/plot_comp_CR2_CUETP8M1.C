{
  const char* rf = gSystem->AccessPathName("root_file") ? "../root_file" : "root_file";
  const char* fg = gSystem->AccessPathName("macro_ARC_meeting/figure") ? "figure" : "macro_ARC_meeting/figure";
  gSystem->mkdir(fg, kTRUE);

  TFile f1(TString::Format("%s/cross_CR2_soft_nonDiffractive_ON_1B_EvtGen.root", rf));
  TFile f2(TString::Format("%s/cross_CUETP8M1_soft_nonDiffractive_ON_1B_EvtGen.root", rf));
  if (f1.IsZombie() || f2.IsZombie()) return;

  TH1* hB_cr2 = dynamic_cast<TH1*>(f1.Get("hB"));
  TH1* hB_cuet = dynamic_cast<TH1*>(f2.Get("hB"));
  if (!hB_cr2 || !hB_cuet) return;
  hB_cr2 = static_cast<TH1*>(hB_cr2->Clone("hB_cr2"));
  hB_cuet = static_cast<TH1*>(hB_cuet->Clone("hB_cuet"));

  hB_cr2->SetLineColor(1);
  hB_cuet->SetLineColor(2);

  hB_cr2->SetLineWidth(2);
  hB_cuet->SetLineWidth(2);

  TCanvas* c1 = new TCanvas("c1", "", 700, 500);
  gPad->SetLogy(1);
  hB_cr2->Draw("");
  hB_cuet->Draw("same");

  c1->SaveAs(TString::Format("%s/cr2_CUETP8M1.gif", fg));
}
