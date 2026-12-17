{
  const char* rf = gSystem->AccessPathName("root_file") ? "../root_file" : "root_file";
  const char* fg = gSystem->AccessPathName("macro_ARC_meeting/figure") ? "figure" : "macro_ARC_meeting/figure";
  gSystem->mkdir(fg, kTRUE);

  TFile f1(TString::Format("%s/inc_bhadron_weight_CR2_soft_nonDiffractive_ON_1B_EvtGen.root", rf));
  TFile f2(TString::Format("%s/inc_bhadron_weight_CUETP8M1_HardQCD_ON_5B_EvtGen.root", rf));
  if (f1.IsZombie() || f2.IsZombie()) return;

  TH1* hweight_cr2 = dynamic_cast<TH1*>(f1.Get("hweight"));
  TH1* hweight_cuet = dynamic_cast<TH1*>(f2.Get("hweight"));
  if (!hweight_cr2 || !hweight_cuet) return;
  hweight_cr2 = static_cast<TH1*>(hweight_cr2->Clone("hweight_cr2"));
  hweight_cuet = static_cast<TH1*>(hweight_cuet->Clone("hweight_cuet"));

  hweight_cr2->SetLineColor(2);
  hweight_cuet->SetLineColor(1);

  hweight_cr2->SetLineWidth(2);
  hweight_cuet->SetLineWidth(2);

  TCanvas* c1 = new TCanvas("c1", "", 700, 500);
  hweight_cr2->Draw("");
  hweight_cr2->SetMaximum(1);
  hweight_cr2->SetMinimum(0);
  hweight_cr2->GetXaxis()->SetRangeUser(0, 60);
  hweight_cuet->Draw("same");
  hweight_cr2->Draw("same");

  c1->SaveAs(TString::Format("%s/weight.gif", fg));
}
