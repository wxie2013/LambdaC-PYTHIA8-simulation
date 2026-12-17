{
  const char* rf = gSystem->AccessPathName("root_file") ? "../root_file" : "root_file";
  const char* fg = gSystem->AccessPathName("macro_ARC_meeting/figure") ? "figure" : "macro_ARC_meeting/figure";
  gSystem->mkdir(fg, kTRUE);

  TFile f1(TString::Format("%s/result_prompt_ratio_CR2_soft_nonDiffractive_ON_1B_EvtGen.root", rf));
  TFile f2(TString::Format("%s/result_prompt_ratio_weight_from_CUETP8M1_HardQCD_ON_5B_EvtGen.root", rf));
  if (f1.IsZombie() || f2.IsZombie()) return;

  TH1* py_cr2 = dynamic_cast<TH1*>(f1.Get("prompt_ratio_py"));
  TH1* fonll_cr2 = dynamic_cast<TH1*>(f1.Get("prompt_ratio_FONLL"));
  TH1* py_cuet = dynamic_cast<TH1*>(f2.Get("prompt_ratio_py"));
  TH1* fonll_cuet = dynamic_cast<TH1*>(f2.Get("prompt_ratio_FONLL"));
  if (!py_cr2 || !fonll_cr2 || !py_cuet || !fonll_cuet) return;
  py_cr2 = static_cast<TH1*>(py_cr2->Clone("py_cr2"));
  fonll_cr2 = static_cast<TH1*>(fonll_cr2->Clone("fonll_cr2"));
  py_cuet = static_cast<TH1*>(py_cuet->Clone("py_cuet"));
  fonll_cuet = static_cast<TH1*>(fonll_cuet->Clone("fonll_cuet"));

  py_cr2->SetLineColor(2);
  fonll_cr2->SetLineColor(2);

  py_cr2->SetLineWidth(2);
  fonll_cr2->SetLineWidth(2);
  py_cuet->SetLineWidth(2);
  fonll_cuet->SetLineWidth(2);

  TCanvas* c1 = new TCanvas("c1", "", 700, 500);
  py_cr2->SetMaximum(1);
  py_cr2->SetMinimum(0.5);
  py_cr2->Draw("");
  fonll_cr2->Draw("same");
  py_cuet->Draw("same");
  fonll_cuet->Draw("same");

  c1->SaveAs(TString::Format("%s/prompt_ratio_using weight_from_cr2_CUETP8M1.gif", fg));
}
