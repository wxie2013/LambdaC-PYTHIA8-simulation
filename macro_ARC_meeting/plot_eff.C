{
  const char* rf = gSystem->AccessPathName("root_file") ? "../root_file" : "root_file";
  const char* fg = gSystem->AccessPathName("macro_ARC_meeting/figure") ? "figure" : "macro_ARC_meeting/figure";
  gSystem->mkdir(fg, kTRUE);

  TFile f1(TString::Format("%s/prompt_pt2_pt4_pt10_combine_fifthturn.root", rf));
  TFile f2(TString::Format("%s/nonprompt_pt2_pt4_pt10_combine.root", rf));
  if (f1.IsZombie() || f2.IsZombie()) return;

  TH1* eff_prompt = dynamic_cast<TH1*>(f1.Get("hrecoeff_combine"));
  TH1* eff_np = dynamic_cast<TH1*>(f2.Get("hrecoeff_combine"));
  if (!eff_prompt || !eff_np) return;
  eff_prompt = static_cast<TH1*>(eff_prompt->Clone("eff_prompt"));
  eff_np = static_cast<TH1*>(eff_np->Clone("eff_np"));

  eff_prompt->SetLineColor(1);
  eff_np->SetLineColor(2);

  eff_prompt->SetLineWidth(2);
  eff_np->SetLineWidth(2);

  TCanvas* c1 = new TCanvas("c1", "", 700, 500);
  eff_prompt->SetMaximum(0.5);
  eff_prompt->SetMinimum(0);
  eff_prompt->Draw("");
  eff_np->Draw("same");

  c1->SaveAs(TString::Format("%s/eff.gif", fg));
}
