{
  const char* rf = gSystem->AccessPathName("root_file") ? "../root_file" : "root_file";
  const char* fg = gSystem->AccessPathName("macro_ARC_meeting/figure") ? "figure" : "macro_ARC_meeting/figure";
  gSystem->mkdir(fg, kTRUE);

  TFile f1(TString::Format("%s/cross_CR2_soft_nonDiffractive_ON_1B_PY.root", rf));
  TFile f2(TString::Format("%s/cross_CR2_soft_nonDiffractive_ON_1B_EvtGen.root", rf));
  if (f1.IsZombie() || f2.IsZombie()) return;

  TH1* hB2Lc_py = dynamic_cast<TH1*>(f1.Get("hB2Lc"));
  TH1* hB2Lc_evtg = dynamic_cast<TH1*>(f2.Get("hB2Lc"));
  if (!hB2Lc_py || !hB2Lc_evtg) return;
  hB2Lc_py = static_cast<TH1*>(hB2Lc_py->Clone("hB2Lc_py"));
  hB2Lc_evtg = static_cast<TH1*>(hB2Lc_evtg->Clone("hB2Lc_evtg"));

  hB2Lc_py->SetLineColor(1);
  hB2Lc_evtg->SetLineColor(2);

  hB2Lc_py->SetLineWidth(2);
  hB2Lc_evtg->SetLineWidth(2);

  TCanvas* c1 = new TCanvas("c1", "", 1400, 500);
  c1->Divide(2, 1);
  c1->cd(1);
  gPad->SetLogy(1);
  hB2Lc_py->Draw("");
  hB2Lc_evtg->Draw("same");

  c1->cd(2);
  TH1* ratio = static_cast<TH1*>(hB2Lc_evtg->Clone("ratio"));
  ratio->Divide(hB2Lc_py);
  ratio->Draw();

  c1->SaveAs(TString::Format("%s/evtgen_py.gif", fg));
}
