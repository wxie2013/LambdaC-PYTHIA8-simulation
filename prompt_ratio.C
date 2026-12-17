#include "common.h"

void prompt_ratio(
    const char* mc_ntuple_file = "/depot/cms/users/wxie/B2Lc/CR2_soft_nonDiffractive_ON_1B_EvtGen/tot.root",
    const char* cross_file = "root_file/cross_CR2_soft_nonDiffractive_ON_1B_EvtGen.root",
    const char* weight_file = "root_file/inc_bhadron_weight_CUETP8M1_HardQCD_ON_5B_EvtGen.root",
    const char* outfile = "root_file/result_prompt_ratio_weight_from_CUETP8M1_HardQCD_ON_5B_EvtGen.root",
    const char* eff_prompt_file = "root_file/prompt_pt2_pt4_pt10_combine_fifthturn.root",
    const char* eff_nonprompt_file = "root_file/nonprompt_pt2_pt4_pt10_combine.root"
)
{
  // Alternative weight/output pair:
  //   root_file/inc_bhadron_weight_CR2_soft_nonDiffractive_ON_1B_EvtGen.root
  //   -> root_file/result_prompt_ratio_CR2_soft_nonDiffractive_ON_1B_EvtGen.root
  // Note: for any tune, CR2 is used for prompt Lc because it describes the data.
  TFile f0(mc_ntuple_file, "READ");
  TFile f1(weight_file, "READ");
  TFile f2(cross_file, "READ");
  TFile f3(eff_prompt_file, "READ");     // accp*eff prompt Lc
  TFile f4(eff_nonprompt_file, "READ");  // accp*eff non-prompt Lc
  if (f0.IsZombie() || f1.IsZombie() || f2.IsZombie() || f3.IsZombie() || f4.IsZombie()) {
    std::cerr << "prompt_ratio: failed to open one or more input ROOT files" << std::endl;
    return;
  }

  TNtuple* B2Lc = dynamic_cast<TNtuple*>(f0.Get("B2Lc"));
  TH1* hweight_src = dynamic_cast<TH1*>(f1.Get("hweight"));
  TF1* fun_btw_src = dynamic_cast<TF1*>(f1.Get("fun_btw"));
  TH1* eff_p_src = dynamic_cast<TH1*>(f3.Get("hrecoeff_combine"));
  TH1* eff_np_src = dynamic_cast<TH1*>(f4.Get("hrecoeff_combine"));
  TH1* h_inc_src = dynamic_cast<TH1*>(f2.Get("hLc"));
  TH1* h_B2Lc_src = dynamic_cast<TH1*>(f2.Get("hB2Lc"));
  if (!B2Lc || !hweight_src || !fun_btw_src || !eff_p_src || !eff_np_src || !h_inc_src || !h_B2Lc_src) {
    std::cerr << "prompt_ratio: missing required histogram, ntuple, or fit object in inputs" << std::endl;
    return;
  }

  TFile result(outfile, "RECREATE");
  if (result.IsZombie()) {
    std::cerr << "prompt_ratio: cannot create output file: " << outfile << std::endl;
    return;
  }
  gROOT->cd();

  TH1* hweight = static_cast<TH1*>(hweight_src->Clone("hweight"));
  TF1* fun_btw = static_cast<TF1*>(fun_btw_src->Clone("fun_btw"));
  TH1* eff_prompt = static_cast<TH1*>(eff_p_src->Clone("eff_prompt"));
  TH1* eff_nonprompt = static_cast<TH1*>(eff_np_src->Clone("eff_nonprompt"));

  // CR2 describes prompt data well; use TH1* (cross_B2Lc writes TH1D, not TH1F).
  TH1* h_inc = static_cast<TH1*>(h_inc_src->Clone("h_inc"));
  TH1* h_B2Lc_py = static_cast<TH1*>(h_B2Lc_src->Clone("h_B2Lc_py"));
  TH1* h_prompt = static_cast<TH1*>(h_inc->Clone("h_prompt"));
  h_prompt->Add(h_B2Lc_py, -1);

  TH1D* h_B2Lc_FONLL = new TH1D("h_B2Lc_FONLL", "FONLL B->Lc pT spectrum", nbins, bin_edge);
  h_B2Lc_FONLL->Sumw2();
  float pt = 0, y = 0, mpt = 0;
  B2Lc->SetBranchAddress("pt", &pt);
  B2Lc->SetBranchAddress("y", &y);
  B2Lc->SetBranchAddress("mpt", &mpt);
  for (Long64_t i = 0; i < B2Lc->GetEntries(); i++) {
    B2Lc->GetEntry(i);

    if (std::fabs(y) > 1 || mpt > mpt_fit_high)
      continue;

    double weight = 0.0;
    if (mpt < mpt_fit_low) {
      int ib = hweight->FindBin(mpt);
      weight = hweight->GetBinContent(ib);
    } else {
      weight = fun_btw->Eval(mpt);
    }

    h_B2Lc_FONLL->Fill(pt, weight);
  }
  divideBinWidth(h_B2Lc_FONLL);
  h_B2Lc_FONLL->Scale(1 / (lum * 2));

  // Apply accp*eff
  h_prompt->Multiply(eff_prompt);
  h_B2Lc_FONLL->Multiply(eff_nonprompt);
  h_B2Lc_py->Multiply(eff_nonprompt);

  TH1* h_inc_py = static_cast<TH1*>(h_prompt->Clone("h_inc_py"));
  h_inc_py->Add(h_B2Lc_py);

  TH1* h_inc_FONLL = static_cast<TH1*>(h_prompt->Clone("h_inc_FONLL"));
  h_inc_FONLL->Add(h_B2Lc_FONLL);

  // Prompt fraction P / (P + NP): binomial ("B") option accounts for P appearing in both numerator and denominator.
  TH1* prompt_ratio_py = static_cast<TH1*>(h_prompt->Clone("prompt_ratio_py"));
  prompt_ratio_py->Divide(h_prompt, h_inc_py, 1.0, 1.0, "B");

  TH1* prompt_ratio_FONLL = static_cast<TH1*>(h_prompt->Clone("prompt_ratio_FONLL"));
  prompt_ratio_FONLL->Divide(h_prompt, h_inc_FONLL, 1.0, 1.0, "B");

  result.cd();
  h_prompt->Write("", TObject::kOverwrite);
  h_B2Lc_FONLL->Write("", TObject::kOverwrite);
  h_B2Lc_py->Write("", TObject::kOverwrite);
  h_inc_py->Write("", TObject::kOverwrite);
  h_inc_FONLL->Write("", TObject::kOverwrite);
  prompt_ratio_py->Write("", TObject::kOverwrite);
  prompt_ratio_FONLL->Write("", TObject::kOverwrite);
  result.Close();
}
