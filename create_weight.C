#include "common.h"

//
void create_weight(
    const char* infile = "root_file/cross_CUETP8M1_soft_nonDiffractive_ON_1B_EvtGen.root",
    const char* outfile = "root_file/inc_bhadron_weight_CUETP8M1_soft_nonDiffractive_ON_1B_EvtGen.root",
    const char* fonll_file = "root_file/FONLL_Bhadron_y7.root"
)
{
  // Alternative sample pairs:
  //   root_file/cross_CUETP8M1_HardQCD_ON_5B_EvtGen.root -> root_file/inc_bhadron_weight_CUETP8M1_HardQCD_ON_5B_EvtGen.root
  //   root_file/cross_CR2_soft_nonDiffractive_ON_1B_EvtGen.root -> root_file/inc_bhadron_weight_CR2_soft_nonDiffractive_ON_1B_EvtGen.root
  TFile f0(fonll_file, "READ");
  if (f0.IsZombie()) {
    std::cerr << "create_weight: cannot open FONLL file: " << fonll_file << std::endl;
    return;
  }
  TFile f1(infile, "READ");
  if (f1.IsZombie()) {
    std::cerr << "create_weight: cannot open input file: " << infile << std::endl;
    return;
  }

  TH1D* hB_src = dynamic_cast<TH1D*>(f1.Get("hB"));
  TGraph* fonll_src = dynamic_cast<TGraph*>(f0.Get("FONLL_Bhadrons_crosssection"));
  if (!hB_src || !fonll_src) {
    std::cerr << "create_weight: missing 'hB' or 'FONLL_Bhadrons_crosssection'" << std::endl;
    return;
  }

  TFile* result = TFile::Open(outfile, "RECREATE");
  if (!result || result->IsZombie()) {
    std::cerr << "create_weight: cannot create output file: " << outfile << std::endl;
    delete result;
    return;
  }

  TH1D* hB = static_cast<TH1D*>(hB_src->Clone());
  TGraph* FONLL_Bhadrons_crosssection = static_cast<TGraph*>(fonll_src->Clone()); // |y|<7
  TH1D* hweight = static_cast<TH1D*>(hB->Clone("hweight"));

  for (int i = 0; i < hweight->GetNbinsX(); i++) {
    double pt = hweight->GetBinCenter(i + 1);
    if (hB->GetBinContent(i + 1) == 0)
      continue;
    double con = FONLL_Bhadrons_crosssection->Eval(pt) / hB->GetBinContent(i + 1);
    double err = FONLL_Bhadrons_crosssection->Eval(pt) / std::pow(hB->GetBinContent(i + 1), 2) * hB->GetBinError(i + 1);
    hweight->SetBinContent(i + 1, con);
    hweight->SetBinError(i + 1, err);
  }

  //.. pol1 fit over [mpt_fit_low, mpt_fit_high] GeV/c (see common.h) to avoid fluctuations;
  //.. prompt_ratio.C uses hweight below mpt_fit_low and this fit (fun_btw) up to mpt_fit_high
  hweight->Fit("pol1", "Q0", "", mpt_fit_low, mpt_fit_high);
  TF1* fun_btw = hweight->GetFunction("pol1");
  if (fun_btw) fun_btw->SetName("fun_btw");
  result->cd();
  hweight->Write("", TObject::kOverwrite);
  if (fun_btw) fun_btw->Write("", TObject::kOverwrite);
  FONLL_Bhadrons_crosssection->Write("", TObject::kOverwrite);
  result->Close();
  delete result;
}
