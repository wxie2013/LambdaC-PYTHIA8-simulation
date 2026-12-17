#include "common.h"

//
void cross_B2Lc(
    const char* infile = "/depot/cms/users/wxie/B2Lc/CR2_soft_nonDiffractive_ON_1B_EvtGen_wD0/tot.root",
    const char* outfile = "root_file/cross_CR2_soft_nonDiffractive_ON_1B_EvtGen_wD0.root"
)
{
    //---------------------------------------------------------------------------------------
    // Note: when switching files, update N_pp and sig_pp in common.h correspondingly
    //---------------------------------------------------------------------------------------
    TFile *f_in = TFile::Open(infile, "READ");
    if (!f_in || f_in->IsZombie()) {
        std::cerr << "cross_B2Lc: cannot open input file: " << infile << std::endl;
        delete f_in;
        return;
    }

    auto getNtuple = [&](const char* name) -> TNtuple* {
        TNtuple* nt = dynamic_cast<TNtuple*>(f_in->Get(name));
        if (!nt) std::cerr << "cross_B2Lc: missing TNtuple '" << name << "' in " << infile << std::endl;
        return nt;
    };
    TNtuple* Lc = getNtuple("Lc");
    TNtuple* B2Lc = getNtuple("B2Lc");
    TNtuple* B = getNtuple("B");
    TNtuple* D0 = getNtuple("D0");
    TNtuple* B2D0 = getNtuple("B2D0");
    if (!Lc || !B2Lc || !B || !D0 || !B2D0) {
        f_in->Close();
        delete f_in;
        return;
    }

    gROOT->cd();
    TH1D *hLc = new TH1D("hLc","incl. Lc", nbins, bin_edge);
    TH1D *hB2Lc = new TH1D("hB2Lc","B->Lc", nbins, bin_edge);
    TH1D *hB = new TH1D("hB","incl. B-hadron", 400, 0, 100);
    TH1D *hD0 = new TH1D("hD0","incl. D0", nbins, bin_edge);
    TH1D *hB2D0 = new TH1D("hB2D0","B->D0", nbins, bin_edge);
    hLc->Sumw2();
    hB2Lc->Sumw2();
    hB->Sumw2();
    hD0->Sumw2();
    hB2D0->Sumw2();

    B->Project("hB", "pt");
    B2Lc->Project("hB2Lc", "pt", "abs(y)<1");
    Lc->Project("hLc", "pt", "abs(y)<1");
    B2D0->Project("hB2D0", "pt", "abs(y)<1");
    D0->Project("hD0", "pt", "abs(y)<1");

    divideBinWidth(hB);
    divideBinWidth(hB2Lc);
    divideBinWidth(hLc);
    divideBinWidth(hB2D0);
    divideBinWidth(hD0);

    hB->Scale(1/(lum*2));
    hB2Lc->Scale(1/(lum*2));
    hLc->Scale(1/(lum*2));
    hB2D0->Scale(1/(lum*2));
    hD0->Scale(1/(lum*2));

    TFile *f_out = TFile::Open(outfile, "RECREATE");
    if (!f_out || f_out->IsZombie()) {
        std::cerr << "cross_B2Lc: cannot create output file: " << outfile << std::endl;
        delete f_out;
        f_in->Close();
        delete f_in;
        return;
    }
    f_out->cd();
    hB2Lc->Write("", TObject::kOverwrite);
    hLc->Write("", TObject::kOverwrite);
    hB2D0->Write("", TObject::kOverwrite);
    hD0->Write("", TObject::kOverwrite);
    hB->Write("", TObject::kOverwrite);
    f_out->Close();
    delete f_out;
    f_in->Close();
    delete f_in;
}
