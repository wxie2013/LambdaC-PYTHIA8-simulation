// check_DDbar_invariants.C
// Checks a DDbar output file (single job or hadd-merged) against the AGENTS.md invariants and
// prints the prompt opposite-sign (OS) summary used by the DEVELOPMENT.md smoke tests.
//
// Usage:
//   root -l -b -q 'check_DDbar_invariants.C+("output/file.root")'
// The function returns the number of violations; the last line reads "ALL INVARIANTS OK" or
// "<N> VIOLATION(S)". Files written before the jobinfo tree existed are accepted (jobinfo
// checks skipped).

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <set>
#include <string>

#include "TFile.h"
#include "TH1D.h"
#include "TMath.h"
#include "TTree.h"

Long64_t check_DDbar_invariants(const char* fname) {
    if (!fname || !fname[0]) {
        std::printf("ERROR: empty file name\n");
        return -1;
    }
    TFile* f = TFile::Open(fname, "READ");
    if (!f || f->IsZombie()) {
        std::printf("ERROR: cannot open %s\n", fname);
        delete f;
        return -1;
    }
    TTree* t = dynamic_cast<TTree*>(f->Get("ddbar"));
    if (!t) {
        std::printf("ERROR: no TTree \"ddbar\" in %s\n", fname);
        f->Close();
        delete f;
        return -1;
    }

    const char* const kReqBranches[] = {
        "pid1", "pid2", "pt1", "pt2", "y1", "y2", "phi1", "phi2", "delta_phi", "delta_y",
        "xT", "is_OS", "bhadr_decay1", "bhadr_decay2", "category", "parton_sys1",
        "parton_sys2", "same_hard_scattering", "nD0"
    };
    Long64_t missingBranches = 0;
    for (const char* b : kReqBranches) {
        if (!t->GetBranch(b)) {
            std::printf("VIOLATION: missing branch \"%s\" in TTree \"ddbar\"\n", b);
            ++missingBranches;
        }
    }
    if (missingBranches > 0) {
        std::printf("%lld VIOLATION(S)\n", missingBranches);
        f->Close();
        delete f;
        return missingBranches;
    }

    Int_t pid1 = 0, pid2 = 0, category = 0, sys1 = 0, sys2 = 0, nD0 = 0;
    Float_t pt1 = 0, pt2 = 0, xT = 0, dphi = 0, phi1 = 0, phi2 = 0, y1 = 0, y2 = 0, dy = 0;
    Bool_t isOS = false, same = false, b1 = false, b2 = false;
    t->SetBranchAddress("pid1", &pid1);
    t->SetBranchAddress("pid2", &pid2);
    t->SetBranchAddress("pt1", &pt1);
    t->SetBranchAddress("pt2", &pt2);
    t->SetBranchAddress("y1", &y1);
    t->SetBranchAddress("y2", &y2);
    t->SetBranchAddress("phi1", &phi1);
    t->SetBranchAddress("phi2", &phi2);
    t->SetBranchAddress("delta_phi", &dphi);
    t->SetBranchAddress("delta_y", &dy);
    t->SetBranchAddress("xT", &xT);
    t->SetBranchAddress("is_OS", &isOS);
    t->SetBranchAddress("bhadr_decay1", &b1);
    t->SetBranchAddress("bhadr_decay2", &b2);
    t->SetBranchAddress("category", &category);
    t->SetBranchAddress("parton_sys1", &sys1);
    t->SetBranchAddress("parton_sys2", &sys2);
    t->SetBranchAddress("same_hard_scattering", &same);
    t->SetBranchAddress("nD0", &nD0);

    const double pi = TMath::Pi();
    const Long64_t n = t->GetEntries();
    Long64_t vOrder = 0, vXT = 0, vDphiRange = 0, vDphiCons = 0, vSame = 0, vDiffSys = 0, vSS = 0;
    Long64_t vCatRange = 0, vND0 = 0, vPid = 0, vOS = 0, vDy = 0, vNPSys = 0, vNPCat = 0;
    Long64_t nSS = 0, npPairs = 0, npD0 = 0, pD0 = 0, pD0Sys = 0;
    Long64_t pOS = 0, pCat[4] = {0, 0, 0, 0}, pA = 0, pAmpi = 0, pB = 0, pC1 = 0, pC2 = 0;
    double sumDphi[4] = {0, 0, 0, 0};

    for (Long64_t i = 0; i < n; ++i) {
        t->GetEntry(i);
        // Pair ordering and xT = pt2 / pt1 in (0, 1].
        if (pt1 < pt2) ++vOrder;
        if (!(pt1 > 0 && xT > 0 && xT <= 1) || std::fabs(xT - pt2 / pt1) > 1e-6) ++vXT;
        // delta_phi in [-pi/2, 3pi/2) and consistent with phi1 - phi2.
        if (!(dphi >= -0.5 * pi && dphi < 1.5 * pi)) ++vDphiRange;
        double d = static_cast<double>(phi1) - static_cast<double>(phi2);
        while (d >= 1.5 * pi) d -= 2 * pi;
        while (d < -0.5 * pi) d += 2 * pi;
        double diff = std::fabs(d - dphi);
        if (diff > pi) diff = 2 * pi - diff;
        if (diff > 1e-5) ++vDphiCons;
        // Same-hard-scattering consistency and classifier rules.
        if (static_cast<bool>(same) != (sys1 >= 0 && sys1 == sys2)) ++vSame;
        if (category != 0 && sys1 >= 0 && sys2 >= 0 && sys1 != sys2) ++vDiffSys;
        if (pid1 * pid2 > 0 && category != 0) ++vSS;
        if (category < 0 || category > 3) ++vCatRange;
        // Bookkeeping.
        if (nD0 < 2) ++vND0;
        if (std::abs(pid1) != 421 || std::abs(pid2) != 421) ++vPid;
        if (static_cast<bool>(isOS) != (pid1 * pid2 < 0)) ++vOS;
        if (std::fabs(dy - std::fabs(y1 - y2)) > 1e-5) ++vDy;
        if (!isOS) ++nSS;
        // Non-prompt guard: a b-hadron-descended D0 has parton_sys = -1 and its pairs category 0.
        for (int k = 0; k < 2; ++k) {
            const bool np = (k == 0) ? b1 : b2;
            const int sys = (k == 0) ? sys1 : sys2;
            if (np) {
                ++npD0;
                if (sys >= 0) ++vNPSys;
            } else {
                ++pD0;
                if (sys >= 0) ++pD0Sys;
            }
        }
        if (b1 || b2) {
            ++npPairs;
            if (category != 0) ++vNPCat;
            continue;
        }
        // Prompt OS summary (category and scattering-origin classes A / B / C1 / C2).
        if (!isOS || category < 0 || category > 3) continue;
        ++pOS;
        ++pCat[category];
        sumDphi[category] += dphi;
        if (category > 0 && same) {
            ++pA;
            if (sys1 > 0) ++pAmpi;
        } else if (sys1 >= 0 && sys2 >= 0 && sys1 != sys2) {
            ++pB;
        } else if (same && category == 0) {
            ++pC1;
        } else {
            ++pC2;
        }
    }

    Long64_t violations = vOrder + vXT + vDphiRange + vDphiCons + vSame + vDiffSys + vSS + vCatRange + vND0 +
                          vPid + vOS + vDy + vNPSys + vNPCat;
    std::printf("==== %s: %lld pairs (%lld OS, %lld SS, %lld with a non-prompt D0)\n", fname, n, n - nSS, nSS,
                npPairs);
    std::printf("pt1<pt2 %lld | xT %lld | dphi range %lld | dphi vs phi1-phi2 %lld | same_hard %lld | "
                "category!=0 for different systems %lld | category!=0 for SS %lld | category range %lld\n",
                vOrder, vXT, vDphiRange, vDphiCons, vSame, vDiffSys, vSS, vCatRange);
    std::printf("nD0<2 %lld | |pid|!=421 %lld | is_OS %lld | delta_y %lld | non-prompt D0 with parton_sys>=0 %lld "
                "(of %lld) | non-prompt pairs with category!=0 %lld\n",
                vND0, vPid, vOS, vDy, vNPSys, npD0, vNPCat);
    if (pOS > 0) {
        auto pct = [pOS](Long64_t x) { return 100.0 * static_cast<double>(x) / static_cast<double>(pOS); };
        auto mean = [&](int c) { return pCat[c] > 0 ? sumDphi[c] / static_cast<double>(pCat[c]) : 0.0; };
        std::printf("prompt OS %lld: cat0/FCR/FEX/GSP = %.1f / %.1f / %.1f / %.1f %% ; <dphi> FCR/FEX/GSP = "
                    "%.2f / %.2f / %.2f rad\n",
                    pOS, pct(pCat[0]), pct(pCat[1]), pct(pCat[2]), pct(pCat[3]), mean(1), mean(2), mean(3));
        std::printf("prompt OS A/B/C1/C2 = %.1f / %.1f / %.1f / %.1f %% ; secondary-MPI share of A %.1f %% ; "
                    "prompt D0 with parton_sys>=0 %.1f %%\n",
                    pct(pA), pct(pB), pct(pC1), pct(pC2), pA > 0 ? 100.0 * pAmpi / pA : 0.0,
                    pD0 > 0 ? 100.0 * pD0Sys / pD0 : 0.0);
    }

    // Run metadata: hRunInfo (summed by hadd) must agree with jobinfo (one entry per job).
    TH1D* h = dynamic_cast<TH1D*>(f->Get("hRunInfo"));
    bool hValid = false;
    if (!h) {
        std::printf("VIOLATION: no TH1D \"hRunInfo\"\n");
        ++violations;
    } else if (h->GetNbinsX() < 4 || h->GetBinContent(3) <= 0.0) {
        std::printf("VIOLATION: malformed TH1D \"hRunInfo\" (nbins=%d, nJobs=%g)\n",
                    h->GetNbinsX(), h->GetNbinsX() >= 3 ? h->GetBinContent(3) : 0.0);
        ++violations;
    } else {
        hValid = true;
        std::printf("hRunInfo: nAccepted %.0f, nJobs %.0f, <sigmaGen> %.6g mb, <eCM> %.1f GeV\n",
                    h->GetBinContent(1), h->GetBinContent(3), h->GetBinContent(2) / h->GetBinContent(3),
                    h->GetBinContent(4) / h->GetBinContent(3));
    }
    TTree* j = dynamic_cast<TTree*>(f->Get("jobinfo"));
    if (!j) {
        std::printf("no jobinfo tree (file predates it): jobinfo checks skipped\n");
    } else if (hValid) {
        const char* const kJobBranches[] = {
            "seed", "nAccepted", "nPairs", "nFailed", "sigmaGen_mb",
            "eCM_GeV", "pTHatMin_GeV", "useEvtGen", "process", "tune", "codeVersion"
        };
        bool jobBranchesOk = true;
        for (const char* jb : kJobBranches) {
            if (!j->GetBranch(jb)) {
                std::printf("VIOLATION: missing branch \"%s\" in TTree \"jobinfo\"\n", jb);
                ++violations;
                jobBranchesOk = false;
            }
        }
        if (jobBranchesOk) {
            Int_t seed = 0;
            Long64_t nAcc = 0, nPairs = 0, nFailed = 0;
            Double_t sig = 0, ecm = 0, pth = 0;
            Bool_t evt = false;
            char proc[256] = {0}, tune[256] = {0}, code[256] = {0};
            j->SetBranchAddress("seed", &seed);
            j->SetBranchAddress("nAccepted", &nAcc);
            j->SetBranchAddress("nPairs", &nPairs);
            j->SetBranchAddress("nFailed", &nFailed);
            j->SetBranchAddress("sigmaGen_mb", &sig);
            j->SetBranchAddress("eCM_GeV", &ecm);
            j->SetBranchAddress("pTHatMin_GeV", &pth);
            j->SetBranchAddress("useEvtGen", &evt);
            j->SetBranchAddress("process", static_cast<void*>(proc));
            j->SetBranchAddress("tune", static_cast<void*>(tune));
            j->SetBranchAddress("codeVersion", static_cast<void*>(code));
            Long64_t sumAcc = 0, sumPairs = 0, sumFailed = 0;
            double sumSig = 0, sumEcm = 0, sumWSig = 0;
            std::set<int> seeds;
            std::set<std::string> configs, codes;
            const Long64_t nJobs = j->GetEntries();
            for (Long64_t k = 0; k < nJobs; ++k) {
                j->GetEntry(k);
                proc[sizeof(proc) - 1] = '\0';
                tune[sizeof(tune) - 1] = '\0';
                code[sizeof(code) - 1] = '\0';
                sumAcc += nAcc;
                sumSig += sig;
                sumEcm += ecm;
                sumPairs += nPairs;
                sumFailed += nFailed;
                sumWSig += sig * static_cast<double>(nAcc);
                seeds.insert(seed);
                char cfg[600];
                std::snprintf(cfg, sizeof(cfg), "%s %s eCM=%g pTHatMin=%g EvtGen=%d", proc, tune, ecm, pth,
                              static_cast<int>(evt));
                configs.insert(cfg);
                codes.insert(code);
            }
            std::printf("jobinfo: %lld jobs, %zu unique seeds, event-weighted sigmaGen %.6g mb, %lld failed "
                        "pythia.next() calls\n",
                        nJobs, seeds.size(), sumAcc > 0 ? sumWSig / static_cast<double>(sumAcc) : 0.0, sumFailed);
            for (const auto& c : configs) std::printf("  configuration: %s\n", c.c_str());
            for (const auto& c : codes) std::printf("  codeVersion: %s\n", c.c_str());
            auto check = [&](bool ok, const char* what) {
                if (!ok) {
                    std::printf("VIOLATION: %s\n", what);
                    ++violations;
                }
            };
            check(static_cast<Long64_t>(seeds.size()) == nJobs, "duplicate seeds in jobinfo (double-counted events)");
            check(configs.size() == 1, "jobinfo mixes different configurations");
            check(nJobs == static_cast<Long64_t>(std::llround(h->GetBinContent(3))), "jobinfo entries != hRunInfo nJobs");
            check(sumAcc == static_cast<Long64_t>(std::llround(h->GetBinContent(1))),
                  "sum of jobinfo nAccepted != hRunInfo nAccepted");
            check(std::fabs(sumSig - h->GetBinContent(2)) <= 1e-9 * std::max(1.0, std::fabs(sumSig)),
                  "sum of jobinfo sigmaGen_mb != hRunInfo sigmaGen_mb");
            check(std::fabs(sumEcm - h->GetBinContent(4)) <= 1e-9 * std::max(1.0, std::fabs(sumEcm)),
                  "sum of jobinfo eCM_GeV != hRunInfo eCM_GeV");
            check(sumPairs == n, "sum of jobinfo nPairs != ddbar entries");
        }
    }

    if (violations == 0) {
        std::printf("ALL INVARIANTS OK\n");
    } else {
        std::printf("%lld VIOLATION(S)\n", violations);
    }
    f->Close();
    delete f;
    return violations;
}
