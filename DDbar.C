#include <algorithm>
#include <cerrno>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <limits>
#include <map>
#include <queue>
#include <string>
#include <tuple>
#include <unordered_set>
#include <utility>
#include <vector>

// Header file to access Pythia 8 program elements.
#include "Pythia8/Pythia.h"
#include "Pythia8Plugins/EvtGen.h"

// ROOT headers for output TTree, metadata histogram, and TMath::Pi().
#include "TFile.h"
#include "TH1D.h"
#include "TLeaf.h"
#include "TMath.h"
#include "TTree.h"

// Build provenance injected by the Makefile (-DGIT_VERSION, -DBUILD_ENV_PREFIX).
#ifndef GIT_VERSION
#define GIT_VERSION "unknown"
#endif

using namespace Pythia8;

namespace {

constexpr double kDefaultECM = 5360.0;      // Run 3 pp sqrt(s) = 5.36 TeV [GeV]
constexpr double kDefaultPTHatMin = 0.0;  // Minimum pTHat [GeV]
constexpr double kHardQCDPTHatMinFloor = 1.0;  // PhaseSpace:pTHatMinDiverge default [GeV]
constexpr long long kMaxSeed = 900000000LL;  // PYTHIA Random:seed limit (0 = time-based, not reproducible)

const std::vector<std::string> kProcesses = {"HardQCD_ON", "SoftQCD_Nondiff_ON", "HardQCD_ccbar"};
const std::vector<std::string> kTunes = {"Monash", "CUETP8M1", "CR0", "CR2", "CP5"};

void printUsage() {
    std::cerr << " Usage: DDbar <outfile> <nevt> <seed> <useEvtGen> <phys_process> <tune> <debug>"
              << " [eCM_GeV] [pTHatMin_GeV]\n"
              << "  1. output file name\n"
              << "  2. number of events to generate (integer in [1, 2147483647]; 1e6 notation accepted)\n"
              << "  3. random number seed (integer in [1, 900000000])\n"
              << "  4. Flag to use EvtGen (true/false/1/0)\n"
              << "  5. phys_process (HardQCD_ON, SoftQCD_Nondiff_ON, HardQCD_ccbar)\n"
              << "  6. tune (Monash, CUETP8M1, CR0, CR2, CP5)\n"
              << "  7. debug (true/false/1/0)\n"
              << "  8. [optional] eCM in GeV (> 0; default: 5360)\n"
              << "  9. [optional] pTHatMin in GeV (>= 0; default: 0; must be >= 1 for HardQCD_ON)\n"
              << " Program stopped." << std::endl;
}

bool isOneOf(const std::string& val, const std::vector<std::string>& allowed) {
    return std::find(allowed.begin(), allowed.end(), val) != allowed.end();
}

// Strict boolean flag: true/True/TRUE/1 or false/False/FALSE/0; anything else is an error.
bool parseBoolFlag(const std::string& val, bool& out) {
    if (val == "true" || val == "True" || val == "TRUE" || val == "1") {
        out = true;
        return true;
    }
    if (val == "false" || val == "False" || val == "FALSE" || val == "0") {
        out = false;
        return true;
    }
    return false;
}

// Strict floating-point parsing: the whole string must be a finite number.
bool parseDouble(const char* str, double& out) {
    if (str == nullptr || str[0] == '\0') return false;
    errno = 0;
    char* end = nullptr;
    const double val = std::strtod(str, &end);
    if (end == str || *end != '\0' || errno == ERANGE || !std::isfinite(val)) return false;
    out = val;
    return true;
}

// Strict integral count in [minVal, maxVal]. Scientific notation with an integral value
// (e.g. "1e6") is accepted; fractional values (e.g. "2.5") are rejected.
bool parseCount(const char* str, long long minVal, long long maxVal, long long& out) {
    double val = 0.0;
    if (!parseDouble(str, val)) return false;
    if (val != std::floor(val)) return false;
    if (val < static_cast<double>(minVal) || val > static_cast<double>(maxVal)) return false;
    out = static_cast<long long>(val);
    return true;
}

// Full-precision string formatting for Pythia::readString (avoids std::to_string 6-decimal truncation).
std::string formatDouble(double val) {
    char buf[64];
    std::snprintf(buf, sizeof(buf), "%.17g", val);
    return std::string(buf);
}

bool checkFileReadable(const std::string& path) {
    std::ifstream ifs(path.c_str());
    return ifs.good();
}

// EvtGen data directory (DECAY.DEC, evt.pdl): $EVTGEN_ROOT, else $CONDA_PREFIX/share/EvtGen,
// else the conda env the binary was built against (BUILD_ENV_PREFIX). Empty if none is found.
std::string resolveEvtGenDir() {
    if (const char* envEvtGen = std::getenv("EVTGEN_ROOT")) {
        if (envEvtGen[0] != '\0') return std::string(envEvtGen);
    }
    if (const char* envConda = std::getenv("CONDA_PREFIX")) {
        if (envConda[0] != '\0') {
            const std::string dir = std::string(envConda) + "/share/EvtGen";
            if (checkFileReadable(dir + "/DECAY.DEC")) return dir;
        }
    }
#ifdef BUILD_ENV_PREFIX
    {
        const std::string dir = std::string(BUILD_ENV_PREFIX) + "/share/EvtGen";
        if (checkFileReadable(dir + "/DECAY.DEC")) return dir;
    }
#endif
    return "";
}

// Check PDG ID for diquarks (1000 < |pid| < 10000 with 2nd digit from right == 0).
bool isDiquark(int apid) {
    return (apid > 1000 && apid < 10000 && (apid / 10) % 10 == 0);
}

// Check PDG ID for bottom hadrons (exclude bottom diquarks 5x0x).
bool isBHadron(int pid) {
    int apid = std::abs(pid);
    if (apid <= 100 || isDiquark(apid)) return false;
    bool mesonB = ((apid < 1000 || apid >= 10000) && (apid / 100) % 10 == 5);
    bool baryonB = ((apid / 1000) % 10 == 5);
    return mesonB || baryonB;
}

// Check PDG ID for charm hadrons other than D0/D0bar (exclude charm diquarks 4x0x).
bool isCHadron(int pid) {
    int apid = std::abs(pid);
    if (apid <= 100 || apid == 421 || isDiquark(apid)) return false;
    bool mesonC = ((apid < 1000 || apid >= 10000) && (apid / 100) % 10 == 4);
    bool baryonC = ((apid / 1000) % 10 == 4);
    return mesonC || baryonC;
}

bool hasD0Daughter(const Pythia& pythia, int idx) {
    const auto daughters = pythia.event[idx].daughterList();
    for (int didx : daughters) {
        if (didx > 0 && didx < pythia.event.size() && std::abs(pythia.event[didx].id()) == 421) {
            return true;
        }
    }
    return false;
}

constexpr float upper_limit = TMath::Pi();
constexpr float lower_limit = -TMath::Pi();

float transition_phi(float& D0del_phi) {
    // Confine delta_phi to [-pi/2, 3*pi/2).
    if (D0del_phi > upper_limit) {
        D0del_phi = D0del_phi - 2 * TMath::Pi();
    }
    if (D0del_phi < lower_limit) {
        D0del_phi = 2 * TMath::Pi() + D0del_phi;
    }
    if (D0del_phi < -0.5 * TMath::Pi() && D0del_phi >= -1 * TMath::Pi()) {
        D0del_phi = 2 * TMath::Pi() + D0del_phi;
    }
    // Float-rounding guards at both boundaries of [-pi/2, 3*pi/2).
    if (D0del_phi < -0.5 * TMath::Pi()) {
        D0del_phi = 2 * TMath::Pi() + D0del_phi;
    }
    if (D0del_phi >= 1.5 * TMath::Pi()) {
        D0del_phi = std::nextafter(static_cast<float>(1.5 * TMath::Pi()), 0.0f);
    }
    return D0del_phi;
}

// Build the D0's own charm-quark chain: start from the closest ancestor (BFS order)
// with id == target_q (the string-endpoint copy of the D0's own c / cbar) and follow
// only same-flavour mothers. Charm quarks of the same flavour that appear elsewhere in
// the ancestor list (e.g. via the other string endpoint) are deliberately ignored.
std::vector<std::pair<int, int>> buildOwnCharmChain(
    const std::vector<std::pair<int, int>>& ancestor_list,
    int target_q,
    const Pythia& pythia
) {
    std::vector<std::pair<int, int>> chain;
    int start = -1;
    for (const auto& entry : ancestor_list) {
        int idx = entry.first;
        if (idx > 0 && idx < pythia.event.size() && pythia.event[idx].id() == target_q) {
            start = idx;
            break;
        }
    }
    if (start < 0) return chain;

    std::queue<int> q;
    std::unordered_set<int> seen;
    q.push(start);
    seen.insert(start);
    while (!q.empty()) {
        int cur = q.front();
        q.pop();
        chain.push_back(std::make_pair(cur, pythia.event[cur].status()));
        const auto mothers = pythia.event[cur].motherList();
        for (int midx : mothers) {
            if (midx > 0 && midx < pythia.event.size() && pythia.event[midx].id() == target_q
                && seen.insert(midx).second) {
                q.push(midx);
            }
        }
    }
    return chain;
}

int findPartonSystem(
    const std::vector<std::pair<int, int>>& ancestor_list,
    int target_q,
    const Pythia& pythia
) {
    for (const auto& entry : ancestor_list) {
        int idx = entry.first;
        if (idx <= 0 || idx >= pythia.event.size()) continue;
        if (pythia.event[idx].id() != target_q) continue;
        int iSys = pythia.partonSystems.getSystemOf(idx, true);
        if (iSys >= 0) return iSys;
    }
    return -1;
}

struct CharmOrigin {
    int prod_idx = -1;
    bool from_hard = false;
    bool from_isr = false;
    bool from_fsr = false;
    std::vector<int> direct_mothers;
};

bool isHardStatus(int status) {
    int ast = std::abs(status);
    return (ast >= 21 && ast <= 29) || (ast >= 31 && ast <= 39);
}

bool isISRStatus(int status) {
    int ast = std::abs(status);
    return (ast >= 41 && ast <= 49);
}

bool isFSRStatus(int status) {
    int ast = std::abs(status);
    return (ast >= 51 && ast <= 59);
}

// Identify unique production vertices of charm quarks of flavor target_q (+4 or -4)
// inside a hadron's ancestor list, aggregating status flags along each charm-quark chain.
std::vector<CharmOrigin> findCharmProductionVertices(
    const std::vector<std::pair<int, int>>& ancestor_list,
    int target_q,
    const Pythia& pythia
) {
    std::unordered_set<int> charm_in_ancestors;
    for (const auto& entry : ancestor_list) {
        int idx = entry.first;
        if (idx > 0 && idx < pythia.event.size() && pythia.event[idx].id() == target_q) {
            charm_in_ancestors.insert(idx);
        }
    }

    std::map<int, CharmOrigin> origins_by_prod;

    for (int start_idx : charm_in_ancestors) {
        std::queue<int> q;
        std::unordered_set<int> seen;
        q.push(start_idx);
        seen.insert(start_idx);

        bool chain_hard = false;
        bool chain_isr = false;
        bool chain_fsr = false;
        std::vector<int> roots;

        while (!q.empty()) {
            int cur = q.front();
            q.pop();

            int st = pythia.event[cur].status();
            if (isHardStatus(st)) chain_hard = true;
            if (isISRStatus(st)) chain_isr = true;
            if (isFSRStatus(st)) chain_fsr = true;

            bool has_same_flavor_mother = false;
            const auto mothers = pythia.event[cur].motherList();
            for (int midx : mothers) {
                if (midx > 0 && midx < pythia.event.size() && pythia.event[midx].id() == target_q) {
                    has_same_flavor_mother = true;
                    if (seen.insert(midx).second) {
                        q.push(midx);
                    }
                }
            }

            if (!has_same_flavor_mother) {
                roots.push_back(cur);
            }
        }

        for (int prod_idx : roots) {
            auto& origin = origins_by_prod[prod_idx];
            if (origin.prod_idx == -1) {
                origin.prod_idx = prod_idx;
                const auto mothers = pythia.event[prod_idx].motherList();
                for (int midx : mothers) {
                    if (midx > 2 && midx < pythia.event.size()) {
                        origin.direct_mothers.push_back(midx);
                    }
                }
            }
            origin.from_hard = origin.from_hard || chain_hard;
            origin.from_isr = origin.from_isr || chain_isr;
            origin.from_fsr = origin.from_fsr || chain_fsr;
        }
    }

    std::vector<CharmOrigin> result;
    result.reserve(origins_by_prod.size());
    for (auto& kv : origins_by_prod) {
        result.push_back(std::move(kv.second));
    }
    return result;
}

}  // namespace

std::pair<bool, bool> is_C_B_hadron_decay(
    const std::vector<std::pair<int, int>>& ancestor_list,
    const Pythia& pythia
);

void create_ancestor_list(
    std::vector<std::pair<int, int>>& ancestor_status_index,
    std::unordered_set<int>& visited,
    const Pythia& pythia,
    int idx_D0
);

int classifier(
    int idx1,
    int idx2,
    int sys1,
    int sys2,
    const std::vector<std::pair<int, int>>& ancestor1,
    const std::vector<std::pair<int, int>>& ancestor2,
    const Pythia& pythia
);

std::vector<std::tuple<int, int, int>> production_category(
    const std::vector<std::vector<std::pair<int, int>>>& ancestor_info,
    const std::vector<int>& D0_indices,
    const std::vector<int>& parton_systems,
    const Pythia& pythia
);

int main(int argc, char* argv[]) {
    // Check arguments.
    if (argc < 8 || argc > 10) {
        std::cerr << " Unexpected number of command-line arguments (" << (argc - 1) << " given).\n";
        printUsage();
        return 1;
    }

    // Strict parsing: every malformed or out-of-range argument is an error (no silent atoi/atof).
    std::vector<std::string> errors;
    const std::string filename = argv[1];
    if (filename.empty()) errors.push_back("arg 1 (output file name) is empty");

    long long nevtValue = 0;
    if (!parseCount(argv[2], 1, std::numeric_limits<int>::max(), nevtValue)) {
        errors.push_back(std::string("arg 2 (nevt) must be an integer in [1, 2147483647], got '") + argv[2] + "'");
    }
    long long seedValue = 0;
    if (!parseCount(argv[3], 1, kMaxSeed, seedValue)) {
        errors.push_back(std::string("arg 3 (seed) must be an integer in [1, 900000000], got '") + argv[3] + "'");
    }
    bool useEvtGen = false;
    if (!parseBoolFlag(argv[4], useEvtGen)) {
        errors.push_back(std::string("arg 4 (useEvtGen) must be true/false/1/0, got '") + argv[4] + "'");
    }
    const std::string phys_process = argv[5];
    if (!isOneOf(phys_process, kProcesses)) {
        errors.push_back("arg 5 (phys_process) must be HardQCD_ON, SoftQCD_Nondiff_ON or HardQCD_ccbar, got '"
                         + phys_process + "'");
    }
    const std::string tune = argv[6];
    if (!isOneOf(tune, kTunes)) {
        errors.push_back("arg 6 (tune) must be Monash, CUETP8M1, CR0, CR2 or CP5, got '" + tune + "'");
    }
    bool debug = false;
    if (!parseBoolFlag(argv[7], debug)) {
        errors.push_back(std::string("arg 7 (debug) must be true/false/1/0, got '") + argv[7] + "'");
    }
    double eCM = kDefaultECM;
    if (argc >= 9 && (!parseDouble(argv[8], eCM) || eCM <= 0.0)) {
        errors.push_back(std::string("arg 8 (eCM) must be a number > 0 [GeV], got '") + argv[8] + "'");
    }
    double pTHatMin = kDefaultPTHatMin;
    bool pTHatMinOk = true;
    if (argc >= 10 && (!parseDouble(argv[9], pTHatMin) || pTHatMin < 0.0)) {
        errors.push_back(std::string("arg 9 (pTHatMin) must be a number >= 0 [GeV], got '") + argv[9] + "'");
        pTHatMinOk = false;
    }
    if (phys_process == "HardQCD_ON" && pTHatMinOk && pTHatMin < kHardQCDPTHatMinFloor) {
        errors.push_back("HardQCD_ON requires pTHatMin >= 1 GeV (arg 9): below PhaseSpace:pTHatMinDiverge"
                         " (1 GeV) PYTHIA clamps pTHatMin and gives an unphysical sample"
                         " (sigmaGen ~ 540-600 mb vs sigma_inel ~ 70 mb)");
    }
    if (!errors.empty()) {
        for (const auto& err : errors) std::cerr << " !!! " << err << std::endl;
        printUsage();
        return 1;
    }
    const int nevt = static_cast<int>(nevtValue);
    const int seed = static_cast<int>(seedValue);

    std::cout << "outfile: " << filename
              << " nevt: " << nevt
              << " seed: " << seed
              << " useEvtGen: " << (useEvtGen ? "true" : "false")
              << " phys_process: " << phys_process
              << " tune: " << tune
              << " debug: " << (debug ? "true" : "false")
              << " eCM: " << eCM << " GeV"
              << " pTHatMin: " << pTHatMin << " GeV"
              << " codeVersion: " << GIT_VERSION
              << std::endl;

    if (useEvtGen) {
        std::cout << "===============================================" << std::endl;
        std::cout << "==        using EvtGen to decay              ==" << std::endl;
        std::cout << "===============================================" << std::endl;
    } else {
        std::cout << "===============================================" << std::endl;
        std::cout << "==        using PYTHIA to decay              ==" << std::endl;
        std::cout << "===============================================" << std::endl;
    }

    // Create Pythia instance and configure pp collisions.
    Pythia pythia;

    pythia.readString("Random:setSeed = on");
    pythia.readString("Random:seed = " + std::to_string(seed));

    pythia.readString("PhaseSpace:pTHatMin = " + formatDouble(pTHatMin));
    pythia.readString("Beams:eCM = " + formatDouble(eCM));

    if (phys_process == "HardQCD_ON") {
        std::cout << " -- HardQCD:all = on --" << std::endl;
        pythia.readString("HardQCD:all = on");
    } else if (phys_process == "SoftQCD_Nondiff_ON") {
        std::cout << " -- SoftQCD:nonDiffractive = on --" << std::endl;
        pythia.readString("SoftQCD:nonDiffractive = on");
    } else if (phys_process == "HardQCD_ccbar") {
        std::cout << " -- HardQCD:hardccbar = on --" << std::endl;
        pythia.readString("HardQCD:hardccbar = on");
    } else {
        std::cerr << " !!! choose one: HardQCD_ON, SoftQCD_Nondiff_ON, HardQCD_ccbar !!!" << std::endl;
        return 1;
    }

    // Pythia tune configuration.
    if (tune == "Monash") {
        std::cout << " -- Monash tune --" << std::endl;
        pythia.readString("Tune:ee 7");
        pythia.readString("Tune:pp 14");
    } else if (tune == "CUETP8M1") {
        std::cout << " -- CUETP8M1 tune --" << std::endl;
        pythia.readString("Tune:pp 18");
    } else if (tune == "CR0") {
        std::cout << " -- Color reconnection tune (CR) mode0 --" << std::endl;
        pythia.readString("Tune:ee 7");
        pythia.readString("Tune:pp 14");
        pythia.readString("MultipartonInteractions:ecmPow=0.215");
        pythia.readString("MultipartonInteractions:expPow=1.85");
        pythia.readString("StringPT:sigma =0.335");
        pythia.readString("StringZ:aLund =0.36");
        pythia.readString("StringZ:bLund =0.56");
        pythia.readString("StringFlav:probQQtoQ =0.078");
        pythia.readString("StringFlav:ProbStoUD =0.2");
        pythia.readString("StringFlav:probQQ1toQQ0join = 0.0275,0.0275,0.0275, 0.0275");
        pythia.readString("MultiPartonInteractions:pT0Ref =2.12");
        pythia.readString("BeamRemnants:remnantMode =1");
        pythia.readString("BeamRemnants:saturation= 5");
        pythia.readString("ColourReconnection:mode = 1");
        pythia.readString("ColourReconnection:allowDoubleJunRem =off");
        pythia.readString("ColourReconnection:m0=2.9");
        pythia.readString("ColourReconnection:allowJunctions =on");
        pythia.readString("ColourReconnection:junctionCorrection=1.43");
        pythia.readString("ColourReconnection:timeDilationMode=0");
    } else if (tune == "CR2") {
        std::cout << " -- Color reconnection tune (CR) mode2 --" << std::endl;
        pythia.readString("Tune:ee 7");
        pythia.readString("Tune:pp 14");
        pythia.readString("MultipartonInteractions:ecmPow=0.215");
        pythia.readString("MultipartonInteractions:expPow=1.85");
        pythia.readString("StringPT:sigma =0.335");
        pythia.readString("StringZ:aLund =0.36");
        pythia.readString("StringZ:bLund =0.56");
        pythia.readString("StringFlav:probQQtoQ =0.078");
        pythia.readString("StringFlav:ProbStoUD =0.2");
        pythia.readString("StringFlav:probQQ1toQQ0join = 0.0275,0.0275,0.0275,0.0275");
        pythia.readString("MultiPartonInteractions:pT0Ref =2.15");
        pythia.readString("BeamRemnants:remnantMode =1");
        pythia.readString("BeamRemnants:saturation= 5");
        pythia.readString("ColourReconnection:mode = 1");
        pythia.readString("ColourReconnection:allowDoubleJunRem =off");
        pythia.readString("ColourReconnection:m0=0.3");
        pythia.readString("ColourReconnection:allowJunctions =on");
        pythia.readString("ColourReconnection:junctionCorrection=1.2");
        pythia.readString("ColourReconnection:timeDilationMode=2");
        pythia.readString("ColourReconnection:timeDilationPar=0.18");
    } else if (tune == "CP5") {
        std::cout << " -- CMS CP5 tune (NNPDF3.1 NNLO, built-in PDF:pSet=20) --" << std::endl;
        pythia.readString("Tune:pp = 14");
        pythia.readString("Tune:ee = 7");
        pythia.readString("PDF:pSet = 20");
        pythia.readString("MultipartonInteractions:ecmRef = 7000.");
        pythia.readString("MultipartonInteractions:ecmPow = 0.03344");
        pythia.readString("MultipartonInteractions:bProfile = 2");
        pythia.readString("MultipartonInteractions:pT0Ref = 1.41");
        pythia.readString("MultipartonInteractions:coreRadius = 0.7634");
        pythia.readString("MultipartonInteractions:coreFraction = 0.63");
        pythia.readString("ColourReconnection:range = 5.176");
        pythia.readString("SigmaTotal:zeroAXB = off");
        pythia.readString("SpaceShower:rapidityOrder = on");
        pythia.readString("SpaceShower:alphaSorder = 2");
        pythia.readString("SpaceShower:alphaSvalue = 0.118");
        pythia.readString("SigmaProcess:alphaSorder = 2");
        pythia.readString("SigmaProcess:alphaSvalue = 0.118");
        pythia.readString("MultipartonInteractions:alphaSorder = 2");
        pythia.readString("MultipartonInteractions:alphaSvalue = 0.118");
        pythia.readString("TimeShower:alphaSorder = 2");
        pythia.readString("TimeShower:alphaSvalue = 0.118");
    } else {
        std::cerr << " !!! choose one: Monash, CUETP8M1, CR0, CR2, CP5 !!!" << std::endl;
        return 1;
    }

    if (!pythia.init()) {
        std::cerr << " !!! Pythia initialization failed !!!" << std::endl;
        return 1;
    }

    // Initialize EvtGen if enabled.
    EvtGenDecays* evtgen = nullptr;
    if (useEvtGen) {
        const std::string evtgenDir = resolveEvtGenDir();
        if (evtgenDir.empty()) {
            std::cerr << " !!! EvtGen data directory not found: set EVTGEN_ROOT (the directory with"
                      << " DECAY.DEC and evt.pdl) or activate the conda env. !!!" << std::endl;
            return 1;
        }
        const std::string decayFile = evtgenDir + "/DECAY.DEC";
        const std::string pdlFile = evtgenDir + "/evt.pdl";
        if (!checkFileReadable(decayFile) || !checkFileReadable(pdlFile)) {
            std::cerr << " !!! EvtGen data files not found in: " << evtgenDir
                      << " (expected DECAY.DEC and evt.pdl). Set EVTGEN_ROOT or activate the conda env. !!!"
                      << std::endl;
            return 1;
        }
        std::cout << " -- EvtGen files: " << decayFile << " , " << pdlFile << std::endl;
        evtgen = new EvtGenDecays(&pythia, decayFile, pdlFile);
        evtgen->decay();  // Initialize mayDecay=false in Pythia before event 0.
    }

    // Create output ROOT file.
    TFile* outFile = new TFile(filename.c_str(), "RECREATE");
    if (!outFile || outFile->IsZombie()) {
        std::cerr << " !!! Failed to create output ROOT file: " << filename << std::endl;
        if (evtgen) delete evtgen;
        return 1;
    }

    // TTree branch variables.
    Int_t b_pid1 = 0;
    Int_t b_pid2 = 0;
    Float_t b_pt1 = 0.0f;
    Float_t b_pt2 = 0.0f;
    Float_t b_y1 = 0.0f;
    Float_t b_y2 = 0.0f;
    Float_t b_eta1 = 0.0f;
    Float_t b_eta2 = 0.0f;
    Float_t b_phi1 = 0.0f;
    Float_t b_phi2 = 0.0f;
    Float_t b_delta_phi = 0.0f;
    Float_t b_delta_y = 0.0f;
    Float_t b_xT = 0.0f;
    Float_t b_pt_pair = 0.0f;
    Float_t b_m_pair = 0.0f;
    Bool_t b_is_OS = kFALSE;
    Bool_t b_chadr_decay1 = kFALSE;
    Bool_t b_chadr_decay2 = kFALSE;
    Bool_t b_bhadr_decay1 = kFALSE;
    Bool_t b_bhadr_decay2 = kFALSE;
    Int_t b_category = 0;
    Int_t b_parton_sys1 = -1;
    Int_t b_parton_sys2 = -1;
    Bool_t b_same_hard_scattering = kFALSE;
    Int_t b_nD0 = 0;
    Int_t b_nCh = 0;
    Int_t b_ievt = 0;

    TTree* ddbar = new TTree("ddbar", "D0-D0bar pair kinematics and production categories");
    ddbar->Branch("pid1", &b_pid1, "pid1/I");
    ddbar->Branch("pid2", &b_pid2, "pid2/I");
    ddbar->Branch("pt1", &b_pt1, "pt1/F");
    ddbar->Branch("pt2", &b_pt2, "pt2/F");
    ddbar->Branch("y1", &b_y1, "y1/F");
    ddbar->Branch("y2", &b_y2, "y2/F");
    ddbar->Branch("eta1", &b_eta1, "eta1/F");
    ddbar->Branch("eta2", &b_eta2, "eta2/F");
    ddbar->Branch("phi1", &b_phi1, "phi1/F");
    ddbar->Branch("phi2", &b_phi2, "phi2/F");
    ddbar->Branch("delta_phi", &b_delta_phi, "delta_phi/F");
    ddbar->Branch("delta_y", &b_delta_y, "delta_y/F");
    ddbar->Branch("xT", &b_xT, "xT/F");
    ddbar->Branch("pt_pair", &b_pt_pair, "pt_pair/F");
    ddbar->Branch("m_pair", &b_m_pair, "m_pair/F");
    ddbar->Branch("is_OS", &b_is_OS, "is_OS/O");
    ddbar->Branch("chadr_decay1", &b_chadr_decay1, "chadr_decay1/O");
    ddbar->Branch("chadr_decay2", &b_chadr_decay2, "chadr_decay2/O");
    ddbar->Branch("bhadr_decay1", &b_bhadr_decay1, "bhadr_decay1/O");
    ddbar->Branch("bhadr_decay2", &b_bhadr_decay2, "bhadr_decay2/O");
    ddbar->Branch("category", &b_category, "category/I");
    ddbar->Branch("parton_sys1", &b_parton_sys1, "parton_sys1/I");
    ddbar->Branch("parton_sys2", &b_parton_sys2, "parton_sys2/I");
    ddbar->Branch("same_hard_scattering", &b_same_hard_scattering, "same_hard_scattering/O");
    ddbar->Branch("nD0", &b_nD0, "nD0/I");
    ddbar->Branch("nCh", &b_nCh, "nCh/I");
    ddbar->Branch("ievt", &b_ievt, "ievt/I");

    // Begin event loop.
    Long64_t nNextFailed = 0;  // pythia.next() failures (event skipped; normalization uses nAccepted)
    for (int iEvent = 0; iEvent < nevt; ++iEvent) {
        if (!pythia.next()) {
            ++nNextFailed;
            continue;
        }

        if (useEvtGen) {
            evtgen->decay();
        }

        // Charged final-state multiplicity.
        int nCh = 0;
        for (int i = 0; i < pythia.event.size(); ++i) {
            if (pythia.event[i].isFinal() && pythia.event[i].isCharged()) {
                ++nCh;
            }
        }

        std::vector<int> D0_indices;
        std::vector<std::vector<std::pair<int, int>>> ancestor_info;
        for (int i = 0; i < pythia.event.size(); ++i) {
            int pid = pythia.event[i].id();
            if (std::abs(pid) == 421) {
                // Skip D0 copies/oscillations that decay into another D0/D0bar.
                if (hasD0Daughter(pythia, i)) continue;

                std::vector<std::pair<int, int>> ancestor_status_index;
                std::unordered_set<int> visited;
                create_ancestor_list(ancestor_status_index, visited, pythia, i);
                ancestor_info.push_back(std::move(ancestor_status_index));
                D0_indices.push_back(i);

                if (debug) {
                    std::cout << " pid: " << pid << " idx: " << i << std::endl;
                    for (std::size_t m = 0; m < ancestor_info.back().size(); ++m) {
                        std::cout << "(" << ancestor_info.back()[m].first << "|"
                                  << ancestor_info.back()[m].second << ") ";
                    }
                    std::cout << std::endl;
                }
            }
        }

        if (D0_indices.size() < 2) continue;

        if (debug) {
            std::cout << " nD0: " << D0_indices.size() << std::endl;
            pythia.event.list(false, false);
        }

        // Heavier-charm / b-hadron ancestry flags from the full ancestor lists. Computed
        // before the classification because they drive the non-prompt guard below.
        std::vector<std::pair<bool, bool>> is_cb_hadr_decay;
        is_cb_hadr_decay.reserve(D0_indices.size());
        for (std::size_t i = 0; i < D0_indices.size(); ++i) {
            is_cb_hadr_decay.push_back(is_C_B_hadron_decay(ancestor_info[i], pythia));
        }

        // Restrict parton-system lookup and production-vertex classification to each
        // D0's own charm-quark chain (full ancestor lists are kept for c/b-hadron flags).
        // Non-prompt guard: B -> D0 X is an explicit hadron decay, so no charm quark of the
        // D0's own lies between it and the b hadron; the first same-flavour c in its ancestry
        // belongs to an unrelated string/shower. A b-hadron-descended D0 therefore gets an
        // empty chain and parton_sys = -1, i.e. category 0. category, parton_sys1/2 and
        // same_hard_scattering are defined for prompt D0s only.
        std::vector<std::vector<std::pair<int, int>>> charm_chains;
        charm_chains.reserve(D0_indices.size());
        std::vector<int> parton_systems;
        parton_systems.reserve(D0_indices.size());
        for (std::size_t i = 0; i < D0_indices.size(); ++i) {
            if (is_cb_hadr_decay[i].second) {
                charm_chains.emplace_back();
                parton_systems.push_back(-1);
                continue;
            }
            const int target_q = (pythia.event[D0_indices[i]].id() > 0) ? 4 : -4;
            charm_chains.push_back(buildOwnCharmChain(ancestor_info[i], target_q, pythia));
            parton_systems.push_back(findPartonSystem(charm_chains.back(), target_q, pythia));
        }

        // Categorize all D0-D0bar pairs.
        auto category_list = production_category(charm_chains, D0_indices, parton_systems, pythia);

        for (std::size_t i = 0; i < D0_indices.size() - 1; ++i) {
            for (std::size_t j = i + 1; j < D0_indices.size(); ++j) {
                int m = D0_indices[i];
                int n = D0_indices[j];

                auto it = std::find_if(
                    category_list.begin(),
                    category_list.end(),
                    [&m, &n](const std::tuple<int, int, int>& element) {
                        return std::get<1>(element) == m && std::get<2>(element) == n;
                    }
                );

                int category = 0;
                if (it != category_list.end()) {
                    category = std::get<0>(*it);
                } else {
                    std::cerr << " !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!\n"
                              << " !!!!! No category found for D0 index1=" << m
                              << " D0 index2=" << n << ". Stop the run !!!!!\n"
                              << " !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!"
                              << std::endl;
                    delete outFile;
                    if (evtgen) delete evtgen;
                    return 1;
                }

                // Order pair so particle 1 is leading (pt1 >= pt2).
                std::size_t idx_lead = i;
                std::size_t idx_sub = j;
                int ev_lead = m;
                int ev_sub = n;
                if (pythia.event[n].pT() > pythia.event[m].pT()) {
                    idx_lead = j;
                    idx_sub = i;
                    ev_lead = n;
                    ev_sub = m;
                }

                const Particle& p1 = pythia.event[ev_lead];
                const Particle& p2 = pythia.event[ev_sub];

                b_pid1 = p1.id();
                b_pid2 = p2.id();
                b_pt1 = static_cast<Float_t>(p1.pT());
                b_pt2 = static_cast<Float_t>(p2.pT());
                b_y1 = static_cast<Float_t>(p1.y());
                b_y2 = static_cast<Float_t>(p2.y());
                b_eta1 = static_cast<Float_t>(p1.eta());
                b_eta2 = static_cast<Float_t>(p2.eta());
                b_phi1 = static_cast<Float_t>(p1.phi());
                b_phi2 = static_cast<Float_t>(p2.phi());

                Float_t dphi = static_cast<Float_t>(p1.phi() - p2.phi());
                b_delta_phi = transition_phi(dphi);
                b_delta_y = static_cast<Float_t>(std::fabs(p1.y() - p2.y()));
                b_xT = (b_pt1 > 0.0f) ? (b_pt2 / b_pt1) : 0.0f;

                const double px_sum = p1.px() + p2.px();
                const double py_sum = p1.py() + p2.py();
                const double pz_sum = p1.pz() + p2.pz();
                const double e_sum = p1.e() + p2.e();
                b_pt_pair = static_cast<Float_t>(std::hypot(px_sum, py_sum));
                const double m2 = e_sum * e_sum - (px_sum * px_sum + py_sum * py_sum + pz_sum * pz_sum);
                b_m_pair = static_cast<Float_t>(m2 > 0.0 ? std::sqrt(m2) : 0.0);

                b_is_OS = (b_pid1 * b_pid2 < 0) ? kTRUE : kFALSE;
                b_chadr_decay1 = is_cb_hadr_decay[idx_lead].first ? kTRUE : kFALSE;
                b_chadr_decay2 = is_cb_hadr_decay[idx_sub].first ? kTRUE : kFALSE;
                b_bhadr_decay1 = is_cb_hadr_decay[idx_lead].second ? kTRUE : kFALSE;
                b_bhadr_decay2 = is_cb_hadr_decay[idx_sub].second ? kTRUE : kFALSE;

                b_category = category;
                b_parton_sys1 = parton_systems[idx_lead];
                b_parton_sys2 = parton_systems[idx_sub];
                b_same_hard_scattering =
                    (b_parton_sys1 >= 0 && b_parton_sys1 == b_parton_sys2) ? kTRUE : kFALSE;
                b_nD0 = static_cast<Int_t>(D0_indices.size());
                b_nCh = nCh;
                b_ievt = iEvent;

                ddbar->Fill();
            }
        }
    }

    // Statistics on event generation.
    pythia.stat();

    std::cout << " cs: " << pythia.info.sigmaGen()
              << " mb, nAccepted: " << pythia.info.nAccepted() << std::endl;

    // Store hadd-safe run metadata.
    TH1D* hRunInfo = new TH1D("hRunInfo", "Run metadata (hadd-safe)", 4, 0.5, 4.5);
    hRunInfo->GetXaxis()->SetBinLabel(1, "nAccepted");
    hRunInfo->GetXaxis()->SetBinLabel(2, "sigmaGen_mb");
    hRunInfo->GetXaxis()->SetBinLabel(3, "nJobs");
    hRunInfo->GetXaxis()->SetBinLabel(4, "eCM_GeV");
    hRunInfo->SetBinContent(1, static_cast<double>(pythia.info.nAccepted()));
    hRunInfo->SetBinContent(2, pythia.info.sigmaGen());
    hRunInfo->SetBinContent(3, 1.0);
    hRunInfo->SetBinContent(4, eCM);

    // Per-job provenance: exactly one entry per job, so hadd concatenates the job list
    // (seeds, configuration, code version) instead of summing it like hRunInfo.
    Int_t j_seed = seed;
    Long64_t j_nevt = nevt;
    Long64_t j_nTried = pythia.info.nTried();
    Long64_t j_nAccepted = pythia.info.nAccepted();
    Long64_t j_nFailed = nNextFailed;
    Long64_t j_nPairs = ddbar->GetEntries();
    Double_t j_sigmaGen = pythia.info.sigmaGen();
    Double_t j_sigmaErr = pythia.info.sigmaErr();
    Double_t j_eCM = eCM;
    Double_t j_pTHatMin = pTHatMin;
    Bool_t j_useEvtGen = useEvtGen ? kTRUE : kFALSE;
    Double_t j_pythiaVersion = pythia.settings.parm("Pythia:versionNumber");
    char j_process[64];
    char j_tune[64];
    char j_codeVersion[64];
    std::snprintf(j_process, sizeof(j_process), "%s", phys_process.c_str());
    std::snprintf(j_tune, sizeof(j_tune), "%s", tune.c_str());
    std::snprintf(j_codeVersion, sizeof(j_codeVersion), "%s", GIT_VERSION);

    TTree* jobinfo = new TTree("jobinfo", "Per-job configuration and provenance (one entry per job)");
    jobinfo->Branch("seed", &j_seed, "seed/I");
    jobinfo->Branch("nevt", &j_nevt, "nevt/L");
    jobinfo->Branch("nTried", &j_nTried, "nTried/L");
    jobinfo->Branch("nAccepted", &j_nAccepted, "nAccepted/L");
    jobinfo->Branch("nFailed", &j_nFailed, "nFailed/L");
    jobinfo->Branch("nPairs", &j_nPairs, "nPairs/L");
    jobinfo->Branch("sigmaGen_mb", &j_sigmaGen, "sigmaGen_mb/D");
    jobinfo->Branch("sigmaErr_mb", &j_sigmaErr, "sigmaErr_mb/D");
    jobinfo->Branch("eCM_GeV", &j_eCM, "eCM_GeV/D");
    jobinfo->Branch("pTHatMin_GeV", &j_pTHatMin, "pTHatMin_GeV/D");
    jobinfo->Branch("useEvtGen", &j_useEvtGen, "useEvtGen/O");
    jobinfo->Branch("process", j_process, "process/C");
    jobinfo->Branch("tune", j_tune, "tune/C");
    jobinfo->Branch("pythiaVersion", &j_pythiaVersion, "pythiaVersion/D");
    jobinfo->Branch("codeVersion", j_codeVersion, "codeVersion/C");
    // hadd keeps the first file's /C leaf length and truncates longer strings from later files
    // when they are read back (e.g. a "-dirty" codeVersion suffix); pin it to the buffer size.
    jobinfo->GetLeaf("process")->SetLen(static_cast<Int_t>(sizeof(j_process)));
    jobinfo->GetLeaf("tune")->SetLen(static_cast<Int_t>(sizeof(j_tune)));
    jobinfo->GetLeaf("codeVersion")->SetLen(static_cast<Int_t>(sizeof(j_codeVersion)));
    jobinfo->Fill();

    outFile->cd();
    const Int_t w1 = ddbar->Write("", TObject::kOverwrite);
    const Int_t w2 = hRunInfo->Write("", TObject::kOverwrite);
    const Int_t w3 = jobinfo->Write("", TObject::kOverwrite);
    const bool writeErr =
        (w1 <= 0 || w2 <= 0 || w3 <= 0 || outFile->TestBit(TFile::kWriteError) || outFile->IsZombie());
    outFile->Close();
    const bool closeErr = outFile->TestBit(TFile::kWriteError);
    delete outFile;

    if (evtgen) delete evtgen;
    if (writeErr || closeErr) {
        std::cerr << " !!! Error writing output ROOT file (disk full or I/O error): " << filename << std::endl;
        return 1;
    }
    return 0;
}

// Check if any ancestor is a heavier charm hadron or a bottom hadron.
std::pair<bool, bool> is_C_B_hadron_decay(
    const std::vector<std::pair<int, int>>& ancestor_list,
    const Pythia& pythia
) {
    bool is_Bhadron_decay = false;
    bool is_Chadron_decay = false;
    for (const auto& entry : ancestor_list) {
        int idx = entry.first;
        if (idx <= 0 || idx >= pythia.event.size()) continue;
        int pid = pythia.event[idx].id();
        if (isBHadron(pid)) is_Bhadron_decay = true;
        if (isCHadron(pid)) is_Chadron_decay = true;
    }
    return std::make_pair(is_Chadron_decay, is_Bhadron_decay);
}

// Collect unique ancestor indices (excluding beam-level idx <= 0) and statuses in BFS order.
void create_ancestor_list(
    std::vector<std::pair<int, int>>& ancestor_status_index,
    std::unordered_set<int>& visited,
    const Pythia& pythia,
    int idx_D0
) {
    std::queue<int> q;
    q.push(idx_D0);
    while (!q.empty()) {
        int cur = q.front();
        q.pop();
        const auto mothers = pythia.event[cur].motherList();
        for (int midx : mothers) {
            if (midx <= 0 || midx >= pythia.event.size()) continue;
            if (!visited.insert(midx).second) continue;
            int status = pythia.event[midx].status();
            ancestor_status_index.push_back(std::make_pair(midx, status));
            q.push(midx);
        }
    }
}

// Categorize all pairs of D0/D0bar in the event (ancestor_info = own charm-quark chains).
std::vector<std::tuple<int, int, int>> production_category(
    const std::vector<std::vector<std::pair<int, int>>>& ancestor_info,
    const std::vector<int>& D0_indices,
    const std::vector<int>& parton_systems,
    const Pythia& pythia
) {
    std::vector<std::tuple<int, int, int>> result;
    if (ancestor_info.size() < 2) return result;

    for (std::size_t i = 0; i < ancestor_info.size() - 1; ++i) {
        for (std::size_t j = i + 1; j < ancestor_info.size(); ++j) {
            int category = classifier(
                D0_indices[i], D0_indices[j],
                parton_systems[i], parton_systems[j],
                ancestor_info[i], ancestor_info[j], pythia
            );
            result.push_back(std::make_tuple(category, D0_indices[i], D0_indices[j]));
        }
    }
    return result;
}

// Classify a pair into:
//   0: Uncorrelated (different ccbar pairs, different MPI scatterings, or same-sign)
//   1: Flavor Creation (FCR)
//   2: Flavor Excitation (FEX)
//   3: Gluon Splitting (GSP)
int classifier(
    int idx1,
    int idx2,
    int sys1,
    int sys2,
    const std::vector<std::pair<int, int>>& ancestor1,
    const std::vector<std::pair<int, int>>& ancestor2,
    const Pythia& pythia
) {
    const int q1 = (pythia.event[idx1].id() > 0) ? 4 : -4;
    const int q2 = (pythia.event[idx2].id() > 0) ? 4 : -4;
    if (q1 == q2) {
        return 0;
    }
    if (sys1 >= 0 && sys2 >= 0 && sys1 != sys2) {
        return 0;
    }

    const auto origins1 = findCharmProductionVertices(ancestor1, q1, pythia);
    const auto origins2 = findCharmProductionVertices(ancestor2, q2, pythia);
    if (origins1.empty() || origins2.empty()) {
        return 0;
    }

    int best_category = 0;
    for (const auto& o1 : origins1) {
        for (const auto& o2 : origins2) {
            bool shared_mother = false;
            for (int m1 : o1.direct_mothers) {
                if (std::find(o2.direct_mothers.begin(), o2.direct_mothers.end(), m1) != o2.direct_mothers.end()) {
                    shared_mother = true;
                    break;
                }
            }
            if (!shared_mother) continue;

            int candidate = 0;
            if (o1.from_hard && o2.from_hard) {
                candidate = 1;  // FCR
            } else if (o1.from_hard != o2.from_hard) {
                candidate = 2;  // FEX
            } else {
                candidate = 3;  // GSP
            }

            if (best_category == 0 || candidate < best_category) {
                best_category = candidate;
            }
        }
    }

    return best_category;
}
