#include <cerrno>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <limits>
#include <queue>
#include <string>
#include <unordered_set>

// Header file to access Pythia 8 program elements.
#include "Pythia8/Pythia.h"
#include "Pythia8Plugins/EvtGen.h"

// ROOT, for histogramming and saving file (no TApplication / X11 dependency for batch/Slurm).
#include "TFile.h"
#include "TNtuple.h"

bool debug = false;

using namespace Pythia8;

namespace {

constexpr double kDefaultECM = 5020.0;  // default pp sqrt(s) = 5.02 TeV [GeV]
constexpr long long kMaxSeed = 900000000LL;  // PYTHIA Random:seed limit (0 = time-based, not reproducible)

bool parseDouble(const char* str, double& value) {
  if (str == nullptr || str[0] == '\0') return false;
  errno = 0;
  char* end = nullptr;
  const double parsed = std::strtod(str, &end);
  if (end == str || *end != '\0' || errno == ERANGE || !std::isfinite(parsed)) return false;
  value = parsed;
  return true;
}

// Parse a finite number > 0; the whole string must be numeric.
bool parsePositiveDouble(const char* str, double& value) {
  double parsed = 0.0;
  if (!parseDouble(str, parsed) || parsed <= 0.0) return false;
  value = parsed;
  return true;
}

// Strict integral count in [minVal, maxVal]; accepts integral scientific notation such as "1e6".
bool parseCount(const char* str, long long minVal, long long maxVal, long long& out) {
  double val = 0.0;
  if (!parseDouble(str, val) || val != std::floor(val)) return false;
  if (val < static_cast<double>(minVal) || val > static_cast<double>(maxVal)) return false;
  out = static_cast<long long>(val);
  return true;
}

bool parseBoolFlag(const string& val, bool& out) {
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

string formatDouble(double val) {
  char buf[64];
  std::snprintf(buf, sizeof(buf), "%.17g", val);
  return string(buf);
}

bool checkFileReadable(const string& path) {
  std::ifstream ifs(path.c_str());
  return ifs.good();
}

// EvtGen data directory: $EVTGEN_ROOT if set, else $CONDA_PREFIX/share/EvtGen if it has
// DECAY.DEC, else the env the binary was built against (BUILD_ENV_PREFIX, set by the Makefile).
string resolveEvtGenDir() {
  const char* envEvtGen = std::getenv("EVTGEN_ROOT");
  if (envEvtGen && envEvtGen[0] != '\0') return string(envEvtGen);
  string condaDir;
  const char* envConda = std::getenv("CONDA_PREFIX");
  if (envConda && envConda[0] != '\0') {
    condaDir = string(envConda) + "/share/EvtGen";
    if (checkFileReadable(condaDir + "/DECAY.DEC")) return condaDir;
  }
#ifdef BUILD_ENV_PREFIX
  const string buildPrefix = BUILD_ENV_PREFIX;
  if (!buildPrefix.empty()) return buildPrefix + "/share/EvtGen";
#endif
  return condaDir;  // possibly empty or incomplete; the caller checks the files
}

// Check PDG ID for diquarks (1000 < |pid| < 10000 with 2nd digit from right == 0).
bool isDiquark(int apid) {
  return (apid > 1000 && apid < 10000 && (apid / 10) % 10 == 0);
}

// Check PDG ID for bottom hadrons (exclude bottom diquarks 5x0x). Same logic as DDbar.C.
bool isBHadron(int pid) {
  int apid = std::abs(pid);
  if (apid <= 100 || isDiquark(apid)) return false;
  bool mesonB = ((apid < 1000 || apid >= 10000) && (apid / 100) % 10 == 5);
  bool baryonB = ((apid / 1000) % 10 == 5);
  return mesonB || baryonB;
}

// Index of the closest b-hadron ancestor of particle idx, or -1 if there is none.
// Breadth-first walk over all mothers (visited set, beam-level indices <= 0 skipped), so
// that chains such as B -> D* -> D0 or B -> Sigma_c -> Lambda_c are tagged as well.
int closestBHadronAncestor(const Pythia& py, int idx) {
  std::queue<int> todo;
  std::unordered_set<int> visited;
  todo.push(idx);
  while (!todo.empty()) {
    const int cur = todo.front();
    todo.pop();
    for (int midx : py.event[cur].motherList()) {
      if (midx <= 0 || midx >= py.event.size()) continue;
      if (!visited.insert(midx).second) continue;
      if (isBHadron(py.event[midx].id())) return midx;
      todo.push(midx);
    }
  }
  return -1;
}

bool hasSameSpeciesDaughter(const Pythia& py, int idx, int apid) {
  for (int didx : py.event[idx].daughterList()) {
    if (didx > 0 && didx < py.event.size() && std::abs(py.event[didx].id()) == apid) {
      return true;
    }
  }
  return false;
}

} // namespace

bool daughter_is_not_Bhadron(const Pythia& py, int idx);

int main(int argc, char* argv[]) {

  // Check arguments.
  if (argc < 7 || argc > 8) {
    cerr << " Unexpected number of command-line arguments. \n You are"
      << " expected to provide the arguments \n"
      << " 1. output file name \n"
      << " 2. number of events to generate \n"
      << " 3. random number seed \n"
      << " 4. Flag to use EvtGen (true or false) \n"
      << " 5. phys_process (HardQCD_ON, SoftQCD_Nondiff_ON)\n"
      << " 6. tune (Monash, CUETP8M1, CR0, CR2)\n"
      << " 7. [optional] eCM = sqrt(s) in GeV (default: 5020)\n"
      << " Program stopped. " << endl;
    return 1;
  }
  const string filename = argv[1];
  if (filename.empty()) {
    cerr << " !!! Invalid output file name (empty). Program stopped. !!!" << endl;
    return 1;
  }
  long long nevtVal = 0;
  if (!parseCount(argv[2], 1, std::numeric_limits<int>::max(), nevtVal)) {
    cerr << " !!! Invalid nevt '" << argv[2]
         << "': expected an integer in [1, 2147483647] (1e6 notation accepted). Program stopped. !!!" << endl;
    return 1;
  }
  long long seedVal = 0;
  if (!parseCount(argv[3], 1, kMaxSeed, seedVal)) {
    cerr << " !!! Invalid seed '" << argv[3]
         << "': expected an integer in [1, 900000000]. Program stopped. !!!" << endl;
    return 1;
  }
  bool useEvtGen = false;
  if (!parseBoolFlag(argv[4], useEvtGen)) {
    cerr << " !!! Invalid useEvtGen '" << argv[4]
         << "': expected true/false/1/0. Program stopped. !!!" << endl;
    return 1;
  }
  const int nevt = static_cast<int>(nevtVal);
  const int seed = static_cast<int>(seedVal);
  string phys_process = argv[5];
  string tune = argv[6];
  double eCM = kDefaultECM;
  if (argc == 8 && !parsePositiveDouble(argv[7], eCM)) {
    cerr << " !!! Invalid eCM '" << argv[7] << "': expected a positive number in GeV"
         << " (e.g. 5020). Program stopped. !!!" << endl;
    return 1;
  }

  cout<<"outfile: "<<filename<<" nevt: "<<nevt<<" seed: "<<seed
      <<" useEvtGen: "<<(useEvtGen ? "true" : "false")<<" phys_process: "<<phys_process
      <<" tune: "<<tune<<" eCM: "<<eCM<<" GeV"<<endl;

  if(useEvtGen) {
    cout<<"==============================================="<<endl;
    cout<<"==        using EvtGen to decay              =="<<endl;
    cout<<"==============================================="<<endl;
  } else {
    cout<<"==============================================="<<endl;
    cout<<"==        using PYTHIA to decay              =="<<endl;
    cout<<"==============================================="<<endl;
  }

  // Locate the EvtGen decay table and particle list (checked before the slow PYTHIA init).
  string evtgenDecayFile, evtgenPdlFile;
  if (useEvtGen) {
    const string evtgenDir = resolveEvtGenDir();
    evtgenDecayFile = evtgenDir + "/DECAY.DEC";
    evtgenPdlFile = evtgenDir + "/evt.pdl";
    if (evtgenDir.empty() || !checkFileReadable(evtgenDecayFile) || !checkFileReadable(evtgenPdlFile)) {
      cerr << " !!! EvtGen data files DECAY.DEC and evt.pdl not readable in '" << evtgenDir
           << "' (searched $EVTGEN_ROOT, $CONDA_PREFIX/share/EvtGen, build env)."
           << " Set EVTGEN_ROOT or activate the conda env. !!!" << endl;
      return 1;
    }
    cout << " -- EvtGen files: " << evtgenDecayFile << " , " << evtgenPdlFile << endl;
  }

  // Create Pythia instance for pp collisions at sqrt(s) = eCM (default 5.02 TeV),
  // with pTHatMin = 0 GeV.
  Pythia pythia;

  pythia.readString("Random:setSeed = on");
  string set_seed = "Random:seed =" + std::to_string(seed);
  pythia.readString(set_seed.c_str());

  pythia.readString("PhaseSpace:pTHatMin = 0.");
  pythia.readString("Beams:eCM = " + formatDouble(eCM));

  if(phys_process=="HardQCD_ON") {

    cout<<" -- HardQCD:all = on ---"<<endl;
    pythia.readString("HardQCD:all = on");

  } else if(phys_process=="SoftQCD_Nondiff_ON") {

    cout<<" -- SoftQCD:nonDiffractive = ON ---"<<endl;
    pythia.readString("SoftQCD:nonDiffractive = on"); // shouldn't use HardQCD:all= on, which is only valid at high pT, e.g. pT > ~10 GeV/c

  } else {
    cout<<" !!! choose one: HardQCD_ON  or SoftQCD_Nondiff_ON !!!"<<endl;
    return 1;
  }

  // pythia tune
  if(tune == "Monash") {

    cout<<" -- Monash tune --"<<endl;
    pythia.readString("Tune:ee 7");
    pythia.readString("Tune:pp 14");

  } else if (tune == "CUETP8M1") {

    cout<<" -- CUETP8M1 tune --"<<endl;
    pythia.readString("Tune:pp 18");

  } else if (tune =="CR0") {

    cout<<" -- Color reconnection tune (CR) mode0 ---"<<endl;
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

  } else if (tune =="CR2") {

    cout<<" -- Color reconnection tune (CR) mode2 ---"<<endl;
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
  } else {
    cout<<"!!! choose one: Monash, CUETP8M1, CR0, CR2 !!!"<<endl;
    return 1;
  }

  if (!pythia.init()) {
    cerr << " !!! Pythia initialization failed. Program stopped. !!!" << endl;
    return 1;
  }

  // Initialize EvtGen. The first decay() call makes the particles EvtGen handles stable
  // in PYTHIA (mayDecay = false); call it here so that event 0 also uses EvtGen decays.
  EvtGenDecays *evtgen = 0;
  if (useEvtGen) {
    evtgen = new EvtGenDecays(&pythia, evtgenDecayFile, evtgenPdlFile);
    evtgen->decay();
  }

  // Create file on which histogram(s) can be saved.
  TFile* outFile = new TFile(filename.c_str(), "RECREATE");
  if (!outFile || outFile->IsZombie()) {
    cerr << " !!! Failed to create output ROOT file: " << filename << " !!!" << endl;
    if (evtgen) delete evtgen;
    return 1;
  }

  // Book histogram.
  TNtuple* Lc = new TNtuple("Lc", "inclusive Lc", "m:pt:y:nch");
  TNtuple* B2Lc = new TNtuple("B2Lc", "B->Lc", "m:pt:y:nch:mpt:my:mid");
  TNtuple* D0 = new TNtuple("D0", "inclusive D0", "m:pt:y:nch:pt1:pt2:id1:id2:n_dau");
  TNtuple* B2D0 = new TNtuple("B2D0", "B->D0", "m:pt:y:nch:mpt:my:mid");
  TNtuple* B = new TNtuple("B", "all B hadrons", "m:pt:y:id:nch");

  // Begin event loop. Generate event; skip if generation aborted.
  for (int iEvent = 0; iEvent < nevt; ++iEvent) {
    if (!pythia.next()) continue;

    if(useEvtGen)
      evtgen->decay();

    // charged multiplicity
    int    nCh   = 0;
    for (int i = 0; i < pythia.event.size(); ++i) {
      if (pythia.event[i].isFinal() && pythia.event[i].isCharged()) 
        ++nCh;
    }

    for (int i = 0; i < pythia.event.size(); ++i) {
      int pid = pythia.event[i].id();
      if (abs(pid) == 4122) {//.. Lc
        if (hasSameSpeciesDaughter(pythia, i, 4122)) continue;

        // inclusive Lc
        Lc->Fill(pythia.event[i].m(), pythia.event[i].pT(), pythia.event[i].y(), nCh);

        // B->Lc: any b-hadron ancestor (e.g. also B -> Sigma_c -> Lc).
        // mpt, my, mid = pT, y, pid of the closest b-hadron ancestor.
        int midx = closestBHadronAncestor(pythia, i);  // b-hadron index
        if(midx > 0) {
          int mpid = pythia.event[midx].id();  // b-hadron pid
          float mpt = pythia.event[midx].pT();  // b-hadron pT
          float my = pythia.event[midx].y();  // b-hadron y

          B2Lc->Fill(pythia.event[i].m(), pythia.event[i].pT(), pythia.event[i].y(), nCh, mpt, my, mpid);
        }
      } else if(isBHadron(pid)) { // inc B-hadron (last b hadron of each decay chain)
        if(debug) cout<<"0___ pid: "<<pid<<endl;
        if(daughter_is_not_Bhadron(pythia, i))
          B->Fill(pythia.event[i].m(), pythia.event[i].pT(), pythia.event[i].y(), pid, nCh);
      } else if (abs(pid) == 421) {//.. D0
        if (hasSameSpeciesDaughter(pythia, i, 421)) continue;

        // inclusive D0
        int dau_index1 = pythia.event[i].daughter1();
        int dau_index2 = pythia.event[i].daughter2();
        const bool ok1 = (dau_index1 > 0 && dau_index1 < pythia.event.size());
        const bool ok2 = (dau_index2 > 0 && dau_index2 < pythia.event.size());
        float pt1 = ok1 ? pythia.event[dau_index1].pT() : 0.0f;
        float pt2 = ok2 ? pythia.event[dau_index2].pT() : 0.0f;
        float id1 = ok1 ? pythia.event[dau_index1].id() : 0.0f;
        float id2 = ok2 ? pythia.event[dau_index2].id() : 0.0f;
        float n_dau = pythia.event[i].daughterList().size();
        D0->Fill(pythia.event[i].m(), pythia.event[i].pT(), pythia.event[i].y(), nCh, pt1, pt2, id1, id2, n_dau);

        // B->D0: any b-hadron ancestor (e.g. also B -> D* -> D0).
        // mpt, my, mid = pT, y, pid of the closest b-hadron ancestor.
        int midx = closestBHadronAncestor(pythia, i);  // b-hadron index
        if(midx > 0) {
          int mpid = pythia.event[midx].id();  // b-hadron pid
          float mpt = pythia.event[midx].pT();  // b-hadron pT
          float my = pythia.event[midx].y();  // b-hadron y

          B2D0->Fill(pythia.event[i].m(), pythia.event[i].pT(), pythia.event[i].y(), nCh, mpt, my, mpid);
        }
      }
    }
  }

  // Statistics on event generation.
  pythia.stat();

  cout<<" cs: "<<pythia.info.sigmaGen()<<" weight: "<<pythia.info.nAccepted()<<endl;

  outFile->cd();
  const Int_t w1 = Lc->Write("", TObject::kOverwrite);
  const Int_t w2 = B2Lc->Write("", TObject::kOverwrite);
  const Int_t w3 = D0->Write("", TObject::kOverwrite);
  const Int_t w4 = B2D0->Write("", TObject::kOverwrite);
  const Int_t w5 = B->Write("", TObject::kOverwrite);
  const bool writeErr =
      (w1 <= 0 || w2 <= 0 || w3 <= 0 || w4 <= 0 || w5 <= 0 || outFile->TestBit(TFile::kWriteError) || outFile->IsZombie());
  outFile->Close();
  const bool closeErr = outFile->TestBit(TFile::kWriteError);
  delete outFile;

  if(evtgen) delete evtgen;
  if (writeErr || closeErr) {
    cerr << " !!! Error writing output ROOT file (disk full or I/O error): " << filename << " !!!" << endl;
    return 1;
  }
  return 0;
}
// True if no daughter of particle idx is a b hadron (e.g. false for B* -> B gamma).
bool daughter_is_not_Bhadron(const Pythia& py, int idx)
{
  for (int didx : py.event[idx].daughterList()) {
    if (didx <= 0 || didx >= py.event.size()) continue;
    int pid = py.event[didx].id();
    if (isBHadron(pid)) {
      if(debug) cout<<"1__: "<<pid<<endl;
      return false;
    }
  }

  return true;
}
