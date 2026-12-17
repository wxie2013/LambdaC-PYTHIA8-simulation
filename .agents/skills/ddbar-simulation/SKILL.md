---
name: ddbar-simulation
description: >-
  Build, configure, locally test, and submit Slurm jobs for the PYTHIA8 + EvtGen
  D0-D0bar simulation (DDbar.C), and merge outputs with hadd. Use when compiling
  DDbar, running local or cluster simulations, or debugging EvtGen/PYTHIA8 setup.
---

# D0-D0bar PYTHIA8 Simulation Workflow

## 1. Build `DDbar`
Run inside WSL Ubuntu-26.04 with the `brian2` conda environment active:

```bash
cd ~/LambdaC-PYTHIA8-simulation
make clean && make DDbar
```

Verify `./DDbar` exists and prints usage when invoked with no arguments.

## 2. Run a Local Smoke Test
Fast $c\bar{c}$-enriched test (10k events, $\sqrt{s} = 5.36\text{ TeV}$):

```bash
./DDbar test_ccbar.root 10000 1 false HardQCD_ccbar Monash false 5360
```

Minimum-bias `CP5` test (50k events; avoid `CR2` with SoftQCD on PYTHIA 8.312, it segfaults):

```bash
./DDbar test_soft.root 50000 2 false SoftQCD_Nondiff_ON CP5 false 5360
```

EvtGen decay test (requires `EVTGEN_ROOT` or `$CONDA_PREFIX/share/EvtGen`):

```bash
./DDbar test_evtgen.root 500 3 true HardQCD_ccbar CP5 false 5360
```

## 3. Submit Production Slurm Jobs
1. Always validate generated `.sub` scripts first with `--dry-run`:
   ```bash
   python3 slum_sub_ddbar.py --dry-run --njobs 2 --base-dir /tmp/test_ddbar_sub
   ```
   Confirm the command inside `job0.sub` passes all 9 arguments (`outfile nevt seed useEvtGen phys_proc tune debug eCM pTHatMin`).
2. Launch production jobs (example: 1000 jobs × 1M events):
   ```bash
   python3 slum_sub_ddbar.py --njobs 1000 --nevt 1000000 \
       --base-dir /scratch/bell/wxie/ddbar \
       --process SoftQCD_Nondiff_ON --tune CP5 --evtgen false --ecm 5360
   ```

## 4. Merge & Verify Output Integrity
Merge Slurm job outputs:

```bash
hadd -f /scratch/bell/wxie/ddbar/tot.root /scratch/bell/wxie/ddbar/job*.root
```

Check `ddbar` tree and `hRunInfo` metadata:

```bash
root -l -b -q '
  TFile f("test_soft.root");
  auto *t = (TTree*)f.Get("ddbar");
  auto *h = (TH1D*)f.Get("hRunInfo");
  cout << "Entries=" << t->GetEntries()
       << " nAccepted=" << h->GetBinContent(1)
       << " sigmaGen_mb=" << h->GetBinContent(2)/h->GetBinContent(3)
       << " eCM=" << h->GetBinContent(4)/h->GetBinContent(3) << endl;
'
```
