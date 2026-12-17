---
name: ddbar-simulation
description: >-
  Build, configure, locally test, and submit Slurm jobs for the PYTHIA8 + EvtGen
  D0-D0bar simulation (DDbar.C), and merge outputs with hadd. Use when compiling
  DDbar, running local or cluster simulations, or debugging EvtGen/PYTHIA8 setup.
---

# D0-D0bar PYTHIA8 Simulation Workflow

## 1. Build `DDbar`
Run inside WSL Ubuntu-26.04 with the `brian2` conda environment active (`CONDA_PREFIX` set;
`root-config` on `PATH`):

```bash
cd ~/LambdaC-PYTHIA8-simulation
make clean && make DDbar      # expect 0 compiler warnings
./DDbar                       # prints usage and exits 1
```

The binary records the git commit (short hash of HEAD, with `-dirty` if `DDbar.C` differs from
HEAD) as `codeVersion` in every output file; `.DDbar.version` triggers an automatic rebuild
whenever `codeVersion` changes (e.g. right after `git commit`).

## 2. Run Local Smoke Tests
Write test outputs to `/tmp` (never into `output/`). CLI:
`./DDbar outfile nevt seed useEvtGen phys_proc tune debug [eCM_GeV=5360] [pTHatMin_GeV=0]`.
Bad values (non-numeric counts, `debug` not `true`/`false`, unknown tune/process,
`HardQCD_ON` with `pTHatMin < 1`) are all reported, then usage is printed and it exits 1.

```bash
./DDbar /tmp/test_ccbar.root 10000 1 false HardQCD_ccbar CP5 false 5360       # FCR-dominated
./DDbar /tmp/test_soft.root  50000 2 false SoftQCD_Nondiff_ON CP5 false 5360  # all 4 categories
./DDbar /tmp/test_hard.root  10000 3 false HardQCD_ON CP5 false 5360 10       # needs pTHatMin >= 1
./DDbar /tmp/test_evtgen.root 5000 4 true HardQCD_ccbar CP5 false 5360        # EvtGen linkage
```

EvtGen needs `EVTGEN_ROOT` or `$CONDA_PREFIX/share/EvtGen` (with `DECAY.DEC` and `evt.pdl`);
the job stops with an explicit error otherwise.

Check each file against the `AGENTS.md` invariants (ACLiC artifacts are git-ignored):

```bash
root -l -b -q 'check_DDbar_invariants.C+("/tmp/test_soft.root")'   # last line: ALL INVARIANTS OK
```

> [!WARNING]
> `CR0` and `CR2` (`ColourReconnection:mode = 1` with junctions) crash inside `pythia.next()`
> with PYTHIA 8.312 (infinite recursion in `ColourReconnection::addJunctionIndices`; about once
> per 30k SoftQCD events). A crashed job exits with 139 and leaves an unreadable 240-byte ROOT
> file. Use `CP5`/`Monash`/`CUETP8M1`, or keep CR jobs short and merge with `hadd -k`.

## 3. Run Locally in Parallel

```bash
./run_DDbar_parallel.sh [N_JOBS] [NEVT_PER_JOB] [PHYS_PROC] [TUNE] [ECM] [USE_EVTGEN] [PTHAT_MIN] [SEED_OFFSET]
OUT_DIR=/tmp/ddbar_par ./run_DDbar_parallel.sh 4 2000 HardQCD_ccbar CP5   # quick test
```

- Seeds are `SEED_OFFSET+1 ... SEED_OFFSET+N_JOBS`. To add statistics to a sample, use a new
  `SEED_OFFSET` (previous offset + previous `N_JOBS`); identical seeds reproduce identical events.
- The merged file name encodes the full configuration
  (`ddbar_<proc>_<tune>_<eCM>GeV[_pTHatMin<X>][_EvtGen]_<N>x<NEVT>_seed<first>.root`). An existing
  file is never overwritten unless `FORCE=1`. Per-job logs stay in `${OUT_DIR}/logs/<tag>/`.

## 4. Submit Slurm Jobs
1. Dry-run first (writes job scripts, submits nothing):
   ```bash
   python3 slum_sub_ddbar.py --dry-run --njobs 2 --base-dir /tmp/test_ddbar_sub
   ```
   Check `<base>/<tag>/job_file/job_1.sub` (tag = `<process>_<tune>_<eCM>GeV[_pTHatMin<X>][_EvtGen]`):
   - the `DDbar` line passes all 9 arguments (`outfile nevt seed useEvtGen phys_proc tune debug eCM pTHatMin`);
   - the environment lines export `CONDA_PREFIX`, `PATH`, `LD_LIBRARY_PATH`, `PYTHIA8DATA` and
     `EVTGEN_ROOT` from the env `DDbar` was built against (`--env-prefix`, default `$CONDA_PREFIX`);
   - `#SBATCH --mem=1G` (measured max RSS 0.36 GB, 0.39 GB with EvtGen) and the log/err paths.
2. Run one real short job in a **separate** base directory, then inspect it:
   ```bash
   python3 slum_sub_ddbar.py --njobs 1 --nevt 10000 --base-dir /scratch/bell/wxie/ddbar_test
   sacct -j <jobid> --format=JobID,State,ExitCode,Elapsed,MaxRSS
   root -l -b -q 'check_DDbar_invariants.C+("/scratch/bell/wxie/ddbar_test/SoftQCD_CP5_5360GeV/job_1.root")'
   ```
3. Launch production (example: 1000 jobs x 1M events):
   ```bash
   python3 slum_sub_ddbar.py --njobs 1000 --nevt 1000000 \
       --base-dir /scratch/bell/wxie/ddbar \
       --process SoftQCD_Nondiff_ON --tune CP5 --evtgen false --ecm 5360
   ```
   - Seeds that already have output are refused unless `--force`. To add statistics, use
     `--seed-offset 1000` (previous offset + previous `--njobs`); never reuse seeds.
   - `--cmssw-dir <area>` optionally sources a CMSSW runtime before the conda env.

## 5. Merge & Verify Output Integrity

```bash
hadd <merged>.root /scratch/bell/wxie/ddbar/SoftQCD_CP5_5360GeV/job_*.root   # add -k for CR0/CR2
root -l -b -q 'check_DDbar_invariants.C+("<merged>.root")'
```

Each file holds `TTree ddbar` (pairs), `TH1D hRunInfo` (bins `nAccepted`, `sigmaGen_mb`,
`nJobs`, `eCM_GeV`; summed by `hadd`, so divide bins 2 and 4 by bin 3) and `TTree jobinfo`
(one entry per job: `seed`, `nevt`, `nTried`, `nAccepted`, `nFailed`, `nPairs`, `sigmaGen_mb`,
`sigmaErr_mb`, `eCM_GeV`, `pTHatMin_GeV`, `useEvtGen`, `process`, `tune`, `pythiaVersion`,
`codeVersion`). The checker verifies the pair invariants, the non-prompt guard, unique seeds, a
single configuration, and `jobinfo` sums equal to `hRunInfo` and to the `ddbar` entries.
Files written before the non-prompt guard fail only its two checks; files without `jobinfo`
skip the job checks. To list the jobs:

```bash
root -l -b -q -e 'TFile f("<merged>.root"); ((TTree*)f.Get("jobinfo"))->Scan("seed:nAccepted:nFailed:sigmaGen_mb:tune:codeVersion","","colsize=18");'
```
