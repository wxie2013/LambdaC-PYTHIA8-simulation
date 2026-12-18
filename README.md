# LambdaC-PYTHIA8-simulation

PYTHIA8 + EvtGen + ROOT simulation suite for charm hadron studies in proton–proton collisions:

1. **$D^0\bar{D}^0$ Azimuthal ($\Delta\phi$) and Momentum-Balance ($x_T$) Correlations** (`DDbar.C`, `analyze_DDbar.C`) — default $\sqrt{s} = 5.36\text{ TeV}$ (configurable).
2. **$\Lambda_c^+ / D^0$ Prompt Ratio and $B \to \Lambda_c^+$ Feed-down Reweighting** (`LcD0ratio.C`, `cross_B2Lc.C`, `create_weight.C`, `prompt_ratio.C`) — legacy workflow, default $\sqrt{s} = 5.02\text{ TeV}$ (configurable).

---

## Directory Layout

| File / Directory | Purpose |
| :--- | :--- |
| `DDbar.C` | Main PYTHIA8 (+ optional EvtGen) generator for $D^0/\bar{D}^0$ pairs; computes `delta_phi`, `xT`, pair kinematics, prompt/non-prompt flags, and FCR/FEX/GSP production categories. Writes the `ddbar` tree, the `hRunInfo` histogram and the per-job `jobinfo` tree. |
| `analyze_DDbar.C` | ROOT analysis & plotting macro producing $\Delta\phi$ and $x_T$ spectra (prompt OS, SS, OS$-$SS, inclusive, non-prompt, FCR/FEX/GSP/Uncorrelated, and 2D $\Delta\phi$ vs $x_T$). |
| `analyze_DDbar_pTgroups.C` | ROOT macro computing per-event yields $(1/N_{\text{evt}})\,\mathrm{d}N/\mathrm{d}\Delta\phi$, $(1/N_{\text{evt}})\,\mathrm{d}N/\mathrm{d}x_T$ and differential cross sections $\mathrm{d}\sigma/\mathrm{d}\Delta\phi$, $\mathrm{d}\sigma/\mathrm{d}x_T$ for a list of `(pT_lead, pT_sub)` threshold groups (default: the 8 standard groups), with an optional $D^0 \to K^-\pi^+$ track-acceptance toy. |
| `plot_cms_y_study.C` | ROOT macro quantifying CMS $D^0 \to K^-\pi^+$ two-track acceptance $\varepsilon_{\text{acc}}(|y|, p_T)$, weight blow-up $1/\varepsilon_{\text{acc}}$, and effective pair statistics $N_{\text{eff}}(y_{\max})$. |
| `ddbar_ana_common.h` | Header shared by the three analysis macros: track toy, $\Delta\phi$/$x_T$ helpers, histogram normalization, and `hRunInfo`/`jobinfo` reading (labels, seed and configuration checks). Keep it next to the macros. |
| `check_DDbar_invariants.C` | ROOT macro checking a `DDbar` output (single job or merged) against the `AGENTS.md` invariants, the non-prompt guard and the `jobinfo`/`hRunInfo` bookkeeping. |
| `run_DDbar` | Quick local execution script for `DDbar` (50k events, `SoftQCD_Nondiff_ON`, `Monash`, 5.36 TeV). |
| `run_DDbar_parallel.sh` | Parallel multi-core local runner for `DDbar`. It merges the jobs with `hadd` into `output/`, under a file name that encodes the full configuration, and keeps the per-job logs. It refuses to overwrite an existing merged file unless `FORCE=1` is set. |
| `slum_sub_ddbar.py` | Slurm job generator/submitter for large-scale `DDbar` production: self-contained conda job scripts, `--seed-offset`, protection against reusing seeds, and `--dry-run`. |
| `Makefile`, `Makefile.inc` | Build rules. PYTHIA8, EvtGen and HepMC3 come from the conda env (`$CONDA_PREFIX`), ROOT from `root-config`. The git version is embedded in the binary. |
| `LcD0ratio.C`, `cross_B2Lc.C`, `create_weight.C`, `prompt_ratio.C`, `common.h` | Legacy $\Lambda_c / D^0$ and FONLL $B$-hadron reweighting workflow. |
| `FONLL_inc_Bhadron_Y_pm2.txt`, `README.txt` | Legacy FONLL inclusive $B$-hadron table and step-by-step $\Lambda_c / D^0$ notes. |
| `slum_sub_Lc.py`, `run` | Slurm and local execution scripts for `LcD0ratio`. |
| `root_file/` | Stored ROOT input/output reference files (FONLL weights, efficiencies, cross sections). |
| `macro_ARC_meeting/` | Legacy plotting macros and presentation figures. |
| `DEVELOPMENT.md` | Architecture, PYTHIA8 ancestor/classifier internals, fixed bugs, and extension guide. |
| `AGENTS.md` | Agent coding rules, build/test commands, and physics invariants. |
| `.agents/skills/` | Task-specific Antigravity skills (`ddbar-simulation`, `ddbar-correlation-analysis`). |

---

## Prerequisites & Build

Activate the conda environment providing PYTHIA8, EvtGen, HepMC3, and ROOT (e.g. `brian2` in WSL):

```bash
conda activate brian2   # sets CONDA_PREFIX, PYTHIA8DATA, EVTGEN_ROOT; puts root-config on PATH
make clean
make DDbar
make LcD0ratio          # optional: legacy binary
```

- **Environment.** `Makefile.inc` takes `PY_HOME` from `$(CONDA_PREFIX)`. If no env is active, it uses `/home/wxie/.conda/envs/brian2` when that directory exists (Purdue clusters). Override it with `make DDbar PY_HOME=/path/to/env`. Without a usable env, `make` stops with an explicit error.
- **ROOT.** The ROOT flags come from that env's `root-config`, or else from the first `root-config` on `PATH`; `ROOTSYS` is not needed.
- **Warnings.** Warnings are enabled (`-pedantic -W -Wall -Wshadow`, no `-w`), and `DDbar` builds warning-free.
- **Provenance.** The binary records the git commit, with a `-dirty` suffix when `DDbar.C` has uncommitted changes (`.DDbar.version` triggers an automatic rebuild whenever that string changes, e.g. after `git commit`). It is printed at start-up and stored as `jobinfo.codeVersion`. The binary also records the env it was built against, which is its last-resort EvtGen data location.

---

## $D^0\bar{D}^0$ $\Delta\phi$ and $x_T$ Workflow

### 1. Run Event Generation (`DDbar`)

```bash
./DDbar <outfile> <nevt> <seed> <useEvtGen> <phys_process> <tune> <debug> [eCM_GeV] [pTHatMin_GeV]
```

| Arg | Name | Values / Default | Description |
| :--- | :--- | :--- | :--- |
| 1 | `outfile` | e.g. `oo.root` | Output ROOT file path. |
| 2 | `nevt` | integer in [1, 2147483647], e.g. `50000` or `1e6` | Number of PYTHIA8 events to generate. |
| 3 | `seed` | integer in [1, 900000000] | `Random:seed`. The same seed, settings and binary reproduce identical events, so every job of a sample needs its own seed. |
| 4 | `useEvtGen` | `true` / `false` (also `1` / `0`, `True` / `False`, `TRUE` / `FALSE`) | Decay heavy flavor with EvtGen. The data files (`DECAY.DEC`, `evt.pdl`) are taken from `$EVTGEN_ROOT`, else `$CONDA_PREFIX/share/EvtGen`, else the env the binary was built against; the run stops if none has them. |
| 5 | `phys_process` | `SoftQCD_Nondiff_ON`, `HardQCD_ON`, `HardQCD_ccbar` | PYTHIA8 process selection (`HardQCD:hardccbar = on` for fast $c\bar{c}$ testing). |
| 6 | `tune` | `Monash`, `CUETP8M1`, `CR0`, `CR2`, `CP5` | PYTHIA8 tune; details below the table. |
| 7 | `debug` | same values as `useEvtGen` | Print per-event ancestor traces and event listings. |
| 8 | `eCM` | optional, > 0, default `5360` | pp center-of-mass energy $\sqrt{s}$ in GeV. |
| 9 | `pTHatMin` | optional, ≥ 0, default `0` | `PhaseSpace:pTHatMin` in GeV. Ignored by `SoftQCD_Nondiff_ON`. **Must be ≥ 1 for `HardQCD_ON`**; see below the table. |

**Tunes:**
- **`CP5`** is the CMS NNPDF3.1 NNLO tune, with two deviations from the CMS card:
  - It uses the built-in `PDF:pSet = 20` (NNPDF3.1 QCD+LUXQED NNLO) instead of the LHAPDF set `NNPDF31_nnlo_as_0118`.
  - It omits the card's 13 TeV values `SigmaTotal:mode = 0`, `sigmaTot = 100.309` and `sigmaEl = 21.89`, so PYTHIA's energy-dependent default cross sections are used.
  - It also does not apply the CMSSW common settings `ParticleDecays:limitTau0 = on` / `tau0Max = 10`, so $K^0_S$, $\Lambda$, $\Xi$ and $\Omega$ decay inside PYTHIA (this affects `nCh`, see the tree table).
- **`CR0` and `CR2`** are the QCD-based colour-reconnection model (`ColourReconnection:mode = 1`, junctions on).
  - `CR2` uses `timeDilationMode = 2` (the Christiansen–Skands "mode 2" tune). It is not the gluon-move model, which would be `ColourReconnection:mode = 2`.
  - **Both crash with PYTHIA 8.312**, inside `pythia.next()`, from infinite recursion in `ColourReconnection::addJunctionIndices`. A larger stack does not help.
    - Measured rate in `SoftQCD`: about once per 30k events (`DDbar`: CR0 4 crashes in ~100k events, CR2 3 in ~134k).
    - A crashed job exits with code 139 and leaves an unreadable 240-byte output file.
    - Prefer `CP5`, `Monash` or `CUETP8M1`. Otherwise use short jobs and merge the survivors with `hadd -k`; the merged `hRunInfo` / `jobinfo` then count only the merged jobs, so the normalization stays consistent.

**`HardQCD_ON` needs `pTHatMin >= 1` GeV.** `DDbar` stops otherwise. Below `PhaseSpace:pTHatMinDiverge` (`1` GeV by default) PYTHIA clamps `pTHatMin` to `1` GeV, producing an unphysical sample ($\sigma_{\text{gen}} \approx 540\text{–}600\text{ mb}$, compared with $\sigma_{\text{inel}} \approx 70\text{ mb}$).

**Strict parsing.** Any malformed or out-of-range argument is reported before PYTHIA starts: all errors are listed, then the usage, and the exit code is 1. Examples are `1e3x`, `2.5` events, seed `0` (time-based, not reproducible), `flase`, an unknown process or tune, or `eCM <= 0`.

Quick local test:

```bash
./run_DDbar
```

### 2. Local Parallel Production (`run_DDbar_parallel.sh`)

```bash
./run_DDbar_parallel.sh [N_JOBS] [NEVT_PER_JOB] [PHYS_PROC] [TUNE] [ECM] [USE_EVTGEN] [PTHAT_MIN] [SEED_OFFSET]
#                defaults: 28      750000         SoftQCD_Nondiff_ON CP5 5360 false      0           0
./run_DDbar_parallel.sh -h
```

- **Seeds** are `SEED_OFFSET+1 … SEED_OFFSET+N_JOBS`. To add statistics to an existing sample, rerun with a new `SEED_OFFSET`, for example the previous offset plus the previous `N_JOBS`. Reusing seeds reproduces the same events and would double count after a merge.
- **Output** goes to `${OUT_DIR:-output}/ddbar_<proc>_<tune>_<eCM>GeV[_pTHatMin<X>][_EvtGen]_<N_JOBS>x<NEVT>_seed<first>.root`, where `<proc>` is `SoftQCD`, `HardQCD` or `HardQCD_ccbar`. The per-job logs stay in `${OUT_DIR}/logs/<same tag>/`.
- **Overwrite protection.** The script refuses to overwrite an existing merged file, or to reuse a non-empty job or log directory, unless `FORCE=1` is set.
- **Failures.** All arguments are validated before any job starts. If a job fails, the per-job files are kept for inspection and the exit code is 1.
- **Example:** `OUT_DIR=/tmp/ddbar ./run_DDbar_parallel.sh 4 100000 SoftQCD_Nondiff_ON CP5 5360 false 0 28` writes `/tmp/ddbar/ddbar_SoftQCD_CP5_5360GeV_4x100000_seed29.root`.

### 3. Large-Scale Production on Slurm & Merging

Every job script is self-contained:
- `set -euo pipefail`.
- It sets `CONDA_PREFIX`, `PYTHIA8DATA` and `EVTGEN_ROOT` from `--env-prefix`, which defaults to the submitting shell's `$CONDA_PREFIX`, and puts that env first on `PATH` and `LD_LIBRARY_PATH`. A polluted environment propagated by `sbatch` therefore cannot win.
- It checks the PYTHIA/EvtGen data files before running `DDbar`.
- CMSSW is sourced only with `--cmssw-dir`.

One configuration (`tag = <proc>_<tune>_<eCM>GeV[_pTHatMin<X>][_EvtGen]`) lives in one directory:

```text
<base-dir>/<tag>/job_<seed>.root                 DDbar output (ddbar, hRunInfo, jobinfo)
<base-dir>/<tag>/log/job_<seed>.out              stdout
<base-dir>/<tag>/err/job_<seed>.err              stderr
<base-dir>/<tag>/job_file/job_<seed>.sub         generated job script
<base-dir>/<tag>/job_file/job_<seed>.submitted   written after a successful sbatch (Slurm job id)
```

1. **Dry run.** Inspect `<tag>/job_file/job_1.sub`. Check `set -euo pipefail`, the `CONDA_PREFIX` / `PYTHIA8DATA` / `EVTGEN_ROOT` exports, the 9-argument `DDbar` command, and that no CMSSW is sourced:
   ```bash
   python3 slum_sub_ddbar.py --dry-run --njobs 2 --base-dir /tmp/test_ddbar
   ```
2. **One short real job, in a separate base directory.** This keeps the test file out of the production merge and its seed out of the production range:
   ```bash
   python3 slum_sub_ddbar.py --njobs 1 --nevt 10000 --base-dir /scratch/bell/wxie/ddbar_test
   sacct -j <jobid> -o JobID,State,MaxRSS,Elapsed
   ```
   Check `log/job_1.out` and `err/job_1.err`.
3. **Production.** The defaults are 1000 jobs × 1M events, `SoftQCD_Nondiff_ON`, `CP5`, 5360 GeV, `--mem 1G` and `--time 4:00:00`:
   ```bash
   python3 slum_sub_ddbar.py --njobs 1000 --nevt 1000000 --base-dir /scratch/bell/wxie/ddbar \
       --process SoftQCD_Nondiff_ON --tune CP5 --ecm 5360
   ```
4. **More statistics later.** Use a new seed range, for example `--seed-offset 1000`. The script refuses seeds that already have an output file or a `.submitted` marker in `<tag>/`, and prints the next free offset. `--force` resubmits them anyway.

Sizing and options:
- **Memory.** Measured maximum RSS is 0.36 GB per job, or 0.39 GB with EvtGen.
- **Time.** SoftQCD CP5 runs at about 1.2 ms per event, so 1M events take about 20–25 min. EvtGen adds about 70% wall time.
- **Other options:** `--account`, `--pythia8data`, `--exec-path`, `--debug` and `--pthat-min` (see `python3 slum_sub_ddbar.py -h`).

Merge the finished jobs of one configuration with ROOT `hadd`, then check the merged file:

```bash
hadd /scratch/bell/wxie/ddbar/<tag>/tot.root /scratch/bell/wxie/ddbar/<tag>/job_*.root   # add -k for CR0/CR2
root -l -b -q 'check_DDbar_invariants.C+("/scratch/bell/wxie/ddbar/<tag>/tot.root")'
```

`check_DDbar_invariants.C` checks every pair against the `AGENTS.md` invariants and the non-prompt guard, and checks `jobinfo` for duplicate seeds, mixed configurations and agreement with `hRunInfo`. It prints the prompt OS category and scattering-origin fractions, and its last line reads `ALL INVARIANTS OK` or `<N> VIOLATION(S)`. Files written before the non-prompt guard fail only the two guard checks; files without `jobinfo` skip the job checks.

### 4. Analyze $\Delta\phi$ and $x_T$ (`analyze_DDbar.C`, `analyze_DDbar_pTgroups.C`)

The analysis macros include `ddbar_ana_common.h`, so keep it in the same directory. They run interpreted or compiled with ACLiC (`analyze_DDbar.C+`), and all three can be loaded into one ROOT session.

```bash
root -l -b -q 'analyze_DDbar.C("oo.root", "root_file/DDbar_dphi_xT.root", 2.0, 2.0, 100.0, 1.0, true, "figures")'
```

Parameters:
1. `infile` (default `"oo.root"`)
2. `outfile` (default `"root_file/DDbar_dphi_xT.root"`)
3. `pt1_min` (default `2.0` GeV/$c$; keeps leading $D^0$ with $p_{T,1} \ge$ `pt1_min`)
4. `pt2_min` (default `2.0` GeV/$c$; keeps subleading $D^0$ with $p_{T,2} \ge$ `pt2_min`)
5. `pt_max` (default `100.0` GeV/$c$, upper $p_T$ cut for both)
6. `y_max` (default `1.0`; $|y_1| < y_{\max}$ and $|y_2| < y_{\max}$, the $D^0$ rapidities)
7. `save_plots` (default `true`, saves `DDbar_dphi.{pdf,png}` and `DDbar_xT.{pdf,png}`)
8. `plot_dir` (default `"figures"`)
9. `trk_eta_max` (optional, default `-1.0` = disabled; when `> 0`, e.g. `2.4`, decays each $D^0 \to K^-\pi^+$ isotropically in its rest frame and requires $|\eta_{K,\pi}| < \text{trk\_eta\_max}$ on all four daughter tracks)
10. `trk_pt_min` (optional, default `0.0` = disabled; when `> 0`, the same toy also requires $p_{T,K}, p_{T,\pi} > \text{trk\_pt\_min}$. `2.4, 0.7` reproduces the track selection of `plot_cms_y_study.C`.)

The toy decays each $D^0$ once per event, even if it enters several pairs. It finds the event boundaries from `ievt`, or else by counting the `nD0` pairs of each event (valid for unskimmed trees); without either branch it is disabled with a warning.

Outputs in `outfile`:
- Raw counts: `h_dphi_*`, `h_xT_*`, and `h2_dphi_xT_OS_prompt`
- Self-normalized densities $(1/N)\,\mathrm{d}N/\mathrm{d}\Delta\phi$ and $(1/N)\,\mathrm{d}N/\mathrm{d}x_T$: `*_norm`
- Per-event yields $(1/N_{\text{evt}})\,\mathrm{d}N/\mathrm{d}\Delta\phi$ and $(1/N_{\text{evt}})\,\mathrm{d}N/\mathrm{d}x_T$: `*_perevt`
- Differential cross sections $\mathrm{d}\sigma/\mathrm{d}\Delta\phi$ [$\mu\text{b}/\text{rad}$] and $\mathrm{d}\sigma/\mathrm{d}x_T$ [$\mu\text{b}$] (when the file has a cross section): `*_xsec`

Run metadata and checks (both macros):
- **Normalization.** $N_{\text{evt}}$ and $\sigma_{\text{gen}}$ come from `hRunInfo`. If `jobinfo` is present and agrees with `hRunInfo`, $\sigma_{\text{gen}}$ is the event-weighted mean $\sum \sigma_i N_i / \sum N_i$; both values are printed.
- **Labels.** Process, tune, EvtGen and $\sqrt{s}$ in the plot headers come from `jobinfo`, or else from the file name.
- **Warnings.** The macros warn about duplicate seeds, mixed configurations, and a `jobinfo` that disagrees with `hRunInfo` or with the number of `ddbar` entries.
- **$\Delta\phi$** is read from the stored `delta_phi` branch. The summary counts values that had to be re-wrapped or were not finite; both should be 0.
- **Negative OS$-$SS bins** are reported on stdout. `analyze_DDbar_pTgroups.C` leaves them out of its log-scale overlays and says so on the plot. The saved histograms are unchanged.

For several `(pT_leading, pT_subleading)` threshold groups, use
`analyze_DDbar_pTgroups.C(infile, outfile, y_max, pt_max, plot_dir, trk_eta_max, trk_pt_min, pt_groups)`:
- `pt_groups` is a comma-separated list of `lead:sub` thresholds in GeV/$c$, each keeping $p_T \ge$ the value.
- The default `""` gives the 8 standard groups `3:3,6:3,5:1,5:2,5:3,10:1,10:2,10:3`.
- Any number of groups works; the grid canvases adapt. A malformed or repeated entry is an error.
- Saves both the per-event plot set (`DDbar_{dphi,xT}_pTgroups_{grid,overlay,scattering_grid,overlay_diffMPI}.{pdf,png}`) and, when a cross section is available, the parallel cross-section plot set (`*_xsec.{pdf,png}`, in $\mu\text{b}/\text{rad}$ and $\mu\text{b}$).

The examples use the existing 50M-event sample `output/ddbar_SoftQCD_CP5_5360GeV.root` (32 jobs, written before the file name encoded the job count and seeds). New `./run_DDbar_parallel.sh` outputs carry the full configuration in the name, e.g. `output/ddbar_SoftQCD_CP5_5360GeV_28x750000_seed1.root` with the defaults.

```bash
root -l -b -q 'analyze_DDbar_pTgroups.C("output/ddbar_SoftQCD_CP5_5360GeV.root", "root_file/DDbar_dphi_xT_CP5_5360GeV_pTgroups.root", 1.0, 100.0, "figures")'
# |y(D0)| < 2.4 with the |eta_trk| < 2.4 toy (add 0.7 as 7th argument for pT_trk > 0.7 GeV/c):
root -l -b -q 'analyze_DDbar_pTgroups.C("output/ddbar_SoftQCD_CP5_5360GeV.root", "root_file/DDbar_dphi_xT_CP5_5360GeV_pTgroups_y2p4_etatrk2p4.root", 2.4, 100.0, "figures/y2p4_etatrk2p4", 2.4)'
# Custom groups:
root -l -b -q 'analyze_DDbar_pTgroups.C("output/ddbar_SoftQCD_CP5_5360GeV.root", "root_file/DDbar_pTgroups_custom.root", 2.4, 100.0, "figures/custom", 2.4, 0.0, "2:1,4:2,8:4")'
```

The CMS acceptance study writes its two figures to the given directory and prints the numbers quoted on them, which are computed from the input:

```bash
root -l -b -q 'plot_cms_y_study.C+("output/ddbar_SoftQCD_CP5_5360GeV.root", "figures/cms_acceptance")'
```

Its acceptance uses $|\eta_{K,\pi}| < 2.4$ and $p_{T,K}, p_{T,\pi} > 0.7$ GeV/$c$, integrated over the decay angles. The toy of the other two macros applies only the $|\eta_{\text{trk}}|$ cut unless `trk_pt_min` is set.

---

## Physics Definitions

- **Pair Ordering**: Every pair is ordered so particle `1` is leading ($p_{T,1} \ge p_{T,2}$).
- **Azimuthal Angle Difference ($\Delta\phi$)**:
  Signed $\phi_1 - \phi_2$ wrapped into $[-\pi/2,\ 3\pi/2)$ radians via `transition_phi()` (centering the near-side peak at $0$ and the away-side peak at $\pi$).
- **Momentum Balance Ratio ($x_T$)**:
  $$x_T = \frac{p_{T,\text{subleading}}}{p_{T,\text{leading}}} = \frac{\min(p_{T,1}, p_{T,2})}{\max(p_{T,1}, p_{T,2})} \in (0, 1]$$
- **Sign Selection**: `is_OS == true` for opposite-sign ($D^0\bar{D}^0$); `is_OS == false` for same-sign ($D^0 D^0$ or $\bar{D}^0\bar{D}^0$).
- **Prompt vs. Non-Prompt**: Prompt pairs require `!bhadr_decay1 && !bhadr_decay2` (neither $D^0$ has a bottom-hadron ancestor). `chadr_decay{1,2}` flags charm-hadron feed-down (e.g. $D^* \to D^0$).
- **Prompt-only fields**: `category`, `parton_sys{1,2}` and `same_hard_scattering` are defined for prompt $D^0$s only.
  - In $B \to D^0 X$ the charm quark of the $D^0$ comes from the $b \to c$ weak decay. PYTHIA records this as a hadron decay, so the $D^0$ has no charm-quark chain of its own. The first same-flavor $c$ in its ancestry belongs to an unrelated string or shower.
  - A $D^0$ with a b-hadron ancestor therefore gets `parton_sys = -1`. Every pair containing one has `category = 0` and `same_hard_scattering = false`.
- **Production Categories (`category`)**:
  - `0` (**Uncorrelated**): Same-sign pairs, pairs containing a non-prompt $D^0$, or $D^0\bar{D}^0$ originating from different $c\bar{c}$ production vertices (e.g., independent MPI).
  - `1` (**FCR — Flavor Creation**): Both $c$ and $\bar{c}$ originate from the same hard-scattering vertex ($gg \to c\bar{c}$ or $q\bar{q} \to c\bar{c}$, primary or MPI). Back-to-back peak near $\Delta\phi \sim \pi$ and $x_T \to 1$.
  - `2` (**FEX — Flavor Excitation**): One charm quark from an initial-state $g \to c\bar{c}$ splitting enters a hard scattering ($cg \to cg$ / $cq \to cq$) while its partner remains as an ISR companion. Broad $\Delta\phi$ and asymmetric $x_T$.
  - `3` (**GSP — Gluon Splitting**): Both $c$ and $\bar{c}$ come from the same parton-shower gluon splitting ($g \to c\bar{c}$) with neither entering the hard scattering. Near-side peak at $\Delta\phi \sim 0$.
- **Scattering-origin decomposition (analysis macros)**: every prompt OS pair goes into exactly one of these classes:
  - **A — same hard scattering**: `same_hard_scattering && category > 0`, meaning the same parton system and the same $c\bar{c}$ vertex. The system can be the primary scattering or a secondary MPI. The subset with `parton_sys1 > 0` (secondary MPI) is also stored separately as `*_samehard_MPI`.
  - **B — different MPI scatterings**: `parton_sys1 >= 0 && parton_sys2 >= 0 && parton_sys1 != parton_sys2`. The $c$ and $\bar{c}$ come from two different parton-parton scatterings in the same event (`*_diffMPI`).
  - **C1 — same scattering, different $c\bar{c}$ pairs**: `same_hard_scattering && category == 0`. Both quarks trace back to the same parton system, but to two different $c\bar{c}$ pairs. This happens when the scattering's own parton shower makes an extra $g \to c\bar{c}$ (`*_samesys_diffpair`).
  - **C2 — beam remnant / unresolved**: everything else, mainly beam-remnant charm with `parton_sys = -1` (`*_other`).
  - A + B + C1 + C2 = all prompt OS.
  - Plots: `figures/DDbar_{dphi,xT}_pTgroups_scattering_grid[_xsec].{pdf,png}` (all prompt OS, A, A in MPI, B, C1, C2) and `figures/DDbar_{dphi,xT}_pTgroups_overlay_diffMPI[_xsec].{pdf,png}`.

---

## Output `TTree` (`ddbar`) & Metadata (`hRunInfo`, `jobinfo`)

### `ddbar` Branches

| Branch | Type | Description |
| :--- | :--- | :--- |
| `pid1`, `pid2` | `Int_t` | PDG IDs (`+421` = $D^0$, `-421` = $\bar{D}^0$), ordered with `pt1 >= pt2` |
| `pt1`, `pt2` | `Float_t` | Transverse momenta [GeV/$c$] (`pt1 >= pt2`) |
| `y1`, `y2` | `Float_t` | Rapidities |
| `eta1`, `eta2` | `Float_t` | Pseudorapidities |
| `phi1`, `phi2` | `Float_t` | Azimuthal angles [rad] |
| `delta_phi` | `Float_t` | Azimuthal separation $\Delta\phi \in [-\pi/2, 3\pi/2)$ [rad] via `transition_phi()` |
| `delta_y` | `Float_t` | Rapidity separation $|y_1 - y_2|$ |
| `xT` | `Float_t` | Momentum balance $p_{T,2}/p_{T,1} \in (0, 1]$ |
| `pt_pair` | `Float_t` | Pair transverse momentum $|\vec{p}_{T,1} + \vec{p}_{T,2}|$ [GeV/$c$] |
| `m_pair` | `Float_t` | Pair invariant mass [GeV/$c^2$] |
| `is_OS` | `Bool_t` | `true` for $D^0\bar{D}^0$, `false` for $D^0D^0$ / $\bar{D}^0\bar{D}^0$ |
| `chadr_decay1`, `chadr_decay2` | `Bool_t` | `true` if ancestor includes a heavier charm hadron ($D^*$, etc.) |
| `bhadr_decay1`, `bhadr_decay2` | `Bool_t` | `true` if ancestor includes a bottom hadron (non-prompt) |
| `category` | `Int_t` | `0` = Uncorrelated (also every pair with a non-prompt $D^0$), `1` = FCR, `2` = FEX, `3` = GSP |
| `parton_sys1`, `parton_sys2` | `Int_t` | PYTHIA8 `partonSystems` subcollision indices (`-1` if unresolved or if the $D^0$ has a b-hadron ancestor) |
| `same_hard_scattering` | `Bool_t` | `true` iff `parton_sys1 >= 0 && parton_sys1 == parton_sys2` |
| `nD0` | `Int_t` | Number of unique $D^0/\bar{D}^0$ mesons in the event |
| `nCh` | `Int_t` | Charged final-state multiplicity in the event, over the full phase space with no $\eta$ or $p_T$ cut. $K^0_S$, $\Lambda$, $\Xi$ and $\Omega$ decay in PYTHIA (`ParticleDecays:limitTau0` is not set), so their daughters are included. Not comparable to CMS $N_{\text{trk}}$. |
| `ievt` | `Int_t` | Event index within the job (starts at 0 in every job, so it is not unique after `hadd`) |

### `hRunInfo` (`TH1D`, `hadd`-safe)

| Bin | Label | Stored per Job | After `hadd` across $N$ Jobs |
| :--- | :--- | :--- | :--- |
| 1 | `nAccepted` | `pythia.info.nAccepted()` | Total accepted events |
| 2 | `sigmaGen_mb` | `pythia.info.sigmaGen()` [mb] | $\sum \sigma_{\text{gen}}$; divide by `nJobs` for mean $\sigma_{\text{gen}}$ |
| 3 | `nJobs` | `1.0` | $N$ (number of merged jobs) |
| 4 | `eCM_GeV` | `eCM` [GeV] | $\sum e_{\text{CM}}$; divide by `nJobs` for $\sqrt{s}$ |

### `jobinfo` (`TTree`, one entry per job)

`hadd` concatenates the entries instead of summing them, so a merged file keeps the full job list. Use it to check that no seed appears twice. It also gives an event-weighted $\sigma_{\text{gen}}$ when the jobs differ in size.

| Branch | Type | Content |
| :--- | :--- | :--- |
| `seed` | `Int_t` | `Random:seed` of the job |
| `nevt` | `Long64_t` | Requested events |
| `nTried`, `nAccepted` | `Long64_t` | `pythia.info.nTried()`, `pythia.info.nAccepted()` |
| `nFailed` | `Long64_t` | Events for which `pythia.next()` failed (skipped) |
| `nPairs` | `Long64_t` | Entries written to `ddbar` by the job |
| `sigmaGen_mb`, `sigmaErr_mb` | `Double_t` | `pythia.info.sigmaGen()`, `pythia.info.sigmaErr()` [mb] |
| `eCM_GeV`, `pTHatMin_GeV` | `Double_t` | Configuration |
| `useEvtGen` | `Bool_t` | Configuration |
| `process`, `tune` | `char[]` | Configuration (`phys_process`, `tune` arguments) |
| `pythiaVersion` | `Double_t` | PYTHIA version (e.g. `8.312`) |
| `codeVersion` | `char[]` | Git commit of the build (`-dirty` if `DDbar.C` had uncommitted changes) |

---

## Legacy $\Lambda_c / D^0$ Prompt-Ratio Workflow

`README.txt` has the full $\Lambda_c/D^0$ sequence:
1. `make LcD0ratio`.
2. Generate:
   - Locally with `./run`. It runs 4 example jobs in parallel, waits for them, and exits non-zero if any failed.
   - Directly with `./LcD0ratio <outfile> <nevt> <seed> <useEvtGen> <phys_process> <tune> [eCM_GeV]`. The default $\sqrt{s}$ is 5020 GeV, and EvtGen files are found the same way as in `DDbar`.
   - On Slurm with `python3 slum_sub_Lc.py`. It has the same layout, `--dry-run`, `--seed-offset` and seed protection as `slum_sub_ddbar.py`, and its default tune is `Monash`.
3. Merge with `hadd`, then run in ROOT: `cross_B2Lc.C` $\to$ `create_weight.C` $\to$ `prompt_ratio.C`. Update `N_pp` and `sig_pp` in `common.h` to match the sample first.

Notes:
- **Feed-down tag.** `B2Lc` / `B2D0` tag a $\Lambda_c$ / $D^0$ with a b-hadron ancestor anywhere in its decay chain, so $B \to D^* \to D^0$ is now included. Older samples tagged only a direct b-hadron mother, which gave a smaller `B2D0` fraction: 2.0% instead of 5.4% of all $D^0$ in a 20k-event test.
- **`CR0` / `CR2` crash.** With PYTHIA 8.312 these tunes crash in `SoftQCD` (see the tune notes above), and a crashed job leaves an unreadable file. For such samples, use small jobs, merge with `hadd -k`, and set `N_pp` to the events actually merged.
