# LambdaC-PYTHIA8-simulation

PYTHIA8 + EvtGen + ROOT simulation suite for charm hadron studies in proton–proton collisions:

1. **$D^0\bar{D}^0$ Azimuthal ($\Delta\phi$) and Momentum-Balance ($x_T$) Correlations** (`DDbar.C`, `analyze_DDbar.C`) — default $\sqrt{s} = 5.36\text{ TeV}$ (configurable).
2. **$\Lambda_c^+ / D^0$ Prompt Ratio and $B \to \Lambda_c^+$ Feed-down Reweighting** (`LcD0ratio.C`, `cross_B2Lc.C`, `create_weight.C`, `prompt_ratio.C`) — legacy workflow at $\sqrt{s} = 5.02\text{ TeV}$.

---

## Directory Layout

| File / Directory | Purpose |
| :--- | :--- |
| `DDbar.C` | Main PYTHIA8 (+ optional EvtGen) generator for $D^0/\bar{D}^0$ pairs; computes `delta_phi`, `xT`, pair kinematics, prompt/non-prompt flags, and FCR/FEX/GSP production categories. |
| `analyze_DDbar.C` | ROOT analysis & plotting macro producing $\Delta\phi$ and $x_T$ spectra (prompt OS, SS, OS$-$SS, inclusive, non-prompt, FCR/FEX/GSP/Uncorrelated, and 2D $\Delta\phi$ vs $x_T$). |
| `analyze_DDbar_pTgroups.C` | ROOT macro computing $(1/N_{\text{evt}})\,\mathrm{d}N/\mathrm{d}\Delta\phi$ and $(1/N_{\text{evt}})\,\mathrm{d}N/\mathrm{d}x_T$ across the 8 `(pT_lead, pT_sub)` threshold groups (with optional $D^0 \to K^-\pi^+$ $|\eta_{\text{trk}}|$ fiducial cut). |
| `plot_cms_y_study.C` | ROOT macro quantifying CMS $D^0 \to K^-\pi^+$ two-track acceptance $\varepsilon_{\text{acc}}(|y|, p_T)$, weight blow-up $1/\varepsilon_{\text{acc}}$, and effective pair statistics $N_{\text{eff}}(y_{\max})$. |
| `run_DDbar` | Quick local execution script for `DDbar` (50k events, `SoftQCD_Nondiff_ON`, `Monash`, 5.36 TeV). |
| `run_DDbar_parallel.sh` | Parallel multi-core local runner for `DDbar` with automatic `hadd` merge into `output/`. |
| `slum_sub_ddbar.py` | Configurable Slurm job generator/submitter for large-scale `DDbar` production (with `--dry-run`). |
| `Makefile`, `Makefile.inc` | Build rules using `CONDA_PREFIX` / `ROOTSYS` for PYTHIA8, EvtGen, HepMC3, and ROOT. |
| `LcD0ratio.C`, `cross_B2Lc.C`, `create_weight.C`, `prompt_ratio.C`, `common.h` | Legacy $\Lambda_c / D^0$ and FONLL $B$-hadron reweighting workflow. |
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
conda activate brian2   # provides ROOTSYS, CONDA_PREFIX, PYTHIA8DATA, EVTGEN_ROOT
make clean
make DDbar
make LcD0ratio          # optional: legacy binary
```

`Makefile.inc` automatically resolves `PY_HOME` from `$(CONDA_PREFIX)` (falling back to `/home/wxie/.conda/envs/brian2` on Purdue clusters) and `ROOT_LIB` from `$(ROOTSYS)/lib`.

---

## $D^0\bar{D}^0$ $\Delta\phi$ and $x_T$ Workflow

### 1. Run Event Generation (`DDbar`)

```bash
./DDbar <outfile> <nevt> <seed> <useEvtGen> <phys_process> <tune> <debug> [eCM] [pTHatMin]
```

| Arg | Name | Values / Default | Description |
| :--- | :--- | :--- | :--- |
| 1 | `outfile` | e.g. `oo.root` | Output ROOT file path. |
| 2 | `nevt` | e.g. `50000` | Number of PYTHIA8 events to generate. |
| 3 | `seed` | e.g. `1` | `Random:seed` value (use unique seeds per job). |
| 4 | `useEvtGen` | `true` / `false` | Decay heavy flavor with EvtGen (`EVTGEN_ROOT` or `$CONDA_PREFIX/share/EvtGen`). |
| 5 | `phys_process` | `SoftQCD_Nondiff_ON`, `HardQCD_ON`, `HardQCD_ccbar` | PYTHIA8 process selection (`HardQCD:hardccbar = on` for fast $c\bar{c}$ testing). |
| 6 | `tune` | `Monash`, `CUETP8M1`, `CR0`, `CR2`, `CP5` | PYTHIA8 tune (`CP5` = CMS NNPDF3.1 NNLO tune, `CR2` = Color Reconnection mode 2). `CP5` here uses the built-in `PDF:pSet = 20` (NNPDF3.1 QCD+LUXQED NNLO) instead of LHAPDF `NNPDF31_nnlo_as_0118`, and omits the CMS card's 13 TeV `SigmaTotal:mode = 0` / `sigmaTot = 100.309` / `sigmaEl = 21.89` values (PYTHIA's energy-dependent default cross sections are used). `CR2` segfaults in long `SoftQCD` runs with PYTHIA 8.312 (see `DEVELOPMENT.md`). |
| 7 | `debug` | `true` / `false` | Print per-event ancestor traces and event listings. |
| 8 | `eCM` | optional, default `5360` | pp center-of-mass energy $\sqrt{s}$ in GeV. |
| 9 | `pTHatMin` | optional, default `0` | `PhaseSpace:pTHatMin` in GeV. Ignored by `SoftQCD_Nondiff_ON`; **must be > 0 for `HardQCD_ON`** (divergent otherwise; `DDbar` prints a warning). |

Quick local test:

```bash
./run_DDbar
```

### 2. Large-Scale Production on Slurm & Merging

Preview the generated Slurm script first with `--dry-run`:

```bash
python3 slum_sub_ddbar.py --dry-run --njobs 2 --base-dir /tmp/test_ddbar
```

Submit production jobs (defaults: 1000 jobs × 1M events, `SoftQCD_Nondiff_ON`, `CP5`, `5360` GeV):

```bash
python3 slum_sub_ddbar.py --njobs 1000 --nevt 1000000 --base-dir /scratch/bell/wxie/ddbar \
    --process SoftQCD_Nondiff_ON --tune CP5 --ecm 5360
```

Merge finished job files with ROOT `hadd`:

```bash
hadd -f /scratch/bell/wxie/ddbar/tot.root /scratch/bell/wxie/ddbar/job*.root
```

### 3. Analyze $\Delta\phi$ and $x_T$ (`analyze_DDbar.C`)

```bash
root -l -b -q 'analyze_DDbar.C("oo.root", "root_file/DDbar_dphi_xT.root", 2.0, 2.0, 100.0, 1.0, true, "figures")'
```

Parameters:
1. `infile` (default `"oo.root"`)
2. `outfile` (default `"root_file/DDbar_dphi_xT.root"`)
3. `pt1_min` (default `2.0` GeV/$c$, leading $D^0$ $p_T$ lower cut)
4. `pt2_min` (default `2.0` GeV/$c$, subleading $D^0$ $p_T$ lower cut)
5. `pt_max` (default `100.0` GeV/$c$, upper $p_T$ cut for both)
6. `y_max` (default `1.0`, $|y_1| < y_{\max}$ and $|y_2| < y_{\max}$)
7. `save_plots` (default `true`, saves `DDbar_dphi.{pdf,png}` and `DDbar_xT.{pdf,png}`)
8. `plot_dir` (default `"figures"`)
9. `trk_eta_max` (optional, default `-1.0` = disabled; when `> 0`, e.g. `2.4`, decays each $D^0 \to K^-\pi^+$ isotropically in its rest frame and requires $|\eta_{K,\pi}| < \text{trk\_eta\_max}$ on all four daughter tracks)

Outputs in `outfile`:
- Raw counts: `h_dphi_*`, `h_xT_*`, and `h2_dphi_xT_OS_prompt`
- Self-normalized densities $(1/N)\,\mathrm{d}N/\mathrm{d}\Delta\phi$ and $(1/N)\,\mathrm{d}N/\mathrm{d}x_T$: `*_norm`
- Per-event yields $(1/N_{\text{evt}})\,\mathrm{d}N/\mathrm{d}\Delta\phi$ and $(1/N_{\text{evt}})\,\mathrm{d}N/\mathrm{d}x_T$: `*_perevt`
- Differential cross sections $\mathrm{d}\sigma/\mathrm{d}\Delta\phi$ [$\mu\text{b}/\text{rad}$] and $\mathrm{d}\sigma/\mathrm{d}x_T$ [$\mu\text{b}$] (when `hRunInfo` is present): `*_xsec`

For multi-threshold `(pT_leading, pT_subleading)` analysis (`(3,3), (6,3), (5,1), (5,2), (5,3), (10,1), (10,2), (10,3)`), run:

```bash
./run_DDbar_parallel.sh
root -l -b -q 'analyze_DDbar_pTgroups.C("output/ddbar_SoftQCD_CP5_5360GeV.root", "root_file/DDbar_dphi_xT_CP5_5360GeV_pTgroups.root", 1.0, 100.0, "figures")'
# Optional 6th argument trk_eta_max (e.g. 2.4 for CMS |eta_trk| < 2.4 fiducial cut):
root -l -b -q 'analyze_DDbar_pTgroups.C("output/ddbar_SoftQCD_CP5_5360GeV.root", "root_file/DDbar_dphi_xT_CP5_5360GeV_pTgroups_y2p0_etatrk2p4.root", 2.0, 100.0, "figures/y2p0_etatrk2p4", 2.4)'
```

---

## Physics Definitions

- **Pair Ordering**: Every pair is ordered so particle `1` is leading ($p_{T,1} \ge p_{T,2}$).
- **Azimuthal Angle Difference ($\Delta\phi$)**:
  Signed $\phi_1 - \phi_2$ wrapped into $[-\pi/2,\ 3\pi/2)$ radians via `transition_phi()` (centering the near-side peak at $0$ and the away-side peak at $\pi$).
- **Momentum Balance Ratio ($x_T$)**:
  $$x_T = \frac{p_{T,\text{subleading}}}{p_{T,\text{leading}}} = \frac{\min(p_{T,1}, p_{T,2})}{\max(p_{T,1}, p_{T,2})} \in (0, 1]$$
- **Sign Selection**: `is_OS == true` for opposite-sign ($D^0\bar{D}^0$); `is_OS == false` for same-sign ($D^0 D^0$ or $\bar{D}^0\bar{D}^0$).
- **Prompt vs. Non-Prompt**: Prompt pairs require `!bhadr_decay1 && !bhadr_decay2` (neither $D^0$ has a bottom-hadron ancestor). `chadr_decay{1,2}` flags charm-hadron feed-down (e.g. $D^* \to D^0$).
- **Production Categories (`category`)**:
  - `0` (**Uncorrelated**): Same-sign pairs or $D^0\bar{D}^0$ originating from different $c\bar{c}$ production vertices (e.g., independent MPI).
  - `1` (**FCR — Flavor Creation**): Both $c$ and $\bar{c}$ originate from the same hard-scattering vertex ($gg \to c\bar{c}$ or $q\bar{q} \to c\bar{c}$, primary or MPI). Back-to-back peak near $\Delta\phi \sim \pi$ and $x_T \to 1$.
  - `2` (**FEX — Flavor Excitation**): One charm quark from an initial-state $g \to c\bar{c}$ splitting enters a hard scattering ($cg \to cg$ / $cq \to cq$) while its partner remains as an ISR companion. Broad $\Delta\phi$ and asymmetric $x_T$.
  - `3` (**GSP — Gluon Splitting**): Both $c$ and $\bar{c}$ come from the same parton-shower gluon splitting ($g \to c\bar{c}$) with neither entering the hard scattering. Near-side peak at $\Delta\phi \sim 0$.
- **Scattering-origin decomposition (analysis macros)**: every prompt OS pair goes into exactly one of these classes:
  - **A — same hard scattering**: `same_hard_scattering && category > 0`, meaning the same parton system and the same $c\bar{c}$ vertex. The system can be the primary scattering or a secondary MPI. The subset with `parton_sys1 > 0` (secondary MPI) is also stored separately as `*_samehard_MPI`.
  - **B — different MPI scatterings**: `parton_sys1 >= 0 && parton_sys2 >= 0 && parton_sys1 != parton_sys2`. The $c$ and $\bar{c}$ come from two different parton-parton scatterings in the same event (`*_diffMPI`).
  - **C1 — same scattering, different $c\bar{c}$ pairs**: `same_hard_scattering && category == 0`. Both quarks trace back to the same parton system, but to two different $c\bar{c}$ pairs. This happens when the scattering's own parton shower makes an extra $g \to c\bar{c}$ (`*_samesys_diffpair`).
  - **C2 — beam remnant / unresolved**: everything else, mainly beam-remnant charm with `parton_sys = -1` (`*_other`).
  - A + B + C1 + C2 = all prompt OS.
  - Plots: `figures/DDbar_{dphi,xT}_pTgroups_scattering_grid.{pdf,png}` (all prompt OS, A, A in MPI, B, C1, C2) and `figures/DDbar_{dphi,xT}_pTgroups_overlay_diffMPI.{pdf,png}`.

---

## Output `TTree` (`ddbar`) & Metadata (`hRunInfo`)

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
| `category` | `Int_t` | `0` = Uncorrelated, `1` = FCR, `2` = FEX, `3` = GSP |
| `parton_sys1`, `parton_sys2` | `Int_t` | PYTHIA8 `partonSystems` subcollision indices (`-1` if unresolved) |
| `same_hard_scattering` | `Bool_t` | `true` iff `parton_sys1 >= 0 && parton_sys1 == parton_sys2` |
| `nD0` | `Int_t` | Number of unique $D^0/\bar{D}^0$ mesons in the event |
| `nCh` | `Int_t` | Charged final-state multiplicity in the event |
| `ievt` | `Int_t` | Event index |

### `hRunInfo` (`TH1D`, `hadd`-safe)

| Bin | Label | Stored per Job | After `hadd` across $N$ Jobs |
| :--- | :--- | :--- | :--- |
| 1 | `nAccepted` | `pythia.info.nAccepted()` | Total accepted events |
| 2 | `sigmaGen_mb` | `pythia.info.sigmaGen()` [mb] | $\sum \sigma_{\text{gen}}$; divide by `nJobs` for mean $\sigma_{\text{gen}}$ |
| 3 | `nJobs` | `1.0` | $N$ (number of merged jobs) |
| 4 | `eCM_GeV` | `eCM` [GeV] | $\sum e_{\text{CM}}$; divide by `nJobs` for $\sqrt{s}$ |

---

## Legacy $\Lambda_c / D^0$ Prompt-Ratio Workflow

See `README.txt` for the original $\Lambda_c/D^0$ sequence:
1. `make LcD0ratio`
2. `./run` or `python3 slum_sub_Lc.py` (then `hadd` job outputs)
3. Run sequentially in ROOT: `cross_B2Lc.C` $\to$ `create_weight.C` $\to$ `prompt_ratio.C` (with `common.h` updated to match `N_pp` and `sig_pp`).
