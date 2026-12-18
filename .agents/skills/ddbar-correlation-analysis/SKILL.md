---
name: ddbar-correlation-analysis
description: >-
  Run and customize the D0-D0bar analysis macros: analyze_DDbar.C (delta_phi and
  xT, prompt OS/SS subtraction, FCR/FEX/GSP and scattering-origin breakdowns),
  analyze_DDbar_pTgroups.C (the same per pT-threshold group) and
  plot_cms_y_study.C (CMS-like D0 acceptance and rapidity-range study). Use when
  analyzing DDbar ROOT trees, making publication plots, or checking physics sanity.
---

# D0-D0bar Correlation Analysis

All commands run in WSL from the repository root (`cd ~/LambdaC-PYTHIA8-simulation`). From Windows PowerShell, wrap them in `wsl -d Ubuntu-26.04 -- bash -lc "cd ~/LambdaC-PYTHIA8-simulation && <cmd>"`. ROOT calls with string arguments contain nested quotes, so put them in a small bash script and run the script instead.

The three macros include `ddbar_ana_common.h`, which must stay next to them. They run interpreted or compiled (`macro.C+`), and all three can be loaded into one ROOT session.

## 0. Check the Input File First

```bash
root -l -b -q 'check_DDbar_invariants.C+("output/<file>.root")'
```

- The last line must read `ALL INVARIANTS OK`.
- Files written before the non-prompt guard fail only its two checks. That includes the 50M sample `output/ddbar_SoftQCD_CP5_5360GeV.root` (6,809 non-prompt D0s with `parton_sys >= 0`, 4,935 non-prompt pairs with `category > 0`). Such files are still valid for prompt analyses, and the macros fill every category and scattering-origin histogram from prompt pairs only.
- Files without `jobinfo` skip the job checks (seeds, configurations, agreement with `hRunInfo`).

## 1. Inclusive Analysis (`analyze_DDbar.C`)

```bash
root -l -b -q 'analyze_DDbar.C("oo.root", "root_file/DDbar_dphi_xT.root", 2.0, 2.0, 100.0, 1.0, true, "figures")'
```

Signature: `analyze_DDbar(infile, outfile, pt1_min = 2.0, pt2_min = 2.0, pt_max = 100.0, y_max = 1.0, save_plots = true, plot_dir = "figures", trk_eta_max = -1.0, trk_pt_min = 0.0)`

- The pT cuts keep $p_{T,1} \ge$ `pt1_min` and $p_{T,2} \ge$ `pt2_min` (the labels show $\geq$); `pt_max` is an upper cut on both.
- `y_max` cuts the **D0 rapidities**, $|y_1|, |y_2| <$ `y_max`.
- Track toy (off by default): with `trk_eta_max > 0`, each D0 is decayed isotropically to $K^-\pi^+$ in its rest frame, and all four daughter tracks must satisfy $|\eta| <$ `trk_eta_max`. With `trk_pt_min > 0` they must also satisfy $p_T >$ `trk_pt_min`.
  - Each D0 is decayed once per event, even if it enters several pairs. The event boundaries come from `ievt`, else from counting the `nD0` pairs of each event (valid for unskimmed trees only); without either branch the toy is disabled with a warning.
  - `2.4` alone is the $|\eta_{\text{trk}}| < 2.4$ toy used for the physics results so far (with `y_max = 2.4`). `2.4, 0.7` reproduces the track selection of `plot_cms_y_study.C`.

## 2. pT-Group Analysis (`analyze_DDbar_pTgroups.C`)

```bash
root -l -b -q 'analyze_DDbar_pTgroups.C("output/ddbar_SoftQCD_CP5_5360GeV.root", "root_file/DDbar_dphi_xT_CP5_5360GeV_pTgroups_y2p4_etatrk2p4.root", 2.4, 100.0, "figures/y2p4_etatrk2p4", 2.4)'
```

Signature: `analyze_DDbar_pTgroups(infile, outfile, y_max = 1.0, pt_max = 100.0, plot_dir = "figures", trk_eta_max = -1.0, trk_pt_min = 0.0, pt_groups = "")`

- `pt_groups` is a comma-separated list of `lead:sub` thresholds in GeV/c, each keeping $p_T \ge$ the value, e.g. `"2:1,4:2,8:4"`.
- The default `""` gives the 8 standard groups `3:3,6:3,5:1,5:2,5:3,10:1,10:2,10:3`.
- Any number of groups works: the grid canvases adapt, and colors and markers cycle. A malformed or repeated entry is an error.
- Histogram names carry the group tag after `h_dphi_`/`h_xT_`, with `.` written as `p`: `h_dphi_pt5_1_OS_prompt`, `h_xT_pt2p5_1_OS_prompt_diffMPI`.

## 3. CMS Acceptance and Rapidity Study (`plot_cms_y_study.C`)

```bash
root -l -b -q 'plot_cms_y_study.C+("output/ddbar_SoftQCD_CP5_5360GeV.root", "figures/cms_acceptance")'
```

- Signature: `plot_cms_y_study(infile, outdir = "figures/cms_acceptance")`.
- Writes `CMS_D0_Kpi_acceptance_vs_y.{pdf,png}` and `CMS_DDbar_pair_yield_neff_vs_ymax.{pdf,png}`.
- The numbers quoted on the plots (where the weights exceed 10, the 95% point of the reconstructed yield, the $N_{\text{eff}}$ peak) are computed from the input and printed to stdout.
- Its acceptance uses $|\eta_{K,\pi}| < 2.4$ and $p_{T,K}, p_{T,\pi} > 0.7$ GeV/c, integrated over the decay angles.

## 4. Outputs

Histograms in `outfile` (`analyze_DDbar_pTgroups.C` writes one set per group):
- Raw counts: `h_dphi_OS_prompt`, `h_dphi_OS_prompt_corr`, `h_dphi_OS_prompt_samehard`, `h_dphi_SS_prompt`, `h_dphi_OS_sub_SS_prompt`, `h_dphi_OS_incl`, `h_dphi_OS_nonprompt`, `h_dphi_OS_prompt_cat{0..3}`, the matching `h_xT_*`, and `h2_dphi_xT_OS_prompt`.
- Scattering-origin decomposition of prompt OS pairs (needs the `parton_sys1/2` branches):
  - **A** `OS_prompt_corr`: the same hard scattering (same parton system and same $c\bar{c}$ vertex, primary or MPI).
  - **A_MPI** `OS_prompt_samehard_MPI`: the subset of A with `parton_sys1 > 0`.
  - **B** `OS_prompt_diffMPI`: $c$ and $\bar{c}$ from different MPI scatterings (`parton_sys1 != parton_sys2`, both `>= 0`).
  - **C1** `OS_prompt_samesys_diffpair`: the same parton system but different $c\bar{c}$ pairs (`same_hard_scattering && category == 0`).
  - **C2** `OS_prompt_other`: beam-remnant or unresolved charm.
  - A + B + C1 + C2 = all prompt OS.
- Derived versions of the main histograms:
  - `*_norm`: self-normalized densities.
  - `*_perevt`: yields per accepted event (`nAccepted`).
  - `*_xsec`: differential cross sections, in $\mu\text{b}/\text{rad}$ for $\Delta\phi$ and $\mu\text{b}$ for $x_T$. They are produced whenever a cross section is available, from `hRunInfo` or `jobinfo`.
- A copy of `hRunInfo` (`jobinfo` is not copied).

Plots in `plot_dir`:
- `analyze_DDbar.C`: `DDbar_dphi.{pdf,png}` and `DDbar_xT.{pdf,png}` (when `save_plots` is true; y-axis is $\mathrm{d}\sigma/\mathrm{d}X$ when luminosity is available).
- `analyze_DDbar_pTgroups.C`: per-event plots `DDbar_{dphi,xT}_pTgroups_{grid,overlay,scattering_grid,overlay_diffMPI}.{pdf,png}` and, when a cross section is available, the parallel cross-section set `DDbar_{dphi,xT}_pTgroups_{grid,overlay,scattering_grid,overlay_diffMPI}_xsec.{pdf,png}` ($\mu\text{b}/\text{rad}$ and $\mu\text{b}$).

## 5. Read the stdout Summary

- `Normalization    :` gives $\sigma_{\text{gen}}$ and its source. If `jobinfo` agrees with `hRunInfo`, the macros use the event-weighted mean $\sum \sigma_i N_i / \sum N_i$ and print the `hRunInfo` value next to it.
- `Generator label  :` gives the process, tune, EvtGen setting and their source (`jobinfo`, else the file name).
- `jobinfo          :` gives the number of jobs, the configuration, the PYTHIA and code versions, and `nFailed`.
- `delta_phi        :` must report `0 re-wrapped` and `0 non-finite skipped`.
- `Track toy        :` (toy only) gives the event-boundary method and the number of events.
- Stop and investigate if any of these appears:
  - `DUPLICATE RANDOM SEEDS`
  - `the file mixes <N> generator configurations`
  - `TTree 'jobinfo' is inconsistent with hRunInfo`
  - `sum of jobinfo nPairs (...) != entries of TTree 'ddbar'`
  - `nD0 pair counting found <N> inconsistent event block(s)`
- Negative prompt OS$-$SS bins trigger a warning with their number and the most negative bin. `analyze_DDbar_pTgroups.C` leaves them out of its log-scale overlays and says so on the plot. The saved histograms are unchanged.

## 6. Physics Sanity Checklist

1. `pt1 >= pt2`, `xT` $\in (0, 1]$, and `delta_phi` $\in [-\pi/2, 3\pi/2)$ (half-open, via `transition_phi`). `check_DDbar_invariants.C` verifies all three for every pair.
2. In `HardQCD_ccbar`, **FCR (`category == 1`)** dominates, with a strong away-side peak ($\langle\Delta\phi\rangle$ toward $\pi$) and balanced $x_T$.
3. In `SoftQCD_Nondiff_ON`, all four categories (`0` Uncorrelated, `1` FCR, `2` FEX, `3` GSP) are populated, and $\langle\Delta\phi\rangle_{\text{FCR}} > \langle\Delta\phi\rangle_{\text{FEX}} > \langle\Delta\phi\rangle_{\text{GSP}}$ (GSP peaks toward $\Delta\phi \sim 0$).
4. Same-sign prompt pairs (`SS`) have a flat, uncorrelated $\Delta\phi$ and are much rarer than opposite-sign (`OS`) pairs.
5. Reference for the 50M SoftQCD CP5 sample (all 2,306,191 prompt OS pairs, no cuts, as printed by `check_DDbar_invariants.C`): categories 0/1/2/3 = 25.6/3.6/42.5/28.3%, with $\langle\Delta\phi\rangle$ FCR/FEX/GSP = 2.77/1.65/1.33 rad; scattering origins A/B/C1/C2 = 74.4/17.5/2.2/5.9%.

## 7. Customizing

- A new pair observable needs a branch in `DDbar.C` and histograms in the macros: follow "Adding a New Pair Observable" in `DEVELOPMENT.md`.
- Put any helper used by more than one macro in `ddbar_ana_common.h` (namespace `ddbar_ana`). Macro-specific code stays in the macro's named namespace (`ana_ddbar_detail`, `ana_ptgroups_detail`), so the macros can still be loaded together.
- After a change, load the three macros with ACLiC in one session from a `/tmp` copy, rerun them on the 50M sample, and compare every histogram with the previous version's output (`DEVELOPMENT.md`, "Before Committing").
- Never overwrite files in `output/`; write test outputs to `/tmp`.
