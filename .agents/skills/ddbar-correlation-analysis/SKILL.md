---
name: ddbar-correlation-analysis
description: >-
  Run and customize analyze_DDbar.C to compute D0-D0bar delta_phi and xT
  distributions, prompt OS/SS subtraction, FCR/FEX/GSP breakdowns, and
  publication-ready plots. Use when analyzing DDbar ROOT trees or checking physics sanity.
---

# D0-D0bar Correlation Analysis (`analyze_DDbar.C`)

## 1. Run the Analysis Macro
Execute in batch mode via ROOT:

```bash
cd ~/LambdaC-PYTHIA8-simulation
root -l -b -q 'analyze_DDbar.C("oo.root", "root_file/DDbar_dphi_xT.root", 2.0, 2.0, 100.0, 1.0, true, "figures")'
```

Arguments: `(infile, outfile, pt1_min, pt2_min, pt_max, y_max, save_plots, plot_dir, trk_eta_max = -1.0)`. (`analyze_DDbar_pTgroups.C` takes `(infile, outfile, y_max, pt_max, plot_dir, trk_eta_max = -1.0)`; setting `trk_eta_max = 2.4` applies an isotropic rest-frame $D^0 \to K^-\pi^+$ decay requiring $|\eta_{K,\pi}| < 2.4$ on all four daughter tracks.)

## 2. Inspect Outputs
- **Histograms saved to `outfile`**:
  - Raw counts: `h_dphi_OS_prompt`, `h_dphi_OS_prompt_corr`, `h_dphi_OS_prompt_samehard`, `h_dphi_SS_prompt`, `h_dphi_OS_sub_SS_prompt`, `h_dphi_OS_incl`, `h_dphi_OS_nonprompt`, `h_dphi_OS_prompt_cat{0..3}`, matching `h_xT_*`, and `h2_dphi_xT_OS_prompt`.
  - Scattering-origin decomposition of prompt OS pairs (both macros; `analyze_DDbar_pTgroups.C` prefixes `h_dphi_<group>_`): **A** `OS_prompt_corr` (same hard scattering: same parton system and same ccbar vertex, primary or MPI), **A_MPI** `OS_prompt_samehard_MPI` (subset of A with `parton_sys1 > 0`), **B** `OS_prompt_diffMPI` (c and cbar from different MPI scatterings, `parton_sys1 != parton_sys2`, both `>= 0`), **C1** `OS_prompt_samesys_diffpair` (same parton system but different ccbar pairs, `same_hard_scattering && category == 0`, e.g. an extra g->ccbar in that scattering's shower), **C2** `OS_prompt_other` (beam-remnant/unresolved charm). A + B + C1 + C2 = all prompt OS. Requires `parton_sys1/2` branches. Plots: `figures/DDbar_{dphi,xT}_pTgroups_scattering_grid` and `..._overlay_diffMPI`.
  - Self-normalized probability densities: `*_norm`.
  - Differential cross sections ($\mu\text{b}/\text{rad}$ for $\Delta\phi$, $\mu\text{b}$ for $x_T$): `*_xsec` (produced whenever `hRunInfo` is present).
- **Plots saved to `plot_dir`**:
  - `DDbar_dphi.pdf`, `DDbar_dphi.png`
  - `DDbar_xT.pdf`, `DDbar_xT.png`

## 3. Physics Sanity Checklist
Verify these expectations from the stdout summary table:
1. `delta_phi` is strictly within `[-pi/2, 3*pi/2)` (via `transition_phi`) and `xT` is strictly within `(0, 1]` with `pt1 >= pt2`.
2. In `HardQCD_ccbar`, **FCR (`category == 1`)** dominates and shows a strong away-side peak ($\langle\Delta\phi\rangle$ toward $\pi$) and balanced $x_T$.
3. In `SoftQCD_Nondiff_ON`, all four categories (`0` Uncorrelated, `1` FCR, `2` FEX, `3` GSP) are populated, and mean $\Delta\phi$ obeys $\langle\Delta\phi\rangle_{\text{FCR}} > \langle\Delta\phi\rangle_{\text{FEX}} > \langle\Delta\phi\rangle_{\text{GSP}}$ (GSP peaks toward $\Delta\phi \sim 0$).
4. Same-sign prompt pairs (`SS`) have flat/uncorrelated $\Delta\phi$ and are much sparser than opposite-sign (`OS`) pairs.
