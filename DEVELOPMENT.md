# Development Guide

Technical reference for maintaining and extending `LambdaC-PYTHIA8-simulation`.

---

## 1. Architecture & Data Flow

```text
  run_DDbar                 run_DDbar_parallel.sh            slum_sub_ddbar.py
  (1 job -> oo.root)        (N local jobs, seeds             (N Slurm jobs, seeds
                             SEED_OFFSET+1 ... +N)            --seed-offset+1 ... +N)
        └──────────────────────────┼─────────────────────────────────┘
                                   ▼
  DDbar <outfile> <nevt> <seed> <useEvtGen> <process> <tune> <debug> [eCM] [pTHatMin]
  PYTHIA8 (+ optional EvtGen) ──► one ROOT file per job:
      TTree "ddbar"     one entry per D0 pair (pt1 >= pt2)
      TH1D  "hRunInfo"  nAccepted, sigmaGen_mb, nJobs, eCM_GeV   (hadd sums the bins)
      TTree "jobinfo"   one entry per job: seed, configuration, codeVersion   (hadd concatenates)
                                   │
                                   ▼
  hadd <merged>.root <job files>             (-k for CR0/CR2: skips crashed jobs)
      run_DDbar_parallel.sh merges automatically: output/ddbar_<tag>_<N>x<NEVT>_seed<first>.root
      slum_sub_ddbar.py jobs write <base-dir>/<tag>/job_<seed>.root; merge them by hand
                                   │
                                   ▼
  check_DDbar_invariants.C   ──► "ALL INVARIANTS OK" or "<N> VIOLATION(S)"
                                   │
                                   ▼
  analyze_DDbar.C            ──► <outfile>: raw, *_norm, *_perevt, *_xsec histograms
                                 <plot_dir>/DDbar_{dphi,xT}.{pdf,png}
  analyze_DDbar_pTgroups.C   ──► <outfile>: the same per (pT_lead, pT_sub) group
                                 <plot_dir>/DDbar_{dphi,xT}_pTgroups_*.{pdf,png}
  plot_cms_y_study.C         ──► <outdir>/CMS_D0_Kpi_acceptance_vs_y.{pdf,png}
                                 <outdir>/CMS_DDbar_pair_yield_neff_vs_ymax.{pdf,png}
  (the three macros share ddbar_ana_common.h)
```

- `DDbar.C` is compiled against PYTHIA8, EvtGen (`EvtGenExternal`), HepMC3, and ROOT (`TTree`, `TH1D`, `TFile`). It avoids ROOT GUI dependencies (`TApplication`, `TVirtualPad`) so it runs cleanly in headless batch/Slurm environments.
- **Runners.** All three pass the same 9 arguments to `DDbar` (see "Changing the `DDbar` CLI"). Every job of a sample needs its own seed: `jobinfo` records it, and `check_DDbar_invariants.C` flags duplicates.
- **Normalization.** `hadd` sums the `hRunInfo` bins, so the mean $\sigma_{\text{gen}}$ is bin 2 / bin 3 and $\sqrt{s}$ is bin 4 / bin 3. `jobinfo` keeps one entry per job, which gives the event-weighted $\sigma_{\text{gen}} = \sum \sigma_i N_i / \sum N_i$ for jobs of different sizes.
- **Analysis macros.** They run in ROOT batch mode (`root -l -b -q`, `gROOT->SetBatch(kTRUE)`), read `ddbar`, `hRunInfo` and, when present, `jobinfo`, apply the kinematic cuts, and fill $\Delta\phi$ from the stored `delta_phi` on the half-open range $[-\pi/2, 3\pi/2)$. They produce raw counts, self-normalized shapes (`*_norm`), per-event yields (`*_perevt`, divided by `nAccepted`) and differential cross sections (`*_xsec`, using $\sigma_{\text{gen}}$).

---

## 2. PYTHIA8 Event-Record & Classifier Internals

### $D^0/\bar{D}^0$ Deduplication
In PYTHIA8 (especially with EvtGen or internal mixing/hadronization copies), an intermediate particle with `|pid| == 421` can have another `|pid| == 421` daughter. `hasD0Daughter(pythia, i)` filters out non-final $D^0$ entries before pushing to `D0_indices`, ensuring each physical $D^0/\bar{D}^0$ meson is counted once.

### Ancestor Graph Traversal
`create_ancestor_list(ancestor_status_index, visited, pythia, idx_D0)` performs a breadth-first search (BFS) over `motherList()`, guarding with `visited` (`std::unordered_set<int>`) and ignoring `midx <= 0`. BFS ensures immediate hadronization/parton ancestors appear before distant upstream partons, while `visited` prevents exponential traversal blowup on string DAGs.

### Same-Hard-Scattering Verification (`partonSystems`)
`buildOwnCharmChain(ancestor_list, target_q, pythia)` first isolates the D0's **own** charm-quark chain: it takes the closest ancestor (BFS order) with `id == target_q` (`+4` for $D^0$, `-4` for $\bar{D}^0$; the string-endpoint copy) and follows only same-flavor mothers back to the production vertex. Same-flavor charm quarks reached through the *other* string endpoint's history are ignored (an audit with 600k CP5 events found such spurious charm in ~3% of prompt D0 ancestor lists). `findPartonSystem(charm_chain, target_q, pythia)` then returns the first chain member registered in `pythia.partonSystems.getSystemOf(idx, true)`. Unresolved D0s (`parton_sys = -1`, ~3% of prompt D0s) are almost entirely beam-remnant charm (status `-63`), which is not produced in any hard scattering and is therefore excluded by `same_hard_scattering`; their prompt OS pairs land in class C2 (`*_other`). "Same hard scattering" means the same parton-parton interaction, primary **or** secondary MPI (`parton_sys >= 0`, any index). The resulting subcollision indices (`parton_sys1`, `parton_sys2`) and boolean `same_hard_scattering = (parton_sys1 >= 0 && parton_sys1 == parton_sys2)` are stored on `TTree "ddbar"` so different MPI scatterings are guaranteed to be rejected (`classifier()` also returns `0` when `sys1 != sys2`). Each MPI scattering produces one $c\bar{c}$ pair at its hard vertex, but PYTHIA's parton shower for that system can add more $g \to c\bar{c}$ splittings. So `same_hard_scattering` alone does not guarantee the same pair. Correlated pairs (class A) therefore also require `category > 0`, i.e. the same $c\bar{c}$ vertex. Same-system pairs with `category == 0` are kept separately as class C1 (`*_samesys_diffpair`, ~1% of prompt OS pairs).

### Non-Prompt Guard (b-hadron-descended $D^0$s)
PYTHIA (or EvtGen) performs $B \to D^0 X$ as an explicit hadron decay. No charm quark of the $D^0$'s own therefore lies between the $D^0$ and the b hadron, and the first same-flavor $c$ in its BFS ancestry belongs to the b hadron's string or shower history. Before the guard, about 2% of non-prompt $D^0$s received a spurious `parton_sys >= 0`, and 3.7% of non-prompt OS pairs a category > 0 (50M SoftQCD CP5 sample). Same-B pairs from $b \to c\bar{c}s$ were labelled GSP even with both systems at `-1`.

The fix works as follows:
- `is_C_B_hadron_decay` is computed for every $D^0$ **before** the chains are built.
- A $D^0$ with a b-hadron ancestor gets an empty charm chain and `parton_sys = -1`, so every pair containing one gets `category = 0` and `same_hard_scattering = false`.
- `category`, `parton_sys{1,2}` and `same_hard_scattering` are therefore defined for prompt $D^0$s only.
- The analysis macros select prompt pairs (`!bhadr_decay1 && !bhadr_decay2`) for every category and scattering-origin histogram. Files produced before the guard are therefore still valid for prompt analyses.
- A physics-complete alternative would follow the **b-quark** chain of non-prompt $D^0$s, so that `parton_sys` reflects the $b\bar{b}$ origin. That would require amending the "own charm chain" invariant in `AGENTS.md`.

### Heavy-Flavor Hadron Identification
- `isBHadron(pid)`: Checks `abs(pid) > 100` with 3rd digit `5` (bottom mesons `5xx`) or 4th digit `5` excluding diquarks (`(apid/10)%10 != 0`, rejecting `5x0x`).
- `isCHadron(pid)`: Excludes `abs(pid) == 421` (the $D^0$ itself) and charm diquarks (`4x0x`), matching heavier charm mesons (`4xx`, e.g., $D^*$, $D_s$) and charm baryons (`4xxx`, e.g., $\Lambda_c^+$).
- Both tests also match quarkonia: charmonia such as $\psi(3770) \to D\bar{D}$ set `chadr_decay`, and bottomonia count as b hadrons. This is negligible for $D^0$ pairs.

### Production Category Classifier (`FCR` / `FEX` / `GSP` / `Uncorrelated`)
1. **Opposite-flavor guard**: `q1 = (pid1 > 0) ? +4 : -4`, `q2 = (pid2 > 0) ? +4 : -4`. If `q1 == q2` (same-sign pairs), return `0` immediately because a single $c\bar{c}$ vertex creates one $c$ and one $\bar{c}$.
2. **Flavor-specific vertex tracing (`findCharmProductionVertices`)**:
   - Receives the own charm-quark chains from `buildOwnCharmChain` (not the full ancestor lists), so only the D0's own $c$ (flavor `q1`) and the D0bar's own $\bar{c}$ (flavor `q2`) are traced. This prevents string cross-contamination from unrelated $c$/$\bar{c}$ quarks in the other string endpoint's history.
   - For each matching quark in the ancestor list, walks backward along mothers of the same flavor `target_q` to find the root production vertex `prod_idx` (a $c$ or $\bar{c}$ whose mothers are gluons/light quarks, not `target_q`).
   - Aggregates (`OR`s) status flags across the full `target_q` chain leading to `prod_idx`:
     - `from_hard`: `|status|` in `[21, 29]` (primary hard subprocess) or `[31, 39]` (secondary MPI hard subprocess).
     - `from_isr`: `|status|` in `[41, 49]` (initial-state radiation).
     - `from_fsr`: `|status|` in `[51, 59]` (final-state radiation).
   - Records `direct_mothers` of `prod_idx` with index `> 2` (excluding beam protons `1` and `2`).
3. **Pair matching**:
   - Checks if any `(origin1, origin2)` pair shares a common `direct_mother > 2`:
     - Both `from_hard`: `1` (**FCR**, e.g. $gg \to c\bar{c}$ or $q\bar{q} \to c\bar{c}$).
     - Exactly one `from_hard`: `2` (**FEX**, e.g. ISR $g \to c\bar{c}$ where one charm enters $cg \to cg$ hard scattering).
     - Neither `from_hard`: `3` (**GSP**, e.g. parton-shower $g \to c\bar{c}$).
   - Priority if multiple matches occur along a multi-$c\bar{c}$ string: `1 < 2 < 3` (highest-correlation topology wins); otherwise `0` (**Uncorrelated**).

---

## 3. Historical Bugs Fixed (Do Not Reintroduce)

| Area | Original Bug | Fix Applied |
| :--- | :--- | :--- |
| `DDbar.C` `classifier()` | Copy-paste loop iterated `ancestor1` twice instead of `ancestor2`, making FEX (`2`) unreachable; lacked explicit `return 0` at end of non-void function. | Replaced with flavor-specific `findCharmProductionVertices` comparing `origins1` vs `origins2`, supporting MPI `31..39`, and always returning `0` by default. |
| `DDbar.C` `debug` CLI arg | `bool debug = argv[7];` converted a non-null `char*` pointer to `true` regardless of `"false"`. | Strict `true`/`false`/`1`/`0` whitelist for both boolean arguments; anything else is an error. |
| `DDbar.C` recursion & loops | `create_ancestor_list` lacked a `visited` set; empty `D0_indices` risked `D0_indices.size()-1` unsigned underflow if unguarded. | Added `std::unordered_set<int>& visited` and early `if (D0_indices.size() < 2) continue;`. |
| `DDbar.C` output schema | `TNtuple` only supported 15 floats (no `delta_phi`, `xT`, `is_OS`, `pt_pair`, `m_pair`, `nCh`, `hRunInfo`). | Upgraded to `TTree` (`ddbar`) with `pt1 >= pt2` ordering + `hadd`-safe `TH1D` `hRunInfo`. |
| `DDbar.C` EvtGen paths | Hardcoded `/home/wxie/.conda/envs/...` failed in `miniconda3/envs/brian2`; later a silent fallback to that non-existent path. | `resolveEvtGenDir()`: `EVTGEN_ROOT`, then `$CONDA_PREFIX/share/EvtGen`, then the build env (`-DBUILD_ENV_PREFIX`), each checked for `DECAY.DEC`; explicit error if `DECAY.DEC`/`evt.pdl` are missing. `evtgen->decay()` is called once right after construction, so event 0 already uses EvtGen. |
| `Makefile.inc` / `Makefile` | Hardcoded `PY_HOME`, `$PY_HOME` missing parens on `PREFIX_SHARE`, ROOT from `$ROOTSYS`; a stale `/home/wxie/.conda` fallback; the recipes added `-w`, which hid every warning; `make DDbar` stayed stale after `git commit`; `CXX_COMMON=...` dropped `-lpythia8`. | `PY_HOME ?= $(or $(CONDA_PREFIX),<existing legacy env>)` with an explicit error if `libpythia8` is missing; ROOT from `root-config`; warnings on (0 warnings); `override CXX_COMMON`; `-DGIT_VERSION` tracked via `.DDbar.version` / `.LcD0ratio.version` stamp files so `git commit` triggers a clean rebuild; `-DBUILD_ENV_PREFIX`; targets depend on the Makefiles. |
| `slum_sub_ddbar.py` | Passed 6 args to `DDbar` (missing `debug`), causing immediate argument-count failure on Slurm. | Added `argparse` CLI, `--dry-run`, and passes all 9 args including `debug`, `eCM`, `pTHatMin`. |
| `slum_sub_ddbar.py` job script (audit H1) | `cd` into a CMSSW area, `scramv1 runtime` and a legacy `PYTHIA8DATA` (XML of another PYTHIA version) made PYTHIA abort at start-up; no `set -e`, no `--mem`. | Self-contained script: `set -euo pipefail`, exports `CONDA_PREFIX`/`PATH`/`LD_LIBRARY_PATH`/`PYTHIA8DATA`/`EVTGEN_ROOT` from `--env-prefix` and checks the data files; CMSSW is opt-in (`--cmssw-dir`); `--mem 1G` (max RSS 0.36 GB, 0.39 GB with EvtGen); layout `<base>/<tag>/`; existing outputs are refused unless `--force`. |
| `DDbar.C` non-prompt D0s (audit M1) | B $\to$ D0 is an explicit hadron decay, so the "own charm chain" started at a charm quark of the b hadron's string: 2.1% of non-prompt D0s got `parton_sys >= 0` and 3.7% of non-prompt OS pairs `category > 0` (50M SoftQCD CP5). | Non-prompt guard (Section 2): `is_C_B_hadron_decay` first, then an empty chain, `parton_sys = -1` and `category = 0`. Checked by `check_DDbar_invariants.C`. |
| Seeds (audit M2) | Both runners always used seeds 1…N, so adding statistics or merging local and Slurm samples repeated identical events. | `--seed-offset` / `SEED_OFFSET`; seeds stored in `jobinfo`; `check_DDbar_invariants.C` flags duplicate seeds. |
| Provenance (audit M3) | Outputs did not record seed, configuration or code version; `HardQCD_ON` and `HardQCD_ccbar` produced the same merged name; `hadd -f` overwrote silently; per-job logs were deleted. | `TTree "jobinfo"` (one entry per job; `/C` leaf lengths pinned so `hadd` cannot truncate the strings); full-configuration merged names; `FORCE=1` needed to overwrite; logs kept in `output/logs/<tag>/`. |
| `DDbar.C` CLI & I/O (audit L1, L2, R2-L1, R2-L2) | `atoi("1e3")` gave 1, `flase` was read as false, no range checks (seed 0 = time-based seed); `HardQCD_ON` with `pTHatMin < 1` clamped at `pTHatMinDiverge` (σ_gen ≈ 540–600 mb); `std::to_string` truncated doubles to 6 decimals; `TFile` write errors were unchecked. | `strtol`/`strtod` with full-string checks (`1e6` accepted for `nevt`), ranges for `nevt`/`seed`/`eCM`/`pTHatMin`, `%.17g` double formatting, `HardQCD_ON` needs `pTHatMin >= 1` GeV, `TObject::kOverwrite` + `kWriteError` checks before returning `0`. |
| Analysis macros (audit L5, L6) | `styleHist` was defined in two macros with different signatures, so they could not be loaded with ACLiC in one session; $\Delta\phi$ was recomputed in float from `phi1 - phi2` instead of read; labels said ">" for $\geq$ cuts, and CP5/SoftQCD were hard-coded in the labels; exactly 8 pT groups (a 9th would read out of bounds); without `ievt` the toy decay cache was never reset; negative OS−SS bins vanished silently from log plots; `plot_cms_y_study.C` had no input check, hard-coded conclusions, and a track cut ($p_{T,\text{trk}} > 0.7$ GeV/c) that the toy lacked. | Shared `ddbar_ana_common.h` (namespace `ddbar_ana`; macro code in named namespaces); $\Delta\phi$ from the stored `delta_phi` (out-of-range values re-wrapped and counted); `#geq` labels; generator label from `jobinfo`, else from the file name; `pt_groups` (any number of groups); event boundaries from `ievt`, else `nD0` pair counting, else the toy is disabled; negative bins are reported, and log overlays draw display clones with a note; `trk_pt_min` toy option; input checks and conclusions computed from the data. Histograms are bit-identical to the old code on the 50M sample (98/98 default, 98/98 and 385/385 with the toy). |
| `.gitignore` (audit L7) | `__pycache__/` and `*.pyc` were not ignored. | Added. |
| Legacy `LcD0ratio.C` / `run` / `slum_sub_Lc.py` | √s fixed at 5.02 TeV; `pythia.init()` unchecked; stale EvtGen and `PYTHIA8DATA` paths; event 0 without EvtGen; unused `TApplication` X11 dependency; `atoi` CLI parsing; no intermediate-copy filter; B-feed-down tag checked only direct mother; `TH1D*` cast to `TH1F*` and uncorrelated ratio errors in `prompt_ratio.C`. | Optional 7th argument `eCM_GeV` (default 5020); init & `TFile` write checked; `TApplication` removed; strict CLI parsing; `hasSameSpeciesDaughter` filter; BFS closest-b-hadron-ancestor tag (B2D0 fraction 2.0% $\to$ 5.4%); `TH1*` + binomial ratio errors in `prompt_ratio.C` and `macro_ARC_meeting/`; `run` waits and traps signals; `slum_sub_Lc.py` rewritten (default tune Monash). |

---

## 4. Extension Cookbook

### Adding a New Pair Observable
1. Add `Float_t b_<name>` (or `Int_t`/`Bool_t`) and `ddbar->Branch("<name>", &b_<name>, "<name>/F");` in `DDbar.C`.
2. Compute `b_<name>` in the ordered pair loop (`p1` leading, `p2` subleading).
3. Book the raw `TH1D` in `analyze_DDbar.C` (and in `analyze_DDbar_pTgroups.C` if it is needed per pT group). Derive `*_norm`, `*_perevt` and `*_xsec` with `makeNormalized`, `makePerEvent` and `makeCrossSection` from `ddbar_ana_common.h`. Put any helper used by more than one macro in that header, never in a macro, so the macros can still be loaded with ACLiC in one session.
4. If the observable has a fixed range, add a check to `check_DDbar_invariants.C`. Document the branch in the `README.md` tree table and the new histograms in its analysis section.

### Adding a New PYTHIA8 Tune (e.g., CMS CP5)
1. Add an `else if (tune == "<name>")` block in `DDbar.C` and the name to `kTunes` (sync `LcD0ratio.C` if needed).
2. Add the name to the `--tune` choices in `slum_sub_ddbar.py` (and `TUNES` in `slum_sub_Lc.py`) and to the `TUNE` case in `run_DDbar_parallel.sh`.
3. Update the tune table in `README.md`.

### Changing the `DDbar` CLI
- Mirror every change in `run_DDbar`, `run_DDbar_parallel.sh` and `slum_sub_ddbar.py`, and document it in `README.md` (`AGENTS.md` rule).
- Keep the parsing strict: a malformed or out-of-range value must be an error, never a silent default.
- New configuration parameters belong in `jobinfo` as well (and in the run tag of both runners if they change the physics).

### Supporting $\hat{p}_T$-hat Binned Production
- `DDbar.C` already accepts `pTHatMin` as optional CLI argument #9 (`slum_sub_ddbar.py --pthat-min`).
- To combine slices, weight each slice by $\sigma_{\text{gen}} / N_{\text{accepted}}$ instead of an unweighted `hadd`. Take both from the slice's `jobinfo` (`sigmaGen_mb` and `nAccepted` per job, so the event-weighted $\sigma_{\text{gen}}$ is $\sum \sigma_i N_i / \sum N_i$). An upper cut needs `PhaseSpace:pTHatMax`, which is not a CLI argument yet.

### Extending to Other Heavy-Flavor Pairs ($D^+D^-$, $\Lambda_c^+\bar{\Lambda}_c^-$)
- Generalize the `std::abs(pid) == 421` filter in `DDbar.C` (or pass target PDG ID via CLI).
- Update `isCHadron(pid)` so the target hadron's own PDG ID is excluded from `chadr_decay` self-feeddown.

---

## 5. Verification Checklist

### Known Generator Issue: `CR0`/`CR2` Crashes
> [!WARNING]
> With PYTHIA 8.312, `ColourReconnection:mode = 1` with `allowJunctions = on` (both `CR0` and `CR2`) crashes inside `pythia.next()`: infinite recursion in `ColourReconnection::addJunctionIndices`, so a larger stack only delays the crash. Measured in `DDbar` SoftQCD jobs: `CR0` 4 crashes in ~100k events, `CR2` 3 in ~134k events (8 jobs x 20k each); `LcD0ratio` shows the same crash. A crashed job exits with 139 and leaves a 240-byte, unreadable ROOT file. `CP5`, `Monash` and `CUETP8M1` are unaffected. For CR samples, use short jobs and `hadd -k`; `hRunInfo`/`jobinfo` then count only the merged jobs, so the normalization stays consistent. Check newer PYTHIA releases before relying on CR tunes.

### Benign Generator Messages
- `pTmin too low, raised to 0.611` (CP5: 2-loop $\alpha_s = 0.118$) and thousands of `weight above unity` / `small daughter PDF` warnings.
- A rare `setKinematics failed` or `stuck in joining`: `pythia.next()` returns false, the event is skipped and counted in `jobinfo.nFailed`; normalization uses `nAccepted`.
- EvtGen: `/HEPEVT/ is not anymore used` and `sum of BFs for omega 0.994`.
- `ievt` restarts at 0 in every job. That is harmless: the analysis decay cache only needs consecutive entries of one event to share `ievt`, which `hadd` preserves, and the cache compares (`pid`, $p_T$, $y$, $\phi$) exactly, so even a missed boundary would not in practice give a D0 the decay of a D0 from another event. Files without `ievt` fall back to counting `nD0` pairs per event (exact for unskimmed trees only, desyncs are counted); without either branch the toy is disabled with a warning.

### Before Committing
1. Build cleanly: `make clean && make DDbar && make LcD0ratio` (0 compiler warnings).
2. Smoke tests (outputs in `/tmp`):
   - `HardQCD_ccbar` 10k: FCR dominates.
   - `SoftQCD_Nondiff_ON` 50k (`CP5`, 5.36 TeV): all four categories (`0, 1, 2, 3`) populated, with $\langle\Delta\phi\rangle$ ordered $\text{FCR} > \text{FEX} > \text{GSP}$.
   - `HardQCD_ON` with `pTHatMin = 10` 10k.
   - `useEvtGen = true` 5k (EvtGen linkage and decay files).
3. Run `root -l -b -q 'check_DDbar_invariants.C+("<file>")'` on each: `pt1 >= pt2`, `xT` $\in (0, 1]$, `delta_phi` $\in [-\pi/2, 3\pi/2)$ and equal to `transition_phi(phi1 - phi2)`, `same_hard_scattering` consistency, classifier rules, the non-prompt guard, and `jobinfo` vs `hRunInfo`. The last line must read `ALL INVARIANTS OK`. Files written before the guard fail only its two checks (50M sample: 6,809 non-prompt D0s with `parton_sys >= 0`, 4,935 non-prompt pairs with `category > 0`).
4. Runners: `OUT_DIR=/tmp/ddbar_par ./run_DDbar_parallel.sh 2 1000 HardQCD_ccbar CP5` (check the merged name, kept logs and the refusal to overwrite without `FORCE=1`).
5. Slurm: `python3 slum_sub_ddbar.py --dry-run --njobs 2 --base-dir /tmp/test_ddbar_sub`; run one generated `.sub` locally under `env -i bash <file>` to prove the script needs nothing from the login shell.
6. Analysis macros (if changed): copy the four macros (`analyze_DDbar.C`, `analyze_DDbar_pTgroups.C`, `plot_cms_y_study.C`, `check_DDbar_invariants.C`) and `ddbar_ana_common.h` to a `/tmp` directory and load them there in one ROOT session (`root -l -b -q -e '.L analyze_DDbar.C+' -e '.L analyze_DDbar_pTgroups.C+' -e '.L plot_cms_y_study.C+' -e '.L check_DDbar_invariants.C+'`, no errors or warnings). Rerun them on the 50M sample and compare every histogram with the output of the previous version; every difference must be intended.
7. Clean temporary `.root`, log, plot and ACLiC (`*_C.so`, `*_C.d`, `*.pcm`) outputs before committing (`git status`).
