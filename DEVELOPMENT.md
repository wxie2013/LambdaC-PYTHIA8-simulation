# Development Guide

Technical reference for maintaining and extending `LambdaC-PYTHIA8-simulation`.

---

## 1. Architecture & Data Flow

```text
  [PYTHIA8 (+ optional EvtGen)]
               │
               ▼
           DDbar.C ──► job_i.root (TTree "ddbar" + TH1D "hRunInfo")
               │
        hadd (Slurm merge)
               │
               ▼
           tot.root
               │
               ▼
      analyze_DDbar.C ──► DDbar_dphi_xT.root + figures/DDbar_{dphi,xT}.{pdf,png}
```

- `DDbar.C` is compiled against PYTHIA8, EvtGen (`EvtGenExternal`), HepMC3, and ROOT (`TTree`, `TH1D`, `TFile`). It avoids ROOT GUI dependencies (`TApplication`, `TVirtualPad`) so it runs cleanly in headless batch/Slurm environments.
- `analyze_DDbar.C` runs in ROOT (`root -l -b -q`) in batch mode (`gROOT->SetBatch(kTRUE)`), consumes `ddbar` + `hRunInfo`, applies kinematic cuts, and produces raw counts, self-normalized shapes (`*_norm`), and luminosity-normalized differential cross sections (`*_xsec`).

---

## 2. PYTHIA8 Event-Record & Classifier Internals

### $D^0/\bar{D}^0$ Deduplication
In PYTHIA8 (especially with EvtGen or internal mixing/hadronization copies), an intermediate particle with `|pid| == 421` can have another `|pid| == 421` daughter. `hasD0Daughter(pythia, i)` filters out non-final $D^0$ entries before pushing to `D0_indices`, ensuring each physical $D^0/\bar{D}^0$ meson is counted once.

### Ancestor Graph Traversal
`create_ancestor_list(ancestor_status_index, visited, pythia, idx_D0)` performs a breadth-first search (BFS) over `motherList()`, guarding with `visited` (`std::unordered_set<int>`) and ignoring `midx <= 0`. BFS ensures immediate hadronization/parton ancestors appear before distant upstream partons, while `visited` prevents exponential traversal blowup on string DAGs.

### Same-Hard-Scattering Verification (`partonSystems`)
`buildOwnCharmChain(ancestor_list, target_q, pythia)` first isolates the D0's **own** charm-quark chain: it takes the closest ancestor (BFS order) with `id == target_q` (`+4` for $D^0$, `-4` for $\bar{D}^0$; the string-endpoint copy) and follows only same-flavor mothers back to the production vertex. Same-flavor charm quarks reached through the *other* string endpoint's history are ignored (an audit with 600k CP5 events found such spurious charm in ~3% of prompt D0 ancestor lists). `findPartonSystem(charm_chain, target_q, pythia)` then returns the first chain member registered in `pythia.partonSystems.getSystemOf(idx, true)`. Unresolved D0s (`parton_sys = -1`, ~3% of prompt D0s) are almost entirely beam-remnant charm (status `-63`), which is not produced in any hard scattering and is therefore excluded by `same_hard_scattering`. "Same hard scattering" means the same parton-parton interaction, primary **or** secondary MPI (`parton_sys >= 0`, any index). The resulting subcollision indices (`parton_sys1`, `parton_sys2`) and boolean `same_hard_scattering = (parton_sys1 >= 0 && parton_sys1 == parton_sys2)` are stored on `TTree "ddbar"` so different MPI scatterings are guaranteed to be rejected (`classifier()` also returns `0` when `sys1 != sys2`). Each MPI scattering produces one $c\bar{c}$ pair at its hard vertex, but PYTHIA's parton shower for that system can add more $g \to c\bar{c}$ splittings. So `same_hard_scattering` alone does not guarantee the same pair. Correlated pairs (class A) therefore also require `category > 0`, i.e. the same $c\bar{c}$ vertex. Same-system pairs with `category == 0` are kept separately as class C1 (`*_samesys_diffpair`, ~1% of prompt OS pairs).

### Heavy-Flavor Hadron Identification
- `isBHadron(pid)`: Checks `abs(pid) > 100` with 3rd digit `5` (bottom mesons `5xx`) or 4th digit `5` excluding diquarks (`(apid/10)%10 != 0`, rejecting `5x0x`).
- `isCHadron(pid)`: Excludes `abs(pid) == 421` (the $D^0$ itself) and charm diquarks (`4x0x`), matching heavier charm mesons (`4xx`, e.g., $D^*$, $D_s$) and charm baryons (`4xxx`, e.g., $\Lambda_c^+$).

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
| `DDbar.C` `debug` CLI arg | `bool debug = argv[7];` converted a non-null `char*` pointer to `true` regardless of `"false"`. | Replaced with `parseBoolFlag(argv[7])`. |
| `DDbar.C` recursion & loops | `create_ancestor_list` lacked a `visited` set; empty `D0_indices` risked `D0_indices.size()-1` unsigned underflow if unguarded. | Added `std::unordered_set<int>& visited` and early `if (D0_indices.size() < 2) continue;`. |
| `DDbar.C` output schema | `TNtuple` only supported 15 floats (no `delta_phi`, `xT`, `is_OS`, `pt_pair`, `m_pair`, `nCh`, `hRunInfo`). | Upgraded to `TTree` (`ddbar`) with `pt1 >= pt2` ordering + `hadd`-safe `TH1D` `hRunInfo`. |
| `DDbar.C` EvtGen paths | Hardcoded `/home/wxie/.conda/envs/...` failed in `miniconda3/envs/brian2`. | Resolved dynamically via `EVTGEN_ROOT` $\to$ `CONDA_PREFIX/share/EvtGen` $\to$ fallback, with existence check. |
| `Makefile.inc` | Hardcoded `PY_HOME`, `$PY_HOME` missing parens on `PREFIX_SHARE`, missing `ROOT_LIB` for `-Wl,-rpath,$(ROOT_LIB)`. | `PY_HOME ?= $(if $(CONDA_PREFIX),...)`, `$(PY_HOME)`, and `ROOT_LIB=$(ROOTSYS)/lib`. |
| `slum_sub_ddbar.py` | Passed 6 args to `DDbar` (missing `debug`), causing immediate argument-count failure on Slurm. | Added `argparse` CLI, `--dry-run`, and passes all 9 args including `debug`, `eCM`, `pTHatMin`. |

---

## 4. Extension Cookbook

### Adding a New Pair Observable
1. Add `Float_t b_<name>` (or `Int_t`/`Bool_t`) and `ddbar->Branch("<name>", &b_<name>, "<name>/F");` in `DDbar.C`.
2. Compute `b_<name>` in the ordered pair loop (`p1` leading, `p2` subleading).
3. Book corresponding `TH1D` histograms (raw, `*_norm`, `*_xsec`) in `analyze_DDbar.C` and update `README.md`.

### Adding a New PYTHIA8 Tune (e.g., CMS CP5)
1. Add an `else if (tune == "CP5")` block in `DDbar.C` (and sync `LcD0ratio.C` if needed).
2. Add `"CP5"` to `--tune` choices in `slum_sub_ddbar.py`.
3. Update the tune table in `README.md`.

### Supporting $\hat{p}_T$-hat Binned Production
- `DDbar.C` already accepts `pTHatMin` as optional CLI argument #9 (`slum_sub_ddbar.py --pthat-min`).
- To combine multiple $\hat{p}_T$ slices, record `pTHat` (`pythia.info.pTHat()`) or event weight (`pythia.info.weight()`) in `ddbar` and weight each slice by $\sigma_{\text{gen}} / N_{\text{accepted}}$ instead of unweighted `hadd`.

### Extending to Other Heavy-Flavor Pairs ($D^+D^-$, $\Lambda_c^+\bar{\Lambda}_c^-$)
- Generalize the `std::abs(pid) == 421` filter in `DDbar.C` (or pass target PDG ID via CLI).
- Update `isCHadron(pid)` so the target hadron's own PDG ID is excluded from `chadr_decay` self-feeddown.

---

## 5. Verification Checklist

> [!NOTE]
> In PYTHIA 8.312, `ColourReconnection:mode = 1` with `allowJunctions = on` (`CR2`) can occasionally segfault inside `pythia.next()` during junction splitting on high-event `SoftQCD:nonDiffractive` runs (~1 in 10k–30k events), whereas `Monash` is unaffected.

Before committing changes:
1. Build cleanly: `make clean && make DDbar && make LcD0ratio`.
2. Run a 10k-event `HardQCD_ccbar` smoke test and confirm `delta_phi` $\in [-\pi/2, 3\pi/2]$, `xT` $\in (0, 1]$, `pt1 >= pt2`, `same_hard_scattering` consistency, and FCR dominance.
3. Run a 50k-event `SoftQCD_Nondiff_ON` test (`CP5`, 5.36 TeV) and confirm all four categories (`0, 1, 2, 3`) are populated with physically ordered $\langle\Delta\phi\rangle$: $\text{FCR} > \text{FEX} > \text{GSP}$.
4. Run a 500-event `useEvtGen = true` smoke test to confirm EvtGen linkage and decay files.
5. Run `python3 slum_sub_ddbar.py --dry-run --njobs 2 --base-dir /tmp/test_ddbar_sub`.
6. Clean temporary `.root`, log, and plot test outputs before committing (`git status`).
