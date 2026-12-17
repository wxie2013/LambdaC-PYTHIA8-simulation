# Workspace Agent Rules (`LambdaC-PYTHIA8-simulation`)

## Environment & Build Commands
- This workspace lives in WSL Ubuntu-26.04 (`/home/wxie/LambdaC-PYTHIA8-simulation`). From Windows PowerShell, invoke build/ROOT commands via `wsl -d Ubuntu-26.04 -- bash -lc "cd ~/LambdaC-PYTHIA8-simulation && <cmd>"`.
- The `brian2` conda environment provides PYTHIA8, EvtGen, HepMC3, `g++`, and ROOT (`CONDA_PREFIX` is set and `root-config` is on `PATH` in WSL login shells; the Makefiles take PYTHIA8/EvtGen from `$CONDA_PREFIX` and ROOT from `root-config`).
- Build targets: `make DDbar` and `make LcD0ratio` (`.DDbar.version` / `.LcD0ratio.version` rebuild automatically when `GIT_VERSION` changes across commits; use `make clean` before full rebuilds).
- Known issue: tunes `CR0`/`CR2` crash inside `pythia.next()` with PYTHIA 8.312 (about once per 30k SoftQCD events; exit 139, unreadable output). Production uses `CP5`; CR samples need short jobs merged with `hadd -k`.

## Physics & Code Invariants (Do Not Break)
- **Pair ordering**: Every entry in `TTree "ddbar"` MUST satisfy `pt1 >= pt2` (particle `1` is leading, particle `2` is subleading). `pid1`, `y1`, `eta1`, `phi1`, `chadr_decay1`, `bhadr_decay1` must belong to particle `1`, and `*2` to particle `2`.
- **`xT` definition**: `xT = pt2 / pt1` (`pT_subleading / pT_leading`, strictly in `(0, 1]` for `pt1 > 0`).
- **`delta_phi` range**: `delta_phi` MUST be mapped into `[-pi/2, 3*pi/2)` radians from `phi1 - phi2` via `transition_phi()`.
- **Same-hard-scattering consistency**: `parton_sys1`, `parton_sys2` (via `pythia.partonSystems.getSystemOf`), and `same_hard_scattering = (parton_sys1 >= 0 && parton_sys1 == parton_sys2)` MUST be stored in `TTree "ddbar"`. `classifier()` MUST return `0` (Uncorrelated) when `parton_sys1 >= 0 && parton_sys2 >= 0 && parton_sys1 != parton_sys2`. `findPartonSystem` and `classifier`/`findCharmProductionVertices` MUST operate on each D0's own charm-quark chain from `buildOwnCharmChain()` (not the full ancestor list). "Same hard scattering" includes secondary MPI systems.
- **Non-prompt guard**: `is_C_B_hadron_decay()` MUST be evaluated for every D0 before the charm chains are built. A D0 with a b-hadron ancestor gets an empty charm chain and `parton_sys = -1`, so every pair containing one has `category = 0` and `same_hard_scattering = false`. `category`, `parton_sys1/2` and `same_hard_scattering` are therefore defined for prompt D0s only, and analyses MUST select prompt pairs (`!bhadr_decay1 && !bhadr_decay2`) for them.
- **Default $\sqrt{s}$**: `DDbar.C` and `slum_sub_ddbar.py` default to `eCM = 5360.0` GeV (Run 3 pp at 5.36 TeV), overridable via CLI.
- **Ancestor & PDG rules**:
  - `create_ancestor_list` MUST deduplicate with a `visited` set (`std::unordered_set<int>`).
  - Heavy-flavor PDG checks (`isBHadron`, `isCHadron`) MUST exclude diquarks (`5x0x`, `4x0x`), and `isCHadron` MUST exclude `421` ($D^0$) itself.
  - Same-sign pairs (`q1 == q2`) in `classifier()` MUST return `0` (Uncorrelated).
  - `create_ancestor_list` uses BFS order so closest ancestors appear first.
- **`hadd` compatibility**: Keep `TH1D "hRunInfo"` in `DDbar` outputs (`nAccepted`, `sigmaGen_mb`, `nJobs`, `eCM_GeV`) so merged files normalize cross sections accurately in `analyze_DDbar.C`. Also keep `TTree "jobinfo"` with exactly one entry per job (seed, event counts, cross section, configuration, `codeVersion`); its sums must match `hRunInfo`, and its `/C` leaf lengths stay pinned to the buffer size so `hadd` never truncates the strings.
- **CLI synchronization**: Any change to `DDbar.C` CLI arguments MUST be mirrored in `run_DDbar`, `run_DDbar_parallel.sh` and `slum_sub_ddbar.py` (and documented in `README.md`). Parsing stays strict: invalid values are errors (never silent defaults), and `HardQCD_ON` requires `pTHatMin >= 1` GeV (below `PhaseSpace:pTHatMinDiverge = 1` GeV PYTHIA clamps `pTHatMin`).

## Git Hygiene & Safety
- Never commit compiled binaries (`DDbar`, `LcD0ratio`), large generated `.root` datasets, or temporary `figures/` / log outputs.
- Always test Slurm submissions with `python3 slum_sub_ddbar.py --dry-run`, then one short real job in a separate `--base-dir`, before submitting production `sbatch` jobs.
- Never reuse seeds when adding statistics to a sample (`--seed-offset` / `SEED_OFFSET`); identical seeds duplicate events.
- Check new outputs with `root -l -b -q 'check_DDbar_invariants.C+("<file>")'` (expects `ALL INVARIANTS OK`).
- See `README.md` for usage, `DEVELOPMENT.md` for internals, and `.agents/skills/` for step-by-step workflows.
