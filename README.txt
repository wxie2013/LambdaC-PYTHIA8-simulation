Legacy Lambda_c / D0 prompt-ratio workflow (LcD0ratio)
=======================================================
The maintained D0-D0bar workflow (DDbar) is documented in README.md.

LcD0ratio generates pp events with PYTHIA8 (optionally with EvtGen decays) and writes
the TNtuples Lc and D0 (inclusive), B (b hadrons without a b-hadron daughter), and
B2Lc / B2D0 (Lc / D0 with a b-hadron ancestor anywhere in the decay chain, e.g. also
B -> D* -> D0; mpt, my, mid = pT, y, PDG id of the closest b-hadron ancestor).
Samples made before this change tagged only a direct b-hadron mother, which misses
B -> D* -> D0: in a 20k-event test with the same seed the B2D0 fraction of all D0 rose
from 2.0% to 5.4% with the new tag, so B2Lc/B2D0 (and prompt_ratio.C) results from old
samples differ.

1. Build (in the conda env that provides PYTHIA8, EvtGen, HepMC3 and ROOT):
     make LcD0ratio

2. Run locally:
     ./run        # 4 example jobs in parallel -> o1..o4.root, logs out1..out4;
                  # waits for all of them and exits non-zero if any job failed
   or directly:
     ./LcD0ratio <outfile.root> <nevt> <seed> <useEvtGen: true|false> \
                 <HardQCD_ON|SoftQCD_Nondiff_ON> <Monash|CUETP8M1|CR0|CR2> [eCM in GeV, default 5020]
   EvtGen data files (DECAY.DEC, evt.pdl) are taken from $EVTGEN_ROOT, else from
   $CONDA_PREFIX/share/EvtGen, else from the conda env used at build time.

3. Or submit Slurm jobs (options: python3 slum_sub_Lc.py --help; default tune: Monash):
     python3 slum_sub_Lc.py --dry-run [options]   # writes and prints the job scripts only
     python3 slum_sub_Lc.py --njobs 1 --nevt 10000 --base-dir <scratch>/B2Lc_test [options]
                                                  # one real test job; check its log and sacct MaxRSS
     python3 slum_sub_Lc.py [options]             # submits

4. Merge the per-job outputs (slum_sub_Lc.py prints the exact command):
     hadd tot.root <run_dir>/job_*.root

Known issue: with PYTHIA 8.312 the CR0 and CR2 tunes (ColourReconnection:mode = 1 with
junctions) crash about once per 30k SoftQCD events (stack overflow in
ColourReconnection::addJunctionIndices inside pythia.next()). A crashed job prints no
" cs:" line and leaves an unreadable ROOT file, on which hadd stops: skip such files with
"hadd -k" and set N_pp in common.h to the number of events actually merged
(nevt x the number of merged files). A job survives with probability ~exp(-nevt/30000),
so keep nevt <= 10000 per job for CR0/CR2 SoftQCD production.

Once the above data production is done, run the following macros sequentially:
1. cross_B2Lc.C: inclusive B-hadron, Lc and B->Lc cross section vs. pT
   (update N_pp and sig_pp in common.h to match the input sample)
2. create_weight.C: create weight for B2Lc from FONLL
3. prompt_ratio.C: prompt ratio in PYTHIA and FONLL
