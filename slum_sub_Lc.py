#!/usr/bin/env python3
"""Submit Slurm jobs for the legacy PYTHIA8 (+EvtGen) Lambda_c/D0 simulation (LcD0ratio).

Each job script is self-contained: it sets up the conda env that LcD0ratio was built
against (no CMSSW unless --cmssw-dir is given), stops on the first error
(set -euo pipefail) and checks the PYTHIA/EvtGen data files before running LcD0ratio.

LcD0ratio arguments: <outfile> <nevt> <seed> <useEvtGen> <phys_process> <tune> [eCM_GeV]

Seeds are seed_offset + 1 ... seed_offset + njobs and are part of every file name.
Use a new --seed-offset when adding statistics to an existing sample: identical
seeds reproduce identical events, so a merge would silently double count.

Layout of one configuration (tag = <process>_<tune>_<eCM>GeV[_EvtGen]):
    <base-dir>/<tag>/job_<seed>.root                 LcD0ratio output
    <base-dir>/<tag>/log/job_<seed>.out              stdout
    <base-dir>/<tag>/err/job_<seed>.err              stderr
    <base-dir>/<tag>/job_file/job_<seed>.sub         generated job script
    <base-dir>/<tag>/job_file/job_<seed>.submitted   written after sbatch (Slurm job id)

Workflow: --dry-run first, then one short real job in a separate test directory
(--njobs 1 --nevt 10000 --base-dir <scratch>/B2Lc_test) and check its log and
`sacct -j <id> -o JobID,State,MaxRSS,Elapsed`, then the full submission.

The default tune is Monash: with PYTHIA 8.312 the CR0/CR2 tunes crash about once per
30k SoftQCD events (see README.txt), so long CR0/CR2 jobs essentially never finish.
Python 3.6+ compatible.
"""
import argparse
import datetime
import math
import os
import shlex
import subprocess
import sys

MAX_SEED = 900000000  # PYTHIA Random:seed upper limit (seed 0 = time-based, not reproducible)
MAX_NEVT = 2147483647  # LcD0ratio nevt is a 32-bit int
PROCESS_TAGS = {"SoftQCD_Nondiff_ON": "SoftQCD", "HardQCD_ON": "HardQCD"}
TUNES = ["Monash", "CUETP8M1", "CR0", "CR2"]
SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))


def config_tag(args):
    tag = "{}_{}_{:g}GeV".format(PROCESS_TAGS[args.process], args.tune, args.ecm)
    if args.evtgen == "true":
        tag += "_EvtGen"
    return tag


def used_seeds(run_dir):
    """Seeds that already have an output (job_<seed>.root) or a submission marker (job_<seed>.submitted)."""
    seeds = set()
    for directory, suffix in ((run_dir, ".root"), (os.path.join(run_dir, "job_file"), ".submitted")):
        if not os.path.isdir(directory):
            continue
        for name in os.listdir(directory):
            stem = name[len("job_"):-len(suffix)] if name.startswith("job_") and name.endswith(suffix) else ""
            if stem.isdigit():
                seeds.add(int(stem))
    return seeds


def build_job_script(args, run_dir, seed):
    q = shlex.quote
    out_root = os.path.join(run_dir, "job_{}.root".format(seed))
    lines = [
        "#!/bin/bash",
        "#SBATCH --job-name=lc_{}".format(seed),
        "#SBATCH --account={}".format(args.account),
        "#SBATCH --time={}".format(args.time),
        "#SBATCH --nodes=1",
        "#SBATCH --ntasks=1",
        "#SBATCH --mem={}".format(args.mem),
        "#SBATCH --output={}".format(os.path.join(run_dir, "log", "job_{}.out".format(seed))),
        "#SBATCH --error={}".format(os.path.join(run_dir, "err", "job_{}.err".format(seed))),
        "set -euo pipefail",
        "",
    ]
    if args.cmssw_dir:
        lines += [
            "# Optional CMSSW runtime (opt-in via --cmssw-dir); conda paths are set afterwards and win.",
            "set +u",
            "cd {}".format(q(args.cmssw_dir)),
            'scram_env="$(scramv1 runtime -sh)"',
            'eval "${scram_env}"',
            "set -u",
            "",
        ]
    lines += [
        "# Runtime environment: the conda env LcD0ratio was built against.",
        "export CONDA_PREFIX={}".format(q(args.env_prefix)),
        'export PATH="${CONDA_PREFIX}/bin:${PATH}"',
        'export LD_LIBRARY_PATH="${CONDA_PREFIX}/lib${LD_LIBRARY_PATH:+:${LD_LIBRARY_PATH}}"',
        'export PYTHIA8DATA="${CONDA_PREFIX}/share/Pythia8/xmldoc"',
        'export EVTGEN_ROOT="${CONDA_PREFIX}/share/EvtGen"',
        'if [[ ! -r "${PYTHIA8DATA}/Index.xml" ]]; then',
        '    echo "ERROR: ${PYTHIA8DATA}/Index.xml not readable (check --env-prefix)" >&2',
        "    exit 1",
        "fi",
    ]
    if args.evtgen == "true":
        lines += [
            'if [[ ! -r "${EVTGEN_ROOT}/DECAY.DEC" || ! -r "${EVTGEN_ROOT}/evt.pdl" ]]; then',
            '    echo "ERROR: EvtGen DECAY.DEC/evt.pdl not readable in ${EVTGEN_ROOT}" >&2',
            "    exit 1",
            "fi",
        ]
    cmd = " ".join(
        q(str(x))
        for x in (args.exec_path, out_root, args.nevt, seed, args.evtgen, args.process, args.tune, repr(args.ecm))
    )
    lines += [
        "",
        'echo "host: $(hostname)  start: $(date)  slurm job: ${SLURM_JOB_ID:-none}"',
        cmd,
        'echo "end: $(date)"',
    ]
    return "\n".join(lines) + "\n"


def validate(args):
    """Return (errors, warnings)."""
    errors = []
    warnings = []
    if args.njobs < 1:
        errors.append("--njobs must be >= 1")
    if not 1 <= args.nevt <= MAX_NEVT:
        errors.append("--nevt must be in [1, {}]".format(MAX_NEVT))
    if args.seed_offset < 0:
        errors.append("--seed-offset must be >= 0")
    elif args.seed_offset + args.njobs > MAX_SEED:
        errors.append("seed_offset + njobs must be <= {} (PYTHIA seed limit)".format(MAX_SEED))
    if not math.isfinite(args.ecm) or args.ecm <= 0:
        errors.append("--ecm must be a finite number > 0")
    if not (os.path.isfile(args.exec_path) and os.access(args.exec_path, os.X_OK)):
        errors.append("LcD0ratio binary not found or not executable: {} (run 'make LcD0ratio')".format(args.exec_path))
    if not args.env_prefix:
        errors.append("no conda env: activate the env used to build LcD0ratio or pass --env-prefix")
    else:
        if not os.path.isfile(os.path.join(args.env_prefix, "share", "Pythia8", "xmldoc", "Index.xml")):
            errors.append("{}/share/Pythia8/xmldoc/Index.xml not found (check --env-prefix)".format(args.env_prefix))
        if args.evtgen == "true":
            for name in ("DECAY.DEC", "evt.pdl"):
                path = os.path.join(args.env_prefix, "share", "EvtGen", name)
                if not os.path.isfile(path):
                    errors.append("EvtGen file missing: {}".format(path))
    if args.cmssw_dir and not os.path.isdir(args.cmssw_dir):
        errors.append("--cmssw-dir {} does not exist".format(args.cmssw_dir))
    if args.tune in ("CR0", "CR2"):
        warnings.append(
            "{} (ColourReconnection:mode = 1 with junctions) crashes inside pythia.next() with PYTHIA 8.312 "
            "(infinite recursion in ColourReconnection::addJunctionIndices; measured about once per 30k "
            "SoftQCD events), and a crashed job leaves an unreadable ROOT file. In SoftQCD a job survives "
            "with probability ~exp(-nevt/30000) ({:.0%} for --nevt {}). Use --nevt <= 10000 per job, merge "
            "with 'hadd -k' and set N_pp in common.h to the events actually merged, or use Monash/CUETP8M1.".format(
                args.tune, math.exp(-args.nevt / 30000.0), args.nevt)
        )
    if args.process == "HardQCD_ON":
        warnings.append(
            "LcD0ratio fixes PhaseSpace:pTHatMin = 0: HardQCD_ON is then regularized but unphysical "
            "(sigmaGen ~ 600 mb). Use it only for shapes at high pT."
        )
    return errors, warnings


def submit_jobs(args):
    args.base_dir = os.path.abspath(args.base_dir)
    args.exec_path = os.path.abspath(args.exec_path)
    if args.env_prefix:
        args.env_prefix = os.path.abspath(args.env_prefix)
    if args.cmssw_dir:
        args.cmssw_dir = os.path.abspath(args.cmssw_dir)

    errors, warnings = validate(args)
    for msg in warnings:
        print("WARNING: " + msg, file=sys.stderr)
    if errors:
        level = "WARNING (dry-run)" if args.dry_run else "ERROR"
        for msg in errors:
            print("{}: {}".format(level, msg), file=sys.stderr)
        if not args.dry_run:
            sys.exit(1)

    run_dir = os.path.join(args.base_dir, config_tag(args))
    seeds = [args.seed_offset + i + 1 for i in range(args.njobs)]

    # Overwrite protection: never resubmit a seed that already has an output or a submission marker.
    taken = used_seeds(run_dir)
    conflicts = sorted(taken.intersection(seeds))
    if conflicts:
        msg = "{} seed(s) already have output or were submitted, e.g. seed {} in {} (next free --seed-offset: {})".format(
            len(conflicts), conflicts[0], run_dir, max(taken)
        )
        if args.force:
            print("WARNING: --force: overwriting; " + msg, file=sys.stderr)
        elif args.dry_run:
            print("WARNING (dry-run): " + msg + "; a real submission would refuse without --force", file=sys.stderr)
        else:
            print("ERROR: " + msg + "; choose another --seed-offset or pass --force", file=sys.stderr)
            sys.exit(1)

    for subdir in ("log", "err", "job_file"):
        os.makedirs(os.path.join(run_dir, subdir), exist_ok=True)

    first_subfile = None
    for seed in seeds:
        subfile = os.path.join(run_dir, "job_file", "job_{}.sub".format(seed))
        with open(subfile, "w") as fsub:
            fsub.write(build_job_script(args, run_dir, seed))
        if first_subfile is None:
            first_subfile = subfile
        if args.dry_run:
            continue
        res = subprocess.run(
            ["sbatch", "--parsable", subfile],
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            universal_newlines=True,
        )
        if res.returncode != 0:
            print("ERROR: sbatch failed for seed {}: {}".format(seed, res.stderr.strip()), file=sys.stderr)
            sys.exit(1)
        job_id = res.stdout.strip().split(";")[0]
        with open(os.path.join(run_dir, "job_file", "job_{}.submitted".format(seed)), "w") as fmark:
            fmark.write("{} {}\n".format(job_id, datetime.datetime.now().isoformat(timespec="seconds")))
        print("submitted seed {} as Slurm job {}".format(seed, job_id))

    print("Run directory: {}".format(run_dir))
    print("Seeds {}..{} ({} jobs x {} events)".format(seeds[0], seeds[-1], args.njobs, args.nevt))
    if args.dry_run:
        print("[dry-run] Wrote {} job scripts to {}; nothing submitted.".format(
            args.njobs, os.path.join(run_dir, "job_file")))
        print("[dry-run] Sample job script ({}):".format(first_subfile))
        with open(first_subfile, "r") as fsub:
            print(fsub.read())
        print("[dry-run] Next: one real short job in a separate test directory, e.g. "
              "--njobs 1 --nevt 10000 --base-dir <scratch>/B2Lc_test, then check its log and MaxRSS.")
    else:
        cr_crash = args.tune in ("CR0", "CR2")
        print("Merge when done: hadd {}<merged>.root {}".format("-k " if cr_crash else "",
                                                               os.path.join(run_dir, "job_*.root")))
        if cr_crash:
            print("  (-k skips the unreadable files of crashed jobs; set N_pp in common.h to "
                  "nevt x the number of files actually merged)")


def parse_args():
    parser = argparse.ArgumentParser(
        description="Submit Slurm jobs for the legacy PYTHIA8 Lambda_c/D0 simulation (LcD0ratio)",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    parser.add_argument("--njobs", type=int, default=1000, help="Number of Slurm jobs")
    parser.add_argument("--nevt", type=int, default=1000000, help="Events per job")
    parser.add_argument(
        "--seed-offset", type=int, default=0,
        help="Seeds are seed_offset+1 ... seed_offset+njobs; use a new offset when adding statistics",
    )
    parser.add_argument("--base-dir", default="/scratch/bell/wxie/B2Lc", help="Output base directory")
    parser.add_argument(
        "--process", default="SoftQCD_Nondiff_ON", choices=sorted(PROCESS_TAGS), help="PYTHIA8 physics process"
    )
    parser.add_argument(
        "--tune", default="Monash", choices=TUNES,
        help="PYTHIA8 tune (CR0/CR2 crash about once per 30k SoftQCD events with PYTHIA 8.312)",
    )
    parser.add_argument("--evtgen", default="false", choices=["true", "false"], help="Enable EvtGen decays")
    parser.add_argument("--ecm", type=float, default=5020.0, help="pp collision energy sqrt(s) in GeV")
    parser.add_argument("--account", default="standby", help="Slurm allocation account")
    parser.add_argument("--time", default="4:00:00", help="Slurm wall-time limit")
    parser.add_argument("--mem", default="1G", help="Slurm memory per job (check sacct MaxRSS of the 1-job test)")
    parser.add_argument(
        "--env-prefix", default=os.environ.get("CONDA_PREFIX", ""),
        help="Conda env with PYTHIA8/EvtGen/ROOT that LcD0ratio was built against (default: $CONDA_PREFIX)",
    )
    parser.add_argument(
        "--cmssw-dir", default="",
        help="Optional CMSSW area to source (scramv1 runtime) before the conda env; empty = no CMSSW",
    )
    parser.add_argument(
        "--exec-path", default=os.path.join(SCRIPT_DIR, "LcD0ratio"), help="Path to the compiled LcD0ratio binary"
    )
    parser.add_argument("--force", action="store_true", help="Resubmit seeds that already have output")
    parser.add_argument("--dry-run", action="store_true", help="Write the job scripts without calling sbatch")
    return parser.parse_args()


if __name__ == "__main__":
    submit_jobs(parse_args())
