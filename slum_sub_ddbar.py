#!/usr/bin/env python3
"""Submit Slurm jobs for the PYTHIA8 (+EvtGen) D0-D0bar simulation (DDbar).

Each job script is self-contained: it sets up the conda env that DDbar was built
against (no CMSSW unless --cmssw-dir is given), stops on the first error
(set -euo pipefail) and checks the PYTHIA/EvtGen data files before running DDbar.

Seeds are seed_offset + 1 ... seed_offset + njobs and are part of every file name.
Use a new --seed-offset when adding statistics to an existing sample: identical
seeds (same settings and binary) reproduce identical events, so a merge would
silently double count.

Layout of one configuration (tag = <process>_<tune>_<eCM>GeV[_pTHatMin<X>][_EvtGen]):
    <base-dir>/<tag>/job_<seed>.root                 DDbar output (ddbar, hRunInfo, jobinfo)
    <base-dir>/<tag>/log/job_<seed>.out              stdout
    <base-dir>/<tag>/err/job_<seed>.err              stderr
    <base-dir>/<tag>/job_file/job_<seed>.sub         generated job script
    <base-dir>/<tag>/job_file/job_<seed>.submitted   written after sbatch (Slurm job id)

Workflow: --dry-run first, then one short real job in a separate test directory
(--njobs 1 --nevt 10000 --base-dir <scratch>/ddbar_test) and check its log and
`sacct -j <id> -o JobID,State,MaxRSS,Elapsed`, then the full submission.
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
MAX_NEVT = 2147483647  # DDbar nevt is a 32-bit int
PROCESS_TAGS = {
    "SoftQCD_Nondiff_ON": "SoftQCD",
    "HardQCD_ON": "HardQCD",
    "HardQCD_ccbar": "HardQCD_ccbar",
}
SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))


def fmt_num(value):
    """Compact number for file and directory names: 5360.0 -> '5360', 2.5 -> '2.5'."""
    return "{:g}".format(value)


def config_tag(args):
    tag = "{}_{}_{}GeV".format(PROCESS_TAGS[args.process], args.tune, fmt_num(args.ecm))
    if args.pthat_min > 0:
        tag += "_pTHatMin{}".format(fmt_num(args.pthat_min))
    if args.evtgen == "true":
        tag += "_EvtGen"
    return tag


def has_pythia_xml(prefix):
    return bool(prefix) and os.path.isfile(
        os.path.join(prefix, "share", "Pythia8", "xmldoc", "Index.xml")
    )


def binary_mentions(path, text):
    """True if the binary embeds `text` (DDbar embeds its build env in RPATH and BUILD_ENV_PREFIX)."""
    try:
        with open(path, "rb") as fbin:
            return text.encode("utf-8") in fbin.read()
    except OSError:
        return False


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
    job_name = "ddbar_{}".format(seed)
    out_root = os.path.join(run_dir, "job_{}.root".format(seed))
    lines = [
        "#!/bin/bash",
        "#SBATCH --job-name={}".format(job_name),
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
    if args.pythia8data:
        pythia8data_line = "export PYTHIA8DATA={}".format(q(args.pythia8data))
    else:
        pythia8data_line = 'export PYTHIA8DATA="${CONDA_PREFIX}/share/Pythia8/xmldoc"'
    lines += [
        "# Runtime environment: the conda env DDbar was built against.",
        "export CONDA_PREFIX={}".format(q(args.env_prefix)),
        'export PATH="${CONDA_PREFIX}/bin:${PATH}"',
        'export LD_LIBRARY_PATH="${CONDA_PREFIX}/lib${LD_LIBRARY_PATH:+:${LD_LIBRARY_PATH}}"',
        pythia8data_line,
        'export EVTGEN_ROOT="${CONDA_PREFIX}/share/EvtGen"',
        'if [[ ! -r "${PYTHIA8DATA}/Index.xml" ]]; then',
        '    echo "ERROR: ${PYTHIA8DATA}/Index.xml not readable (check --env-prefix/--pythia8data)" >&2',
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
        for x in (
            args.exec_path,
            out_root,
            args.nevt,
            seed,
            args.evtgen,
            args.process,
            args.tune,
            args.debug,
            repr(args.ecm),
            repr(args.pthat_min),
        )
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
    if not math.isfinite(args.pthat_min) or args.pthat_min < 0:
        errors.append("--pthat-min must be a finite number >= 0")
    elif args.process == "HardQCD_ON" and args.pthat_min < 1.0:
        errors.append(
            "HardQCD_ON requires --pthat-min >= 1 GeV (DDbar refuses pTHatMin < 1: "
            "below PhaseSpace:pTHatMinDiverge = 1 GeV PYTHIA clamps pTHatMin, sigmaGen ~ 540-600 mb)"
        )
    if not (os.path.isfile(args.exec_path) and os.access(args.exec_path, os.X_OK)):
        errors.append("DDbar binary not found or not executable: {} (run 'make DDbar')".format(args.exec_path))
    if not args.env_prefix:
        errors.append("no conda env: activate the env used to build DDbar or pass --env-prefix")
    elif not args.pythia8data and not has_pythia_xml(args.env_prefix):
        errors.append(
            "{}/share/Pythia8/xmldoc/Index.xml not found (check --env-prefix or pass --pythia8data)".format(
                args.env_prefix
            )
        )
    elif os.path.isfile(args.exec_path) and not binary_mentions(args.exec_path, args.env_prefix):
        warnings.append(
            "{} does not reference {}: was DDbar built in a different env?".format(args.exec_path, args.env_prefix)
        )
    if args.pythia8data and not os.path.isfile(os.path.join(args.pythia8data, "Index.xml")):
        errors.append("--pythia8data {} has no Index.xml".format(args.pythia8data))
    if args.evtgen == "true" and args.env_prefix:
        evtgen_dir = os.path.join(args.env_prefix, "share", "EvtGen")
        for name in ("DECAY.DEC", "evt.pdl"):
            if not os.path.isfile(os.path.join(evtgen_dir, name)):
                errors.append("EvtGen file missing: {}".format(os.path.join(evtgen_dir, name)))
    if args.cmssw_dir and not os.path.isdir(args.cmssw_dir):
        errors.append("--cmssw-dir {} does not exist".format(args.cmssw_dir))
    if args.tune in ("CR0", "CR2"):
        warnings.append(
            "{} (ColourReconnection:mode = 1 with junctions) crashes inside pythia.next() with PYTHIA 8.312 "
            "(infinite recursion in ColourReconnection::addJunctionIndices; measured about once per 30k "
            "SoftQCD events), and a crashed job leaves an unreadable ROOT file. In SoftQCD a job survives "
            "with probability ~exp(-nevt/30000) ({:.0%} for --nevt {}). Use CP5/Monash/CUETP8M1, or short "
            "jobs merged with 'hadd -k' (hRunInfo/jobinfo then count only the merged jobs).".format(
                args.tune, math.exp(-args.nevt / 30000.0), args.nevt)
        )
    return errors, warnings


def submit_jobs(args):
    args.base_dir = os.path.abspath(args.base_dir)
    args.exec_path = os.path.abspath(args.exec_path)
    if args.env_prefix:
        args.env_prefix = os.path.abspath(args.env_prefix)
    if args.pythia8data:
        args.pythia8data = os.path.abspath(args.pythia8data)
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
        marker = os.path.join(run_dir, "job_file", "job_{}.submitted".format(seed))
        with open(marker, "w") as fmark:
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
              "--njobs 1 --nevt 10000 --base-dir <scratch>/ddbar_test, then check its log and MaxRSS.")
    else:
        cr_crash = args.tune in ("CR0", "CR2")
        print("Merge when done: hadd {}<merged>.root {}".format("-k " if cr_crash else "",
                                                               os.path.join(run_dir, "job_*.root")))
        if cr_crash:
            print("  (-k skips the unreadable files of crashed jobs; hRunInfo/jobinfo count only the merged jobs)")


def parse_args():
    parser = argparse.ArgumentParser(
        description="Submit Slurm jobs for the PYTHIA8 DDbar simulation",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    parser.add_argument("--njobs", type=int, default=1000, help="Number of Slurm jobs")
    parser.add_argument("--nevt", type=int, default=1000000, help="Events per job")
    parser.add_argument(
        "--seed-offset", type=int, default=0,
        help="Seeds are seed_offset+1 ... seed_offset+njobs; use a new offset when adding statistics",
    )
    parser.add_argument("--base-dir", default="/scratch/bell/wxie/ddbar", help="Output base directory")
    parser.add_argument(
        "--process", default="SoftQCD_Nondiff_ON", choices=sorted(PROCESS_TAGS), help="PYTHIA8 physics process"
    )
    parser.add_argument(
        "--tune", default="CP5", choices=["Monash", "CUETP8M1", "CR0", "CR2", "CP5"],
        help="PYTHIA8 tune (CR0/CR2 crash about once per 30k SoftQCD events with PYTHIA 8.312)",
    )
    parser.add_argument("--evtgen", default="false", choices=["true", "false"], help="Enable EvtGen decays")
    parser.add_argument("--debug", default="false", choices=["true", "false"], help="Enable debug output")
    parser.add_argument("--ecm", type=float, default=5360.0, help="pp collision energy sqrt(s) in GeV")
    parser.add_argument(
        "--pthat-min", type=float, default=0.0, help="PhaseSpace:pTHatMin in GeV (must be >= 1 for HardQCD_ON)"
    )
    parser.add_argument("--account", default="standby", help="Slurm allocation account")
    parser.add_argument("--time", default="4:00:00", help="Slurm wall-time limit")
    parser.add_argument(
        "--mem", default="1G",
        help="Slurm memory per job (measured max RSS: 0.36 GB without, 0.39 GB with EvtGen; "
        "check sacct MaxRSS of the 1-job test)",
    )
    parser.add_argument(
        "--env-prefix", default=os.environ.get("CONDA_PREFIX", ""),
        help="Conda env with PYTHIA8/EvtGen/ROOT that DDbar was built against (default: $CONDA_PREFIX)",
    )
    parser.add_argument(
        "--pythia8data", default="",
        help="PYTHIA8DATA xmldoc path (default: <env-prefix>/share/Pythia8/xmldoc)",
    )
    parser.add_argument(
        "--cmssw-dir", default="",
        help="Optional CMSSW area to source (scramv1 runtime) before the conda env; empty = no CMSSW",
    )
    parser.add_argument(
        "--exec-path", default=os.path.join(SCRIPT_DIR, "DDbar"), help="Path to the compiled DDbar binary"
    )
    parser.add_argument("--force", action="store_true", help="Resubmit seeds that already have output")
    parser.add_argument("--dry-run", action="store_true", help="Write the job scripts without calling sbatch")
    return parser.parse_args()


if __name__ == "__main__":
    submit_jobs(parse_args())
