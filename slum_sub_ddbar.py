import argparse
import os
import subprocess


def build_job_files(
    base_dir,
    job_name,
    nevt,
    seed,
    phys_proc,
    tune,
    use_evtgen,
    debug,
    ecm,
    pthat_min,
    cmssw_dir,
    pythia8data,
    exec_path,
):
    for subdir in ("", "log", "err", "job_file"):
        path = os.path.join(base_dir, subdir) if subdir else base_dir
        os.makedirs(path, exist_ok=True)

    subfile = os.path.join(base_dir, "job_file", f"{job_name}.sub")
    out_root = os.path.join(base_dir, f"{job_name}.root")
    cmd = (
        f"{exec_path} {out_root} {nevt} {seed} {use_evtgen} "
        f"{phys_proc} {tune} {debug} {ecm} {pthat_min}"
    )

    lines = [
        "#!/bin/bash",
        "#SBATCH --nodes=1",
        "#SBATCH --ntasks-per-node=1",
        f"#SBATCH --output={os.path.join(base_dir, 'log', f'{job_name}.out')}",
        f"#SBATCH --error={os.path.join(base_dir, 'err', f'{job_name}.err')}",
        f'#SBATCH --job-name="{job_name}"',
        f"cd {cmssw_dir}",
        "eval `scramv1 runtime -sh`",
        f"export PYTHIA8DATA={pythia8data}",
        cmd,
    ]

    with open(subfile, "w", encoding="utf-8") as fsub:
        fsub.write("\n".join(lines) + "\n")

    return subfile


def submit_jobs(args):
    seed = 1
    first_subfile = None
    for i in range(args.njobs):
        job_name = f"job{i}"
        subfile = build_job_files(
            base_dir=args.base_dir,
            job_name=job_name,
            nevt=args.nevt,
            seed=seed,
            phys_proc=args.process,
            tune=args.tune,
            use_evtgen=args.evtgen,
            debug=args.debug,
            ecm=args.ecm,
            pthat_min=args.pthat_min,
            cmssw_dir=args.cmssw_dir,
            pythia8data=args.pythia8data,
            exec_path=args.exec_path,
        )
        if first_subfile is None:
            first_subfile = subfile

        if not args.dry_run:
            subprocess.run(
                [
                    "sbatch",
                    f"--time={args.time}",
                    "--nodes=1",
                    "-A",
                    args.account,
                    subfile,
                ],
                check=True,
            )
        seed += 1

    if args.dry_run and first_subfile is not None:
        print(f"[dry-run] Generated {args.njobs} job files in {os.path.join(args.base_dir, 'job_file')}")
        print(f"[dry-run] Sample job script ({first_subfile}):")
        with open(first_subfile, "r", encoding="utf-8") as f:
            print(f.read())


def parse_args():
    parser = argparse.ArgumentParser(description="Submit Slurm jobs for PYTHIA8 DDbar simulation")
    parser.add_argument("--njobs", type=int, default=1000, help="Number of Slurm jobs (default: 1000)")
    parser.add_argument("--nevt", type=int, default=1000000, help="Events per job (default: 1000000)")
    parser.add_argument("--base-dir", default="/scratch/bell/wxie/ddbar", help="Output base directory")
    parser.add_argument(
        "--process",
        default="SoftQCD_Nondiff_ON",
        choices=["SoftQCD_Nondiff_ON", "HardQCD_ON", "HardQCD_ccbar"],
        help="PYTHIA8 physics process (default: SoftQCD_Nondiff_ON)",
    )
    parser.add_argument(
        "--tune",
        default="CP5",
        choices=["Monash", "CUETP8M1", "CR0", "CR2", "CP5"],
        help="PYTHIA8 tune (default: CP5; CR2 segfaults in SoftQCD with PYTHIA 8.312)",
    )
    parser.add_argument("--evtgen", default="false", choices=["true", "false"], help="Enable EvtGen decays")
    parser.add_argument("--debug", default="false", choices=["true", "false"], help="Enable debug output")
    parser.add_argument("--ecm", type=float, default=5360.0, help="pp collision energy sqrt(s) in GeV (default: 5360.0)")
    parser.add_argument("--pthat-min", type=float, default=0.0, help="PhaseSpace:pTHatMin in GeV (default: 0.0)")
    parser.add_argument("--account", default="standby", help="Slurm allocation account (default: standby)")
    parser.add_argument("--time", default="4:00:00", help="Slurm wall-time limit (default: 4:00:00)")
    parser.add_argument("--cmssw-dir", default="/home/wxie/CMSSW_12_6_5", help="CMSSW runtime directory")
    parser.add_argument(
        "--pythia8data",
        default="/home/wxie/local_pkgs/py8_evtgen_HepMC/share/Pythia8/xmldoc",
        help="PYTHIA8DATA xmldoc path",
    )
    parser.add_argument(
        "--exec-path",
        default="/home/wxie/LambdaC-PYTHIA8-simulation/DDbar",
        help="Path to compiled DDbar binary",
    )
    parser.add_argument("--dry-run", action="store_true", help="Generate .sub files without calling sbatch")
    return parser.parse_args()


if __name__ == "__main__":
    submit_jobs(parse_args())
