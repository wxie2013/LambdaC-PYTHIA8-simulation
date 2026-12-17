#!/usr/bin/env bash
# Run N_JOBS DDbar jobs in parallel on this machine and merge them with hadd.
#
# Usage: ./run_DDbar_parallel.sh [N_JOBS] [NEVT_PER_JOB] [PHYS_PROC] [TUNE] [ECM] [USE_EVTGEN] [PTHAT_MIN] [SEED_OFFSET]
#   defaults:                     28       750000         SoftQCD_Nondiff_ON CP5  5360  false        0           0
# Seeds are SEED_OFFSET+1 ... SEED_OFFSET+N_JOBS. When adding statistics to a sample, use a new
# SEED_OFFSET (e.g. previous offset + previous N_JOBS): identical seeds reproduce identical events.
# Environment: OUT_DIR (default: <repo>/output), FORCE=1 to overwrite an existing merged file.
# Output: ${OUT_DIR}/ddbar_<proc>_<tune>_<eCM>GeV[_pTHatMin<X>][_EvtGen]_<N_JOBS>x<NEVT>_seed<first>.root
#         (<proc> = SoftQCD, HardQCD or HardQCD_ccbar); per-job logs kept in ${OUT_DIR}/logs/<same tag>/.
set -euo pipefail

usage() { sed -n '2,10p' "$0" | sed 's/^# \{0,1\}//'; }
die() { echo "ERROR: $*" >&2; exit 1; }
is_uint() { [[ "$1" =~ ^(0|[1-9][0-9]*)$ ]]; }
is_number() { [[ "$1" =~ ^([0-9]+([.][0-9]*)?|[.][0-9]+)([eE][+-]?[0-9]+)?$ ]]; }

if [[ "${1:-}" == "-h" || "${1:-}" == "--help" ]]; then usage; exit 0; fi
[[ $# -le 8 ]] || { usage >&2; die "too many arguments ($#)"; }

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
DDBAR="${SCRIPT_DIR}/DDbar"

N_JOBS="${1:-28}"
NEVT_PER_JOB="${2:-750000}"
PHYS_PROC="${3:-SoftQCD_Nondiff_ON}"
TUNE="${4:-CP5}"
ECM="${5:-5360}"
USE_EVTGEN="${6:-false}"
PTHAT_MIN="${7:-0}"
SEED_OFFSET="${8:-0}"
OUT_DIR="${OUT_DIR:-${SCRIPT_DIR}/output}"
FORCE="${FORCE:-0}"

# ---- Validate the inputs before anything is created or launched.
{ is_uint "${N_JOBS}" && (( N_JOBS >= 1 )); } || die "N_JOBS must be a positive integer (got '${N_JOBS}')"
{ is_uint "${NEVT_PER_JOB}" && (( NEVT_PER_JOB >= 1 && NEVT_PER_JOB <= 2147483647 )); } \
    || die "NEVT_PER_JOB must be an integer in [1, 2147483647] (got '${NEVT_PER_JOB}')"
is_uint "${SEED_OFFSET}" || die "SEED_OFFSET must be a non-negative integer (got '${SEED_OFFSET}')"
(( SEED_OFFSET + N_JOBS <= 900000000 )) || die "SEED_OFFSET + N_JOBS must be <= 900000000 (PYTHIA seed limit)"
case "${PHYS_PROC}" in
    SoftQCD_Nondiff_ON) PROC_TAG="SoftQCD" ;;
    HardQCD_ON) PROC_TAG="HardQCD" ;;
    HardQCD_ccbar) PROC_TAG="HardQCD_ccbar" ;;
    *) die "PHYS_PROC must be SoftQCD_Nondiff_ON, HardQCD_ON or HardQCD_ccbar (got '${PHYS_PROC}')" ;;
esac
case "${TUNE}" in
    Monash | CUETP8M1 | CR0 | CR2 | CP5) ;;
    *) die "TUNE must be Monash, CUETP8M1, CR0, CR2 or CP5 (got '${TUNE}')" ;;
esac
case "${USE_EVTGEN}" in
    true | True | TRUE | 1) USE_EVTGEN=true ;;
    false | False | FALSE | 0) USE_EVTGEN=false ;;
    *) die "USE_EVTGEN must be true/false/1/0 (got '${USE_EVTGEN}')" ;;
esac
{ is_number "${ECM}" && awk -v x="${ECM}" 'BEGIN { exit !(x + 0 > 0) }'; } || die "ECM must be a number > 0 (got '${ECM}')"
is_number "${PTHAT_MIN}" || die "PTHAT_MIN must be a number >= 0 (got '${PTHAT_MIN}')"
PTHAT_POSITIVE=false
if awk -v x="${PTHAT_MIN}" 'BEGIN { exit !(x + 0 > 0) }'; then PTHAT_POSITIVE=true; fi
if [[ "${PHYS_PROC}" == "HardQCD_ON" ]] && ! awk -v x="${PTHAT_MIN}" 'BEGIN { exit !(x + 0 >= 1) }'; then
    die "HardQCD_ON requires PTHAT_MIN >= 1 GeV (below PhaseSpace:pTHatMinDiverge = 1 GeV PYTHIA clamps pTHatMin, sigmaGen ~ 540-600 mb)"
fi
[[ -x "${DDBAR}" ]] || die "${DDBAR} not found or not executable; run 'make DDbar' first"

# ---- Names: the full configuration, job layout and first seed are part of the merged-file name.
fmt_num() { awk -v x="$1" 'BEGIN { printf "%g", x + 0 }'; }
TAG="${PROC_TAG}_${TUNE}_$(fmt_num "${ECM}")GeV"
if [[ "${PTHAT_POSITIVE}" == true ]]; then TAG+="_pTHatMin$(fmt_num "${PTHAT_MIN}")"; fi
if [[ "${USE_EVTGEN}" == true ]]; then TAG+="_EvtGen"; fi
FIRST_SEED=$((SEED_OFFSET + 1))
LAST_SEED=$((SEED_OFFSET + N_JOBS))
RUN_TAG="${TAG}_${N_JOBS}x${NEVT_PER_JOB}_seed${FIRST_SEED}"
MERGED_FILE="${OUT_DIR}/ddbar_${RUN_TAG}.root"
JOBS_DIR="${OUT_DIR}/jobs/${RUN_TAG}"
LOG_DIR="${OUT_DIR}/logs/${RUN_TAG}"

# ---- Overwrite protection (checked before any job starts).
if [[ -e "${MERGED_FILE}" && "${FORCE}" != 1 ]]; then
    die "${MERGED_FILE} already exists. Use another SEED_OFFSET, or FORCE=1 to overwrite it."
fi
for dir in "${JOBS_DIR}" "${LOG_DIR}"; do
    if [[ -d "${dir}" && -n "$(ls -A "${dir}")" ]]; then
        if [[ "${FORCE}" == 1 ]]; then
            rm -rf "${dir}"
        else
            die "${dir} is not empty (previous or running job with the same tag?). Inspect/remove it, or FORCE=1."
        fi
    fi
done

if [[ -z "${PYTHIA8DATA:-}" && -n "${CONDA_PREFIX:-}" && -d "${CONDA_PREFIX}/share/Pythia8/xmldoc" ]]; then
    export PYTHIA8DATA="${CONDA_PREFIX}/share/Pythia8/xmldoc"
fi
if [[ -z "${EVTGEN_ROOT:-}" && -n "${CONDA_PREFIX:-}" && -d "${CONDA_PREFIX}/share/EvtGen" ]]; then
    export EVTGEN_ROOT="${CONDA_PREFIX}/share/EvtGen"
fi

mkdir -p "${JOBS_DIR}"

NCPU="$(nproc 2>/dev/null || echo 0)"
if (( NCPU > 0 && N_JOBS > NCPU )); then
    echo "WARNING: ${N_JOBS} jobs on ${NCPU} CPUs; jobs will share cores."
fi
echo "Launching ${N_JOBS} parallel DDbar jobs (${NEVT_PER_JOB} events each = $((N_JOBS * NEVT_PER_JOB)) total)..."
echo "Process=${PHYS_PROC}, Tune=${TUNE}, eCM=${ECM} GeV, EvtGen=${USE_EVTGEN}, pTHatMin=${PTHAT_MIN} GeV, seeds=${FIRST_SEED}..${LAST_SEED}"

pids=()
seeds=()
cleanup_on_signal() {
    echo "Interrupted; terminating ${#pids[@]} running DDbar job(s)..." >&2
    if (( ${#pids[@]} > 0 )); then kill "${pids[@]}" 2>/dev/null || true; fi
    exit 130
}
trap cleanup_on_signal INT TERM
for ((i = 1; i <= N_JOBS; ++i)); do
    seed=$((SEED_OFFSET + i))
    "${DDBAR}" "${JOBS_DIR}/job_${seed}.root" "${NEVT_PER_JOB}" "${seed}" "${USE_EVTGEN}" "${PHYS_PROC}" "${TUNE}" false "${ECM}" "${PTHAT_MIN}" > "${JOBS_DIR}/job_${seed}.log" 2>&1 &
    pids+=($!)
    seeds+=("${seed}")
done

failed=0
for idx in "${!pids[@]}"; do
    pid="${pids[$idx]}"
    seed="${seeds[$idx]}"
    if ! wait "${pid}"; then
        echo "ERROR: job_${seed} (PID ${pid}) failed! Tail of log:"
        tail -n 20 "${JOBS_DIR}/job_${seed}.log" || true
        failed=1
    fi
done
trap - INT TERM

if [[ "${failed}" -ne 0 ]]; then
    echo "Aborting hadd due to failed jobs. Job outputs and logs are kept in ${JOBS_DIR}"
    exit 1
fi

echo "All ${N_JOBS} jobs finished. Merging into ${MERGED_FILE}..."
HADD_OPTS=()
if [[ "${FORCE}" == 1 ]]; then HADD_OPTS=(-f); fi
hadd ${HADD_OPTS[@]+"${HADD_OPTS[@]}"} "${MERGED_FILE}" "${JOBS_DIR}"/job_*.root

# Keep the per-job logs (PYTHIA error statistics, cross sections); drop the merged inputs.
mkdir -p "${LOG_DIR}"
mv "${JOBS_DIR}"/job_*.log "${LOG_DIR}/"
rm -f "${JOBS_DIR}"/job_*.root
rmdir "${JOBS_DIR}" 2>/dev/null || true
rmdir "${OUT_DIR}/jobs" 2>/dev/null || true

echo "Merged output ready: ${MERGED_FILE}"
echo "Per-job logs: ${LOG_DIR}/"
echo "Analyze, e.g.: root -l -b -q 'analyze_DDbar.C(\"${MERGED_FILE}\", \"root_file/DDbar_dphi_xT_${RUN_TAG}.root\")'"
