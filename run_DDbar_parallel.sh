#!/usr/bin/env bash
set -euo pipefail

N_JOBS="${1:-28}"
NEVT_PER_JOB="${2:-750000}"
PHYS_PROC="${3:-SoftQCD_Nondiff_ON}"
TUNE="${4:-CP5}"
ECM="${5:-5360}"
USE_EVTGEN="${6:-false}"
PTHAT_MIN="${7:-0}"
OUT_DIR="output"
JOBS_DIR="${OUT_DIR}/jobs"
MERGED_FILE="${OUT_DIR}/ddbar_${PHYS_PROC%%_*}_${TUNE}_${ECM}GeV.root"
if [[ "${PHYS_PROC}" == "SoftQCD_Nondiff_ON" ]]; then
    MERGED_FILE="${OUT_DIR}/ddbar_SoftQCD_${TUNE}_${ECM}GeV.root"
fi

if [[ -z "${PYTHIA8DATA:-}" && -n "${CONDA_PREFIX:-}" && -d "${CONDA_PREFIX}/share/Pythia8/xmldoc" ]]; then
    export PYTHIA8DATA="${CONDA_PREFIX}/share/Pythia8/xmldoc"
fi
if [[ -z "${EVTGEN_ROOT:-}" && -n "${CONDA_PREFIX:-}" && -d "${CONDA_PREFIX}/share/EvtGen" ]]; then
    export EVTGEN_ROOT="${CONDA_PREFIX}/share/EvtGen"
fi

mkdir -p "${JOBS_DIR}"
rm -f "${JOBS_DIR}"/job_*.root "${JOBS_DIR}"/job_*.log

echo "Launching ${N_JOBS} parallel DDbar jobs (${NEVT_PER_JOB} events each = $((N_JOBS * NEVT_PER_JOB)) total)..."
echo "Process=${PHYS_PROC}, Tune=${TUNE}, eCM=${ECM} GeV, EvtGen=${USE_EVTGEN}, pTHatMin=${PTHAT_MIN} GeV"

pids=()
for ((i = 1; i <= N_JOBS; ++i)); do
    ./DDbar "${JOBS_DIR}/job_${i}.root" "${NEVT_PER_JOB}" "${i}" "${USE_EVTGEN}" "${PHYS_PROC}" "${TUNE}" false "${ECM}" "${PTHAT_MIN}" > "${JOBS_DIR}/job_${i}.log" 2>&1 &
    pids+=($!)
done

failed=0
for idx in "${!pids[@]}"; do
    pid="${pids[$idx]}"
    job_id=$((idx + 1))
    if ! wait "${pid}"; then
        echo "ERROR: job_${job_id} (PID ${pid}) failed! Tail of log:"
        tail -n 20 "${JOBS_DIR}/job_${job_id}.log" || true
        failed=1
    fi
done

if [[ "${failed}" -ne 0 ]]; then
    echo "Aborting hadd due to failed jobs."
    exit 1
fi

echo "All ${N_JOBS} jobs finished. Merging into ${MERGED_FILE}..."
hadd -f "${MERGED_FILE}" "${JOBS_DIR}"/job_*.root
rm -rf "${JOBS_DIR}"
echo "Merged output ready: ${MERGED_FILE}"
