#!/usr/bin/env bash
# PPG-04 simulation tree, one job = one line of a job list (a block of PYTHIA-in-HIJING DSTs).
#   tree_sim.sh <job list> <line from 0> <outdir> <mode embed|hijing> <variant> [events]
# Job list line: <sample> <chunk> <DST file> [<DST file> ...]
# <variant> selects the payloads and HIJING scales in calib/sim/runtable.txt
# (variant smap ue s_cemc s_ihcal s_ohcal status); the knee is calib/sim/knee.txt.
# The job fails (exit 1, no output file) unless Fun4All ended normally, read every event of the
# input and no I/O error is in the log. An existing output is never overwritten.
set -eo pipefail

JOBLIST=${1:?Usage: tree_sim.sh <job list> <line from 0> <outdir> <mode> <variant> [events]}
LINE=${2:?line}
OUTDIR=${3:?outdir}
MODE=${4:?mode}
VARIANT=${5:?variant}
EVENTS=${6:-0}

source "${PPG04_ANA:?PPG04_ANA not set}/setup.sh"
set -u

read -r SAMPLE CHUNK FILES <<< "$(sed -n "$((LINE + 1))p" "${JOBLIST}")"
if [[ -z "${SAMPLE:-}" || -z "${FILES:-}" ]]; then
    echo "ERROR: no line ${LINE} in ${JOBLIST}"
    exit 1
fi
CALIB="${PPG04_CALIB:-${PPG04_ANA}/calib/sim}"
KNEE="${CALIB}/knee.txt"
read -r SMAP UE S_CEMC S_IHCAL S_OHCAL STATUS <<< "$(awk -v v="${VARIANT}" '$1 == v { print $2, $3, $4, $5, $6, $7 }' "${CALIB}/runtable.txt")"
if [[ "${STATUS:-}" != "ready" ]]; then
    echo "ERROR: variant ${VARIANT} is not ready in ${CALIB}/runtable.txt"
    exit 1
fi
NAME="${SAMPLE}"
if [[ "${MODE}" == "hijing" ]]; then
    NAME="hijing"
fi

OUT="${OUTDIR}/ppg04tree_sim_${NAME}_${CHUNK}.root"
if [[ -e "${OUT}" ]]; then
    echo "ERROR: ${OUT} exists, not overwritten"
    exit 1
fi
mkdir -p "${OUTDIR}"

SCR=${_CONDOR_SCRATCH_DIR:-$(mktemp -d)}
cd "${SCR}"
tr ' ' '\n' <<< "${FILES}" > in.list
echo "host $(hostname) sample ${SAMPLE} mode ${MODE} variant ${VARIANT} chunk ${CHUNK} files $(wc -l < in.list) events ${EVENTS} install ${INSTALLDIR} start $(date '+%F %T')"

root -l -b -q "${PPG04_ANA}/macros/fun4all/sim/Fun4All_PPG04Tree_Sim.C(${EVENTS}, \"in.list\", \"tree.root\", \"${MODE}\", \"${KNEE}\", \"${SMAP}\", \"${UE}\", ${S_CEMC}, ${S_IHCAL}, ${S_OHCAL})" 2>&1 | tee job.log | grep -v -e '^$' | tail -n 200

if ! grep -q '^Done4All' job.log; then
    echo "ERROR: Fun4All did not finish"
    exit 1
fi
if grep -q -E 'segmentation violation|Could not open|error reading|TFile::ReadBuffer' job.log; then
    echo "ERROR: I/O or crash message in the log"
    exit 1
fi
NREAD=$(awk '/events read, run status/ { print $2 }' job.log)
if [[ "${EVENTS}" == "0" ]]; then
    NIN=$(root -l -b -q "${PPG04_ANA}/macros/checks/count_entries.C(\"in.list\")" | awk '$1 == "INPUT" { print $2 }')
    if [[ -z "${NIN}" || "${NIN}" != "${NREAD}" ]]; then
        echo "ERROR: read ${NREAD} events, input has ${NIN:-unknown}"
        exit 1
    fi
fi
cp tree.root "${OUT}.tmp"
mv "${OUT}.tmp" "${OUT}"
echo "OK sample ${SAMPLE} mode ${MODE} chunk ${CHUNK} read ${NREAD} size $(stat -c %s "${OUT}") end $(date '+%F %T')"
