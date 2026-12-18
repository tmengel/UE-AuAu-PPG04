#!/usr/bin/env bash
# PPG-04 O+O simulation tree, one job = one line of a job list (a block of standard run-35 DST segments).
#   tree_sim_oo.sh <job list> <line from 0> <outdir> <mode embed|hijing> [events]
# Job list line: <sample> <chunk> <DST_CALO_CLUSTER file> [<DST_CALO_CLUSTER file> ...]
# The DST_GLOBAL, DST_MBD_EPD and (mode embed) DST_TRUTH_JET files of the same segments are found by
# replacing /calocluster/ and DST_CALO_CLUSTER in the path (global, mbdepd, jets). All inputs are copied
# to the scratch directory first. Payloads: calib/oo_sim/runtable.txt (variant smap ue status, variant
# "unscaled") and calib/oo_sim/knee.txt.
# The job fails (exit 1, no output file) unless Fun4All ended normally, read every event of the
# input and no I/O error is in the log. An existing output is never overwritten.
set -eo pipefail

JOBLIST=${1:?Usage: tree_sim_oo.sh <job list> <line from 0> <outdir> <mode> [events]}
LINE=${2:?line}
OUTDIR=${3:?outdir}
MODE=${4:?mode}
EVENTS=${5:-0}

source "${PPG04_ANA:?PPG04_ANA not set}/setup.sh"
set -u

read -r SAMPLE CHUNK FILES <<< "$(sed -n "$((LINE + 1))p" "${JOBLIST}")"
if [[ -z "${SAMPLE:-}" || -z "${FILES:-}" ]]; then
    echo "ERROR: no line ${LINE} in ${JOBLIST}"
    exit 1
fi
CALIB="${PPG04_CALIB:-${PPG04_ANA}/calib/oo_sim}"
KNEE="${CALIB}/knee.txt"
read -r SMAP UE STATUS <<< "$(awk '$1 == "unscaled" { print $2, $3, $4 }' "${CALIB}/runtable.txt")"
if [[ "${STATUS:-}" != "ready" ]]; then
    echo "ERROR: variant unscaled is not ready in ${CALIB}/runtable.txt"
    exit 1
fi

OUT="${OUTDIR}/ppg04tree_sim_oo_${SAMPLE}_${CHUNK}.root"
if [[ -e "${OUT}" ]]; then
    echo "ERROR: ${OUT} exists, not overwritten"
    exit 1
fi
mkdir -p "${OUTDIR}"

SCR=${_CONDOR_SCRATCH_DIR:-$(mktemp -d)}
cd "${SCR}"
TYPES="calocluster:DST_CALO_CLUSTER global:DST_GLOBAL mbdepd:DST_MBD_EPD"
if [[ "${MODE}" == "embed" ]]; then
    TYPES="${TYPES} jets:DST_TRUTH_JET"
fi
echo "host $(hostname) sample ${SAMPLE} mode ${MODE} chunk ${CHUNK} files $(wc -w <<< "${FILES}") events ${EVENTS} install ${INSTALLDIR} start $(date '+%F %T')"
: > in.list
for F in ${FILES}; do
    for T in ${TYPES}; do
        SRC="${F/\/calocluster\///${T%%:*}/}"
        SRC="${SRC/DST_CALO_CLUSTER/${T##*:}}"
        cp "${SRC}" .
    done
    echo "${SCR}/$(basename "${F}")" >> in.list
done
echo "staged $(date '+%F %T')"

root -l -b -q "${PPG04_ANA}/macros/fun4all/sim/Fun4All_PPG04Tree_SimOO.C(${EVENTS}, \"in.list\", \"tree.root\", \"${MODE}\", \"${KNEE}\", \"${SMAP}\", \"${UE}\")" 2>&1 | tee job.log | grep -v -e '^$' | tail -n 200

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
