#!/usr/bin/env bash
# PPG-04 data tree, one job = one line of a job list (one DST_CALOFITTING segment).
#   tree_data.sh <job list> <line from 0> <outdir> <species auau|oo> [events]
# Job list line: <run> <chunk> <DST file> [<DST file> ...]
# Payloads of the run come from calib/<species>/runtable.txt (run smap ue knee_file status) and
# calib/<species>/knee.txt; Au+Au also needs the sEPD event-plane calibration of the run.
# The job fails (exit 1, no output file) unless Fun4All ended normally, read every event of the
# input and no I/O error is in the log. An existing output is never overwritten.
set -eo pipefail

JOBLIST=${1:?Usage: tree_data.sh <job list> <line from 0> <outdir> <species> [events]}
LINE=${2:?line}
OUTDIR=${3:?outdir}
SPECIES=${4:?species}
EVENTS=${5:-0}

source "${PPG04_ANA:?PPG04_ANA not set}/setup.sh"
set -u

read -r RUN CHUNK FILES <<< "$(sed -n "$((LINE + 1))p" "${JOBLIST}")"
if [[ -z "${RUN:-}" || -z "${FILES:-}" ]]; then
    echo "ERROR: no line ${LINE} in ${JOBLIST}"
    exit 1
fi
CALIB="${PPG04_CALIB:-${PPG04_ANA}/calib/${SPECIES}}"
KNEE="${CALIB}/knee.txt"
read -r SMAP UE STATUS <<< "$(awk -v r="${RUN}" '$1 == r { print $2, $3, $5 }' "${CALIB}/runtable.txt")"
if [[ "${STATUS:-}" != "ready" ]]; then
    echo "ERROR: run ${RUN} is not ready in ${CALIB}/runtable.txt"
    exit 1
fi
EP=""
if [[ "${SPECIES}" == "auau" ]]; then
    EP="${PPG04_EPCALIB:?PPG04_EPCALIB not set}/${RUN}/SEPD_EventPlaneCalib-ana588_pcdb004_v001-${RUN}.root"
fi

OUT="${OUTDIR}/ppg04tree_${SPECIES}_${RUN}_${CHUNK}.root"
if [[ -e "${OUT}" ]]; then
    echo "ERROR: ${OUT} exists, not overwritten"
    exit 1
fi
mkdir -p "${OUTDIR}/counts"

SCR=${_CONDOR_SCRATCH_DIR:-$(mktemp -d)}
cd "${SCR}"
tr ' ' '\n' <<< "${FILES}" > in.list
echo "host $(hostname) run ${RUN} chunk ${CHUNK} files $(wc -l < in.list) events ${EVENTS} start $(date '+%F %T')"

root -l -b -q "${PPG04_ANA}/macros/fun4all/data/Fun4All_PPG04Tree_Data.C(${EVENTS}, \"in.list\", \"tree.root\", \"${KNEE}\", \"${SMAP}\", \"${UE}\", \"${EP}\", \"${SPECIES}\", \"counts.txt\", \"${PPG04_CDBTAG}\")" 2>&1 | tee job.log | grep -v -e '^$' | tail -n 400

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
sed "s/^/COUNT /" counts.txt
cp counts.txt "${OUTDIR}/counts/counts_${SPECIES}_${RUN}_${CHUNK}.txt"
cp tree.root "${OUT}.tmp"
mv "${OUT}.tmp" "${OUT}"
echo "OK run ${RUN} chunk ${CHUNK} read ${NREAD} size $(stat -c %s "${OUT}") end $(date '+%F %T')"
