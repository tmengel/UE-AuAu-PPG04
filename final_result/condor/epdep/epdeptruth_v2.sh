#!/usr/bin/env bash
# PPG-04 event-plane dependence in the Au+Au simulation against the generator-level and the reconstructed plane
# ( PPG04EPDepTruth_v2.C ), one job = one line of a job list.
#   epdeptruth_v2.sh <job list> <line from 0> <outdir> <truth psi file> <sample> [events]
# Job list line: <name> <tree file> [<tree file> ...]   ->   <outdir>/ppg04epdeptruth_<name>.root
# <sample> = hijing, Jet10, Jet20, Jet30: selects calib/sim/weights_<sample>_v1.root and weights_<sample>_jet_v1.root.
# Trees and the truth file are copied to the local scratch first ( ROOT reads on tg01 are slow, cp is not ) and the
# macro is compiled there. The job fails ( exit 1, no output ) unless the macro prints its OK line. An existing
# output is never overwritten.
set -eo pipefail

JOBLIST=${1:?Usage: epdeptruth_v2.sh <job list> <line from 0> <outdir> <truth psi file> <sample> [events]}
LINE=${2:?line}
OUTDIR=${3:?outdir}
TRUTH=${4:?truth psi file}
SAMPLE=${5:?sample}
EVENTS=${6:--1}

source "${PPG04_ANA:?PPG04_ANA not set}/setup.sh"
set -u

WEIGHTS="${PPG04_ANA}/calib/sim/weights_${SAMPLE}_v1.root"
JET_WEIGHTS="${PPG04_ANA}/calib/sim/weights_${SAMPLE}_jet_v1.root"
if [[ ! -s "${WEIGHTS}" || ! -s "${JET_WEIGHTS}" || ! -s "${TRUTH}" ]]; then
    echo "ERROR: missing ${WEIGHTS}, ${JET_WEIGHTS} or ${TRUTH}"
    exit 1
fi
read -r NAME FILES <<< "$(sed -n "$((LINE + 1))p" "${JOBLIST}")"
if [[ -z "${NAME:-}" || -z "${FILES:-}" ]]; then
    echo "ERROR: no line ${LINE} in ${JOBLIST}"
    exit 1
fi
OUT="${OUTDIR}/ppg04epdeptruthv2_${NAME}.root"
if [[ -e "${OUT}" ]]; then
    echo "ERROR: ${OUT} exists, not overwritten"
    exit 1
fi
mkdir -p "${OUTDIR}"

SCR=${_CONDOR_SCRATCH_DIR:-$(mktemp -d)}
cd "${SCR}"
mkdir -p in
: > in.list
for FILE in ${FILES}; do
    cp "${FILE}" in/
    echo "${SCR}/in/$(basename "${FILE}")" >> in.list
done
cp "${TRUTH}" truthpsi.root
cp "${WEIGHTS}" weights.root
cp "${JET_WEIGHTS}" weights_jet.root
cp "${PPG04_ANA}/macros/analysis/PPG04EPDepTruth_v2.C" .
echo "host $(hostname) name ${NAME} sample ${SAMPLE} files $(wc -l < in.list) bytes $(du -sb in | cut -f1) events ${EVENTS} start $(date '+%F %T')"

root -l -b -q "PPG04EPDepTruth_v2.C+(\"in.list\", \"truthpsi.root\", \"epdeptruth.root\", \"weights.root\", \"weights_jet.root\", \"1.01,1.31,1.34\", ${EVENTS})" 2>&1 | tee job.log | tail -n 40

if ! grep -q '^OK PPG04EPDepTruth_v2' job.log || [[ ! -s epdeptruth.root ]]; then
    echo "ERROR: PPG04EPDepTruth did not finish"
    exit 1
fi
cp epdeptruth.root "${OUT}.tmp"
mv "${OUT}.tmp" "${OUT}"
rm -rf in
echo "OK name ${NAME} size $(stat -c %s "${OUT}") end $(date '+%F %T')"
