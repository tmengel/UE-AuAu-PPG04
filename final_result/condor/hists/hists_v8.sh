#!/usr/bin/env bash
# PPG-04 histograms from the trees, one job = one line of a job list.
#   hists_v8.sh <job list> <line from 0> <outdir> <weight file or none> <scales em,ih,oh> <sum E_T bins> <sum E_T max> [events] [jet weight file]
# v4 ( 2026-12-29 ): PPG04Hists_v8.C with scale_towers = true ( towers on the data footing ). v3 text: runs PPG04Hists_v8.C ( as v2, with the simulation event weights w_z x w_x of PPG04Weights.C
# applied at fill and E'_T from the HIJING-only towers ). Weight file "none" for data and overlay.
# Job list line: <name> <tree file> [<tree file> ...]   ->   <outdir>/ppg04hists_<name>.root
# The trees are copied to the local scratch first ( ROOT reads on tg01 are slow, cp is not ) and
# the macro is compiled there. The job fails ( exit 1, no output ) unless the macro prints its OK
# line. An existing output is never overwritten.
set -eo pipefail

JOBLIST=${1:?Usage: hists_v8.sh <job list> <line from 0> <outdir> <weight file or none> <scales> <sum E_T bins> <sum E_T max> [events]}
LINE=${2:?line}
OUTDIR=${3:?outdir}
WEIGHTS=${4:?weight file or none}
SCALES=${5:?scales em,ih,oh}
SUMET_BINS=${6:?sum E_T bins}
SUMET_MAX=${7:?sum E_T max}
EVENTS=${8:--1}
JETWEIGHTS=${9:-none}
NCONES=10

source "${PPG04_ANA:?PPG04_ANA not set}/setup.sh"
set -u

read -r NAME FILES <<< "$(sed -n "$((LINE + 1))p" "${JOBLIST}")"
if [[ -z "${NAME:-}" || -z "${FILES:-}" ]]; then
    echo "ERROR: no line ${LINE} in ${JOBLIST}"
    exit 1
fi
OUT="${OUTDIR}/ppg04hists_${NAME}.root"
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
cp "${PPG04_ANA}/macros/analysis/PPG04Hists_v8.C" .
ZARG=""
if [[ "${WEIGHTS}" != "none" ]]; then
    cp "${WEIGHTS}" weights.root
    ZARG="weights.root"
fi
JARG=""
if [[ "${JETWEIGHTS}" != "none" ]]; then
    cp "${JETWEIGHTS}" jetweights.root
    JARG="jetweights.root"
fi
echo "host $(hostname) name ${NAME} files $(wc -l < in.list) bytes $(du -sb in | cut -f1) events ${EVENTS} weights ${WEIGHTS} jet weights ${JETWEIGHTS} scales ${SCALES} sumet ${SUMET_BINS} ${SUMET_MAX} cones ${NCONES} start $(date '+%F %T')"

root -l -b -q "PPG04Hists_v8.C+(\"in.list\", \"hists.root\", ${EVENTS}, \"${ZARG}\", \"${SCALES}\", ${SUMET_BINS}, ${SUMET_MAX}, ${NCONES}, \"${JARG}\", ${SCALE_TOWERS:-false})" 2>&1 | tee job.log | tail -n 100

if ! grep -q '^PPG04Hists_v8 - OK' job.log || [[ ! -s hists.root ]]; then
    echo "ERROR: PPG04Hists_v8 did not finish"
    exit 1
fi
cp hists.root "${OUT}.tmp"
mv "${OUT}.tmp" "${OUT}"
rm -rf in
echo "OK name ${NAME} $(grep '^PPG04Hists_v8 - OK' job.log | awk '{ print $4 }') entries size $(stat -c %s "${OUT}") end $(date '+%F %T')"
