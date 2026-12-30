#!/usr/bin/env bash
# PPG-04 jet yield against the fluctuation-only yield ( PPG04FakeJet.C ), one job = one line of a job list.
#   epdep_v1.sh <job list> <line from 0> <outdir> [events]
# Job list line: <name> <tree file> [<tree file> ...]   ->   <outdir>/ppg04fakejet_<name>.root
# The trees are copied to the local scratch first ( ROOT reads on tg01 are slow, cp is not ) and the macro is
# compiled there. The job fails ( exit 1, no output ) unless the macro prints its OK line. An existing output is
# never overwritten.
set -eo pipefail

JOBLIST=${1:?Usage: epdep_v1.sh <job list> <line from 0> <outdir> [events]}
LINE=${2:?line}
OUTDIR=${3:?outdir}
EVENTS=${4:--1}

source "${PPG04_ANA:?PPG04_ANA not set}/setup.sh"
set -u

read -r NAME FILES <<< "$(sed -n "$((LINE + 1))p" "${JOBLIST}")"
if [[ -z "${NAME:-}" || -z "${FILES:-}" ]]; then
    echo "ERROR: no line ${LINE} in ${JOBLIST}"
    exit 1
fi
OUT="${OUTDIR}/ppg04fakejet_${NAME}.root"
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
cp "${PPG04_ANA}/macros/analysis/PPG04FakeJet.C" .
echo "host $(hostname) name ${NAME} files $(wc -l < in.list) bytes $(du -sb in | cut -f1) events ${EVENTS} start $(date '+%F %T')"

root -l -b -q "PPG04FakeJet.C+(\"in.list\", \"fakejet.root\", ${EVENTS})" 2>&1 | tee job.log | tail -n 40

if ! grep -q '^OK PPG04FakeJet' job.log || [[ ! -s fakejet.root ]]; then
    echo "ERROR: PPG04EPDep did not finish"
    exit 1
fi
cp fakejet.root "${OUT}.tmp"
mv "${OUT}.tmp" "${OUT}"
rm -rf in
echo "OK name ${NAME} size $(stat -c %s "${OUT}") end $(date '+%F %T')"
