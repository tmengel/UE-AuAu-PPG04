#!/usr/bin/env bash
# PPG-04 tree-level systematics inputs ( layer moments and event-class splits of the stored cone ), one job = one line of a job list.
#   syst_v2.sh <job list> <line from 0> <outdir> <sets, e.g. rho,sub1> [events]
# Job list line: <name> <tree file> [<tree file> ...]   ->   <outdir>/ppg04syst_<name>.root
# The trees are copied to the local scratch first ( ROOT reads on tg01 are slow, cp is not ) and
# the macro is compiled there. The job fails ( exit 1, no output ) unless the macro prints its OK
# line. An existing output is never overwritten.
set -eo pipefail

JOBLIST=${1:?Usage: syst_v2.sh <job list> <line from 0> <outdir> <sets> [events]}
LINE=${2:?line}
OUTDIR=${3:?outdir}
SETS=${4:?sets}
EVENTS=${5:--1}

source "${PPG04_ANA:?PPG04_ANA not set}/setup.sh"
set -u

read -r NAME FILES <<< "$(sed -n "$((LINE + 1))p" "${JOBLIST}")"
if [[ -z "${NAME:-}" || -z "${FILES:-}" ]]; then
    echo "ERROR: no line ${LINE} in ${JOBLIST}"
    exit 1
fi
OUT="${OUTDIR}/ppg04syst_${NAME}.root"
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
cp "${PPG04_ANA}/macros/analysis/PPG04SystTree.C" .
echo "host $(hostname) name ${NAME} files $(wc -l < in.list) bytes $(du -sb in | cut -f1) events ${EVENTS} sets ${SETS} start $(date '+%F %T')"

root -l -b -q "PPG04SystTree.C+(\"in.list\", \"syst.root\", \"${SETS}\", ${EVENTS})" 2>&1 | tee job.log | tail -n 100

if ! grep -q '^PPG04SystTree - OK' job.log || [[ ! -s syst.root ]]; then
    echo "ERROR: PPG04SystTree did not finish"
    exit 1
fi
cp syst.root "${OUT}.tmp"
mv "${OUT}.tmp" "${OUT}"
rm -rf in
echo "OK name ${NAME} $(grep '^PPG04SystTree - OK' job.log | awk '{ print $4 }') entries size $(stat -c %s "${OUT}") end $(date '+%F %T')"
