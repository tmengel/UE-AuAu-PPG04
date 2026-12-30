#!/usr/bin/env bash
# PPG-04 generator-level plane angles of the Au+Au simulation ( PPG04TruthPsi.C ), one job = one line of a job list.
#   truthpsi_v1.sh <job list> <line from 0> <outdir>
# Job list line: <name> <DST file> [<DST file> ...]   ->   <outdir>/ppg04truthpsi_<name>.root
# The DSTs are read in place: only the EventHeader branch is read ( about 2 s per 200 MB file ), a copy would cost
# far more. The job fails ( exit 1, no output ) unless the macro prints its OK line. An existing output is never
# overwritten.
set -eo pipefail

JOBLIST=${1:?Usage: truthpsi_v1.sh <job list> <line from 0> <outdir>}
LINE=${2:?line}
OUTDIR=${3:?outdir}

source "${PPG04_ANA:?PPG04_ANA not set}/setup.sh"
set -u

read -r NAME FILES <<< "$(sed -n "$((LINE + 1))p" "${JOBLIST}")"
if [[ -z "${NAME:-}" || -z "${FILES:-}" ]]; then
    echo "ERROR: no line ${LINE} in ${JOBLIST}"
    exit 1
fi
OUT="${OUTDIR}/ppg04truthpsi_${NAME}.root"
if [[ -e "${OUT}" ]]; then
    echo "ERROR: ${OUT} exists, not overwritten"
    exit 1
fi
mkdir -p "${OUTDIR}"

SCR=${_CONDOR_SCRATCH_DIR:-$(mktemp -d)}
cd "${SCR}"
: > dst.list
for FILE in ${FILES}; do
    echo "${FILE}" >> dst.list
done
cp "${PPG04_ANA}/macros/analysis/PPG04TruthPsi.C" .
echo "host $(hostname) name ${NAME} files $(wc -l < dst.list) start $(date '+%F %T')"

root -l -b -q "PPG04TruthPsi.C(\"dst.list\", \"truthpsi.root\")" 2>&1 | tee job.log | tail -n 20

if ! grep -q '^OK PPG04TruthPsi' job.log || [[ ! -s truthpsi.root ]]; then
    echo "ERROR: PPG04TruthPsi did not finish"
    exit 1
fi
cp truthpsi.root "${OUT}.tmp"
mv "${OUT}.tmp" "${OUT}"
echo "OK name ${NAME} size $(stat -c %s "${OUT}") end $(date '+%F %T')"
