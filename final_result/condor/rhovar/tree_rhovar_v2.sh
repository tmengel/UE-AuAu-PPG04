#!/usr/bin/env bash
# PPG-04 rho-parameter variation (rhovar_v002), one job = one line of a data job list (one DST_CALOFITTING segment).
#   tree_rhovar_v2.sh <job list> <line from 0> <outdir> <species auau|oo> <omit_nhardest> <exclusion pT> <events> <UE payload>
# Runs Fun4All_PPG04Tree_DataRhoVar.C (the data tree macro with the two rho parameters as arguments; payloads
# are the default ones, except the UE payload: argument 8, re-derived for the exclusion pT of the job) and then PPG04Hists_v2.C (10 cones per event) on the tree in the local scratch.
# Only the histogram file is kept: <outdir>/ppg04hists_<species>_<run>_<chunk>.root. The tree is always read as
# "tree.root", so the cone positions (seeded by run, event and file name) are the same for every variation.
# The job fails (exit 1, no output) unless both steps finished. An existing output is never overwritten.
set -eo pipefail

JOBLIST=${1:?Usage: tree_rhovar_v2.sh <job list> <line from 0> <outdir> <species> <omit_nhardest> <exclusion pT> <events> <UE payload>}
LINE=${2:?line}
OUTDIR=${3:?outdir}
SPECIES=${4:?species}
OMIT=${5:?omit_nhardest}
EXCL=${6:?exclusion pT}
EVENTS=${7:?events}
UEVAR=${8:?UE payload}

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
UE=${UEVAR}
if [[ ! -s "${UE}" ]]; then
    echo "ERROR: UE payload ${UE} missing"
    exit 1
fi
EP=""
if [[ "${SPECIES}" == "auau" ]]; then
    EP="${PPG04_EPCALIB:?PPG04_EPCALIB not set}/${RUN}/SEPD_EventPlaneCalib-ana588_pcdb004_v001-${RUN}.root"
fi

OUT="${OUTDIR}/ppg04hists_${SPECIES}_${RUN}_${CHUNK}.root"
if [[ -e "${OUT}" ]]; then
    echo "ERROR: ${OUT} exists, not overwritten"
    exit 1
fi
mkdir -p "${OUTDIR}"

SCR=${_CONDOR_SCRATCH_DIR:-$(mktemp -d)}
cd "${SCR}"
tr ' ' '\n' <<< "${FILES}" > in.list
echo "UE payload ${UE} md5 $(md5sum < "${UE}" | cut -d" " -f1)"
echo "host $(hostname) run ${RUN} chunk ${CHUNK} omit ${OMIT} excl ${EXCL} events ${EVENTS} start $(date '+%F %T')"

root -l -b -q "${PPG04_ANA}/macros/fun4all/data/Fun4All_PPG04Tree_DataRhoVar.C(${EVENTS}, \"in.list\", \"tree.root\", \"${KNEE}\", \"${SMAP}\", \"${UE}\", \"${EP}\", \"${SPECIES}\", \"counts.txt\", \"${PPG04_CDBTAG}\", \"10,12,13,14\", 5.0, ${OMIT}, ${EXCL})" 2>&1 | tee job.log | grep -v -e '^$' | tail -n 60

if ! grep -q '^Done4All' job.log; then
    echo "ERROR: Fun4All did not finish"
    exit 1
fi
if ! grep -q "rho variation omit_nhardest ${OMIT} " job.log; then
    echo "ERROR: variation line missing"
    exit 1
fi
if grep -q -E 'segmentation violation|Could not open|error reading|TFile::ReadBuffer' job.log; then
    echo "ERROR: I/O or crash message in the log"
    exit 1
fi
NREAD=$(awk '/events read, run status/ { print $2 }' job.log)

cp "${PPG04_ANA}/macros/analysis/PPG04Hists_v2.C" .
echo "${SCR}/tree.root" > tree.list
root -l -b -q "PPG04Hists_v2.C+(\"tree.list\", \"hists.root\", -1, \"\", \"1,1,1\", 240, 2400., 10)" 2>&1 | tee hists.log | tail -n 20
if ! grep -q '^PPG04Hists_v2 - OK' hists.log || [[ ! -s hists.root ]]; then
    echo "ERROR: PPG04Hists_v2 did not finish"
    exit 1
fi
cp hists.root "${OUT}.tmp"
mv "${OUT}.tmp" "${OUT}"
echo "OK run ${RUN} chunk ${CHUNK} omit ${OMIT} excl ${EXCL} read ${NREAD} tree $(stat -c %s tree.root) size $(stat -c %s "${OUT}") end $(date '+%F %T')"
