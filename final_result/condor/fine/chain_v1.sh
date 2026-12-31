#!/usr/bin/env bash
# Several passes over the same trees with one copy to the local scratch ( 1 % centrality rerun, 2026-12-30 ).
#   chain_v1.sh <job list> <line from 0> <species dir> <block> <passes> <weights or none> <jet weights or none> <scales> <sum E_T bins> <sum E_T max> <jet pt min> [events]
# Job list line: <name> <tree file> [<tree file> ...]
# passes: comma list of
#   hists    PPG04Hists_v8.C        -> <species dir>/hists_v008/<block>/ppg04hists_<name>.root
#   corr     PPG04Corr_v3.C         -> <species dir>/corr_v003/<block>/ppg04corr_<name>.root
#   winput   PPG04WeightInput_v2.C  -> <species dir>/winput_v005/<block>/ppg04winput_<name>.root ( unweighted by design )
#   epdep    PPG04EPDep_v2.C        -> <species dir>/epdep_v003/<block>/ppg04epdepv2_<name>.root ( Au+Au data )
# Same macro arguments as hists_v8.sh, corr_v3.sh, winput_v2.sh and epdep_v3.sh. A pass whose output exists is
# skipped, so a failed line can be resubmitted as it is. The job is good only if its last line starts with "OK chain".
# ( setup.sh overwrites BASE: the output directory is PASS_DIR )
set -eo pipefail

JOBLIST=${1:?Usage: chain_v1.sh <job list> <line> <species dir> <block> <passes> <weights> <jet weights> <scales> <sum E_T bins> <sum E_T max> <jet pt min> [events]}
LINE=${2:?line}
PASS_DIR=${3:?species dir}
BLOCK=${4:?block}
PASSES=${5:?passes}
WEIGHTS=${6:?weights or none}
JETWEIGHTS=${7:?jet weights or none}
SCALES=${8:?scales em,ih,oh}
SUMET_BINS=${9:?sum E_T bins}
SUMET_MAX=${10:?sum E_T max}
JET_PT_MIN=${11:?jet pt min}
EVENTS=${12:--1}
NCONES=10

source "${PPG04_ANA:?PPG04_ANA not set}/setup.sh"
set -u

read -r NAME FILES <<< "$(sed -n "$((LINE + 1))p" "${JOBLIST}")"
if [[ -z "${NAME:-}" || -z "${FILES:-}" ]]; then
    echo "ERROR: no line ${LINE} in ${JOBLIST}"
    exit 1
fi

SCR=${_CONDOR_SCRATCH_DIR:-$(mktemp -d)}
cd "${SCR}"
mkdir -p in
: > in.list
for FILE in ${FILES}; do
    cp "${FILE}" in/
    echo "${SCR}/in/$(basename "${FILE}")" >> in.list
done
cp "${PPG04_ANA}"/macros/analysis/{PPG04Hists_v8,PPG04Corr_v3,PPG04WeightInput_v2,PPG04EPDep_v2}.C .
WARG=""
JARG=""
if [[ "${WEIGHTS}" != "none" ]]; then cp "${WEIGHTS}" weights.root; WARG="weights.root"; fi
if [[ "${JETWEIGHTS}" != "none" ]]; then cp "${JETWEIGHTS}" jetweights.root; JARG="jetweights.root"; fi
echo "host $(hostname) name ${NAME} files $(wc -l < in.list) bytes $(du -sb in | cut -f1) events ${EVENTS} passes ${PASSES} weights ${WEIGHTS} jet weights ${JETWEIGHTS} scales ${SCALES} sumet ${SUMET_BINS} ${SUMET_MAX} jet ${JET_PT_MIN} start $(date '+%F %T')"

BAD=0
run_pass()
{
    # <pass> <output file> <OK pattern> <macro call>
    local pass=$1
    local out=$2
    local pattern=$3
    local call=$4
    if [[ -e "${out}" ]]; then
        echo "SKIP ${pass}: ${out} exists"
        return 0
    fi
    mkdir -p "$(dirname "${out}")"
    root -l -b -q "${call}" > "${pass}.log" 2>&1 || true
    tail -n 30 "${pass}.log"
    if ! grep -q "${pattern}" "${pass}.log" || [[ ! -s "${pass}.root" ]]; then
        echo "ERROR: ${pass} did not finish"
        BAD=1
        return 0
    fi
    cp "${pass}.root" "${out}.tmp"
    mv "${out}.tmp" "${out}"
    echo "OK ${pass} ${NAME} size $(stat -c %s "${out}") $(date '+%F %T')"
}

for P in ${PASSES//,/ }; do
    case "${P}" in
        hists)
            run_pass hists "${PASS_DIR}/hists_v008/${BLOCK}/ppg04hists_${NAME}.root" '^PPG04Hists_v8 - OK' \
                "PPG04Hists_v8.C+(\"in.list\", \"hists.root\", ${EVENTS}, \"${WARG}\", \"${SCALES}\", ${SUMET_BINS}, ${SUMET_MAX}, ${NCONES}, \"${JARG}\", false)" ;;
        corr)
            run_pass corr "${PASS_DIR}/corr_v003/${BLOCK}/ppg04corr_${NAME}.root" '^PPG04Corr_v3 - OK' \
                "PPG04Corr_v3.C+(\"in.list\", \"corr.root\", ${EVENTS}, \"${WARG}\", \"${SCALES}\")" ;;
        winput)
            run_pass winput "${PASS_DIR}/winput_v005/${BLOCK}/ppg04winput_${NAME}.root" '^PPG04WeightInput_v2 - OK' \
                "PPG04WeightInput_v2.C+(\"in.list\", \"winput.root\", ${EVENTS}, \"${SCALES}\", 1200, ${SUMET_MAX}, ${JET_PT_MIN}, \"\")" ;;
        epdep)
            run_pass epdep "${PASS_DIR}/epdep_v003/${BLOCK}/ppg04epdepv2_${NAME}.root" '^OK PPG04EPDep_v2' \
                "PPG04EPDep_v2.C+(\"in.list\", \"epdep.root\", ${EVENTS})" ;;
        *)
            echo "ERROR: unknown pass ${P}"
            BAD=1 ;;
    esac
done
rm -rf in
if [[ "${BAD}" != 0 ]]; then
    echo "ERROR: chain ${NAME} incomplete"
    exit 1
fi
echo "OK chain ${NAME} end $(date '+%F %T')"
