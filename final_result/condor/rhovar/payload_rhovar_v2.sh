#!/usr/bin/env bash
# PPG-04 rho exclusion-threshold variation (rhovar_v002): one job of the Au+Au UE-payload derivation ("ue2"
# step of the jstgtf03 v4 set) with the exclusion pT of the second rho pass as an argument.
#   payload_rhovar_v2.sh <job list> <line from 0> <outdir> <exclusion pT>
# Job list line: run segment piece list skip nevents (the pieces of the v4 campaign for runs 54911-54913).
# Runs the frozen, unmodified macro of the v4 set (frozen_v5/macros/v4set_UECalib.C, read only) with the same
# arguments as frozen_v5/v4set_job.sh except exclusion_pt (hard-coded to 7.0 there, hence this wrapper).
# Inputs: knee and t0 table, s-map of the v4 set (identical to the payloads of calib/auau/runtable.txt).
# Output: <outdir>/ue2_<run>_<segment>p<piece>.root. An existing output is never overwritten.
set -eo pipefail

JOBLIST=${1:?Usage: payload_rhovar_v2.sh <job list> <line from 0> <outdir> <exclusion pT>}
LINE=${2:?line}
OUTDIR=${3:?outdir}
EXCL=${4:?exclusion pT}

J=/sphenix/user/tmengel/jstgtf03
P=${J}/calibrations/campaign_v4set/batches/products/run2auau
MACRO=${J}/calibrations/campaign_v4set/batches/frozen_v5/macros/v4set_UECalib.C
KNEE=${P}/knee.txt
SMAP=${P}/smap_period/payloads/smap_payload_54873_e.root

read -r RUN SEG PIECE LIST SKIP NEV <<< "$(sed -n "$((LINE + 1))p" "${JOBLIST}")"
if [[ -z "${RUN:-}" || -z "${NEV:-}" ]]; then
    echo "ERROR: no line ${LINE} in ${JOBLIST}"
    exit 1
fi
OUT="${OUTDIR}/ue2_${RUN}_${SEG}p${PIECE}.root"
if [[ -e "${OUT}" ]]; then
    echo "ERROR: ${OUT} exists, not overwritten"
    exit 1
fi
for f in "${LIST}" "${KNEE}" "${SMAP}" "${MACRO}"; do
    if [[ ! -s "${f}" ]]; then
        echo "ERROR: ${f} missing"
        exit 1
    fi
done
mkdir -p "${OUTDIR}"

export JSTGTF03_INSTALL=${J}/install_v4_ana589
source "${J}/setup.sh" ana.589 > /dev/null 2>&1
export ROOT_INCLUDE_PATH="${JSTGTF03_INSTALL}/include:${ROOT_INCLUDE_PATH}"
if [[ "$(basename "$(readlink -f "${OFFLINE_MAIN}")")" != "ana.589" ]]; then
    echo "ERROR: ${OFFLINE_MAIN} is not ana.589"
    exit 1
fi

SCR=${_CONDOR_SCRATCH_DIR:-$(mktemp -d)}
cd "${SCR}"
echo "host $(hostname) run ${RUN} segment ${SEG} piece ${PIECE} skip ${SKIP} events ${NEV} excl ${EXCL} start $(date '+%F %T')"

root -l -b -q "${MACRO}(${NEV}, \"${LIST}\", \"ue2.root\", \"ue2\", \"auau\", \"calo004\", \"${KNEE}\", \"${SMAP}\", \"uncalibrated\", \"mb\", \"${KNEE}\", \"\", -1, \"\", \"dst\", \"counts.txt\", \"auto\", \"auto\", ${EXCL}, 0.4, ${SKIP})" > job.log 2>&1 || { tail -n 30 job.log; echo "ERROR: macro failed"; exit 1; }
grep -v -e '^$' job.log | tail -n 25
if grep -q -E 'does not exist|cannot open|Error in <TFile::TFile>|segmentation violation' job.log; then
    echo "ERROR: I/O or crash message in the log"
    exit 1
fi
if [[ ! -s ue2.root || ! -s counts.txt ]]; then
    echo "ERROR: output or counts missing"
    exit 1
fi
NIN=$(awk '$1 == "n_in" { print $2 }' counts.txt)
NSEL=$(awk '$1 == "n_bunch" { print $2 }' counts.txt)
cp ue2.root "${OUT}.tmp"
mv "${OUT}.tmp" "${OUT}"
echo "OK run ${RUN} segment ${SEG} piece ${PIECE} excl ${EXCL} in ${NIN} selected ${NSEL} size $(stat -c %s "${OUT}") end $(date '+%F %T')"
