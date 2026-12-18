#!/usr/bin/env bash
# PPG-04 overlay step 3 (tree): the data tree chain on the embedded towers of one raw segment and one
# jet sample, with the event-level objects (trigger, MBD, sEPD, ZDC) from the EVENT DSTs of the prep step.
#   tree.sh <job list> <line from 0> <outdir> <species auau|oo>
# Job list line: <run> <segment> <sample> <number of embed DSTs>
# The embed DSTs are PPG04_OVERLAY_EMBED/<sample>/*_<run>_<segment>_c*; their number must equal the one in
# the job list (made when the embed step was complete). The EVENT DSTs are PPG04_OVERLAY_PREP/event/*.
# All inputs are copied to the scratch directory first. Payloads as for the data trees.
# The job fails (exit 1, no output) unless Fun4All ended normally and read every embedded event.
set -eo pipefail

JOBLIST=${1:?Usage: tree.sh <job list> <line from 0> <outdir> <species>}
LINE=${2:?line}
OUTDIR=${3:?outdir}
SPECIES=${4:?species}

source "${PPG04_ANA:?PPG04_ANA not set}/setup.sh"
set -u

read -r RUN SEG SAMPLE NFILES <<< "$(sed -n "$((LINE + 1))p" "${JOBLIST}")"
if [[ -z "${RUN:-}" || -z "${NFILES:-}" ]]; then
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
OUT="${OUTDIR}/${SAMPLE}/ppg04tree_overlay_${SPECIES}_${SAMPLE}_${RUN}_${SEG}.root"
if [[ -e "${OUT}" ]]; then
    echo "ERROR: ${OUT} exists, not overwritten"
    exit 1
fi
mkdir -p "${OUTDIR}/${SAMPLE}/counts"

SCR=${_CONDOR_SCRATCH_DIR:-$(mktemp -d)}
cd "${SCR}"
# chunk and index are fixed-width numbers, so the sorted names are in event order
ls "${PPG04_OVERLAY_EMBED:?PPG04_OVERLAY_EMBED not set}/${SAMPLE}"/DST_PPG04_OVERLAY_EMBED_${SPECIES}_${SAMPLE}_${RUN}_${SEG}_c*.root | sort > embed_src.list
ls "${PPG04_OVERLAY_PREP:?PPG04_OVERLAY_PREP not set}/event"/DST_PPG04_OVERLAY_EVENT_${SPECIES}_${RUN}_${SEG}_c*.root | sort > event_src.list
if [[ "$(wc -l < embed_src.list)" != "${NFILES}" ]]; then
    echo "ERROR: $(wc -l < embed_src.list) embed DSTs, job list says ${NFILES}"
    exit 1
fi
echo "host $(hostname) ${SPECIES} ${RUN} ${SEG} ${SAMPLE} embed DSTs ${NFILES} event DSTs $(wc -l < event_src.list) start $(date '+%F %T')"
: > embed.list
: > event.list
while read -r F; do
    cp "${F}" .
    echo "${SCR}/$(basename "${F}")" >> embed.list
done < embed_src.list
while read -r F; do
    cp "${F}" .
    echo "${SCR}/$(basename "${F}")" >> event.list
done < event_src.list
echo "staged $(date '+%F %T')"

root -l -b -q "${PPG04_ANA}/macros/fun4all/overlay/Fun4All_PPG04Tree_Overlay.C(0, \"embed.list\", \"event.list\", ${RUN}, \"tree.root\", \"${KNEE}\", \"${SMAP}\", \"${UE}\", \"${EP}\", \"${SPECIES}\", \"counts.txt\", \"${PPG04_CDBTAG}\", \"10,12,13,14\", 5.0, 5.0, \"${SAMPLE}\")" 2>&1 | tee job.log | grep -v -e '^$' | tail -n 400

if ! grep -q '^Done4All' job.log; then
    echo "ERROR: Fun4All did not finish"
    exit 1
fi
if grep -q -E 'segmentation violation|Could not open|error reading|TFile::ReadBuffer' job.log; then
    echo "ERROR: I/O or crash message in the log"
    exit 1
fi
NREAD=$(awk '/events read, run status/ { print $2 }' job.log)
NIN=$(root -l -b -q "${PPG04_ANA}/macros/checks/count_entries.C(\"embed.list\")" | awk '$1 == "INPUT" { print $2 }')
if [[ -z "${NIN}" || "${NIN}" != "${NREAD}" ]]; then
    echo "ERROR: read ${NREAD} events, embed DSTs have ${NIN:-unknown}"
    exit 1
fi
sed "s/^/COUNT /" counts.txt
cp counts.txt "${OUTDIR}/${SAMPLE}/counts/counts_overlay_${SPECIES}_${SAMPLE}_${RUN}_${SEG}.txt"
cp tree.root "${OUT}.tmp"
mv "${OUT}.tmp" "${OUT}"
echo "OK ${SPECIES} ${RUN} ${SEG} ${SAMPLE} read ${NREAD} size $(stat -c %s "${OUT}") end $(date '+%F %T')"
