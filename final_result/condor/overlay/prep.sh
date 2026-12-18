#!/usr/bin/env bash
# PPG-04 overlay step 1 (prep): select minimum-bias data events of one chunk of a raw segment and write
# their calorimeter waveforms (WAVE DST) and the event-level raw objects (EVENT DST).
#   prep.sh <job list> <line from 0> <outdir> <species auau|oo>
# Job list line: <run> <segment> <chunk> <raw events to skip> <raw events to read>
# The raw DSTs (one per seb stream, PPG04_RAW_STREAMS streams) are found from PPG04_RAW_PATTERN, in which
# SEB, RUN8 and SEG5 are replaced. They are read in place: 20 files of 17 GB cannot be staged.
# The job fails (exit 1, no output) unless Fun4All ended normally and read the expected number of raw
# events (the requested number, or what the segment has left). Outputs are never overwritten.
set -eo pipefail

JOBLIST=${1:?Usage: prep.sh <job list> <line from 0> <outdir> <species>}
LINE=${2:?line}
OUTDIR=${3:?outdir}
SPECIES=${4:?species}

source "${PPG04_ANA:?PPG04_ANA not set}/setup.sh"
set -u

read -r RUN SEG CHUNK NSKIP NEVENTS <<< "$(sed -n "$((LINE + 1))p" "${JOBLIST}")"
if [[ -z "${RUN:-}" || -z "${NEVENTS:-}" ]]; then
    echo "ERROR: no line ${LINE} in ${JOBLIST}"
    exit 1
fi
KNEE="${PPG04_CALIB:-${PPG04_ANA}/calib/${SPECIES}}/knee.txt"
TAG="${SPECIES}_${RUN}_${SEG}_c${CHUNK}"
WAVE="${OUTDIR}/wave/DST_PPG04_OVERLAY_WAVE_${TAG}.root"
EVENT="${OUTDIR}/event/DST_PPG04_OVERLAY_EVENT_${TAG}.root"
if [[ -e "${WAVE}" || -e "${EVENT}" ]]; then
    echo "ERROR: output of ${TAG} exists, not overwritten"
    exit 1
fi
mkdir -p "${OUTDIR}/wave" "${OUTDIR}/event" "${OUTDIR}/counts"

SCR=${_CONDOR_SCRATCH_DIR:-$(mktemp -d)}
cd "${SCR}"
RUN8=$(printf "%08d" "$((10#${RUN}))")
: > raw.list
for SEB in ${PPG04_RAW_STREAMS:?PPG04_RAW_STREAMS not set}; do
    F=${PPG04_RAW_PATTERN:?PPG04_RAW_PATTERN not set}
    F=${F//SEB/${SEB}}
    F=${F//RUN8/${RUN8}}
    F=${F//SEG5/${SEG}}
    if [[ ! -s "${F}" ]]; then
        echo "ERROR: missing raw DST ${F}"
        exit 1
    fi
    echo "${F}" >> raw.list
done
NSTREAMS=$(wc -l < raw.list)
echo "host $(hostname) ${TAG} streams ${NSTREAMS} skip ${NSKIP} events ${NEVENTS} start $(date '+%F %T')"

head -n 1 raw.list > first.list
NIN=$(root -l -b -q "${PPG04_ANA}/macros/checks/count_entries.C(\"first.list\")" | awk '$1 == "INPUT" { print $2 }')
if [[ -z "${NIN}" ]]; then
    echo "ERROR: cannot count the events of $(cat first.list)"
    exit 1
fi
EXPECT=$((NIN - NSKIP))
if (( EXPECT > NEVENTS )); then
    EXPECT=${NEVENTS}
fi
if (( EXPECT <= 0 )); then
    echo "OK ${TAG} empty: segment has ${NIN} events, chunk starts at ${NSKIP}"
    exit 0
fi

root -l -b -q "${PPG04_ANA}/macros/fun4all/overlay/Fun4All_PPG04Overlay_Prep.C(${NEVENTS}, \"raw.list\", \"wave.root\", \"event.root\", \"${KNEE}\", \"${SPECIES}\", \"counts.txt\", \"${PPG04_CDBTAG}\", \"10,12,13,14\", ${NSKIP}, true, ${NSTREAMS})" 2>&1 | tee job.log | grep -v -e '^$' | tail -n 300

if ! grep -q '^Done4All' job.log; then
    echo "ERROR: Fun4All did not finish"
    exit 1
fi
if grep -q -E 'segmentation violation|Could not open|error reading|TFile::ReadBuffer' job.log; then
    echo "ERROR: I/O or crash message in the log"
    exit 1
fi
NREAD=$(awk '/events read, run status/ { print $2 }' job.log)
if [[ "${NREAD}" != "${EXPECT}" ]]; then
    echo "ERROR: read ${NREAD} raw events, expected ${EXPECT}"
    exit 1
fi
echo "wave.root" > out.list
NSEL=$(root -l -b -q "${PPG04_ANA}/macros/checks/count_entries.C(\"out.list\")" | awk '$1 == "INPUT" { print $2 }')
echo "event.root" > out.list
NSEL_EVENT=$(root -l -b -q "${PPG04_ANA}/macros/checks/count_entries.C(\"out.list\")" | awk '$1 == "INPUT" { print $2 }')
if [[ -z "${NSEL}" || "${NSEL}" != "${NSEL_EVENT}" ]]; then
    echo "ERROR: WAVE DST has ${NSEL:-no} events, EVENT DST ${NSEL_EVENT:-none}"
    exit 1
fi
sed "s/^/COUNT /" counts.txt
cp counts.txt "${OUTDIR}/counts/counts_${TAG}.txt"
cp event.root "${EVENT}.tmp"
cp wave.root "${WAVE}.tmp"
mv "${EVENT}.tmp" "${EVENT}"
mv "${WAVE}.tmp" "${WAVE}"
echo "OK ${TAG} read ${NREAD} selected ${NSEL} size $(stat -c %s "${WAVE}") end $(date '+%F %T')"
