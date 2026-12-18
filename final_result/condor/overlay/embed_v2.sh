#!/usr/bin/env bash
# PPG-04 overlay step 2 (embed): PYTHIA 8 jets, GEANT4 and waveform simulation, embedded into the
# waveforms of selected data events; towers are refit and zero suppressed as in data.
#   embed.sh <job list> <line from 0> <outdir> <species auau|oo>
# Job list line: <run> <segment> <chunk> <sample> <index> <events to skip> <events> <seed> <pedestal DST>
# The WAVE DST of the chunk is taken from PPG04_OVERLAY_PREP/wave and, like the pedestal DST, copied to
# the scratch directory before ROOT reads it (direct reads from Lustre are slow under load).
# The seed is fixed in the job list, so a job can be reproduced.
# The job fails (exit 1, no output) unless Fun4All ended normally and read exactly <events> events.
set -eo pipefail

JOBLIST=${1:?Usage: embed.sh <job list> <line from 0> <outdir> <species>}
LINE=${2:?line}
OUTDIR=${3:?outdir}
SPECIES=${4:?species}

source "${PPG04_ANA:?PPG04_ANA not set}/setup.sh"
set -u

read -r RUN SEG CHUNK SAMPLE INDEX NSKIP NEVENTS SEED PEDESTAL <<< "$(sed -n "$((LINE + 1))p" "${JOBLIST}")"
if [[ -z "${RUN:-}" || -z "${PEDESTAL:-}" ]]; then
    echo "ERROR: no line ${LINE} in ${JOBLIST}"
    exit 1
fi
TAG="${SPECIES}_${RUN}_${SEG}_c${CHUNK}"
WAVE="${PPG04_OVERLAY_PREP:?PPG04_OVERLAY_PREP not set}/wave/DST_PPG04_OVERLAY_WAVE_${TAG}.root"
OUT="${OUTDIR}/${SAMPLE}/DST_PPG04_OVERLAY_EMBED_${SPECIES}_${SAMPLE}_${RUN}_${SEG}_c${CHUNK}_${INDEX}.root"
if [[ -e "${OUT}" ]]; then
    echo "ERROR: ${OUT} exists, not overwritten"
    exit 1
fi
if [[ ! -s "${WAVE}" || ! -s "${PEDESTAL}" ]]; then
    echo "ERROR: missing input ${WAVE} or ${PEDESTAL}"
    exit 1
fi
mkdir -p "${OUTDIR}/${SAMPLE}"

SCR=${_CONDOR_SCRATCH_DIR:-$(mktemp -d)}
cd "${SCR}"
echo "host $(hostname) ${TAG} ${SAMPLE} index ${INDEX} skip ${NSKIP} events ${NEVENTS} seed ${SEED} start $(date '+%F %T')"
cp "${WAVE}" wave.root
cp "${PEDESTAL}" pedestal.root
echo "staged $(date '+%F %T')"

root -l -b -q "${PPG04_ANA}/macros/fun4all/overlay/Fun4All_PPG04Overlay_Embed_v2.C(${NEVENTS}, \"wave.root\", \"pedestal.root\", \"embed.root\", \"${SAMPLE}\", ${RUN}, ${NSKIP}, ${SEED}, \"${PPG04_CDBTAG}\")" 2>&1 | tee job.log | grep -v -e '^$' | tail -n 300

if ! grep -q '^Done4All' job.log; then
    echo "ERROR: Fun4All did not finish"
    exit 1
fi
if grep -q -E 'segmentation violation|Could not open|error reading|TFile::ReadBuffer' job.log; then
    echo "ERROR: I/O or crash message in the log"
    exit 1
fi
NREAD=$(awk '/events read, run status/ { print $2 }' job.log)
echo "embed.root" > out.list
NOUT=$(root -l -b -q "${PPG04_ANA}/macros/checks/count_entries.C(\"out.list\")" | awk '$1 == "INPUT" { print $2 }')
if [[ "${NREAD}" != "${NEVENTS}" || "${NOUT:-}" != "${NEVENTS}" ]]; then
    echo "ERROR: read ${NREAD} events, wrote ${NOUT:-none}, expected ${NEVENTS}"
    exit 1
fi
cp embed.root "${OUT}.tmp"
mv "${OUT}.tmp" "${OUT}"
echo "OK ${TAG} ${SAMPLE} index ${INDEX} read ${NREAD} size $(stat -c %s "${OUT}") end $(date '+%F %T')"
