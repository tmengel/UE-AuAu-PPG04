#!/usr/bin/env bash
# Job list of the overlay embed step, made from the counts of a finished prep step.
#   make_embed_list.sh <prep dir> <species> <pedestal list> <seed offset> <sample> [<sample> ...] > list
# For every chunk (counts/counts_<species>_<run>_<segment>_c<chunk>.txt, n_out selected events) it writes
# up to PPG04_JOBS_PER_CHUNK (10) jobs of PPG04_EVENTS_PER_JOB (500) events per sample; a chunk with fewer
# selected events gives fewer jobs, and events beyond the last full job are not used.
# All samples are embedded into the same data events. The seed is <seed offset> + 1000000 x (sample
# number: 10, 20, 30) + running job number; the pedestal DST is line (job number mod lines) of the list.
# Line: <run> <segment> <chunk> <sample> <index> <events to skip> <events> <seed> <pedestal DST>
set -euo pipefail

PREP=${1:?Usage: make_embed_list.sh <prep dir> <species> <pedestal list> <seed offset> <sample> ...}
SPECIES=${2:?species}
PEDLIST=${3:?pedestal list}
OFFSET=${4:?seed offset}
shift 4
PER_JOB=${PPG04_EVENTS_PER_JOB:-500}
PER_CHUNK=${PPG04_JOBS_PER_CHUNK:-10}

mapfile -t PEDS < "${PEDLIST}"
NPED=${#PEDS[@]}
for SAMPLE in "$@"; do
    NUM=${SAMPLE#Jet}
    JOB=0
    for COUNTS in $(ls "${PREP}/counts"/counts_${SPECIES}_*_c*.txt | sort); do
        TAG=$(basename "${COUNTS}" .txt)
        IFS=_ read -r _ _ RUN SEG CHUNK <<< "${TAG}"
        NSEL=$(awk '$1 == "n_out" { print $2 }' "${COUNTS}")
        NJOBS=$((NSEL / PER_JOB))
        if (( NJOBS > PER_CHUNK )); then
            NJOBS=${PER_CHUNK}
        fi
        for (( I = 0; I < NJOBS; ++I )); do
            JOB=$((JOB + 1))
            printf "%s %s %s %s %04d %d %d %d %s\n" "${RUN}" "${SEG}" "${CHUNK#c}" "${SAMPLE}" "${I}" "$((I * PER_JOB))" "${PER_JOB}" \
                "$((OFFSET + 1000000 * NUM + JOB))" "${PEDS[$((JOB % NPED))]}"
        done
    done
done
