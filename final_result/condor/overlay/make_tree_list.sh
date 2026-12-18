#!/usr/bin/env bash
# Job list of the overlay tree step, made when the embed step is complete: one job per raw segment and
# sample, with the number of embed DSTs found (the tree job refuses to run on a different number).
#   make_tree_list.sh <embed dir> <species> <sample> [<sample> ...] > list
# Line: <run> <segment> <sample> <number of embed DSTs>
set -euo pipefail

EMBED=${1:?Usage: make_tree_list.sh <embed dir> <species> <sample> ...}
SPECIES=${2:?species}
shift 2
for SAMPLE in "$@"; do
    ls "${EMBED}/${SAMPLE}" | grep "^DST_PPG04_OVERLAY_EMBED_${SPECIES}_${SAMPLE}_.*\.root$" \
        | awk -F_ -v s="${SAMPLE}" '{ ++n[$(NF - 3) " " $(NF - 2)] } END { for ( k in n ) print k, s, n[k] }' | sort
done
