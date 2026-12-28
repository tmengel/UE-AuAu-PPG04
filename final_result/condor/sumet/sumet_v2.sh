#!/usr/bin/env bash
# Truth sum E_T of the HIJING event and the per-event summary trees of the O+O simulation ( PPG04TruthSumEt.C,
# PPG04SumEtFriend_v2.C ), one job = one tree-file index N ( DST segments 5N to 5N+4 ).
#   sumet_v2.sh <index N> <tree dir> <outdir> <scales em,ih,oh> [events]
# v2 ( 2026-12-28 ): summaries with PPG04SumEtFriend_v2_v2.C ( join by evtseq alone; v1 matched only segments 0 to
# 99 ). The truth files are right in v1: PPG04_TRUTHDIR ( condor: truthdir= ) points to an existing truth
# directory, which is read and never written; without it the truth file is made in <outdir>/truth.
# Outputs: <outdir>/truth/ppg04truth_<NNNNN>.root from the min-bias G4Hits files of the five segments, and for
# every sample with a tree file of that index <outdir>/<sample>/ppg04sumet_<sample>_<NNNNN>.root.
# The Jet samples share the HIJING event of the min-bias sample of the same segment, so one truth file serves all.
# The truth macro is built standalone with g++ ( cling fails on the HepMC2 / HepMC3 dictionary clash ). Trees
# are copied to the local scratch first. An existing output is never overwritten: it is kept and skipped. The
# job prints its OK line only if every output of the index exists at the end.
set -eo pipefail

INDEX=${1:?Usage: sumet_v2.sh <index N> <tree dir> <outdir> <scales em,ih,oh> [events]}
TREEDIR=${2:?tree dir}
OUTDIR=${3:?outdir}
SCALES=${4:?scales em,ih,oh}
EVENTS=${5:--1}

source "${PPG04_ANA:?PPG04_ANA not set}/setup.sh"
set -u

G4HITS=${PPG04_G4HITS:-/sphenix/lustre01/sphnxpro/mdc2/shijing_hepmc/OO_0_15fm/g4hits/run0035}
SAMPLES=${PPG04_SAMPLES:-hijing Jet12 Jet20 Jet30}
NAME=$(printf "%05d" "${INDEX}")
SCR=${_CONDOR_SCRATCH_DIR:-$(mktemp -d)}
cd "${SCR}"
echo "host $(hostname) index ${NAME} events ${EVENTS} scales ${SCALES} start $(date '+%F %T')"

TRUTHDIR=${PPG04_TRUTHDIR:-${OUTDIR}/truth}
TRUTH="${TRUTHDIR}/ppg04truth_${NAME}.root"
mkdir -p "${TRUTHDIR}"
if [[ -e "${TRUTH}" ]]; then
    echo "truth file exists, kept: ${TRUTH}"
else
    : > g4hits.list
    for I in 0 1 2 3 4; do
        FILE=$(printf "%s/G4Hits_sHijing_OO_0_15fm-0000000035-%06d.root" "${G4HITS}" $((5 * INDEX + I)))
        if [[ ! -s "${FILE}" ]]; then
            echo "ERROR: missing ${FILE}"
            exit 1
        fi
        echo "${FILE}" >> g4hits.list
    done
    cp "${PPG04_ANA}/macros/analysis/PPG04TruthSumEt.C" truth.cc
    g++ -O2 -std=c++17 -w -o ppg04truth truth.cc -I"${OFFLINE_MAIN}/include" $(root-config --cflags --libs) \
        -L"${OFFLINE_MAIN}/lib" -lphhepmc_io -lffaobjects -lHepMC
    ./ppg04truth g4hits.list truth.root "${EVENTS}" 2>&1 | tee truth.log | tail -n 20
    if ! grep -q '^PPG04TruthSumEt - OK' truth.log || [[ ! -s truth.root ]]; then
        echo "ERROR: PPG04TruthSumEt did not finish"
        exit 1
    fi
    cp truth.root "${TRUTH}.tmp"
    mv "${TRUTH}.tmp" "${TRUTH}"
fi
cp "${TRUTH}" truth_in.root

cp "${PPG04_ANA}/macros/analysis/PPG04SumEtFriend_v2.C" .
NOUT=0
for SAMPLE in ${SAMPLES}; do
    TREE="${TREEDIR}/${SAMPLE}/ppg04tree_sim_oo_${SAMPLE}_${NAME}.root"
    OUT="${OUTDIR}/${SAMPLE}/ppg04sumet_${SAMPLE}_${NAME}.root"
    if [[ ! -e "${TREE}" ]]; then
        continue
    fi
    if [[ -e "${OUT}" ]]; then
        echo "summary file exists, kept: ${OUT}"
        NOUT=$((NOUT + 1))
        continue
    fi
    mkdir -p "${OUTDIR}/${SAMPLE}"
    cp "${TREE}" tree.root
    root -l -b -q "PPG04SumEtFriend_v2.C+(\"tree.root\", \"truth_in.root\", \"sumet.root\", \"${SCALES}\", ${EVENTS})" 2>&1 | tee job.log | tail -n 20
    if ! grep -q '^PPG04SumEtFriend_v2 - OK' job.log || [[ ! -s sumet.root ]]; then
        echo "ERROR: PPG04SumEtFriend_v2 did not finish for ${SAMPLE}"
        exit 1
    fi
    echo "SUMMARY ${SAMPLE} $(grep '^PPG04SumEtFriend_v2 - OK' job.log)"
    cp sumet.root "${OUT}.tmp"
    mv "${OUT}.tmp" "${OUT}"
    rm -f tree.root sumet.root
    NOUT=$((NOUT + 1))
done
if [[ "${NOUT}" -lt 1 ]]; then
    echo "ERROR: no tree file of index ${NAME} in ${TREEDIR}"
    exit 1
fi
echo "OK index ${NAME} truth 1 summaries ${NOUT} end $(date '+%F %T')"
