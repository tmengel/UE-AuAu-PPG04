#!/usr/bin/env bash
# PPG-04 histograms from the trees, one job = one line of a job list.
#   hists_v6.sh <job list> <line from 0> <outdir> <weight file or none> <scales em,ih,oh> <sum E_T bins> <sum E_T max> [events] [jet weight file] [map file] [sumet dir]
# v3 ( 2026-12-23 ): runs PPG04Hists_v4.C ( as v2, with the simulation event weights w_z x w_x of PPG04Weights.C
# applied at fill and E'_T from the HIJING-only towers ). Weight file "none" for data and overlay.
# v5 ( 2026-12-28 ): PPG04Hists_v4.C as v4, but the map is per centrality class ( PPG04TruthRecoMap_v2.C; class of
# the min-bias partner event from <sumet dir>/hijing ). With a map file and the directory of the sumet
# pass, E'_T is the mapped truth sum E_T of the HIJING event ( O+O Jet samples, trees without HIJING-only towers ).
# v6 ( 2026-12-29 ): as v5, but E'_T of a Jet event is the reconstructed E'_T of its min-bias partner event
# ( PPG04PartnerSumEt.C, same evtseq and impact parameter, about 90 % of the events ); the mapped value is kept for the rest.
# Job list line: <name> <tree file> [<tree file> ...]   ->   <outdir>/ppg04hists_<name>.root
# The trees are copied to the local scratch first ( ROOT reads on tg01 are slow, cp is not ) and
# the macro is compiled there. The job fails ( exit 1, no output ) unless the macro prints its OK
# line. An existing output is never overwritten.
set -eo pipefail

JOBLIST=${1:?Usage: hists_v6.sh <job list> <line from 0> <outdir> <weight file or none> <scales> <sum E_T bins> <sum E_T max> [events]}
LINE=${2:?line}
OUTDIR=${3:?outdir}
WEIGHTS=${4:?weight file or none}
SCALES=${5:?scales em,ih,oh}
SUMET_BINS=${6:?sum E_T bins}
SUMET_MAX=${7:?sum E_T max}
EVENTS=${8:--1}
JETWEIGHTS=${9:-none}
MAPFILE=${10:-none}
SUMETDIR=${11:-none}
NCONES=10

source "${PPG04_ANA:?PPG04_ANA not set}/setup.sh"
set -u

read -r NAME FILES <<< "$(sed -n "$((LINE + 1))p" "${JOBLIST}")"
if [[ -z "${NAME:-}" || -z "${FILES:-}" ]]; then
    echo "ERROR: no line ${LINE} in ${JOBLIST}"
    exit 1
fi
OUT="${OUTDIR}/ppg04hists_${NAME}.root"
if [[ -e "${OUT}" ]]; then
    echo "ERROR: ${OUT} exists, not overwritten"
    exit 1
fi
mkdir -p "${OUTDIR}"

SCR=${_CONDOR_SCRATCH_DIR:-$(mktemp -d)}
cd "${SCR}"
mkdir -p in
: > in.list
for FILE in ${FILES}; do
    cp "${FILE}" in/
    echo "${SCR}/in/$(basename "${FILE}")" >> in.list
done
cp "${PPG04_ANA}/macros/analysis/PPG04Hists_v4.C" .
ZARG=""
if [[ "${WEIGHTS}" != "none" ]]; then
    cp "${WEIGHTS}" weights.root
    ZARG="weights.root"
fi
JARG=""
if [[ "${JETWEIGHTS}" != "none" ]]; then
    cp "${JETWEIGHTS}" jetweights.root
    JARG="jetweights.root"
fi
# mapped E'_T: one tree "M" per tree file from the summary file of the sumet pass and the map file
MARG=""
if [[ "${MAPFILE}" != "none" ]]; then
    cp "${MAPFILE}" map.root
    cp "${PPG04_ANA}/macros/analysis/PPG04TruthRecoMap_v2.C" .
    cp "${PPG04_ANA}/macros/analysis/PPG04PartnerSumEt.C" .
    mkdir -p x p m
    : > m.list
    for FILE in ${FILES}; do
        KEY=$(basename "${FILE}" .root)
        KEY=${KEY#ppg04tree_sim_oo_}
        SAMPLE=${KEY%_*}
        cp "${SUMETDIR}/${SAMPLE}/ppg04sumet_${KEY}.root" x/
        PARTNER="none"
        if [[ "${SAMPLE}" != "hijing" ]]; then
            cp "${SUMETDIR}/hijing/ppg04sumet_hijing_${KEY##*_}.root" p/
            PARTNER="p/ppg04sumet_hijing_${KEY##*_}.root"
        fi
        root -l -b -q "PPG04TruthRecoMap_v2.C+(\"x/ppg04sumet_${KEY}.root\", \"map.root\", \"m/m_${KEY}.root\", \"${PARTNER}\")" > "map_${KEY}.log" 2>&1
        if ! grep -q '^PPG04TruthRecoMap_v2 - OK' "map_${KEY}.log" || [[ ! -s "m/m_${KEY}.root" ]]; then
            tail -n 20 "map_${KEY}.log"
            echo "ERROR: PPG04TruthRecoMap_v2 failed for ${KEY}"
            exit 1
        fi
        # partner event: reconstructed E'_T of the min-bias event with the same HIJING event where it exists
        MOUT="m/m_${KEY}.root"
        if [[ "${PARTNER}" != "none" ]]; then
            root -l -b -q "PPG04PartnerSumEt.C+(\"m/m_${KEY}.root\", \"x/ppg04sumet_${KEY}.root\", \"${PARTNER}\", \"m/mp_${KEY}.root\")" > "partner_${KEY}.log" 2>&1
            if ! grep -q '^PPG04PartnerSumEt - OK' "partner_${KEY}.log" || [[ ! -s "m/mp_${KEY}.root" ]]; then
                tail -n 20 "partner_${KEY}.log"
                echo "ERROR: PPG04PartnerSumEt failed for ${KEY}"
                exit 1
            fi
            grep '^PPG04PartnerSumEt - OK' "partner_${KEY}.log"
            MOUT="m/mp_${KEY}.root"
        fi
        echo "${SCR}/${MOUT}" >> m.list
    done
    MARG="m.list"
fi
echo "host $(hostname) name ${NAME} files $(wc -l < in.list) bytes $(du -sb in | cut -f1) events ${EVENTS} weights ${WEIGHTS} jet weights ${JETWEIGHTS} scales ${SCALES} sumet ${SUMET_BINS} ${SUMET_MAX} cones ${NCONES} map ${MAPFILE} start $(date '+%F %T')"

root -l -b -q "PPG04Hists_v4.C+(\"in.list\", \"hists.root\", ${EVENTS}, \"${ZARG}\", \"${SCALES}\", ${SUMET_BINS}, ${SUMET_MAX}, ${NCONES}, \"${JARG}\", \"${MARG}\")" 2>&1 | tee job.log | tail -n 100

if ! grep -q '^PPG04Hists_v4 - OK' job.log || [[ ! -s hists.root ]]; then
    echo "ERROR: PPG04Hists_v4 did not finish"
    exit 1
fi
cp hists.root "${OUT}.tmp"
mv "${OUT}.tmp" "${OUT}"
rm -rf in x p m
echo "OK name ${NAME} $(grep '^PPG04Hists_v4 - OK' job.log | awk '{ print $4 }') entries size $(stat -c %s "${OUT}") end $(date '+%F %T')"
