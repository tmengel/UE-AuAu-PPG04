#!/usr/bin/env bash
# Particle-level kappa with pi0 / eta decays ( PPG04TruthKappa_v2.C ) on the HIJING HepMC record of the G4Hits files.
#   truthkappa_v2.sh <job N> <species auau|oo> <outdir> <files per job> <first file index> [events]
# One job reads <files per job> consecutive G4Hits files starting at <first> + N * <files per job>; missing files are
# skipped, at least one must exist. Output <outdir>/<species>/kappa2_<species>_<NNNNN>.root, seed 4357 + N.
# The macro is built standalone with g++ ( cling fails on the HepMC2 / HepMC3 dictionary clash ). An existing
# output is never overwritten: it is kept and the job prints its OK line.
set -eo pipefail

JOB=${1:?Usage: truthkappa_v2.sh <job N> <species> <outdir> <files per job> <first file index> [events]}
SPECIES=${2:?species auau|oo}
OUTDIR=${3:?outdir}
NFILES=${4:?files per job}
FIRST=${5:?first file index}
EVENTS=${6:--1}

source "${PPG04_ANA:?PPG04_ANA not set}/setup.sh"
set -u

case "${SPECIES}" in
    auau) PREFIX=/sphenix/lustre01/sphnxpro/mdc2/shijing_hepmc/fm_0_20/g4hits/run0031/G4Hits_sHijing_0_20fm-0000000031 ;;
    oo)   PREFIX=/sphenix/lustre01/sphnxpro/mdc2/shijing_hepmc/OO_0_15fm/g4hits/run0035/G4Hits_sHijing_OO_0_15fm-0000000035 ;;
    *)    echo "ERROR: unknown species ${SPECIES}"; exit 1 ;;
esac
NAME=$(printf "%05d" "${JOB}")
OUT="${OUTDIR}/${SPECIES}/kappa2_${SPECIES}_${NAME}.root"
SCR=${_CONDOR_SCRATCH_DIR:-$(mktemp -d)}
cd "${SCR}"
echo "host $(hostname) job ${NAME} species ${SPECIES} files ${NFILES} first ${FIRST} events ${EVENTS} start $(date '+%F %T')"
mkdir -p "${OUTDIR}/${SPECIES}"
if [[ -e "${OUT}" ]]; then
    echo "output exists, kept: ${OUT}"
    echo "truthkappa_v2 - OK ${OUT}"
    exit 0
fi

: > g4hits.list
for (( I = 0; I < NFILES; I++ )); do
    FILE=$(printf "%s-%06d.root" "${PREFIX}" $(( FIRST + JOB * NFILES + I )))
    if [[ -s "${FILE}" ]]; then
        echo "${FILE}" >> g4hits.list
    else
        echo "missing, skipped: ${FILE}"
    fi
done
if [[ ! -s g4hits.list ]]; then
    echo "ERROR: no input files"
    exit 1
fi

cp "${PPG04_ANA}/macros/analysis/PPG04TruthKappa_v2.C" kappa2.cc
g++ -O2 -std=c++17 -w -o ppg04kappa2 kappa2.cc -I"${OFFLINE_MAIN}/include" $(root-config --cflags --libs) \
    -L"${OFFLINE_MAIN}/lib" -lphhepmc_io -lffaobjects -lHepMC
./ppg04kappa2 g4hits.list kappa2.root "${EVENTS}" $(( 4357 + JOB )) 2>&1 | tee kappa2.log | tail -n 20
if ! grep -q '^PPG04TruthKappa_v2 - OK' kappa2.log || [[ ! -s kappa2.root ]]; then
    echo "ERROR: PPG04TruthKappa_v2 did not finish"
    exit 1
fi
cp kappa2.root "${OUT}.tmp"
mv "${OUT}.tmp" "${OUT}"
echo "end $(date '+%F %T')"
echo "truthkappa_v2 - OK ${OUT}"
