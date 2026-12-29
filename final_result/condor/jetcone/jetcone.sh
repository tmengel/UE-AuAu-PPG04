#!/usr/bin/env bash
# PPG-04 jet-conditioned cones and overlay cones with a truth-jet veto ( PPG04JetCone.C ), one job = one line.
#   jetcone.sh <job list> <line from 0> <outdir> [events]
# Job list line: <name> <tree file ( data or overlay )> <data tree file of the same run and segment, or NONE>
#   ->   <outdir>/ppg04jetcone_<name>.root
# Trees are copied to the local scratch first ( ROOT reads on tg01 are slow, cp is not ) and the macro is compiled
# there. The job fails ( exit 1, no output ) unless the output opens and holds h_events. An existing output is
# never overwritten.
set -eo pipefail

JOBLIST=${1:?Usage: jetcone.sh <job list> <line from 0> <outdir> [events]}
LINE=${2:?line}
OUTDIR=${3:?outdir}
EVENTS=${4:--1}

source "${PPG04_ANA:?PPG04_ANA not set}/setup.sh"
set -u

read -r NAME TREE DATA <<< "$(sed -n "$((LINE + 1))p" "${JOBLIST}")"
if [[ -z "${NAME:-}" || -z "${TREE:-}" || -z "${DATA:-}" ]]; then
    echo "ERROR: no line ${LINE} in ${JOBLIST}"
    exit 1
fi
OUT="${OUTDIR}/ppg04jetcone_${NAME}.root"
if [[ -e "${OUT}" ]]; then
    echo "ERROR: ${OUT} exists, not overwritten"
    exit 1
fi
mkdir -p "${OUTDIR}"

SCR=${_CONDOR_SCRATCH_DIR:-$(mktemp -d)}
cd "${SCR}"
cp "${TREE}" tree.root
DATA_LOCAL="NONE"
if [[ "${DATA}" != "NONE" ]]; then
    cp "${DATA}" data.root
    DATA_LOCAL="data.root"
fi
cp "${PPG04_ANA}/macros/analysis/PPG04JetCone.C" .
echo "host $(hostname) name ${NAME} bytes $(stat -c %s tree.root) data ${DATA_LOCAL} events ${EVENTS} start $(date '+%F %T')"

root -l -b -q "PPG04JetCone.C+(\"tree.root\", \"${DATA_LOCAL}\", \"jetcone.root\", 16, 10, 5.0, ${EVENTS})" 2>&1 | tee job.log | tail -n 60
RC=${PIPESTATUS[0]}

NEV=$(root -l -b -q -e 'auto * f = TFile::Open( "jetcone.root" ); auto * h = f ? (TH1*) f -> Get( "h_events" ) : nullptr; if ( h ) { std::cout << "NEV " << h -> GetBinContent( 1 ) << " " << h -> GetBinContent( 3 ) << std::endl; }' 2>/dev/null | grep '^NEV' || true)
if [[ ${RC} -ne 0 || ! -s jetcone.root || -z "${NEV}" ]]; then
    echo "ERROR: PPG04JetCone did not finish ( root exit ${RC} )"
    exit 1
fi
cp jetcone.root "${OUT}.tmp"
mv "${OUT}.tmp" "${OUT}"
rm -f tree.root data.root
echo "OK name ${NAME} read/matched ${NEV#NEV } size $(stat -c %s "${OUT}") end $(date '+%F %T')"
