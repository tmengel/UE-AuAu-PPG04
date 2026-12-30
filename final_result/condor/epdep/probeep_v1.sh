#!/usr/bin/env bash
# PPG-04 event-plane dependence of the embedded probe and jet response ( PPG04ProbeEP.C ), one job = one line of a job list.
#   probeep_v1.sh <job list> <line from 0> <outdir> <min truth pT> [events]
# Job list line: <name> <overlay tree file> <data tree file of the same run and segment>
#   ->   <outdir>/ppg04probeep_<name>.root
# Both trees are copied to the local scratch first ( ROOT reads on tg01 are slow, cp is not ) and the macro is
# compiled there. The job fails ( exit 1, no output ) unless the output opens and holds h_match. An existing
# output is never overwritten.
set -eo pipefail

JOBLIST=${1:?Usage: probeep_v1.sh <job list> <line from 0> <outdir> <min truth pT> [events]}
LINE=${2:?line}
OUTDIR=${3:?outdir}
MIN_PT=${4:?min truth pT}
EVENTS=${5:--1}

source "${PPG04_ANA:?PPG04_ANA not set}/setup.sh"
set -u

read -r NAME OVERLAY DATA <<< "$(sed -n "$((LINE + 1))p" "${JOBLIST}")"
if [[ -z "${NAME:-}" || -z "${OVERLAY:-}" || -z "${DATA:-}" ]]; then
    echo "ERROR: no line ${LINE} in ${JOBLIST}"
    exit 1
fi
OUT="${OUTDIR}/ppg04probeep_${NAME}.root"
if [[ -e "${OUT}" ]]; then
    echo "ERROR: ${OUT} exists, not overwritten"
    exit 1
fi
mkdir -p "${OUTDIR}"

SCR=${_CONDOR_SCRATCH_DIR:-$(mktemp -d)}
cd "${SCR}"
cp "${OVERLAY}" overlay.root
cp "${DATA}" data.root
cp "${PPG04_ANA}/macros/analysis/PPG04ProbeEP.C" .
echo "host $(hostname) name ${NAME} bytes $(stat -c %s overlay.root) $(stat -c %s data.root) min_pt ${MIN_PT} events ${EVENTS} start $(date '+%F %T')"

root -l -b -q "PPG04ProbeEP.C+(\"overlay.root\", \"data.root\", \"probe.root\", ${MIN_PT}, ${EVENTS})" 2>&1 | tee job.log | tail -n 60
RC=${PIPESTATUS[0]}

MATCH=$(root -l -b -q -e 'auto * f = TFile::Open( "probe.root" ); auto * h = f ? (TH1*) f -> Get( "h_match" ) : nullptr; if ( h ) { std::cout << "MATCH " << h -> GetBinContent( 1 ) << " " << h -> GetBinContent( 2 ) << std::endl; }' 2>/dev/null | grep '^MATCH' || true)
if [[ ${RC} -ne 0 || ! -s probe.root || -z "${MATCH}" ]]; then
    echo "ERROR: PPG04ProbeEP did not finish ( root exit ${RC} )"
    exit 1
fi
cp probe.root "${OUT}.tmp"
mv "${OUT}.tmp" "${OUT}"
rm -f overlay.root data.root
echo "OK name ${NAME} read/matched ${MATCH#MATCH } size $(stat -c %s "${OUT}") end $(date '+%F %T')"
