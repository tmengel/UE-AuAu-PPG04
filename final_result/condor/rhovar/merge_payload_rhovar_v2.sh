#!/usr/bin/env bash
# PPG-04 final: merge the 96 ue2 job outputs of one exclusion threshold into a rho UE payload (rhovar_v002).
#   merge_payload_rhovar_v2.sh <tag, e.g. excl5> <directory with ue2_*.root> <work dir (local scratch)>
# Inputs are copied to the work dir first (tg01), summed with hadd, and fitted with the jstgtf03 macro
# make_rho_ue_payload.C (min_events 50, 2 passes), as for the O+O payloads. Products (never overwritten):
#   calib/auau/rhovar_v002/rho_ue_payload_<tag>.root, <store>/payload/sums/ue2_<tag>.root
set -euo pipefail
script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ana="$(cd "${script_dir}/../.." && pwd)"
tag=${1:?Usage: merge_payload_rhovar_v2.sh <tag> <input dir> <work dir>}
indir=${2:?input dir}
work=${3:?work dir}
store=${PPG04_RHOVAR_STORE:-/sphenix/tg/tg01/jets/tmengel/ppg04/rhovar_v002}
out=${ana}/calib/auau/rhovar_v002
J=/sphenix/user/tmengel/jstgtf03
log() { echo "$(date '+%F %T') merge ${tag}: $*"; }
die() { log "ERROR: $*"; exit 1; }

set +u; export JSTGTF03_INSTALL=${J}/install_v4_ana589; source "${J}/setup.sh" ana.589 > /dev/null 2>&1; set -u
export ROOT_INCLUDE_PATH=${JSTGTF03_INSTALL}/include:${ROOT_INCLUDE_PATH:-}

[ ! -e "${out}/rho_ue_payload_${tag}.root" ] || die "payload exists"
mkdir -p "${work}/in_${tag}" "${store}/payload/sums" "${out}"
cp -n "${indir}"/ue2_5491[123]_*.root "${work}/in_${tag}/"
n=$(ls "${work}/in_${tag}" | wc -l)
[ "${n}" = 96 ] || die "${n} inputs, expected 96"
hadd -f "${work}/sum_${tag}.root" "${work}/in_${tag}"/*.root > "${work}/hadd_${tag}.log" 2>&1 || die "hadd"
root -l -b -q "${J}/macros/calibrations/jets/rho_ue_calib/make_rho_ue_payload.C(\"${work}/sum_${tag}.root\",\"${work}/payload_${tag}.root\",50,2)" > "${work}/payload_${tag}.log" 2>&1 || die "payload"
[ -s "${work}/payload_${tag}.root" ] || die "no payload"
cp -n "${work}/sum_${tag}.root" "${store}/payload/sums/ue2_${tag}.root"
cp -n "${work}/payload_${tag}.log" "${out}/rho_ue_payload_${tag}.log"
cp "${work}/payload_${tag}.root" "${out}/rho_ue_payload_${tag}.root.tmp"; mv "${out}/rho_ue_payload_${tag}.root.tmp" "${out}/rho_ue_payload_${tag}.root"
log "inputs ${n} from ${indir}"
md5sum "${out}/rho_ue_payload_${tag}.root"
