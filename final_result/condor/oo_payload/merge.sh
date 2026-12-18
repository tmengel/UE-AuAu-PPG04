#!/usr/bin/env bash
# PPG-04 final: merge one pass of the O+O payload jobs into its product (calib/oo/). Never overwrites.
#   merge.sh knee  -> calib/oo/knee.txt             (3.26 x mean minimum-bias charge, make_mean_knee_table.C)
#   merge.sh smap  -> calib/oo/smap_payload.root    (one period for the three runs; binning = first of a, e, c, b
#                     with an event-weighted fall-back <= 5 % in all layers, else b with NOT_MET; rule of the v4 set)
#   merge.sh ue2   -> calib/oo/rho_ue_payload_2pass.root (make_rho_ue_payload.C, min_events 50, 2 passes)
# Macros: jstgtf03 (read only). Sums go to <store>/sums. FORCE=1 merges although jobs are missing.
set -euo pipefail
script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ana="$(cd "${script_dir}/../.." && pwd)"
step=${1:?Usage: merge.sh <knee|smap|ue2>}
store=${PPG04_OO_PAYLOAD:-/sphenix/tg/tg01/jets/tmengel/ppg04/oo/payload_v001}
joblist=${PPG04_OO_JOBLIST:-${ana}/condor/lists/oo_payload.list}
marks=${ana}/condor/oo_payload/marks/${step}
out=${ana}/calib/oo
J=/sphenix/user/tmengel/jstgtf03
MK=${J}/macros/calibrations/jets/rho_ue_calib
log() { echo "$(date '+%F %T') merge ${step}: $*"; }
die() { log "ERROR: $*"; exit 1; }
new() { [ ! -e "$1" ] || die "$1 exists"; }

set +u; export JSTGTF03_INSTALL=${J}/install_v4_ana589; source "${J}/setup.sh" ana.589 > /dev/null 2>&1; set -u
export ROOT_INCLUDE_PATH=${JSTGTF03_INSTALL}/include:${ROOT_INCLUDE_PATH:-}
[ "$(basename "$(readlink -f "${OFFLINE_MAIN}")")" = ana.589 ] || die "not ana.589"

files=${out}/${step}.files
find "${marks}" -name '*.done' -exec awk 'FNR == 1 {print $1}' {} + | sort > "${files}.$$"
n=$(wc -l < "${files}.$$"); m=$(wc -l < "${joblist}"); log "${n} of ${m} jobs done"
[ "${n}" -gt 0 ] || die "no outputs"
[ "${n}" = "${m}" ] || [ "${FORCE:-0}" = 1 ] || die "incomplete"
mv "${files}.$$" "${files}"
mkdir -p "${store}/sums"
sum="${store}/sums/${step}_all.root"

case "${step}" in
knee)
    new "${out}/knee.txt"; new "${sum}"
    hadd -j 4 "${sum}" @"${files}" > "${out}/knee.hadd.log" 2>&1 || die "hadd"
    root -l -b -q "${J}/calibrations/campaign_v4set/batches/frozen_v5/macros/make_mean_knee_table.C(\"${sum}\",\"${out}/knee.txt\",3.26)" > "${out}/knee.log" 2>&1 || die "knee table"
    [ -s "${out}/knee.txt" ] || die "no table"
    cat "${out}/knee.txt" ;;
smap)
    new "${out}/smap_payload.root"; id=82546
    D=${store}/smap_period; mkdir -p "${D}/payloads" "${D}/tables"; new "${D}/tables/fallback_${id}.txt"
    awk -v id="${id}" 'BEGIN {printf "%s 1", id} {printf " %s", $1} END {print ""}' "${files}" > "${out}/smap_${id}.list"
    t=$(mktemp -d "${_CONDOR_SCRATCH_DIR:-/tmp}/per_XXXXXX"); cp "${J}/calibrations/packaging/smap_period/make_smap_period.C" "${t}"; cd "${t}"
    root -l -b -q -e "gSystem->AddIncludePath(\"-I${JSTGTF03_INSTALL}/include -I${OFFLINE_MAIN}/include\")" -e '.L make_smap_period.C+' \
        -e "gSystem->Exit(make_smap_period(\"${out}/smap_${id}.list\",\"${D}\",\"${id}\",\"${t}/tmp\"));" > "${out}/smap.log" 2>&1 || { tail -5 "${out}/smap.log"; die "period maps"; }
    awk -v id="${id}" -v ord="a e c b" 'NR == 1 {for (i = 2; i <= NF; ++i) h[i - 1] = $i; next}
        {for (i = 1; i <= NF; ++i) if (match(h[i], /_evfrac_/)) {b = substr(h[i], 1, RSTART - 1); if ($i + 0 > v[b]) v[b] = $i + 0; s[b] = 1}}
        END {n = split(ord, o, " "); for (i = 1; i <= n; ++i) if (s[o[i]] && v[o[i]] <= 0.05) {print id, o[i], v[o[i]]; exit} for (i = n; i >= 1; --i) if (s[o[i]]) {print id, o[i], v[o[i]], "NOT_MET"; exit} print id, "NONE"}' \
        "${D}/tables/fallback_${id}.txt" > "${out}/smap_choice.txt"
    log "binning: $(cat "${out}/smap_choice.txt")"
    f=${D}/payloads/smap_payload_${id}_$(awk '{print $2}' "${out}/smap_choice.txt").root
    [ -s "${f}" ] || die "no payload ${f}"
    cp "${f}" "${out}/smap_payload.root.tmp"; mv "${out}/smap_payload.root.tmp" "${out}/smap_payload.root"
    ls -la "${out}/smap_payload.root" ;;
ue2)
    new "${out}/rho_ue_payload_2pass.root"; new "${sum}"
    hadd -j 4 "${sum}" @"${files}" > "${out}/ue2.hadd.log" 2>&1 || die "hadd"
    root -l -b -q "${MK}/make_rho_ue_payload.C(\"${sum}\",\"${out}/rho_ue_payload_2pass.root\",50,2)" > "${out}/ue2.log" 2>&1 || die "payload"
    [ -s "${out}/rho_ue_payload_2pass.root" ] || die "no payload"
    ls -la "${out}/rho_ue_payload_2pass.root" ;;
*) die "unknown step" ;;
esac
{ echo "product of merge.sh ${step}, $(date '+%F %T') on $(hostname -s), ana.589, jstgtf03 install_v4_ana589"; echo "inputs ${files} ($(wc -l < "${files}") job outputs of ${joblist})"; } > "${out}/${step}.PROVENANCE.txt"
log "done"
