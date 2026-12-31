#!/usr/bin/env bash
# 1 % centrality rerun ( 2026-12-30 ): job lists from the finished trees and submission of the chain passes.
#   submit_v001.sh <stage> [submit]      without "submit" only the lists are written and counted
# stages: auau_data    hists,corr,winput,epdep on auau/data_v003 ( 2 trees per job )
#         auau_data_b  the same for the trees that finished later
#         oo_data      hists,corr,winput on oo/data_v003 ( 3 trees per job )
#         oo_partner   hists,winput on oo/data_v002_overlay_partner ( 3 trees per job; the correlator is in corr3_oo_data )
#         sim_winput   winput on oo/sim_nopileup_v002 ( 8 trees per job )
#         sim_auau     hists,corr on Au+Au HIJING with the 1 % weights calib/sim/weights_hijing_c1_v1.root
#         sim_oo       hists,corr on O+O HIJING without pileup, old and new trees, weights_nopileup_c1_v1.root
# Only trees with a finished job are used: the outputs are moved to their final name after the checks in the job.
set -eo pipefail
STAGE=${1:?stage}
MODE=${2:-list}
R=/sphenix/user/tmengel/UE-AuAu-PPG04/final_result
O=/sphenix/tg/tg01/jets/tmengel/ppg04
cd "$R"

make_list()
{
    # <list> <name prefix> <trees per line> <tree ...>
    local list=$1 prefix=$2 n=$3
    shift 3
    [[ -e "$list" ]] && { echo "ERROR: $list exists"; exit 1; }
    printf '%s\n' "$@" | awk -v p="$prefix" -v n="$n" '{ if ( ( NR - 1 ) % n == 0 ) { if ( NR > 1 ) printf "\n"; printf "%s_%04d", p, ( NR - 1 ) / n } printf " %s", $1 } END { printf "\n" }' > "$list"
    echo "$list: $# trees, $(wc -l < "$list") lines"
}
submit()
{
    # <list> <species> <block> <passes> <weights> <jet weights> <scales> <bins> <max> <jet pt> <tag>
    [[ "$MODE" == "submit" ]] || return 0
    [[ -e "condor/logs/${11}" ]] && { echo "ERROR: condor/logs/${11} exists"; exit 1; }
    mkdir -p "condor/logs/${11}"
    condor_submit condor/fine/chain_v1.job joblist="$1" njobs="$(wc -l < "$1")" base="$O/$2" block="$3" passes="$4" \
        weights="$5" jetweights="$6" scales="$7" sumetbins="$8" sumetmax="$9" jetpt="${10}" tag="${11}"
}
L="$R/condor/lists"
case "$STAGE" in
    auau_data)
        [[ -e "$L/fine_auau_data_v003.list" ]] || make_list "$L/fine_auau_data_v003.list" auau_v003 2 "$O"/auau/data_v003/*.root
        submit "$L/fine_auau_data_v003.list" auau data hists,corr,winput,epdep none none 1,1,1 240 2400 20 fine_auau_data ;;
    auau_data_b)
        # trees of auau/data_v003 that finished after the first list was written
        if [[ ! -e "$L/fine_auau_data_v003b.list" ]]; then
            tr ' ' '\n' < "$L/fine_auau_data_v003.list" | grep '\.root$' | sort > "$L/.first"
            mapfile -t rest < <( ls "$O"/auau/data_v003/*.root | sort | comm -23 - "$L/.first" )
            rm "$L/.first"
            make_list "$L/fine_auau_data_v003b.list" auau_v003b 2 "${rest[@]}"
        fi
        submit "$L/fine_auau_data_v003b.list" auau data hists,corr,winput,epdep none none 1,1,1 240 2400 20 fine_auau_data_b ;;
    oo_data)
        [[ -e "$L/fine_oo_data_v003.list" ]] || make_list "$L/fine_oo_data_v003.list" oo_v003 3 "$O"/oo/data_v003/*.root
        submit "$L/fine_oo_data_v003.list" oo data hists,corr,winput none none 1,1,1 150 300 20 fine_oo_data ;;
    oo_partner)
        [[ -e "$L/fine_oo_partner.list" ]] || make_list "$L/fine_oo_partner.list" oo_partner 3 "$O"/oo/data_v002_overlay_partner/*.root
        submit "$L/fine_oo_partner.list" oo data hists,winput none none 1,1,1 150 300 20 fine_oo_partner ;;
    sim_winput)
        [[ -e "$L/fine_oo_nopileup_ext.list" ]] || make_list "$L/fine_oo_nopileup_ext.list" oo_nopileup_ext 8 "$O"/oo/sim_nopileup_v002/hijing/*.root
        submit "$L/fine_oo_nopileup_ext.list" oo sim_nopileup winput none none 1.20,1.30,1.32 150 300 0 fine_oo_nopileup_winput ;;
    sim_auau)
        w="$R/calib/sim/weights_hijing_c1_v1.root"
        [[ -s "$w" ]] || { echo "ERROR: no $w"; exit 1; }
        submit "$L/hists_auau_sim_hijing.list" auau sim_hijing hists,corr "$w" "$R/calib/sim/weights_hijing_jet_v1.root" 1.01,1.31,1.34 240 2400 0 fine_auau_hijing ;;
    sim_oo)
        w="$R/calib/oo_sim/weights_nopileup_c1_v1.root"
        [[ -s "$w" ]] || { echo "ERROR: no $w"; exit 1; }
        j="$R/calib/oo_sim/weights_nopileup_jet_v1.root"
        submit "$L/hists_oo_sim_nopileup.list" oo sim_nopileup hists,corr "$w" "$j" 1.20,1.30,1.32 150 300 0 fine_oo_nopileup_old
        submit "$L/fine_oo_nopileup_ext.list" oo sim_nopileup hists,corr "$w" "$j" 1.20,1.30,1.32 150 300 0 fine_oo_nopileup_ext ;;
    *)
        echo "ERROR: unknown stage $STAGE"
        exit 1 ;;
esac
