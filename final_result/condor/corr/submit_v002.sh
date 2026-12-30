#!/usr/bin/env bash
# Submits the correlator pass ( corr_v002 ): data 76 Au+Au + 90 O+O jobs, weighted HIJING 38 + 10 jobs
# ( event weights calib/{sim,oo_sim}/weights_hijing_v1.root ). Run once, on a submit host.
set -eo pipefail
R=/sphenix/user/tmengel/UE-AuAu-PPG04/final_result
O=/sphenix/tg/tg01/jets/tmengel/ppg04
cd "$R"
submit()
{
    # <species> <sample> <weight file or none> <scales>
    local list="$R/condor/lists/hists_$1_$2.list"
    [[ "$3" == "none" || -s "$3" ]] || { echo "ERROR: missing $3"; exit 1; }
    local n
    n=$(wc -l < "$list")
    mkdir -p "condor/logs/corr2_$1_$2"
    condor_submit condor/corr/corr_v2.job joblist="$list" njobs="$n" outdir="$O/$1/corr_v002/$2" weights="$3" scales="$4" tag="corr2_$1_$2"
}
submit auau data none 1,1,1
submit oo data none 1,1,1
submit auau sim_hijing "$R/calib/sim/weights_hijing_v1.root" 1.01,1.31,1.34
submit oo sim_hijing "$R/calib/oo_sim/weights_hijing_v1.root" 1.20,1.30,1.32
