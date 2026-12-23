#!/usr/bin/env bash
# Submits the weight-input pass ( winput_v001 ): TH3 ( centrality, z, sum E'_T ) of data and of every simulation
# sample, both species. 76 + 4 x 38 Au+Au and 90 + 10 + 3 x 5 O+O jobs. Run once, on a submit host.
set -eo pipefail
R=/sphenix/user/tmengel/UE-AuAu-PPG04/final_result
O=/sphenix/tg/tg01/jets/tmengel/ppg04
cd "$R"
submit()
{
    # <species> <block> <scales> <bins> <max> <jet pt>
    local list="$R/condor/lists/hists_$1_$2.list"
    local n
    n=$(wc -l < "$list")
    mkdir -p "condor/logs/winput_$1_$2"
    condor_submit condor/weights/winput.job joblist="$list" njobs="$n" outdir="$O/$1/winput_v001/$2" \
        scales="$3" sumetbins="$4" sumetmax="$5" jetpt="$6" tag="winput_$1_$2"
}
submit auau data 1,1,1 1200 2400 20
for b in sim_hijing sim_Jet10 sim_Jet20 sim_Jet30; do submit auau "$b" 1.01,1.31,1.34 1200 2400 0; done
submit oo data 1,1,1 1200 300 20
for b in sim_hijing sim_Jet12 sim_Jet20 sim_Jet30; do submit oo "$b" 1.20,1.30,1.32 1200 300 0; done
