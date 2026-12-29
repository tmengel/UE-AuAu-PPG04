#!/usr/bin/env bash
# Submits the weight-input pass v004 ( partner-event E'_T, map as fallback ) for the O+O Jet12 / Jet20 / Jet30 samples ( 3 x 5 jobs ): E'_T of the
# simulation is the truth sum E_T of the HIJING event mapped per centrality class ( calib/oo_sim/sumet_map_v2.root applied to the
# summary files of sumet_v002 ), because these trees have no HIJING-only towers. Data target: winput_v001.
set -eo pipefail
R=/sphenix/user/tmengel/UE-AuAu-PPG04/final_result
O=/sphenix/tg/tg01/jets/tmengel/ppg04
cd "$R"
for s in Jet12 Jet20 Jet30; do
    list="$R/condor/lists/hists_oo_sim_$s.list"
    n=$(wc -l < "$list")
    mkdir -p "condor/logs/winput4_oo_sim_$s"
    condor_submit condor/weights/winput_v4.job joblist="$list" njobs="$n" outdir="$O/oo/winput_v004/sim_$s" \
        scales=1.20,1.30,1.32 sumetbins=1200 sumetmax=300 jetpt=0 mapfile="$R/calib/oo_sim/sumet_map_v2.root" \
        sumetdir="$O/oo/sumet_v002" tag="winput4_oo_sim_$s"
done
