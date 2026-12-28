#!/usr/bin/env bash
# Submits the truth sum E_T / summary pass of the O+O simulation ( sumet_v001 ): 100 jobs, one per tree-file
# index ( min-bias HIJING 0 to 99, Jet12 / 20 / 30 0 to 49 ). Run once, on a submit host.
set -eo pipefail
R=/sphenix/user/tmengel/UE-AuAu-PPG04/final_result
O=/sphenix/tg/tg01/jets/tmengel/ppg04/oo
cd "$R"
mkdir -p condor/logs/sumet_oo_v001
condor_submit condor/sumet/sumet.job njobs=100 treedir="$O/sim_v001" outdir="$O/sumet_v001" \
    scales=1.20,1.30,1.32 tag=sumet_oo_v001
