#!/usr/bin/env bash
# Submits the summary pass sumet_v002 of the O+O simulation: 100 jobs, one per tree-file index, with the fixed
# join ( PPG04SumEtFriend_v2.C ) and the truth files of sumet_v001 ( read only ). Run once, on a submit host.
set -eo pipefail
R=/sphenix/user/tmengel/UE-AuAu-PPG04/final_result
O=/sphenix/tg/tg01/jets/tmengel/ppg04/oo
cd "$R"
mkdir -p condor/logs/sumet_oo_v002
condor_submit condor/sumet/sumet_v2.job njobs=100 treedir="$O/sim_v001" outdir="$O/sumet_v002" \
    truthdir="$O/sumet_v001/truth" scales=1.20,1.30,1.32 tag=sumet_oo_v002
