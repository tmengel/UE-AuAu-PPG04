#!/usr/bin/env bash
# Submits the v3 simulation histogram pass ( hists_v003 ): 4 x 38 Au+Au and 10 + 3 x 5 O+O jobs, with the
# event weights calib/{sim,oo_sim}/weights_<sample>_v1.root ( min-bias target ) and weights_<sample>_jet_v1.root
# ( jet-like target, jet histograms only ). Run once, on a submit host, after the weight files exist.
set -eo pipefail
R=/sphenix/user/tmengel/UE-AuAu-PPG04/final_result
O=/sphenix/tg/tg01/jets/tmengel/ppg04
cd "$R"
submit()
{
    # <species> <sample> <calib dir> <scales> <bins> <max>
    local list="$R/condor/lists/hists_$1_sim_$2.list"
    local w="$R/calib/$3/weights_$2_v1.root"
    local wj="$R/calib/$3/weights_$2_jet_v1.root"
    [[ -s "$w" && -s "$wj" ]] || { echo "ERROR: missing $w or $wj"; exit 1; }
    local n
    n=$(wc -l < "$list")
    mkdir -p "condor/logs/hists3_$1_sim_$2"
    condor_submit condor/hists/hists_v3.job joblist="$list" njobs="$n" outdir="$O/$1/hists_v003/sim_$2" \
        weights="$w" jetweights="$wj" scales="$4" sumetbins="$5" sumetmax="$6" tag="hists3_$1_sim_$2"
}
for s in hijing Jet10 Jet20 Jet30; do submit auau "$s" sim 1.01,1.31,1.34 240 2400; done
for s in hijing Jet12 Jet20 Jet30; do submit oo "$s" oo_sim 1.20,1.30,1.32 150 300; done
