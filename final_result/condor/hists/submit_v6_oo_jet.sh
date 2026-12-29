#!/usr/bin/env bash
# Submits the v6 ( partner-event E'_T, map as fallback; weights _v4 ) simulation histogram pass ( hists_v006 ) for the O+O Jet12 / Jet20 / Jet30 samples ( 3 x 5 jobs ):
# as v4, but the map is per centrality class ( PPG04TruthRecoMap_v2.C, sumet_map_v2.root on
# sumet_v002 ) and the weights are calib/oo_sim/weights_<sample>_v4.root ( jet target: _jet_v3, all classes fall back ).
set -eo pipefail
R=/sphenix/user/tmengel/UE-AuAu-PPG04/final_result
O=/sphenix/tg/tg01/jets/tmengel/ppg04
cd "$R"
for s in Jet12 Jet20 Jet30; do
    list="$R/condor/lists/hists_oo_sim_$s.list"
    w="$R/calib/oo_sim/weights_${s}_v4.root"
    wj="$R/calib/oo_sim/weights_${s}_jet_v4.root"
    [[ -s "$w" && -s "$wj" ]] || { echo "ERROR: missing $w or $wj"; exit 1; }
    n=$(wc -l < "$list")
    mkdir -p "condor/logs/hists6_oo_sim_$s"
    condor_submit condor/hists/hists_v6.job joblist="$list" njobs="$n" outdir="$O/oo/hists_v006/sim_$s" \
        weights="$w" jetweights="$wj" scales=1.20,1.30,1.32 sumetbins=150 sumetmax=300 \
        mapfile="$R/calib/oo_sim/sumet_map_v2.root" sumetdir="$O/oo/sumet_v002" tag="hists6_oo_sim_$s"
done
