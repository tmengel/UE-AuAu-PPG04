#!/usr/bin/env bash
# Submits the O+O embedded-probe pass with the partner data segments ( probe_v005, PPG04Probe_v4.C, 3 x 39 jobs )
# and the O+O overlay jet-cone pass with matched data events ( jetcone_v002, PPG04JetCone.C, 39 jobs ).
# Data partners: oo/data_v002_overlay_partner ( 36 segments ) and oo/data_v001 ( 3 segments ). Run once.
set -eo pipefail
cd /sphenix/user/tmengel/UE-AuAu-PPG04/final_result
for j in Jet10 Jet20 Jet30; do
    mkdir -p condor/logs/probe5_oo_${j}
    condor_submit condor/probe/probe_v4.job joblist=/sphenix/user/tmengel/UE-AuAu-PPG04/final_result/condor/lists/probe5_oo_overlay_${j}.list njobs=39 outdir=/sphenix/tg/tg01/jets/tmengel/ppg04/oo/probe_v005/${j} minpt=10 tag=probe5_oo_${j}
done
mkdir -p condor/logs/jetcone2_oo_overlay_Jet20
condor_submit condor/jetcone/jetcone.job joblist=/sphenix/user/tmengel/UE-AuAu-PPG04/final_result/condor/lists/jetcone2_oo_overlay_Jet20.list njobs=39 outdir=/sphenix/tg/tg01/jets/tmengel/ppg04/oo/jetcone_v002/overlay_Jet20 tag=jetcone2_oo_overlay_Jet20
