#!/usr/bin/env bash
# Submits the jet-cone pass ( jetcone_v001 ): Au+Au 76 data + 76 overlay Jet20, O+O 90 data + 39 overlay Jet20.
set -eo pipefail
cd /sphenix/user/tmengel/UE-AuAu-PPG04/final_result
mkdir -p condor/logs/jetcone_auau_data condor/logs/jetcone_auau_overlay_Jet20 condor/logs/jetcone_oo_data condor/logs/jetcone_oo_overlay_Jet20
condor_submit condor/jetcone/jetcone.job joblist=/sphenix/user/tmengel/UE-AuAu-PPG04/final_result/condor/lists/jetcone_auau_data.list njobs=76 outdir=/sphenix/tg/tg01/jets/tmengel/ppg04/auau/jetcone_v001/data tag=jetcone_auau_data
condor_submit condor/jetcone/jetcone.job joblist=/sphenix/user/tmengel/UE-AuAu-PPG04/final_result/condor/lists/jetcone_auau_overlay_Jet20.list njobs=76 outdir=/sphenix/tg/tg01/jets/tmengel/ppg04/auau/jetcone_v001/overlay_Jet20 tag=jetcone_auau_overlay_Jet20
condor_submit condor/jetcone/jetcone.job joblist=/sphenix/user/tmengel/UE-AuAu-PPG04/final_result/condor/lists/jetcone_oo_data.list njobs=90 outdir=/sphenix/tg/tg01/jets/tmengel/ppg04/oo/jetcone_v001/data tag=jetcone_oo_data
condor_submit condor/jetcone/jetcone.job joblist=/sphenix/user/tmengel/UE-AuAu-PPG04/final_result/condor/lists/jetcone_oo_overlay_Jet20.list njobs=39 outdir=/sphenix/tg/tg01/jets/tmengel/ppg04/oo/jetcone_v001/overlay_Jet20 tag=jetcone_oo_overlay_Jet20
