#!/usr/bin/env bash
# Submits the embedded-probe pass ( probe_v002 ): 228 Au+Au and 9 O+O jobs. Run once, on a submit host.
set -eo pipefail
cd /sphenix/user/tmengel/UE-AuAu-PPG04/final_result
mkdir -p condor/logs/probe2_auau_Jet10
condor_submit condor/probe/probe_v2.job joblist=/sphenix/user/tmengel/UE-AuAu-PPG04/final_result/condor/lists/probe_auau_overlay_Jet10.list njobs=76 outdir=/sphenix/tg/tg01/jets/tmengel/ppg04/auau/probe_v002/Jet10 minpt=10 tag=probe2_auau_Jet10
mkdir -p condor/logs/probe2_auau_Jet20
condor_submit condor/probe/probe_v2.job joblist=/sphenix/user/tmengel/UE-AuAu-PPG04/final_result/condor/lists/probe_auau_overlay_Jet20.list njobs=76 outdir=/sphenix/tg/tg01/jets/tmengel/ppg04/auau/probe_v002/Jet20 minpt=10 tag=probe2_auau_Jet20
mkdir -p condor/logs/probe2_auau_Jet30
condor_submit condor/probe/probe_v2.job joblist=/sphenix/user/tmengel/UE-AuAu-PPG04/final_result/condor/lists/probe_auau_overlay_Jet30.list njobs=76 outdir=/sphenix/tg/tg01/jets/tmengel/ppg04/auau/probe_v002/Jet30 minpt=10 tag=probe2_auau_Jet30
mkdir -p condor/logs/probe2_oo_Jet10
condor_submit condor/probe/probe_v2.job joblist=/sphenix/user/tmengel/UE-AuAu-PPG04/final_result/condor/lists/probe_oo_overlay_Jet10.list njobs=3 outdir=/sphenix/tg/tg01/jets/tmengel/ppg04/oo/probe_v002/Jet10 minpt=10 tag=probe2_oo_Jet10
mkdir -p condor/logs/probe2_oo_Jet20
condor_submit condor/probe/probe_v2.job joblist=/sphenix/user/tmengel/UE-AuAu-PPG04/final_result/condor/lists/probe_oo_overlay_Jet20.list njobs=3 outdir=/sphenix/tg/tg01/jets/tmengel/ppg04/oo/probe_v002/Jet20 minpt=10 tag=probe2_oo_Jet20
mkdir -p condor/logs/probe2_oo_Jet30
condor_submit condor/probe/probe_v2.job joblist=/sphenix/user/tmengel/UE-AuAu-PPG04/final_result/condor/lists/probe_oo_overlay_Jet30.list njobs=3 outdir=/sphenix/tg/tg01/jets/tmengel/ppg04/oo/probe_v002/Jet30 minpt=10 tag=probe2_oo_Jet30
