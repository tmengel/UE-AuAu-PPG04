# ppg04-ceo: status

_Last updated: 2026-12-22 (12:30)_

## Current focus
TTree productions (data, simulation, data overlay) for the random-cone and calorimeter-window
analyses, Au+Au Run 2024 and O+O Run 2025. Condor plan approved by Tanner 2026-12-18; production running.

## Decisions (Tanner, 2026-12-18)
- Methods: rho method (cand6 + v4 payloads) and iterative. Cones and jets at R = 0.2, 0.3, 0.4, 0.5, 0.6.
- Overlay: waveform level, software ZS 60/30/15 (EMCal/IHCal/OHCal). Samples Jet10, Jet20, Jet30, 1.5M events each per species.
- Simulation EMCal noise mismatch: systematic for now, existing run 31 DSTs used as they are.
- O+O: rho payloads re-derived on ana588/calo004; calo004 centrality approved, MBD charge and bunch stored for rebinning.
- Runs: Au+Au 54911, 54912, 54913. O+O 82546, 82548, 82571.
- Vertex |z| < 60 cm in the trees, eta acceptance moves with z. Tower maps stored for all selected events.
- Outputs: /sphenix/tg/tg01/jets/tmengel/ppg04/ (README.md there).

## Production state (cluster, jobs, result) at 2026-12-22 12:30
| Block | Cluster | Jobs | State |
|---|---|---|---|
| A1 Au+Au data trees | 669124 | 76 | done, 76 OK, 7.52M events read, 3.36M selected, 280 GB |
| A2 Au+Au sim hijing / Jet10 / Jet30 | 669125-7 | 3 x 380 | done, 380 OK each, 5.69M events read, 506 GB |
| A3 Au+Au overlay prep | 669128 | 304 | done, 304 OK, 1.70M selected events, 389 GB |
| A3 Au+Au overlay embed | 669138, retry 669189 | 9120 | Jet10 3040/3040, Jet20 3040/3040, Jet30 3029/3040 (11 slow retry jobs still running) |
| A3 Au+Au overlay trees Jet10 / Jet20 | 669214 | 152 | running since 2026-12-22 (tag overlay_auau_tree_v001) |
| A3 Au+Au overlay trees Jet30 | - | 76 | NOT SUBMITTED: needs the last 11 embed DSTs |
| B1 O+O knee / s-map / UE 2 pass | 669129, 669135, 669145 | 3 x 180 | done, merged: calib/oo/{knee.txt, smap_payload.root, rho_ue_payload_2pass.root, runtable.txt} |
| B2 O+O data trees | 669159 | 90 | done, 90 OK, 9.00M events read, 4.84M selected, 233 GB |
| B3 O+O overlay prep | 669136 | 312 | done, 312 OK, 2.10M selected events, 362 GB |
| B3 O+O overlay embed | 669147, retry 669190 | 9360 | done, 3120/3120 per sample, 624 GB |
| B3 O+O overlay trees | 669213 | 117 | running since 2026-12-22 (tag overlay_oo_tree_v001) |
| O+O sim hijing / Jet12 / Jet20 / Jet30 | 669130-3 | 100 + 3 x 50 | done, all OK, 500k + 3 x 250k events read, 60 GB |

Each block was tested locally (one job, few events) before submission. Logs: condor/logs/<tag>/.
Job success = "OK" line in the .out (payload jobs: .done marker); wrappers never overwrite outputs.
Content check done for one data tree per species (54912 seg 9: 44.9k entries, 164 branches; 82548 seg 130: 54.7k entries, 106 branches).

## Next steps
1. When 669189 is empty: check Jet30 = 3040, make_tree_list.sh for Jet30 (76 lines x 40), submit with tree.job
   (outdir .../auau/overlay_v001/trees, new tag). Resubmit only failed lines if any of the 11 fail.
2. When 669213 and 669214 are empty: OK counts (117, 152), resubmit failures only, content check of one overlay tree per species.
3. /checkpoint, tg01 README update.

## Facts found during production
- O+O knees (3.26 x mean MB charge): 82546 167.62, 82548 167.34, 82571 167.37 (old pro001 values 165.1-165.6).
- Run 31 Jet10 and Jet30 DSTs of the same segment contain the same HIJING event (same b, vertex, MBD charge).
  The "hijing" trees are made from the HIJING-only towers of the Jet10 DSTs, so all three samples share backgrounds.
- Embedding costs about 43 s/event (GEANT of the PYTHIA event), about 6 h per 500-event job, about 55k CPU-h per species.
- O+O jet simulation exists only as Jet5/12/20/30 embedded in HIJING with 220 kHz pileup; used Jet12/20/30 (250k events each)
  and MB HIJING 220 kHz (500k). O+O sim rho payloads (jstgtf03 set "oomb") were derived on MB HIJING without pileup; s-map binning b, NOT_MET.
- Au+Au prep selects about 5600 of 12 500 raw events per chunk; O+O about 51 %.
- O+O pedestal DSTs (run 71668) carry a RunHeader; the embed output then has the pedestal run number and the tree job
  stops ("Mixing run numbers"). Fun4All_PPG04Overlay_Embed_v2.C strips it (embed_v2.sh/.job); Au+Au pedestal DSTs have none.
- New O+O UE payload agrees with the old v4 payload at the few-percent level (mean bin ratio alpha 0.98-1.01, beta 1.01-1.04).
- O+O data trees: about 54 % of events selected, 53 kB per selected event.
- CopyIODataNodes::CopySyncObject is a no-op in ana.589: own module PPG04SyncCopyv1 (install/ppg04_v3).

- GPFS outage 2026-12-19 09:02: running embed jobs exited without output, 7551 O+O embed jobs held (stale file handle).
  Retry lists (same seeds) for lines without output: overlay_{auau,oo}_embed_retry1.list; nothing was overwritten.
- A few Au+Au Jet30 embed jobs need more than 14 h (normal: 5 to 6 h); they progress (checked with condor_ssh_to_job).

## Open questions (need Tanner)
1. Au+Au Jet20 simulation trees (380 jobs, list ready) were not in the approved plan (Jet10/Jet30): run them?
2. Scaled-HIJING variant of the Au+Au simulation trees as a second pass?
3. O+O sim payloads from no-pileup HIJING applied to 220 kHz samples: accept, or re-derive on the pileup sample?
4. Push of branch Working (commits are local only).

## Key results
None yet (productions only).
