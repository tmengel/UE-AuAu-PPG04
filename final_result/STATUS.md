# ppg04-ceo: status

_Last updated: 2026-12-18 (evening)_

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

## Production state (cluster, jobs, result)
| Block | Cluster | Jobs | State |
|---|---|---|---|
| A1 Au+Au data trees | 669124 | 76 | running |
| A2 Au+Au sim hijing / Jet10 / Jet30 | 669125-7 | 3 x 380 | done, 380 OK each, 5.69M events read, 506 GB |
| A3 Au+Au overlay prep | 669128 | 304 | done, 304 OK, 1.70M selected events, 389 GB |
| A3 Au+Au overlay embed | 669138 | 9120 | submitted 17:45; 3040 jobs x 500 events per sample |
| A3 Au+Au overlay trees | - | 228 | after embed (make_tree_list.sh) |
| B1 O+O knee | 669129 | 180 | done, merged: calib/oo/knee.txt |
| B1 O+O s-map | 669135 | 180 | running; then merge.sh smap |
| B1 O+O UE (2 pass) | - | 180 | after s-map; then merge.sh ue2, calib/oo/runtable.txt |
| B2 O+O data trees | - | 90 | list ready (condor/lists/oo_data.list), needs B1 |
| B3 O+O overlay prep | 669136 | 312 | running |
| B3 O+O overlay embed / trees | - | about 9300 / 117 | after prep; pedestal list calib/oo/pedestal_71668.list |
| O+O sim hijing / Jet12 / Jet20 / Jet30 | 669130-3 | 100 + 3 x 50 | running, no errors so far |

Each block was tested locally (one job, few events) before submission. Logs: condor/logs/<tag>/.
Job success = "OK" line in the .out (payload jobs: .done marker); wrappers never overwrite outputs.

## Next steps
1. s-map merge, UE local test + submit, UE merge, write calib/oo/runtable.txt (run smap ue x x ready), compare with old v4 O+O payloads.
2. O+O data trees: local test with species "oo", submit condor/lists/oo_data.list (90 jobs, 100k events each).
3. O+O embed list (make_embed_list.sh ... oo calib/oo/pedestal_71668.list) once prep 669136 is complete; local test; submit.
4. Overlay trees per species once embed is complete; verify counts of every block; content check of one tree per block.
5. /checkpoint, tg01 README update.

## Facts found during production
- O+O knees (3.26 x mean MB charge): 82546 167.62, 82548 167.34, 82571 167.37 (old pro001 values 165.1-165.6).
- Run 31 Jet10 and Jet30 DSTs of the same segment contain the same HIJING event (same b, vertex, MBD charge).
  The "hijing" trees are made from the HIJING-only towers of the Jet10 DSTs, so all three samples share backgrounds.
- Embedding costs about 43 s/event (GEANT of the PYTHIA event), about 6 h per 500-event job, about 55k CPU-h per species.
- O+O jet simulation exists only as Jet5/12/20/30 embedded in HIJING with 220 kHz pileup; used Jet12/20/30 (250k events each)
  and MB HIJING 220 kHz (500k). O+O sim rho payloads (jstgtf03 set "oomb") were derived on MB HIJING without pileup; s-map binning b, NOT_MET.
- Au+Au prep selects about 5600 of 12 500 raw events per chunk; O+O about 51 %.
- CopyIODataNodes::CopySyncObject is a no-op in ana.589: own module PPG04SyncCopyv1 (install/ppg04_v3).

## Open questions (need Tanner)
1. Au+Au Jet20 simulation trees (380 jobs, list ready) were not in the approved plan (Jet10/Jet30): run them?
2. Scaled-HIJING variant of the Au+Au simulation trees as a second pass?
3. O+O sim payloads from no-pileup HIJING applied to 220 kHz samples: accept, or re-derive on the pileup sample?
4. Push of branch Working (commits are local only).

## Key results
None yet (productions only).
