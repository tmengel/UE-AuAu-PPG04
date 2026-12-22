# ppg04-ceo: status

_Last updated: 2026-12-22 (17:40)_

## Current focus
TTree productions for the random-cone and calorimeter-window analyses (Au+Au Run 2024, O+O Run 2025) are
complete and verified. Next is the analysis on these trees. Decisions and build notes: `CLAUDE.md`.

## State: production complete (2026-12-22), nothing running
All under /sphenix/tg/tg01/jets/tmengel/ppg04/ (README.md there has the same table). Every job has its "OK" line
(events read = events in the input), 0 errors, no .tmp files. Logs: condor/logs/<tag>/.
| Block | Directory | Files | Events | Size |
|---|---|---|---|---|
| Au+Au data | auau/data_v001 | 76 | 7.52M read, 3.36M selected | 280 GB |
| Au+Au sim hijing / Jet10 / Jet20 / Jet30 | auau/sim_v001/<sample> | 4 x 380 | 1.90M per sample | 685 GB |
| Au+Au overlay trees Jet10 / Jet20 / Jet30 | auau/overlay_v001/trees/<sample> | 3 x 76 | 1.52M per sample | 383 GB |
| O+O data | oo/data_v001 | 90 | 9.00M read, 4.84M selected | 233 GB |
| O+O sim hijing / Jet12 / Jet20 / Jet30 | oo/sim_v001/<sample> | 100 + 3 x 50 | 500k + 3 x 250k | 60 GB |
| O+O overlay trees Jet10 / Jet20 / Jet30 | oo/overlay_v001/trees/<sample> | 3 x 39 | 1.56M per sample | 230 GB |
Intermediate: overlay prep (389 + 362 GB) and embed DSTs (O+O 624 GB) in <species>/overlay_v001/{prep,embed}.
Content check (first 20k entries) of one tree per block for data and overlay, both species: vertex, centrality,
MBD charge, bunch class and rho / iterative jets at R = 0.2 to 0.6 filled and sensible. Simulation trees were
checked at submission (2026-12-18) only by job counts and the local tests.

## Next steps
1. Analysis macros on the trees: random cones and calo windows (delta pT widths, predicted sigma, gamma fits).
2. Fuller validation plots per block (centrality, zvtx, rho, jet spectra; data against overlay and simulation).
3. Decide whether the prep and embed DSTs (about 1.4 TB plus the Au+Au embed) are kept after validation.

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

## Open questions (need Tanner)
1. Keep or remove the overlay prep / embed DSTs once the overlay trees are validated?

## Key results
None yet (productions only).
