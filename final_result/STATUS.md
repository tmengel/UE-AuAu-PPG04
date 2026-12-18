# ppg04-ceo: status

_Last updated: 2026-12-18_

## Current focus
TTree productions (data, simulation, data overlay) for the random-cone and calorimeter-window
analyses, Au+Au Run 2024 and O+O Run 2025. Decisions taken 2026-12-18; condor job request
proposed to Tanner the same day. Waiting for his go-ahead before code, tests or jobs.

## Decisions (Tanner, 2026-12-18)
- Methods: rho method (cand6 + v4 payloads) and iterative. Preliminary area/multiplicity rho only if cheap.
- Overlay: waveform level (B. Seidlitz DataOverlayProduction macros). OHCal software ZS is 15 ADC (EMCal 60, IHCal 30).
- O+O rho payloads: re-derive on ana588/calo004.
- Runs: Au+Au 54911, 54912, 54913. O+O 82546, 82548, 82571 (my choice, see below).
- Vertex: trees with |z| < 60 cm; eta acceptance of cones/windows moves with z; tighten to 30 cm offline if needed.
- Tower maps stored for all selected events. Outputs under /sphenix/tg/tg01/jets/tmengel/ppg04/ (new).
- Order: Au+Au data trees, simulation trees and Au+Au overlay in parallel; O+O payloads, then O+O trees and O+O overlay.

## State
- No code written, no jobs submitted, nothing committed. final_result/ is untracked in the parent repo.
- Au+Au 54911-54913: ana588_pcdb004 DST_CALOFITTING 26/25/25 segments, v4 runtable entry, sEPD EP payload,
  raw DST_TRIGGERED_EVENT_seb* in pro001_pcdb001 and pro002_pcdb003.
- O+O 82546/82548/82571: 427/426/429 ana588_pcdb004 segments (about 100k events each), same s-map period (82388),
  old knees 165.52/165.63/165.14, raw seb DSTs in pro002_pcdb003_v001 (same counts).
  calo004 returns per-run Centrality, CentralityScale, CentralityVertexScale payloads for all three.
- Overlay macros already use software ZS 60/30/15.
- Simulation noise: no updated EMCal pedestal noise was derived in ppg14 or jstgtf03 (no record in either).
  Release macros have no Au+Au pedestal scale (pp 0.75/0.77, O+O 0.45 EMCal; 0.78 IHCal, 0.92 OHCal for O+O).
  Collaboration numbers (J. Park, 2026-11-05): Au+Au data/MC run 31 noise EMCal 31.0/37.9 MeV; proposal to
  scale EMCal MC noise down by about 22 %, not implemented. Existing run 31 DSTs carry the high noise.

## Proposed condor request (not submitted)
Estimates, to be replaced by the measured numbers of one local test job per block.
- A1 Au+Au data trees: 76 segments x 4 = 304 jobs, 25k events, 3 GB, about 3 h, about 70 GB.
- A2 simulation trees: HIJING MB run 31 (300 jobs), PYTHIA-in-HIJING Jet10/Jet30 (380 jobs each),
  O+O HIJING run 35 and PYTHIA-in-O+O (about 250 jobs); 2 GB, 1-2 h.
- A3 Au+Au overlay: prep 76 jobs; embed 6000 jobs x 500 events (Jet10, Jet30: 1.5M each), 8 GB; trees 300 jobs.
- B1 O+O payloads on 60 segments per run: knee (180 jobs), s-map (180), UE (180).
- B2 O+O data trees: 30 segments per run, 360 jobs. B3 O+O overlay: same shape as A3 (prep 90, embed 6000, trees 300).

## Open questions (need Tanner)
1. Go-ahead to write the package and run the local tests (no condor).
2. Simulation EMCal noise: accept run 31 DSTs as they are, or correct (noise-difference smearing is not possible
   since MC is too noisy; options: re-digitize with a scaled pedestal, or assign a systematic)?
3. Overlay samples: Jet10 + Jet30 at 1.5M events each per species?
4. O+O centrality payloads exist in calo004; is their use approved for this analysis?
5. Cone radii and window list (preliminary figures used R = 0.2 cones although the note says 0.4).

## Key results
None yet.
