# ppg04-ceo

Stable context for this project. Current state is in `STATUS.md` (imported
below); history is in `LOG.md` (read it only when you need it). Global
standards come from the user-level `CLAUDE.md`.

## Goal
Remake of PPG-04 (underlying-event fluctuations) for the final analysis: random cones and calorimeter windows
in Au+Au (Run 2024) and O+O (Run 2025), in data, simulation and PYTHIA overlaid on min-bias data. Own code, no
reuse of the preliminary analysis code.

## Data and simulation
- Release ana.589, CDB tag calo004, DST_CALOFITTING ana588_pcdb004_v001.
- Data runs: Au+Au 54909, 54911-54914, 54918, 54931, 54933-54935 (253 segments); O+O 82546, 82548, 82571 (349 segments).
  Original sample (systematics, overlay): 54911-54913 and the first O+O segments, 3.36 M / 4.84 M events.
- Simulation: Au+Au run 31 PYTHIA-in-HIJING (Jet10/20/30, CDB MDC2, timestamp 31); O+O run 35 with 220 kHz pileup
  (Jet12/20/30 and MB HIJING, timestamp 35).
- Overlay: PYTHIA Jet10/20/30 + GEANT embedded at waveform level into selected min-bias data events, about 1.5M
  events per sample and species; pedestal runs 54256 (Au+Au), 71668 (O+O).
- Job lists: `condor/lists/`. Payloads: `calib/<species>/runtable.txt` and `knee.txt`.

## Layout
- `src/ppg04tree` modules (PPG04Treev1, PPG04SyncCopyv1), `macros/fun4all/{common,data,sim,overlay}`, `macros/checks`.
- `condor/{data,sim,overlay,oo_payload}`: one wrapper + .job per pass; `condor/logs/<tag>/`.
- `calib/{auau,oo,sim,oo_sim}`: payloads and run tables. `install/ppg04` (data), `ppg04_v2` (Au+Au sim), `ppg04_v3` (overlay, O+O sim).

## Build and run
- `source setup.sh` first, always (a bare shell gets release new, not ana.589). `PPG04_INSTALL` selects the install.
- Wrappers take `<job list> <line> <outdir> ... [events]`: run one line with a few events as the local test.
- Submit: `mkdir condor/logs/<tag>; condor_submit condor/<pass>/<x>.job joblist=<abs> njobs=<n> outdir=<abs> ... tag=<tag>`.
- A job is good only if its .out has the "OK" line. Wrappers never overwrite an output; resubmit only missing lines.
- Never edit a wrapper, macro or install while jobs use it: write a `_v2`.

## Standing decisions
- 2026-12-18: UE subtraction by the rho method (candidate 6, v4 payloads; O+O payloads re-derived on ana588/calo004)
  and the iterative method. Cones and jets at R = 0.2, 0.3, 0.4, 0.5, 0.6.
- 2026-12-18: event selection as PPG14 (MBD coincidence, TDC flag veto, main + secondary bunches); trees keep
  |z| < 60 cm, eta acceptance moves with z; tower maps, MBD charge and bunch class stored for all selected events.
- 2026-12-18: overlay at waveform level, software ZS 60/30/15 (EMCal/IHCal/OHCal).
- 2026-12-18: simulation EMCal noise mismatch is a systematic for now; run 31 DSTs used as they are.
- 2026-12-18: Au+Au flow subtraction uses the ppg14 event-plane calibrations (read-only from the ppg14 area).
- 2026-12-23: default method is the rho method, with flow modulation in Au+Au (set `rho`) and without in O+O; the
  method comparison (rho / iterative, with / without flow) is a result of the paper, not an uncertainty. The
  predicted-width decomposition stays on iterative without flow (the v2 term applies there).
- 2026-12-30: centrality binning as fine as the data hold (Tanner): 1 % classes for cone widths, the cone-energy
  dependence and the method comparison (statistics 0.1-0.4 % per percentile); coarser only where a result needs it.
- 2026-12-22: no scaled-HIJING pass. O+O sim rho payloads from no-pileup HIJING accepted for the 220 kHz samples.
- 2027-01-01: O+O cones are full-area cones: no production-masked tower and no tower of the EMCal correlated-noise
  region (`calib/oo/hotmask_emcal_v1.txt`) in the cone, in data and simulation. Au+Au keeps all cones.
- 2027-01-01: the window exponent k is defined with the total variance (within-event variance + variance of the event
  mean), equal-weight fit over the 17 window sizes.

## Where things live
- Outputs: `/sphenix/tg/tg01/jets/tmengel/ppg04/` (README.md there). Repo tmengel/UE-AuAu-PPG04, branch Working.
- References, read-only: `/sphenix/user/tmengel/ppg14`, `/sphenix/user/tmengel/jstgtf03`.
- `paper/`, `note/`, `conf_note/` are checkouts of the OLD Overleaf projects: read-only references, never edit or push.
- `overleaf_final/note` and `overleaf_final/paper` are the final analysis-note and paper Overleaf projects: drafts are
  `main.tex` there (old text kept as `main_prelim.tex`); commit and push there with git. Never commit them to this repo.

## Working agreement
1. Start from `STATUS.md` and `git log --oneline -10`.
2. Finish a task with `/checkpoint`: it rewrites `STATUS.md`, appends to
   `LOG.md` and commits. Push only after the user has agreed.
3. A decision that will still hold next month goes under "Standing decisions"
   here. Everything else goes in `STATUS.md`.
4. If something needs the user's decision, put it under "Open questions" in
   `STATUS.md` and say so plainly instead of guessing.

@STATUS.md
