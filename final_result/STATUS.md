# ppg04-ceo: status

_Last updated: 2026-12-22 (late night, v2 histogram pass written and tested, flow read out)_

## Current focus
`_v2` histogram pass RUNNING on condor (submitted 2026-12-23, approved by Tanner): 517 jobs, clusters 669298-669313,
logs `condor/logs/hists2_<block>/`, outputs <species>/hists_v002/<block>/. Do not edit `PPG04Hists_v2.C` or
`condor/hists/hists_v2.{sh,job}` while jobs run. Decision 2026-12-22 (Tanner): 10 cones
per event, z-vertex weight for simulation, PPG22-style sum-E'_T weighting of HIJING for comparison with data per centrality.
- `macros/analysis/PPG04Hists_v2.C` (35 ms/event), `condor/hists/hists_v2.{sh,job}`, same 16 job lists, planned output
  <species>/hists_v002/<block>/. Arguments per block: z weight `calib/{sim,oo_sim}/zweight_v1.txt` for simulation (none for
  data and overlay); layer scales Au+Au sim 1.01,1.31,1.34, O+O sim 1.20,1.30,1.32, 1,1,1 otherwise; sum-E_T axis
  240 bins to 2400 GeV (Au+Au), 150 bins to 300 GeV (O+O).
- Sum-E'_T weighting: x = sum_L scale_L x layer raw E_T. `h2_sumet_cent` and cones / towers / windows against x
  (`h2x_rc*`, `p_towx*`, `p_winsigx*`); the simulation distribution for data class c is
  sum_x n_data,c(x) / n_sim(x) x h2x_sim(x, .) at the plot stage (plot macro NOT written yet).
- Scales = data / sim hijing ratio of the 99 % quantile of the min-bias layer sum E_T (Au+Au agrees with ppg14's
  0.99/1.29/1.34). Not one number: at the median the Au+Au ratios are 1.15/1.50/1.52.
- Tests (wrapper, staged trees): Au+Au sim hijing 1000 events, O+O sim hijing 800, O+O data 800, Au+Au data 3000 (macro):
  OK lines, stored cone reproduced to 3e-7 GeV, tower counts equal, 10 entries per event.
hists_v001 pass COMPLETE: 517 of 517 jobs with the OK line; thresh pass complete (166 of 166). No official hadd yet
(scratch merges only), tg01 README not updated. Tanner 2026-12-22: centrality may move to 2 % bins (plot-macro choice).
Flow (full Au+Au data, `p_epres`, `p_etcos`, `p_towep`; no plot macro yet): sEPD <cos 2(Psi_S - Psi_N)> 0.068, 0.140, 0.156,
0.129, 0.084, 0.042 (0-10 % to 50-60 %), full-plane resolution 0.36, 0.51, 0.53, 0.49, 0.40, 0.29; E_T-weighted EMCal v2
observed 0.90, 2.15, 2.94, 3.05, 2.59, 1.82 %, corrected 2.5, 4.2, 5.5, 6.3, 6.5, 6.3 % (HCals within 10 %); after the
flow subtraction (sub1fl) 0.05-0.09 % EMCal, 0.1-0.35 % IHCal, < 0.1 % OHCal. Third-order plane: <cos 3 dPsi> < 0.01,
resolution about 0.1, v3 not usable. O+O: no event-plane branches in the trees.
Next: check v2 OK lines, resubmit missing lines only; plot macro with the n_data,c(x)/n_sim(x) weighting; official hadd; flow plot macro.

## Analysis chain (2026-12-22, tested on dev samples only)
- `macros/analysis/PPG04Hists.C` (compiled, 18 ms/event): one tree file or a list -> histograms in `z60`, `z10`,
  centrality in 1 % bins. Cones `h2_rc_<set>_r0X` (sets raw, rho, sub1, mult = raw - sum_L rho_L N_L; Au+Au also
  rhonf, sub1fl), shuffled cones `h2_rcshuf`, cones without masked towers `h2_rcclean`; tower moments `p_tow`;
  windows `h2_winsig`, `p_winsig`, `h2_windet` (1x1 to 12x12 and matched 3x4, 5x6, 7x8, 9x10, 11x12); jets; event QA.
- Condor: `condor/hists/hists.sh` + `hists.job`, 16 lists `condor/lists/hists_*.list` (517 jobs, <= 15 min each,
  about 130 CPU-h). One job tested locally (O+O sim hijing line 0, 200 events, OK line). NOT submitted.
  Planned output: /sphenix/tg/tg01/jets/tmengel/ppg04/<species>/hists_v001/<block>/, then hadd per block.
- Plot macros (`macros/plotting/`, PDFs in `plots/{rc,window,validation}/`, untracked): `plot_rc_width.C` (sigma
  against centrality with shuffled cones and predictions), `plot_rc_dist.C` (distributions + Gamma fits),
  `plot_window_scaling.C` (power-law k), `plot_validation.C` (overlays of blocks: zvtx, centrality, MBD charge,
  rho, calo sum E_T, jets). All rendered and looked at on the dev samples.
- Stored cone sums agree with sums recomputed from the tower maps to 1e-6 GeV in all six block types.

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
Intermediate: overlay prep (389 + 362 GB) and embed DSTs (O+O 624 GB) in <species>/overlay_v001/{prep,embed}: kept for now
(Tanner, 2026-12-22).
Content check (first 20k entries) of one tree per block for data and overlay, both species: vertex, centrality,
MBD charge, bunch class and rho / iterative jets at R = 0.2 to 0.6 filled and sensible. Simulation trees were
checked at submission (2026-12-18) only by job counts and the local tests.

## Next steps
1. After approval: submit the histogram pass, check OK lines, hadd per block, update the tg01 README.
2. Rerun all plot macros on the full statistics for R = 0.2 to 0.6; copy the curated ones to `plots/final/`.
3. Add the flow terms (v2, v3 from `p_v2_cent` / event plane) to the predicted sigma; cross-section weights for
   combining the simulation Jet samples; embedded-probe delta pT from the overlay (not in this pass).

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

## Selection check and sim-data comparison (2026-12-22 night)
- Selection verified in code, job counters and trees (one data tree per species, one Au+Au overlay tree): all entries have
  is_minbias = 1, a scaled GL1 bit of 10/12/13/14, |z| < 60 cm, bunch class 0/1/2 with |t0 - t0(run)| < 2.5 / 7.5 ns; TDC-flag
  veto removes 2.1 % (Au+Au) and 3.3 % (O+O) after the vertex cut. Overlay prep and overlay tree macros carry the same chain.
  Simulation trees: valid MBD vertex with |z| < 60 cm only; the 6 % (3 %) of events with is_minbias = 0 are exactly the ones
  without centrality, skipped by PPG04Hists.C. No trigger, TDC or bunch emulation in simulation.
- z vertex: data Au+Au mean +2.0 cm, RMS 11.2 cm; O+O +0.6, 8.3; simulation Au+Au 0.2, 13.7; O+O 0.3, 12.2. Overlay follows data.
  The hists_v001 pass is unweighted.
- Proposed `_v2` histogram pass (NOT written, needs approval): w(z) = data / simulation per species for the simulation blocks,
  a calorimeter sum-E_T axis next to centrality (data footing E'_T = 0.99 / 1.29 / 1.34 x layer sums as in ppg14), and several
  cones per event from the tower maps.
- Full-statistics data (75 of 76 Au+Au files, 90 of 90 O+O, merged in scratch only): R = 0.4 sigma, 0-10 % to 70-80 %,
  iterative 5.12, 4.45, 3.70, 2.96, 2.29, 1.77, 1.37, 1.11; shuffled 3.82 ... 0.97; fixed-N 3.87 ... 0.99. Shuffled / fixed-N =
  0.982 to 0.986 at all centralities = the finite-population factor sqrt( 1 - n/N ) = 0.982 of drawing without replacement
  (cone = 3.6 % of the acceptance). Gamma fits fail in peripheral classes (chi2/ndf 1831 / 147 at 60-70 %).
  Plots: `plots/rc/rc_{dist,width}_full_{auau,oo}_data_*`.

## Open questions (need Tanner)
1. O+O trigger bits 10, 12, 13, 14: confirm these are the MBD coincidence bits of the Run 2025 menu (data z shape has a
   sharp |z| < 10 cm core, as from a vertex-cut trigger). Layer scales above: OK, or use the ppg14 derivation?
2. Predicted sigma: geometric cones have fixed N, so the uncorrelated limit is sqrt( sum_L N_L sigma_L^2 )
   (shuffled cones agree with it); the preliminary form sqrt( N ( sigma^2 + mu^2 ) ) on raw towers overshoots in
   central Au+Au. Which one is quoted as "the prediction" in the final result (both are histogrammed)?
3. Masked towers: 8 always-dead towers plus the z-dependent eta range put >= 1 masked tower in 62 % of R = 0.4
   cones in Au+Au data (10 % at R = 0.2, 77 % at R = 0.6). Default now: keep all cones, sum over good towers,
   `h2_rcclean` as the cross-check. OK, or require clean cones / correct for the missing area?
4. Overlay: rho and calorimeter sum E_T sit above data (O+O Jet10: rho_EM about +0.006 GeV/tower at all
   centralities, OHCal sum E_T about +6 GeV). Expected from the embedded PYTHIA event, but it means the rho
   estimate moves with the jet; to be quantified on full statistics (jet contribution against possible noise
   double counting).

## Key results (dev samples, 6000 events per species: indicative only)
- R = 0.4 sigma( delta E_T ) [GeV], 0-10 % to 70-80 %, |z| < 60 cm (`plot_rc_width.C`):
  Au+Au iterative 5.17, 4.42, 3.63, 3.07, 2.26, 1.90, 1.38, 1.09; tower rho 5.23 ... 1.16; multiplicity 5.71 ... 1.16;
  shuffled 3.80, 3.37, 2.74, 2.28, 1.81, 1.42, 1.17, 0.99; fixed-N prediction 3.87 ... 0.98; Poisson form 7.07 ... 1.00.
  O+O iterative 1.39, 1.29, 1.20, 1.07, 1.02, 0.96, 0.89, 0.92; shuffled 1.16 ... 0.79.
  Central Au+Au cones are 1.36 times the uncorrelated limit; O+O 1.2.
- Window scaling k (iterative set, `plot_window_scaling.C`): Au+Au 0.554 (0-10 %), 0.562, 0.545, 0.520 (60-70 %);
  raw set about 0.015 higher; O+O 0.51 to 0.52.
- Gamma fits (`plot_rc_dist.C`): sqrt(p)/b reproduces sigma; p not constrained with 600 cones per class.
- Validation (dev): Au+Au simulation has lower MBD charge (factor about 1.7), about 10 % lower rho_EM at fixed
  centrality and about 30 % lower OHCal sum E_T in central events than data. Data centrality 0-5 % and 90-95 %
  bins look low (2 to 3 sigma on the dev sample): recheck on full statistics.
- About 6 % of Au+Au simulation events and 3 % of O+O simulation events have no centrality and are skipped.
