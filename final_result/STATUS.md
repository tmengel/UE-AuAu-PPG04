# ppg04-ceo: status

_Last updated: 2026-12-30 (1 % centrality classes; variance against cone energy with a quadratic term)_

## Current focus
Finest centrality binning (Tanner 2026-12-30): widths, cone-energy dependence and methods now in 1 % classes
(`plot_paper_fine.C`, `_p3` PDFs); message rewritten around the equal-cone-energy comparison and the three-term
variance law. Paper 29 pages (Overleaf `02cbd08`), note 62 pages (unchanged). Working copies:
`overleaf_final/{note,paper}/main.pdf`. Waiting on Tanner (open questions 7-10, 12).

## State
- Corrected merged files (use these for any class-binned number): tg01 `centfix_v001/<pass>/`,
  `{auau,oo}/probe_v004/merged/`, `oo/probe_v005/merged/`, `{auau,oo}/corr_v002/merged/`, `rhovar_v002/`,
  `oo/jetcone_v002/merged/`. Older merged files and the weight files in `calib/` keep the old class convention.
- Still with the off-by-one, not used for a quoted number: `PPG04JetCone.C`, `PPG04TruthRecoMap_v2.C`,
  `PPG04ZDep.C:211`, `PPG04DiagTree.C`, `PPG04WeightInput_v2.C` (232, 268, 307); fixed versions: `PPG04JetCone_v2.C`,
  `PPG04TruthRecoMap_v3.C`, `PPG04DiagTree_v2.C`, `PPG04Hists_v8.C` (weighted path / overlay mode untested).
- Event-plane passes, all Au+Au, all jobs OK: `auau/epdep_v001` (data, sEPD plane), `auau/probeep_v001`,
  `auau/truthpsi_v001`, `auau/epdeptruth_v00{1,2}` (HIJING, generated and calorimeter planes), `auau/epdep_v002`
  (data, calorimeter planes and n = 3 terms, `PPG04EPDep_v2.C`, 76 jobs). Plots `plot_ep_*.C`, `plot_ep_v3.C`.
- Jet yield against fluctuations: `auau/fakejet_v001` (data 76 jobs, HIJING 38 jobs, `PPG04FakeJet.C`), plots
  `plot_fakejet.C` -> `plots/fakejet/`, `plots/final/fakejet_rho_r0{4,6}_final.pdf`. Unweighted; no truth match.
- Paper figures: `macros/plotting/paper_plot.h` and `plot_paper_<name>.C` (run from the project root) ->
  `plots/paper/`, copies in `plots/final/` and the paper `fig/final/`. Systematic boxes
  `calib/paper/rc_syst_totals_v3.txt`. O+O HIJING in the paper figures is the no-pileup sample.
- Systematics: 10-cone pass, layer scales EMCal 1.6 / 1.7 %, IHCal 1.8 %, OHCal 3.2 % (HCals correlated), O+O
  minimum-bias efficiency 89.5 +- 1.1 %, exclusion term (Au+Au), O+O pileup 0.3 % one-sided.
- The PPG-04 trees use the new sEPD calibration (stored Psi2 flat); the wrong one is the CDB payload of tag calo004
  (Au+Au jet side quest, `/sphenix/user/tmengel/sidequests/2026-12-30-auau-jet-question/`).
- Data EMCal: per-tower `e_raw - e_rhonf` is 1.040 x `bkg_rho_ue` for most towers (origin not investigated;
  `PPG04EPDep_v2.C` uses the tower's own subtracted UE).
- Side quest `side-ue-physics` (`desks/side-ue-physics/`, plots in `plots/` there): correlated EMCal noise in O+O
  data (hot spot north, +0.043 GeV^2 at R = 0.4); 60 ADC zero suppression = 78 MeV (Au+Au) / 180 MeV (O+O), EM / IH
  double ratio O+O / Au+Au 1.26-1.12 with, 1.08-1.07 without.
- `context/`: internal notes and slides. Never commit, never send outside. `slides/`, `desks/` uncommitted.
- Compile the drafts with `TEXINPUTS=.:/sphenix/user/tmengel/jstgtf03/note/ananote/localtex//: BSTINPUTS=.:<same>:`.
- origin Working is at `93a039b`; `9b7c00d` and later are not pushed (approval needed).
- Never edit macros, wrappers or calib files that results depend on: write a new version.
- `/sphenix/user/tmengel/ppg04_forkO/stage/` (25 GB) can be deleted.

## Next steps
1. Tanner's answers (open questions 7-12).
2. Truth-matched fake fraction from the Jet10/20/30 trees; jet-level test of the n = 3 term on overlay.
3. O+O cross-check with the EMCal hot spot masked.
4. New version of `PPG04WeightInput_v2.C`; rerun weights only if a number depends on it.
5. Finer classes for what is still at 10 %: pair-sum decomposition and correlator (`corr` rerun with 2 or 5 %
   classes), HIJING weights per class, systematic rows, window k, kappa4/kappa3 (2-5 %), skewness (1 %).
6. Paper `\todo`s (three); note: add the v3 and jet-yield plots, O+O probe figures from all segments.

## Open questions (need Tanner)
Decided: layer scales and ZS 60/30/15 (1); exclusion term = half the 5-to-10 GeV difference, O+O pileup 0.3 % (2);
no unfolding (6). Resolved: masked-tower fraction (5). Reported, Tanner's action: centrality z dependence slides (3).
4. O+O kappa in data 13-17 % above the spatial-spread prediction; not explained.
7. Residual-flow term: about half of the modulation remains against the true plane (1 % of the width in central
   Au+Au). A term, or a statement that this is what the method does?
8. Prediction figure (iterative set) uses the rho-set systematic boxes; no pass for the iterative set.
9. O+O event plane: no sEPD calibration in this production (MBD-PMT plane offline, or a later re-production).
10. Calorimeter plane and / or n = 3 term in the default. Data result (epdep_v002): the n = 3 term as built widens the
    cones by 2.7-3.5 %; with the optimal scale (0.2) the variance drops by 0.4 % at most. My advice: no n = 3 term
    for the width; a jet-level test is not done. Tanner expects the term to help: his decision.
12. Does the zero-suppression energy difference change the layer-scale / ZS decision; the two plots suggested by
    side-ue-physics (kappa4 kappa2 / kappa3^2 against R; O+O against Au+Au at equal raw cone E_T).

## Key results (corrected classes, 10 cones per event, |z| < 60 cm; default = rho method, with flow in Au+Au)
- 1 % classes (`plot_paper_fine.C`, hists_v002 / hists_v003): 36-38 k Au+Au, 48-54 k O+O events per percentile; stat
  0.1-0.4 % on sigma, scatter about neighbors 0.1-0.3 %, z10 / z60 ratio smooth (1.012 to 1.002 Au+Au, 1.000 O+O).
  sigma rho R = 0.4, Au+Au 0-1 % 5.44, 9-10 % 4.74, 19-20 % 3.94, 39-40 % 2.57, 59-60 % 1.57, 79-80 % 1.05 GeV;
  O+O 0-1 % 1.53, 9-10 % 1.39, 39-40 % 1.13, 79-80 % 0.94 GeV. R = 0.2 / 0.6 Au+Au 0-1 %: 2.49 / 8.45 GeV.
- sigma^2 = s^2 + kappa E + lambda E^2 over percentiles 0-90 (R = 0.2 / 0.4 / 0.6), Au+Au data: kappa 0.493 / 0.588 /
  0.613 GeV, lambda 2.6e-3 / 1.44e-3 / 1.13e-3 (6 / 11 / 17 % of the variance at 0-1 %); HIJING Au+Au kappa 0.479 /
  0.568 / 0.596, lambda 2.6e-3 / 1.31e-3 / 0.92e-3. O+O does not constrain lambda. s (R = 0.4): data 0.88 / 0.86,
  HIJING 1.00 (Au+Au) / 0.75 (O+O no pileup). Shuffled towers kappa 0.36-0.38 everywhere.
- Equal cone energy (R = 0.4): O+O / Au+Au sigma 0.988-0.995 at 1.3-2.8 GeV, 0.96 at 0.25 GeV; HIJING / data Au+Au
  1.105 (0.25 GeV), 1.03 (4), 1.02 (6), 0.98 (15-40 GeV); O+O no pileup 0.90-0.94. Iterative without flow is above
  the default only in 8-40 % (max 2.3 %).
- sigma( delta E_T ) [GeV], rho, 0-10 to 70-80 %: Au+Au R = 0.2: 2.34, 1.95, 1.61, 1.31, 1.05, 0.83, 0.66, 0.55;
  R = 0.4: 5.13, 4.31, 3.55, 2.86, 2.26, 1.76, 1.38, 1.13; R = 0.6: 8.01, 6.76, 5.55, 4.43, 3.46, 2.67, 2.08, 1.69.
  O+O R = 0.2: 0.68 to 0.45; R = 0.4: 1.45, 1.34, 1.25, 1.16, 1.09, 1.03, 0.99, 0.96; R = 0.6: 2.22 to 1.46.
- Methods, R = 0.4, Au+Au 0-10 %: iterative 5.08, rho without flow 5.34, iterative with flow 4.92, multiplicity 5.56,
  raw 8.22. O+O iterative 1.37 to 0.91.
- Rho decomposition, Au+Au 0-10 %, R = 0.4 [GeV]: fixed-N 3.87, shuffled 4.03, diagonal 3.90, + 8 neighbors 4.61, all
  pairs 5.10, measured 5.13. All pairs / measured 0.964-1.020 everywhere. Neighbors carry 78 / 56 / 46 % of the excess
  variance at R = 0.2 / 0.4 / 0.6. Prediction to quote: fixed-N as the baseline (24 % low in central Au+Au), the pair
  sum closes; the v2 term applies only to sets without modulation; the Poisson form is not valid.
- Iterative decomposition (R = 0.4, 0-10 to 60-70 %): fixed-N 3.84 to 1.15, + v2 4.09 to 1.16, observed 5.08 to 1.34.
- Tower correlator (rho, Au+Au 0-10 %): r = 0.084 (phi neighbor), 0.096 (eta), 0.029 (diagonal), < 0.02 at two towers;
  HIJING within 0.007. HIJING tower variance 10 % low (HCal 28 % low, both HCal layers: mean per tower IHCal 0.76, OHCal
  0.74-0.76 of data). O+O: 0.055 / 0.076.
- Long range v2{2}, Au+Au without modulation: 0.026, 0.044, 0.057, 0.064, 0.066, 0.064, 0.060, 0.058; with modulation
  0.004-0.025 (0-50 %), over-subtraction above 50 %.
- Weighted HIJING / data sigma (rho, R = 0.4): Au+Au 0.963, 0.955, 0.957, 0.966, 0.982, 1.000, 1.023, 1.051; O+O
  without pileup 0.905 to 0.875 (reference sample of the paper); O+O 220 kHz 1.12-1.34 (wide EMCal noise, see below).
- s / kappa [GeV] (R = 0.2 / 0.4 / 0.6): Au+Au data 0.437/0.485, 0.888/0.570, 1.317/0.589; O+O data 0.409/0.477,
  0.857/0.569, 1.303/0.604; HIJING Au+Au 0.491/0.478, 0.991/0.571, 1.471/0.597; O+O no pileup 0.366/0.483, 0.749/0.570,
  1.116/0.624.
- Window k (rho): Au+Au 0.544, 0.549, 0.548, 0.543, 0.536, 0.527, 0.518, 0.510 (uncertainty 0.017-0.023: fit range and
  fit weights); O+O 0.532 to 0.520 (0.014-0.018); independent towers 0.487; pair sum 0.547, neighbors only 0.530.
- Cumulants (R = 0.4): Au+Au skewness 0.31 to 0.57; kappa4/kappa3 4.96 to 2.73 GeV; O+O 2.7-2.9 flat.
- Systematics total (rho, R = 0.4): Au+Au 2.35, 2.3, 2.6, 3.3, 4.2, 5.0, 5.3, 4.7 % (exclusion term 1.55, 1.1,
  0.7, 0.4, 0.2 %); O+O +1.5-1.6 / -1.55-1.66 %. Au+Au 0-10 %: 1.84, 2.00, 2.84, 3.55 % at R = 0.2, 0.3, 0.5, 0.6
  (exclusion term 0.46, 0.95, 2.20, 3.04 %). Re-derived 7 GeV payload from 3 runs against the default payload: sigma
  +0.3 to +0.7 % in 0-10 %, no term.
- Probe (Jet20, R = 0.4, classes 0-10, 10-30, 30-50, 50-80 %), mean [GeV] / RMS ratio to random cones: Au+Au rho -0.80
  / 1.078 to -0.70 / 1.116; O+O rho -0.45 / 1.061 to -0.33 / 1.055 (probe_v005). Slope of the estimate response: iterative -0.11 to
  -0.12 = excluded jet area, 0 with the exclusion off; rho -0.05 (Au+Au), -0.02 (O+O).
- Veto cones in overlay / data: Au+Au 1.007, 1.011, 1.027, 1.081; O+O 1.071, 1.086, 1.113, 1.142 with the re-match
  (not a matching artifact; unexplained).
- Third harmonic (Au+Au, long-range correlator): v3{2} 0.013-0.016 in 0-50 %, HIJING 0.011-0.012; 1 % of the cone
  variance at R = 0.4, 0-10 %.
- Event plane, data (R = 0.4, 0-10 to 50-60 %): in - out mean without modulation 4.14, 4.81, 4.11, 2.93, 1.86,
  0.95 GeV; rho with flow 0.44 to 0.06 (6-11 % remains, a measured-plane quantity). sigma_in / sigma_out with flow
  1.092, 1.148, 1.175, 1.188, 1.184, 1.142.
- Generated plane (HIJING, subtraction with the sEPD plane): 50-52 % of the in - out mean remains (expected
  ( 1 - < cos 4 dPsi > ) / 2 = 0.46-0.48); for the data resolution 0.41-0.47, 2 % of the variance. Calorimeter Psi2
  leaves 5-8 % (strip excluded 8-11 %); resolution sEPD 0.26-0.35, calorimeter 0.59-0.77.
- JES in - out of the generated Psi2 (30-40 GeV; 0-10, 10-30, 30-50 %): no flow 0.104, 0.109, 0.076; sEPD 0.060,
  0.060, 0.048; calorimeter 0.018, 0.020, 0.030. In GeV it equals the tower cone at the truth axis. Average JES
  drops by 0.08 (calorimeter plane), 0.03 (strip excluded). Psi3: 4 j3 = 0.072, 0.048, 0.027 at 20-30 GeV.
- Flow-term variants on data (epdep_v002, sigma [GeV], R = 0.4, 0-10 to 50-60 %): no flow 5.337, 4.591, 3.798, 3.034,
  2.361, 1.819; default 5.125, 4.308, 3.544, 2.860, 2.259, 1.764; calorimeter Psi2 4.914 to 1.710 (autocorrelation);
  strip excluded 5.342, 4.431, 3.641, 2.957, 2.358, 1.857; default + strip-excluded n = 3 term 5.267, 4.423, 3.646,
  2.948, 2.334, 1.825. Optimal scale of the n = 3 term 0.205, 0.197, 0.160, 0.122, 0.079, 0.048 (variance gain 0.40
  to 0.02 %); of the n = 2 term 0.49, 0.67, 0.69, 0.63, 0.51, 0.34. Calorimeter sets fail above 60 %.
- Jets / [ N_trial P( delta E_T ) ], Au+Au min-bias data, rho: R = 0.4, 0-10 %: 1.69, 1.35, 1.19, 1.17, 1.22, 1.29,
  1.41, 1.54, 1.46 at 7-23 GeV; R = 0.6: 2.2 at 7 GeV, 1.11-1.25 at 15-25 GeV; 40-50 %: 1.2 to 2.5, rising. The
  uncalibrated min-bias jet yield follows the cone tail over the reach of 3.4 M events. Not a fake rate.
- Jet response in - out, data procedure (0-10, 10-30, 30-50 %): 20-30 GeV rho no flow 28.6, 28.6, 16.2 %, with flow
  5.9, 5.0, 3.4 %. Probe mean in - out with flow 0.81, 0.86, 0.49 GeV, twice the random-cone remainder (unexplained).
- Flow: sEPD resolution 0.31 (0-5 %), 0.42 (5-10 %), 0.53 (20-25 %); EMCal v2 2.1-6.5 %.
- Layer coefficients (rho, R = 0.4): Au+Au 0.692 / 0.047 / 0.261; O+O 0.796 / 0.028 / 0.176 (EM / IH / OH).

## Side studies (finished; "unverified" = not rerun by me on the corrected files)
- O+O simulation noise: `set_pedestal_scale` differs between builds; the 220 / 400 kHz min-bias calorimeter passes ran
  on ana.564 (0.73 for all layers), predicted width 0.185 GeV against 0.190 measured. The O+O Jet12/20/30 samples do not
  have it (0.113-0.114 GeV).
- Cone-energy deficit of HIJING = layer scales (rerun, `PPG04ConeMeanRatio.C`): raw cone mean HIJING / data O+O no
  pileup 0.81-0.83, 0.99-1.01 after scaling; Au+Au 0.90-0.95, 0.967-1.015 after (0-10 %: 0.99-1.00; 10-20 %: 0.97-
  0.98, a 2 % step that looks like a class-definition mismatch; weights still in the old convention).
- O+O trigger from the DAQ database: bits 12 (|z| < 10 cm) and 14 (|z| < 150 cm) scaled, confirmed. Cross sections
  (PYTHIA 8.312 x filter efficiency, run 35): Jet12 1.491e-6 b, Jet20 6.27e-8 b, Jet30 2.54e-9 b.
- O+O pileup: mu about 0.023; the MBD charge-sum cut of the min-bias classifier is applied; removing the top 10 % in MBD
  time spread and ZDC lowers sigma by 0.5-0.6 % (unverified).
- kappa against particle level: spatial spread of the deposits and tower sharing (predicted 0.464 / 0.575 / 0.640 against
  0.485 / 0.570 / 0.589 in Au+Au, confirmed; O+O predicted 0.414 / 0.491 / 0.516 against 0.477 / 0.569 / 0.604, and
  O+O HIJING without pileup shows the same excess, so the shortfall is in the prediction, origin not identified). Shuffled > fixed-N in the rho set: nonzero event mean of the subtracted
  tower E_T. Gamma fits fail because the single-tower distribution is not Gamma-like and towers are correlated.
- Jet wake: not sensitive (expected 0.1-0.3 GeV under a recoil of 0.4-1.8 GeV); dropped from the paper.

## Facts worth keeping (production)
- Selection: MBD min-bias, scaled GL1 bit 10/12/13/14, |z| < 60 cm, bunch class 0/1/2, TDC-flag veto (removes 2.1 %
  Au+Au, 3.3 % O+O). Simulation: valid vertex only.
- `cent_bin` is 1-100. Class c (0-based, width w) = ( cent_bin - 1 ) / w.
- Run 31 Jet samples of the same segment share the HIJING event; O+O Jet trees have no HIJING-only towers.
- Overlay evtseq = evtseq of the data event; matching needs the data segment in the tree production.
- tg01: copy inputs to local scratch before ROOT reads them; hadd sums value-holding histograms.
- Other schedds: `condor_q -name sphnxuser01.sdcc.bnl.gov tmengel`; submissions there only through the wsl2-user session.
