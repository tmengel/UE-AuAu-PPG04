# ppg04-ceo: status

_Last updated: 2027-01-01 (O+O full-area cones, total-variance window exponent, preliminary archive)_

## Current focus
Tanner 2027-01-01: O+O cones avoid the EMCal noise region, k from the total variance, "finish the paper". Both drafts
updated and pushed to Overleaf: paper 29 pages (`0a020e7`), note 68 pages (`223eca2`, new Sec. 6.14). Working copies:
`overleaf_final/{paper,note}/main.pdf`. Four `\todo`s remain in the paper (layer scales, O+O kappa, detector-level scale,
kappa against 1.5 <pT>).

## State
- Samples: Au+Au 253 segments (10 runs), 14.9 M events; O+O 349 segments (3 runs), 18.77 M. Merged files on tg01:
  `{auau,oo}/hists_v008/merged/`, `corr_v003`, `probe_v006`, `winput_v005`, `auau/epdep_v00{3,4}`.
- O+O default (2027-01-01): `PPG04Hists_v10_clean.C`, `PPG04Corr_v4_hotmask.C`, mask `calib/oo/hotmask_emcal_v1.txt` (51
  towers). Figure inputs: scratch `ppg04_scratch_20261230/in2/` (`hists_oo_data.root`, `corr_oo_data.root` = 349 segments).
  Kept cone fraction 0.752, 0.636, 0.499, 0.350, 0.246 (R = 0.2-0.6).
- Not on the clean-cone selection: probe pass, Jet12/20/30, 220 kHz samples, systematic rows (`rc_syst_totals_v4.txt`,
  extended sample, all cones), event weights and the sum E_T axis. Stored rho / iterative estimates and jets include the
  noise towers.
- Paper figures: `_p5` (`plot_paper_fine.C`, `plot_paper_fine_v2.C`, `plot_paper_corr_*_v2.C`), `_p6` windows
  (`plot_paper_window_total.C`); unchanged `rc_syst_p1`, `gammacum_p4`, `epcone_p4`, `probe_dist_p1`, `probe_slope_p2`,
  `epjet_p2`. Copies in `plots/final/` and the paper `fig/final/`.
- Agent passes of 2026-12-31 / 2027-01-01, results NOT verified by me and not in the drafts: `*_jescal` (emfrac JES
  calibration, in-situ fraction for overlay jets, truth-matched fake fraction), `PPG04EP3*` (sEPD resolution in HIJING, n = 3
  term), `*_wtr` (reweighting checks, pair levels, shower kappa). Scratch `ppg04_scratch_20261230/{jescal,ep3,wtr}/`.
- Open item: HIJING Au+Au rho-set cone mean +0.41 GeV against -0.04 GeV in data.
- Preliminary archive: `../preliminary_archive/` (tree maker, analysis macros, reproduced figures, change list), commit
  `f8f4182`.
- Still with the class off-by-one, not used for a quoted number: `PPG04JetCone.C`, `PPG04TruthRecoMap_v2.C`,
  `PPG04ZDep.C:211`, `PPG04DiagTree.C`, `PPG04WeightInput_v2.C`.
- The trees use the new sEPD calibration (stored Psi2 flat); the CDB payload of tag calo004 is the wrong one.
- `context/`, `ppg04_context/`: internal, never commit. `slides/`, `desks/` uncommitted.
- Compile the drafts with `TEXINPUTS=.:/sphenix/user/tmengel/jstgtf03/note/ananote/localtex//: BSTINPUTS=.:<same>:`.
- origin Working is at `6be8dca`; `f8f4182` and later are not pushed (approval needed).
- Cleanup scripts for Tanner to run (my `rm -rf` calls are refused): scratch `cleanup_tg01_superseded.sh`,
  `cleanup_tg01_perjob.sh`, `cleanup_old_scratch.sh`. To do by me: move the scratch to `final_result/scratch/`, move the
  per-job hot-mask files off tg01, update the tg01 README.

## Next steps
1. Verify the agent results (jescal, ep3, wtr) and bring what holds into the drafts.
2. Probe pass, Jet12/20/30 and systematic rows on the clean-cone selection; statistical uncertainty of k.
3. O+O: HIJING k 0.005-0.015 below data, pair sum 0.002-0.007 below, closure 0.96-0.985: find the cause.
4. Paper `\todo`s (four).
5. Cleanup follow-ups above; legacy removal script once `condor/EMBEDDED_DST_OUT` (98 G) is decided.

## Open questions (need Tanner)
Decided 2027-01-01: O+O full-area cones avoiding the noise region; k from the total variance (13).
4. O+O kappa in data 14-15 % above the spatial-spread prediction; not explained (O+O HIJING shows the same).
7. Residual-flow term: half of the modulation remains against the true plane (1 % of the width in central Au+Au).
   A term, or a statement that this is what the method does?
8. Prediction figure (iterative set) uses the rho-set systematic boxes; no pass for the iterative set.
9. O+O event plane: no sEPD calibration in this production.
10. n = 3 term in the default: as built it widens the cones by 2.7-3.5 %; optimal scale 0.2 gains 0.4 % of the variance
    at most. My advice: no. Tanner expects it to help: his decision.
12. Zero-suppression energy difference against the layer-scale / ZS decision; the two side-ue-physics plots.
14. `condor/EMBEDDED_DST_OUT` (top level, 98 G): keep or remove with the legacy cleanup?

## Final definitions (2027-01-01; replace the O+O cone and all k numbers below)
- O+O sigma rho [GeV], 0-10 to 70-80 %: R = 0.2 0.676, 0.626, 0.583, 0.544, 0.511, 0.485, 0.465, 0.450; R = 0.4 1.450, 1.341,
  1.245, 1.159, 1.087, 1.028, 0.983, 0.948; R = 0.6 2.244 to 1.469; iterative R = 0.4 1.368 to 0.900. 0.2-0.6 % below all cones.
- O+O s / kappa: 0.405 / 0.479, 0.846 / 0.572, 1.311 / 0.608; HIJING no pileup 0.368 / 0.477, 0.750 / 0.576, 1.128 / 0.618;
  HIJING / data R = 0.4 0.903-0.890. O+O / Au+Au at equal cone energy 0.952 (0.25 GeV), 0.981 (1), 0.986-0.990 (1.3-2.8).
- k, total variance (10 % classes): Au+Au 0.567, 0.570, 0.567, 0.562, 0.554, 0.545, 0.536, 0.529 (unc. 0.0006-0.0058), pair sum
  within 0.003, HIJING 0.002-0.005 lower; O+O 0.550 to 0.537 (unc. 0.0004-0.0021), pair sum 0.547 to 0.530, HIJING 0.545 to
  0.522. Iterative: Au+Au 0.564, 0.577, ... 0.514; O+O 0.531 to 0.520.
- O+O skewness 0.58-0.61 (0-30 %), 0.33 at 70 %; kappa4/kappa3 2.61-2.76 GeV; neighbor coefficient in phi 0.053 (HIJING 0.050).

## Key results (corrected classes, 10 cones per event, |z| < 60 cm; default = rho method, with flow in Au+Au)
- Extended sample, 1 % classes: neighbor scatter 0.1 %, z10 / z60 1.002-1.008 (Au+Au), 1.000 (O+O). sigma rho R = 0.4, Au+Au 0-1 %
  5.47, 9-10 % 4.75, 20 % 3.87, 40 % 2.50, 60 % 1.53, 70 % 1.22 GeV; O+O 1.53, 1.40, 1.29, 1.12, 1.01, 0.97 GeV. The 10 % widths
  below (three runs) change by 0.4 % or less (R = 0.4, 0-10 %: 5.141, 1.449). Runs agree within 0.6 % (Au+Au 0-60 %), 1.7 % in 70-80 %.
- sigma^2 = s^2 + kappa E + lambda E^2 (R = 0.2 / 0.4 / 0.6), Au+Au data: s 0.434 / 0.879 / 1.300, kappa 0.494 / 0.588 / 0.614, lambda
  2.5e-3 / 1.42e-3 / 1.10e-3 (6 / 10 / 16 % at 0-1 %); HIJING kappa 0.481 / 0.570 / 0.598, lambda 2.8e-3 / 1.40e-3 / 0.94e-3. Linear:
  O+O data s 0.857 kappa 0.570, HIJING O+O s 0.748 kappa 0.572 (R = 0.4). Shuffled towers kappa 0.36-0.38.
- Equal cone energy (R = 0.4): O+O / Au+Au 0.989-0.995 at 1-2.8 GeV, 0.96 at 0.25; HIJING / data Au+Au 1.11 (0.25), 1.03 (4), 1.02 (6),
  0.99 (15-40 GeV); O+O no pileup 0.90-0.95.
- Window k, extended sample (0-10 / 40-50 / 70-80 %): within event Au+Au 0.542 / 0.533 / 0.507 (pair sum 0.547 / 0.538 / 0.509), O+O 0.532 /
  0.525 / 0.520; total variance Au+Au 0.567 / 0.554 / 0.529 (pair sum 0.567 / 0.555 / 0.525), O+O 0.549 / 0.542 / 0.536. HIJING - data in
  Au+Au: +0.006 to +0.010 within event, -0.001 to -0.005 total: no difference can be claimed.
- Modulation over-subtracts (long-range v2 negative) in 0-4 % and above 47 % Au+Au. Gamma (x) Gauss: acceptable in 0-20 % only
  (221/206, 195/172; 263/142 in 20-30 %). kappa4/kappa3 R = 0.4: 4.9 (0-10 %) to 2.7 GeV.
- sigma_in / sigma_out (rho with flow, R = 0.4): 1.06 in 0-2 %, 1.19 at 30-45 %, 1.11 in 60-70 %, 1.10 +- 0.01 in 70-80 %.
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
