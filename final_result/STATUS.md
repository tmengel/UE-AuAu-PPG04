# ppg04-ceo: status

_Last updated: 2026-12-29 (rho exclusion-threshold and O+O pileup terms in the systematics)_

## Current focus
Every class-binned number was redone after a bug in my histogram code: `cent_bin` from `CentralityReco` is 1-100 and
was treated as 0-based, so all classes were one percentile too peripheral (both systems, data and simulation). Both
drafts carry the corrected numbers (paper `aa07027`, 21 pages; note: see LOG.md 2026-12-29 for the commit). PDFs:
`overleaf_final/{note,paper}/main.pdf`, the only working copies. Next: Tanner reads the drafts and decides the open
questions below.

## State
- Corrected merged files (use these for any class-binned number): tg01 `centfix_v001/<pass>/` (hists_v001, v002, v003,
  v005, v006, thresh_v001, syst_v002, jetcone_v001; axis shifted with `macros/analysis/PPG04CentShift.C`),
  `{auau,oo}/probe_v004/merged/`, `{auau,oo}/corr_v002/merged/` (rerun with the fix). The older merged files keep the
  old convention. README on tg01 is updated. Weight files in `calib/` are in the old convention (class labels and
  N_eff/N one percentile off).
- Still with the off-by-one, not used for a quoted number: `PPG04JetCone.C:362` (wake classes),
  `PPG04TruthRecoMap_v2.C`, `PPG04ZDep.C:211`, `PPG04DiagTree.C`; unchecked: `PPG04ShowerKappa.C`, `PPG04Hists_v7.C`.
- Figures: all of `plots/final/` and `fig/final/` of both Overleaf projects regenerated from the corrected files (tags
  `final`, `final3`, `final5`, `final6`). New macros: `plot_rc_syst_v3.C`, `plot_window_k_v4.C`,
  `plot_window_k_syst_v2.C`, `plot_window_scaling_v2.C`, `plot_rc_gamma_diag.C`; analysis `PPG04Corr_v2.C`,
  `PPG04Probe_v4.C`, `PPG04ProbeMech_v2.C`, `PPG04LayerCov_v2.C`, `PPG04ShuffleTerm.C`, `PPG04ZDep.C`,
  `PPG04ShowerKappa.C`.
- Gamma (x) Gauss fixed by kappa2-4 (`PPG04GammaCum.C`, `plot_rc_gamma_cum.C`): describes Au+Au 0-30 % at R = 0.4
  (0-10 %: theta 1.65 GeV, k 4.6, sigma_G 3.71 GeV, chi2 174/206); fails in peripheral Au+Au and O+O; theta and k are
  not source quantities (shuffled towers: theta 0.77 GeV, k 16). In both drafts (paper `b380ba1`, note `c92bf28`; systematics update: paper `6604697`, note `bd25c49`).
- Window width is now defined as sqrt( < sigma_evt^2 > ) with an equal-weight log-log fit (removes the 3 % mean
  against quadratic-mean offset).
- Systematics: 10-cone pass, layer scales EMCal 1.6 % (Au+Au) / 1.7 % (O+O), IHCal 1.8 %, OHCal 3.2 % (from the notes
  in `context/`, HCals fully correlated, EMCal uncorrelated), O+O minimum-bias efficiency 89.5 +- 1.1 %.
- `context/`: internal notes and slides uploaded by Tanner. Never commit, never send outside.
- Compile the drafts with `TEXINPUTS=.:/sphenix/user/tmengel/jstgtf03/note/ananote/localtex//: BSTINPUTS=.:<same>:`.
- Running: O+O partner data segments (cluster 672705). Fork O stage area `/sphenix/user/tmengel/ppg04_forkO/stage/`
  (25 GB) can be deleted.
- origin Working is at `c7bbc0c`; later commits are local (push not approved).
- Never edit macros, wrappers or calib files that results depend on: write a new version.

## Next steps
1. Tanner reads the drafts; decisions under Open questions.
2. Verify the numbers of the side studies that I have not rerun on corrected files (marked "unverified" below).
3. Fix the remaining class-binned macros (new versions) before any of them feeds a quoted number.
4. O+O probe matching with the partner segments when 672705 is done.

## Open questions (need Tanner)
1. (decided 2026-12-29, Tanner) Layer scales stay 1.6 / 1.7, 1.8, 3.2 %, HCals correlated; software ZS stays 60/30/15.
2. (decided 2026-12-29, Tanner) Rho exclusion-threshold term = half the 5-to-10 GeV difference (rhovar_v001), Au+Au
   only; O+O pileup term 0.6 %, lower side only. Both are in the totals (`plot_rc_syst_v4.C`, tag `final7`, row inputs
   from `syst_v002`). Caveats: payloads not re-derived per variation (upper bound), R = 0.3 / 0.5 not in the pass, the
   0.6 % is from the old class convention. Still open: residual-flow term (my advice: none); no term for omitted jets
   (0.3 % or less); window-k uncertainty does not carry the two terms (not evaluated).
3. Au+Au vertex dependence comes from the centrality calibration (zdep_v002: share of 0-10 % among 0-80 % is 0.992 of
   flat at |z| < 10 cm and 1.21 at |z| = 25-40 cm, 0-5 %: 0.945 / 1.42; the vertex scale over-corrects the MBD charge
   by 5-9 % at |z| = 20-35 cm; at fixed calorimeter sum E_T the width ratio is 0.996 +- 0.001). Slides for the
   centrality group: `slides/2026-12-29_ppg04_centrality_zdep.{pptx,pdf}`; sending them is Tanner's action.
4. O+O kappa in data is 13-17 % above the spatial-spread prediction (Au+Au agrees); not explained.
5. Masked-tower cone fraction at R = 0.4: 62 % (note) against 42 % (fork Z); not reconciled. No correction needed
   either way (sigma clean / all = 1.001-1.005). HIJING has no mask.

## Key results (corrected classes, 10 cones per event, |z| < 60 cm; default = rho method, with flow in Au+Au)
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
- Systematics total (rho, R = 0.4): Au+Au 2.3, 2.3, 2.6, 3.3, 4.2, 5.0, 5.3, 4.7 % (exclusion term 1.4, 1.1, 0.7,
  0.4, 0.2 %); O+O +1.5-1.6 / -1.6-1.7 %. Au+Au 0-10 %: 1.8 % at R = 0.2, 3.4 % at R = 0.6 (exclusion term 2.9 %).
- Probe (Jet20, R = 0.4, classes 0-10, 10-30, 30-50, 50-80 %), mean [GeV] / RMS ratio to random cones: Au+Au rho -0.80
  / 1.078 to -0.70 / 1.116; O+O rho -0.45 / 1.060 to -0.33 / 1.066. Slope of the estimate response: iterative -0.11 to
  -0.12 = excluded jet area, 0 with the exclusion off; rho -0.05 (Au+Au), -0.02 (O+O).
- Veto cones in overlay / data: Au+Au 1.007, 1.011, 1.027, 1.081; O+O 1.07-1.14.
- Flow: sEPD resolution 0.31 (0-5 %), 0.42 (5-10 %), 0.53 (20-25 %); EMCal v2 2.1-6.5 %.
- Layer coefficients (rho, R = 0.4): Au+Au 0.692 / 0.047 / 0.261; O+O 0.796 / 0.028 / 0.176 (EM / IH / OH).

## Side studies (finished; "unverified" = not rerun by me on the corrected files)
- O+O simulation noise: `set_pedestal_scale` differs between builds; the 220 / 400 kHz min-bias calorimeter passes ran
  on ana.564 (0.73 for all layers), predicted width 0.185 GeV against 0.190 measured. The O+O Jet12/20/30 samples do not
  have it (0.113-0.114 GeV).
- Cone-energy deficit of HIJING = layer scales: raw cone mean HIJING / data 0.81-0.82 (O+O), 0.93-0.95 (Au+Au), 0.99-
  1.00 after scaling (unverified). The weighting is the PPG-14 / PPG-22 scheme.
- O+O trigger from the DAQ database: bits 12 (|z| < 10 cm) and 14 (|z| < 150 cm) scaled, confirmed. Cross sections
  (PYTHIA 8.312 x filter efficiency, run 35): Jet12 1.491e-6 b, Jet20 6.27e-8 b, Jet30 2.54e-9 b.
- O+O pileup: mu about 0.023; the MBD charge-sum cut of the min-bias classifier is applied; removing the top 10 % in MBD
  time spread and ZDC lowers sigma by 0.5-0.6 % (unverified).
- kappa against particle level: spatial spread of the deposits and tower sharing (predicted 0.464 / 0.575 / 0.640 against
  0.485 / 0.570 / 0.589 in Au+Au; unverified). Shuffled > fixed-N in the rho set: nonzero event mean of the subtracted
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
