# ppg04-ceo: status

_Last updated: 2026-12-30 (paper figures merged, results reordered, message rewritten)_

## Current focus
Paper restructured (2026-12-30): 24 figure environments merged into 11 multi-row figures (stacked existing panel PDFs,
not redrawn; veto figure only in the note), Results ordered by statement (widths; cone energy and HIJING; tower
correlations; windows; shape; methods; background under a jet; event plane; other measurements), abstract, end of the
introduction and Summary rewritten around five results. Paper 28 pages, note 62 pages (unchanged). PDFs:
`overleaf_final/{note,paper}/main.pdf`, the only working copies. Waiting on Tanner (open questions 7-10, framing).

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
- Paper figures: `macros/plotting/paper_plot.h` (helpers) and `plot_paper_<name>.C` -> `plots/paper/paper_<name>_p1.pdf`
  (copies in `plots/final/` and the paper `fig/final/`). Inputs are arguments (corrected merged files); `decomp_rho`
  runs compiled (`.C+`). Systematic boxes: `calib/paper/rc_syst_totals_v1.txt` (Au+Au R = 0.3 / 0.5 exclusion term
  interpolated until rhovar_v002). O+O HIJING in var_mu, skew, k4k3, window_k_pred, sumet_width is the no-pileup sample.
- Class-binned macros fixed in new versions: `PPG04JetCone_v2.C`, `PPG04TruthRecoMap_v3.C`, `PPG04DiagTree_v2.C`,
  `PPG04Hists_v8.C` (tested on one Au+Au segment; weighted path of Hists_v8 and overlay mode of JetCone_v2 untested).
  `PPG04WeightInput_v2.C` (lines 232, 268, 307) still has the off-by-one: source of the old-convention weight files.
- Collected 2026-12-30 (nothing running): O+O probe with all partner segments (`oo/probe_v005/merged/`), O+O veto
  cones (`oo/jetcone_v002/merged/..._centfix.root`), exclusion variation with payloads re-derived per threshold and all
  five radii (tg01 `rhovar_v002/`, payloads `calib/auau/rhovar_v002/`, macro `PPG04RhoVar_v2.C`, totals
  `calib/paper/rc_syst_totals_v3.txt`, note figures tag `final9`), long-range harmonics (`PPG04LongHarm.C`).
- Side-quest server `side-ue-physics` on the hub (`desks/side-ue-physics`); result goes to
  `/sphenix/user/tmengel/sidequests/2026-12-30-ue-physics/RESULT.md`.
- Event-plane passes (2026-12-30, 304 / 304 jobs OK): tg01 `auau/epdep_v001/merged/` (`PPG04EPDep.C`) and
  `auau/probeep_v001/merged/` (`PPG04ProbeEP.C`); figures `plot_paper_ep_{cone,jet}.C`, `plot_ep_*.C` (helpers
  `ep_plot.h`). The flow modulation uses the sEPD Psi2 (mode 3): the plane is not independent of the subtraction.
- Fork O stage area `/sphenix/user/tmengel/ppg04_forkO/stage/` (25 GB) can be deleted.
- Truth-plane passes (2026-12-30, 38 + 152 jobs OK): tg01 `auau/truthpsi_v001/` (`PPG04TruthPsi.C`, generated Psi2
  from the Jet10 DST EventHeader) and `auau/epdeptruth_v001/merged/` (`PPG04EPDepTruth.C`); figures
  `plot_ep_truth_{cone,jet}.C` -> `plots/ep/`, `plots/final/ep_truth_*`. The Au+Au simulation trees do carry the sEPD
  plane and the modulated sets (only O+O has none).
- Calorimeter-plane pass (2026-12-30, 152 jobs OK): tg01 `auau/epdeptruth_v002/merged/` (`PPG04EPDepTruth_v2.C`, flow
  term rebuilt at tower level along other planes); figures `plot_ep_calo_{cone,jes}.C` -> `plots/ep/ep_calo_*`,
  `plots/final/paper_ep_{calo_cone,jes}_p1.pdf`. Cones are scalar tower E_T sums; jets four-vector pT, uncalibrated.
- origin Working is at `93a039b`; `9b7c00d` and later are not pushed (approval needed).
- Never edit macros, wrappers or calib files that results depend on: write a new version.

## Next steps
1. Tanner's answers (open questions 7, 8, physics framing).
2. New version of `PPG04WeightInput_v2.C`; rerun weights only if a number depends on it.
3. Paper `\todo`s: energy-scale references, kappa against 1.5 <pT> from published spectra, jet scale.
4. Small: note O+O probe figures still from the three-file subset.
5. Optional: redraw the merged paper figures with shared axes (new `plot_paper_*` macros) instead of stacked PDFs.

## Open questions (need Tanner)
1. (decided 2026-12-29, Tanner) Layer scales stay 1.6 / 1.7, 1.8, 3.2 %, HCals correlated; software ZS stays 60/30/15.
2. (decided 2026-12-29, Tanner) Rho exclusion-threshold term = half the 5-to-10 GeV difference (rhovar_v001), Au+Au
   only; O+O pileup term 0.3 %, lower side only (Tanner 2026-12-29, after the rerun: MBD time-spread cut alone lowers sigma by 0.1-0.3 %; the ZDC part was a centrality correlation; totals `calib/paper/rc_syst_totals_v2.txt`, note figures tag `final8`). Both are in the totals (`plot_rc_syst_v4.C`, tag `final7`, row inputs
   from `syst_v002`). Updated 2026-12-30 (rhovar_v002, payloads re-derived, all radii): the term does not shrink (it was not an upper
   bound); totals v3. Still open: residual-flow term (my advice: none); no term for omitted jets
   (0.3 % or less); window-k uncertainty does not carry the two terms (not evaluated).
3. Au+Au vertex dependence comes from the centrality calibration (zdep_v002: share of 0-10 % among 0-80 % is 0.992 of
   flat at |z| < 10 cm and 1.21 at |z| = 25-40 cm, 0-5 %: 0.945 / 1.42; the vertex scale over-corrects the MBD charge
   by 5-9 % at |z| = 20-35 cm; at fixed calorimeter sum E_T the width ratio is 0.996 +- 0.001). Slides for the
   centrality group: `slides/2026-12-29_ppg04_centrality_zdep.{pptx,pdf}`; sending them is Tanner's action.
4. O+O kappa in data is 13-17 % above the spatial-spread prediction (Au+Au agrees); not explained.
5. (resolved) Masked-tower cone fraction at R = 0.4 is 42 % in Au+Au; the 62 % was the R = 0.5 value (9.2, 22.7,
   42.3, 62.2, 79.4 % for R = 0.2-0.6; O+O 14.7 / 31.5 / 51.8 % for 0.2 / 0.4 / 0.6). No correction needed.
6. (decided 2026-12-29, Tanner) No unfolding; the statement in the paper only.
7. Residual-flow term in the systematics: reopened. About half of the flow modulation remains against the true plane
   (2 % of the variance, 1 % of the width in central Au+Au); a term, or a statement that this is what the method does?
8. Prediction figure (iterative set) uses the rho-set systematic boxes; a pass for the iterative set is not done.

9. O+O event plane: no sEPD calibration in this production. Options: MBD-PMT plane offline from `mbd_pmt_q`, or a
   later re-production (O+O simulation has no plane either).

10. Adopt a calorimeter-plane (eta strip excluded) and / or a Psi3 flow term in the default subtraction? Needs a pass
   on data. My advice: report as a simulation study, keep the sEPD default (calorimeter plane lowers the JES by
   0.03-0.08, does not reduce the width without autocorrelation, fails above 60 %).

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
- Systematics total (rho, R = 0.4): Au+Au 2.35, 2.3, 2.6, 3.3, 4.2, 5.0, 5.3, 4.7 % (exclusion term 1.55, 1.1,
  0.7, 0.4, 0.2 %); O+O +1.5-1.6 / -1.55-1.66 %. Au+Au 0-10 %: 1.84, 2.00, 2.84, 3.55 % at R = 0.2, 0.3, 0.5, 0.6
  (exclusion term 0.46, 0.95, 2.20, 3.04 %). Re-derived 7 GeV payload from 3 runs against the default payload: sigma
  +0.3 to +0.7 % in 0-10 %, no term.
- Probe (Jet20, R = 0.4, classes 0-10, 10-30, 30-50, 50-80 %), mean [GeV] / RMS ratio to random cones: Au+Au rho -0.80
  / 1.078 to -0.70 / 1.116; O+O rho -0.45 / 1.061 to -0.33 / 1.055 (probe_v005). Slope of the estimate response: iterative -0.11 to
  -0.12 = excluded jet area, 0 with the exclusion off; rho -0.05 (Au+Au), -0.02 (O+O).
- Veto cones in overlay / data: Au+Au 1.007, 1.011, 1.027, 1.081; O+O 1.071, 1.086, 1.113, 1.142 with the re-match
  (not a matching artifact; unexplained).
- Third harmonic (Au+Au, long-range correlator): v3{2} 0.013-0.016 in 0-50 %, HIJING 0.011-0.012; cone variance at
  R = 0.4, 0-10 %: +0.39 GeV^2 (1.5 % of the total), first harmonic -0.75 GeV^2; harmonics together below 1 %.
- Event plane (Au+Au, R = 0.4, resolution corrected, 0-10 to 50-60 %): in - out mean of delta E_T without modulation
  4.14, 4.81, 4.11, 2.93, 1.86, 0.95 GeV; rho with flow 0.44, 0.45, 0.34, 0.20, 0.14, 0.06 (6-11 % remains, origin not
  identified, variance negligible). sigma_in / sigma_out rho with flow 1.092, 1.148, 1.175, 1.188, 1.184, 1.142
  (R = 0.2 the same, R = 0.6 0.01-0.03 lower); rho without flow up to 1.30. Exponent against the in / out density
  ratio 0.90 to 0.58 (centrality dependence: 0.42-0.49). Statistical uncertainties only.
- Generated plane (HIJING, subtraction with the sEPD plane, R = 0.4, 0-10 to 50-60 %): in - out mean without flow
  term 3.18, 3.64, 3.14, 2.33, 1.54, 0.87 GeV, with 1.66, 1.84, 1.56, 1.16, 0.79, 0.45: 50-52 % remains (expected
  ( 1 - < cos 4 dPsi > ) / 2 = 0.46-0.48; same for iterative and R = 0.2, 0.6). Data procedure on the same events:
  3.40, 3.88, 3.38 without, 0.26, 0.35, 0.23 with (6-9 %, as data): the 6-11 % is a measured-plane quantity. For the
  data resolution the fraction is 0.41-0.47: 1.8-2.2 GeV, 2 a2^2 about 0.5 GeV^2 (2 % of the variance). Width ratio
  true plane 1.08-1.18 = data procedure. True resolution 0.26-0.35 = sub-event within 5 % up to 60 %.
- Jet response against the generated plane (0-10, 10-30, 30-50 %): 20-30 GeV 20.6, 22.7, 14.4 % without, 12.1, 13.1,
  9.0 % with flow term (about 60 % remains); 10-20 GeV 42, 51, 34 % and 26, 30, 21 %; data procedure 7.5, 7.8, 0.2
  (+- 2.4-4.1) with flow term.
- Flow-term variants against the generated planes (HIJING, R = 0.4, 0-10 to 50-60 %): in - out mean calorimeter
  Psi2 0.16, 0.21, 0.19, 0.14, 0.12, 0.06 GeV (5-8 % remains; strip excluded 8-11 %; generated plane the same as
  calorimeter). Resolution n = 2: sEPD 0.26-0.35, calorimeter 0.59-0.77 (strip excluded 0.50-0.67). sigma / sigma(no
  flow): sEPD 0.95-0.97, calorimeter 0.90-0.94, strip excluded 0.98-1.02 (the reduction is autocorrelation).
  Calorimeter amplitude is noise above 60 %.
- Third harmonic against generated Psi3: 4 a3 = 1.53, 1.06, 0.74, 0.52, 0.35, 0.19 GeV, untouched by n = 2 terms
  (2 a3^2 = 0.29 GeV^2 in 0-10 %, 1 % of the variance); calorimeter n = 3 term leaves 0.10-0.02 (resolution 0.39-0.14,
  sEPD < 0.08).
- JES = < pT reco / pT truth >, uncalibrated, in / out of generated Psi2 (0-10, 10-30, 30-50, 50-80 %): 20-30 GeV no
  flow 0.840 / 0.683, 0.836 / 0.665, 0.788 / 0.683, 0.744 / 0.716; sEPD 0.797 / 0.706, 0.788 / 0.691, 0.757 / 0.691,
  0.729 / 0.710; strip-excluded calorimeter 0.742 / 0.710, 0.735 / 0.698, 0.719 / 0.688, 0.710 / 0.699. In - out
  30-40 GeV: 0.104, 0.109, 0.076 -> sEPD 0.060, 0.060, 0.048 -> calorimeter 0.018, 0.020, 0.030. In GeV (20-30): 2.95,
  3.50, 1.95 -> 1.71, 2.05, 1.08 = tower cone at the truth axis (3.40, 3.80, 2.02 -> 1.95, 2.18, 1.11): the JES
  modulation is the background under the jet. 10-20 GeV: matched fraction 0.65-0.83 with in - out 0.09-0.10,
  selection dominated. Average JES drops by 0.08 (calorimeter plane), 0.03 (strip excluded). Psi3: 4 j3 = 0.072,
  0.048, 0.027 at 20-30 GeV.
- Jet response in - out (classes 0-10, 10-30, 30-50 %): 20-30 GeV rho no flow 28.6, 28.6, 16.2 %, with flow 5.9, 5.0,
  3.4 % (+- 1.2-2.5); 10-20 GeV 48-64 % against 6.5-10 %. Probe mean in - out with flow 0.81, 0.86, 0.49 GeV, twice
  the random-cone remainder (unexplained).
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
