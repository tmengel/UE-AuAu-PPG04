# ppg04-ceo: status

_Last updated: 2026-12-29 (O+O HIJING without pileup at cone level, final particle-level merge)_

## Current focus
Both drafts carry the sweep of 2026-12-29 plus the noise-against-pileup result and the full particle-level merge (note
`646dae5`, 47 pages; paper `ebc280e`, 23 pages; PDFs `overleaf_final/{note,paper}/main.pdf`, the only working copies). Running: O+O
partner data segments (672705, 36 jobs, none finished). Next: Tanner reads the drafts.

## State
- Inputs of the result (all merged, official, on tg01 under `/sphenix/tg/tg01/jets/tmengel/ppg04/`, README there):
  data and overlay `{auau,oo}/hists_v002/merged/`; simulation `{auau,oo}/hists_v003/merged/` (Au+Au all samples, O+O
  hijing) and `oo/hists_v005/merged/` (O+O Jet12/20/30, truth -> reco map per centrality class); probe
  `{auau,oo}/probe_v002/merged/` (v001 kept; v002 = v001 content + decomposition); threshold `thresh_v001/merged/`. Systematic variations are still from hists_v001
  (one cone per event; central values agree with v002 to the third digit).
- Simulation weights w = w_z x w_x (PPG-14 style): `calib/{sim,oo_sim}/weights_<sample>_v1.root`, jet target
  `_jet_v1.root` (usable in Au+Au 0-10 and 10-20 % only, fallback to min-bias weight elsewhere); O+O Jet samples
  `weights_<sample>_v3.root` with `calib/oo_sim/sumet_map_v2.root`. Chain and closure numbers: LOG.md 2026-12-23 to 28.
- Figures: `plots/{rc,window,validation,probe,weights}/` with tag `final_*`; curated copies in `plots/final/` (85) and
  in `fig/final/` of both Overleaf projects. Flow and threshold figures keep the tag `full_*` (inputs unchanged).
- New plot macros: `plot_rc_summary.C` (sigma all R, methods, prediction), `plot_rc_syst.C` (from PPG04Syst /
  PPG04LayerCov text rows), `plot_rc_dist_v2.C` (Gamma and Gamma x Gauss fits, tag `final2`), `plot_rc_var_mu.C`;
  `macros/analysis/PPG04TruthKappa.C` (standalone g++ on G4Hits HepMC) + `PPG04TruthKappaFit.C`; output
  `truthkappa_v001/` on tg01.
- Plot macros (`macros/plotting/`): `plot_rc_width.C`, `plot_rc_dist.C`, `plot_window_scaling.C`, `plot_window_k_v2.C`,
  `plot_validation.C`, `plot_rc_sumet.C`, `plot_probe.C`, `plot_sim_weights.C`, `plot_flow.C`, `plot_thresh.C`.
- Compile the drafts with `TEXINPUTS=.:/sphenix/user/tmengel/jstgtf03/note/ananote/localtex//: BSTINPUTS=.:<same>:`.
- Superseded, kept, do not use: `oo/sumet_v001/{hijing,Jet12,Jet20,Jet30}` (FAULTY), `oo/winput_v002`, `oo/hists_v004`,
  `sumet_map_v1.root`, weights `_v2`, v002 simulation blocks.
- Never edit macros, wrappers or calib files that results depend on: write a new version.
- Probe v2: `macros/analysis/PPG04Probe_v2.C`, `condor/probe/{probe_v2.sh,probe_v2.job,submit_v002.sh}` (237 jobs, all
  OK), `plot_probe_v2.C` -> `plots/probe/probe_decomp_final_*` (Jet20 copies in `plots/final/` and both Overleaf projects).
- Correlator: `macros/analysis/PPG04Corr.C`, `condor/corr/` (214 jobs, all OK), output `{auau,oo}/corr_v001/merged/`
  on tg01; `plot_corr.C` -> `plots/corr/corr_*_final_*`. Cumulants: `plot_rc_cumulants.C` -> `plots/rc/rc_{skew,kurt,
  k3k2,k4k3}_final_*`. Every major draft update: compile, view, push Overleaf.
- Sweep 2026-12-29 (LOG.md): systematics on the 10-cone pass (`PPG04SystTree.C`, `PPG04Syst_v2.C`, `condor/syst/`,
  `{auau,oo}/syst_v002/`, `plot_rc_syst_v2.C` tag `final4`, `plot_window_k_syst.C`); rho decomposition
  (`plot_rc_decomp_rho.C`); probe mechanism (`PPG04ProbeMech.C`, `plot_probe_mech.C`); veto cones and dphi profile
  (`PPG04JetCone.C`, `condor/jetcone/`, `jetcone_v001`); partner sum E'_T (`PPG04PartnerSumEt.C`, weights `_v4`,
  `oo/hists_v006`, cross-check only); particle level with decays (`PPG04TruthKappa_v2.C`, `truthkappa_v002`, partial
  merge); `PPG04Response.C`, `PPG04Stitch.C`, `plot_stitch.C`; tower diagnostics (`PPG04DiagTowers.C`, `PPG04DiagTree.C`).
- origin Working is at `c75ec15`; commits since are local (push not approved yet).

## Next steps
1. Tanner reads the note and PRC drafts.
2. O+O probe matching with the new partner data segments (`oo/data_v002_overlay_partner`, check OK lines first).
3. O+O simulation: which production setting gives the wide EMCal noise (0.190 GeV) in the pileup samples; do the O+O
   Jet12/20/30 samples share it; compare simulation and data at the same cone energy or the same class?
4. Not done: ZS / noise and calibration-version systematics; corr_v2 for the 12x12 closure; Probe_v3 with the jet
   exclusion switched off; shuffled > fixed-N in the rho set; long-range residual in the rho-with-flow set;
   particle-level kappa against measured (ratio 0.63-0.78, mean response 0.88).

## Open questions (need Tanner)
1. Energy scale: only PPG-14 preliminary-note values exist (EMCal 2.5 %, HCal 2 % calibration, 6.8 % hadronic
   response, no per-layer correlation). Used: 2.5 % / 2 %; with 10 % HCal the central Au+Au total is 3.7 %. Which?
2. O+O minimum-bias efficiency and its uncertainty (Au+Au 93.6 +3.4 -3.1 % relative variation used for both).
3. O+O trigger: read from data, only bits 12 (vertex-restricted, 93 %) and 14 fire. Confirm against the Run 2025 menu.
4. O+O Jet12 cross section 1.4903e-6 b (run-28 table): confirm for run 35. Stitches at 0.974 +- 0.037.
5. Au+Au width is 2-3 % larger at |z| < 10 cm than outside at the same class (tower E_T 4-6 % higher); not in
   HIJING or O+O. Centrality against z in data? Also 0-5 % bin 20 % below flat.
6. HCal energy per tower 25 % low in HIJING (both systems), same deposit size: particle mix, GEANT or calibration?
7. Which prediction is quoted: fixed-N, fixed-N plus v2 term, or the Poisson form? Layer scales for sum E'_T.
8. Jet-wake: the dphi profile is not sensitive (jet sample too small); drop or run a dedicated triggered pass?

## Key results (hists_v002, 10 cones per event, |z| < 60 cm; default = rho method, with flow in Au+Au)
- sigma( delta E_T ) [GeV], rho, 0-10 / 20-30 / 40-50 / 60-70 %: Au+Au R = 0.2: 2.36, 1.64, 1.07, 0.68; 0.3: 3.74, 2.61,
  1.69, 1.05; 0.4: 5.17, 3.62, 2.32, 1.42; 0.5: 6.62, 4.64, 2.94, 1.78; 0.6: 8.07, 5.66, 3.54, 2.13.
  O+O R = 0.2: 0.68, 0.59, 0.52, 0.47; 0.4: 1.46, 1.26, 1.10, 0.99; 0.6: 2.23, 1.92, 1.68, 1.52.
- Iterative (no flow), R = 0.4: Au+Au 5.12, 3.70, 2.30, 1.37; O+O 1.38, 1.19, 1.04, 0.94. Rho is 4-6 % above iterative
  at the same flow setting; flow modulation lowers sigma by 3-4 % (0-10 %) and 7 % (20-30 %).
- Decomposition (iterative, no flow, Au+Au R = 0.4, 0-10 to 60-70 %): fixed-N 3.87, 3.26, 2.71, 2.23, 1.81, 1.45, 1.18;
  plus v2 term 4.12, 3.66, 3.07, 2.47, 1.93, 1.50, 1.19; observed 5.12, 4.45, 3.70, 2.96, 2.30, 1.77, 1.37. The rest
  (ratio 1.18-1.24, same in O+O) is tower-tower correlation. Shuffled / fixed-N = 0.982-0.986 (finite population).
- Weighted HIJING / data, sigma, rho, R = 0.4, 0-10 to 70-80 %: Au+Au 0.963, 0.955, 0.957, 0.965, 0.980, 0.998, 1.021,
  1.048 (R independent within 0.01); O+O 1.119, 1.142, 1.170, 1.203, 1.238, 1.273, 1.307, 1.336 (R = 0.2: 1.15-1.39;
  R = 0.6: 1.11-1.31). `plot_rc_sumet.C`, `plots/rc/rc_sumet_*_final_*`.
- Window exponent k (rho), 0-10 to 70-80 %: Au+Au 0.550, 0.553, 0.551, 0.546, 0.539, 0.530, 0.521, 0.513 (fit-range
  spread 0.016-0.022); O+O 0.534 to 0.519 (0.012-0.017). Independent towers 0.491 (rho), 0.483 (iterative); with the v2
  term 0.506-0.525 (iterative, Au+Au). HIJING: Au+Au 0.553 to 0.516, O+O 0.521 to 0.507. sigma_1: Au+Au 0.54 to 0.16 GeV,
  O+O 0.16 to 0.11. `plot_window_k_v2.C`, `plots/window/window_k_pred_final_*`.
- Embedded probe (all matched events, truth jets above 10 GeV, R = 0.4, Jet20; classes 0-10, 10-30, 30-50, 50-80 %):
  mean [GeV] / RMS ratio to random cones of the same data events. Au+Au rho: -0.80, -0.78, -0.80, -0.71 / 1.078,
  1.085, 1.098, 1.115; iterative: -0.63, -0.87, -1.02, -1.07 / 1.127, 1.140, 1.166, 1.244. O+O rho: -0.45, -0.43,
  -0.39, -0.34 / 1.058, 1.059, 1.061, 1.067; iterative: -1.06, -1.04, -1.05, -1.07 / 1.262, 1.296, 1.337, 1.401.
  Jet10 / Jet30 Au+Au rho means -0.9 / -0.6. R = 0.2 rho: means -0.15 to -0.20, ratios 1.03-1.04. The rho method has
  the smaller bias and excess width in both species. `plot_probe.C`, `plots/probe/probe_dist_final_*`.
- Probe decomposition (probe_v002, Jet20, R = 0.4): delta_probe = delta_data - dUE exactly. RMS(delta_data) / random
  cone = 0.996-1.008 everywhere (closure: the embedded axis is uncorrelated with the event). dUE mean / RMS [GeV]:
  Au+Au rho +0.74/1.38 to +0.71/0.58, iterative +0.96/1.13 to +1.07/0.82; O+O rho +0.46/0.37 to +0.34/0.26, iterative
  +1.06/0.80. corr(delta_data, dUE): Au+Au rho -0.13 to -0.19, iterative -0.21 to -0.51; O+O -0.09 to -0.20. The whole
  probe excess and its mean are the response of the estimate to the jet; zero suppression does not enter delta.
- Analytic k: toy of independent towers reproduces `IndependentVariance` to 1 % (k = 0.491 / 0.483 confirmed).
- Systematics (hists_v001, R = 0.4, 0-10 / 40-50 / 60-70 %): Au+Au total 3.9 / 4.5 / 3.9 %, O+O 3.3 / 3.0 / 2.9 %,
  dominated by the placeholder energy scale (c_L = 0.69 / 0.05 / 0.26 EM / IH / OH in central Au+Au) and class edges.
  JES / JER do not enter cones or windows; sigma is the b term of the JER (b / p_T = 17 % at 30 GeV, R = 0.4, 0-10 %).
- Flow: sEPD resolution 0.40 (5-10 %), 0.535 (20-25 %); EMCal v2 2.0 % (0-5 %) to 6.5 % (40-50 %); residual after the
  subtraction 0.10-0.17 % EMCal. O+O has no event-plane branches.
- Threshold study: a tower threshold does not make real cones follow the Poisson prediction (cones stay 15 % above
  shuffled cones at every threshold).
- Overlay rho shift: rho absorbs 9-10 GeV of embedded EM energy; -0.42 GeV per R = 0.4 cone in O+O, -0.6 GeV in central
  Au+Au; overlay random cones are not usable for the UE width.
- Simulation weights: Au+Au HIJING sum E'_T 6 % (0-10 %) to 15-18 % (10-50 %) below data; after the weight mean and RMS
  agree to < 0.1 %; N_eff / N 0.46-0.89 (Au+Au), 0.69 (O+O), 0.59-0.68 (O+O Jet samples with the map).

- Variance decomposition sigma^2 = s^2 + kappa <E_T^cone,raw> (rho, fit at low cone energy), s / kappa [GeV], R = 0.2 /
  0.4 / 0.6: Au+Au data 0.436/0.487, 0.884/0.573, 1.310/0.594; O+O data 0.409/0.477, 0.858/0.569, 1.303/0.603; HIJING
  Au+Au 0.492/0.473, 0.996/0.563, 1.481/0.585; HIJING O+O 0.601/0.483, 1.216/0.581, 1.813/0.625. kappa is the same in
  both systems and in HIJING (3 %); s is the tower-noise sum (+4-11 %); the O+O HIJING excess is all in s.
  `plot_rc_var_mu.C`, `plots/rc/rc_var_mu_final_*`.
- Particle-level HIJING (|eta| < 1.1, final state, pi0 undecayed): <e> 0.49 GeV, <e^2>/<e> 0.750 GeV (1.5 <e>); cone
  slope O+O 0.760 / 0.805 / 0.813 GeV (R = 0.2 / 0.4 / 0.6), i.e. correlations add 1-8 %; Au+Au (2000 events) 0.80 / 0.92 /
  0.98, poor fits. Measured kappa = 0.63-0.74 x particle level (effective response, not verified); the measured rise of
  kappa with R (24 %) is mostly a detector effect (7 % at particle level).
- Gamma fits: single Gamma fails (chi2/ndf 3082/112 to 23159/38), Gamma x Gauss empirical only. `plot_rc_dist_v2.C`.
- Systematics figure (`plot_rc_syst.C`): Au+Au total 3.5-4.4 %, O+O 2.9-3.2 %; O+O c_L from the iterative set.
- Cumulants (rho, R = 0.4, 0-10 / 20-30 / 40-50 / 60-70 %): Au+Au skewness 0.31, 0.41, 0.52, 0.57; kappa4/kappa3 4.98,
  4.29, 3.47, 3.00 GeV (R = 0.2: 2.2-2.5 flat; R = 0.6: 8.9 to 3.8); O+O 2.7-2.8 flat. gamma2/gamma1^2 = 2.9-3.7 (Gamma:
  1.5). Weighted HIJING reproduces Au+Au. The rise with R and centrality means correlated sources.
  Flow is not the driver: without flow modulation kappa4/kappa3 (0-10 %) is 2.43 / 4.38 / 7.35 GeV (R = 0.2 / 0.4 / 0.6),
  below the set with modulation (2.50 / 4.98 / 8.90); shuffled 1.86 / 2.31 / 3.13. `plot_rc_cum_flow.C`. Run 31 HIJING
  has a flow afterburner with event-by-event fluctuations (Tanner, 2026-12-29).
- Tower correlator (rho, Au+Au 0-10 %): r = 0.084 (phi neighbor), 0.096 (eta), 0.029 (diagonal), < 0.02 at two towers;
  HIJING within 0.006 in all classes, but its HCal tower variance is 27 % low. O+O: 0.055 / 0.076; HIJING tower variance
  46-108 % high, all EMCal, r diluted (the s term). Pair sum / measured cone sigma: 0.990-1.014 (Au+Au), 0.973-1.008
  (O+O). R = 0.4: diagonal 3.93, + 8 neighbors 4.65, all pairs 5.15, measured 5.17 GeV; neighbors carry 78 / 56 / 46 %
  of the excess variance at R = 0.2 / 0.4 / 0.6. Windows: pair sum / quadratic-mean sigma 0.99-1.03 (mean sigma is
  0.5-3.3 % below the quadratic mean); k 0.546 (pair sum) vs 0.544, neighbors only 0.530.
- Long range (|deta| > 1.1), v2{2} without flow modulation, Au+Au 0-10 to 70-80 %: 0.025, 0.043, 0.056, 0.063, 0.066,
  0.064, 0.060, 0.057 (HIJING 0.022 to 0.086); with modulation 0.003-0.025 (0-50 %), over-subtraction above 50 %. O+O
  0.036-0.041, same in HIJING: nonflow.

- Sweep 2026-12-29 (rho, R = 0.4 unless said): systematics total Au+Au 2.1, 2.4, 2.8, 3.5, 4.3, 5.2, 5.6, 5.2 %
  (0-10 to 70-80 %), O+O 2.1-2.5 %; centrality from the efficiency variation (0.3 to 5.2 % Au+Au, 0.1-1.0 % O+O),
  scale 1.8-2.3 %, vertex 0.6-1.0 % Au+Au, masked <= 0.9 %, bunch 0.3-0.7 %; k uncertainty 0.012-0.022 (fit range).
- Rho decomposition, Au+Au 0-10 %: fixed-N 3.90, diagonal 3.93, + 8 neighbors 4.65, all pairs 5.15, measured 5.17 GeV;
  all pairs / measured 0.971-1.014 everywhere. v2 term confirmed three ways (0.3 %). Predicted k depends on the fit
  weights (independent towers 0.474-0.490).
- Probe: slope d<dUE>/d delta_data = -0.11 to -0.12 (iterative, R = 0.4, both systems) = excluded jet area (-0.122);
  rho -0.05 (Au+Au), -0.02 (O+O).
- Veto cones in overlay / data (sigma): Au+Au 1.007, 1.011, 1.026, 1.078; O+O 1.07-1.14.
- Particle level with pi0 decays: <e^2>/<e> 0.69 GeV; cone slopes Au+Au 0.75 / 0.86 / 0.94, O+O 0.71 / 0.77 / 0.77 GeV;
  measured kappa / particle level 0.63-0.78; mean response 0.877.
- HIJING / data per tower in Au+Au: HCal mean 0.74-0.76, variance 0.73-0.79; summed variance 0.916 -> sigma 0.957
  (measured 0.963). EMCal noise variance 27 % high in HIJING -> the 13 % s excess.
- hists_v006 (partner sum E'_T) against hists_v005 (map): widths within 0.3 %.

- O+O HIJING without pileup (2026-12-29; `oo/sim_nopileup_v001`, `oo/sim_400khz_v001`, `oo/hists_v003/sim_nopileup`,
  weights `calib/oo_sim/weights_nopileup{,_jet}_v1.root`, `plots/rc/rc_var_mu_nopileup_*`): EMCal noise width 0.118 GeV
  data, 0.114 no pileup, 0.190 at 220 and 400 kHz (a production setting, not pileup; pileup < 4 % of tower variance).
  Cone level, no pileup, R = 0.2 / 0.4 / 0.6: s 0.366 / 0.748 / 1.116 GeV (data 0.409 / 0.858 / 1.303), kappa 0.483 /
  0.571 / 0.625 (data 0.477 / 0.569 / 0.603). sigma / data 0.87-0.91 flat in centrality and R: the mean raw cone energy of
  HIJING is 18-20 % below data in the same class (both samples), s 10-14 % low (data s is 9 % above its tower sum).
  The 220 kHz ratio 1.11-1.34 was excess noise on top of missing energy.
- Particle level with decays, full merge (72 000 Au+Au, 200 000 O+O; `truthkappa_v002/merged/*_180of180, _40of40`):
  slopes Au+Au 0.749 / 0.862 / 0.942, O+O 0.714 / 0.766 / 0.778 GeV; unchanged from the partial merge.

## Facts worth keeping (production)
- Selection: MBD min-bias, scaled GL1 bit 10/12/13/14, |z| < 60 cm, bunch class 0/1/2, TDC-flag veto (removes 2.1 %
  Au+Au, 3.3 % O+O). Simulation: valid vertex only; 6 % (3 %) of Au+Au (O+O) simulation events have no centrality.
- Run 31 Jet samples of the same segment share the HIJING event; "hijing" trees = HIJING-only towers of the Jet10 DSTs.
  O+O Jet trees have no HIJING-only towers (hence the truth -> reco map).
- Overlay evtseq = evtseq of the data event; matching needs the data segment in the tree production.
- Masked towers: >= 1 masked tower in 62 % of R = 0.4 cones in Au+Au data (10 % at R = 0.2, 77 % at R = 0.6).
- tg01: copy inputs to local scratch before ROOT reads them; hadd sums value-holding histograms (h_thresholds, h_config).
- Other schedds: `condor_q -name sphnxuser01.sdcc.bnl.gov tmengel`; submissions there only through the wsl2-user session.
