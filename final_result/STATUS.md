# ppg04-ceo: status

_Last updated: 2026-12-28 (O+O Jet samples: truth -> reco sum E_T map per centrality class, weights v3, hists_v005 merged)_

## Current focus
Simulation weights, state 2026-12-23 15:00: weight-input pass 343 / 343 OK (merged files in
`<species>/winput_v001/merged/`), probe pass 237 / 237 OK (not merged yet). Weight files written:
`calib/{sim,oo_sim}/weights_<sample>_v1.root` (min-bias target) and `weights_<sample>_jet_v1.root` (jet target, classes
with < 500 target events get weight 0 = fall back to the min-bias weight). v3 simulation histogram pass: done (see below).
Weight results: Au+Au HIJING sum E'_T is 6 % (0-10 %) to 15-18 % (10-50 %) below data, 12 % above at 70-80 %; after the
weight the mean and RMS agree to < 0.1 %; N_eff / N = 0.79, 0.49, 0.46, 0.49, 0.61, 0.77, 0.89, 0.85 (0-10 to 70-80 %),
max w_x about 10 (10-40 %). O+O HIJING within 7 % of data, N_eff / N about 0.69. z cap of 3 touches < 0.05 % of events.
Jet target (leading R = 0.4 rho jet above 20 GeV): 8057 Au+Au data events, usable only in 0-10 % (N_eff / N 0.66) and
10-20 % (0.23); 436 events in 20-30 %; 7 events in O+O (no jet weight in O+O).
O+O Jet12/20/30 trees have no HIJING-only towers: sum E'_T contains the PYTHIA event (mean 94 to 134 GeV against 70 in
data, 0-10 %), the E'_T weight does not close (N_eff 1-25 %). These samples get the z weight only (x_rebin = 1200).
Control figures: `plots/weights/sim_weights_{x,z}_<tag>_c<lo>_<hi>.pdf`, five copies and the two k plots in `plots/final/`.
PPG-22 truth -> reco map for the O+O Jet12/20/30 samples (Tanner, 2026-12-28; replaces "z weight only"), DONE, map per
centrality class (Tanner, 2026-12-28) is the current version. Chain: `PPG04TruthSumEt.C` (truth sum E_T of the HIJING
GenEvent, standalone g++ build) -> `PPG04SumEtFriend_v2.C` (tree "X": x_raw, truth t; join by evtseq within a tree file)
-> `PPG04TruthRecoMap_v2.C` (per 10 % class of the min-bias HIJING event: mu_c(t) = pol1, residual drawn from the
measured residual histogram of the class; a Jet event takes the class of its min-bias partner event = same HIJING event
in the hijing summary file of the same index, 89 % of Jet events; the rest get the 90-100 % class) -> tree "M" ->
`PPG04WeightInput_v2.C` -> `PPG04Weights.C` -> `PPG04Hists_v4.C`. Condor: `condor/weights/submit_winput_v003.sh` (15
jobs), `condor/hists/submit_v5_oo_jet.sh` (15); all OK lines present, 0 events without map. Outputs: `oo/winput_v003/`,
`oo/hists_v005/merged/ppg04hists_oo_sim_Jet{12,20,30}.root` (CURRENT files of the three O+O Jet samples; hijing stays
v003). Files: `calib/oo_sim/sumet_map_v2.root`, `weights_<sample>_v3.root`, `weights_<sample>_jet_v3.root` (all classes
fall back). Control figures `plots/weights/sim_weights_{x,z}_oo_<sample>_mapc_*`.
Closure on min-bias HIJING (derived on even, tested on odd evtseq), reco / mapped: mean within 0.2 GeV in every class;
RMS 23.2 / 24.7 (0-10 %), 21.0 / 21.8, 19.4 / 19.7, then within 1 %; skewness 0.57 / 0.68 (0-10 %), within 0.06 after;
fraction below zero 13.0 / 13.1 % (60-70 %), 25.8 / 25.6 % (90-100 %). The negative sum E'_T in peripheral classes is in
the reconstructed simulation itself (not a Gaussian artifact, as stated before); data have about half of it (first bin
6.5 % against 17 % at 60-70 %). pol2 for mu_c tested: no gain. Weights v3 (Jet12): mapped mean 61.9 against 69.7 GeV in
data (0-10 %; Jet events sit in a more central class than their HIJING event), weighted mean and RMS within 1 %,
N_eff / N 0.59-0.68 (global map v1: 0.57-0.65), max w_x 1.5-2.7. Jet20 / Jet30 the same within 0.03.
Superseded, kept: global map `PPG04TruthRecoMap.C`, `sumet_map_v1.root`, weights `_v2`, `oo/winput_v002`,
`oo/hists_v004`. `oo/sumet_v001/{hijing,Jet12,Jet20,Jet30}` are FAULTY (evtseq wraps at 100000): do not use;
`oo/sumet_v001/truth/` and `oo/sumet_v002/` are good. Alternative not done (needs Tanner): for the 89 % of Jet events
with a partner, take the partner's reconstructed x_raw directly instead of a map. Not done: plots of the Jet samples.
Jet-target weight (Tanner "Sure", 2026-12-28, read as: keep the fallback to the min-bias weight outside 0-20 % Au+Au).
Simulation weights (Tanner, 2026-12-23): every simulation histogram is filled with w = w_z x w_x as in PPG-14: z-vertex
ratio data / simulation per centrality class (cap 3), times a weight in sum E'_T of the HIJING-only towers within the
class (bins with < 20 simulated events take the nearest used bin, mean 1 per class). Chain, tested locally only:
`PPG04WeightInput.C` (`condor/weights/submit_winput_v001.sh`, done) -> hadd -> `PPG04Weights.C`
(-> `calib/{sim,oo_sim}/weights_<sample>_v1.root`) -> `plot_sim_weights.C` (control figure) -> `PPG04Hists_v3.C`
(`condor/hists/hists_v3.{sh,job}`, weights=<file>, output `hists_v003/sim_<sample>`). v2 simulation
blocks are superseded (one z weight per species, raw-tower E'_T at plot stage); v2 data and overlay blocks are complete
(76, 3 x 38, 90, 3 x 20 OK). Target: min-bias data of the class by default; jet-like target (`h3_cent_z_xjet`, leading
R = 0.4 rho jet above 20 GeV, jet E_T removed) is filled too.
Target rule (Tanner, 2026-12-23): the sum-E_T distribution of the data entries that enter the plot. Cones, windows and
event-level histograms: min-bias data of the class. Jet histograms: jet-like target through `jetweights=<file>` (second
PPG04Weights.C file, target "jet"; classes without a jet target keep the min-bias weight).
Analytic k (2026-12-24, `plot_window_k_v2.C`, `plots/window/window_k_pred_full_{auau,oo}_data_z60.pdf`): independent towers
give 0.490 (0.483 iterative: strip sums are zero), plus the v2 term 0.506-0.525 (iterative, peak 20-30 %) in Au+Au; data
are 0.03-0.06 above (Au+Au), 0.03-0.04 above (O+O, no v2 term): the rest is short-range tower correlation.
v3 simulation pass done 2026-12-24: 177 / 177 OK, merged in `<species>/hists_v003/merged/ppg04hists_<species>_sim_<sample>.root`.
Weighted HIJING against data (v2 data blocks merged in scratch only), rho set, R = 0.4, `plot_rc_sumet.C` tag `v3_*`: Au+Au
sigma ratio 0.963, 0.955, 0.957, 0.965, 0.980, 0.998, 1.021, 1.048 (0-10 to 70-80 %); O+O 1.12 rising to 1.34 (HIJING
tower sigma_1 0.19 against 0.16 GeV in data: noise / 220 kHz pileup suspected, not checked). HIJING window k (rho):
Au+Au 0.553 to 0.516 (data 0.550 to 0.513), O+O 0.521 to 0.507 (data 0.534 to 0.519). z vertex closes after the weight.
Window k against centrality: `plot_window_k.C`, `plots/window/window_k_full_{auau,oo}_data_z60.pdf` (fit-range spread
about 0.02 on k); not yet in the drafts.
Drafts live in the final Overleaf projects: `overleaf_final/note/main.tex` (20 pages) and `overleaf_final/paper/main.tex`
(10 pages), pushed 2026-12-23 with the rho method as default (tables, figures, systematics redone for set `rho`).
`note/main_final.tex` and `paper/main_final.tex` in the old checkouts are superseded: do not edit them.
Compile with `TEXINPUTS=.:/sphenix/user/tmengel/jstgtf03/note/ananote/localtex//: BSTINPUTS=.:<same>:`.
v2 histogram pass: 305 of 517 OK at 2026-12-23 11:05; the 185 idle jobs were moved to sphnxuser01 by Tanner (line lists in
`condor/hists/move_v2/`, job file `hists_v2_lines.job`). Read other schedds with `condor_q -name sphnxuser01.sdcc.bnl.gov`.
Do not edit `PPG04Hists_v2.C`, `condor/hists/hists_v2*`, `PPG04Probe.C`, `condor/probe/*` while jobs run.
Rho-method systematics (R = 0.4, Au+Au 0-10 / 40-50 / 60-70 %): total 3.9 / 4.5 / 3.9 %; O+O 3.3 / 3.0 / 2.9 %.
sigma (rho default) 0-10 %: Au+Au 2.35, 3.73, 5.17, 6.63, 8.08 GeV (R = 0.2 to 0.6); O+O 0.68, 1.06, 1.46, 1.85, 2.23.
Window k (rho): Au+Au 0.550, 0.551, 0.539, 0.521; O+O 0.534 to 0.521.

## State
- Tree production complete (2026-12-22): table in the tg01 README (/sphenix/tg/tg01/jets/tmengel/ppg04/README.md).
  Au+Au data 3.36M selected events, O+O 4.84M; sim 1.90M (Au+Au) per sample; overlay 1.52M / 1.56M per sample.
- hists_v001 (517 jobs) and thresh_v001 (166 jobs) complete and merged officially:
  <species>/hists_v001/merged/ppg04hists_<species>_<block>.root, <species>/thresh_v001/merged/ppg04thresh_<species>_data.root.
- v2 pass design: 10 cones per event, z weight `calib/{sim,oo_sim}/zweight_v1.txt` for simulation, sum-E'_T axis
  x = sum_L scale_L x layer raw E_T (Au+Au sim 1.01,1.31,1.34; O+O sim 1.20,1.30,1.32; 1,1,1 otherwise), `h2x_rc*`,
  `p_towx*`, `p_winsigx*`, `h_config` (divide by "jobs" after hadd).
- Macros: analysis `PPG04Hists.C`, `PPG04Hists_v2.C`, `PPG04Thresh.C`, `PPG04Probe.C` (new, tested on one file pair).
  Plotting: `plot_rc_width.C` (now with the v2 term), `plot_rc_dist.C`, `plot_window_scaling.C`, `plot_thresh.C`
  (divides the hadd-summed threshold axis), `plot_validation.C` (jet radius argument), `plot_flow.C`,
  `plot_rc_sumet.C` (n_data,c(x)/n_sim(x) weighting; mechanics tested, needs the merged v002 files).
- Plots (PDF): `plots/{rc,window,thresh,flow,validation}/` with tags `full_*` and `full2pct_*`, R = 0.2 to 0.6
  for widths (10 % and 2 % bins), distributions, thresholds, jet validation. Curated copies in `plots/final/` (28).
- Systematics macros: `PPG04Syst.C` (variations from merged and per-run files), `PPG04LayerCov.C` (layer covariance
  from trees). Note tables `note/tab/*.tex` were generated from their ROW output.
- Local commits not pushed: the per-class map commit (origin Working at `9b74037`).

## Next steps
1. Tanner reads the note and PRC drafts; replace the placeholder systematics inputs (open questions 8, 9); evaluate the
   missing terms (zero suppression / noise, pileup and bunch class, calibration version, window-fit range).
2. v2 pass: check 517 OK lines; resubmit missing lines only (ask first); official hadd; run `plot_rc_sumet.C`
   (data against weighted HIJING, both species, all R) and re-check its legend.
3. Embedded probe: condor pass of `PPG04Probe.C` over the matched overlay / data files (needs approval), plot macro.
4. Simulation Jet-sample cross-section weights: ppg14 values Jet10 3.997e-6 b, Jet20 6.218e-8 b, Jet30 2.505e-9 b
   (thresholds on the leading R = 0.3 truth jet; our trees have truth R = 0.2 and 0.4 only). Stitching check not done.

## Open questions (need Tanner)
1. O+O trigger bits 10, 12, 13, 14: are these the MBD coincidence bits of the Run 2025 menu?
2. Layer scales for the sum-E'_T axis: 99 % quantile ratio (used) or the ppg14 derivation? (Au+Au agree.)
3. Which prediction is quoted: fixed-N sqrt( sum_L N_L sigma_L^2 ), the same plus the v2 term, or the Poisson form?
4. Masked towers: keep all cones and sum over good towers (default now) or require clean cones / area correction?
5. Overlay: cones are dominated by the embedded jets and rho moves with the jet (numbers below). Use the overlay only
   for the embedded probe (proposed), or also for cones with a truth-jet veto?
6. O+O Jet12 cross section (not in the ppg14 table).
7. Data centrality: Au+Au 0-5 % bin 20 % below flat and 90-95 % low; HIJING 0-5 % high. Centrality calibration of
   these runs or the selection?

8. Per-layer tower energy-scale uncertainties (EMCal, IHCal, OHCal, and their correlation) for this calibration tag.
   Placeholder used: 3 % EMCal, 10 % HCals fully correlated.
9. Centrality uncertainty: placeholder is a shift of the class edges by one percentile.

## Systematics (R = 0.4, iterative, hists_v001; `PPG04Syst.C`, `PPG04LayerCov.C`)
- Relative changes of sigma, Au+Au 0-10 / 40-50 / 60-70 %: |z| < 10 cm +0.65 / +1.02 / +0.64 %; clean cones +0.02 /
  -0.20 / -0.32 %; class edges +-1 percentile 0.7 / 2.7 / 2.4 %; largest single-run deviation 0.43 / 0.24 / 0.37 %
  (single-run statistical 0.2 %, none assigned). O+O: z < 0.15 %, clean within 0.6 %, edges 0.2-0.8 %, runs <= 0.47 %.
- Energy scale: d sigma / sigma = sum_L c_L eps_L, c_L = Cov(S_L, S) / Var(S). Au+Au 0-10 %: c = 0.69 / 0.05 / 0.26
  (EM / IH / OH), 60-70 %: 0.80 / 0.03 / 0.17; O+O 0-10 %: 0.80 / 0.03 / 0.18. Independent of R and method.
  With the placeholders: 3.7 / 3.4 / 3.1 % (Au+Au), 3.2 / 2.9 / 2.9 % (O+O). Totals 3.8 / 4.5 / 4.0 % and 3.2 / 3.0 / 2.9 %.
- Class width: 10 % class sigma exceeds the rms average of its 1 % sub-classes by < 0.01 %.
- Methods at the same flow setting: rho is 4-6 % above iterative (both species); flow modulation lowers sigma by 3-4 %
  (0-10 %) and 7 % (20-30 %); iterative with flow is larger than without at 70-80 % (1.34 against 1.11 GeV).
- JES / JER: do not enter cones or windows. sigma is the b term of the JER (b / p_T = 17 % for 30 GeV, R = 0.4, 0-10 %
  Au+Au); jet-level residuals of the embedded probe would carry the PPG14 JES (2.6 %).
- Not evaluated: zero suppression and noise, pileup / bunch class, calibration version, simulation noise, window-fit range.

## Key results (full statistics, hists_v001, |z| < 60 cm)
- sigma( delta E_T ) [GeV], iterative, 0-10 / 20-30 / 40-50 / 60-70 %:
  Au+Au R = 0.2: 2.31, 1.64, 1.06, 0.67; 0.3: 3.67, 2.62, 1.66, 1.02; 0.4: 5.12, 3.70, 2.30, 1.38; 0.5: 6.59, 4.83,
  2.95, 1.73; 0.6: 8.08, 5.99, 3.60, 2.07. O+O R = 0.2: 0.66, 0.57, 0.50, 0.46; 0.4: 1.38, 1.19, 1.04, 0.95;
  0.6: 2.08, 1.79, 1.56, 1.42. Cone mean in 0-10 % Au+Au: 0.08 (R = 0.2) to 0.81 GeV (R = 0.6).
- Predictions, Au+Au R = 0.4, 0-10 to 60-70 %: fixed-N 3.87, 3.26, 2.71, 2.23, 1.81, 1.45, 1.18; with the v2 term
  4.12, 3.66, 3.07, 2.47, 1.93, 1.50, 1.19; observed 5.12, 4.45, 3.70, 2.96, 2.29, 1.77, 1.37. Observed / (fixed-N + v2)
  = 1.24 to 1.18, the same as O+O without flow: the remaining excess is tower-tower correlation, not flow.
  var_flow = 2 f(R)^2 ( sum_L N_L <E_T cos 2(phi - Psi)>_L / Res )^2, f = 2 J1(2R) / (2R).
- Shuffled / fixed-N = 0.982 to 0.986 = finite-population factor sqrt( 1 - n/N ).
- Flow (`plot_flow.C`): full sEPD resolution 0.40 (5-10 %), 0.535 (20-25 %), 0.15 (65-70 %); corrected EMCal v2 2.0 %
  (0-5 %) to 6.5 % (40-50 %); after the flow subtraction 0.10-0.17 % EMCal, 0.3-0.8 % IHCal, |v2| < 0.4 % OHCal.
  Third-order plane not usable (resolution about 0.1). O+O has no event-plane branches.
- Gamma fits: sqrt(p)/b reproduces sigma to 1-6 %, but chi2/ndf is bad everywhere at full statistics (Au+Au R = 0.4:
  369/120 at 0-10 %, 1787/37 at 60-70 %): a single Gamma does not describe the distributions.
- Window scaling k: Au+Au iterative 0.555, 0.564, 0.543, 0.518 (0-10, 20-30, 40-50, 60-70 %), raw about 0.015-0.02
  higher; O+O 0.524 to 0.513. sigma_1: Au+Au 0.53 to 0.16 GeV, O+O 0.16 to 0.11.
- Threshold study (raw towers above threshold, R = 0.4, Au+Au 0-10 %): Var(N)/<N> of the cone is 0.15 without
  threshold, about 1 for 0.05 to 0.3 GeV, 1.5 at 0.75 GeV. sigma_cone stays about 7.0 GeV and about 15 % above shuffled
  cones at every threshold; shuffled cones are 2-5 % above the Poisson form where Var(N)/<N> is about 1. A threshold
  does not make real cones follow the Poisson prediction.
- Overlay rho shift (overlay - data, full statistics): embedded sum E_T EM / IH / OH = 15.3 / 1.2 / 5.2 GeV (Jet10),
  25.5 / 2.0 / 11.3 (Jet20), 35.4 / 2.8 / 18.5 (Jet30), centrality independent, both species.
  d rho_EM = +0.0052 to +0.0080 GeV per tower (Au+Au Jet10 0.0080, O+O Jet10 0.0067), nearly the same for all
  samples: rho absorbs 9-10 GeV of EM energy (60 % of Jet10, 24 % of Jet30); iterative 11-14 GeV.
  Per R = 0.4 cone: -0.42 GeV in O+O (30 % of sigma), -0.6 GeV in central Au+Au (12 % of sigma); scales with R^2.
  Noise double counting excluded on 5000 event-matched Au+Au events: 91 % of EM towers unchanged within 1 MeV,
  < 0.04 % lower by more than 5 MeV. Overlay cone sigma at R = 0.4, 0-10 %: Au+Au 5.39 / 6.27 / 7.70 (data 5.12),
  O+O 2.13 / 3.80 / 5.88 (data 1.38): overlay random cones are not usable for the UE width without a truth-jet veto.
- Embedded probe (test only: 8000 matched Au+Au Jet20 events, truth jets above 10 GeV, iterative): mean / RMS at R = 0.4
  -0.88 / 5.72 GeV (0-10 %; random cones of the same data events +0.18 / 5.11), -1.14 / 3.07 (30-50 %; 0.01 / 2.51),
  -1.05 / 1.77 (50-80 %; -0.03 / 1.43). Probe RMS is 10-25 % above the random-cone RMS and the mean is about -1 GeV
  (jet energy absorbed by the background estimate). Detector-level probe / truth p_T = 0.77. Not yet understood:
  how much of the extra width is zero-suppression change under the jet against real background.
- Validation: Au+Au HIJING <sum E_T EMCal> 10-25 % below data at fixed centrality; overlay slightly above data.
  z vertex: data Au+Au mean +2.0 cm, RMS 11.2; O+O +0.6, 8.3; simulation RMS 13.7 / 12.2 (v2 pass reweights).

## Facts worth keeping (production)
- Selection verified in code, counters and trees: MBD min-bias, scaled GL1 bit 10/12/13/14, |z| < 60 cm, bunch class
  0/1/2, TDC-flag veto (removes 2.1 % Au+Au, 3.3 % O+O). Simulation: valid vertex only, no trigger / TDC / bunch emulation;
  6 % (3 %) of Au+Au (O+O) simulation events have no centrality and are skipped.
- Run 31 Jet samples of the same segment share the HIJING event; "hijing" trees = HIJING-only towers of the Jet10 DSTs.
- Overlay evtseq = evtseq of the data event; matching needs the data segment in the tree production (Au+Au
  54911_00000 matches; O+O overlay 82546_00010 has no data tree).
- O+O sim rho payloads from no-pileup HIJING (s-map closure NOT_MET); O+O knees 167.62 / 167.34 / 167.37.
- Masked towers: >= 1 masked tower in 62 % of R = 0.4 cones in Au+Au data (10 % at R = 0.2, 77 % at R = 0.6).
- tg01: copy inputs to local scratch before ROOT reads them; hadd sums value-holding histograms (h_thresholds, h_config).
