# ppg04-ceo: log

<!-- Append-only. /checkpoint adds one entry per finished task at the end of
     this file. Not loaded automatically. Entry format:

## YYYY-MM-DD: short title
- What was done and where the result lives (path, plot, commit).
- Decisions made and the reason for each.
- What was left open.
-->

## 2026-12-22: tree productions complete (data, simulation, overlay; Au+Au and O+O)
- Wrote own tree code (PPG04Treev1, overlay prep / embed / tree chain, O+O payload derivation) and ran the
  approved condor plan 2026-12-18 to 2026-12-22. Outputs and counts: /sphenix/tg/tg01/jets/tmengel/ppg04/README.md.
  Au+Au: data 76 files (3.36M selected), sim 4 x 380 (1.90M each), overlay trees 3 x 76 (1.52M each).
  O+O: data 90 files (4.84M selected), sim 100 + 3 x 50, overlay trees 3 x 39 (1.56M each). All jobs OK, 0 errors.
- Clusters: data 669124, 669159; sim 669125-7, 669215 (Jet20), 669130-3; prep 669128, 669136; embed 669138, 669147,
  retries 669189, 669190; overlay trees 669213, 669214, 669216; O+O payloads 669129, 669135, 669145.
- Decisions (Tanner): rho (cand6 + v4) and iterative, R = 0.2 to 0.6; waveform overlay with ZS 60/30/15; Jet10/20/30
  1.5M each; O+O payloads re-derived; 60 cm trees; noise mismatch as systematic; 2026-12-22: Au+Au Jet20 sim trees
  added, no scaled-HIJING pass, O+O no-pileup sim payloads accepted, branch pushed.
- Problems: O+O pedestal DSTs carry a RunHeader (embed v2 strips it); GPFS outage 2026-12-19 killed running embed
  jobs and held 7551 (retried only lines without output, same seeds); a few Au+Au Jet30 embed jobs took 15 h.
- Left open: analysis macros, fuller validation plots, whether to keep the prep / embed DSTs.

## 2026-12-22: analysis histogram macro, condor pass prepared, first plots
- `macros/analysis/PPG04Hists.C` (cones, shuffled cones, tower moments, windows, jets, QA), plot macros
  `macros/plotting/plot_{rc_width,rc_dist,window_scaling,validation}.C`, condor wrapper `condor/hists/` and 16 job
  lists (517 jobs). Tested on 6000-event dev samples of Au+Au and O+O data and 1500 events of each other block type;
  one wrapper job tested locally. Histogram pass not submitted (needs approval).
- Decision (Tanner): overlay prep and embed DSTs are kept for now.
- Choice made, to be confirmed: cones containing masked towers are kept (sum over good towers), clean cones as
  cross-check; 62 % of R = 0.4 cones in Au+Au data touch a masked tower.
- Finding: shuffled cones match sqrt( sum_L N_L sigma_L^2 ); the preliminary Poisson form overshoots in central Au+Au.
- Open: which prediction to quote, flow terms, overlay rho shift from the embedded jet, simulation / data scale differences.

## 2026-12-23: full-statistics v001 results, overlay rho shift, flow term, embedded-probe macro
- Official merges of hists_v001 (16 blocks) and thresh_v001 (data) in <species>/{hists,thresh}_v001/merged on tg01;
  README there has a histogram-pass table. v2 pass (517 jobs) submitted, still queued (pool saturated); memory request
  lowered to 1500 MB with condor_qedit.
- All plot macros rerun on full statistics for R = 0.2 to 0.6 (`plots/{rc,window,thresh,flow,validation}/`, curated
  copies in `plots/final/`). New: `plot_flow.C`, `plot_rc_sumet.C`, v2 term in `plot_rc_width.C`, jet radius argument in
  `plot_validation.C`, `plot_thresh.C` divides the hadd-summed threshold axis by the number of jobs.
- Overlay rho shift quantified: d rho_EM +0.005 to +0.008 GeV per tower, 9-10 GeV of embedded EM energy absorbed, about
  -0.4 (O+O) to -0.6 GeV (central Au+Au) per R = 0.4 cone; noise double counting excluded with event-matched towers.
- Flow term added to the fixed-N prediction: observed / prediction about 1.2 in Au+Au, as in O+O: excess is not flow.
- `macros/analysis/PPG04Probe.C`: delta E_T at truth-jet axes of event-matched overlay / data pairs; tested on 8000 events.
- Left open: v2 OK lines and merge, probe condor pass, cross-section stitching, the seven questions in STATUS.md.

## 2026-12-23: systematic uncertainties, analysis-note and PRC drafts
- `macros/analysis/PPG04Syst.C` (z range, clean cones, centrality edges, per-run widths from merged hists_v001 and
  per-run merges) and `PPG04LayerCov.C` (layer covariance and scale coefficients c_L from staged trees). Numbers in
  STATUS.md under "Systematics".
- Energy-scale and centrality rows use placeholder inputs (3 % EMCal, 10 % HCals correlated; edges +-1 percentile):
  no approved per-layer scale uncertainty was found. JES / JER do not enter cones or windows; relation written in the note.
- Drafts written as new files in the Overleaf checkouts, not committed: `note/main_final.tex` (20 pages, tables in
  `note/tab/`, figures `note/fig/final/`, `note/bib/final.bib`) and `paper/main_final.tex` (10 pages, sphenix class
  because REVTeX is not installed on SDCC). Both compile with the jstgtf03 `localtex/` directory on TEXINPUTS / BSTINPUTS.
- Checked: 10 % class width adds < 0.01 % to sigma; rho is 4-6 % above iterative at the same flow setting (the earlier
  "within 3.5 %" compared different flow settings). O+O R = 0.2 widths corrected to the merged values (0.66 at 0-10 %).
- Left open: v2 pass (7 of 517 done, pool saturated), sum-E'_T weighted HIJING comparison, probe condor pass,
  cross-section stitching, unevaluated systematics (zero suppression, pileup, calibration version), questions 1-10.

## 2026-12-23: rho method as default, drafts moved to the final Overleaf projects
- Cloned the final note and paper Overleaf projects into `overleaf_final/{note,paper}` (ignored by this repo). Old text kept
  as `main_prelim.tex`; new drafts are `main.tex` (note 20 pages, paper 10 pages). Pushed there: note `96ed32a`, paper `7f2744d`.
- Default method switched to the rho method (flow modulation in Au+Au, none in O+O) on Tanner's decision: the method
  comparison is a result, since it benchmarks the area-based and iterative approaches in one detector and species.
  `PPG04Syst.C` rerun with set `rho`; new rho figures in `plots/final/`.
- Kept on iterative without flow: predicted-width decomposition, `rc_width_*` figures, layer covariance, overlay and
  probe numbers. Left open: the same decomposition for the rho tower sets; probe pass not submitted; v2 pass not re-checked.
- Old note / conference note have no centrality systematic and no systematics table (statistical only; fit-range
  systematic on k; calibration effect quoted as 1.2-1.3 % from the dE_T/deta note).

## 2026-12-28: truth -> reco sum E_T map for the O+O Jet samples
- PPG-22 form in own code: truth sum E_T of the HIJING event (G4Hits GenEvent) mapped to reco sum E'_T with mu(t),
  sigma(t) from min-bias HIJING (`calib/oo_sim/sumet_map_v1.root`), applied event by event to Jet12/20/30.
  Passes: sumet_v001 (cluster 672520, truth files good, summaries faulty), sumet_v002 (672521, 100 / 100 OK, all
  events matched), winput_v002 (672522-24, 15 / 15), hists_v004 (672525-27, 15 / 15, merged in `oo/hists_v004/merged/`).
- Bug found and fixed: evtseq of run 35 wraps at 100000, so segment = (evtseq - 1) / 1000 matched 20 % of the events;
  `PPG04SumEtFriend_v2.C` joins by evtseq within the tree file. v001 summaries kept, marked faulty.
- Weights `weights_<sample>_v2.root`: N_eff / N 0.57-0.65 (z weight only before). Jet target: 2 data events, falls back.
- Decision (Tanner): condor campaigns under 250 jobs are submitted without asking.
- Open: Gaussian smear gives negative x_map for 10-17 % of peripheral events; mapped RMS 5-20 % too wide; no figures
  of the v4 Jet samples yet. Commit a83a478 (code), not pushed.

## 2026-12-28: truth -> reco sum E_T map per centrality class
- Tanner: "do the map per centrality class". `PPG04TruthRecoMap_v2.C`: per 10 % class of the min-bias HIJING event,
  mu_c(t) = pol1 and the residual drawn from the measured residual histogram (keeps the skewness); Jet events take the
  class of their min-bias partner event (89 %), otherwise the 90-100 % class. Map `calib/oo_sim/sumet_map_v2.root`.
- Passes: winput_v003 (clusters 672559-61, 15 / 15 OK), hists_v005 (672562-64, 15 / 15 OK), merged in
  `oo/hists_v005/merged/`; weights `weights_<sample>_v3.root`, `_jet_v3.root`. Wrappers `winput_v3`, `hists_v5`.
- Closure: mean within 0.2 GeV, RMS within 1 % from 20-30 % on (6 % wide at 0-10 %), below-zero fraction reproduced.
  N_eff / N 0.59-0.68 (global map 0.57-0.65): the gain in the weight is small, the gain is in the shape.
- Correction of an earlier statement: the first-bin excess of peripheral simulated events is in the reco simulation
  (13-26 % of min-bias HIJING events have sum E'_T < 0), not an artifact of the Gaussian smear.
- Open: use the partner event's reco sum E'_T directly (Tanner to decide); plots of the Jet samples.

## 2026-12-28: updated final result in both drafts
- Tanner: "continue working until there is an updated final result". Official hadd of the v002 data and overlay blocks
  (`{auau,oo}/hists_v002/merged/`) and of the probe pass (`{auau,oo}/probe_v001/merged/`); all figures remade with tag
  `final_*` from v002 data / overlay, v003 simulation, v005 O+O Jet samples; 44 curated copies in `plots/final/`.
- Note (27 pages) and paper (12 pages) in `overleaf_final/`: sigma and method tables from v002, new sections on the
  event weights (with the O+O truth -> reco map), comparison with weighted HIJING, k against centrality with the
  analytic expectation, embedded probe (table and figures); status and summary rewritten. Compiled, pages checked,
  committed and pushed to the two Overleaf projects.
- Results: v002 widths agree with v001 to the third digit; HIJING / data 0.96-1.05 in Au+Au, 1.12-1.34 in O+O (not
  understood); probe bias -0.8 GeV (Au+Au) / -0.4 GeV (O+O) and 6-11 % excess width with rho, larger with iterative.
- Left open: cause of the O+O HIJING excess; probe zero-suppression separation; systematic variations still from
  hists_v001; placeholders for energy scale and centrality; push of the analysis repo (asked).

## 2026-12-28: physics concerns, part 1 (figures for the paper, Gamma fits, variance decomposition, truth kappa)
- Tanner: "resolve all physics concerns", "always use a plot instead of a table for the paper", "the gamma fits look
  off". Paper: all four tables replaced by figures (`plot_rc_summary.C`, `plot_rc_syst.C`), 2 % width figure dropped,
  14 pages, Overleaf `5899004`. Note: 30 pages, Overleaf `9a4c03e`.
- Gamma fits (`plot_rc_dist_v2.C`, tag final2): a single Gamma fails everywhere; Gamma folded with a Gaussian is
  acceptable in central Au+Au only (122/111) and is kept as an empirical description, parameters not interpreted.
- `plot_rc_var_mu.C`: sigma^2 = s^2 + kappa <E_T^cone>. kappa equal in Au+Au, O+O and HIJING; s = tower-noise sum. The
  O+O HIJING excess (12-34 % in sigma) is entirely in s: noise or pileup of the simulation, not particle production.
- `PPG04TruthKappa.C` on HepMC of G4Hits (30 O+O files, 10 Au+Au files, run interactively, I/O bound on lustre):
  <e^2>/<e> = 0.75 GeV, cone slope 0.76-0.81 GeV in O+O. Corrects an earlier statement of mine to Tanner: the rise of
  the measured kappa with R is mostly detector (shower sharing), not particle correlation. Outputs: tg01
  `truthkappa_v001/`.
- Paper: "lower bound" sentence on the embedded probe softened (zero-suppression change not separated).
- Left open: probe decomposition (PPG04Probe_v2), re-check of the analytic k, Au+Au truth kappa statistics, noise
  against pileup in the O+O simulation, new observables proposed to Tanner (no reply), push of the analysis repo.

## 2026-12-28: physics concerns, part 2 (probe decomposition, analytic k)
- `PPG04Probe_v2.C` + `condor/probe/probe_v2.{sh,job}`, `submit_v002.sh`: 237 jobs, all OK; outputs and merges on tg01
  `{auau,oo}/probe_v002/` (README extended). `plot_probe_v2.C` -> `plots/probe/probe_decomp_final_*`.
- Result: delta_probe = delta_data - dUE; delta_data has the random-cone width within 1 % (a closure, the embedded
  axis is uncorrelated with the data event); the probe excess width (6-12 % rho, 13-40 % iterative) and the negative
  mean are var(dUE) - 2 cov, i.e. the response of the background estimate to the jet. Zero suppression is inside the
  embedded signal and cancels. Replaces the "random cones underestimate the background term" wording and the
  zero-suppression todos in paper (new Fig. 10, Overleaf `1e9a069`) and note (31 pages, `f738a40`).
- Toy (independent exponential towers) reproduces `PlotWindowKv2::IndependentVariance`: 0.999 (1x1) to 0.991 (12x12).
- Left open: mechanism of the anticorrelation; v2 term and weights of the k prediction; Au+Au truth kappa statistics;
  noise against pileup in the O+O simulation; new observables (no reply); push of the analysis repo.

## 2026-12-29: cone cumulants and two-tower correlator
- Cumulants of delta E_T (skewness, kurtosis, kappa3/kappa2, kappa4/kappa3) from hists_v002 / v003:
  `plot_rc_cumulants.C`, `plots/rc/rc_{skew,kurt,k3k2,k4k3}_final_*`. kappa4/kappa3 is flat in O+O and rises with
  centrality and R in Au+Au; HIJING reproduces it.
- Correlator pass corr_v001 (`PPG04Corr.C`, `condor/corr/`, 214 jobs all OK, merged on tg01, README updated);
  `plot_corr.C` -> `plots/corr/`. Pair sum reproduces cone widths within 2-3 % and window widths within 3 %.
- Window closure: an 8 % gap at 12x12 came from comparing the mean per-event sigma with a prediction of the mean
  variance (Jensen, up to 3.3 %) and from an approximate event-mean term; fixed with the exact sliding-window mean
  variance. Remaining 1-3 % at the largest windows (masked-window selection, pooled orientations) not corrected.
- Drafts: sections on cumulants and correlator in note (`61b86d0`) and paper (`feca87f`, figures only); note figures
  now `[!htbp]` (they had all drifted to the end). Stray draft copies in the old Overleaf checkouts removed; one
  working copy each. Rule: compile, view and push at every major draft update.
- Open: cumulants without flow modulation, flow in run 31 HIJING, low HCal variance in Au+Au HIJING.

## 2026-12-29: cumulants without flow modulation
- `plot_rc_cum_flow.C` -> `plots/rc/rc_k4k3_flow_final_auau_r0{2,4,6}.pdf` (copies in `plots/final/`, note figure). kappa4/kappa3 without flow
  modulation rises with R as with it and is 12-17 % lower in 0-10 % (negative kappa4 of an unsubtracted cos 2 dphi term): flow is not the driver.
- Tanner: run 31 HIJING has a flow afterburner with event-by-event fluctuations; todo removed from the note.
- Drafts compiled and pushed to Overleaf (note 37 pages, paper 18 pages).
- Open: 3 % window closure at 12x12 (needs corr_v2 with eta-position dependence).

## 2026-12-29: open-item sweep (systematics, decomposition, probe mechanism, veto cones, particle level)
- Tanner asked for all open work that needs no input, cones with a truth-jet veto, the partner-event sum E'_T and a
  try at the jet-wake pass. Done with five parallel work packages; results in both drafts (note `036bdea`, paper
  `51afa86`).
- Systematics on the 10-cone pass: `syst_v002` on tg01, figures `plots/rc/rc_syst_final4_*`,
  `plots/window/window_k_syst_final3_*`. Energy scale now 2.5 % EMCal / 2 % HCal (PPG-14 preliminary note; no per-layer
  values exist), centrality from the published minimum-bias efficiency variation (arXiv:2504.02242) instead of one
  percentile. Decision of mine, to be confirmed: the Au+Au relative variation is used for O+O.
- Rho-set decomposition, v2-term re-check, weight dependence of the predicted k (`plot_rc_decomp_rho.C`).
- Probe anticorrelation explained by the exclusion of the jet area from the estimate (`PPG04ProbeMech.C`).
- Veto cones and dphi profile (`jetcone_v001`): veto cones reproduce data within 1 % in central Au+Au; the dphi
  profile is not a wake measurement with this sample.
- Partner-event sum E'_T (`hists_v006`): agrees with the map within 0.3 %; map stays default.
- Particle-level kappa with pi0 decays (`truthkappa_v002`, partial merge), mean response, stitching of the Jet samples.
- Tower diagnostics: O+O trigger bits and z sculpting, HCal deficit of HIJING, Au+Au z dependence of the width.
- Open: noise against pileup in O+O HIJING (jobs running), final truthkappa merge, O+O probe with partner segments,
  ZS / noise and calibration-version systematics; see STATUS.md.

## 2026-12-29: O+O HIJING without pileup at cone level, final particle-level merge
- Tower level (fork A item 2, `PPG04DiagTree.C` on `oo/sim_nopileup_v001`, `oo/sim_400khz_v001`): EMCal noise width
  0.118 GeV data, 0.114 no pileup, 0.190 at 220 and 400 kHz; pileup changes the tower variance by < 4 %. The O+O HIJING
  constant-term excess is EMCal noise of the pileup productions.
- Cone level: winput (cluster 672715) -> `calib/oo_sim/weights_nopileup_v1.root`, `_jet_v1.root` -> hists_v3 (672716,
  10 / 10 OK) -> `oo/hists_v003/sim_nopileup`. s 0.366 / 0.748 / 1.116 GeV, kappa 0.483 / 0.571 / 0.625 GeV (R = 0.2 / 0.4 /
  0.6); sigma / data 0.87-0.91; mean raw cone energy 18-20 % below data in the same class. `plot_rc_var_mu.C` tag `nopileup`.
  Decision: layer scales 1.20, 1.30, 1.32 reused from the 220 kHz sample (not re-derived).
- Full truthkappa_v2 merge (180 / 180 Au+Au, 40 / 40 O+O): slopes unchanged at the quoted precision (O+O R = 0.6 0.778).
- Drafts updated, compiled and pushed (note 47 pages, paper 23 pages). tg01 README extended.
- Open: origin of the wide noise in the pileup productions; O+O Jet samples; 9 % of the data constant term above its
  tower sum; comparison at the same class or the same cone energy. 672705 (partner segments) still running.

## 2026-12-29: centrality-class fix and the open items of Tanner's list
- Bug in my histogram code: `cent_bin` of `CentralityReco` is 1-100 and was used as 0-based, so every class was one
  percentile too peripheral (both systems, data and simulation). Effect: Au+Au sigma -0.8 % (0-10 %), about -2 %
  elsewhere; O+O -0.4 to -0.7 %; ratios, k, s / kappa, probe, layer coefficients move in the third digit or not at all.
- Fix: merged files shifted by one bin (`PPG04CentShift.C`) -> tg01 `centfix_v001/`; probe rerun (`PPG04Probe_v4.C`,
  `probe_v004`); correlator rerun (`PPG04Corr_v2.C`, 214 jobs OK, `corr_v002`); systematics, layer covariance, all
  figures in `plots/final/` regenerated. Paper updated, compiled (21 pages) and pushed (`aa07027`); note updated by a
  second pass (commit in the note Overleaf project).
- Decisions: window width = sqrt( < sigma_evt^2 > ) with an equal-weight log-log fit; k uncertainty = fit range and fit
  weights; layer scales 1.6 / 1.7, 1.8, 3.2 % and O+O efficiency 89.5 +- 1.1 % from the notes in `context/`; O+O HIJING
  reference in the paper is the no-pileup sample; jet wake dropped from the paper; Poisson form dropped; official
  centrality kept, vertex dependence as a systematic.
- Side studies (forks O, L, Z, P, D): O+O simulation noise = `set_pedestal_scale` of ana.564; O+O Jet samples do not
  have it; HIJING cone-energy deficit = layer scales; trigger bits and cross sections confirmed; vertex dependence from
  the centrality calibration; masks need no correction; probe slopes; kappa from spatial spread. Numbers in STATUS.md.
- Left open: residual-flow and pileup-proxy systematic terms (unverified, not added); O+O kappa 13-17 % above the
  spatial-spread prediction; masked-cone fraction 62 % against 42 %; remaining class-binned macros with the off-by-one;
  672705 still running.

## 2026-12-29: gamma description by cumulants, rho-parameter variation, centrality vertex-dependence slides
- Gamma (x) Gauss with parameters fixed by kappa2, kappa3, kappa4 (`macros/analysis/PPG04GammaCum.C`,
  `macros/plotting/plot_rc_gamma_cum.C`, figures `plots/final/rc_gammacum_*`): describes Au+Au 0-30 %, not peripheral
  Au+Au or O+O; theta and k change with R and with tower shuffling, so they are not source quantities. Text and figure
  in both drafts (paper Overleaf `b380ba1`, note `c92bf28`).
- Rho-parameter variation (`Fun4All_PPG04Tree_DataRhoVar.C`, `condor/rhovar/`, `PPG04RhoVar.C`; tg01 `rhovar_v001`,
  clusters 672773-672782, 250 / 250 OK): omitted kT jets 1 / 3 change sigma by 0.3 % or less; exclusion pT 5 / 10 GeV
  by +2.0 / -0.9 % in Au+Au 0-10 % at R = 0.4 (+4.0 / -1.7 % at R = 0.6), < 0.1 % in O+O. Payloads not re-derived per
  variation. No minimum tower energy in the chain. Term not yet in the total (Tanner decides).
- Vertex dependence of the centrality classes (`PPG04ZDep_v2.C`, `plot_zdep_v2.C`, `condor/zdep/zdep_v2.*`, tg01
  `{auau,oo}/zdep_v002`, 214 jobs OK): slides `slides/2026-12-29_ppg04_centrality_zdep.pptx` and a beamer PDF of the
  same content. Decisions (Tanner): layer scales and ZS thresholds stay.
- Open: exclusion-pT and O+O pileup terms; push of the analysis repo.

## 2026-12-29: rho exclusion-threshold and O+O pileup terms in the systematics
- Tanner: add the exclusion-pT term (half the 5-to-10 GeV difference of rhovar_v001, Au+Au only) and the O+O pileup
  term as one-sided 0.6 %. New macro `macros/plotting/plot_rc_syst_v4.C`, figures `plots/final/rc_syst_final7_*`
  (R = 0.2, 0.4, 0.6), row inputs unchanged (syst_v002). Totals at R = 0.4: Au+Au 2.28, 2.33, 2.62, 3.30, 4.17, 5.02,
  5.34, 4.73 %; O+O +1.52-1.63 / -1.64-1.74 %. Both drafts updated, compiled and pushed (paper `6604697`, note `bd25c49`).
- Pushed analysis repo up to `c7bbc0c` (approved).
- Open: payload re-derivation for the variations, R = 0.3 / 0.5, rerun of the pileup proxy on corrected classes,
  residual-flow term, the two terms in the window-k uncertainty.

## 2026-12-29: paper figures remade, note leftovers, class-binned macro versions
- All 19 paper figures remade with `macros/plotting/paper_plot.h` and `plot_paper_*.C` (one canvas per figure, larger
  pixel fonts, tight ranges, at most three label lines, simulation and calculations as lines with bands, data with
  stat bars and syst boxes). Removed text moved to the captions. `dist` has no fit curves any more (the paper claims
  no functional form); `gammacum` is two panels. Paper Overleaf `baefc4c` (23 pages, 0 errors).
- Checked a suspected data = HIJING overlap in skewness and kappa4/kappa3: no bug, the two agree at 0-20 % (kappa4/
  kappa3) and 0-60 % (skewness) and come from different files.
- Note leftovers cleaned by a fork (note Overleaf `74c0de6`, 49 pages): corrected numbers, merged systematics sections.
- New versions of class-binned macros (JetCone_v2, TruthRecoMap_v3, DiagTree_v2, Hists_v8). WeightInput_v2 not fixed.
- Side numbers rerun on corrected classes: cone-energy deficit and kappa prediction (see STATUS). Pileup proxy: one-
  segment test consistent with zero within 0.3-0.5 %, full pass 672788 idle; the 0.6 % term stays unverified.
- Masked-fraction question resolved: 42 % is R = 0.4, the 62 % quoted on 2026-12-28 was the R = 0.5 value.
- Open: probe re-match (672786-672790), rhovar_v002, pileup proxy; unfolding follow-up question to Tanner.

## 2026-12-30: condor passes collected, exclusion term re-derived, third harmonic
- Exclusion-threshold variation rerun with UE payloads derived again per threshold (runs 54911-54913) and all five radii
  (`rhovar_v002`, `PPG04RhoVar_v2.C`): half difference 5 to 10 GeV in Au+Au 0-10 % is 0.46 / 0.95 / 1.55 / 2.20 / 3.04 %
  for R = 0.2-0.6. The earlier statement that the v001 term was an upper bound was wrong; removed from both drafts.
  Totals `calib/paper/rc_syst_totals_v3.txt`; paper box figures and syst figures remade (note tag `final9`).
- O+O probe with all partner segments (`probe_v005`) and O+O veto cones (`jetcone_v002`): numbers unchanged within
  0.01; the 7-14 % veto-cone excess in O+O overlay is not a matching artifact.
- Third harmonic from `corr_v002` (`PPG04LongHarm.C`): v3{2} 0.013-0.016, 1.5 % of the cone variance at R = 0.4.
- Discussion section added to the paper. Overleaf: paper `1f5e992`, note `8352141`.
- Side-quest server `side-ue-physics` started on the hub.
- Open: residual-flow term, physics framing, iterative-set systematics, WeightInput off-by-one, O+O kappa and veto excess.

## 2026-12-30: event-plane dependence of cones and jet response (Au+Au)
- New passes `epdep_v001` (data cones) and `probeep_v001` (embedding, Jet10/20/30): 304 / 304 jobs OK, merged on tg01.
  Macros `PPG04EPDep.C`, `PPG04ProbeEP.C`, `condor/epdep/`, plotting `ep_plot.h`, `plot_paper_ep_{cone,jet}.C`,
  `plot_ep_{cone_dphi,jet_dphi,res}.C`.
- Results (R = 0.4, resolution corrected): in - out mean 4.1-4.8 GeV without modulation, 0.44 GeV (0-10 %) with it
  (6-11 % remains); sigma_in / sigma_out 1.09-1.19 for the default set; jet response in - out 29-32 % (20-30 GeV)
  without modulation, 3-6 % with it. Raw-cone v2 agrees with the long-range correlator.
- Found: the flow modulation uses the sEPD Psi2 (mode 3), so the plane is not independent of the subtraction.
- In both drafts: paper `297bd5b` (28 pages, Sec. "Dependence on the event-plane angle", Figs. epcone, epjet), note
  `b7881ec` (56 pages, Secs. 6.7 and 8.5).
- Open: origin of the residual and of the factor two under probes; O+O plane (MBD-PMT plane offline or
  re-production); no simulation plane; no systematics on these numbers.

## 2026-12-30: event-plane closure against the generated plane (HIJING)
- Tanner asked for the event-plane study against the truth plane with the subtraction on the reco Psi2. Generated
  Psi2 from the Jet10 DST EventHeader (`PPG04TruthPsi.C`, tg01 `auau/truthpsi_v001`), profiles against both planes
  (`PPG04EPDepTruth.C`, tg01 `auau/epdeptruth_v001`, 152 / 152 jobs OK), figures `plot_ep_truth_{cone,jet}.C`.
- Result: against the generated plane 50-52 % of the in - out mean remains with the flow term (cones), about 60 %
  for the jet response; expected ( 1 - < cos 4 dPsi > ) / 2. The data procedure on the same events gives 6-9 %, as in
  data. Width ratio and no-flow values confirmed. Earlier statements corrected in both drafts ("removes 89 to 94 %"
  is a measured-plane quantity; variance of the remainder about 2 %, not 0.02 GeV^2; "no simulation plane" was wrong
  for Au+Au). Paper Overleaf `60ae6b7`, note `4cba638`.
- Open: residual-flow term (question 7 reopened); 7 % excess of the reco-corrected no-flow value over truth in
  central events and the 6-9 % measured-plane remainder are not explained.

## 2026-12-30: calorimeter plane, third harmonic and JES against the generated plane
- `PPG04EPDepTruth_v2.C` (152 jobs OK, tg01 `auau/epdeptruth_v002/`): flow term rebuilt at tower level along the
  calorimeter Psi2 (all towers / eta strip excluded), calorimeter Psi2 + Psi3 and the generated planes; jets as
  JES = < pT reco / pT truth > in and out of plane; tower cone at the truth-jet axis; matched fraction.
- Result: calorimeter plane closes the mean (5-8 % remains against 52 % for the sEPD), but its width reduction is
  autocorrelation and it lowers the JES; Psi3 is not subtracted by any set (1.5 GeV in 0-10 %); the "30 %" jet bias is
  the 2 GeV background modulation divided by a 10-20 GeV jet, in a bin with an event-plane-dependent matching.
- Figures `plot_ep_calo_{cone,jes}.C`; paper Fig. `fig:epcalo`, `fig:epjes`; note Sec. `sec:epcalo`.
- Open: whether to adopt a calorimeter or Psi3 term in the default subtraction (question 10); not run on data.

## 2026-12-30: paper figures merged and message reworked
- Paper `overleaf_final/paper/main.tex`: 24 figure environments (28 PDFs) merged into 11 figures by stacking the existing
  two-panel PDFs (labels syst, width, varmu, decomp, corr, win, shape, method, probe, epcone, epjet); veto figure
  dropped from the paper (stays in the note). Results reordered by physics statement; Gamma-fit text shortened and
  moved to the shape subsection; abstract, last introduction paragraph and Summary rewritten. 28 pages, 0 errors.
- Decision (mine): merge at the LaTeX level, no new plotting macros; a redraw with shared axes is left open.
- No number changed; no analysis file touched.

## 2026-12-30: paper figures redrawn, third-harmonic term on data, jet yield against fluctuations
- Paper (Overleaf `18319ed`, `cd4a159`): figures 4, 9, 10, 11 redrawn (`plot_paper_{decomp,probe,epcone,epjet}_v2.C`,
  nine `_p2` PDFs); same five decomposition curves for rho and iterative; event-plane cone figure as lines; all
  figures at 0.70 column width; display equations for the correlator, cumulant relations, resolution, probe, exponent,
  mean difference, remaining fraction, JES difference and optimal scale. 28 pages, 0 errors.
- `auau/epdep_v002/` (76 / 76 jobs OK, `PPG04EPDep_v2.C`, `condor/epdep/epdep_v3.{sh,job}`): flow-term variants on
  data with calorimeter planes and n = 3 terms. The n = 3 term widens the cones by 2.7-3.5 %; optimal scale 0.2,
  variance gain 0.4 % at most. Data EMCal per-tower UE is 1.040 x the stored rho UE (not investigated).
- `auau/fakejet_v001/` (76 + 38 jobs OK, `PPG04FakeJet.C`, `condor/epdep/fakejet_v1.{sh,job}`): jet spectra and cone
  distributions; jets / fluctuation-only yield 1.1-1.7 in central Au+Au over the reach of the min-bias sample.
- Side quests read: sEPD calibration (trees not affected), EMCal noise and zero suppression in O+O.
- Open: n = 3 term in the default (Tanner expects a benefit, the width result says no), centrality class width,
  truth-matched fake fraction, jet-level n = 3 test.

## 2026-12-30: 1 % centrality classes and the cone-energy message
- Tanner: bin as finely in centrality as possible; rethink the main message. The histogram passes are per percentile,
  so no reprocessing: `macros/plotting/plot_paper_fine.C` -> `plots/paper/paper_{sigma,var_mu,methods}_p3.pdf`
  (copies in `plots/final/`, paper `fig/final/`). Checks: stat 0.1-0.4 % per percentile, scatter 0.1-0.3 %, vertex
  ratio smooth.
- New result: sigma^2 = s^2 + kappa E + lambda E^2; O+O and Au+Au agree within 1.2 % at equal cone energy; HIJING has
  kappa within 3 % and lambda within 10 %, its differences to data are the noise term and the cone energy per class.
  Paper abstract, widths, cone-energy section, discussion and summary rewritten; equal-energy todo resolved.
- Left at 10 %: pair-sum decomposition / correlator (needs a corr rerun), HIJING weights, systematic rows (interpolated
  for the bands), window k, probe (4 classes), event-plane resolution.

## 2026-12-31: extended sample and 1 % centrality classes for the whole analysis
- Tanner: rerun the other aspects in 1 % classes where feasible, more runs if warranted. New trees (177 Au+Au segments of seven
  more runs, `calib/auau_ext/`; O+O segments of the same runs; O+O HIJING without pileup) and passes hists v8, corr v3, winput,
  probe v5, epdep: `condor/fine/chain_v1.{sh,job}`, `condor/fine/submit_v001.sh`; `auau/epdep_v004` 89 / 89 OK (cluster 672980).
- Weights per percentile `calib/sim/weights_hijing_c1_v1.root`, `calib/oo_sim/weights_nopileup_c1_v1.root`.
- Window exponent: k of the within-event variance is lower from run 54918 on. Not hot towers (tower and small-window widths agree
  within 0.3 %): one more masked EMCal tower removes 12x12 windows. The total variance is stable and equals the pair sum
  (`PPG04WindowKTotal.C`). Both are in the drafts; choice of the definition left to Tanner.
- Corrected claims: Gamma description 0-20 % (was 0-30 %), sigma_in / sigma_out in 70-80 % 1.10 (was 1.05), HIJING / data k.
- Paper Overleaf `136473b` and the event-plane update after it (30 pages), note Sec. 6.13 (65 pages), 0 errors.
- Left open: systematics, jet yields and event-plane jets still on the original sample.

## 2027-01-01: O+O full-area cones, total-variance window exponent, preliminary archive
- Tanner: O+O cones must avoid the EMCal correlated-noise region; k from the total variance; finish the paper; archive the
  preliminary analysis. Mask `calib/oo/hotmask_emcal_v1.txt` (51 towers), passes `PPG04Hists_v10_clean.C` and
  `PPG04Corr_v4_hotmask.C` on all 349 O+O segments (18.77 M events; a first pass had covered only 223 segments).
- O+O R = 0.4 width 0.2-0.6 % lower than with all cones; s / kappa 0.846 / 0.572; HIJING / data 0.903-0.890.
- k from the total variance (`plot_paper_window_total.C`): Au+Au 0.567 to 0.529, O+O 0.550 to 0.537; uncertainty 0.0004-0.006
  (fit range), ten times below the within-event value. Open: HIJING and pair sum below data in O+O; no statistical uncertainty.
- Systematic rows on the extended sample: `PPG04Syst_v3.C`, `calib/paper/rc_syst_totals_v4.txt` (O+O equal to v3 within 0.01).
- Paper Overleaf `0a020e7` (29 pages, figures `_p5` / `_p6`), note `223eca2` (68 pages, Sec. 6.14), 0 errors each.
- Preliminary archive `../preliminary_archive/`, commit `f8f4182`.
- Left open: probe pass, Jet samples and systematic rows on the clean-cone selection; agent passes (jescal, ep3, wtr) not
  verified; cleanup scripts wait for Tanner; analysis repo not pushed after `6be8dca`.
