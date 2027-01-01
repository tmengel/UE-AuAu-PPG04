# What changed between the preliminary PPG-04 production and the final one

Written 2027-01-01. No trees were remade. Sources: the legacy macros and git history of this repository, the
CDB (payload URLs for run 54912 under both global tags, payload files compared tower by tower), the release areas
on cvmfs, the production areas on lustre, the private collaboration knowledge base (KB), and one direct tree
comparison for run 54912. Private: contains unpublished numbers and KB facts; keep it in this area.

Short names used below:
- **prelim** = `rootfiles/NEW/feb10_basic.root` (2025-02-10 19:03, tree `T`, 1 025 642 events, run 54912), the tree
  behind `offline/prelim/rootfiles/*.root` (2025-04-04).
- **final** = `final_result/` production, trees on `/sphenix/tg/tg01/jets/tmengel/ppg04/auau/data_v001`, `data_v003`.
- `3c2ad5c` = commit of 2025-02-10 11:15 ("trying different random towers"), the recorded macro state nearest the
  prelim tree. The working copy between 11:15 and 19:03 is not recorded.
- KB = `$CLAUDE_BRAIN/.knowledge/topics/jets-ppg04-ue-fluctuations.md` unless another file is named.

## 1. Summary table

"Effect on sigma" is for the R = 0.4 cone width unless stated. "n.q." = not quantified separately.

| Domain | Prelim | Final | Effect on sigma, if known | Source |
|---|---|---|---|---|
| Build | ana.460 (own reconstruction from raw-level DSTs) | ana.589 (tree maker), ana.588 (official waveform fitting) | n.q. | `source_ppg04.sh`, `condor/scripts/runPPG04*.sh`; `final_result/CLAUDE.md` |
| Input DST | `DST_TRIGGERED_EVENT_run2auau_ana450_2024p009-00054912-*` (498 files); waveform fit in the analysis job | `DST_CALOFITTING_run2auau_ana588_pcdb004_v001` (fit done by production) | n.q. | `macros/2024/dst_triggered_event_run2auau-00054912.list`; `final_result/macros/fun4all/data/Fun4All_PPG04Tree_Data.C` |
| Runs | 54912 only | 54909, 54911-54914, 54918, 54931, 54933-54935 | runs agree within 0.6 % (0-60 %) | `condor/merger_args.list`; `final_result/STATUS.md` |
| CDB global tag / timestamp | `2024p009` / 54912 | `calo004` / run number | see rows below | `3c2ad5c:macros/2024/Fun4All_PPG04_2024.C`; final data macro |
| Waveform fit | template fit, 12 samples, bit-flip recovery | template fit (same template payload `cemc2024template_1000.root`), bit-flip recovery; IHCal channel-swap fix exists in the newer builder | n.q. | `macros/2024/Calo_Fitting.C`; `ana.589/rootmacros/Calo_Fitting.C`; `CaloTowerBuilder.h` diff ana.460 / ana.589 |
| Software zero suppression [ADC], EMCal / IHCal / OHCal | **100 / 50 / 50 by the code** (hard-coded in `macros/2024/Calo_Fitting.C`, mtime 2025-02-06; the 60/30/30 namespace variables set in the Fun4All macro are not used). KB states 60/30/30 for the preliminary. Unresolved, see section 6 | 60 / 30 / 15 (production, `ana.589/rootmacros/Calo_Fitting.C`) | n.q.; enters through the ZS cross calibration below | files named; KB lines 144-147 |
| ZS cross calibration | private files `{CEMC,HCALIN,HCALOUT}_ZSCrossCalib_ana450_2024p009_54912.root` (egm2153; named for ana450 / 2024p009); mean factor EMCal 1.106, IHCal 1.082, OHCal 1.161 | CDB `*_ZSCrossCalib_ana581_2026p005_v001_54912.root`; mean 0.906, 0.926, 0.870 | ratio final / prelim 0.824, 0.859, 0.764 for zero-suppressed towers: the largest single change for peripheral events (see section 3) | payload comparison (section 2) |
| EMCal tower calibration | private file `.../emcal_calib_year1/54908_54921/local_calib_copy_iter33.root` (egm2153), field `Femc_datadriven_qm1_correction` | CDB `emcal_calib_54263_54974_v1.root` | constants final / prelim: mean 0.968, tower-to-tower RMS 0.049 (5-95 %: 0.889-1.050) | `3c2ad5c:macros/2024/Calo_Calib.C`; payload comparison |
| IHCal tower calibration | `ihcal_cdb_tsc_cos_calib.root` (bseidlitz area, no longer on disk; compared with the same-named copy in egm2153's area) | CDB `HCALIN_calib_ADC_to_ETower_54912.root` | mean 1.029, RMS 0.043 | same |
| OHCal tower calibration | `ohcal_cdb_tsc_cos_calib.root` (as above) | CDB `HCALOUT_calib_ADC_to_ETower_54912.root` | mean 1.002, RMS 0.051 | same |
| Energy calibration in the CDB | none under `2024p009` for run 54912 (`*_calib_ADC_to_ETower`, `*_ZSCrossCalib`, `*_meanTime`, `*_hotTowers_fracBadChi2`, HCal `BadTowerMap`: no payload) | all present under `calo004` | explains the private files | CDB URL lists (section 2) |
| EMCal bad-tower map | `EMCalHotMap_new_2024p007-54912cdb.root`: 313 towers flagged | `EMCalHotMap_new_newcdbtag_v007_54912cdb.root`: 372 flagged (all 313 + 59) | n.q.; masked towers count as zero in both | payload comparison |
| HCal bad-tower maps | none in the CDB | IHCal 2, OHCal 5 towers | n.q. | same |
| Time / chi2 status | `set_time_cut( 1 )` EMCal, `( 2 )` HCal, but no mean-time and no chi2 payload under `2024p009`; `doTowerChi2Cut = false` | CDB mean time and chi2 maps, `set_doAbortMissingCalib( true )`; the time cut is now a z-score cut (`set_z_score_threshold`) | n.q.; behavior of ana.460 without the payloads not verified | `3c2ad5c` macros; `CaloTowerStatus.h` diff |
| Calorimeter geometry | CDB `calo_geo` = `updated_geo.root` | `calogeo_v3.root` | n.q.; KB records a one-HCal-tower phi shift in data of that period unless the ProdA_2024 geometry is used; not checked for the prelim tree | CDB URL lists; KB |
| MBD calibration | `2024p009` payloads | `MBD_QFIT`, `MBD_SHAPES`, `MBD_TIMECORR`, `MBD_TQ_T0`, `MBD_TT_T0` differ; `MBD_T0CORR`, `MBD_PILEUP` new; `MBD_SAMPMAX`, `MBD_PED`, `MBD_SLEWCORR` same | moves events between classes (row below) | CDB URL lists |
| Centrality calibration | private overwrite files of dlis for run 54912 (`cdb_centrality_54912.root` and scale / vertex-scale files); not identical to the `2024p009` CDB payload (edges differ by up to 4 % below the 80th percentile) | CDB `calo004` (`..._calo001_54912`) | class edges in MBD charge, calo004 / prelim file: +3.7 % at 0-1 %, +2.8 % at 10 %, +2.2 % at 20 %, +0.5 % at 40 %, -0.8 % at 50 %, -2.1 % at 60 %, -4.3 % at 70 %, -7 % at 80 %; the MBD charge itself also changed, so the net shift is not this number | `3c2ad5c:macros/2024/Fun4All_PPG04_2024.C`; payload comparison |
| Centrality vertex scale | 10 z bins, -60 to 60 cm, 1.127 to 0.966 | finer bins from -150 cm, with +-5 cm variants | n.q. | payload comparison |
| Class definition in the analysis | histogram edges 0, 5, 10, 20, ..., 80 filled with the integer `centrality` (1-93): the classes hold percentiles 1-4, 5-9, 10-19, ... i.e. shifted by one percentile (the same off-by-one that was fixed in the final analysis) | `( cent_bin - 1 ) / w`, 1 % classes | prelim sigma with the shifted classes is higher by 0.7 % (0-10 %), 1.6 % (10-20 %), 2.5 % (40-50 %), 1.6 % (70-80 %) than with matched classes | `offline/RandomCones.C:33`; tree comparison (section 3) |
| Event selection | MBD min-bias classifier, `|z| < 20 cm` | PPG14 selection: scaled GL1 bits 10/12/13/14, min-bias classifier, MBD vertex, TDC-flag veto, bunch class, `|z| < 60 cm` | TDC veto removes 2.2 % of run 54912 (24 835 of 1 135 295); z10 / z60 width ratio 1.002-1.008 | `3c2ad5c` macro; `data_v001/counts/`; `final_result/STATUS.md` |
| Events, run 54912 | 1 025 642 | 1 110 460 in `|z| < 60 cm`; about 1.03 M in `|z| < 20 cm` (fraction 0.929 from one segment) | - | tree; counts files |
| Cones | 1 cone per event, R = 0.4 only, `|eta| < 0.7` fixed, masked-fraction threshold 0.05 | 10 cones per event, R = 0.2-0.6, eta acceptance moves with z | statistics only | `3c2ad5c:macros/2024/PPG04.C`; final macros |
| Area (rho) method | `DetermineTowerRho` AREA: event-wise median kT-jet rho, one number per event for the summed layers | rho method with per-layer, per-eta-ring calibrated UE (candidate 6, v4 payloads), flow modulation in Au+Au by default | not separable from the production changes with the trees at hand; like-for-like set is final `rhonf` (no flow) | same; `final_result/CLAUDE.md` |
| Multiplicity method | `DetermineTowerRho` MULT | not a default set (quoted once: 5.56 GeV, 0-10 %) | - | same |
| Iterative method | R = 0.2 seeds, `SetSeedJetD( 3 )`, second pass `SetSeedJetPt( 7 )`, no flow | same algorithm (`sub1`), flow variant separate | closest like-for-like set (section 3) | same |
| Embedding (preliminary figure 8b) | tower-level embedding (`caloTowerEmbed`) of PYTHIA 8 Jet10 / Jet30 into the prelim DSTs by bkimelman: `/sphenix/tg/tg01/jets/bkimelman/embed_Feb24_2025/` (248 files per type and sample), tag `2024p009`; centrality copied from the data event; read with `macros/Fun4All_PPG04_Embedded.C` (2025-04-03) | waveform-level overlay of Jet10/20/30 + GEANT into min-bias data, software ZS 60/30/15, then the same reconstruction as data | not comparable one to one | macro; KB lines 95-98; `final_result/CLAUDE.md` |
| Calibration macro of the later preliminary passes (March-April 2025: probe, window, embedding inputs) | `macros/2024/PPG04_Calo_Calib.C` (2025-03-10): ZS 60/30/30; `CalibVersion = 1` reads HCal `old_mc_digi_scale` files with the IHCal and OHCal file names swapped | - | if the swap was active the IHCal constants are wrong by a factor 8.0; not verified on any tree | file; payload comparison |

## 2. CDB payloads for run 54912, `2024p009` against `calo004`

Method: `CDBInterface::getUrl` in one ROOT process per global tag (timestamp 54912); payload files (CDBTTree, tree
`Multiple`) read and compared tower by tower. Ratios are final / prelim over towers with nonzero constants in both.

| Domain | `2024p009` | `calo004` | Result |
|---|---|---|---|
| `CEMC_calib_ADC_to_ETower` | none | `emcal_calib_54263_54974_v1.root` | prelim used private iter33 file: ratio mean 0.968, RMS 0.049 (zero constants 362 / 371). Against iter15 (the alternative in the macro): 0.969, RMS 0.025 |
| `HCALIN_calib_ADC_to_ETower` | none | `HCALIN_calib_ADC_to_ETower_54912.root` | against `ihcal_cdb_tsc_cos_calib.root`: 1.029, RMS 0.043 |
| `HCALOUT_calib_ADC_to_ETower` | none | `HCALOUT_calib_ADC_to_ETower_54912.root` | against `ohcal_cdb_tsc_cos_calib.root`: 1.002, RMS 0.051 |
| `*_ZSCrossCalib` | none | `*_ZSCrossCalib_ana581_2026p005_v001_54912.root` | against the private `ana450_2024p009` files: 0.824 / 0.859 / 0.764 (EMCal / IHCal / OHCal) |
| `CEMC_BadTowerMap` | `EMCalHotMap_new_2024p007-54912cdb.root` | `EMCalHotMap_new_newcdbtag_v007_54912cdb.root` | 313 -> 372 flagged towers |
| `HCALIN_BadTowerMap`, `HCALOUT_BadTowerMap` | none | `*_BadTowerMap_54912.root` | 2 and 5 towers |
| `*_meanTime`, `*_hotTowers_fracBadChi2` | none | present | new |
| `calo_geo` | `updated_geo.root` | `calogeo_v3.root` | different, content not compared |
| `Centrality`, `CentralityScale`, `CentralityVertexScale` | `cdb_centrality_54912` family | `..._calo001_54912` family | different (table below) |
| `MBD_QFIT`, `MBD_SHAPES`, `MBD_TIMECORR`, `MBD_TQ_T0`, `MBD_TT_T0` | present | different files | content not compared |
| `MBD_T0CORR`, `MBD_PILEUP`, `SEPD_TEMPLATE`, `SEPD_CHANNELMAP2` | none | present | new |
| `CEMC_TEMPLATE`, `cemc_pi0_twrSlope_v1`, `cemc_adcskipmask`, `MBD_SAMPMAX`, `MBD_PED`, `MBD_SLEWCORR`, `cemc_PDC_ResidualCorr` | same file | same file | identical |

Centrality class edges in MBD charge (lower edge of the class starting at the given percentile):

| Percentile | dlis private file (prelim) | `2024p009` CDB | `calo004` |
|---|---|---|---|
| 0 | 1783.6 | 1783.7 | 1850.0 |
| 10 | 1287.9 | 1285.0 | 1324.4 |
| 20 | 930.4 | 925.9 | 950.4 |
| 30 | 655.5 | 650.4 | 664.5 |
| 40 | 441.5 | 436.1 | 443.7 |
| 50 | 278.3 | 273.1 | 276.2 |
| 60 | 159.6 | 155.4 | 156.2 |
| 70 | 81.4 | 78.5 | 77.9 |
| 80 | 35.8 | 34.4 | 33.3 |
| 90 | 9.77 | 10.39 | 7.01 |

The prelim file ends at division 92; `calo004` has 100 entries. Centrality scale
is 1 in all three.

Other calibration files of the prelim macro that are uniform rescalings: HCal `old_mc_digi_scale` / `tsc_cos` =
1.0314 (IHCal), 1.0298 (OHCal) exactly; `calo004` / `old_mc_digi_scale` = 0.997, 0.973.

## 3. Direct comparison on the trees, run 54912

Prelim: all 1 025 642 events. Final: one segment (`ppg04tree_auau_54912_00000.root`, 44 727 events, 41 540 in
`|z| < 20 cm`), R = 0.4 cone restricted to `|z| < 20 cm` and `|eta_cone| < 0.7`; about 4 500 cones per class, so
the final widths carry a statistical uncertainty of about 1.1 %. Both sides in matched 10 % classes (prelim
`( centrality - 1 ) / 10`). Widths are the full RMS. No event-by-event matching: the prelim tree has no event
number (`event_id` is a counter).

Fraction of selected events per 10 % class: prelim 0.107-0.108 in every class up to 80-90 %, 0.032 above; final
0.113 (0-10 %), 0.105-0.110 (10-90 %), 0.022 (90-100 %).

| Class | Raw cone mean [GeV], prelim / final | Ratio | Per-layer ratio EM / IH / OH | sigma, prelim area / final rho no flow | Ratio | sigma, iterative prelim / final | Ratio |
|---|---|---|---|---|---|---|---|
| 0-10 % | 42.61 / 40.84 | 0.958 | 0.940 / 1.033 / 1.022 | 5.573 / 5.330 | 0.956 | 5.298 / 5.067 | 0.956 |
| 10-20 % | 28.97 / 27.55 | 0.951 | 0.934 / 1.030 / 1.006 | 4.810 / 4.495 | 0.935 | 4.553 / 4.301 | 0.945 |
| 20-30 % | 19.53 / 18.48 | 0.946 | 0.928 / 1.033 / 1.006 | 3.977 / 3.823 | 0.961 | 3.789 / 3.656 | 0.965 |
| 30-40 % | 12.74 / 12.10 | 0.950 | 0.930 / 1.030 / 1.017 | 3.208 / 3.078 | 0.959 | 3.024 / 2.930 | 0.969 |
| 40-50 % | 7.85 / 7.20 | 0.917 | 0.898 / 0.992 / 0.990 | 2.499 / 2.365 | 0.946 | 2.370 / 2.245 | 0.947 |
| 50-60 % | 4.50 / 4.09 | 0.908 | 0.889 / 0.970 / 0.985 | 1.942 / 1.778 | 0.916 | 1.845 / 1.685 | 0.913 |
| 60-70 % | 2.34 / 2.03 | 0.869 | 0.848 / 0.962 / 0.950 | 1.525 / 1.399 | 0.917 | 1.432 / 1.324 | 0.925 |
| 70-80 % | 1.07 / 0.85 | 0.794 | 0.763 / 0.963 / 0.905 | 1.255 / 1.123 | 0.895 | 1.161 / 1.071 | 0.922 |

Reading:
- In central events the cone energy moves with the tower constants: EMCal 0.94 (constants 0.968 and the ZS cross
  calibration for the suppressed towers), IHCal 1.03 (constants 1.029), OHCal 1.01-1.02 (constants 1.002).
- Toward peripheral events the ratio falls in all layers (EMCal to 0.76). That is the pattern expected from the ZS
  cross calibration (prelim scales zero-suppressed towers up by 8-16 %, final down by 7-13 %), since the share of
  energy in zero-suppressed towers grows; the class edges also move in the same direction there. Not separated.
- Net effect of everything on the width: final is lower by 4-5 % in 0-40 % and by 8-10 % in 50-80 %, in both the
  area-like and the iterative set. The preliminary figure in addition carries the one-percentile class shift
  (+0.7 to +2.5 %), so the published preliminary points sit 5-7 % above the final values in 0-40 %.
- Sum of tower energies per event and layer (all towers), 0-10 %: prelim 1152.3 / 95.2 / 278.7 GeV, final 1053.2 / 96.5 / 282.2 GeV (ratio 0.914 / 1.014 / 1.013),
  consistent with the cones. Fraction of towers with
  nonzero energy: IHCal 0.986 / 0.985, OHCal 0.958 / 0.955 (0-10 %), equal within 0.003, so the HCal fit and
  status chain passes the same towers. EMCal dead fraction in the prelim tree 0.015 (369 of 24 576 towers).

KB, 2025-03-09: "the new 2024 calibration changes sigma by <= 2 %, so it was not reprocessed before QM". The
calibration meant there is the one of March 2025, not `calo004`.

## 4. Production chain ana450 -> ana463 -> ana588

| Item | Finding | Source |
|---|---|---|
| ana450 / 2024p009 | no directory left under `/sphenix/lustre01/sphnxpro/production/run2auau/physics/`; the 498 `DST_TRIGGERED_EVENT` files of run 54912 exist as `ana468_nocdbtag_v001` | `ls` of the production area |
| ana463 | `ana463_nocdbtag_v001` holds streaming (tracking) event DSTs only; there is no calorimeter production in ana463 for this run, so it gives no handle on calorimeter changes | same |
| Chain | ana450/2024p009 -> ana468 + 2025p001 -> ana487_2024p018 -> ana489_2024p019_v004 -> ana502/ana509_2024p022 -> pro001_pcdb001 -> ... -> ana588_pcdb004_v001 | KB |
| `rootmacros/Calo_Fitting.C` | ana.460, ana.463, ana.468 identical in the tower builders: template fit, 12 samples, bit-flip recovery, ZS 60 / 30 / 30. ana.589: ZS 60 / 30 / 15, no `set_nsamples` call | cvmfs `release_ana/ana.{460,463,468,589}/rootmacros` |
| `rootmacros/Calo_Calib.C` | ana.460 -> ana.463: file changed (4233 -> 4954 bytes), same time cuts 1 / 2 / 2; ana.589: no `set_time_cut` (interface replaced) | same |
| `CaloTowerStatus.h` | ana.460 = ana.463. ana.589: time cut replaced by z-score threshold, global hot map, negative-energy bad-chi2 flag, abort on missing calibration | header diff |
| `CaloTowerCalib.h` | ana.460 = ana.463. ana.589: ZS cross calibration per bunch T0 class (`minus5`, `main`, `plus5`), negative-energy threshold (-2 GeV, on by default), abort flags | header diff |
| `CaloTowerBuilder.h` | ana.460 -> ana.463: 3 lines. ana.589: IHCal channel-swap fix (5 tower pairs, on by default), functional-fit options, sEPD map | header diff |
| `CaloWaveformProcessing.h` | ana.460 = ana.463. ana.589: `TEMPLATE_NOSAT` and `FUNCFIT` types, `_nzerosuppresssamples{2}`, `_maxsoftwarezerosuppression` | header diff |

Only headers and installed macros were compared. Source-level changes of the template fit between the builds
(libraries only on cvmfs) were not examined.

## 5. Analysis-level differences that are not production

| Item | Prelim | Final |
|---|---|---|
| z range | `|z| < 20 cm`, fixed `|eta| < 0.7` for R = 0.4 | `|z| < 60 cm`, acceptance moves with z |
| Cones per event | 1 | 10 |
| Radii | 0.4 | 0.2, 0.3, 0.4, 0.5, 0.6 |
| Default method | area, multiplicity and iterative shown side by side | rho method with flow modulation (Au+Au); comparison of methods is a result |
| Rho | one event-wise median from kT jets (`TowerRho` AREA), rho x pi R^2 subtracted | per-layer, per-eta-ring UE density from calibrated payloads, subtracted tower by tower |
| Masked towers | cone rejected above a masked fraction of 0.05; EMCal retower fraction cut 0.5 | tower maps and good-tower flags stored; cone validity from the stored flags |
| Centrality classes | 0-5, 5-10, 10 % steps to 80 %, shifted by one percentile | 1 % classes, no shift |

## 6. Not verified / not established

1. **Software ZS of the prelim tree.** The code (`macros/2024/Calo_Fitting.C`, 2025-02-06, unchanged in `3c2ad5c`)
   gives 100 / 50 / 50 ADC; the KB says 100/50/50 on 2025-02-05 and 60/30/30 "by the 2025-02-28 PCM". If the
   prelim tree was made with 100/50/50 while the ZS cross-calibration files were derived for 60/30/30, the
   suppressed towers between the two thresholds were scaled with the wrong factor. The tree does not store what
   is needed to decide (no raw ADC, no per-tower flags).
2. The job scripts of 2025-02-10 are not preserved (`condor/production` is dated 2025-03-10; `scripts/prod2024_zvtxcut.sh`
   referred to by `condor/submitZvrtxJobs.sh` is missing), so the macro arguments of that production are inferred.
3. The HCal constants of the prelim were compared through same-named copies in egm2153's area (2025-01-21); the
   originals in bseidlitz's area are gone.
4. Behavior of ana.460 `CaloTowerStatus` with a time cut but without mean-time and chi2 payloads (cut skipped or
   towers flagged): not run.
5. Whether the phi shift of the data geometry of that period (KB) applied to the prelim tree.
6. Number of leading kT jets omitted in the prelim rho (KB: changed from 0 to 4 during the IRC phase, 2025-03-14/16):
   not read back from the tree; the macro of `3c2ad5c` does not set it.
7. Content of the MBD payload changes and of the geometry payloads: file names only.
8. The HCal file-name swap in `macros/2024/PPG04_Calo_Calib.C`: whether `CalibVersion = 1` was used for any tree
   behind a preliminary figure.
9. Source-level changes of the waveform fit between ana.460 and ana.588.
10. Separation of the net width change into calibration constants, ZS cross calibration, class edges and method:
    would need the final trees refilled with prelim-like constants, or the prelim DSTs.
11. The embedding production itself (bkimelman's macro and inputs) was not inspected beyond its output directory
    and the KB entry.
12. The final-side numbers of section 3 are from one segment of 25.

Scratch macros of this comparison (payload URLs, payload comparison, tree comparison) were in the session scratch
area and are not kept; the method of each is described above.
