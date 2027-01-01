# PPG-04 preliminary result: archive

Written 2027-01-01. Frozen copy of everything that made the preliminary result (sPH-CONF-JET-2025-04 and the
preliminary analysis note): tree-making code, trees, analysis macros with their bugs, stored and regenerated
histogram files, approved and reproduced figures. Nothing here is fixed or improved; the final analysis lives in
`../final_result`. No trees were remade from DSTs. What changed in the CDB and the production since then is in
`CHANGES_SINCE_PRELIM.md` (separate document). Private: unpublished material, keep it in this area. Nothing here is
committed to git yet.

## Layout

| Path | Content | Size |
|---|---|---|
| `treemaker/` | Fun4All modules, macros, condor scripts and job lists, with commit hashes (`treemaker/README.md`) | 24 M |
| `trees/` | the trees, hard links to the files in `../rootfiles` (same inode, link count 2) | 6.2 G, no extra disk |
| `analysis/orig/` | the 18 `offline/*.C` macros and their small inputs, verbatim (state of commit `12e88a7`) | 12 M with repro |
| `analysis/repro/` | `make_repro.sh` builds the `_repro.C` macros from `orig/`; every change is in it, in `blocks/` and in `diffs/` | |
| `analysis/compare/compare_files.C` | bin-by-bin comparison of two ROOT files (all TH1 cells with errors, all TGraph points) | |
| `rootfiles/stored/` | all 184 `offline/**/*.root` histogram files, copied with their paths | 26 M |
| `rootfiles/repro/<run>/` | regenerated histogram files and all figures of each macro run; `logs/` | 717 M |
| `figures/conf_note/{approved,repro}/` | the 12 conf-note figures: approved pdf / png, reproduced `.C` / `.pdf` / `.png` | |
| `figures/note/{approved,repro}/` | the 224 figure files used by the preliminary note; 218 reproduced as `<name>_repro.{C,pdf,png}` | 259 M with conf note |

Deviations from the planned layout: regenerated figures stay with their histogram files under
`rootfiles/repro/<run>/` and the ones that belong to a conf-note or note figure are copied to `figures/`;
`trees/` holds five more trees than the approved result needs (`feb7_basic`, because the note appendix was made
from it, and the two trees each of the R = 0.2 and the excluded-jet studies, so that `../rootfiles` holds nothing
unique that a kept figure depends on). `analysis/repro/debug.root` is a by-product of the window macro.

## Trees

| Link in `trees/` | Legacy file | Made | Used for |
|---|---|---|---|
| `feb10_basic.root` | `rootfiles/NEW/feb10_basic.root` | 2025-02-10 | approved result: cones, windows, rho (1 025 642 events, run 54912) |
| `feb10_random.root` | `rootfiles/NEW/feb10_random.root` | 2025-02-10 | approved result: randomized towers |
| `embed_jet10.root`, `embed_jet30.root` | `rootfiles/FINAL_EMBED/jet{10,30}.root` | 2025-03-18 | embedding (see below) |
| `feb7_embed.root` | `rootfiles/FEB7/feb7_embed.root` | 2025-02-07 | earlier embedding tree; probe file `plots/FEB10/probe/probes.root` |
| `feb7_basic.root` | `rootfiles/FEB7/feb7_basic.root` | 2025-02-07 | note appendix (windows, rho against centrality, z vertex); 1 026 611 events |
| `mar10_basic.root`, `mar10_omit4.root` | `rootfiles/MARCH10_OMITCHECK/` | 2025-03-10 | note cross check `omit_check` (not rerun) |
| `apr15_basic_r02.root`, `apr15_random_r02.root` | `rootfiles/APRIL15_R02/` | 2025-04-15 | R = 0.2 study after the approval (not rerun) |

Tree maker: `treemaker/` (release ana.460, DSTs ana450_2024p009, run 54912; commit `3c2ad5c` is nearest the data
trees, `eb660bf` nearest the embedding trees; `condor/` was never tracked in git). Not rebuilt, not rerun.

## How to rerun

```
cd ../final_result && source setup.sh && cd ../preliminary_archive/analysis/repro
./make_repro.sh                       # rebuilds the _repro.C macros and diffs/ from ../orig
A=/sphenix/user/tmengel/UE-AuAu-PPG04/preliminary_archive ; O=<new output directory>
root -l -b -q "PPG04_Plots_Window_repro.C(\"$A/trees\",\"$O/window\")"
root -l -b -q "PPG04_Plots_repro.C(\"$A/trees\",\"$O/plots\",\"<probe.root>\",\"$A/rootfiles/stored/plots/Embed-Mar23/probes/embed/embed.root\",false)"
root -l -b -q "Pois_repro.C(\"$A/trees\",\"$O/pois\",\"$A/analysis/orig/vn.root\",\"<poisson.root or empty>\")"
root -l -b -q "CaloWindowHistos_repro.C(\"$A/trees\",\"$O/calowindow\",\"feb7_basic.root\")"
root -l -b -q "../compare/compare_files.C(\"<regenerated>.root\",\"<stored>.root\",true)"
```
The exact commands of the stored runs are in the first lines of `rootfiles/repro/logs/*.log`. Each run takes 5 to
40 minutes on an interactive node; write to a new output directory, never into `rootfiles/repro`.

Changes in the repro macros against `orig/` (all in `make_repro.sh`): paths become arguments; `.png` and `.C` saved
next to every `.pdf`; `PPG04_Plots.C` and `Pois.C` are restored from their 2025-04-15 R = 0.2 state to the approved
R = 0.4 state (cone area, 9 centrality classes, and in `Pois.C` the drawing block of the combined sigma figure);
passes that were commented out are switched on; `PPG04_Plots_repro.C` carries the label "Internal" because it is
not the unmodified macro; `PPG04_Plots_Window_repro.C` keeps "Preliminary" (only paths changed).

## Histogram files: regenerated against stored, bin by bin

| Regenerated (`rootfiles/repro/`) | Stored (`rootfiles/stored/`) | Result |
|---|---|---|
| `window_macro/.../window.root` | `prelim/rootfiles/window.root` | 216 / 216 exact |
| window `sigma_fits.root` (40 points) | `preliminary/window/`, `plots-preliminary/window/` | exact |
| | `plots/MAR17_OLD/window/` | max difference 7.0e-5 |
| | `plots/MAR23_OLD/window/` | max difference 0.0053 |
| `plots_macro*/.../{basic,random,rho,probe}.root` | `prelim/rootfiles/` | 33 / 33, 33 / 33, 17 / 17, 9 / 9 exact |
| | `plots/FEB11/rootfiles/` | basic, random, probe exact; rho 14 exact, 3 different; window.root is an older version (0 exact) |
| `pois_macro/RandomCones/{basic,random}/cones.root` | `preliminary/RandomCones/`, `plots-preliminary/RandomCones/` | 6 / 6 exact each |
| `pois_macro_calcpois/.../poisson.root` (from `vn.root`) | `plots/RandomCones/poisson.root`, `plots/RandomConesNEW/` | 13 / 13 exact |
| `calowindowhistos_macro/feb10_basic/` (7 files) | `plots/feb10_basic/` | all exact (55, 7, 9, 27, 9, 27, 27 objects); no stored `BackgroundEstimates.root` |
| `calowindowhistos_macro/feb7_basic/` (8 files) | `plots/feb7_basic/` | all exact (17, 9, 27, 9, 27, 27, 7 objects) except the 11 `h2_avg_et_full_window_*` in `CaloWindowHistos.root`: same entries and integrals, different y-axis range (stored 0-260, macro of 2025-02-13 0-190); 44 other objects exact |
| embed curves | `plots/Embed-Mar23/probes/embed/embed.root` | not regenerated from trees (see Embedding) |

`plots/FEB10/probe/probes.root` (the probe file the macro points to) is not the approved one: 735 340 entries
against 734 566 in `prelim/rootfiles/probe.root`.

## Conf-note figures (sPH-CONF-JET-2025-04)

Chain for all: `trees/feb10_{basic,random}.root` -> macro -> histogram file -> figure. Approved files:
`figures/conf_note/approved/`; reproductions: `figures/conf_note/repro/sPH-CONF-JET-2025-04-Fig<n>_repro.{C,pdf,png}`.
"Identical" = same points, curves, fit values and text on a side-by-side look; the png files are not byte-identical
(different ROOT version).

| Fig. | Content | Macro, function | Histogram file | Source in `rootfiles/repro/` | State |
|---|---|---|---|---|---|
| 1 | window sigma against area, fit, 0-5 % | `PPG04_Plots_Window.C`, `ProcessWindowTree` + fit | `window.root`, `sigma_fits.root` | `window_macro/window/sigma_fit_cent0` | identical, k = 0.57, "Preliminary" kept |
| 2 | fitted k against centrality, systematic | same | same | `window_macro/windowsys/sigma_fits_sys` | identical, "Preliminary" kept |
| 3a | delta E_T, three methods, cones | `PPG04_Plots.C`, `ProcessConeTree` / `DeltaPlots` | `basic.root` | `plots_macro_probe_regen/delta/area_mult_sub1_basic_0` | identical content, label Internal |
| 3b | same, randomized towers | same | `random.root` | `.../delta/area_mult_sub1_random_0` | identical content, label Internal |
| 4 | rho comparison | `PPG04_Plots.C`, `ProcessRhoTree` / `RhoPlots` | `rho.root` | `.../rho/rho_comp` | identical content, label Internal |
| 5a, 5b, 5c | multiplicity, iterative, area: cones, randomized, probe, embedded | `PPG04_Plots.C`, `DeltaPlots` | `basic`, `random`, `probe.root` + stored `Embed-Mar23/.../embed.root` | `.../delta/{mult,sub1,area}_basic_0` | identical content, label Internal; embed curve from the stored file only |
| 6 | sigma against centrality with Poisson curves | `Pois.C` | `cones.root`, `poisson.root` | `pois_macro/RandomCones/sigma_et_vs_centrality` | identical content (byte-identical to the internal png of 2025-04-03), label Internal |
| 7 | sigma over Poisson sigma | `Pois.C` | same | `.../sigma_et_vs_centrality_oversigma` | identical content, label Internal |
| 8a | probe, three methods | `PPG04_Plots.C`, `ProcessProbeTree` / `DeltaPlots` | `probe.root` (regenerated from `trees/`) | `plots_macro_probe_regen/delta/area_mult_sub1_probe_0` | identical content, label Internal; the variant with the FEB10 probe file (`Fig8a_repro_feb10probefile`) was not compared |
| 8b | embedded jets, three methods | `PPG04_Plots.C`, `DeltaPlots` | stored `Embed-Mar23/.../embed.root` | `plots_macro/delta/area_mult_sub1_embed_0` | identical content, from the stored histogram file only |

The approved figures themselves survive in the legacy area only in `offline/prelim/ppg04_final/`; the files of the
same names in `offline/prelim/{delta,window,rho,RandomCones}` were overwritten by the R = 0.2 study on 2025-04-15.

## Preliminary-note figures

224 figure files are used by `final_result/note/{main,appendix}.tex`; frozen copies in `figures/note/approved/`,
reproductions in `figures/note/repro/` with the same subdirectories. The note is a mixture of earlier versions
(February and March 2025), not the approved conf-note state: the "origin" column is the file in `offline/` that is
byte-identical to the note figure. "Exact" in the state column refers to the histogram files (table above); figures
were compared by spot checks only.

| Note figures | n | Origin (byte-identical file) | Reproduced from | State |
|---|---|---|---|---|
| `area_method/h2_rho_area_vs_x_cent*`, `mult_method/h2_rho_mult_vs_x_cent*` | 18 | `plots/feb7_basic/background_density/xaxis_cent/` | `CaloWindowHistos_repro`, `feb7_basic` | histograms exact; all 18 png byte-identical to the note |
| `calo_windows/xaxis_cent/*` | 36 | `plots/feb7_basic/calo_window/xaxis_cent/` | same | 27 png byte-identical; 9 `h2_avg_et_full_window_*` same content, y range 0-190 instead of 0-260 |
| `calo_windows/{energy,energy_minus_avg,frac_energy}_cent_slices/*` | 55 | `plots/feb7_basic/calo_window/.../` | same | histograms exact; figures same curves, different y range of the pads (older drawing version) |
| `global/h1_zvtx` | 1 | `plots/feb7_random/global/png/` | same | png byte-identical |
| `delta/*` | 55 | 27 in `plots/FEB11/delta/` (2025-02-14), 28 without a surviving original | `PPG04_Plots_repro`, `feb10` trees | histograms exact against FEB11 and against the approved files; drawn with the April version of the macro, so legends and axis titles can differ |
| `area_method`, `mult_method`, `iter_method` other figures | 5 | 3 in `plots/FEB11/rho/`, 2 without original | same, `rho/` | `rho.root` 14 of 17 exact against FEB11, 17 of 17 against the approved file |
| `calo_windows/windows_morecent/sigma_fit_cent*` | 40 | `plots/MAR17_OLD/window/` | `PPG04_Plots_Window_repro` | fit values within 7.0e-5 of MAR17_OLD; exact against the approved state |
| `windows_morecent/sigma_fits_sys` | 1 | `preliminary/windowsys/` | same | exact |
| `calo_windows/window/{avg_cent0,nwindows_cent0}` | 2 | none left | same | `window.root` exact against the approved file |
| `random_cones/*` | 2 | none left | `Pois_repro` | histograms exact against the approved files |
| `delta-gamma/*` | 3 | none left | `PPG04_Plots_repro`, `do_gamma = true` | **not reproduced in form**: the note figure is an older drawing (legend with mean and sigma per curve, Gamma curve with b = 2.50 GeV, p = 117.4); the current macro draws another layout and its Gamma curve (b = 1.41 GeV) lies far below the data |

Not reproduced (6 files, approved copies only):

| Note figure | Reason |
|---|---|
| `cross_checks/calibration_ratio` | no macro found; stored copy `offline/plots/RandomCones/calibration_ratio.png` |
| `cross_checks/double_sigmafits`, `cross_checks/sigma_fit_cent0_tight` | no macro state that draws them found |
| `cross_checks/fit_ratio` | `WindowFitRatio.C` with hard-coded `plots/MAR17_OLD` and `MAR17_NEW` `sigma_fits.root` (both in `rootfiles/stored/`); not run |
| `cross_checks/omit_check/mult_basic_0` | `PPG04_Plots_omit.C` on the `mar10_*` trees; stored at `offline/plots/OMIT/delta/`; not run |
| `mult_method/nsignal_curves` | named at `PPG04_Plots.C:3227`; the runs did not produce it |

## Embedding

What it was: PYTHIA Jet10 and Jet30, reconstructed towers embedded into Au+Au data events of run 54912
(`treemaker/macros/.../Fun4All_PPG04_Embedded.C`, `treemaker/condor/embedded/`). The "truth" jet is the jet
reconstructed from the simulation-only towers (`sim_jet`, E_T >= 5 GeV; `sim_retower_jet` for the iterative
method), not a particle-level jet. Match: closest jet with dr < 0.3, |eta| <= 0.6. Residual = subtracted
reconstructed E_T - simulation E_T. The residual histograms are unweighted sums of Jet10 and Jet30; the cross-section
weights (3.210e-6, 2.178e-9) enter only the N-signal profile.

What made the approved curves: the embedded curves of Figs. 5a-c and 8b are the 0-5 % unit-integral projections of
`offline/plots/Embed-Mar23/probes/embed/embed.root` (2025-03-23; here `rootfiles/stored/plots/Embed-Mar23/`),
agreement 1.2e-5 to 1.9e-5 on 47-51 points read from each approved curve. Its 0-5 % content (N, mean, RMS [GeV]):
area 14 692, 2.687, 5.340; multiplicity 21 150, 5.465, 5.473; iterative 14 118, 2.932, 5.223.

Reproduction from the trees: **not pinned down.** The macro in git (`EmbeddingPlots.C`, 2025-04-04: subtracted
E_T > 10 GeV) gives 654 733 area pairs against 312 675 in the March 23 file; the March 23 version of the macro is not
in git. Best match to the March 23 area histogram: Jet10 + Jet30, simulation jet E_T >= 5 GeV, area-subtracted
E_T > 22.5 GeV (all-class counts within 1.8 %, means within 0.27 GeV; 0-5 %: N 14 740 against 14 692, mean 2.45
against 2.69 GeV). A cut at 23.5 GeV brings the mean within 0.06 GeV and loses 13 % of the counts; the iterative
histogram prefers 23.5 GeV (counts within 3.4 %, mean off by 0.41 GeV). No single cut matches counts and means;
dr 0.2 or 0.1, |truth eta| <= 0.5, at most one match, Jet30 alone and particle-level matching do not either. The
multiplicity residual was not scanned. The approved embedded curves are therefore reproducible from the stored
histogram file only; the selection behind it was a reconstructed-jet threshold near 22-24 GeV, not 10 GeV.

## Known bugs and quirks of the preliminary code (documented, not fixed)

Normalization and selection
1. `DeltaPlots` normalizes to unit integral without the bin width: the embedded curves (0.8 GeV bins) sit 20 % below
   the cone and probe curves (1 GeV bins) in Figs. 5 and 8.
2. Centrality classes are shifted by one percentile: the integer `centrality` (1-93) is filled into edges 0, 5,
   10, 20, ... (`RandomCones.C:33` and the other macros); see `CHANGES_SINCE_PRELIM.md`.
3. Class assignment differs between passes of one macro (`>` / `<=` in the first pass, `FindBin - 1` in the second),
   and between macros (40 classes for windows, 9 for cones).
4. Embedding: cut on the subtracted reconstructed E_T biases the residual; "truth" is a simulation-only tower jet;
   jet area is used instead of pi R^2; `nentries = min( Jet10, Jet30 )`; the multiplicity rho is the total in the
   embedding macro and the per-layer sum in the cone macro; jets outside the E_T axis are skipped with a printout.
5. Software zero suppression 100 / 50 / 50 ADC by the code against 60 / 30 / 30 stated (`CHANGES_SINCE_PRELIM.md`).

Bookkeeping
6. The approved embedded file comes from a macro version (2025-03-23) that no longer exists.
7. Hard-coded inputs in `PPG04_Plots.C` and `Pois.C`: `plots/Embed-Mar23/...`, `plots/FEB10/probe/probes.root` (not the
   approved probe file), `plots/RandomCones/poisson.root`; hard-coded v2 / v3 tables in `Pois.C`
   (`PoissonEq = sqrt( N sigma^2 + mu^2 N + 2 N^2 mu^2 ( v2^2 + v3^2 ) )`).
8. The macros in git are the R = 0.2 state of 2025-04-15 (cone area, classes 0, 20, ..., 100, `APRIL15_R02` inputs,
   `_r04` branch names kept in R = 0.2 trees, Fig. 6 drawing block changed); that run overwrote `prelim/delta` 0-4 and
   `fit_*`, `prelim/window/sigma_fits.root`, `sigma_fit_cent0.pdf`, `prelim/rho/rho_comp.*`, `prelim/RandomCones/*`.
9. One git commit (`12e88a7`, 2026-05-14) holds all April 2025 macros; `condor/` was never tracked.
10. Labels: `Pois.C` and `CaloWindowHistos.C` carry "Internal", `PPG04_Plots.C` "Preliminary"; axis titles differ
    between versions ("Uncorr." against "Raw").
11. `CaloWindowHistos.C` in git has the global and background passes commented out and the `feb10_basic` path
    hard-coded, while the note figures were made from `feb7_basic` with an earlier version (y ranges differ).
12. Window fits: chi2 / ndf 270-400 (full range), 48-95 (tight range).
13. Gamma-fit mode of the current `PPG04_Plots.C` gives a curve far below the data.
14. The preliminary note mixes versions: `feb7_basic` for the window and background appendix, FEB11 figures for
    delta E_T, MAR17_OLD for the window fits.

## Not verified

- Tree-level reproduction of the embedded curves (above); multiplicity residual not scanned.
- The tree-making code was not rebuilt or run; which macro and condor file made which tree is read from the scripts
  and file dates.
- Note figures were compared with the originals by byte identity (46 of 114 appendix png) and by spot checks,
  not one by one; the 55 `delta/` figures were not compared figure by figure.
- Fig. 8a variant with the FEB10 probe file; the six skipped figures; `delta-gamma`.
- `BackgroundEstimates.root` for `feb10_basic` has no stored counterpart.
- The CaloWindowHistos runs did not log an exit status; all expected outputs are present.
- `mar10_*` and `apr15_*` trees: linked, nothing rerun on them.

## Legacy paths at the repository top level

Sizes from `du`. "Removable" means: nothing in this archive depends on it any more. Nothing was removed.

| Path | Size | Verdict | What is lost when removed |
|---|---|---|---|
| `rootfiles/` | 21 G | removable; frees about 15 G (the 10 linked trees, 6.2 G, stay through `trees/`) | intermediate trees never used for a kept figure: `JAN30` 3.9 G, `FEB3` 1.2 G, `FEB6` 166 M, `FEB7/` others 1.1 G, `FEB10` 1.2 G (earlier `feb10_random`), `FEB11` 1.2 G, `FULL_NEW` 1.1 G, `MARCH7_NEWCALIB` 497 M, `NEW_EMBEDDING`, `_MAR17`, `_MAR18` 2.1 G, `EMBEDDING_OMIT2` 688 M, `EMBED_APR3` 505 M, `FINAL_EMBED/jet30_f.root` 377 M |
| `condor/EMBEDDED_DST_OUT` | 98 G | your decision | the embedded DSTs: the only way to remake embedding trees without rerunning the embedding; not needed for anything archived |
| `condor/` rest | 3.5 G | removable | scripts and lists are in `treemaker/condor/`; lost: `logs` 4 M, `rootfiles` 998 M and `embedded/rootfiles` 667 M (per-job outputs already merged), `production` 1.6 G (debug copies, logs). `condor/` is untracked: the archive copy is then the only one |
| `offline/` | 1.7 G | removable after a look | macros are in git and in `analysis/orig/`, all `.root` files in `rootfiles/stored/`. Not copied and not in git: the intermediate figure versions (`plots` 1.1 G, `preliminary` 254 M, `prelim` 144 M, `plots-preliminary` 81 M, `auaujets` 46 M, `debugtowers` 38 M), among them `prelim/ppg04_final/` (the approved files, also in `figures/conf_note/approved/`) and the byte-identical originals of the note figures (also in `figures/note/approved/`) |
| `install/` | 15 M | removable | build product (ana.460) |
| `src/`, `macros/`, `scripts/`, `filelists/`, `source_ppg04.sh`, `change_anabuild.sh` | 61 M, 9.8 M, 0.8 M, 93 M | removable from the working tree | tracked in git and copied to `treemaker/` (untracked build products and ignored lists: `filelists/ignored_lists.tar.gz`) |
| `LICENSE`, `README.md`, `final_result/`, `preliminary_archive/` | | keep | |

Before removing `src/` and the rest from git, commit `preliminary_archive/` without `trees/` and `*.root`
(the project rule: no ROOT files in git); the hard-linked trees and `rootfiles/` of the archive then exist on disk
only.
