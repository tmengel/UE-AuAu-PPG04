#!/usr/bin/env bash
# Builds the repro macros from the verbatim copies in ../orig. Every change is in this file and in
# blocks/; the resulting diffs are written to diffs/. Line numbers refer to the frozen files in ../orig.
set -euo pipefail
script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$script_dir"
O=../orig
# add .C and .png next to every .pdf SaveAs
addfmt='/SaveAs(.*\.pdf/{p;s/\.pdf/.png/;p;s/\.png/.C/}'

# PPG04_Plots.C (state of 2025-04-15, R = 0.2): paths as arguments; restored to the R = 0.4 state of 2025-04-04
# (cone area, 9 centrality classes); rho, cone, probe passes and RhoPlots switched on; label Internal;
# Gamma fits off as in the approved figures, on with the fifth argument (figures fig/delta-gamma of the note).
{ sed -n '1,235p' $O/PPG04_Plots.C; cat blocks/plots_main.txt; sed -n '277,$p' $O/PPG04_Plots.C; } \
 | sed -e 's/^void PPG04_Plots() {/void PPG04_Plots_repro( const std::string \& trees_dir, const std::string \& out_dir, const std::string \& probe_in, const std::string \& embed_in, const bool do_gamma = false ) {/' \
       -e 's/^const float AREA_CONE = TMath::Pi()\*0.2\*0.2;/const float AREA_CONE = TMath::Pi()*0.4*0.4;/' \
       -e 's/^const float X_CENT_BINS\[\]= {0, 20, 40, 60, 80, 100};/const float X_CENT_BINS[]= {0, 5, 10, 20, 30, 40, 50, 60, 70, 80};/' \
       -e 's/^const std::string sPHENIX_Tag = "#it{#bf{sPHENIX}} Preliminary";/const std::string sPHENIX_Tag = "#it{#bf{sPHENIX}} Internal";/' \
       -e "$addfmt" > PPG04_Plots_repro.C

# PPG04_Plots_Window.C (state of 2025-04-04): paths as arguments, OVERRIDE on. Nothing else.
{ sed -n '1,240p' $O/PPG04_Plots_Window.C; cat blocks/window_main.txt; sed -n '283,$p' $O/PPG04_Plots_Window.C; } \
 | sed -e 's/^void PPG04_Plots_Window() {/void PPG04_Plots_Window_repro( const std::string \& trees_dir, const std::string \& out_dir ) {/' \
       -e "$addfmt" > PPG04_Plots_Window_repro.C

# Pois.C (state of 2025-04-15, R = 0.2): paths as arguments; restored to R = 0.4 and 9 classes;
# Poisson curves either from a stored file (as the preliminary macro) or regenerated with CalcPois.
# Combined sigma figure (conf-note Fig. 6): the 2025-04-15 edit set the y range to 0-3.1 and commented out the three
# Poisson curves; restored to the approved drawing (range 0-6.1, curves and legend entries on; orig lines 1327, 1341-1346).
sed -e '1327s/SetRangeUser(0.0, 3.1)/SetRangeUser(0.0, 6.1)/' -e '1341,1346s|^    // |    |' $O/Pois.C > .pois_tmp.C
{ sed -n '1,509p' .pois_tmp.C; cat blocks/pois_main.txt; sed -n '514,$p' .pois_tmp.C; } \
 | sed -e 's/^void Pois() $/void Pois_repro( const std::string \& trees_dir, const std::string \& out_dir, const std::string \& vn_file, const std::string \& pois_in )/' \
       -e 's/^const float AREA_CONE = TMath::Pi()\*0.2\*0.2;/const float AREA_CONE = TMath::Pi()*0.4*0.4;/' \
       -e 's/^const float X_CENT_BINS\[\]= {0, 20, 40, 60, 80, 100};/const float X_CENT_BINS[]= {0, 5, 10, 20, 30, 40, 50, 60, 70, 80};/' \
       -e 's|ConfigureOutputDirs("RandomCones", "auaujets/");|ConfigureOutputDirs("RandomCones", out_dir + "/");|' \
       -e 's|^    std::string pois_hist = "/sphenix/user/tmengel/UE-AuAu-PPG04/offline/plots/RandomCones/poisson.root";|    std::string pois_hist = pois_in.empty() ? CalcPois(input_file, vn_file) : pois_in;|' \
       -e "$addfmt" > Pois_repro.C

rm .pois_tmp.C

# CaloWindowHistos.C (state of 2025-02-13; figures of the preliminary note appendix): paths as arguments; the global and
# background passes switched on next to the two calo-window passes; .pdf and .C next to every .png. The macro writes
# figures with the label it had ("Internal").
addfmt_png='/SaveAs(.*\.png/{p;s/\.png/.pdf/;p;s/\.pdf/.C/}'
{ sed -n '1,166p' $O/CaloWindowHistos.C; cat blocks/calowindow_main.txt; sed -n '240,$p' $O/CaloWindowHistos.C; } \
 | sed -e "$addfmt_png" > CaloWindowHistos_repro.C
for m in PPG04_Plots PPG04_Plots_Window Pois CaloWindowHistos
do
    diff $O/$m.C ${m}_repro.C > diffs/${m}_repro.diff || true
done
echo "Wrote repro macros and diffs"
