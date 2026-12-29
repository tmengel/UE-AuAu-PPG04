// plot_diag_towers.C
// Diagnostic of the O+O simulation tower noise ( work package A, 2026-12-29 ): tower energy distribution of one
// layer in one centrality class, unit normalized, for O+O data and for HIJING O+O without pileup, with 220 kHz
// and with 400 kHz pileup. Input: the root files of macros/analysis/PPG04DiagTree.C ( h_tow_<layer>_<class> ).
// The distributions are rebinned to 20 MeV; the y axis is logarithmic because the positive tail spans decades.
// Output: plots/diag/diag_tower_e_<layer>_<class>.pdf

#ifndef _PLOT_DIAG_TOWERS_C_
#define _PLOT_DIAG_TOWERS_C_

#include "sphenix_plot.h"

#include <TCanvas.h>
#include <TFile.h>
#include <TH1D.h>

#include <iostream>
#include <string>
#include <vector>

int plot_diag_towers( const std::string & data_file   = "diagtree_oo_data.root",
                      const std::string & nopu_file   = "diagtree_oo_nopileup.root",
                      const std::string & k220_file   = "diagtree_oo_220khz.root",
                      const std::string & k400_file   = "diagtree_oo_400khz.root",
                      const std::string & layer       = "em",
                      const std::string & cls         = "c80_100",
                      const std::string & outdir      = "plots/diag" )
{
    PlotUtils::SetStyle();
    const std::vector< std::string > files = { data_file, nopu_file, k220_file, k400_file };
    const std::vector< std::string > names = { "Data", "HIJING, no pileup", "HIJING, 220 kHz pileup", "HIJING, 400 kHz pileup" };
    std::vector< TH1D * > hists;
    for ( unsigned int i = 0; i < files.size(); ++i )
    {
        auto * f = TFile::Open( files[ i ].c_str() );
        if ( !f || f -> IsZombie() )
        {
            std::cout << "plot_diag_towers - cannot open " << files[ i ] << std::endl;
            return 1;
        }
        auto * h = dynamic_cast< TH1D * >( f -> Get( Form( "h_tow_%s_%s", layer.c_str(), cls.c_str() ) ) );
        if ( !h ) { return 1; }
        h = static_cast< TH1D * >( h -> Clone( Form( "h_%u", i ) ) );
        h -> SetDirectory( nullptr );
        h -> Sumw2();
        h -> Rebin( 10 );
        h -> Scale( 1. / h -> Integral( 0, h -> GetNbinsX() + 1 ), "width" );
        PlotUtils::SetHistStyle( h, i, i > 0 );
        hists.push_back( h );
    }

    const bool is_em = ( layer == "em" );
    const double xmin = is_em ? -1.0 : -0.2;
    const double xmax = is_em ? 2.0 : 1.0;
    auto * c = new TCanvas( "c_diag_towers", "", 500, 500 );
    c -> SetLogy();
    auto * frame = c -> DrawFrame( xmin, 2e-5, xmax, 5e4 );
    frame -> SetTitle( ";Tower energy [GeV];Probability density [GeV^{-1}]" );
    frame -> GetXaxis() -> SetNdivisions( 505 );
    for ( unsigned int i = hists.size(); i > 0; --i )
    {
        hists[ i - 1 ] -> Draw( i == 1 ? "PE SAME" : "HIST SAME" );
    }
    const std::string layer_name = is_em ? "EMCal, 0.1 #times 0.1 towers" : ( layer == "ih" ? "IHCal towers" : "OHCal towers" );
    const std::string cls_name = ( cls == "c0_10" ) ? "0-10 %" : "80-100 %";
    PlotUtils::DrawLabel( PlotUtils::kInternal, { "O+O #sqrt{s_{NN}} = 200 GeV", layer_name + ", " + cls_name }, 0.20, 0.90, 0.038, 0.048 );
    auto * leg = PlotUtils::MakeLegend( 0.50, 0.58, 0.93, 0.76, 0.032 );
    leg -> AddEntry( hists[ 0 ], names[ 0 ].c_str(), "PE" );
    for ( unsigned int i = 1; i < hists.size(); ++i ) { leg -> AddEntry( hists[ i ], names[ i ].c_str(), "L" ); }
    leg -> Draw();
    c -> RedrawAxis();
    PlotUtils::Save( c, outdir + "/diag_tower_e_" + layer + "_" + cls + ".pdf" );
    return 0;
}

#endif
