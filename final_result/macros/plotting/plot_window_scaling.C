// plot_window_scaling.C
// Calorimeter-window scaling from the output of macros/analysis/PPG04Hists.C ( one file or the hadd of
// a block ): mean per-event standard deviation of the n x m window E_T ( three-layer sum, all window
// positions of the event ) against the window area n m in towers, in four centrality intervals, with
// the power law  sigma( n x m ) = sigma_1 ( n m )^k  fitted to all sizes. k = 0.5 for uncorrelated
// towers; k > 0.5 measures the tower-to-tower correlation within an event.
// Notes: for the raw set the per-event sigma contains the eta dependence of the tower E_T and the
// flow modulation; the iterative set ( default ) has the eta dependence removed. The points of one
// centrality interval come from the same events and are correlated, so the fit chi2 is not a
// goodness-of-fit measure; the errors on k are statistical and too small.
// Output: plots/window/window_scaling_<tag>_<set>_<zclass>.pdf
#ifndef _PLOT_WINDOW_SCALING_C_
#define _PLOT_WINDOW_SCALING_C_

#include "sphenix_plot.h"

#include <TF1.h>
#include <TFile.h>
#include <TGraphErrors.h>
#include <TH1.h>
#include <TH2.h>

#include <cmath>
#include <iostream>
#include <string>
#include <utility>
#include <vector>

int plot_window_scaling( const std::string & infile = "ppg04hists.root",
                         const std::string & tag = "auau_data",
                         const std::string & system = "Au+Au #sqrt{s_{NN}} = 200 GeV",
                         const std::string & set = "sub1",
                         const bool simulation = false,
                         const std::string & zclass = "z60" )
{
    PlotUtils::SetStyle();
    auto * f = TFile::Open( infile.c_str() );
    if ( !f || f -> IsZombie() )
    {
        std::cout << "plot_window_scaling - cannot open " << infile << std::endl;
        return 1;
    }
    auto * dir = f -> GetDirectory( zclass.c_str() );
    if ( !dir )
    {
        std::cout << "plot_window_scaling - no directory " << zclass << std::endl;
        return 1;
    }
    const std::vector< std::pair< int, int > > windows = {
        { 1, 1 }, { 2, 2 }, { 3, 3 }, { 3, 4 }, { 4, 4 }, { 5, 5 }, { 5, 6 }, { 6, 6 }, { 7, 7 }, { 7, 8 },
        { 8, 8 }, { 9, 9 }, { 9, 10 }, { 10, 10 }, { 11, 11 }, { 11, 12 }, { 12, 12 } };
    const std::vector< std::pair< int, int > > classes = { { 0, 10 }, { 20, 30 }, { 40, 50 }, { 60, 70 } };

    auto * c_scaling = new TCanvas( "c_window_scaling", "", 500, 500 );
    c_scaling -> SetLogx();
    c_scaling -> SetLogy();
    std::vector< TGraphErrors * > graphs;
    std::vector< TF1 * > fits;
    double ymin = 1e9;
    double ymax = 0;
    for ( unsigned int ic = 0; ic < classes.size(); ++ic )
    {
        auto * g = new TGraphErrors();
        for ( const auto & w : windows )
        {
            const std::string name = Form( "h2_winsig_%s_%dx%d", set.c_str(), w.first, w.second );
            auto * h2 = dynamic_cast< TH2 * >( dir -> Get( name.c_str() ) );
            if ( !h2 )
            {
                std::cout << "plot_window_scaling - missing " << name << std::endl;
                return 1;
            }
            auto * proj = h2 -> ProjectionY( "proj", classes[ ic ].first + 1, classes[ ic ].second );
            if ( proj -> GetEntries() > 20 )
            {
                const int i = g -> GetN();
                g -> SetPoint( i, w.first * w.second, proj -> GetMean() );
                g -> SetPointError( i, 0, proj -> GetMeanError() );
                ymin = std::min( ymin, proj -> GetMean() );
                ymax = std::max( ymax, proj -> GetMean() );
            }
            delete proj;
        }
        g -> SetMarkerStyle( PlotUtils::Marker( ic ) );
        g -> SetMarkerColor( PlotUtils::Color( ic ) );
        g -> SetLineColor( PlotUtils::Color( ic ) );
        if ( PlotUtils::Marker( ic ) == 33 ) { g -> SetMarkerSize( 1.7 ); }
        auto * fit = new TF1( Form( "f_power_%u", ic ), "[0] * pow( x, [1] )", 0.8, 200 );
        fit -> SetParameters( g -> GetN() > 0 ? g -> GetPointY( 0 ) : 1., 0.5 );
        fit -> SetLineColor( PlotUtils::Color( ic ) );
        fit -> SetLineWidth( 1 );
        if ( g -> GetN() > 2 ) { g -> Fit( fit, "QN0" ); }
        graphs.push_back( g );
        fits.push_back( fit );
    }
    if ( ymax <= 0 )
    {
        std::cout << "plot_window_scaling - no entries" << std::endl;
        return 1;
    }
    auto * frame = c_scaling -> DrawFrame( 0.7, 0.5 * ymin, 250, 60 * ymax );
    frame -> SetTitle( ";Window area n #times m [towers];#LT #sigma^{n#timesm} #GT [GeV]" );
    auto * leg = PlotUtils::MakeLegend( 0.20, 0.52, 0.65, 0.68, 0.030 );
    for ( unsigned int ic = 0; ic < classes.size(); ++ic )
    {
        if ( graphs[ ic ] -> GetN() == 0 ) { continue; }
        fits[ ic ] -> Draw( "SAME" );
        graphs[ ic ] -> Draw( "P SAME" );
        leg -> AddEntry( graphs[ ic ], Form( "%d-%d%%: k = %.3f", classes[ ic ].first, classes[ ic ].second, fits[ ic ] -> GetParameter( 1 ) ), "p" );
        std::cout << Form( "%s %d-%d%%: sigma_1 = %.4f +- %.4f, k = %.4f +- %.4f, sigma( 1x1 ) = %.4f, sigma( 7x8 ) = %.4f",
                           set.c_str(), classes[ ic ].first, classes[ ic ].second,
                           fits[ ic ] -> GetParameter( 0 ), fits[ ic ] -> GetParError( 0 ),
                           fits[ ic ] -> GetParameter( 1 ), fits[ ic ] -> GetParError( 1 ),
                           graphs[ ic ] -> Eval( 1 ), graphs[ ic ] -> Eval( 56 ) ) << std::endl;
    }
    leg -> Draw();
    PlotUtils::DrawLabel( simulation ? PlotUtils::kSimulation : PlotUtils::kInternal,
                          { system, Form( "Calorimeter windows, |z_{vtx}| < %s cm", zclass.substr( 1 ).c_str() ),
                            Form( "Tower set: %s, lines: #sigma_{1} (n m)^{k}", set.c_str() ) } );
    gPad -> RedrawAxis();
    PlotUtils::Save( c_scaling, Form( "plots/window/window_scaling_%s_%s_%s.pdf", tag.c_str(), set.c_str(), zclass.c_str() ) );
    return 0;
}

#endif  // _PLOT_WINDOW_SCALING_C_
