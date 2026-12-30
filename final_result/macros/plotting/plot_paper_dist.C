// plot_paper_dist.C
// Paper figure: delta E_T distributions of random cones ( default rho set ) in four centrality classes, Au+Au in
// the left panel and O+O in the right one. Markers only: no functional form is drawn ( the paper claims none; the
// description by cumulants has its own figure, plot_paper_gammacum.C ).
// Layout choices: only bins with at least k_min_counts cones are drawn and the axis ranges follow from them, so
// the frame has no empty decades; the upper edge is set so that the label ( right ) and the legend of the classes
// ( left, Au+Au panel only ) sit above the tails.
// Inputs: the two merged files of the histogram pass ( corrected classes ).
// Output: plots/paper/paper_dist_<tag>.pdf
#ifndef _PLOT_PAPER_DIST_C_
#define _PLOT_PAPER_DIST_C_

#include "paper_plot.h"

#include <TFile.h>
#include <TH2.h>

#include <cmath>
#include <iostream>

namespace PaperDist
{
    const double k_min_counts = 10.;

    // upper edge of a log frame so that the top fraction f of the frame is above the level c
    inline double LogTop( const double ymin, const double c, const double f )
    {
        return std::pow( 10., ( std::log10( c ) - f * std::log10( ymin ) ) / ( 1. - f ) );
    }
}

int plot_paper_dist( const std::string & auau_file = "auau_data.root",
                     const std::string & oo_file = "oo_data.root",
                     const std::string & tag = "p1",
                     const int radius = 4,
                     const std::string & set = "rho",
                     const std::string & zclass = "z60" )
{
    const std::vector< std::string > files = { auau_file, oo_file };
    const std::vector< std::string > keys = { "auau", "oo" };
    const std::vector< std::string > systems = { "Au+Au #sqrt{s_{NN}} = 200 GeV", "O+O #sqrt{s_{NN}} = 200 GeV" };
    const std::vector< std::pair< int, int > > classes = { { 0, 10 }, { 20, 30 }, { 40, 50 }, { 60, 70 } };
    const int rebin = 4;
    const std::string r = Form( "r%02d", radius );

    auto panels = PaperPlot::MakePanels( "c_paper_dist" );
    for ( int s = 0; s < 2; ++s )
    {
        auto * f = TFile::Open( files[ s ].c_str() );
        if ( !f || f -> IsZombie() )
        {
            std::cout << "plot_paper_dist - cannot open " << files[ s ] << std::endl;
            return 1;
        }
        auto * h2 = dynamic_cast< TH2 * >( f -> Get( ( zclass + "/h2_rc_" + set + "_" + r ).c_str() ) );
        if ( !h2 )
        {
            std::cout << "plot_paper_dist - missing h2_rc_" << set << "_" << r << std::endl;
            return 1;
        }
        std::vector< TH1 * > hists;
        double xmin = 0;
        double xmax = 0;
        double ymin = 1;
        for ( unsigned int i = 0; i < classes.size(); ++i )
        {
            auto * h = h2 -> ProjectionY( Form( "h_dist_%d_%u", s, i ), classes[ i ].first + 1, classes[ i ].second );
            h -> Rebin( rebin );
            h -> Sumw2();
            const double count = h -> Integral();
            const double width = h -> GetBinWidth( 1 );
            std::cout << Form( "DIST %s %s %d-%d%%  sigma %.3f", keys[ s ].c_str(), r.c_str(), classes[ i ].first, classes[ i ].second,
                               h -> GetStdDev() )
                      << std::endl;
            // bins below the display threshold are removed, then to densities
            for ( int j = 1; j <= h -> GetNbinsX(); ++j )
            {
                if ( h -> GetBinContent( j ) >= PaperDist::k_min_counts )
                {
                    xmin = std::min( xmin, h -> GetBinLowEdge( j ) );
                    xmax = std::max( xmax, h -> GetBinLowEdge( j + 1 ) );
                }
                else
                {
                    h -> SetBinContent( j, 0 );
                    h -> SetBinError( j, 0 );
                }
            }
            const double scale = 1.0 / ( count * width );
            h -> Scale( scale );
            ymin = std::min( ymin, 0.4 * PaperDist::k_min_counts * scale );
            hists.push_back( h );
        }
        const double pad_x = 0.04 * ( xmax - xmin );
        xmin -= pad_x;
        xmax += pad_x;
        // the label ( three lines, right ) has to clear every point right of NDC 0.42, the legend ( four rows, left, Au+Au only )
        // every point left of it
        const double x_split = xmin + ( 0.42 - 0.17 ) / 0.80 * ( xmax - xmin );
        double clear_left = 0;
        double clear_right = 0;
        for ( auto * h : hists )
        {
            for ( int j = 1; j <= h -> GetNbinsX(); ++j )
            {
                if ( h -> GetBinCenter( j ) < x_split ) { clear_left = std::max( clear_left, h -> GetBinContent( j ) ); }
                else { clear_right = std::max( clear_right, h -> GetBinContent( j ) ); }
            }
        }
        const double ymax = std::max( PaperDist::LogTop( ymin, 1.5 * clear_right, 0.31 ), PaperDist::LogTop( ymin, 1.5 * clear_left, s == 0 ? 0.38 : 0.06 ) );

        auto * pad = panels.main[ s ];
        pad -> SetLogy();
        PaperPlot::Frame( pad, xmin, ymin, xmax, ymax, ";#deltaE_{T} [GeV];Probability density [GeV^{-1}]" );
        auto * leg = PaperPlot::Legend( pad, 0.185, 0.925, 0.40, 4 );
        leg -> SetMargin( 0.18 );
        for ( unsigned int i = 0; i < classes.size(); ++i )
        {
            auto * h = hists[ i ];
            h -> SetMarkerStyle( PlotUtils::Marker( i ) );
            h -> SetMarkerSize( PlotUtils::Marker( i ) == 33 ? 1.3 : 0.9 );
            h -> SetMarkerColor( PlotUtils::Color( i ) );
            h -> SetLineColor( PlotUtils::Color( i ) );
            h -> SetLineWidth( 1 );
            h -> Draw( "PE X0 SAME" );
            leg -> AddEntry( h, Form( "%d#minus%d%%", classes[ i ].first, classes[ i ].second ), "p" );
        }
        if ( s == 0 ) { leg -> Draw(); }
        PaperPlot::Label( pad, { systems[ s ], Form( "Random cones, R = 0.%d", radius ) }, false, 0.94, 0.925, true );
    }
    gSystem -> Exec( "mkdir -p plots/paper" );
    PaperPlot::Save( panels, Form( "plots/paper/paper_dist_%s.pdf", tag.c_str() ) );
    return 0;
}

#endif  // _PLOT_PAPER_DIST_C_
