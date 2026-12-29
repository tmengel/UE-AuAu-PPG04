// plot_rc_syst_v2.C
// Relative systematic uncertainty of the random-cone width against centrality, by source, v2: reads the
// ROW lines of PPG04Syst_v2.C ( 10-cone histograms of hists_v002 plus tree-level moments ).
//   energy scale: sum_L c_L eps_L with the layer coefficients c_L of the same file; EMCal eps_em, inner
//                 and outer HCal eps_had each, the two HCals fully correlated with each other and
//                 uncorrelated with the EMCal: hypot( c_EM eps_em, ( c_IH + c_OH ) eps_had ).
//                 A second scale ( eps_had_x, cross-check ) is printed, not drawn.
//   class edges:  mean of |c+1| and |c-1| ( 0-10 %: c+1 only );
//   vertex:       |z| < 10 cm against 60 cm ( 99 % of the events have |z| < 30 cm, so the 30 cm variation
//                 does not test anything; it is printed );
//   masked:       cones without masked tower against all cones;
//   bunch class:  main bunches only against all selected bunches;
//   statistical:  one-cone-per-event uncertainty ( upper bound for the 10-cone sample ).
// The largest run deviation is printed, not part of the total ( compatible with statistics ).
// Output: plots/rc/rc_syst_<tag>_r0X.pdf and SYST lines:
//   SYST <tag> R cent total scale edges vertex masked bunch stat | total_x scale_x | z30 run
#ifndef _PLOT_RC_SYST_V2_C_
#define _PLOT_RC_SYST_V2_C_

#include "sphenix_plot.h"

#include <TCanvas.h>
#include <TGraph.h>
#include <TH1.h>
#include <TLegend.h>

#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <map>
#include <sstream>
#include <string>
#include <vector>

namespace RcSystV2
{
    // rows of one radius, keyed by the lower class edge; each row is the list of words after "ROW R cent"
    inline std::map< int, std::vector< double > > Read( const std::string & file, const double radius )
    {
        std::map< int, std::vector< double > > rows;
        std::ifstream in( file );
        std::string line;
        while ( std::getline( in, line ) )
        {
            std::istringstream ss( line );
            std::string key;
            double r = 0;
            std::string cent;
            if ( !( ss >> key >> r >> cent ) || key != "ROW" || std::fabs( r - radius ) > 0.01 ) { continue; }
            std::vector< double > words;
            std::string w;
            while ( ss >> w )
            {
                if ( w != "|" ) { words.push_back( std::atof( w.c_str() ) ); }
            }
            if ( words.size() >= 21 ) { rows[ std::atoi( cent.c_str() ) ] = words; }
        }
        return rows;
    }
    // columns: 0 sigma, 1 stat_hist, 2 z10, 3 clean, 4 c+1, 5 c-1, 6 sigma_tree, 7 stat_tree, 8 z30, 9 z30_err, 10 tz10,
    //          11 zpos, 12 zneg, 13 main, 14 main_err, 15 sec, 16 sec_err, 17 run, 18 c_em, 19 c_ih, 20 c_oh
}

int plot_rc_syst_v2( const std::string & syst_file = "syst.txt",
                     const std::string & tag = "final3_auau_data",
                     const std::string & system = "Au+Au #sqrt{s_{NN}} = 200 GeV",
                     const int radius = 4,
                     const double eps_em = 2.5,
                     const double eps_had = 2.0,
                     const double eps_had_x = 10.0,
                     const std::string & setlabel = "#rho method" )
{
    PlotUtils::SetStyle();
    const auto syst = RcSystV2::Read( syst_file, 0.1 * radius );
    if ( syst.empty() )
    {
        std::cout << "plot_rc_syst_v2 - no rows for R = 0." << radius << " in " << syst_file << std::endl;
        return 1;
    }
    const std::vector< std::string > names = { "Total", "Tower energy scale", "Centrality class edges",
                                               "Vertex range", "Masked towers", "Bunch class", "Statistical" };
    std::vector< TGraph * > graphs;
    for ( unsigned int i = 0; i < names.size(); ++i ) { graphs.push_back( new TGraph() ); }
    double ymax = 0;
    for ( const auto & row : syst )
    {
        const auto & s = row.second;
        const double scale = std::hypot( s[ 18 ] * eps_em, ( s[ 19 ] + s[ 20 ] ) * eps_had );
        const double scale_x = std::hypot( s[ 18 ] * eps_em, ( s[ 19 ] + s[ 20 ] ) * eps_had_x );
        const double edges = ( row.first > 0 ) ? 0.5 * ( std::fabs( s[ 4 ] ) + std::fabs( s[ 5 ] ) ) : std::fabs( s[ 4 ] );
        const double vertex = std::fabs( s[ 2 ] );
        const double masked = std::fabs( s[ 3 ] );
        const double bunch = std::fabs( s[ 13 ] );
        const double stat = s[ 7 ];
        const double rest = edges * edges + vertex * vertex + masked * masked + bunch * bunch + stat * stat;
        const double total = std::sqrt( scale * scale + rest );
        const double total_x = std::sqrt( scale_x * scale_x + rest );
        const std::vector< double > values = { total, scale, edges, vertex, masked, bunch, stat };
        std::cout << "SYST " << tag << " R=0." << radius << " " << row.first << "-" << row.first + 10;
        for ( unsigned int i = 0; i < values.size(); ++i )
        {
            graphs[ i ] -> SetPoint( graphs[ i ] -> GetN(), row.first + 5., values[ i ] );
            std::cout << Form( "  %.2f", values[ i ] );
        }
        std::cout << Form( "  |  %.2f  %.2f  |  %.2f  %.2f", total_x, scale_x, std::fabs( s[ 8 ] ), s[ 17 ] ) << std::endl;
        ymax = std::max( ymax, total );
    }

    auto * c_syst = new TCanvas( "c_rc_syst_v2", "", 500, 500 );
    auto * frame = c_syst -> DrawFrame( 0, 0, 80, 2.6 * ymax );
    frame -> SetTitle( ";Centrality [%];Relative uncertainty of #sigma( #delta E_{T} ) [%]" );
    frame -> GetYaxis() -> SetTitleSize( 0.045 );
    auto * leg = PlotUtils::MakeLegend( 0.20, 0.50, 0.93, 0.68, 0.032 );
    leg -> SetNColumns( 2 );
    const std::vector< int > styles = { 1, 2, 7, 9, 3, 5, 6 };
    const std::vector< int > colors = { kBlack, kAzure + 2, kRed + 1, kGreen + 3, kViolet - 1, kOrange + 7, kGray + 2 };
    const std::vector< int > markers = { 20, 21, 33, 34, 22, 24, 25 };
    for ( unsigned int i = 0; i < graphs.size(); ++i )
    {
        graphs[ i ] -> SetLineColor( colors[ i ] );
        graphs[ i ] -> SetMarkerColor( colors[ i ] );
        graphs[ i ] -> SetMarkerStyle( markers[ i ] );
        graphs[ i ] -> SetMarkerSize( markers[ i ] == 33 ? 1.4 : 1.0 );
        graphs[ i ] -> SetLineStyle( styles[ i ] );
        graphs[ i ] -> SetLineWidth( i == 0 ? 3 : 2 );
        graphs[ i ] -> Draw( "LP SAME" );
        leg -> AddEntry( graphs[ i ], names[ i ].c_str(), "lp" );
    }
    leg -> Draw();
    PlotUtils::DrawLabel( PlotUtils::kInternal, { system, Form( "Random cones R = 0.%d, ", radius ) + setlabel,
                                                  Form( "Scale: %.1f %% EMCal, %.1f %% HCal", eps_em, eps_had ) } );
    gPad -> RedrawAxis();
    PlotUtils::Save( c_syst, Form( "plots/rc/rc_syst_%s_r%02d.pdf", tag.c_str(), radius ) );
    return 0;
}

#endif  // _PLOT_RC_SYST_V2_C_
