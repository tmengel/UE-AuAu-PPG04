// plot_window_k_syst_v2.C
// v2: central k is the fit to the quadratic-mean window width with logarithmic weights ( KW lines of
// plot_window_k_v3.C ); adds the fit-weight term | k( statistical weights ) - k( logarithmic weights ) |.
// The other differences are those of PPG04Syst_v2.C ( mean width, statistical weights ) applied unchanged.
// Uncertainty of the window exponent k against centrality, by source, from the KROW and ROW lines of
// PPG04Syst_v2.C ( absolute uncertainty of k ).
//   fit range:    largest change of k among the fits with nm >= 9, nm <= 64 and square windows only;
//   vertex:       |z| < 10 cm against 60 cm;
//   class edges:  mean of |c+1| and |c-1| ( 0-10 %: c+1 only );
//   energy scale: first-order estimate from the change of the layer coefficients of the cones with the
//                 area, d k = sum_L eps_L d c_L / d ln A between R = 0.2 and 0.6 ( a common scale of all
//                 layers does not change k ); HCals fully correlated, uncorrelated with the EMCal.
//   The statistical uncertainty of the fit is below 1e-4 and not drawn.
// Output: plots/window/window_k_syst_<tag>.pdf and KSYST lines: cent k total range vertex edges scale.
#ifndef _PLOT_WINDOW_K_SYST_V2_C_
#define _PLOT_WINDOW_K_SYST_V2_C_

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

int plot_window_k_syst_v2( const std::string & syst_file = "syst.txt",
                           const std::string & kw_file = "kw.txt",
                        const std::string & tag = "final3_auau_data",
                        const std::string & system = "Au+Au #sqrt{s_{NN}} = 200 GeV",
                        const double eps_em = 2.5,
                        const double eps_had = 2.0,
                        const std::string & setlabel = "#rho method" )
{
    PlotUtils::SetStyle();
    std::map< int, std::vector< double > > krows;
    std::map< int, double > c_em_small;
    std::map< int, double > c_em_large;
    std::map< int, std::pair< double, double > > kw;   // k( quadratic, statistical ), k( quadratic, logarithmic )
    std::ifstream inkw( kw_file );
    for ( std::string l; std::getline( inkw, l ); )
    {
        std::istringstream ss( l );
        std::vector< std::string > w;
        for ( std::string x; ss >> x; ) { w.push_back( x ); }
        if ( w.size() < 15 || w[ 0 ] != "KW" || w[ 2 ] != "rho" ) { continue; }
        kw[ std::atoi( w[ 3 ].c_str() ) ] = { std::atof( w[ 11 ].c_str() ), std::atof( w[ 14 ].c_str() ) };
    }
    std::ifstream in( syst_file );
    std::string line;
    while ( std::getline( in, line ) )
    {
        std::istringstream ss( line );
        std::string key;
        ss >> key;
        if ( key == "KROW" )
        {
            std::string cent;
            ss >> cent;
            std::vector< double > words;
            for ( double v = 0; ss >> v; ) { words.push_back( v ); }
            if ( words.size() >= 8 ) { krows[ std::atoi( cent.c_str() ) ] = words; }
        }
        else if ( key == "ROW" )
        {
            double r = 0;
            std::string cent;
            ss >> r >> cent;
            std::vector< double > words;
            for ( std::string w; ss >> w; )
            {
                if ( w != "|" ) { words.push_back( std::atof( w.c_str() ) ); }
            }
            if ( words.size() < 21 ) { continue; }
            if ( std::fabs( r - 0.2 ) < 0.01 ) { c_em_small[ std::atoi( cent.c_str() ) ] = words[ 18 ]; }
            if ( std::fabs( r - 0.6 ) < 0.01 ) { c_em_large[ std::atoi( cent.c_str() ) ] = words[ 18 ]; }
        }
    }
    if ( krows.empty() )
    {
        std::cout << "plot_window_k_syst - no KROW lines in " << syst_file << std::endl;
        return 1;
    }
    const std::vector< std::string > names = { "Total", "Fit range", "Vertex range", "Centrality class edges", "Tower energy scale", "Fit weights" };
    std::vector< TGraph * > graphs;
    for ( unsigned int i = 0; i < names.size(); ++i ) { graphs.push_back( new TGraph() ); }
    double ymax = 0;
    for ( const auto & row : krows )
    {
        const auto & s = row.second;   // 0 k, 1 stat, 2 nm>=9, 3 nm<=64, 4 square, 5 z10, 6 c+1, 7 c-1
        const double range = std::max( std::fabs( s[ 2 ] ), std::max( std::fabs( s[ 3 ] ), std::fabs( s[ 4 ] ) ) );
        const double vertex = std::fabs( s[ 5 ] );
        const double edges = ( row.first > 0 ) ? 0.5 * ( std::fabs( s[ 6 ] ) + std::fabs( s[ 7 ] ) ) : std::fabs( s[ 6 ] );
        double scale = 0;
        if ( c_em_small.count( row.first ) && c_em_large.count( row.first ) )
        {
            // sum_L c_L = 1: the change of the HCal coefficients is minus that of the EMCal
            scale = std::fabs( c_em_large[ row.first ] - c_em_small[ row.first ] ) / std::log( 9. ) * std::hypot( eps_em, eps_had ) / 100.;
        }
        const double weights = kw.count( row.first ) ? std::fabs( kw[ row.first ].first - kw[ row.first ].second ) : 0.;
        const double k_central = kw.count( row.first ) ? kw[ row.first ].second : s[ 0 ];
        const double total = std::sqrt( range * range + vertex * vertex + edges * edges + scale * scale + weights * weights + s[ 1 ] * s[ 1 ] );
        const std::vector< double > values = { total, range, vertex, edges, scale, weights };
        std::cout << "KSYST " << tag << " " << row.first << "-" << row.first + 10 << Form( "  k %.4f", k_central );
        for ( unsigned int i = 0; i < values.size(); ++i )
        {
            graphs[ i ] -> SetPoint( graphs[ i ] -> GetN(), row.first + 5., values[ i ] );
            std::cout << Form( "  %.4f", values[ i ] );
        }
        std::cout << Form( "  | nm>=9 %+.4f nm<=64 %+.4f square %+.4f", s[ 2 ], s[ 3 ], s[ 4 ] ) << std::endl;
        ymax = std::max( ymax, total );
    }
    auto * c_syst = new TCanvas( "c_window_k_syst", "", 500, 500 );
    auto * frame = c_syst -> DrawFrame( 0, 0, 80, 2.6 * ymax );
    frame -> SetTitle( ";Centrality [%];Uncertainty of the exponent k" );
    auto * leg = PlotUtils::MakeLegend( 0.20, 0.50, 0.93, 0.68, 0.032 );
    leg -> SetNColumns( 2 );
    const std::vector< int > styles = { 1, 2, 9, 7, 3, 5 };
    for ( unsigned int i = 0; i < graphs.size(); ++i )
    {
        graphs[ i ] -> SetLineColor( PlotUtils::Color( i ) );
        graphs[ i ] -> SetMarkerColor( PlotUtils::Color( i ) );
        graphs[ i ] -> SetMarkerStyle( PlotUtils::Marker( i ) );
        graphs[ i ] -> SetMarkerSize( PlotUtils::Marker( i ) == 33 ? 1.4 : 1.0 );
        graphs[ i ] -> SetLineStyle( styles[ i ] );
        graphs[ i ] -> SetLineWidth( i == 0 ? 3 : 2 );
        graphs[ i ] -> Draw( "LP SAME" );
        leg -> AddEntry( graphs[ i ], names[ i ].c_str(), "lp" );
    }
    leg -> Draw();
    PlotUtils::DrawLabel( PlotUtils::kInternal, { system, "Calorimeter windows, " + setlabel,
                                                  Form( "Scale: %.1f %% EMCal, %.1f %% HCal", eps_em, eps_had ) } );
    gPad -> RedrawAxis();
    PlotUtils::Save( c_syst, Form( "plots/window/window_k_syst_%s.pdf", tag.c_str() ) );
    return 0;
}

#endif  // _PLOT_WINDOW_K_SYST_V2_C_
