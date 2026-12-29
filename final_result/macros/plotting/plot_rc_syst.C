// plot_rc_syst.C
// Relative systematic uncertainties of the random-cone width against centrality, one figure per system and R.
// Inputs are the text outputs of two analysis macros ( lines starting with ROW ):
//   syst_file   PPG04Syst.C      ROW R cent sigma stat[%] z10[%] clean[%] c+1[%] c-1[%] runmax[%] ...
//   layer_file  PPG04LayerCov.C  ROW R cent n sigma c_em c_ih c_oh ...   ( c_L = Cov( E_L, E_cone ) / Var( E_cone ) )
// Sources: tower energy scale = quadrature of c_em * eps_em and ( c_ih + c_oh ) * eps_had ( the two hadronic
// calorimeters taken as fully correlated, the EMCal as independent of them ); centrality class edges = mean of the
// absolute changes for edges shifted by +1 and -1 percentile; vertex = |z| < 10 cm against |z| < 60 cm; masked
// towers = clean cones against all cones; statistical. Total = quadrature sum. eps_em and eps_had are placeholders
// until the per-layer scale uncertainties are fixed, so they are arguments.
// Output: plots/rc/rc_syst_<tag>_r0X.pdf, and the values on lines starting with SYST.
#ifndef _PLOT_RC_SYST_C_
#define _PLOT_RC_SYST_C_

#include "sphenix_plot.h"

#include <TGraph.h>

#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <map>
#include <sstream>
#include <string>
#include <vector>

namespace RcSyst
{
    // rows of one radius, keyed by the lower class edge; each row is the list of words after "ROW R cent"
    inline std::map< int, std::vector< std::string > > Read( const std::string & file, const double radius )
    {
        std::map< int, std::vector< std::string > > rows;
        std::ifstream in( file );
        std::string line;
        while ( std::getline( in, line ) )
        {
            std::istringstream ss( line );
            std::string key;
            double r = 0;
            std::string cent;
            if ( !( ss >> key >> r >> cent ) || key != "ROW" || std::fabs( r - radius ) > 0.01 ) { continue; }
            std::vector< std::string > words;
            std::string w;
            while ( ss >> w ) { words.push_back( w ); }
            rows[ std::atoi( cent.c_str() ) ] = words;
        }
        return rows;
    }

    inline double Abs( const std::string & word )
    {
        return ( word == "-" ) ? -1. : std::fabs( std::atof( word.c_str() ) );
    }
}

int plot_rc_syst( const std::string & syst_file = "syst.txt",
                  const std::string & layer_file = "layer.txt",
                  const std::string & tag = "final_auau_data",
                  const std::string & system = "Au+Au #sqrt{s_{NN}} = 200 GeV",
                  const int radius = 4,
                  const double eps_em = 3.0,
                  const double eps_had = 10.0,
                  const std::string & setlabel = "#rho subtraction" )
{
    PlotUtils::SetStyle();
    const auto syst = RcSyst::Read( syst_file, 0.1 * radius );
    const auto layer = RcSyst::Read( layer_file, 0.1 * radius );
    if ( syst.empty() || layer.empty() )
    {
        std::cout << "plot_rc_syst - no rows for R = 0." << radius << " in " << syst_file << " or " << layer_file << std::endl;
        return 1;
    }
    const std::vector< std::string > names = { "Total", "Tower energy scale", "Centrality class edges",
                                               "Vertex range", "Masked towers", "Statistical" };
    std::vector< TGraph * > graphs;
    for ( unsigned int i = 0; i < names.size(); ++i ) { graphs.push_back( new TGraph() ); }
    double ymax = 0;
    for ( const auto & row : syst )
    {
        const auto it = layer.find( row.first );
        if ( it == layer.end() ) { continue; }
        const auto & s = row.second;
        const auto & l = it -> second;
        const double scale = std::hypot( std::atof( l[ 2 ].c_str() ) * eps_em,
                                         ( std::atof( l[ 3 ].c_str() ) + std::atof( l[ 4 ].c_str() ) ) * eps_had );
        const double up = RcSyst::Abs( s[ 4 ] );
        const double down = RcSyst::Abs( s[ 5 ] );
        const double edges = ( up >= 0 && down >= 0 ) ? 0.5 * ( up + down ) : std::max( up, down );
        const double vertex = RcSyst::Abs( s[ 2 ] );
        const double masked = RcSyst::Abs( s[ 3 ] );
        const double stat = RcSyst::Abs( s[ 1 ] );
        const double total = std::sqrt( scale * scale + edges * edges + vertex * vertex + masked * masked + stat * stat );
        const std::vector< double > values = { total, scale, edges, vertex, masked, stat };
        std::cout << "SYST " << tag << " R=0." << radius << " " << row.first << "-" << row.first + 10;
        for ( unsigned int i = 0; i < values.size(); ++i )
        {
            graphs[ i ] -> SetPoint( graphs[ i ] -> GetN(), row.first + 5., values[ i ] );
            std::cout << Form( "  %.2f", values[ i ] );
        }
        std::cout << std::endl;
        ymax = std::max( ymax, total );
    }

    auto * c_syst = new TCanvas( "c_rc_syst", "", 500, 500 );
    auto * frame = c_syst -> DrawFrame( 0, 0, 80, 2.4 * ymax );
    frame -> SetTitle( ";Centrality [%];Relative uncertainty of #sigma( #delta E_{T} ) [%]" );
    frame -> GetYaxis() -> SetTitleSize( 0.045 );
    auto * leg = PlotUtils::MakeLegend( 0.20, 0.53, 0.93, 0.68, 0.032 );
    leg -> SetNColumns( 2 );
    const std::vector< int > styles = { 1, 2, 7, 9, 3, 5 };
    for ( unsigned int i = 0; i < graphs.size(); ++i )
    {
        graphs[ i ] -> SetLineColor( PlotUtils::Color( i ) );
        graphs[ i ] -> SetMarkerColor( PlotUtils::Color( i ) );
        graphs[ i ] -> SetMarkerStyle( PlotUtils::Marker( i < 5 ? i : 5 ) );
        graphs[ i ] -> SetMarkerSize( 1.0 );
        graphs[ i ] -> SetLineStyle( styles[ i ] );
        graphs[ i ] -> SetLineWidth( i == 0 ? 3 : 2 );
        graphs[ i ] -> Draw( "LP SAME" );
        leg -> AddEntry( graphs[ i ], names[ i ].c_str(), "lp" );
    }
    leg -> Draw();
    PlotUtils::DrawLabel( PlotUtils::kInternal, { system, Form( "Random cones R = 0.%d, ", radius ) + setlabel,
                                                  Form( "Scale: %.0f %% EMCal, %.0f %% HCal", eps_em, eps_had ) } );
    gPad -> RedrawAxis();
    PlotUtils::Save( c_syst, Form( "plots/rc/rc_syst_%s_r%02d.pdf", tag.c_str(), radius ) );
    return 0;
}

#endif  // _PLOT_RC_SYST_C_
