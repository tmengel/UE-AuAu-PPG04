// plot_rc_syst_v5.C: as plot_rc_syst_v4.C for the rows of PPG04Syst_v3.C ( extended sample ): the centrality term is the
// mean of the two minimum-bias-efficiency variations in every class ( also 0-10 % ), and TOTAL lines ( R class lower upper )
// are printed for calib/paper/rc_syst_totals_v4.txt.
// plot_rc_syst_v5.C
// Relative systematic uncertainty of the random-cone width against centrality, by source, v2: reads the
// ROW lines of PPG04Syst_v2.C ( 10-cone histograms of hists_v002 plus tree-level moments ).
// v3: one scale uncertainty per layer ( values of the calorimeter calibration notes of December 2026 ).
//   energy scale: sum_L c_L eps_L with the layer coefficients c_L of the same file; eps_em, eps_ih, eps_oh;
//                 the two HCals fully correlated with each other ( same method and peak definition ) and
//                 uncorrelated with the EMCal: hypot( c_EM eps_em, c_IH eps_ih + c_OH eps_oh ).
//                 The fully uncorrelated combination is printed, not drawn.
//   centrality:   mean of the two columns c+ and c- of the row file ( 0-10 %: c+ only ); the row files of
//                 this version carry the minimum-bias efficiency variation there, not the one-percentile shift;
//   vertex:       |z| < 10 cm against 60 cm ( 99 % of the events have |z| < 30 cm, so the 30 cm variation
//                 does not test anything; it is printed );
//   masked:       cones without masked tower against all cones;
//   bunch class:  main bunches only against all selected bunches;
//   statistical:  one-cone-per-event uncertainty ( upper bound for the 10-cone sample ).
// v4: two more terms.
//   rho exclusion: half the difference of the width between an exclusion threshold of 5 and of 10 GeV for the
//                 jets whose towers are removed from the rho estimate ( default 7 GeV ), from the paired pass
//                 rhovar_v001 ( text output of PPG04RhoVar.C ). The UE payloads were not re-derived for the
//                 variations, so the term is an upper bound. Empty file name: no term.
//   pileup:       one-sided ( the width can only be lower ), constant, from the removal of the 10 % of the
//                 events with the largest MBD time spread and ZDC energy; 0 = no term. The total drawn is
//                 the lower-side total; the upper-side total ( without this term ) is printed.
// The largest run deviation is printed, not part of the total ( compatible with statistics ).
// Output: plots/rc/rc_syst_<tag>_r0X.pdf and SYST lines:
//   SYST <tag> R cent total scale edges vertex masked bunch stat rho pileup | total_up total_x scale_x | z30 run
#ifndef _PLOT_RC_SYST_V5_C_
#define _PLOT_RC_SYST_V5_C_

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

namespace RcSystV5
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
    // half the difference of the sigma ratios of omit2_excl5 and omit2_excl10, in percent, per 10 % class
    inline std::vector< double > ReadRhoVar( const std::string & file, const int radius )
    {
        std::vector< double > lo, hi, out;
        std::ifstream in( file );
        std::string line;
        bool block = false;
        while ( std::getline( in, line ) )
        {
            std::istringstream ss( line );
            std::string first;
            if ( !( ss >> first ) ) { continue; }
            if ( first.rfind( "h2_", 0 ) == 0 )
            {
                block = ( first == Form( "h2_rc_rho_r%02d", radius ) );
                continue;
            }
            if ( !block || line.find( "sigma ratio:" ) == std::string::npos ) { continue; }
            if ( first != "omit2_excl5" && first != "omit2_excl10" ) { continue; }
            std::string w;
            ss >> w >> w;
            auto & target = ( first == "omit2_excl5" ) ? lo : hi;
            while ( ss >> w ) { target.push_back( std::atof( w.substr( 0, w.find( "+-" ) ).c_str() ) ); }
        }
        for ( unsigned int i = 0; i < lo.size() && i < hi.size(); ++i ) { out.push_back( 50. * std::fabs( lo[ i ] - hi[ i ] ) ); }
        return out;
    }
    // columns: 0 sigma, 1 stat_hist, 2 z10, 3 clean, 4 c+1, 5 c-1, 6 sigma_tree, 7 stat_tree, 8 z30, 9 z30_err, 10 tz10,
    //          11 zpos, 12 zneg, 13 main, 14 main_err, 15 sec, 16 sec_err, 17 run, 18 c_em, 19 c_ih, 20 c_oh
}

int plot_rc_syst_v5( const std::string & syst_file = "syst.txt",
                     const std::string & tag = "final5_auau_data",
                     const std::string & system = "Au+Au #sqrt{s_{NN}} = 200 GeV",
                     const int radius = 4,
                     const double eps_em = 1.6,
                     const double eps_ih = 1.8,
                     const double eps_oh = 3.2,
                     const std::string & setlabel = "#rho method",
                     const std::string & rhovar_file = "",
                     const double pileup = 0. )
{
    PlotUtils::SetStyle();
    const auto syst = RcSystV5::Read( syst_file, 0.1 * radius );
    if ( syst.empty() )
    {
        std::cout << "plot_rc_syst_v5 - no rows for R = 0." << radius << " in " << syst_file << std::endl;
        return 1;
    }
    std::vector< std::string > names = { "Total", "Tower energy scale", "Centrality (MB efficiency)",
                                               "Vertex range", "Masked towers", "Bunch class", "Statistical" };
    const std::vector< double > rhovar = rhovar_file.empty() ? std::vector< double >() : RcSystV5::ReadRhoVar( rhovar_file, radius );
    if ( !rhovar_file.empty() && rhovar.size() < 8 )
    {
        std::cout << "plot_rc_syst_v5 - no rho variation for R = 0." << radius << " in " << rhovar_file << std::endl;
        return 1;
    }
    if ( !rhovar.empty() ) { names.push_back( "#rho exclusion threshold" ); }
    if ( pileup > 0 ) { names.push_back( "Pileup (lower side only)" ); }
    std::vector< TGraph * > graphs;
    for ( unsigned int i = 0; i < names.size(); ++i ) { graphs.push_back( new TGraph() ); }
    double ymax = 0;
    for ( const auto & row : syst )
    {
        const auto & s = row.second;
        const double scale = std::hypot( s[ 18 ] * eps_em, s[ 19 ] * eps_ih + s[ 20 ] * eps_oh );
        const double scale_x = std::sqrt( std::pow( s[ 18 ] * eps_em, 2 ) + std::pow( s[ 19 ] * eps_ih, 2 ) + std::pow( s[ 20 ] * eps_oh, 2 ) );
        const double edges = 0.5 * ( std::fabs( s[ 4 ] ) + std::fabs( s[ 5 ] ) );
        const double vertex = std::fabs( s[ 2 ] );
        const double masked = std::fabs( s[ 3 ] );
        const double bunch = std::fabs( s[ 13 ] );
        const double stat = s[ 7 ];
        const double rest0 = edges * edges + vertex * vertex + masked * masked + bunch * bunch + stat * stat;
        const unsigned int cls = row.first / 10;
        const double excl = ( cls < rhovar.size() ) ? rhovar[ cls ] : 0.;
        const double rest = rest0 + excl * excl;
        const double total_up = std::sqrt( scale * scale + rest );
        const double total = std::hypot( total_up, pileup );
        const double total_x = std::sqrt( scale_x * scale_x + rest + pileup * pileup );
        std::vector< double > values = { total, scale, edges, vertex, masked, bunch, stat };
        if ( !rhovar.empty() ) { values.push_back( excl ); }
        if ( pileup > 0 ) { values.push_back( pileup ); }
        std::cout << "SYST " << tag << " R=0." << radius << " " << row.first << "-" << row.first + 10;
        for ( unsigned int i = 0; i < values.size(); ++i )
        {
            graphs[ i ] -> SetPoint( graphs[ i ] -> GetN(), row.first + 5., values[ i ] );
            std::cout << Form( "  %.2f", values[ i ] );
        }
        std::cout << Form( "  |  %.2f  %.2f  %.2f  |  %.2f  %.2f", total_up, total_x, scale_x, std::fabs( s[ 8 ] ), s[ 17 ] ) << std::endl;
        std::cout << Form( "TOTAL 0.%d %d-%d %.2f %.2f", radius, row.first, row.first + 10, total, total_up ) << std::endl;
        ymax = std::max( ymax, total );
    }

    auto * c_syst = new TCanvas( "c_rc_syst_v3", "", 500, 500 );
    auto * frame = c_syst -> DrawFrame( 0, 0, 80, 2.9 * ymax );
    frame -> SetTitle( ";Centrality [%];Relative uncertainty of #sigma( #delta E_{T} ) [%]" );
    frame -> GetYaxis() -> SetTitleSize( 0.045 );
    auto * leg = PlotUtils::MakeLegend( 0.20, 0.47, 0.93, 0.68, 0.030 );
    leg -> SetNColumns( 2 );
    const std::vector< int > styles = { 1, 2, 7, 9, 3, 5, 6, 4, 8 };
    const std::vector< int > colors = { kBlack, kAzure + 2, kRed + 1, kGreen + 3, kViolet - 1, kOrange + 7, kGray + 2, kMagenta + 2, kCyan + 2 };
    const std::vector< int > markers = { 20, 21, 33, 34, 22, 24, 25, 23, 27 };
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
                                                  Form( "Scale: %.1f / %.1f / %.1f %% EM / IH / OH", eps_em, eps_ih, eps_oh ) } );
    gPad -> RedrawAxis();
    PlotUtils::Save( c_syst, Form( "plots/rc/rc_syst_%s_r%02d.pdf", tag.c_str(), radius ) );
    return 0;
}

#endif  // _PLOT_RC_SYST_V5_C_
