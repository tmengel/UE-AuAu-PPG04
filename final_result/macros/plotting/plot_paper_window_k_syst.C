// plot_paper_window_k_syst.C
// Paper figure: absolute uncertainty of the window exponent k by source against centrality, Au+Au in the left
// panel and O+O in the right one. Numbers and combination as plot_window_k_syst_v2.C ( KROW and ROW lines of
// PPG04Syst_v2.C, KW lines of plot_window_k_v3.C ); drawn as lines on a logarithmic axis because the terms span
// two decades. A term that is zero at the printed precision is drawn at the lower edge of the frame.
// Output: plots/paper/paper_window_k_syst_<tag>.pdf and "PKSYST" lines.
#ifndef _PLOT_PAPER_WINDOW_K_SYST_C_
#define _PLOT_PAPER_WINDOW_K_SYST_C_

#include "paper_plot.h"

#include <cmath>
#include <cstdlib>
#include <iostream>

namespace PaperWindowKSyst
{
    // graphs: 0 total, 1 fit range, 2 fit weights, 3 class edges, 4 vertex range, 5 energy scale
    inline std::vector< TGraph * > Read( const std::string & syst_file, const std::string & kw_file, const double eps_em,
                                         const double eps_had, const std::string & key, const double floor )
    {
        std::map< int, std::vector< double > > krows;
        std::map< int, double > c_em_small;
        std::map< int, double > c_em_large;
        std::map< int, std::pair< double, double > > kw;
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
        for ( std::string line; std::getline( in, line ); )
        {
            std::istringstream ss( line );
            std::string first;
            ss >> first;
            if ( first == "KROW" )
            {
                std::string cent;
                ss >> cent;
                std::vector< double > words;
                for ( double v = 0; ss >> v; ) { words.push_back( v ); }
                if ( words.size() >= 8 ) { krows[ std::atoi( cent.c_str() ) ] = words; }
            }
            else if ( first == "ROW" )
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
        std::vector< TGraph * > graphs;
        if ( krows.empty() ) { return graphs; }
        for ( int i = 0; i < 6; ++i ) { graphs.push_back( new TGraph() ); }
        for ( const auto & row : krows )
        {
            const auto & s = row.second;   // 0 k, 1 stat, 2 nm>=9, 3 nm<=64, 4 square, 5 z10, 6 c+1, 7 c-1
            const double range = std::max( std::fabs( s[ 2 ] ), std::max( std::fabs( s[ 3 ] ), std::fabs( s[ 4 ] ) ) );
            const double vertex = std::fabs( s[ 5 ] );
            const double edges = ( row.first > 0 ) ? 0.5 * ( std::fabs( s[ 6 ] ) + std::fabs( s[ 7 ] ) ) : std::fabs( s[ 6 ] );
            double scale = 0;
            if ( c_em_small.count( row.first ) && c_em_large.count( row.first ) )
            {
                scale = std::fabs( c_em_large[ row.first ] - c_em_small[ row.first ] ) / std::log( 9. ) * std::hypot( eps_em, eps_had ) / 100.;
            }
            const double weights = kw.count( row.first ) ? std::fabs( kw[ row.first ].first - kw[ row.first ].second ) : 0.;
            const double total = std::sqrt( range * range + vertex * vertex + edges * edges + scale * scale + weights * weights + s[ 1 ] * s[ 1 ] );
            const std::vector< double > values = { total, range, weights, edges, vertex, scale };
            std::cout << "PKSYST " << key << " " << row.first << "-" << row.first + 10;
            for ( unsigned int i = 0; i < values.size(); ++i )
            {
                graphs[ i ] -> SetPoint( graphs[ i ] -> GetN(), row.first + 5., std::max( values[ i ], floor ) );
                std::cout << Form( "  %.4f", values[ i ] );
            }
            std::cout << std::endl;
        }
        return graphs;
    }
}  // namespace PaperWindowKSyst

int plot_paper_window_k_syst( const std::string & auau_rows = "rows_auau.txt",
                              const std::string & oo_rows = "rows_oo.txt",
                              const std::string & auau_kw = "kw_auau.out",
                              const std::string & oo_kw = "kw_oo.out",
                              const std::string & tag = "p1",
                              const double eps_em_auau = 1.6,
                              const double eps_em_oo = 1.7,
                              const double eps_had = 3.2 )
{
    const std::vector< std::string > rows = { auau_rows, oo_rows };
    const std::vector< std::string > kws = { auau_kw, oo_kw };
    const std::vector< std::string > keys = { "auau", "oo" };
    const std::vector< double > eps_em = { eps_em_auau, eps_em_oo };
    const std::vector< std::string > systems = { "Au+Au #sqrt{s_{NN}} = 200 GeV", "O+O #sqrt{s_{NN}} = 200 GeV" };
    const std::vector< std::string > names = { "Total", "Fit range", "Fit weights", "Centrality", "Vertex range", "Energy scale" };
    const std::vector< int > styles = { 1, 2, 7, 9, 3, 5 };
    const std::vector< int > colors = { kBlack, kAzure + 6, kOrange + 7, kRed + 1, kGreen + 3, kViolet - 1 };
    const double ymin = 5e-5;
    const double ymax = 2.;

    auto panels = PaperPlot::MakePanels( "c_paper_window_k_syst" );
    for ( int s = 0; s < 2; ++s )
    {
        auto graphs = PaperWindowKSyst::Read( rows[ s ], kws[ s ], eps_em[ s ], eps_had, keys[ s ], ymin );
        if ( graphs.empty() )
        {
            std::cout << "plot_paper_window_k_syst - no KROW lines in " << rows[ s ] << std::endl;
            return 1;
        }
        auto * pad = panels.main[ s ];
        pad -> SetLogy();
        PaperPlot::Frame( pad, 0, ymin, 80, ymax, ";Centrality [%];Uncertainty of k" );
        for ( int i = 5; i >= 0; --i )
        {
            PaperPlot::Line( graphs[ i ], colors[ i ], styles[ i ] );
            if ( i == 0 ) { graphs[ i ] -> SetLineWidth( 6 ); }
        }
        // the fit range carries nearly all of the total: redrawn dashed on top of the thick total line
        graphs[ 1 ] -> Draw( "L SAME" );
        const double y_leg = PaperPlot::Label( pad, { systems[ s ] } ) - 0.01;
        // one legend for both panels: four entries in the left panel, two in the right one
        auto * leg = PaperPlot::Legend( pad, 0.20, y_leg, 0.96, s == 0 ? 2 : 1, 2 );
        for ( unsigned int i = ( s == 0 ? 0 : 4 ); i < ( s == 0 ? 4u : 6u ); ++i ) { leg -> AddEntry( graphs[ i ], names[ i ].c_str(), "l" ); }
        leg -> Draw();
    }
    gSystem -> Exec( "mkdir -p plots/paper" );
    PaperPlot::Save( panels, Form( "plots/paper/paper_window_k_syst_%s.pdf", tag.c_str() ) );
    return 0;
}

#endif  // _PLOT_PAPER_WINDOW_K_SYST_C_
