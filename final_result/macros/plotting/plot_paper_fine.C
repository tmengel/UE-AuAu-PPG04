// plot_paper_fine.C
// Paper figures in 1 % centrality bins ( the histogram pass fills every cone histogram per percentile, so no
// reprocessing is needed ): 
//   paper_sigma_<tag>.pdf    sigma( delta E_T ) of the default ( rho ) set against centrality, R = 0.2 ... 0.6
//   paper_var_mu_<tag>.pdf   variance against the mean cone E_T before subtraction, both systems and HIJING in one
//                            frame, and the ratio to the line s^2 + kappa < E_T > fitted to the O+O data
//   paper_methods_<tag>.pdf  sigma of the background estimates and their ratio to the default
// With 80 to 90 points per series the data are small markers; the statistical uncertainty per percentile
// ( 0.1-0.3 % from the point-to-point scatter ) is far below the marker size and is not drawn. The systematic
// uncertainty exists in 10 % classes ( calib/paper/rc_syst_totals_v*.txt ); it is interpolated linearly between
// the class centers and drawn as a band.
// Inputs: merged files of the histogram pass ( data and weighted HIJING, both systems ), the systematics file.
// Run from the project root. Lines starting with FINE hold the printed numbers.
#ifndef _PLOT_PAPER_FINE_C_
#define _PLOT_PAPER_FINE_C_

#include "paper_plot.h"

#include <TF1.h>
#include <TFile.h>
#include <TGraphErrors.h>
#include <TH2.h>
#include <TLine.h>

#include <cmath>
#include <iostream>
#include <string>
#include <vector>

namespace PaperFine
{
    // sigma per percentile, x at the bin center; stops at max_cent
    inline TGraphErrors * Width( TFile * f, const std::string & name, const int max_cent )
    {
        auto * h2 = dynamic_cast< TH2 * >( f -> Get( ( "z60/" + name ).c_str() ) );
        if ( !h2 ) { return nullptr; }
        auto * g = new TGraphErrors();
        for ( int c = 0; c < max_cent; ++c )
        {
            auto * h = h2 -> ProjectionY( "h_fine_tmp", c + 1, c + 1 );
            if ( h -> GetEntries() > 1000 ) { g -> AddPoint( c + 0.5, h -> GetStdDev() ); }
            delete h;
        }
        return g;
    }

    // variance against the mean raw cone E_T per percentile
    inline TGraphErrors * VarMu( TFile * f, const std::string & set, const int radius, const int max_cent )
    {
        auto * h2 = dynamic_cast< TH2 * >( f -> Get( Form( "z60/h2_rc_%s_r%02d", set.c_str(), radius ) ) );
        auto * h2_raw = dynamic_cast< TH2 * >( f -> Get( Form( "z60/h2_rc_raw_r%02d", radius ) ) );
        if ( !h2 || !h2_raw ) { return nullptr; }
        auto * g = new TGraphErrors();
        for ( int c = 0; c < max_cent; ++c )
        {
            auto * h = h2 -> ProjectionY( "h_fine_var", c + 1, c + 1 );
            auto * h_raw = h2_raw -> ProjectionY( "h_fine_mu", c + 1, c + 1 );
            if ( h -> GetEntries() > 1000 ) { g -> AddPoint( h_raw -> GetMean(), h -> GetStdDev() * h -> GetStdDev() ); }
            delete h;
            delete h_raw;
        }
        return g;
    }

    // relative systematic uncertainty [%] at centrality x from the 10 % class values
    inline double Syst( const std::vector< std::pair< double, double > > & s, const double x, const bool upper )
    {
        if ( s.empty() ) { return 0; }
        const double t = ( x - 5. ) / 10.;
        const int n = s.size();
        const int i = std::max( 0, std::min( n - 2, static_cast< int >( std::floor( t ) ) ) );
        const double w = std::max( 0., std::min( 1., t - i ) );
        const double a = upper ? s[ i ].second : s[ i ].first;
        const double b = upper ? s[ std::min( n - 1, i + 1 ) ].second : s[ std::min( n - 1, i + 1 ) ].first;
        return a + w * ( b - a );
    }

    inline TGraphAsymmErrors * SystBand( TGraph * g, const std::vector< std::pair< double, double > > & s, const bool unity = false )
    {
        auto * band = new TGraphAsymmErrors();
        for ( int i = 0; i < g -> GetN(); ++i )
        {
            const double x = g -> GetPointX( i );
            const double y = unity ? 1. : g -> GetPointY( i );
            band -> SetPoint( i, x, y );
            band -> SetPointError( i, 0, 0, 0.01 * Syst( s, x, false ) * y, 0.01 * Syst( s, x, true ) * y );
        }
        return band;
    }

    inline void Small( TGraph * g, const unsigned int i, const double size = 0.55 )
    {
        PaperPlot::StyleData( g, i, size );
        g -> SetMarkerStyle( 20 );
        g -> SetMarkerSize( size );
    }
}

int plot_paper_fine( const std::string & auau_data = "auau_data.root",
                     const std::string & oo_data = "oo_data.root",
                     const std::string & auau_sim = "auau_sim_hijing.root",
                     const std::string & oo_sim = "oo_sim_nopileup.root",
                     const std::string & syst_file = "calib/paper/rc_syst_totals_v3.txt",
                     const std::string & tag = "p3",
                     const int radius = 4 )
{
    const std::vector< std::string > names = { auau_data, oo_data, auau_sim, oo_sim };
    std::vector< TFile * > files;
    for ( const auto & n : names )
    {
        auto * f = TFile::Open( n.c_str() );
        if ( !f || f -> IsZombie() )
        {
            std::cout << "plot_paper_fine - cannot open " << n << std::endl;
            return 1;
        }
        files.push_back( f );
    }
    const std::vector< std::string > keys = { "auau", "oo" };
    const std::vector< std::string > systems = { "Au+Au #sqrt{s_{NN}} = 200 GeV", "O+O #sqrt{s_{NN}} = 200 GeV" };
    const int k_max = 80;
    gSystem -> Exec( "mkdir -p plots/paper" );

    // ---- sigma against centrality, all radii
    {
        const std::vector< double > ymax = { 11.5, 3.1 };
        auto panels = PaperPlot::MakePanels( "c_paper_sigma_fine" );
        for ( int s = 0; s < 2; ++s )
        {
            auto * pad = panels.main[ s ];
            PaperPlot::Frame( pad, 0, 0, k_max, ymax[ s ], ";Centrality [%];#sigma(#deltaE_{T}) [GeV]" );
            auto * leg = PaperPlot::Legend( pad, 0.70, 0.69, 0.95, 5 );
            for ( int rad = 6; rad >= 2; --rad )
            {
                auto * g = PaperFine::Width( files[ s ], Form( "h2_rc_rho_r%02d", rad ), k_max );
                if ( !g ) { return 1; }
                auto * band = PaperFine::SystBand( g, PaperPlot::ReadSyst( syst_file, keys[ s ], rad ) );
                band -> SetFillColorAlpha( PlotUtils::Color( rad - 2 ), 0.30 );
                band -> SetLineWidth( 0 );
                band -> Draw( "E3 SAME" );
                PaperFine::Small( g, rad - 2 );
                g -> Draw( "PX SAME" );
                leg -> AddEntry( g, Form( "R = 0.%d", rad ), "p" );
                std::cout << "FINE sigma " << keys[ s ] << " R = 0." << rad << ":";
                for ( int i = 0; i < g -> GetN(); i += ( i < 10 ? 1 : 10 ) ) { std::cout << Form( " %.0f%%: %.3f", g -> GetPointX( i ) - 0.5, g -> GetPointY( i ) ); }
                std::cout << std::endl;
            }
            if ( s == 0 ) { leg -> Draw(); }
            PaperPlot::Label( pad, { systems[ s ], "Random cones, 1 % classes" }, false, 0.93, 0.925, true );
        }
        PaperPlot::Save( panels, Form( "plots/paper/paper_sigma_%s.pdf", tag.c_str() ) );
    }

    // ---- variance against the mean cone energy
    {
        const std::vector< std::string > labels = { "Au+Au data", "O+O data", "HIJING Au+Au", "HIJING O+O" };
        const std::vector< unsigned int > colors = { 0, 1, 0, 1 };
        std::vector< TGraphErrors * > graphs;
        double xmin = 1e9;
        double xmax = 0;
        double ymin = 1e9;
        double ymax = 0;
        for ( unsigned int i = 0; i < 4; ++i )
        {
            auto * g = PaperFine::VarMu( files[ i ], "rho", radius, 90 );
            if ( !g ) { return 1; }
            graphs.push_back( g );
            for ( int j = 0; j < g -> GetN(); ++j )
            {
                xmin = std::min( xmin, g -> GetPointX( j ) );
                xmax = std::max( xmax, g -> GetPointX( j ) );
                ymin = std::min( ymin, g -> GetPointY( j ) );
                ymax = std::max( ymax, g -> GetPointY( j ) );
            }
            // 1 % relative weights: the statistical uncertainty is far smaller than the deviations from the form
            for ( int j = 0; j < g -> GetN(); ++j ) { g -> SetPointError( j, 0, 0.01 * g -> GetPointY( j ) ); }
            TF1 lin( "f_fine_lin", "[0]*[0]+[1]*x", 0, 1e3 );
            lin.SetParameters( 1.0, 0.5 );
            g -> Fit( &lin, "QN" );
            TF1 quad( "f_fine_quad", "[0]*[0]+[1]*x+[2]*x*x", 0, 1e3 );
            quad.SetParameters( 1.0, 0.5, 0. );
            g -> Fit( &quad, "QN" );
            std::cout << Form( "FINE varmu R = 0.%d %-13s linear: s %.3f kappa %.3f | quadratic: s %.3f kappa %.3f lambda %.5f",
                               radius, labels[ i ].c_str(), std::fabs( lin.GetParameter( 0 ) ), lin.GetParameter( 1 ),
                               std::fabs( quad.GetParameter( 0 ) ), quad.GetParameter( 1 ), quad.GetParameter( 2 ) ) << std::endl;
            for ( int j = 0; j < g -> GetN(); ++j ) { g -> SetPointError( j, 0, 0 ); }
        }
        auto * line = new TF1( "f_fine_oo", "[0]*[0]+[1]*x", xmin * 0.6, xmax * 1.6 );
        line -> SetParameters( 1.0, 0.5 );
        for ( int j = 0; j < graphs[ 1 ] -> GetN(); ++j ) { graphs[ 1 ] -> SetPointError( j, 0, 0.01 * graphs[ 1 ] -> GetPointY( j ) ); }
        graphs[ 1 ] -> Fit( line, "QN" );
        for ( int j = 0; j < graphs[ 1 ] -> GetN(); ++j ) { graphs[ 1 ] -> SetPointError( j, 0, 0 ); }
        line -> SetLineColor( kGray + 2 );
        line -> SetLineStyle( 2 );
        line -> SetLineWidth( 3 );
        line -> SetNpx( 1000 );
        xmin *= 0.6;
        xmax *= 1.6;

        auto panels = PaperPlot::MakePanels( "c_paper_var_mu_fine" );
        const std::string xtitle = "#LTE_{T}^{cone}#GT [GeV]";
        auto * pad = panels.main[ 0 ];
        pad -> SetLogx();
        pad -> SetLogy();
        PaperPlot::Frame( pad, xmin, ymin * 0.14, xmax, ymax * 3.3, ";" + xtitle + ";#sigma^{2}(#deltaE_{T}) [GeV^{2}]" );
        line -> Draw( "SAME" );
        PaperPlot::Line( graphs[ 2 ], PlotUtils::Color( colors[ 2 ] ), 1 );
        PaperPlot::Line( graphs[ 3 ], PlotUtils::Color( colors[ 3 ] ), 1 );
        for ( unsigned int i = 0; i < 2; ++i )
        {
            PaperFine::Small( graphs[ i ], colors[ i ], 0.7 );
            graphs[ i ] -> Draw( "PX SAME" );
        }
        auto * leg = PaperPlot::Legend( pad, 0.53, 0.515, 0.95, 5 );
        for ( unsigned int i = 0; i < 4; ++i ) { leg -> AddEntry( graphs[ i ], labels[ i ].c_str(), i < 2 ? "p" : "l" ); }
        leg -> AddEntry( line, "Fit to O+O data", "l" );
        leg -> Draw();
        PaperPlot::Label( pad, { "Au+Au, O+O #sqrt{s_{NN}} = 200 GeV", Form( "Random cones, R = 0.%d", radius ) } );

        auto * rpad = panels.main[ 1 ];
        rpad -> SetLogx();
        PaperPlot::Frame( rpad, xmin, 0.6, xmax, 2.3, ";" + xtitle + ";Ratio to fit" );
        auto * unity = new TLine( xmin, 1, xmax, 1 );
        unity -> SetLineStyle( 2 );
        unity -> SetLineColor( kGray + 2 );
        unity -> SetLineWidth( 3 );
        unity -> Draw();
        for ( const unsigned int i : { 2u, 3u, 0u, 1u } )
        {
            auto * g_ratio = dynamic_cast< TGraph * >( graphs[ i ] -> Clone() );
            for ( int j = 0; j < g_ratio -> GetN(); ++j ) { g_ratio -> SetPointY( j, g_ratio -> GetPointY( j ) / line -> Eval( g_ratio -> GetPointX( j ) ) ); }
            g_ratio -> Draw( i < 2 ? "PX SAME" : "L SAME" );
        }
        PaperPlot::Label( rpad, { "1 % centrality classes, 0-90 %" }, false, 0.93, 0.925, true );
        PaperPlot::Save( panels, Form( "plots/paper/paper_var_mu_%s.pdf", tag.c_str() ) );
    }

    // ---- methods
    {
        struct Method { std::string set; std::string label; unsigned int style; };
        const std::vector< std::vector< Method > > methods = {
            { { "rho", "#rho, flow modulation", 0 }, { "rhonf", "#rho", 1 }, { "sub1", "Iterative", 2 },
              { "sub1fl", "Iterative, flow modulation", 3 }, { "mult", "Multiplicity", 4 } },
            { { "rho", "#rho", 1 }, { "sub1", "Iterative", 2 }, { "mult", "Multiplicity", 4 } } };
        const std::vector< double > ymax = { 8.4, 2.25 };
        const std::string r = Form( "r%02d", radius );
        auto panels = PaperPlot::MakePanels( "c_paper_methods_fine", true );
        std::vector< TGraphErrors * > legend_graphs;
        for ( int s = 0; s < 2; ++s )
        {
            const auto syst = PaperPlot::ReadSyst( syst_file, keys[ s ], radius );
            std::vector< TGraphErrors * > graphs;
            for ( const auto & m : methods[ s ] )
            {
                auto * g = PaperFine::Width( files[ s ], "h2_rc_" + m.set + "_" + r, k_max );
                if ( !g ) { return 1; }
                graphs.push_back( g );
            }
            auto * pad = panels.main[ s ];
            PaperPlot::Frame( pad, 0, 0, k_max, ymax[ s ], ";Centrality [%];#sigma(#deltaE_{T}) [GeV]", 1 );
            auto * band = PaperFine::SystBand( graphs[ 0 ], syst );
            band -> SetFillColorAlpha( PlotUtils::Color( methods[ s ][ 0 ].style ), 0.30 );
            band -> SetLineWidth( 0 );
            band -> Draw( "E3 SAME" );
            for ( unsigned int i = methods[ s ].size(); i-- > 0; )
            {
                PaperPlot::Line( graphs[ i ], PlotUtils::Color( methods[ s ][ i ].style ), 1 );
                graphs[ i ] -> SetLineWidth( 2 );
            }
            if ( s == 0 ) { legend_graphs = graphs; }
            else
            {
                auto * leg = PaperPlot::Legend( pad, 0.24, 0.385, 0.90, 5 );
                for ( unsigned int i = 0; i < legend_graphs.size(); ++i ) { leg -> AddEntry( legend_graphs[ i ], methods[ 0 ][ i ].label.c_str(), "l" ); }
                leg -> Draw();
            }
            PaperPlot::Label( pad, { systems[ s ], Form( "Random cones, R = 0.%d", radius ) }, false, 0.93, 0.925, true );

            auto * rpad = panels.ratio[ s ];
            PaperPlot::Frame( rpad, 0, 0.90, k_max, 1.26, ";Centrality [%];Ratio to default", 2 );
            auto * uband = PaperFine::SystBand( graphs[ 0 ], syst, true );
            uband -> SetFillColorAlpha( kGray + 1, 0.45 );
            uband -> SetLineWidth( 0 );
            uband -> Draw( "E3 SAME" );
            auto * unity = new TLine( 0, 1, k_max, 1 );
            unity -> SetLineStyle( 2 );
            unity -> SetLineColor( kGray + 2 );
            unity -> Draw();
            for ( unsigned int i = 1; i < methods[ s ].size(); ++i )
            {
                auto * g_ratio = new TGraph();
                for ( int j = 0; j < graphs[ i ] -> GetN(); ++j ) { g_ratio -> AddPoint( graphs[ i ] -> GetPointX( j ), graphs[ i ] -> GetPointY( j ) / graphs[ 0 ] -> GetPointY( j ) ); }
                PaperPlot::Line( g_ratio, PlotUtils::Color( methods[ s ][ i ].style ), 1 );
                g_ratio -> SetLineWidth( 2 );
                std::cout << "FINE " << keys[ s ] << " " << methods[ s ][ i ].set << " / default:";
                for ( int j = 0; j < g_ratio -> GetN(); j += 5 ) { std::cout << Form( " %.3f", g_ratio -> GetPointY( j ) ); }
                std::cout << std::endl;
            }
        }
        PaperPlot::Save( panels, Form( "plots/paper/paper_methods_%s.pdf", tag.c_str() ) );
    }
    return 0;
}

#endif  // _PLOT_PAPER_FINE_C_
