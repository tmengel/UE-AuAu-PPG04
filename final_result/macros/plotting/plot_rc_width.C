// plot_rc_width.C
// Width of the random-cone delta E_T against centrality for one cone radius, from the output of
// macros/analysis/PPG04Hists.C ( one file or the hadd of a block ).
//   closed markers: cones in the events ( multiplicity rho, tower rho, iterative )
//   open markers:   shuffled cones of the iterative set ( same number of towers per layer, drawn at
//                   random over the acceptance ): no correlation between the towers of a cone
//   lines:          sqrt( sum_L N_L sigma_L^2 ) from the single-tower widths of the iterative set
//                   ( uncorrelated towers, fixed N ) and the preliminary form sqrt( N ( sigma^2 + mu^2 ) )
//                   on the raw three-layer tower ( Poisson N ), both without flow terms.
//                   Where the event-plane profiles exist ( Au+Au ): fixed-N form plus the v2 term
//                   2 f(R)^2 ( sum_L N_L <E_T cos 2( phi - Psi )>_L / Res )^2, f(R) = 2 J1( 2R ) / ( 2R ) the
//                   average of cos 2 dphi over the cone, Res the full sEPD resolution from the S-N
//                   sub-events; v2 and Res are taken per centrality interval ( no v2 fluctuations ).
// The width is the standard deviation of the distribution in the centrality interval; the predictions
// are computed per 1 % bin and their variances averaged with the event weights.
// Output: plots/rc/rc_width_<tag>_r0X_<zclass>.pdf
#ifndef _PLOT_RC_WIDTH_C_
#define _PLOT_RC_WIDTH_C_

#include "sphenix_plot.h"

#include <TFile.h>
#include <TGraphErrors.h>
#include <TH1.h>
#include <TH2.h>
#include <TMath.h>
#include <TProfile.h>

#include <cmath>
#include <iostream>
#include <string>
#include <vector>

namespace RcWidth
{
    // event-plane resolution for chi = v sqrt( 2 M ) and the full-event resolution from < cos n( Psi_S - Psi_N ) >
    inline double Resolution( const double chi )
    {
        const double x = chi * chi / 2.;
        return std::sqrt( TMath::Pi() ) / 2. * chi * std::exp( -x ) * ( TMath::BesselI0( x ) + TMath::BesselI1( x ) );
    }
    inline double FullResolution( const double sub_cos )
    {
        if ( sub_cos <= 0 ) { return 0; }
        const double target = std::sqrt( sub_cos );
        double lo = 0;
        double hi = 5;
        for ( int i = 0; i < 60; ++i )
        {
            const double mid = 0.5 * ( lo + hi );
            ( Resolution( mid ) < target ? lo : hi ) = mid;
        }
        return Resolution( std::sqrt( 2. ) * lo );
    }
}

int plot_rc_width( const std::string & infile = "ppg04hists.root",
                   const std::string & tag = "auau_data",
                   const std::string & system = "Au+Au #sqrt{s_{NN}} = 200 GeV",
                   const int radius = 4,
                   const int cent_step = 10,
                   const int cent_max = 80,
                   const bool simulation = false,
                   const std::string & zclass = "z60" )
{
    PlotUtils::SetStyle();
    auto * f = TFile::Open( infile.c_str() );
    if ( !f || f -> IsZombie() )
    {
        std::cout << "plot_rc_width - cannot open " << infile << std::endl;
        return 1;
    }
    auto * dir = f -> GetDirectory( zclass.c_str() );
    if ( !dir )
    {
        std::cout << "plot_rc_width - no directory " << zclass << std::endl;
        return 1;
    }
    const std::string r = Form( "r%02d", radius );
    const std::vector< std::string > layers = { "em", "ih", "oh" };
    auto * h_cent = dynamic_cast< TH1 * >( dir -> Get( "h_cent" ) );

    // width of a 2D histogram ( centrality, value ) in centrality intervals
    auto width_graph = [ & ]( const std::string & name ) -> TGraphErrors *
    {
        auto * h2 = dynamic_cast< TH2 * >( dir -> Get( name.c_str() ) );
        if ( !h2 )
        {
            std::cout << "plot_rc_width - missing " << name << std::endl;
            return nullptr;
        }
        auto * g = new TGraphErrors();
        for ( int c = 0; c < cent_max; c += cent_step )
        {
            auto * proj = h2 -> ProjectionY( "proj", c + 1, c + cent_step );
            if ( proj -> GetEntries() > 20 )
            {
                const int i = g -> GetN();
                g -> SetPoint( i, c + 0.5 * cent_step, proj -> GetStdDev() );
                g -> SetPointError( i, 0, proj -> GetStdDevError() );
            }
            delete proj;
        }
        return g;
    };

    // predictions per 1 % bin, variances averaged over the interval
    auto prediction = [ & ]( const bool poisson ) -> TGraph *
    {
        auto * g = new TGraph();
        for ( int c = 0; c < cent_max; c += cent_step )
        {
            double sum_w = 0;
            double sum_var = 0;
            for ( int bin = c + 1; bin <= c + cent_step; ++bin )
            {
                const double w = h_cent -> GetBinContent( bin );
                if ( w <= 0 ) { continue; }
                double var = 0;
                if ( poisson )
                {
                    auto * p_tow = dynamic_cast< TProfile * >( dir -> Get( "p_tow_raw_sum" ) );
                    auto * p_n = dynamic_cast< TProfile * >( dir -> Get( ( "p_rc_ntow_" + r + "_sum" ).c_str() ) );
                    const double mu = p_tow -> GetBinContent( bin );
                    const double sigma = p_tow -> GetBinError( bin );
                    var = p_n -> GetBinContent( bin ) * ( sigma * sigma + mu * mu );
                }
                else
                {
                    for ( const auto & l : layers )
                    {
                        auto * p_tow = dynamic_cast< TProfile * >( dir -> Get( ( "p_tow_sub1_" + l ).c_str() ) );
                        auto * p_n = dynamic_cast< TProfile * >( dir -> Get( ( "p_rc_ntow_" + r + "_" + l ).c_str() ) );
                        const double sigma = p_tow -> GetBinError( bin );
                        var += p_n -> GetBinContent( bin ) * sigma * sigma;
                    }
                }
                sum_w += w;
                sum_var += w * var;
            }
            if ( sum_w > 0 )
            {
                g -> SetPoint( g -> GetN(), c + 0.5 * cent_step, std::sqrt( sum_var / sum_w ) );
            }
        }
        return g;
    };

    // fixed-N form plus the v2 term ( only where the event-plane profiles exist )
    auto * p_epres = dynamic_cast< TProfile * >( dir -> Get( "p_epres_n2" ) );
    auto flow_prediction = [ & ]( TGraph * g_base ) -> TGraph *
    {
        auto * g = new TGraph();
        const double radius_value = 0.1 * radius;
        const double form = 2. * TMath::BesselJ1( 2. * radius_value ) / ( 2. * radius_value );
        for ( int i = 0; i < g_base -> GetN(); ++i )
        {
            const int c = static_cast< int >( g_base -> GetPointX( i ) - 0.5 * cent_step + 0.5 );
            double sum_w = 0;
            double sum_cos = 0;
            for ( int bin = c + 1; bin <= c + cent_step; ++bin )
            {
                sum_w += p_epres -> GetBinEntries( bin );
                sum_cos += p_epres -> GetBinEntries( bin ) * p_epres -> GetBinContent( bin );
            }
            const double res = ( sum_w > 0 ) ? RcWidth::FullResolution( sum_cos / sum_w ) : 0;
            if ( res < 0.15 ) { continue; }
            double amplitude = 0;
            for ( const auto & l : layers )
            {
                auto * p_cos = dynamic_cast< TProfile * >( dir -> Get( ( "p_etcos_raw_" + l + "_n2" ).c_str() ) );
                auto * p_n = dynamic_cast< TProfile * >( dir -> Get( ( "p_rc_ntow_" + r + "_" + l ).c_str() ) );
                double w = 0;
                double mean_cos = 0;
                double mean_n = 0;
                for ( int bin = c + 1; bin <= c + cent_step; ++bin )
                {
                    w += h_cent -> GetBinContent( bin );
                    mean_cos += h_cent -> GetBinContent( bin ) * p_cos -> GetBinContent( bin );
                    mean_n += h_cent -> GetBinContent( bin ) * p_n -> GetBinContent( bin );
                }
                if ( w > 0 ) { amplitude += ( mean_n / w ) * ( mean_cos / w ) / res; }
            }
            const double base = g_base -> GetPointY( i );
            g -> SetPoint( g -> GetN(), g_base -> GetPointX( i ), std::sqrt( base * base + 2. * form * form * amplitude * amplitude ) );
        }
        return g;
    };

    struct Series
    {
        std::string name;
        std::string label;
        unsigned int color;
        Style_t marker;
    };
    const std::vector< Series > series = {
        { "h2_rc_mult_" + r, "#Sigma E_{T} - #rho_{M} N", 0, 20 },
        { "h2_rc_rho_" + r, "Tower #rho subtraction", 1, 21 },
        { "h2_rc_sub1_" + r, "Iterative subtraction", 2, 33 },
        { "h2_rcshuf_sub1_" + r, "Iterative, shuffled towers", 2, 27 },
    };

    auto * c_width = new TCanvas( "c_rc_width", "", 500, 500 );
    std::vector< TGraphErrors * > graphs;
    double ymax = 0;
    for ( const auto & s : series )
    {
        auto * g = width_graph( s.name );
        graphs.push_back( g );
        if ( !g ) { continue; }
        for ( int i = 0; i < g -> GetN(); ++i ) { ymax = std::max( ymax, g -> GetPointY( i ) ); }
        g -> SetMarkerStyle( s.marker );
        g -> SetMarkerColor( PlotUtils::Color( s.color ) );
        g -> SetLineColor( PlotUtils::Color( s.color ) );
        if ( s.marker == 33 || s.marker == 27 ) { g -> SetMarkerSize( 1.7 ); }
    }
    auto * frame = c_width -> DrawFrame( 0, 0, cent_max, 2.3 * ymax );
    frame -> SetTitle( ";Centrality [%];#sigma( #delta E_{T} ) [GeV]" );
    auto * g_fixed = prediction( false );
    auto * g_poisson = prediction( true );
    g_fixed -> SetLineColor( PlotUtils::Color( 2 ) );
    g_fixed -> SetLineStyle( 2 );
    g_fixed -> SetLineWidth( 2 );
    g_poisson -> SetLineColor( kGray + 2 );
    g_poisson -> SetLineStyle( 7 );
    g_poisson -> SetLineWidth( 2 );
    g_poisson -> Draw( "L SAME" );
    g_fixed -> Draw( "L SAME" );
    TGraph * g_flow = ( p_epres && dir -> Get( "p_etcos_raw_em_n2" ) ) ? flow_prediction( g_fixed ) : nullptr;
    if ( g_flow )
    {
        g_flow -> SetLineColor( PlotUtils::Color( 3 ) );
        g_flow -> SetLineStyle( 1 );
        g_flow -> SetLineWidth( 2 );
        g_flow -> Draw( "L SAME" );
    }
    auto * leg = PlotUtils::MakeLegend( 0.47, 0.47, 0.93, 0.72, 0.030 );
    for ( unsigned int i = 0; i < series.size(); ++i )
    {
        if ( !graphs[ i ] ) { continue; }
        graphs[ i ] -> Draw( "P SAME" );
        leg -> AddEntry( graphs[ i ], series[ i ].label.c_str(), "p" );
    }
    leg -> AddEntry( g_fixed, "#sqrt{#Sigma_{L} N_{L} #sigma_{L}^{2}} (iterative)", "l" );
    if ( g_flow ) { leg -> AddEntry( g_flow, "same + v_{2} term", "l" ); }
    leg -> AddEntry( g_poisson, "#sqrt{N ( #sigma^{2} + #mu^{2} )} (raw)", "l" );
    leg -> Draw();
    PlotUtils::DrawLabel( simulation ? PlotUtils::kSimulation : PlotUtils::kInternal,
                          { system, Form( "Random cones R = 0.%d, |z_{vtx}| < %s cm", radius, zclass.substr( 1 ).c_str() ) } );
    gPad -> RedrawAxis();
    PlotUtils::Save( c_width, Form( "plots/rc/rc_width_%s_%s_%s.pdf", tag.c_str(), r.c_str(), zclass.c_str() ) );

    for ( unsigned int i = 0; i < series.size(); ++i )
    {
        if ( !graphs[ i ] ) { continue; }
        std::cout << series[ i ].name;
        for ( int j = 0; j < graphs[ i ] -> GetN(); ++j ) { std::cout << Form( "  %.3f", graphs[ i ] -> GetPointY( j ) ); }
        std::cout << std::endl;
    }
    std::cout << "fixed-N prediction";
    for ( int j = 0; j < g_fixed -> GetN(); ++j ) { std::cout << Form( "  %.3f", g_fixed -> GetPointY( j ) ); }
    std::cout << std::endl << "poisson prediction";
    for ( int j = 0; j < g_poisson -> GetN(); ++j ) { std::cout << Form( "  %.3f", g_poisson -> GetPointY( j ) ); }
    std::cout << std::endl;
    if ( g_flow )
    {
        std::cout << "fixed-N + v2 term";
        for ( int j = 0; j < g_flow -> GetN(); ++j ) { std::cout << Form( "  %.3f", g_flow -> GetPointY( j ) ); }
        std::cout << std::endl;
    }
    return 0;
}

#endif  // _PLOT_RC_WIDTH_C_
