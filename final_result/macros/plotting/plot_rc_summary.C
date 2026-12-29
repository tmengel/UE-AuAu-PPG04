// plot_rc_summary.C
// Summary figures of the random-cone width against centrality, from the output of the histogram pass
// ( macros/analysis/PPG04Hists*.C, one merged file ). They carry the numbers that were tables in the paper draft.
//   plots/rc/rc_sigma_allr_<tag>_<set>.pdf   sigma( delta E_T ) for R = 0.2 ... 0.6, one tower set
//   plots/rc/rc_methods_<tag>_r0X.pdf        sigma for the subtraction methods, ratio to the default ( rho )
//   plots/rc/rc_pred_<tag>_r0X.pdf           iterative set without flow: cones, shuffled cones, fixed-N prediction
//                                            and fixed-N plus the v2 term; ratio of the cones to the predictions
// The width is the standard deviation of the distribution in the 10 % class. The predictions are those of
// plot_rc_width.C ( same formulas, per 1 % bin, variances averaged with the event weights ). The raw set is not
// drawn in the method figure: it is 20 to 55 % above the others and would set the scale of the ratio panel.
// Each point is also printed ( lines starting with SUM ).
#ifndef _PLOT_RC_SUMMARY_C_
#define _PLOT_RC_SUMMARY_C_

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

namespace RcSummary
{
    const int k_step = 10;
    const int k_max = 80;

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

    // width of ( centrality, value ) in 10 % classes; nullptr if the histogram is missing
    inline TGraphErrors * Width( TDirectory * dir, const std::string & name )
    {
        auto * h2 = dynamic_cast< TH2 * >( dir -> Get( name.c_str() ) );
        if ( !h2 ) { return nullptr; }
        auto * g = new TGraphErrors();
        for ( int c = 0; c < k_max; c += k_step )
        {
            auto * proj = h2 -> ProjectionY( "proj_summary", c + 1, c + k_step );
            const int i = g -> GetN();
            g -> SetPoint( i, c + 0.5 * k_step, proj -> GetStdDev() );
            g -> SetPointError( i, 0, proj -> GetStdDevError() );
            delete proj;
        }
        return g;
    }

    // sqrt( sum_L N_L sigma_L^2 ) of the iterative set, optionally with the v2 term ( 0 where it cannot be formed )
    inline TGraph * Prediction( TDirectory * dir, const int radius, const bool flow )
    {
        const std::vector< std::string > layers = { "em", "ih", "oh" };
        const std::string r = Form( "r%02d", radius );
        auto * h_cent = dynamic_cast< TH1 * >( dir -> Get( "h_cent" ) );
        auto * p_epres = dynamic_cast< TProfile * >( dir -> Get( "p_epres_n2" ) );
        if ( flow && ( !p_epres || !dir -> Get( "p_etcos_raw_em_n2" ) ) ) { return nullptr; }
        const double form = 2. * TMath::BesselJ1( 0.2 * radius ) / ( 0.2 * radius );
        auto * g = new TGraph();
        for ( int c = 0; c < k_max; c += k_step )
        {
            double sum_w = 0;
            double sum_var = 0;
            for ( int bin = c + 1; bin <= c + k_step; ++bin )
            {
                const double w = h_cent -> GetBinContent( bin );
                if ( w <= 0 ) { continue; }
                double var = 0;
                for ( const auto & l : layers )
                {
                    auto * p_tow = dynamic_cast< TProfile * >( dir -> Get( ( "p_tow_sub1_" + l ).c_str() ) );
                    auto * p_n = dynamic_cast< TProfile * >( dir -> Get( ( "p_rc_ntow_" + r + "_" + l ).c_str() ) );
                    var += p_n -> GetBinContent( bin ) * p_tow -> GetBinError( bin ) * p_tow -> GetBinError( bin );
                }
                sum_w += w;
                sum_var += w * var;
            }
            if ( sum_w <= 0 ) { continue; }
            double var = sum_var / sum_w;
            if ( flow )
            {
                double n_res = 0;
                double sum_cos = 0;
                for ( int bin = c + 1; bin <= c + k_step; ++bin )
                {
                    n_res += p_epres -> GetBinEntries( bin );
                    sum_cos += p_epres -> GetBinEntries( bin ) * p_epres -> GetBinContent( bin );
                }
                const double res = ( n_res > 0 ) ? FullResolution( sum_cos / n_res ) : 0;
                if ( res < 0.15 ) { continue; }
                double amplitude = 0;
                for ( const auto & l : layers )
                {
                    auto * p_cos = dynamic_cast< TProfile * >( dir -> Get( ( "p_etcos_raw_" + l + "_n2" ).c_str() ) );
                    auto * p_n = dynamic_cast< TProfile * >( dir -> Get( ( "p_rc_ntow_" + r + "_" + l ).c_str() ) );
                    double mean_cos = 0;
                    double mean_n = 0;
                    for ( int bin = c + 1; bin <= c + k_step; ++bin )
                    {
                        mean_cos += h_cent -> GetBinContent( bin ) * p_cos -> GetBinContent( bin );
                        mean_n += h_cent -> GetBinContent( bin ) * p_n -> GetBinContent( bin );
                    }
                    amplitude += ( mean_n / sum_w ) * ( mean_cos / sum_w ) / res;
                }
                var += 2. * form * form * amplitude * amplitude;
            }
            g -> SetPoint( g -> GetN(), c + 0.5 * k_step, std::sqrt( var ) );
        }
        return g;
    }

    inline void Style( TGraph * g, const int color, const Style_t marker )
    {
        g -> SetMarkerStyle( marker );
        g -> SetMarkerColor( PlotUtils::Color( color ) );
        g -> SetLineColor( PlotUtils::Color( color ) );
        if ( marker == 33 || marker == 27 ) { g -> SetMarkerSize( 1.7 ); }
    }

    // ratio of two graphs point by point ( x matched ); errors of the numerator only
    inline TGraphErrors * Ratio( TGraph * num, TGraph * den )
    {
        auto * g = new TGraphErrors();
        for ( int i = 0; i < num -> GetN(); ++i )
        {
            for ( int j = 0; j < den -> GetN(); ++j )
            {
                if ( std::fabs( num -> GetPointX( i ) - den -> GetPointX( j ) ) > 0.1 || den -> GetPointY( j ) <= 0 ) { continue; }
                const int k = g -> GetN();
                g -> SetPoint( k, num -> GetPointX( i ), num -> GetPointY( i ) / den -> GetPointY( j ) );
                g -> SetPointError( k, 0, num -> GetErrorY( i ) > 0 ? num -> GetErrorY( i ) / den -> GetPointY( j ) : 0 );
            }
        }
        g -> SetMarkerStyle( num -> GetMarkerStyle() );
        g -> SetMarkerColor( num -> GetMarkerColor() );
        g -> SetMarkerSize( num -> GetMarkerSize() );
        g -> SetLineColor( num -> GetLineColor() );
        g -> SetLineStyle( num -> GetLineStyle() );
        g -> SetLineWidth( num -> GetLineWidth() );
        return g;
    }

    inline void Print( const std::string & what, TGraph * g )
    {
        std::cout << "SUM " << what;
        for ( int i = 0; i < g -> GetN(); ++i ) { std::cout << Form( "  %.3f", g -> GetPointY( i ) ); }
        std::cout << std::endl;
    }

    inline double Max( TGraph * g )
    {
        double m = 0;
        for ( int i = 0; i < g -> GetN(); ++i ) { m = std::max( m, g -> GetPointY( i ) ); }
        return m;
    }
}

int plot_rc_summary( const std::string & infile = "ppg04hists.root",
                     const std::string & tag = "final_auau_data",
                     const std::string & system = "Au+Au #sqrt{s_{NN}} = 200 GeV",
                     const bool flow_default = true,
                     const int radius = 4,
                     const bool simulation = false,
                     const std::string & zclass = "z60" )
{
    PlotUtils::SetStyle();
    auto * f = TFile::Open( infile.c_str() );
    if ( !f || f -> IsZombie() )
    {
        std::cout << "plot_rc_summary - cannot open " << infile << std::endl;
        return 1;
    }
    auto * dir = f -> GetDirectory( zclass.c_str() );
    if ( !dir )
    {
        std::cout << "plot_rc_summary - no directory " << zclass << std::endl;
        return 1;
    }
    const auto status = simulation ? PlotUtils::kSimulation : PlotUtils::kInternal;
    const std::string r = Form( "r%02d", radius );
    const std::string zline = Form( "|z_{vtx}| < %s cm", zclass.substr( 1 ).c_str() );
    const std::string rho_label = flow_default ? "#rho, flow modulation" : "#rho";

    // 1. all radii, default set
    {
        auto * c_all = new TCanvas( "c_rc_sigma_allr", "", 500, 500 );
        std::vector< TGraphErrors * > graphs;
        double ymax = 0;
        for ( int rad = 2; rad <= 6; ++rad )
        {
            auto * g = RcSummary::Width( dir, Form( "h2_rc_rho_r%02d", rad ) );
            if ( !g )
            {
                std::cout << "plot_rc_summary - missing h2_rc_rho_r0" << rad << std::endl;
                return 1;
            }
            RcSummary::Style( g, rad - 2, PlotUtils::Marker( rad - 2 ) );
            ymax = std::max( ymax, RcSummary::Max( g ) );
            RcSummary::Print( Form( "rho r%02d", rad ), g );
            graphs.push_back( g );
        }
        auto * frame = c_all -> DrawFrame( 0, 0, RcSummary::k_max, 1.95 * ymax );
        frame -> SetTitle( ";Centrality [%];#sigma( #delta E_{T} ) [GeV]" );
        auto * leg = PlotUtils::MakeLegend( 0.20, 0.53, 0.93, 0.64, 0.036 );
        leg -> SetNColumns( 3 );
        for ( int i = static_cast< int >( graphs.size() ) - 1; i >= 0; --i )
        {
            graphs[ i ] -> Draw( "P SAME" );
            leg -> AddEntry( graphs[ i ], Form( "R = 0.%d", i + 2 ), "p" );
        }
        leg -> Draw();
        PlotUtils::DrawLabel( status, { system, "Random cones, " + zline, rho_label + " subtraction" } );
        gPad -> RedrawAxis();
        PlotUtils::Save( c_all, Form( "plots/rc/rc_sigma_allr_%s_rho.pdf", tag.c_str() ) );
    }

    // 2. methods, ratio to the default
    {
        struct Method
        {
            std::string set;
            std::string label;
            int color;
            Style_t marker;
        };
        std::vector< Method > methods;
        if ( flow_default )
        {
            methods = { { "rho", "#rho, flow modulation (default)", 0, 20 }, { "rhonf", "#rho", 1, 21 },
                        { "sub1", "Iterative", 2, 33 }, { "sub1fl", "Iterative, flow modulation", 3, 34 },
                        { "mult", "#Sigma E_{T} - #rho_{M} N", 4, 22 } };
        }
        else
        {
            methods = { { "rho", "#rho (default)", 0, 20 }, { "sub1", "Iterative", 2, 33 },
                        { "mult", "#Sigma E_{T} - #rho_{M} N", 4, 22 } };
        }
        auto * c_meth = new TCanvas( "c_rc_methods", "", 500, 700 );
        const auto pads = PlotUtils::MakeRatioPads( c_meth );
        std::vector< TGraphErrors * > graphs;
        double ymax = 0;
        for ( const auto & m : methods )
        {
            auto * g = RcSummary::Width( dir, "h2_rc_" + m.set + "_" + r );
            graphs.push_back( g );
            if ( !g )
            {
                std::cout << "plot_rc_summary - no set " << m.set << ", skipped" << std::endl;
                continue;
            }
            RcSummary::Style( g, m.color, m.marker );
            ymax = std::max( ymax, RcSummary::Max( g ) );
            RcSummary::Print( m.set + " " + r, g );
        }
        pads.first -> cd();
        auto * frame = pads.first -> DrawFrame( 0, 0, RcSummary::k_max, 2.2 * ymax );
        frame -> SetTitle( ";Centrality [%];#sigma( #delta E_{T} ) [GeV]" );
        frame -> GetXaxis() -> SetLabelSize( 0 );
        auto * leg = PlotUtils::MakeLegend( 0.42, 0.40, 0.93, 0.40 + 0.055 * methods.size(), 0.040 );
        for ( unsigned int i = 0; i < methods.size(); ++i )
        {
            if ( !graphs[ i ] ) { continue; }
            graphs[ i ] -> Draw( "P SAME" );
            leg -> AddEntry( graphs[ i ], methods[ i ].label.c_str(), "p" );
        }
        leg -> Draw();
        PlotUtils::DrawLabel( status, { system, Form( "Random cones R = 0.%d, ", radius ) + zline }, 0.20, 0.88, 0.05, 0.065 );
        pads.first -> RedrawAxis();
        pads.second -> cd();
        auto * frame_r = pads.second -> DrawFrame( 0, 0.90, RcSummary::k_max, 1.14 );
        frame_r -> SetTitle( ";Centrality [%];" );
        PlotUtils::StyleRatioAxes( frame_r, "Ratio to default", 0.90, 1.14 );
        PlotUtils::DrawUnity( 0, RcSummary::k_max );
        for ( unsigned int i = 1; i < methods.size(); ++i )
        {
            if ( !graphs[ i ] || !graphs[ 0 ] ) { continue; }
            auto * g_ratio = RcSummary::Ratio( graphs[ i ], graphs[ 0 ] );
            g_ratio -> Draw( "P SAME" );
            RcSummary::Print( methods[ i ].set + "/rho " + r, g_ratio );
        }
        pads.second -> RedrawAxis();
        PlotUtils::Save( c_meth, Form( "plots/rc/rc_methods_%s_%s.pdf", tag.c_str(), r.c_str() ) );
    }

    // 3. iterative set against the predictions
    {
        auto * g_obs = RcSummary::Width( dir, "h2_rc_sub1_" + r );
        auto * g_shuf = RcSummary::Width( dir, "h2_rcshuf_sub1_" + r );
        auto * g_fixed = RcSummary::Prediction( dir, radius, false );
        auto * g_flow = RcSummary::Prediction( dir, radius, true );
        if ( !g_obs || !g_shuf )
        {
            std::cout << "plot_rc_summary - no iterative set" << std::endl;
            return 1;
        }
        RcSummary::Style( g_obs, 0, 20 );
        RcSummary::Style( g_shuf, 0, 24 );
        g_fixed -> SetLineColor( PlotUtils::Color( 2 ) );
        g_fixed -> SetMarkerColor( PlotUtils::Color( 2 ) );
        g_fixed -> SetLineStyle( 2 );
        g_fixed -> SetLineWidth( 2 );
        if ( g_flow )
        {
            g_flow -> SetLineColor( PlotUtils::Color( 1 ) );
            g_flow -> SetMarkerColor( PlotUtils::Color( 1 ) );
            g_flow -> SetLineWidth( 2 );
        }
        auto * c_pred = new TCanvas( "c_rc_pred", "", 500, 700 );
        const auto pads = PlotUtils::MakeRatioPads( c_pred );
        pads.first -> cd();
        auto * frame = pads.first -> DrawFrame( 0, 0, RcSummary::k_max, 2.3 * RcSummary::Max( g_obs ) );
        frame -> SetTitle( ";Centrality [%];#sigma( #delta E_{T} ) [GeV]" );
        frame -> GetXaxis() -> SetLabelSize( 0 );
        g_fixed -> Draw( "L SAME" );
        if ( g_flow ) { g_flow -> Draw( "L SAME" ); }
        g_shuf -> Draw( "P SAME" );
        g_obs -> Draw( "P SAME" );
        auto * leg = PlotUtils::MakeLegend( 0.40, 0.38, 0.93, 0.38 + 0.06 * ( g_flow ? 4 : 3 ), 0.040 );
        leg -> AddEntry( g_obs, "Cones", "p" );
        leg -> AddEntry( g_shuf, "Cones of shuffled towers", "p" );
        leg -> AddEntry( g_fixed, "#sqrt{#Sigma_{L} N_{L} #sigma_{L}^{2}}", "l" );
        if ( g_flow ) { leg -> AddEntry( g_flow, "same with the v_{2} term", "l" ); }
        leg -> Draw();
        PlotUtils::DrawLabel( status, { system, Form( "Random cones R = 0.%d, ", radius ) + zline, "Iterative subtraction" },
                              0.20, 0.88, 0.05, 0.065 );
        pads.first -> RedrawAxis();
        pads.second -> cd();
        auto * frame_r = pads.second -> DrawFrame( 0, 0.9, RcSummary::k_max, 1.5 );
        frame_r -> SetTitle( ";Centrality [%];" );
        PlotUtils::StyleRatioAxes( frame_r, "Ratio to prediction", 0.9, 1.5 );
        PlotUtils::DrawUnity( 0, RcSummary::k_max );
        auto * g_r_shuf = RcSummary::Ratio( g_shuf, g_fixed );
        auto * g_r_fixed = RcSummary::Ratio( g_obs, g_fixed );
        g_r_fixed -> SetMarkerColor( PlotUtils::Color( 2 ) );
        g_r_fixed -> SetLineColor( PlotUtils::Color( 2 ) );
        g_r_shuf -> Draw( "P SAME" );
        g_r_fixed -> Draw( "P SAME" );
        RcSummary::Print( "sub1 " + r, g_obs );
        RcSummary::Print( "shuffled " + r, g_shuf );
        RcSummary::Print( "fixed-N " + r, g_fixed );
        RcSummary::Print( "shuffled/fixed-N " + r, g_r_shuf );
        RcSummary::Print( "sub1/fixed-N " + r, g_r_fixed );
        if ( g_flow )
        {
            auto * g_r_flow = RcSummary::Ratio( g_obs, g_flow );
            g_r_flow -> SetMarkerColor( PlotUtils::Color( 1 ) );
            g_r_flow -> SetLineColor( PlotUtils::Color( 1 ) );
            g_r_flow -> SetMarkerStyle( 21 );
            g_r_flow -> Draw( "P SAME" );
            RcSummary::Print( "fixed-N+v2 " + r, g_flow );
            RcSummary::Print( "sub1/fixed-N+v2 " + r, g_r_flow );
        }
        pads.second -> RedrawAxis();
        PlotUtils::Save( c_pred, Form( "plots/rc/rc_pred_%s_%s.pdf", tag.c_str(), r.c_str() ) );
    }
    return 0;
}

#endif  // _PLOT_RC_SUMMARY_C_
