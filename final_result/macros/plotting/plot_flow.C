// plot_flow.C
// Flow read-out from the Au+Au histogram files of macros/analysis/PPG04Hists.C ( one file or the hadd of a block ).
//   plots/flow/flow_epres_<tag>.pdf   < cos n( Psi_S - Psi_N ) > of the sEPD sub-events and the full-plane
//                                     resolution ( two-sub-event method, chi scaled by sqrt 2 ), n = 2
//   plots/flow/flow_v2_<tag>.pdf      E_T-weighted v2 of the calorimeter towers against the full sEPD plane,
//                                     corrected for the resolution, per layer: raw towers ( closed ) and after
//                                     the flow-modulated iterative subtraction ( open, set sub1fl )
// v2 = < E_T cos 2( phi - Psi ) > / < E_T > / Res, with the tower means taken from the raw set in both cases, so
// the open points are the residual modulation as a fraction of the raw tower E_T.
// Points are dropped where the resolution is below 0.15 ( peripheral events ). Only statistical errors of the
// numerator are shown; the resolution error is not propagated.
#ifndef _PLOT_FLOW_C_
#define _PLOT_FLOW_C_

#include "sphenix_plot.h"

#include <TFile.h>
#include <TGraphErrors.h>
#include <TH1.h>
#include <TMath.h>
#include <TProfile.h>

#include <cmath>
#include <iostream>
#include <string>
#include <vector>

namespace FlowPlot
{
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

int plot_flow( const std::string & infile = "ppg04hists.root",
               const std::string & tag = "auau_data",
               const std::string & system = "Au+Au #sqrt{s_{NN}} = 200 GeV",
               const int cent_step = 5,
               const int cent_max = 70,
               const std::string & zclass = "z60" )
{
    PlotUtils::SetStyle();
    auto * f = TFile::Open( infile.c_str() );
    if ( !f || f -> IsZombie() )
    {
        std::cout << "plot_flow - cannot open " << infile << std::endl;
        return 1;
    }
    auto * dir = f -> GetDirectory( zclass.c_str() );
    auto * p_epres = dir ? dynamic_cast< TProfile * >( dir -> Get( "p_epres_n2" ) ) : nullptr;
    if ( !p_epres )
    {
        std::cout << "plot_flow - no event-plane profiles in " << infile << std::endl;
        return 1;
    }
    auto rebinned = [ & ]( const std::string & name ) -> TProfile *
    {
        auto * p = dynamic_cast< TProfile * >( dir -> Get( name.c_str() ) );
        if ( !p )
        {
            std::cout << "plot_flow - missing " << name << std::endl;
            return nullptr;
        }
        return dynamic_cast< TProfile * >( p -> Rebin( cent_step, ( name + "_rebin" ).c_str() ) );
    };
    const int nbins = cent_max / cent_step;
    auto * p_res = rebinned( "p_epres_n2" );
    const std::string zlabel = Form( "|z_{vtx}| < %s cm", zclass.substr( 1 ).c_str() );

    // resolution
    auto * g_sub = new TGraphErrors();
    auto * g_full = new TGraphErrors();
    std::vector< double > res( nbins, 0. );
    std::cout << "centrality  <cos 2(S-N)>  full resolution" << std::endl;
    for ( int i = 0; i < nbins; ++i )
    {
        const double x = ( i + 0.5 ) * cent_step;
        const double c = p_res -> GetBinContent( i + 1 );
        const double e = p_res -> GetBinError( i + 1 );
        res[ i ] = FlowPlot::FullResolution( c );
        g_sub -> SetPoint( i, x, c );
        g_sub -> SetPointError( i, 0, e );
        g_full -> SetPoint( i, x, res[ i ] );
        g_full -> SetPointError( i, 0, 0.5 * std::abs( FlowPlot::FullResolution( c + e ) - FlowPlot::FullResolution( std::max( c - e, 0. ) ) ) );
        std::cout << Form( "%3d-%3d  %.4f +- %.4f  %.3f", i * cent_step, ( i + 1 ) * cent_step, c, e, res[ i ] ) << std::endl;
    }
    auto * c_res = new TCanvas( "c_flow_epres", "", 500, 500 );
    auto * frame_res = c_res -> DrawFrame( 0, 0, cent_max, 1.3 );
    frame_res -> SetTitle( ";Centrality [%];Second-order event-plane resolution" );
    g_sub -> SetMarkerStyle( 24 );
    g_sub -> SetMarkerColor( PlotUtils::Color( 1 ) );
    g_sub -> SetLineColor( PlotUtils::Color( 1 ) );
    g_full -> SetMarkerStyle( 20 );
    g_sub -> Draw( "P SAME" );
    g_full -> Draw( "P SAME" );
    auto * leg_res = PlotUtils::MakeLegend( 0.42, 0.60, 0.93, 0.72, 0.032 );
    leg_res -> AddEntry( g_full, "Full sEPD plane (S + N)", "p" );
    leg_res -> AddEntry( g_sub, "#LT cos 2( #Psi_{S} - #Psi_{N} ) #GT", "p" );
    leg_res -> Draw();
    PlotUtils::DrawLabel( PlotUtils::kInternal, { system, "sEPD event plane, " + zlabel } );
    gPad -> RedrawAxis();
    PlotUtils::Save( c_res, Form( "plots/flow/flow_epres_%s.pdf", tag.c_str() ) );

    // v2 per layer
    const std::vector< std::string > layers = { "em", "ih", "oh" };
    const std::vector< std::string > layer_labels = { "EMCal", "IHCal", "OHCal" };
    auto * c_v2 = new TCanvas( "c_flow_v2", "", 500, 500 );
    auto * frame_v2 = c_v2 -> DrawFrame( 0, -0.01, cent_max, 0.20 );
    frame_v2 -> SetTitle( ";Centrality [%];E_{T}-weighted tower v_{2}" );
    PlotUtils::DrawUnity( 0, cent_max, 0. );
    auto * leg_v2 = PlotUtils::MakeLegend( 0.20, 0.52, 0.80, 0.70, 0.030 );
    leg_v2 -> SetNColumns( 2 );
    for ( unsigned int l = 0; l < layers.size(); ++l )
    {
        auto * p_mean = rebinned( "p_towep_raw_" + layers[ l ] );
        for ( const std::string set : { "raw", "sub1fl" } )
        {
            auto * p_cos = rebinned( "p_etcos_" + set + "_" + layers[ l ] + "_n2" );
            if ( !p_cos || !p_mean ) { continue; }
            auto * g = new TGraphErrors();
            std::cout << "v2 [%] " << set << " " << layers[ l ] << ":";
            for ( int i = 0; i < nbins; ++i )
            {
                if ( res[ i ] < 0.15 || p_mean -> GetBinContent( i + 1 ) <= 0 ) { continue; }
                const double scale = 1. / ( p_mean -> GetBinContent( i + 1 ) * res[ i ] );
                const int n = g -> GetN();
                g -> SetPoint( n, ( i + 0.5 ) * cent_step + ( l - 1. ) * 0.12 * cent_step, p_cos -> GetBinContent( i + 1 ) * scale );
                g -> SetPointError( n, 0, p_cos -> GetBinError( i + 1 ) * scale );
                std::cout << Form( " %.2f", 100 * g -> GetPointY( n ) );
            }
            std::cout << std::endl;
            const bool raw = ( set == "raw" );
            g -> SetMarkerStyle( raw ? PlotUtils::Marker( l ) : PlotUtils::Marker( l + 5 ) );
            g -> SetMarkerColor( PlotUtils::Color( l ) );
            g -> SetLineColor( PlotUtils::Color( l ) );
            if ( l == 2 ) { g -> SetMarkerSize( 1.7 ); }
            g -> Draw( "P SAME" );
            leg_v2 -> AddEntry( g, ( layer_labels[ l ] + ( raw ? "" : ", flow-subtracted" ) ).c_str(), "p" );
        }
    }
    leg_v2 -> Draw();
    PlotUtils::DrawLabel( PlotUtils::kInternal, { system, "sEPD event plane, " + zlabel } );
    gPad -> RedrawAxis();
    PlotUtils::Save( c_v2, Form( "plots/flow/flow_v2_%s.pdf", tag.c_str() ) );
    return 0;
}

#endif  // _PLOT_FLOW_C_
