// plot_probe_mech.C
//
// Mechanism of the anticorrelation between delta_data and dUE in the embedded probe (output of PPG04Probe_v2.C).
//  1. <dUE> against delta_data at R = 0.4 for both methods, with the straight line of slope cov / var.
//  2. -slope against R for the four centrality classes and both methods, with the geometric expectation of a
//     background estimate that loses the region within Delta R < 0.4 of the jet axis once the jet is found:
//     iterative: per eta strip the average over phi excludes the chord of the R = 0.4 disc, so
//         -slope = sum_s c_R c_ex / ( 2 pi - c_ex ) / sum_s c_R   (independent towers, c = chord in the strip);
//     rho:       -slope = overlap( cone, exclusion disc ) / ( A_acc - A_ex ), A_acc = 2 pi x 2.2.
//     Tower correlations raise the expectation for R != 0.4; nothing is fitted.
//
// Input:  merged probe_v002 file. Output: plots/probe/probe_mech_{prof,slope}_<tag>_<species>_<sample>.pdf
// Run:    root -l -b -q 'macros/plotting/plot_probe_mech.C("probe.root","auau","Jet20","final3")'

#ifndef _PLOT_PROBE_MECH_C_
#define _PLOT_PROBE_MECH_C_

#include "sphenix_plot.h"

#include <TF1.h>
#include <TFile.h>
#include <TGraph.h>
#include <TGraphErrors.h>
#include <TH2D.h>
#include <TProfile.h>

#include <cmath>
#include <iostream>
#include <string>
#include <vector>

namespace PlotProbeMech
{
    double Chord( double radius, double y )
    {
        return ( std::fabs( y ) < radius ) ? 2.0 * std::sqrt( radius * radius - y * y ) : 0.0;
    }

    double IterSlope( double radius, double r_ex = 0.4 )
    {
        double num = 0, den = 0;
        for ( double y = -radius + 0.0005; y < radius; y += 0.001 )
        {
            const double c = Chord( radius, y );
            const double ce = Chord( r_ex, y );
            num += c * std::min( c, ce ) / ( 2.0 * M_PI - ce );
            den += c;
        }
        return num / den;
    }

    double RhoSlope( double radius, double r_ex = 0.4 )
    {
        const double a_ex = M_PI * r_ex * r_ex;
        return M_PI * std::pow( std::min( radius, r_ex ), 2 ) / ( 2.0 * M_PI * 2.2 - a_ex );
    }
}

int plot_probe_mech( const std::string & infile  = "probe.root",
                     const std::string & species = "auau",
                     const std::string & sample  = "Jet20",
                     const std::string & tag     = "final3" )
{
    using namespace PlotProbeMech;
    PlotUtils::SetStyle();
    auto * f = TFile::Open( infile.c_str() );
    if ( !f || f -> IsZombie() )
    {
        std::cout << "plot_probe_mech - cannot open " << infile << std::endl;
        return 1;
    }
    const std::string system = ( species == "auau" ) ? "Au+Au #sqrt{s_{NN}} = 200 GeV" : "O+O #sqrt{s_{NN}} = 200 GeV";
    const std::string embed = "PYTHIA 8 " + sample + " embedded, p_{T}^{truth} > 10 GeV";
    const char * sets[ 2 ] { "rho", "sub1" };
    const char * set_names[ 2 ] { "#rho method", "iterative" };
    const int colors[ 2 ] { kAzure + 2, kRed + 1 };
    const char * class_names[ 4 ] { "0-10 %", "10-30 %", "30-50 %", "50-80 %" };
    const std::string out = "plots/probe/probe_mech_";
    const std::string suffix = "_" + tag + "_" + species + "_" + sample + ".pdf";

    // 1. profile of dUE against delta_data, R = 0.4, most central and most peripheral class
    for ( const int c : { 0, 3 } )
    {
        auto * canvas = new TCanvas( Form( "c_prof_c%d", c ), "", 500, 500 );
        TProfile * prof[ 2 ] { nullptr, nullptr };
        double range = 0, ylo = 1e9, yhi = -1e9;
        auto * leg = PlotUtils::MakeLegend( 0.20, 0.18, 0.60, 0.30, 0.035 );
        std::vector< TF1 * > lines;
        for ( int s = 0; s < 2; s++ )
        {
            auto * h2 = dynamic_cast< TH2D * >( f -> Get( Form( "h2_cov_%s_r04_c%d", sets[ s ], c ) ) );
            if ( !h2 ) { std::cout << "missing h2_cov " << sets[ s ] << std::endl; return 1; }
            const double sx = h2 -> GetRMS( 1 );
            const double b = h2 -> GetCovariance() / ( sx * sx );
            range = 2.5 * sx;
            auto * h2r = dynamic_cast< TH2D * >( h2 -> Clone( Form( "h2r_%d_%d", s, c ) ) );
            h2r -> RebinX( std::max( 1, int( 0.25 * sx / h2 -> GetXaxis() -> GetBinWidth( 1 ) ) ) );
            prof[ s ] = h2r -> ProfileX( Form( "prof_%d_%d", s, c ) );
            prof[ s ] -> SetMarkerColor( colors[ s ] );
            prof[ s ] -> SetLineColor( colors[ s ] );
            prof[ s ] -> SetMarkerStyle( s == 0 ? 20 : 21 );
            prof[ s ] -> SetMarkerSize( 0.9 );
            for ( int ib = prof[ s ] -> FindBin( -range ); ib <= prof[ s ] -> FindBin( range ); ib++ )
            {
                ylo = std::min( ylo, prof[ s ] -> GetBinContent( ib ) );
                yhi = std::max( yhi, prof[ s ] -> GetBinContent( ib ) );
            }
            auto * line = new TF1( Form( "line_%d_%d", s, c ), "[0] + [1] * ( x - [2] )", -range, range );
            line -> SetParameters( h2 -> GetMean( 2 ), b, h2 -> GetMean( 1 ) );
            line -> SetLineColor( colors[ s ] );
            line -> SetLineStyle( 2 );
            lines.push_back( line );
            leg -> AddEntry( prof[ s ], Form( "%s, slope %.3f", set_names[ s ], b ), "pl" );
        }
        auto * frame = canvas -> DrawFrame( -range, ylo - 0.50 * ( yhi - ylo ), range, yhi + 0.85 * ( yhi - ylo ) );
        frame -> SetTitle( ";#delta E_{T}^{data} at the jet axis [GeV];#LT #Delta E_{T}^{UE} #GT [GeV]" );
        for ( int s = 0; s < 2; s++ )
        {
            lines[ s ] -> Draw( "same" );
            prof[ s ] -> Draw( "PE same" );
        }
        PlotUtils::DrawLabel( PlotUtils::kInternal, { system, embed, Form( "R = 0.4, %s, lines: cov / var", class_names[ c ] ) }, 0.20, 0.90, 0.036, 0.047 );
        leg -> Draw();
        canvas -> RedrawAxis();
        PlotUtils::Save( canvas, out + Form( "prof_c%d", c ) + suffix );
    }

    // 2. slope against R
    auto * canvas = new TCanvas( "c_slope", "", 500, 500 );
    auto * frame = canvas -> DrawFrame( 0.12, 0.0, 0.68, 0.30 );
    frame -> SetTitle( ";R;#minus d#LT #Delta E_{T}^{UE} #GT / d #delta E_{T}^{data}" );
    frame -> GetXaxis() -> SetNdivisions( 506 );
    auto * leg = PlotUtils::MakeLegend( 0.20, 0.60, 0.93, 0.69, 0.032 );
    leg -> SetNColumns( 4 );
    const int class_markers[ 4 ] { 20, 21, 33, 34 };
    for ( int s = 0; s < 2; s++ )
    {
        auto * g_pred = new TGraph();
        for ( double radius = 0.2; radius < 0.601; radius += 0.01 )
        {
            g_pred -> SetPoint( g_pred -> GetN(), radius, s == 0 ? RhoSlope( radius ) : IterSlope( radius ) );
        }
        g_pred -> SetLineColor( colors[ s ] );
        g_pred -> SetLineStyle( 2 );
        g_pred -> SetLineWidth( 2 );
        g_pred -> Draw( "L same" );
        for ( int c = 0; c < 4; c++ )
        {
            auto * g = new TGraphErrors();
            for ( const int r : { 2, 3, 4, 5, 6 } )
            {
                auto * h2 = dynamic_cast< TH2D * >( f -> Get( Form( "h2_cov_%s_r%02d_c%d", sets[ s ], r, c ) ) );
                if ( !h2 || h2 -> GetEntries() < 1000 ) { continue; }
                const double sx = h2 -> GetRMS( 1 );
                const double sy = h2 -> GetRMS( 2 );
                const double corr = h2 -> GetCovariance() / ( sx * sy );
                const int ip = g -> GetN();
                g -> SetPoint( ip, 0.1 * r + 0.008 * ( c - 1.5 ), -corr * sy / sx );
                g -> SetPointError( ip, 0, std::sqrt( ( 1 - corr * corr ) / h2 -> GetEntries() ) * sy / sx );
            }
            g -> SetMarkerStyle( class_markers[ c ] );
            g -> SetMarkerColor( colors[ s ] );
            g -> SetLineColor( colors[ s ] );
            g -> SetMarkerSize( 1.0 );
            g -> Draw( "PE same" );
            if ( s == 0 )
            {
                auto * dummy = dynamic_cast< TGraphErrors * >( g -> Clone() );
                dummy -> SetMarkerColor( kBlack );
                leg -> AddEntry( dummy, class_names[ c ], "p" );
            }
        }
    }
    PlotUtils::DrawLabel( PlotUtils::kInternal, { system, embed,
                          "#color[862]{#rho method}, #color[633]{iterative}; dashed: #Delta R < 0.4 excluded" }, 0.20, 0.90, 0.034, 0.047 );
    leg -> Draw();
    canvas -> RedrawAxis();
    PlotUtils::Save( canvas, out + "slope" + suffix );
    return 0;
}

#endif
