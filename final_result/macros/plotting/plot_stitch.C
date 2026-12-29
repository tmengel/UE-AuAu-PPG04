#ifndef _PLOT_STITCH_C_
#define _PLOT_STITCH_C_

// Stitching check of the simulation Jet samples: leading truth-jet pT spectrum of each sample weighted with
// sigma / N ( N = events of the sample in the trees ), and the ratio of each sample to the next lower one.
// Smooth stitching = the ratio is flat at one above the turn-on of the upper sample.
// Input : directory with stitch_<species>_<sample>.root of PPG04Stitch.C. Output : plots/weights/.
// Printed: RATIO lines ( 2 GeV bins ), the plateau ( constant fit from pT-hat + plateau_lo to + plateau_hi ) and
// the turn-on threshold as in ppg14 stitch_r03.C ( first of three consecutive 1 GeV bins with ratio / plateau
// >= 0.97 ). The cross sections are arguments: the O+O Jet12 value is from the run-28 table and not verified.

#include "sphenix_plot.h"

#include <TCanvas.h>
#include <TF1.h>
#include <TFile.h>
#include <TH1D.h>
#include <TLegend.h>

#include <iostream>
#include <sstream>
#include <string>
#include <vector>

int plot_stitch( const std::string & indir   = ".",
                 const std::string & species = "auau",
                 const std::string & samples = "Jet10,Jet20,Jet30",
                 const std::string & sigmas  = "3.997e-6,6.218e-8,2.505e-9",
                 const std::string & pthats  = "10,20,30",
                 const std::string & system  = "PYTHIA 8 in HIJING Au+Au #sqrt{s_{NN}} = 200 GeV",
                 const std::string & tag     = "final3",
                 const std::string & hname   = "h_lead_r04",
                 const std::string & jetdef  = "leading truth jet, anti-k_{t} R = 0.4",
                 const double plateau_lo     = 8.0,
                 const double plateau_hi     = 25.0 )
{
    PlotUtils::SetStyle();
    auto split = []( const std::string & s )
    {
        std::vector< std::string > out;
        std::stringstream ss( s );
        std::string item;
        while ( std::getline( ss, item, ',' ) ) { out.push_back( item ); }
        return out;
    };
    const auto names = split( samples );
    const auto sig = split( sigmas );
    const auto hat = split( pthats );
    if ( names.size() != sig.size() || names.size() != hat.size() || names.size() < 2 )
    {
        std::cout << "plot_stitch - samples, sigmas and pthats do not match" << std::endl;
        return 1;
    }

    std::vector< TH1D * > h_w;   // 1 GeV bins, mb / GeV
    for ( unsigned int i = 0; i < names.size(); ++i )
    {
        const std::string fn = indir + "/stitch_" + species + "_" + names[ i ] + ".root";
        auto * f = TFile::Open( fn.c_str() );
        if ( !f || f -> IsZombie() )
        {
            std::cout << "plot_stitch - cannot open " << fn << std::endl;
            return 1;
        }
        auto * h = dynamic_cast< TH1D * >( f -> Get( hname.c_str() ) );
        auto * h_nevt = dynamic_cast< TH1D * >( f -> Get( "h_nevt" ) );
        if ( !h || !h_nevt || h_nevt -> GetBinContent( 1 ) <= 0 || h -> GetEntries() <= 0 )
        {
            std::cout << "plot_stitch - " << hname << " missing or empty in " << fn << std::endl;
            return 1;
        }
        auto * hw = dynamic_cast< TH1D * >( h -> Clone( Form( "h_w_%s", names[ i ].c_str() ) ) );
        hw -> SetDirectory( nullptr );
        hw -> Sumw2();
        const double n_evt = h_nevt -> GetBinContent( 1 );
        hw -> Scale( std::stod( sig[ i ] ) * 1.0e3 / n_evt );   // b -> mb, per 1 GeV bin
        std::cout << "SAMPLE " << species << " " << names[ i ] << "  events " << n_evt << "  sigma " << sig[ i ] << " b  events with a truth jet "
                  << h -> GetEntries() << std::endl;
        h_w.push_back( hw );
        f -> Close();
    }

    auto * c = new TCanvas( Form( "c_stitch_%s", species.c_str() ), "", 500, 700 );
    auto pads = PlotUtils::MakeRatioPads( c );
    pads.first -> cd();
    pads.first -> SetLogy();
    const double xmin = 5.0;
    const double xmax = 70.0;
    double ymax = 0.0;
    double ymin = 1.0e30;
    for ( auto * h : h_w )
    {
        for ( int b = h -> FindBin( xmin + 0.5 ); b <= h -> FindBin( xmax - 0.5 ); ++b )
        {
            const double v = h -> GetBinContent( b );
            if ( v > ymax ) { ymax = v; }
            if ( v > 0 && v < ymin ) { ymin = v; }
        }
    }
    auto * frame = pads.first -> DrawFrame( xmin, ymin * 0.3, xmax, ymax * 3000.0 );
    frame -> GetYaxis() -> SetTitle( "#sigma / N_{evt} dN/dp_{T} [mb / GeV]" );
    frame -> GetXaxis() -> SetLabelSize( 0.0 );
    auto * leg = PlotUtils::MakeLegend( 0.47, 0.52, 0.90, 0.70, 0.032 );
    for ( unsigned int i = 0; i < h_w.size(); ++i )
    {
        PlotUtils::SetHistStyle( h_w[ i ], i, true );
        h_w[ i ] -> SetMarkerSize( 0.8 );
        h_w[ i ] -> Draw( "PE SAME" );
        leg -> AddEntry( h_w[ i ], Form( "%s, #sigma = %s b", names[ i ].c_str(), sig[ i ].c_str() ), "pl" );
    }
    leg -> Draw();
    PlotUtils::DrawLabel( PlotUtils::kSimulation, { system, jetdef, "weight #sigma / N_{evt} per sample" }, 0.20, 0.90 );
    pads.first -> RedrawAxis();

    pads.second -> cd();
    auto * rframe = pads.second -> DrawFrame( xmin, 0.0, xmax, 2.0 );
    PlotUtils::StyleRatioAxes( rframe, "Upper / lower sample", 0.0, 2.0 );
    rframe -> GetXaxis() -> SetTitle( "p_{T}^{truth jet} [GeV]" );
    PlotUtils::DrawUnity( xmin, xmax );
    for ( unsigned int i = 1; i < h_w.size(); ++i )
    {
        const double pthat = std::stod( hat[ i ] );
        // plateau and turn-on on 1 GeV bins
        auto * r1 = dynamic_cast< TH1D * >( h_w[ i ] -> Clone( Form( "r1_%u", i ) ) );
        r1 -> Divide( h_w[ i - 1 ] );
        TF1 flat( "flat", "pol0", pthat + plateau_lo, pthat + plateau_hi );
        r1 -> Fit( &flat, "QRN" );
        const double plateau = flat.GetParameter( 0 );
        int threshold = -1;
        for ( int b = r1 -> FindBin( pthat - 5.0 ); b + 2 <= r1 -> GetNbinsX(); ++b )
        {
            bool ok = true;
            for ( int k = 0; k < 3; ++k )
            {
                if ( r1 -> GetBinContent( b + k ) < 0.97 * plateau ) { ok = false; }
            }
            if ( ok )
            {
                threshold = int( r1 -> GetBinLowEdge( b ) + 0.5 );
                break;
            }
        }
        std::cout << "PLATEAU " << species << " " << names[ i ] << " / " << names[ i - 1 ] << "  " << plateau << " +- " << flat.GetParError( 0 )
                  << "  chi2/ndf " << flat.GetChisquare() << "/" << flat.GetNDF() << "  fit " << pthat + plateau_lo << "-" << pthat + plateau_hi
                  << " GeV  threshold ( 0.97 of plateau ) " << threshold << " GeV" << std::endl;

        // displayed ratio in 2 GeV bins
        auto * num = dynamic_cast< TH1D * >( h_w[ i ] -> Rebin( 2, Form( "num_%u", i ) ) );
        auto * den = dynamic_cast< TH1D * >( h_w[ i - 1 ] -> Rebin( 2, Form( "den_%u", i ) ) );
        num -> Divide( den );
        for ( int b = 1; b <= num -> GetNbinsX(); ++b )
        {
            const double lo = num -> GetBinLowEdge( b );
            if ( lo < pthat - 6.0 || lo >= pthat + 30.0 || num -> GetBinContent( b ) <= 0 ) { continue; }
            std::cout << "RATIO " << species << " " << names[ i ] << " / " << names[ i - 1 ] << "  " << lo << "-" << lo + 2 << " GeV  "
                      << num -> GetBinContent( b ) << " +- " << num -> GetBinError( b ) << std::endl;
        }
        PlotUtils::SetHistStyle( num, i, true );
        num -> SetMarkerSize( 0.8 );
        num -> GetXaxis() -> SetRangeUser( pthat - 6.0, xmax - 0.1 );
        num -> Draw( "PE SAME" );
    }
    pads.second -> RedrawAxis();

    PlotUtils::Save( c, Form( "plots/weights/stitch_%s_%s.pdf", tag.c_str(), species.c_str() ) );
    return 0;
}

#endif
