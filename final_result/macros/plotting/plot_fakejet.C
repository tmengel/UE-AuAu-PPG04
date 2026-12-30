// plot_fakejet.C ( 2026-12-30 )
// Reconstructed jet yield per event against the fluctuation-only yield N_trial * P( delta E_T ) from random cones
// ( PPG04FakeJet.C output ). Inputs: merged data file, merged HIJING file. Output: plots/fakejet/fakejet_<set>_<r>_<tag>.pdf
//   left:  ( 1 / N_evt ) dN / dp_T of jets ( uncalibrated p_T ) in data ( points ) and HIJING ( dashed, unweighted ),
//          and the fluctuation-only yield from data cones ( solid line ), for 0-10 % and 30-40 %
//   right: jets / fluctuation-only yield in data for four classes; where the ratio is flat and of order one the
//          yield is set by fluctuations, where it rises real jets take over.
// The fluctuation-only yield is not a fake rate: the cones include real jets, and anti-kT finds local maxima.
// Run from the project root: root -l -b -q 'macros/plotting/plot_fakejet.C("data.root","hijing.root","rho","r04","final")'

#ifndef _PLOT_FAKEJET_C_
#define _PLOT_FAKEJET_C_

#include "paper_plot.h"

#include <TFile.h>
#include <TGraphErrors.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TSystem.h>

#include <cmath>
#include <iostream>
#include <string>
#include <vector>

namespace PlotFakeJet
{
    constexpr double k_pt_min { 6 };
    constexpr double k_pt_max { 50 };

    // per-event spectrum of class c from a ( pT, class ) histogram, bins merged by 2 GeV
    TH1D * Spectrum( TFile * f, const std::string & name, const int c, const std::string & suffix )
    {
        auto * h2 = dynamic_cast< TH2D * >( f -> Get( name.c_str() ) );
        auto * h_events = dynamic_cast< TH1D * >( f -> Get( "h_events" ) );
        if ( !h2 || !h_events )
        {
            std::cout << "plot_fakejet - missing " << name << std::endl;
            return nullptr;
        }
        auto * h = h2 -> ProjectionX( ( name + "_" + suffix + std::to_string( c ) ).c_str(), c + 1, c + 1, "e" );
        h -> SetDirectory( nullptr );
        h -> Rebin( 2 );
        const double n = h_events -> GetBinContent( c + 1 );
        if ( n > 0 ) { h -> Scale( 1. / n, "width" ); }
        return h;
    }

    TGraphErrors * Graph( TH1D * h, TH1D * h_den = nullptr )
    {
        auto * g = new TGraphErrors();
        for ( int b = 1; b <= h -> GetNbinsX(); ++b )
        {
            const double x = h -> GetBinCenter( b );
            double y = h -> GetBinContent( b );
            double e = h -> GetBinError( b );
            if ( x < k_pt_min || x > k_pt_max || y <= 0 || e > 0.5 * y ) { continue; }
            if ( h_den )
            {
                const double d = h_den -> GetBinContent( h_den -> FindBin( x ) );
                if ( d <= 0 || h_den -> GetBinError( h_den -> FindBin( x ) ) > 0.5 * d || e > 0.5 * y ) { continue; }
                e = y / d * std::hypot( e / y, h_den -> GetBinError( h_den -> FindBin( x ) ) / d );
                y /= d;
            }
            const int i = g -> GetN();
            g -> SetPoint( i, x, y );
            g -> SetPointError( i, 0, e );
        }
        return g;
    }
}

int plot_fakejet( const std::string & file_data   = "ppg04fakejet_auau_data.root",
                  const std::string & file_hijing = "ppg04fakejet_auau_sim_hijing.root",
                  const std::string & set         = "rho",
                  const std::string & r           = "r04",
                  const std::string & tag         = "final" )
{
    auto * f_data = TFile::Open( file_data.c_str() );
    auto * f_sim = TFile::Open( file_hijing.c_str() );
    if ( !f_data || f_data -> IsZombie() || !f_sim || f_sim -> IsZombie() )
    {
        std::cout << "plot_fakejet - cannot open the inputs" << std::endl;
        return 1;
    }
    gSystem -> Exec( "mkdir -p plots/fakejet" );
    const std::string id = set + "_" + r;
    const Color_t colors[ 4 ] { kBlack, kAzure + 2, kRed + 1, kGreen + 3 };

    auto panels = PaperPlot::MakePanels( "c_fakejet_" + id, false );
    PaperPlot::Frame( panels.main[ 0 ], PlotFakeJet::k_pt_min, 2e-8, PlotFakeJet::k_pt_max, 5e6, ";p_{T}^{jet} or #delta E_{T} [GeV];1/N_{evt} dN/dp_{T} [GeV^{-1}]" );
    panels.main[ 0 ] -> SetLogy();
    PaperPlot::Frame( panels.main[ 1 ], PlotFakeJet::k_pt_min, 0, PlotFakeJet::k_pt_max, 4.4, ";p_{T}^{jet} [GeV];Jets / ( N_{trial} P( #delta E_{T} ) )" );

    panels.main[ 0 ] -> cd();
    auto * leg = PaperPlot::Legend( panels.main[ 0 ], 0.36, 0.75, 0.95, 5 );
    int i = 0;
    for ( const int c : { 0, 3 } )
    {
        auto * h_jet = PlotFakeJet::Spectrum( f_data, "h_jet_" + id, c, "d" );
        auto * h_rc = PlotFakeJet::Spectrum( f_data, "h_rcw_" + id, c, "d" );
        auto * h_sim = PlotFakeJet::Spectrum( f_sim, "h_jet_" + id, c, "s" );
        if ( !h_jet || !h_rc || !h_sim ) { return 1; }
        auto * g_rc = PlotFakeJet::Graph( h_rc );
        PaperPlot::Line( g_rc, colors[ i ], 1 );
        g_rc -> Draw( "L" );
        auto * g_sim = PlotFakeJet::Graph( h_sim );
        PaperPlot::Line( g_sim, colors[ i ], 2 );
        g_sim -> Draw( "L" );
        auto * g_jet = PlotFakeJet::Graph( h_jet );
        PaperPlot::StyleData( g_jet, i );
        g_jet -> Draw( "PZ" );
        leg -> AddEntry( g_jet, Form( "Jets, data, %d-%d %%", 10 * c, 10 * c + 10 ), "p" );
        if ( i == 0 ) { leg -> AddEntry( g_rc, "N_{trial} P( #delta E_{T} ), data cones", "l" ); }
        if ( i == 1 ) { leg -> AddEntry( g_sim, "Jets, HIJING", "l" ); }
        ++i;
    }
    leg -> Draw();
    PaperPlot::Label( panels.main[ 0 ], { "Au+Au #sqrt{s_{NN}} = 200 GeV", Form( "anti-k_{t} R = 0.%c, %s set, uncalibrated", r[ 2 ], set.c_str() ) }, false, 0.93, 0.925, true );

    panels.main[ 1 ] -> cd();
    auto * leg_r = PaperPlot::Legend( panels.main[ 1 ], 0.21, 0.925, 0.60, 4 );
    i = 0;
    for ( const int c : { 0, 2, 4, 6 } )
    {
        auto * h_jet = PlotFakeJet::Spectrum( f_data, "h_jet_" + id, c, "rd" );
        auto * h_rc = PlotFakeJet::Spectrum( f_data, "h_rcw_" + id, c, "rd" );
        auto * g = PlotFakeJet::Graph( h_jet, h_rc );
        PaperPlot::StyleData( g, i );
        g -> Draw( "PZ" );
        leg_r -> AddEntry( g, Form( "%d-%d %%", 10 * c, 10 * c + 10 ), "p" );
        TString line = Form( "%s %2d-%2d %% jets / fluct:", id.c_str(), 10 * c, 10 * c + 10 );
        for ( int p = 0; p < g -> GetN(); ++p ) { line += Form( " %.0f:%.2f", g -> GetX()[ p ], g -> GetY()[ p ] ); }
        std::cout << line << std::endl;
        ++i;
    }
    leg_r -> Draw();
    PaperPlot::Save( panels, "plots/fakejet/fakejet_" + id + "_" + tag + ".pdf" );
    return 0;
}

#endif
