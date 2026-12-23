// plot_window_k.C
// Fitted window-scaling exponent k against centrality, from the output of macros/analysis/PPG04Hists.C
// ( hadd of a block ). For every centrality class the mean per-event standard deviation of the n x m
// window E_T is fitted with sigma_1 ( n m )^k over all window sizes ( as plot_window_scaling.C ); k = 0.5
// for uncorrelated towers. One series per tower set.
// Uncertainties: bars are the statistical fit errors ( the points of one class come from the same events,
// so they are too small ); boxes are the largest change of k when the fit range is restricted to
// n m >= 9, to n m <= 64, or to the square windows only.
// Output: plots/window/window_k_<tag>_<zclass>.pdf and one "ROW" line per set and class.
#ifndef _PLOT_WINDOW_K_C_
#define _PLOT_WINDOW_K_C_

#include "sphenix_plot.h"

#include <TBox.h>
#include <TF1.h>
#include <TFile.h>
#include <TGraphErrors.h>
#include <TH1.h>
#include <TH2.h>
#include <TLine.h>

#include <cmath>
#include <iostream>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

namespace PlotWindowK
{
    // power-law fit of <sigma> against the window area for one centrality interval; variant selects the windows
    bool FitK( TDirectory * dir, const std::string & set, const int clo, const int chi, const int variant, double & k, double & kerr )
    {
        static const std::vector< std::pair< int, int > > windows = {
            { 1, 1 }, { 2, 2 }, { 3, 3 }, { 3, 4 }, { 4, 4 }, { 5, 5 }, { 5, 6 }, { 6, 6 }, { 7, 7 }, { 7, 8 },
            { 8, 8 }, { 9, 9 }, { 9, 10 }, { 10, 10 }, { 11, 11 }, { 11, 12 }, { 12, 12 } };
        TGraphErrors g;
        for ( const auto & w : windows )
        {
            const int area = w.first * w.second;
            if ( variant == 1 && area < 9 ) { continue; }
            if ( variant == 2 && area > 64 ) { continue; }
            if ( variant == 3 && w.first != w.second ) { continue; }
            auto * h2 = dynamic_cast< TH2 * >( dir -> Get( Form( "h2_winsig_%s_%dx%d", set.c_str(), w.first, w.second ) ) );
            if ( !h2 ) { return false; }
            auto * proj = h2 -> ProjectionY( "proj_k", clo + 1, chi );
            if ( proj -> GetEntries() > 20 )
            {
                const int i = g.GetN();
                g.SetPoint( i, area, proj -> GetMean() );
                g.SetPointError( i, 0, proj -> GetMeanError() );
            }
            delete proj;
        }
        if ( g.GetN() < 4 ) { return false; }
        TF1 fit( "f_power_k", "[0] * pow( x, [1] )", 0.8, 200 );
        fit.SetParameters( g.GetPointY( 0 ) / std::sqrt( g.GetPointX( 0 ) ), 0.5 );
        g.Fit( &fit, "QN0" );
        k = fit.GetParameter( 1 );
        kerr = fit.GetParError( 1 );
        return true;
    }
}  // namespace PlotWindowK

int plot_window_k( const std::string & infile = "ppg04hists.root",
                   const std::string & tag = "auau_data",
                   const std::string & system = "Au+Au #sqrt{s_{NN}} = 200 GeV",
                   const std::string & sets = "rho,sub1,raw",
                   const int class_width = 10,
                   const int cent_max = 80,
                   const std::string & zclass = "z60" )
{
    PlotUtils::SetStyle();
    auto * f = TFile::Open( infile.c_str() );
    if ( !f || f -> IsZombie() )
    {
        std::cout << "plot_window_k - cannot open " << infile << std::endl;
        return 1;
    }
    auto * dir = f -> GetDirectory( zclass.c_str() );
    if ( !dir )
    {
        std::cout << "plot_window_k - no directory " << zclass << std::endl;
        return 1;
    }
    std::vector< std::string > set_list;
    std::stringstream ss( sets );
    for ( std::string s; std::getline( ss, s, ',' ); ) { set_list.push_back( s ); }

    auto * c_k = new TCanvas( "c_window_k", "", 500, 500 );
    auto * frame = c_k -> DrawFrame( 0, 0.40, cent_max, 0.70 );
    frame -> SetTitle( ";Centrality [%];Exponent k" );
    auto * unity = new TLine( 0, 0.5, cent_max, 0.5 );
    unity -> SetLineStyle( 2 );
    unity -> SetLineColor( kGray + 2 );
    unity -> Draw();
    auto * leg = PlotUtils::MakeLegend( 0.20, 0.20, 0.90, 0.20 + 0.045 * ( ( set_list.size() + 3 ) / 2 ), 0.033 );
    leg -> SetNColumns( 2 );
    const double shift_step = 0.12 * class_width;
    for ( unsigned int is = 0; is < set_list.size(); ++is )
    {
        auto * g = new TGraphErrors();
        const double shift = ( is - 0.5 * ( set_list.size() - 1. ) ) * shift_step;
        for ( int clo = 0; clo < cent_max; clo += class_width )
        {
            double k = 0;
            double kerr = 0;
            if ( !PlotWindowK::FitK( dir, set_list[ is ], clo, clo + class_width, 0, k, kerr ) ) { continue; }
            double syst = 0;
            double kvar[ 3 ] = { 0, 0, 0 };
            for ( int v = 1; v <= 3; ++v )
            {
                double e = 0;
                if ( PlotWindowK::FitK( dir, set_list[ is ], clo, clo + class_width, v, kvar[ v - 1 ], e ) )
                {
                    syst = std::max( syst, std::abs( kvar[ v - 1 ] - k ) );
                }
            }
            const double x = clo + 0.5 * class_width + shift;
            const int i = g -> GetN();
            g -> SetPoint( i, x, k );
            g -> SetPointError( i, 0, kerr );
            auto * box = new TBox( x - 0.3 * shift_step, k - syst, x + 0.3 * shift_step, k + syst );
            box -> SetFillStyle( 0 );
            box -> SetLineColor( PlotUtils::Color( is ) );
            box -> Draw();
            std::cout << Form( "ROW %s %s %d-%d k %.4f stat %.4f range %.4f ( nm>=9 %.4f, nm<=64 %.4f, square %.4f )",
                               tag.c_str(), set_list[ is ].c_str(), clo, clo + class_width, k, kerr, syst, kvar[ 0 ], kvar[ 1 ], kvar[ 2 ] ) << std::endl;
        }
        g -> SetMarkerStyle( PlotUtils::Marker( is ) );
        g -> SetMarkerColor( PlotUtils::Color( is ) );
        g -> SetLineColor( PlotUtils::Color( is ) );
        if ( PlotUtils::Marker( is ) == 33 ) { g -> SetMarkerSize( 1.7 ); }
        g -> Draw( "P SAME" );
        std::string label = set_list[ is ];
        if ( label == "rho" ) { label = "#rho method"; }
        if ( label == "rhonf" ) { label = "#rho method, no flow"; }
        if ( label == "sub1" ) { label = "Iterative"; }
        if ( label == "sub1fl" ) { label = "Iterative, flow"; }
        if ( label == "raw" ) { label = "No subtraction"; }
        leg -> AddEntry( g, label.c_str(), "p" );
    }
    auto * dummy = new TBox( 0, 0, 1, 1 );
    dummy -> SetFillStyle( 0 );
    dummy -> SetLineColor( kBlack );
    leg -> AddEntry( dummy, "Fit-range variation", "f" );
    leg -> AddEntry( unity, "Uncorrelated towers", "l" );
    leg -> Draw();
    PlotUtils::DrawLabel( PlotUtils::kInternal,
                          { system, Form( "Calorimeter windows, |z_{vtx}| < %s cm", zclass.substr( 1 ).c_str() ),
                            "#LT#sigma^{n#timesm}#GT = #sigma_{1} (n m)^{k}" } );
    gPad -> RedrawAxis();
    PlotUtils::Save( c_k, Form( "plots/window/window_k_%s_%s.pdf", tag.c_str(), zclass.c_str() ) );
    return 0;
}

#endif  // _PLOT_WINDOW_K_C_
