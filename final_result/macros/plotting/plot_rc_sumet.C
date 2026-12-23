// plot_rc_sumet.C
// Random cones in HIJING compared with data at the same centrality, with the PPG22-style sum-E'_T event
// weighting. Inputs are two outputs of macros/analysis/PPG04Hists_v2.C ( or their hadd ): data and simulation.
// The simulation's own centrality is not used. For the data centrality class c
//     H_c( delta ) = sum_x n_data,c( x ) / n_sim( x ) * h2x_sim( x, delta ),
// x = sum_L scale_L * layer raw E_T ( the scales are arguments of the histogram pass, 1 for data ),
// n_data,c( x ) from h2_sumet_cent of data and n_sim( x ) from h2_sumet_cent of the simulation ( all events,
// z weight included ). x bins with fewer than min_sim simulation events are dropped; the fraction of data
// events of the class lost that way is printed and drawn in the legend when it is above 1 %.
// Output:
//   plots/rc/rc_sumet_width_<tag>_<set>_r0X_<z>.pdf          sigma against centrality: data, weighted HIJING,
//                                                           HIJING in its own centrality classes; ratio to data
//   plots/rc/rc_sumet_dist_<tag>_<set>_r0X_cent<lo>-<hi>_<z>.pdf   distributions for dist_classes
// Errors: the cones of one event ( 10 in the v2 pass ) are correlated and the weighted simulation sums a few
// events with large weights, so the drawn statistical errors ( independent entries ) are lower limits.
#ifndef _PLOT_RC_SUMET_C_
#define _PLOT_RC_SUMET_C_

#include "sphenix_plot.h"

#include <TFile.h>
#include <TGraphErrors.h>
#include <TH1.h>
#include <TH2.h>

#include <cmath>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

namespace RcSumEt
{
    // simulation cone distribution for one data centrality class; returns the lost data fraction
    inline double Weighted( TH2 * h2_data_cx, TH2 * h2_sim_cx, TH2 * h2x_sim, const int cent_lo, const int cent_hi,
                            const double min_sim, TH1D * h_out )
    {
        const int nx = h2x_sim -> GetNbinsX();
        const int ny = h2x_sim -> GetNbinsY();
        std::vector< double > content( ny + 2, 0. );
        std::vector< double > error2( ny + 2, 0. );
        double n_class = 0;
        double n_lost = 0;
        for ( int ix = 1; ix <= nx; ++ix )
        {
            const double n_data = h2_data_cx -> Integral( cent_lo + 1, cent_hi, ix, ix );
            if ( n_data <= 0 ) { continue; }
            const double n_sim = h2_sim_cx -> Integral( 0, h2_sim_cx -> GetNbinsX() + 1, ix, ix );
            n_class += n_data;
            if ( n_sim < min_sim )
            {
                n_lost += n_data;
                continue;
            }
            const double w = n_data / n_sim;
            for ( int iy = 0; iy <= ny + 1; ++iy )
            {
                const double v = h2x_sim -> GetBinContent( ix, iy );
                content[ iy ] += w * v;
                error2[ iy ] += w * w * v;
            }
        }
        for ( int iy = 0; iy <= ny + 1; ++iy )
        {
            h_out -> SetBinContent( iy, content[ iy ] );
            h_out -> SetBinError( iy, std::sqrt( error2[ iy ] ) );
        }
        return n_class > 0 ? n_lost / n_class : 1.;
    }

    // standard deviation and its error for independent entries, from a weighted histogram
    inline void Width( TH1 * h, double & sigma, double & error )
    {
        sigma = h -> GetStdDev();
        const double n_eff = h -> GetEffectiveEntries();
        error = n_eff > 1 ? sigma / std::sqrt( 2. * n_eff ) : 0.;
    }
}

int plot_rc_sumet( const std::string & data_file = "ppg04hists_data.root",
                   const std::string & sim_file = "ppg04hists_sim_hijing.root",
                   const std::string & tag = "auau",
                   const std::string & system = "Au+Au #sqrt{s_{NN}} = 200 GeV",
                   const std::string & set = "sub1",
                   const int radius = 4,
                   const int cent_step = 10,
                   const int cent_max = 80,
                   const std::string & dist_classes = "0-10,30-40,60-70",
                   const double min_sim = 20,
                   const std::string & zclass = "z60" )
{
    PlotUtils::SetStyle();
    auto * f_data = TFile::Open( data_file.c_str() );
    auto * f_sim = TFile::Open( sim_file.c_str() );
    if ( !f_data || f_data -> IsZombie() || !f_sim || f_sim -> IsZombie() )
    {
        std::cout << "plot_rc_sumet - cannot open " << data_file << " or " << sim_file << std::endl;
        return 1;
    }
    auto * d_data = f_data -> GetDirectory( zclass.c_str() );
    auto * d_sim = f_sim -> GetDirectory( zclass.c_str() );
    if ( !d_data || !d_sim )
    {
        std::cout << "plot_rc_sumet - no directory " << zclass << std::endl;
        return 1;
    }
    const std::string r = Form( "r%02d", radius );
    const std::string name = set + "_" + r;
    auto * h2_data_cx = dynamic_cast< TH2 * >( d_data -> Get( "h2_sumet_cent" ) );
    auto * h2_sim_cx = dynamic_cast< TH2 * >( d_sim -> Get( "h2_sumet_cent" ) );
    auto * h2_data_rc = dynamic_cast< TH2 * >( d_data -> Get( ( "h2_rc_" + name ).c_str() ) );
    auto * h2_sim_rc = dynamic_cast< TH2 * >( d_sim -> Get( ( "h2_rc_" + name ).c_str() ) );
    auto * h2x_sim = dynamic_cast< TH2 * >( d_sim -> Get( ( "h2x_rc_" + name ).c_str() ) );
    if ( !h2_data_cx || !h2_sim_cx || !h2_data_rc || !h2_sim_rc || !h2x_sim )
    {
        std::cout << "plot_rc_sumet - missing histograms for " << name << " ( inputs must be from PPG04Hists_v2.C )" << std::endl;
        return 1;
    }
    if ( h2_data_cx -> GetNbinsY() != h2x_sim -> GetNbinsX()
         || std::abs( h2_data_cx -> GetYaxis() -> GetXmax() - h2x_sim -> GetXaxis() -> GetXmax() ) > 1e-6 )
    {
        std::cout << "plot_rc_sumet - data and simulation have different sum-E_T axes" << std::endl;
        return 1;
    }
    const bool raw = ( set == "raw" );
    const std::string zlabel = Form( "|z_{vtx}| < %s cm", zclass.substr( 1 ).c_str() );
    const std::string cone_label = Form( "Random cones R = 0.%d, %s", radius, zlabel.c_str() );
    const std::string set_label = raw ? "Unsubtracted" : ( set == "sub1" ? "Iterative subtraction" : ( set == "mult" ? "#Sigma E_{T} - #rho_{M} N" : "Tower #rho subtraction" ) );
    auto weighted_hist = [ & ]( const int lo, const int hi, double & lost ) -> TH1D *
    {
        auto * h = new TH1D( Form( "h_w_%d_%d", lo, hi ), "", h2x_sim -> GetNbinsY(), h2x_sim -> GetYaxis() -> GetXmin(), h2x_sim -> GetYaxis() -> GetXmax() );
        h -> SetDirectory( nullptr );
        lost = RcSumEt::Weighted( h2_data_cx, h2_sim_cx, h2x_sim, lo, hi, min_sim, h );
        return h;
    };

    // widths against centrality
    auto * g_data = new TGraphErrors();
    auto * g_wgt = new TGraphErrors();
    auto * g_own = new TGraphErrors();
    auto * g_ratio_wgt = new TGraphErrors();
    auto * g_ratio_own = new TGraphErrors();
    double ymax = 0;
    double lost_max = 0;
    std::cout << "centrality  sigma data  HIJING weighted  HIJING own centrality  weighted/data  lost data fraction" << std::endl;
    for ( int c = 0; c < cent_max; c += cent_step )
    {
        const double x = c + 0.5 * cent_step;
        auto * p_data = h2_data_rc -> ProjectionY( "p_data", c + 1, c + cent_step );
        auto * p_own = h2_sim_rc -> ProjectionY( "p_own", c + 1, c + cent_step );
        double lost = 0;
        auto * h_wgt = weighted_hist( c, c + cent_step, lost );
        double s_data = 0, e_data = 0, s_own = 0, e_own = 0, s_wgt = 0, e_wgt = 0;
        RcSumEt::Width( p_data, s_data, e_data );
        RcSumEt::Width( p_own, s_own, e_own );
        RcSumEt::Width( h_wgt, s_wgt, e_wgt );
        const bool have_data = p_data -> GetEntries() > 20 && s_data > 0;
        if ( have_data )
        {
            g_data -> SetPoint( g_data -> GetN(), x, s_data );
            g_data -> SetPointError( g_data -> GetN() - 1, 0, e_data );
            ymax = std::max( ymax, s_data );
        }
        if ( have_data && h_wgt -> GetEffectiveEntries() > 20 && lost < 0.5 )
        {
            g_wgt -> SetPoint( g_wgt -> GetN(), x, s_wgt );
            g_wgt -> SetPointError( g_wgt -> GetN() - 1, 0, e_wgt );
            g_ratio_wgt -> SetPoint( g_ratio_wgt -> GetN(), x, s_wgt / s_data );
            g_ratio_wgt -> SetPointError( g_ratio_wgt -> GetN() - 1, 0, s_wgt / s_data * std::hypot( e_wgt / s_wgt, e_data / s_data ) );
            lost_max = std::max( lost_max, lost );
        }
        if ( have_data && p_own -> GetEntries() > 20 )
        {
            g_own -> SetPoint( g_own -> GetN(), x, s_own );
            g_own -> SetPointError( g_own -> GetN() - 1, 0, e_own );
            g_ratio_own -> SetPoint( g_ratio_own -> GetN(), x, s_own / s_data );
            g_ratio_own -> SetPointError( g_ratio_own -> GetN() - 1, 0, s_own / s_data * std::hypot( e_own / s_own, e_data / s_data ) );
        }
        std::cout << Form( "%3d-%3d  %.3f +- %.3f  %.3f +- %.3f  %.3f +- %.3f  %.3f  %.4f", c, c + cent_step, s_data, e_data, s_wgt, e_wgt,
                           s_own, e_own, s_data > 0 ? s_wgt / s_data : 0., lost ) << std::endl;
        delete p_data;
        delete p_own;
        delete h_wgt;
    }
    auto style = []( TGraph * g, const int color, const int marker )
    {
        g -> SetMarkerStyle( marker );
        g -> SetMarkerColor( PlotUtils::Color( color ) );
        g -> SetLineColor( PlotUtils::Color( color ) );
    };
    style( g_data, 0, 20 );
    style( g_wgt, 1, 25 );
    style( g_own, 2, 27 );
    style( g_ratio_wgt, 1, 25 );
    style( g_ratio_own, 2, 27 );
    g_own -> SetMarkerSize( 1.6 );
    g_ratio_own -> SetMarkerSize( 1.6 );

    auto * c_width = new TCanvas( "c_rc_sumet_width", "", 500, 700 );
    const auto pads = PlotUtils::MakeRatioPads( c_width, 0.30 );
    pads.first -> cd();
    auto * frame = pads.first -> DrawFrame( 0, 0, cent_max, 2.0 * ymax );
    frame -> SetTitle( Form( ";;#sigma( %s ) [GeV]", raw ? "#Sigma E_{T}^{cone}" : "#delta E_{T}" ) );
    frame -> GetXaxis() -> SetLabelSize( 0 );
    g_own -> Draw( "P" );
    g_wgt -> Draw( "P" );
    g_data -> Draw( "P" );
    PlotUtils::DrawLabel( PlotUtils::kInternal, { system, cone_label, set_label }, 0.20, 0.87, 0.045, 0.06 );
    auto * legend = PlotUtils::MakeLegend( 0.40, 0.44, 0.93, 0.62, 0.038 );
    legend -> AddEntry( g_data, "Data", "p" );
    legend -> AddEntry( g_wgt, "HIJING, #Sigma E'_{T} weighted", "p" );
    legend -> AddEntry( g_own, "HIJING, own centrality", "p" );
    legend -> Draw();
    pads.first -> RedrawAxis();
    pads.second -> cd();
    auto * frame_ratio = pads.second -> DrawFrame( 0, 0.5, cent_max, 1.5 );
    frame_ratio -> SetTitle( ";Centrality [%];HIJING / data" );
    PlotUtils::StyleRatioAxes( frame_ratio, "HIJING / data", 0.5, 1.5 );
    PlotUtils::DrawUnity( 0, cent_max );
    g_ratio_own -> Draw( "P" );
    g_ratio_wgt -> Draw( "P" );
    pads.second -> RedrawAxis();
    PlotUtils::Save( c_width, Form( "plots/rc/rc_sumet_width_%s_%s_%s.pdf", tag.c_str(), name.c_str(), zclass.c_str() ) );
    if ( lost_max > 0.01 )
    {
        std::cout << "plot_rc_sumet - up to " << Form( "%.1f", 100 * lost_max ) << " % of the data events of a class have no simulation at their sum E_T" << std::endl;
    }

    // distributions for selected classes
    std::stringstream stream( dist_classes );
    std::string item;
    int index = 0;
    while ( std::getline( stream, item, ',' ) )
    {
        const auto dash = item.find( '-' );
        if ( dash == std::string::npos ) { continue; }
        const int lo = std::stoi( item.substr( 0, dash ) );
        const int hi = std::stoi( item.substr( dash + 1 ) );
        auto * h_data = h2_data_rc -> ProjectionY( Form( "h_data_%d", index ), lo + 1, hi );
        double lost = 0;
        auto * h_sim = weighted_hist( lo, hi, lost );
        if ( h_data -> Integral() <= 0 || h_sim -> Integral() <= 0 )
        {
            std::cout << "plot_rc_sumet - no entries for " << item << std::endl;
            continue;
        }
        h_data -> Sumw2();
        const double sigma = h_data -> GetStdDev();
        const double mean = h_data -> GetMean();
        // bin width about sigma / 4 on the 0.1 GeV ( 0.25 GeV raw ) grid
        const int rebin = std::max( 1, static_cast< int >( 0.25 * sigma / h_data -> GetBinWidth( 1 ) ) );
        h_data -> Rebin( rebin );
        h_sim -> Rebin( rebin );
        h_data -> Scale( 1. / h_data -> Integral(), "width" );
        h_sim -> Scale( 1. / h_sim -> Integral(), "width" );
        const double x_lo = mean - 5 * sigma;
        const double x_hi = mean + 9 * sigma;
        const double peak = h_data -> GetMaximum();
        PlotUtils::SetHistStyle( h_data, 0 );
        h_sim -> SetLineColor( PlotUtils::Color( 1 ) );
        h_sim -> SetLineWidth( 2 );
        h_sim -> SetFillColorAlpha( PlotUtils::Color( 1 ), 0.35 );
        h_sim -> SetMarkerSize( 0 );

        auto * c_dist = new TCanvas( Form( "c_rc_sumet_dist_%d", index ), "", 500, 700 );
        const auto dpads = PlotUtils::MakeRatioPads( c_dist, 0.30 );
        dpads.first -> cd();
        dpads.first -> SetLogy();
        auto * dframe = dpads.first -> DrawFrame( x_lo, peak * 2e-6, x_hi, peak * 1e6 );
        dframe -> SetTitle( ";;Probability density [GeV^{-1}]" );
        dframe -> GetXaxis() -> SetLabelSize( 0 );
        h_sim -> Draw( "HIST SAME" );
        h_data -> Draw( "PE SAME" );
        PlotUtils::DrawLabel( PlotUtils::kInternal, { system, cone_label, Form( "%s, %d-%d %%", set_label.c_str(), lo, hi ) }, 0.20, 0.87, 0.045, 0.06 );
        auto * dlegend = PlotUtils::MakeLegend( 0.47, 0.50, 0.90, 0.64, 0.032 );
        dlegend -> AddEntry( h_data, Form( "Data, #sigma = %.2f GeV", sigma ), "p" );
        dlegend -> AddEntry( h_sim, Form( "HIJING, #sigma = %.2f GeV", h_sim -> GetStdDev() ), "f" );
        if ( lost > 0.01 ) { dlegend -> AddEntry( static_cast< TObject * >( nullptr ), Form( "%.0f %% of data not covered", 100 * lost ), "" ); }
        dlegend -> Draw();
        dpads.first -> RedrawAxis();
        dpads.second -> cd();
        auto * dframe_ratio = dpads.second -> DrawFrame( x_lo, 0, x_hi, 2 );
        dframe_ratio -> SetTitle( Form( ";%s [GeV];HIJING / data", raw ? "#Sigma E_{T}^{cone}" : "#delta E_{T}" ) );
        PlotUtils::StyleRatioAxes( dframe_ratio, "HIJING / data", 0, 2 );
        PlotUtils::DrawUnity( x_lo, x_hi );
        auto * h_ratio = dynamic_cast< TH1 * >( h_sim -> Clone( Form( "h_ratio_%d", index ) ) );
        h_ratio -> Divide( h_data );
        h_ratio -> SetFillStyle( 0 );
        h_ratio -> SetMarkerStyle( 25 );
        h_ratio -> SetMarkerSize( 0.9 );
        h_ratio -> SetMarkerColor( PlotUtils::Color( 1 ) );
        h_ratio -> Draw( "PE SAME" );
        dpads.second -> RedrawAxis();
        PlotUtils::Save( c_dist, Form( "plots/rc/rc_sumet_dist_%s_%s_cent%d-%d_%s.pdf", tag.c_str(), name.c_str(), lo, hi, zclass.c_str() ) );
        ++index;
    }
    return 0;
}

#endif  // _PLOT_RC_SUMET_C_
