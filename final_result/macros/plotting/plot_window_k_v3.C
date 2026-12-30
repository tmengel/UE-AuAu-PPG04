// plot_window_k_v3.C
// Window exponent k against centrality for two estimators of the window width and four point weightings.
// Estimators ( from p_winsig_<set>_<n>x<m>, option S: mean and RMS of the per-event window sigma per 1 % bin ):
//   mean:      < sigma_evt >, the default of plot_window_k.C. The per-event standard deviation is a biased
//              estimator: E[ s ] = sigma ( 1 - 1 / ( 4 nu ) ) for nu effective independent windows per event, so the
//              largest windows ( about 10 independent positions ) come out low by a few percent;
//   quadratic: sqrt( < sigma_evt^2 > ), the width of the pooled distribution with the event mean removed. Unbiased
//              in the variance, and the quantity that the pair sum of the correlator predicts.
// Weightings of the fit sigma = sigma_1 ( n m )^k:
//   stat:      chi2 in linear space with the statistical error of the mean ( default so far; the relative errors
//              rise from 1e-4 at 1x1 to 4e-4 at 12x12, so the absolute errors rise by a factor of 50 and the fit is
//              fixed by the smallest windows );
//   rel:       chi2 in linear space with equal relative errors;
//   abs:       chi2 in linear space with equal absolute errors ( fixed by the largest windows );
//   log:       unweighted straight line in ( ln nm, ln sigma ).
// Output: plots/window/window_k_weights_<tag>_<zclass>.pdf and KW lines:
//   KW <tag> <set> <class> k[ mean ]: stat rel abs log | k[ quadratic ]: stat rel abs log | bias of the mean at 1x1, 5x6, 12x12
#ifndef _PLOT_WINDOW_K_V3_C_
#define _PLOT_WINDOW_K_V3_C_

#include "sphenix_plot.h"

#include <TF1.h>
#include <TFile.h>
#include <TGraphErrors.h>
#include <TH1.h>
#include <TLine.h>
#include <TProfile.h>

#include <cmath>
#include <iostream>
#include <string>
#include <utility>
#include <vector>

namespace PlotWindowKv3
{
    const std::vector< std::pair< int, int > > k_windows = {
        { 1, 1 }, { 2, 2 }, { 3, 3 }, { 3, 4 }, { 4, 4 }, { 5, 5 }, { 5, 6 }, { 6, 6 }, { 7, 7 }, { 7, 8 },
        { 8, 8 }, { 9, 9 }, { 9, 10 }, { 10, 10 }, { 11, 11 }, { 11, 12 }, { 12, 12 } };

    // mean, quadratic mean and statistical error of the mean of the per-event window sigma in a class
    bool Point( TDirectory * dir, const std::string & set, const std::pair< int, int > & w, const int clo, const int chi,
                double & mean, double & quad, double & err )
    {
        auto * p = dynamic_cast< TProfile * >( dir -> Get( Form( "p_winsig_%s_%dx%d", set.c_str(), w.first, w.second ) ) );
        if ( !p ) { return false; }
        double n = 0;
        double s1 = 0;
        double s2 = 0;
        for ( int bin = clo + 1; bin <= chi; ++bin )
        {
            const double entries = p -> GetBinEntries( bin );
            if ( entries <= 0 ) { continue; }
            const double m = p -> GetBinContent( bin );
            const double rms = p -> GetBinError( bin );
            n += entries;
            s1 += entries * m;
            s2 += entries * ( m * m + rms * rms );
        }
        if ( n < 20 ) { return false; }
        mean = s1 / n;
        quad = std::sqrt( s2 / n );
        err = std::sqrt( std::max( 0., s2 / n - mean * mean ) / n );
        return true;
    }

    // weight: 0 stat, 1 equal relative, 2 equal absolute, 3 unweighted in log-log
    double Fit( const std::vector< double > & area, const std::vector< double > & sigma, const std::vector< double > & err, const int weight )
    {
        const int n = area.size();
        if ( weight == 3 )
        {
            double sx = 0;
            double sy = 0;
            double sxx = 0;
            double sxy = 0;
            for ( int i = 0; i < n; ++i )
            {
                const double x = std::log( area[ i ] );
                const double y = std::log( sigma[ i ] );
                sx += x;
                sy += y;
                sxx += x * x;
                sxy += x * y;
            }
            return ( n * sxy - sx * sy ) / ( n * sxx - sx * sx );
        }
        TGraphErrors g;
        for ( int i = 0; i < n; ++i )
        {
            g.SetPoint( i, area[ i ], sigma[ i ] );
            g.SetPointError( i, 0, ( weight == 0 ) ? err[ i ] : ( ( weight == 1 ) ? 0.01 * sigma[ i ] : 0.01 * sigma[ 0 ] ) );
        }
        TF1 fit( "f_power_kv3", "[0] * pow( x, [1] )", 0.8, 200 );
        fit.SetParameters( sigma[ 0 ] / std::sqrt( area[ 0 ] ), 0.5 );
        g.Fit( &fit, "QN0" );
        return fit.GetParameter( 1 );
    }
}  // namespace PlotWindowKv3

int plot_window_k_v3( const std::string & infile = "ppg04hists.root",
                      const std::string & tag = "auau_data",
                      const std::string & system = "Au+Au #sqrt{s_{NN}} = 200 GeV",
                      const std::string & set = "rho",
                      const int class_width = 10,
                      const int cent_max = 80,
                      const std::string & zclass = "z60" )
{
    PlotUtils::SetStyle();
    auto * f = TFile::Open( infile.c_str() );
    if ( !f || f -> IsZombie() )
    {
        std::cout << "plot_window_k_v3 - cannot open " << infile << std::endl;
        return 1;
    }
    auto * dir = f -> GetDirectory( zclass.c_str() );
    if ( !dir )
    {
        std::cout << "plot_window_k_v3 - no directory " << zclass << std::endl;
        return 1;
    }
    // drawn: mean / stat ( default so far ), mean / rel, quadratic / stat, quadratic / rel, quadratic / log
    const int k_ndraw = 5;
    const int draw_est[ k_ndraw ] = { 0, 0, 1, 1, 1 };
    const int draw_w[ k_ndraw ] = { 0, 1, 0, 1, 2 };
    const char * draw_label[ k_ndraw ] = { "#LT#sigma#GT, statistical weights", "#LT#sigma#GT, equal relative weights",
                                           "#sqrt{#LT#sigma^{2}#GT}, statistical weights", "#sqrt{#LT#sigma^{2}#GT}, equal relative weights",
                                           "#sqrt{#LT#sigma^{2}#GT}, equal absolute weights" };
    TGraph * g[ k_ndraw ];
    for ( int i = 0; i < k_ndraw; ++i ) { g[ i ] = new TGraph(); }
    for ( int clo = 0; clo < cent_max; clo += class_width )
    {
        const int chi = clo + class_width;
        std::vector< double > area;
        std::vector< double > mean;
        std::vector< double > quad;
        std::vector< double > err;
        double bias[ 3 ] = { 0, 0, 0 };
        for ( const auto & w : PlotWindowKv3::k_windows )
        {
            double m = 0;
            double q = 0;
            double e = 0;
            if ( !PlotWindowKv3::Point( dir, set, w, clo, chi, m, q, e ) ) { continue; }
            area.push_back( w.first * w.second );
            mean.push_back( m );
            quad.push_back( q );
            err.push_back( e );
            if ( w.first == 1 ) { bias[ 0 ] = m / q - 1; }
            if ( w.first == 5 && w.second == 6 ) { bias[ 1 ] = m / q - 1; }
            if ( w.first == 12 ) { bias[ 2 ] = m / q - 1; }
        }
        if ( area.size() < 4 ) { continue; }
        double k[ 2 ][ 4 ];
        for ( int weight = 0; weight < 4; ++weight )
        {
            k[ 0 ][ weight ] = PlotWindowKv3::Fit( area, mean, err, weight );
            k[ 1 ][ weight ] = PlotWindowKv3::Fit( area, quad, err, weight );
        }
        for ( int i = 0; i < k_ndraw; ++i ) { g[ i ] -> SetPoint( g[ i ] -> GetN(), clo + 0.5 * class_width, k[ draw_est[ i ] ][ draw_w[ i ] ] ); }
        std::cout << Form( "KW %s %s %d-%d mean: %.4f %.4f %.4f %.4f | quad: %.4f %.4f %.4f %.4f | bias %.4f %.4f %.4f",
                           tag.c_str(), set.c_str(), clo, chi, k[ 0 ][ 0 ], k[ 0 ][ 1 ], k[ 0 ][ 2 ], k[ 0 ][ 3 ],
                           k[ 1 ][ 0 ], k[ 1 ][ 1 ], k[ 1 ][ 2 ], k[ 1 ][ 3 ], bias[ 0 ], bias[ 1 ], bias[ 2 ] ) << std::endl;
    }
    auto * c_k = new TCanvas( "c_window_k_weights", "", 500, 500 );
    auto * frame = c_k -> DrawFrame( 0, 0.34, cent_max, 0.66 );
    frame -> SetTitle( ";Centrality [%];Exponent k" );
    auto * unity = new TLine( 0, 0.5, cent_max, 0.5 );
    unity -> SetLineStyle( 2 );
    unity -> SetLineColor( kGray + 2 );
    unity -> Draw();
    auto * leg = PlotUtils::MakeLegend( 0.20, 0.19, 0.92, 0.19 + 0.042 * k_ndraw, 0.032 );
    for ( int i = 0; i < k_ndraw; ++i )
    {
        g[ i ] -> SetMarkerStyle( PlotUtils::Marker( i ) );
        g[ i ] -> SetMarkerColor( PlotUtils::Color( i ) );
        g[ i ] -> SetLineColor( PlotUtils::Color( i ) );
        if ( PlotUtils::Marker( i ) == 33 ) { g[ i ] -> SetMarkerSize( 1.7 ); }
        g[ i ] -> Draw( "P SAME" );
        leg -> AddEntry( g[ i ], draw_label[ i ], "p" );
    }
    leg -> Draw();
    std::string setlabel = ( set == "rho" ) ? "#rho method" : ( ( set == "sub1" ) ? "Iterative" : set );
    PlotUtils::DrawLabel( PlotUtils::kInternal,
                          { system, Form( "Calorimeter windows, %s, |z_{vtx}| < %s cm", setlabel.c_str(), zclass.substr( 1 ).c_str() ),
                            "#sigma^{n#timesm} = #sigma_{1} (n m)^{k}" } );
    gPad -> RedrawAxis();
    PlotUtils::Save( c_k, Form( "plots/window/window_k_weights_%s_%s.pdf", tag.c_str(), zclass.c_str() ) );
    return 0;
}

#endif  // _PLOT_WINDOW_K_V3_C_
