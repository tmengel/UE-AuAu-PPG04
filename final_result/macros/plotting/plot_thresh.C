// plot_thresh.C
// Minimum tower E_T threshold study from the output of macros/analysis/PPG04Thresh.C: width of the
// random-cone sum of towers above threshold against the threshold, for one centrality interval and radius.
// Curves: the cone at its real position; a cone of the same towers-per-layer count at random positions
// ( "shuffled", no spatial correlation ); the Poisson form sqrt( <N> ( sigma^2 + mu^2 ) ) and the general
// random-sum form sqrt( <N> sigma^2 + Var( N ) mu^2 ) with N the number of towers above threshold in the
// shuffled cone and mu, sigma the mean and RMS of one tower above threshold. Lower panel: Var( N ) / <N>,
// 1 for a Poisson number of sources. All variances are evaluated in 1 % centrality bins and averaged with
// the number of cones, because the mean of the unsubtracted sum moves with centrality. The first point
// ( drawn at -0.1 GeV ) is "no threshold".
// Output: plots/thresh/thresh_<tag>_r0X_cent<lo>-<hi>.pdf, and a table on stdout.
#ifndef _PLOT_THRESH_C_
#define _PLOT_THRESH_C_

#include "sphenix_plot.h"

#include <TFile.h>
#include <TGraph.h>
#include <TH1.h>
#include <TProfile.h>

#include <algorithm>
#include <cmath>
#include <iostream>
#include <string>
#include <vector>

namespace PlotThresh
{
    // entries-weighted average over 1 % bins of the mean and of the variance of a profile with option S
    inline void average( TProfile * p, const int lo, const int hi, double & mean, double & variance )
    {
        double w = 0;
        mean = 0;
        variance = 0;
        for ( int bin = lo + 1; bin <= hi; ++bin )
        {
            const double n = p -> GetBinEntries( bin );
            if ( n < 2 )
            {
                continue;
            }
            w += n;
            mean += n * p -> GetBinContent( bin );
            variance += n * p -> GetBinError( bin ) * p -> GetBinError( bin );
        }
        if ( w > 0 )
        {
            mean /= w;
            variance /= w;
        }
    }
}  // namespace PlotThresh

int plot_thresh( const std::string & infile = "ppg04thresh.root",
                 const std::string & tag = "auau_data",
                 const std::string & system = "Au+Au #sqrt{s_{NN}} = 200 GeV",
                 const int radius10 = 4,
                 const int cent_lo = 0,
                 const int cent_hi = 10,
                 const bool simulation = false )
{
    PlotUtils::SetStyle();
    auto * f = TFile::Open( infile.c_str() );
    if ( !f || f -> IsZombie() )
    {
        std::cout << "plot_thresh - cannot open " << infile << std::endl;
        return 1;
    }
    auto * h_thresholds = dynamic_cast< TH1 * >( f -> Get( "h_thresholds" ) );
    if ( !h_thresholds )
    {
        std::cout << "plot_thresh - no h_thresholds" << std::endl;
        return 1;
    }
    const int nthr = h_thresholds -> GetNbinsX();
    // hadd sums the stored threshold values: divide by the number of merged jobs ( one SetBinContent per bin and job )
    const double njobs = std::max( 1.0, h_thresholds -> GetEntries() / h_thresholds -> GetNbinsX() );
    const std::vector< std::string > names = { "Cones", "Shuffled cones", "#sqrt{#LTN#GT(#sigma^{2}+#mu^{2})}", "#sqrt{#LTN#GT#sigma^{2}+Var(N)#mu^{2}}" };
    std::vector< TGraph * > g_sigma;
    for ( unsigned int i = 0; i < names.size(); ++i )
    {
        g_sigma.push_back( new TGraph() );
    }
    auto * g_fano_cone = new TGraph();
    auto * g_fano_shuf = new TGraph();
    double ymax = 0;
    std::cout << "threshold  occupancy  <N>  Var(N)/<N> cone  shuffled   mu  sigma   sigma_cone  shuffled  Poisson  general" << std::endl;
    for ( int t = 0; t < nthr; ++t )
    {
        const std::string rtag = Form( "t%d_r%02d", t, radius10 );
        auto * p_sum = dynamic_cast< TProfile * >( f -> Get( ( "p_sum_" + rtag ).c_str() ) );
        auto * p_n = dynamic_cast< TProfile * >( f -> Get( ( "p_n_" + rtag ).c_str() ) );
        auto * p_shsum = dynamic_cast< TProfile * >( f -> Get( ( "p_shsum_" + rtag ).c_str() ) );
        auto * p_shn = dynamic_cast< TProfile * >( f -> Get( ( "p_shn_" + rtag ).c_str() ) );
        auto * p_tow = dynamic_cast< TProfile * >( f -> Get( Form( "p_tow_t%d", t ) ) );
        auto * p_occ = dynamic_cast< TProfile * >( f -> Get( Form( "p_occ_t%d", t ) ) );
        if ( !p_sum || !p_n || !p_shsum || !p_shn || !p_tow || !p_occ )
        {
            std::cout << "plot_thresh - missing profiles for " << rtag << std::endl;
            return 1;
        }
        double m = 0;
        double v_sum = 0;
        double v_shsum = 0;
        double n_cone = 0;
        double v_n = 0;
        double n_shuf = 0;
        double v_shn = 0;
        double mu = 0;
        double var = 0;
        double occ = 0;
        double dummy = 0;
        PlotThresh::average( p_sum, cent_lo, cent_hi, m, v_sum );
        PlotThresh::average( p_shsum, cent_lo, cent_hi, m, v_shsum );
        PlotThresh::average( p_n, cent_lo, cent_hi, n_cone, v_n );
        PlotThresh::average( p_shn, cent_lo, cent_hi, n_shuf, v_shn );
        PlotThresh::average( p_tow, cent_lo, cent_hi, mu, var );
        PlotThresh::average( p_occ, cent_lo, cent_hi, occ, dummy );
        const double x = ( t == 0 ) ? -0.1 : h_thresholds -> GetBinContent( t + 1 ) / njobs;
        const double values[ 4 ] = { std::sqrt( v_sum ), std::sqrt( v_shsum ), std::sqrt( n_shuf * ( var + mu * mu ) ), std::sqrt( n_shuf * var + v_shn * mu * mu ) };
        for ( int i = 0; i < 4; ++i )
        {
            g_sigma[ i ] -> SetPoint( t, x, values[ i ] );
            ymax = std::max( ymax, values[ i ] );
        }
        g_fano_cone -> SetPoint( t, x, n_cone > 0 ? v_n / n_cone : 0 );
        g_fano_shuf -> SetPoint( t, x, n_shuf > 0 ? v_shn / n_shuf : 0 );
        std::cout << Form( "%7.2f  %6.3f  %6.2f  %6.3f  %6.3f  %6.3f %6.3f   %6.3f  %6.3f  %6.3f  %6.3f", x, occ, n_cone, n_cone > 0 ? v_n / n_cone : 0,
                           n_shuf > 0 ? v_shn / n_shuf : 0, mu, std::sqrt( var ), values[ 0 ], values[ 1 ], values[ 2 ], values[ 3 ] ) << std::endl;
    }

    auto * c_thresh = new TCanvas( "c_thresh", "", 500, 700 );
    const auto pads = PlotUtils::MakeRatioPads( c_thresh, 0.30 );
    pads.first -> cd();
    auto * frame = pads.first -> DrawFrame( -0.2, 0, 1.1, 1.75 * ymax );
    frame -> SetTitle( ";;#sigma( cone #Sigma E_{T} ) [GeV]" );
    frame -> GetXaxis() -> SetLabelSize( 0 );
    const int styles[ 4 ] = { 20, 24, 0, 0 };
    for ( int i = 0; i < 4; ++i )
    {
        g_sigma[ i ] -> SetLineColor( PlotUtils::Color( i ) );
        g_sigma[ i ] -> SetMarkerColor( PlotUtils::Color( i ) );
        g_sigma[ i ] -> SetLineWidth( 2 );
        if ( styles[ i ] )
        {
            g_sigma[ i ] -> SetMarkerStyle( styles[ i ] );
            g_sigma[ i ] -> Draw( "P" );
        }
        else
        {
            g_sigma[ i ] -> SetLineStyle( i == 2 ? 1 : 7 );
            g_sigma[ i ] -> Draw( "L" );
        }
    }
    PlotUtils::DrawLabel( simulation ? PlotUtils::kSimulation : PlotUtils::kInternal,
                          { system, Form( "Random cones R = 0.%d, %d-%d %%", radius10, cent_lo, cent_hi ), "Towers above threshold, unsubtracted" },
                          0.20, 0.87, 0.045, 0.06 );
    auto * legend = PlotUtils::MakeLegend( 0.22, 0.07, 0.70, 0.36, 0.04 );
    for ( int i = 0; i < 4; ++i )
    {
        legend -> AddEntry( g_sigma[ i ], names[ i ].c_str(), styles[ i ] ? "p" : "l" );
    }
    legend -> Draw();
    pads.first -> RedrawAxis();

    pads.second -> cd();
    auto * ratio = pads.second -> DrawFrame( -0.2, 0, 1.1, 2.4 );
    ratio -> SetTitle( ";Tower E_{T} threshold [GeV];Var(N) / #LTN#GT" );
    PlotUtils::StyleRatioAxes( ratio, "Var(N) / #LTN#GT", 0, 2.4 );
    PlotUtils::DrawUnity( -0.2, 1.1 );
    g_fano_cone -> SetMarkerStyle( 20 );
    g_fano_shuf -> SetMarkerStyle( 24 );
    g_fano_shuf -> SetMarkerColor( PlotUtils::Color( 1 ) );
    g_fano_cone -> Draw( "P" );
    g_fano_shuf -> Draw( "P" );
    pads.second -> RedrawAxis();

    PlotUtils::Save( c_thresh, Form( "plots/thresh/thresh_%s_r%02d_cent%d-%d.pdf", tag.c_str(), radius10, cent_lo, cent_hi ) );
    return 0;
}

#endif
