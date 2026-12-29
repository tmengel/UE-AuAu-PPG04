// plot_rc_dist_v2.C -- v2 of plot_rc_dist.C ( 2026-12-28; v1 stays as the earlier figures used it ).
// Random-cone delta E_T distributions in centrality classes with two fits, from the output of
// macros/analysis/PPG04Hists_v2.C:
//   dashed: single Gamma function shifted to zero mean ( v1 ),
//     f( x ) = A b / Gamma( p ) ( b x + p )^( p - 1 ) exp( -( b x + p ) ),  x > -p / b
//   solid:  the same Gamma function folded with a Gaussian of width s,
//     g( x ) = int f( x - u ) Gauss( u; s ) du.
// Reason for v2: a Gamma function is the distribution of a sum of p independent exponential sources and ends
// at x = -p / b ( the empty cone ). The measured cone also contains what is symmetric around zero: electronic
// noise of about 10^3 towers and the fluctuation of the subtracted background estimate. A single Gamma
// function then needs a large p to follow the core and misses both tails ( in O+O the fitted p rose toward
// peripheral collisions, opposite to a number of sources ). With the Gaussian term, p and b describe the
// asymmetric part only and s the symmetric part.
// Changes besides the model: fit by binned likelihood on the counts ( option L ) so that the tails are not
// ignored, ratio panel data / folded fit, y range fitted to the data.
// Printed per class: sigma, raw cone mean mu_raw ( h2_rc_raw ), fitted p, b, s, sqrt( p / b^2 + s^2 ),
// the ratio mu_raw / ( p / b ) ( 1 if the sources of the Gamma part carry the whole cone E_T ), chi2 / ndf
// of both models over the fit range.
// Output: plots/rc/rc_dist_<tag>_<set>_r0X_<zclass>.pdf
#ifndef _PLOT_RC_DIST_V2_C_
#define _PLOT_RC_DIST_V2_C_

#include "sphenix_plot.h"

#include <TF1.h>
#include <TFile.h>
#include <TH1.h>
#include <TH2.h>
#include <TMath.h>

#include <cmath>
#include <iostream>
#include <string>
#include <vector>

namespace RcDist
{
    // Gamma function with zero mean: par 0 norm, 1 p, 2 b, 3 mean
    inline double Gamma( const double x, const double * par )
    {
        const double t = par[ 2 ] * ( x - par[ 3 ] ) + par[ 1 ];
        if ( t <= 0 ) { return 0.0; }
        return par[ 0 ] * par[ 2 ] * std::exp( ( par[ 1 ] - 1 ) * std::log( t ) - t - TMath::LnGamma( par[ 1 ] ) );
    }

    // folded with a Gaussian of width par 4 ( trapezoid over +- 5 widths )
    inline double GammaGauss( double * x, double * par )
    {
        const double s = par[ 4 ];
        if ( s < 1e-4 ) { return Gamma( x[ 0 ], par ); }
        const int n = 80;
        const double du = 10. * s / n;
        double sum = 0;
        for ( int i = 0; i <= n; ++i )
        {
            const double u = -5. * s + i * du;
            const double w = ( i == 0 || i == n ) ? 0.5 : 1.0;
            sum += w * Gamma( x[ 0 ] - u, par ) * std::exp( -0.5 * u * u / ( s * s ) );
        }
        return sum * du / ( std::sqrt( 2. * TMath::Pi() ) * s );
    }

    // chi2 of a function against a density histogram with errors, bins with content inside [ lo, hi ]
    inline double Chi2( const TH1 * h, TF1 * f, const double lo, const double hi, int & ndf )
    {
        double chi2 = 0;
        ndf = 0;
        for ( int i = 1; i <= h -> GetNbinsX(); ++i )
        {
            const double x = h -> GetBinCenter( i );
            if ( x < lo || x > hi || h -> GetBinError( i ) <= 0 ) { continue; }
            const double d = ( h -> GetBinContent( i ) - f -> Eval( x ) ) / h -> GetBinError( i );
            chi2 += d * d;
            ++ndf;
        }
        return chi2;
    }
}

int plot_rc_dist_v2( const std::string & infile = "ppg04hists.root",
                     const std::string & tag = "auau_data",
                     const std::string & system = "Au+Au #sqrt{s_{NN}} = 200 GeV",
                     const std::string & set = "rho",
                     const int radius = 4,
                     const int rebin = 4,
                     const bool simulation = false,
                     const std::string & zclass = "z60",
                     const std::string & setlabel = "#rho subtraction" )
{
    PlotUtils::SetStyle();
    auto * f = TFile::Open( infile.c_str() );
    if ( !f || f -> IsZombie() )
    {
        std::cout << "plot_rc_dist_v2 - cannot open " << infile << std::endl;
        return 1;
    }
    const std::string r = Form( "r%02d", radius );
    auto * h2 = dynamic_cast< TH2 * >( f -> Get( ( zclass + "/h2_rc_" + set + "_" + r ).c_str() ) );
    auto * h2_raw = dynamic_cast< TH2 * >( f -> Get( ( zclass + "/h2_rc_raw_" + r ).c_str() ) );
    if ( !h2 )
    {
        std::cout << "plot_rc_dist_v2 - missing h2_rc_" << set << "_" << r << std::endl;
        return 1;
    }
    const std::vector< std::pair< int, int > > classes = { { 0, 10 }, { 20, 30 }, { 40, 50 }, { 60, 70 } };

    auto * c_dist = new TCanvas( "c_rc_dist", "", 500, 700 );
    auto pads = PlotUtils::MakeRatioPads( c_dist );
    pads.first -> SetLogy();
    std::vector< TH1 * > hists;
    std::vector< double > counts;
    double xmax = 0;
    double ymin = 1;
    for ( unsigned int i = 0; i < classes.size(); ++i )
    {
        auto * h = h2 -> ProjectionY( Form( "h_dist_%u", i ), classes[ i ].first + 1, classes[ i ].second );
        h -> Rebin( rebin );
        h -> Sumw2();
        counts.push_back( h -> Integral() );
        PlotUtils::SetHistStyle( h, i );
        h -> SetMarkerSize( 0.7 );
        hists.push_back( h );
        xmax = std::max( xmax, h -> GetMean() + 8 * h -> GetStdDev() );
        if ( counts.back() > 0 ) { ymin = std::min( ymin, 20. / ( counts.back() * h -> GetBinWidth( 1 ) ) ); }
    }
    const double xmin = hists[ 0 ] -> GetMean() - 5 * hists[ 0 ] -> GetStdDev();
    pads.first -> cd();
    auto * frame = pads.first -> DrawFrame( xmin, ymin, xmax, 1e6 );
    frame -> SetTitle( ";;Probability density [GeV^{-1}]" );
    frame -> GetXaxis() -> SetLabelSize( 0 );
    pads.second -> cd();
    auto * frame_r = pads.second -> DrawFrame( xmin, 0.5, xmax, 1.5 );
    frame_r -> SetTitle( ";#delta E_{T} [GeV];Data / fit" );
    PlotUtils::StyleRatioAxes( frame_r, simulation ? "Sim. / fit" : "Data / fit", 0.5, 1.5 );
    PlotUtils::DrawUnity( xmin, xmax );
    auto * leg = PlotUtils::MakeLegend( 0.19, 0.50, 0.94, 0.61, 0.030 );
    leg -> SetMargin( 0.10 );
    leg -> SetColumnSeparation( 0.0 );
    leg -> SetNColumns( 2 );
    for ( unsigned int i = 0; i < classes.size(); ++i )
    {
        auto * h = hists[ i ];
        if ( counts[ i ] < 1000 ) { continue; }
        const double mean = h -> GetMean();
        const double sigma = h -> GetStdDev();
        double mu_raw = 0;
        if ( h2_raw )
        {
            auto * h_raw = h2_raw -> ProjectionY( Form( "h_raw_%u", i ), classes[ i ].first + 1, classes[ i ].second );
            mu_raw = h_raw -> GetMean();
            delete h_raw;
        }
        // fit range: bins with at least 20 cones
        double lo = mean;
        double hi = mean;
        for ( int j = 1; j <= h -> GetNbinsX(); ++j )
        {
            if ( h -> GetBinContent( j ) < 20 ) { continue; }
            lo = std::min( lo, h -> GetBinLowEdge( j ) );
            hi = std::max( hi, h -> GetBinLowEdge( j + 1 ) );
        }
        const double width = h -> GetBinWidth( 1 );
        const double p0 = 10;
        // single Gamma function ( width of the Gaussian fixed to 0 ); norm is counts x bin width
        auto * fit_g = new TF1( Form( "f_gamma_%u", i ), RcDist::GammaGauss, lo, hi, 5 );
        fit_g -> SetParameters( counts[ i ] * width, 2 * p0, std::sqrt( 2 * p0 ) / sigma, mean, 0 );
        fit_g -> FixParameter( 4, 0 );
        fit_g -> SetParLimits( 1, 0.5, 5000 );
        h -> Fit( fit_g, "RQNL" );
        // Gamma function folded with a Gaussian: start with half of the variance in each part
        auto * fit = new TF1( Form( "f_gg_%u", i ), RcDist::GammaGauss, lo, hi, 5 );
        fit -> SetParameters( counts[ i ] * width, p0, std::sqrt( 2 * p0 ) / sigma, mean, sigma / std::sqrt( 2. ) );
        fit -> SetParLimits( 1, 0.3, 5000 );
        fit -> SetParLimits( 4, 0.0, 2 * sigma );
        h -> Fit( fit, "RQNL" );
        // to densities
        const double scale = 1.0 / ( counts[ i ] * width );
        h -> Scale( scale );
        fit -> SetParameter( 0, fit -> GetParameter( 0 ) * scale );
        fit_g -> SetParameter( 0, fit_g -> GetParameter( 0 ) * scale );
        int ndf = 0;
        int ndf_g = 0;
        const double chi2 = RcDist::Chi2( h, fit, lo, hi, ndf );
        const double chi2_g = RcDist::Chi2( h, fit_g, lo, hi, ndf_g );
        const double p = fit -> GetParameter( 1 );
        const double b = fit -> GetParameter( 2 );
        const double s = fit -> GetParameter( 4 );

        pads.first -> cd();
        fit -> SetLineColor( PlotUtils::Color( i ) );
        fit -> SetLineWidth( 2 );
        fit_g -> SetLineColor( PlotUtils::Color( i ) );
        fit_g -> SetLineWidth( 1 );
        fit_g -> SetLineStyle( 2 );
        fit -> SetNpx( 400 );
        fit_g -> SetNpx( 400 );
        h -> Draw( "PE SAME" );
        fit_g -> Draw( "SAME" );
        fit -> Draw( "SAME" );
        leg -> AddEntry( h, Form( "%d-%d%%, #sigma = %.2f GeV", classes[ i ].first, classes[ i ].second, sigma ), "p" );

        pads.second -> cd();
        auto * h_ratio = dynamic_cast< TH1 * >( h -> Clone( Form( "h_ratio_%u", i ) ) );
        for ( int j = 1; j <= h_ratio -> GetNbinsX(); ++j )
        {
            const double x = h_ratio -> GetBinCenter( j );
            const double v = ( x > lo && x < hi ) ? fit -> Eval( x ) : 0;
            h_ratio -> SetBinContent( j, v > 0 ? h -> GetBinContent( j ) / v : 0 );
            h_ratio -> SetBinError( j, v > 0 ? h -> GetBinError( j ) / v : 0 );
            if ( v <= 0 ) { h_ratio -> SetBinContent( j, -10 ); }
        }
        h_ratio -> Draw( "PE SAME" );

        std::cout << Form( "FIT %s %s %s %d-%d%%  n %.0f  mean %.3f  sigma %.3f  mu_raw %.2f | gamma: p %.2f chi2/ndf %.0f / %d"
                           " | folded: p %.2f +- %.2f  b %.3f  s %.3f +- %.3f  sigma_fit %.3f  s/sigma %.3f  mu_raw/(p/b) %.2f  chi2/ndf %.0f / %d",
                           tag.c_str(), set.c_str(), r.c_str(), classes[ i ].first, classes[ i ].second, counts[ i ], mean, sigma, mu_raw,
                           fit_g -> GetParameter( 1 ), chi2_g, ndf_g - 3,
                           p, fit -> GetParError( 1 ), b, s, fit -> GetParError( 4 ), std::sqrt( p / ( b * b ) + s * s ), s / sigma,
                           mu_raw * b / p, chi2, ndf - 4 ) << std::endl;
    }
    pads.first -> cd();
    leg -> Draw();
    PlotUtils::DrawLabel( simulation ? PlotUtils::kSimulation : PlotUtils::kInternal,
                          { system, Form( "Random cones R = 0.%d, %s", radius, setlabel.c_str() ),
                            "Solid: #Gamma #otimes Gauss, dashed: #Gamma" }, 0.20, 0.88, 0.045, 0.058 );
    pads.first -> RedrawAxis();
    pads.second -> RedrawAxis();
    PlotUtils::Save( c_dist, Form( "plots/rc/rc_dist_%s_%s_%s_%s.pdf", tag.c_str(), set.c_str(), r.c_str(), zclass.c_str() ) );
    return 0;
}

#endif  // _PLOT_RC_DIST_V2_C_
