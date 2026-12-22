// plot_rc_dist.C
// Random-cone delta E_T distributions in centrality classes with Gamma-function fits, from the
// output of macros/analysis/PPG04Hists.C.
//   f( x ) = A b / Gamma( p ) ( b x + p )^( p - 1 ) exp( -( b x + p ) ),  x > -p / b
// ( mean 0, sigma = sqrt( p ) / b, p = number of independent sources ). The fit runs on the
// probability density of the cones of the chosen tower set, shifted to zero mean.
// Output: plots/rc/rc_dist_<tag>_<set>_r0X_<zclass>.pdf
#ifndef _PLOT_RC_DIST_C_
#define _PLOT_RC_DIST_C_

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

int plot_rc_dist( const std::string & infile = "ppg04hists.root",
                  const std::string & tag = "auau_data",
                  const std::string & system = "Au+Au #sqrt{s_{NN}} = 200 GeV",
                  const std::string & set = "sub1",
                  const int radius = 4,
                  const int rebin = 4,
                  const bool simulation = false,
                  const std::string & zclass = "z60" )
{
    PlotUtils::SetStyle();
    auto * f = TFile::Open( infile.c_str() );
    if ( !f || f -> IsZombie() )
    {
        std::cout << "plot_rc_dist - cannot open " << infile << std::endl;
        return 1;
    }
    const std::string r = Form( "r%02d", radius );
    auto * h2 = dynamic_cast< TH2 * >( f -> Get( ( zclass + "/h2_rc_" + set + "_" + r ).c_str() ) );
    if ( !h2 )
    {
        std::cout << "plot_rc_dist - missing h2_rc_" << set << "_" << r << std::endl;
        return 1;
    }
    const std::vector< std::pair< int, int > > classes = { { 0, 10 }, { 20, 30 }, { 40, 50 }, { 60, 70 } };

    auto * c_dist = new TCanvas( "c_rc_dist", "", 500, 500 );
    c_dist -> SetLogy();
    std::vector< TH1 * > hists;
    double xmax = 0;
    for ( unsigned int i = 0; i < classes.size(); ++i )
    {
        auto * h = h2 -> ProjectionY( Form( "h_dist_%u", i ), classes[ i ].first + 1, classes[ i ].second );
        h -> Rebin( rebin );
        h -> Sumw2();
        if ( h -> Integral() > 0 ) { h -> Scale( 1.0 / h -> Integral(), "width" ); }
        PlotUtils::SetHistStyle( h, i );
        h -> SetMarkerSize( 0.8 );
        hists.push_back( h );
        xmax = std::max( xmax, h -> GetMean() + 9 * h -> GetStdDev() );
    }
    const double xmin = hists[ 0 ] -> GetMean() - 5 * hists[ 0 ] -> GetStdDev();
    auto * frame = c_dist -> DrawFrame( xmin, 2e-5, xmax, 1e6 );
    frame -> SetTitle( ";#delta E_{T} [GeV];Probability density [GeV^{-1}]" );
    auto * leg = PlotUtils::MakeLegend( 0.50, 0.53, 0.93, 0.69, 0.028 );
    for ( unsigned int i = 0; i < classes.size(); ++i )
    {
        auto * h = hists[ i ];
        if ( h -> GetEntries() < 100 ) { continue; }
        const double mean = h -> GetMean();
        const double sigma = h -> GetStdDev();
        // x is measured from the mean: par 0 norm, 1 p, 2 b, 3 mean
        auto * fit = new TF1( Form( "f_gamma_%u", i ),
                              []( double * x, double * par )
                              {
                                  const double t = par[ 2 ] * ( x[ 0 ] - par[ 3 ] ) + par[ 1 ];
                                  if ( t <= 0 ) { return 0.0; }
                                  return par[ 0 ] * par[ 2 ] * std::exp( ( par[ 1 ] - 1 ) * std::log( t ) - t - TMath::LnGamma( par[ 1 ] ) );
                              },
                              mean - 4 * sigma, mean + 8 * sigma, 4 );
        const double p0 = 20;
        fit -> SetParameters( 1.0, p0, std::sqrt( p0 ) / sigma, mean );
        fit -> SetParLimits( 1, 0.5, 2000 );
        fit -> SetLineColor( PlotUtils::Color( i ) );
        fit -> SetLineWidth( 1 );
        h -> Fit( fit, "RQN" );
        h -> Draw( "PE SAME" );
        fit -> Draw( "SAME" );
        const double p = fit -> GetParameter( 1 );
        const double b = fit -> GetParameter( 2 );
        leg -> AddEntry( h, Form( "%d-%d%%: #sigma = %.2f, p = %.1f", classes[ i ].first, classes[ i ].second, sigma, p ), "p" );
        std::cout << Form( "%d-%d%%  n %.0f  mean %.3f  sigma %.3f  fit p %.2f +- %.2f  b %.3f  sqrt(p)/b %.3f  chi2/ndf %.1f / %d",
                           classes[ i ].first, classes[ i ].second, h -> GetEntries(), mean, sigma, p, fit -> GetParError( 1 ), b,
                           std::sqrt( p ) / b, fit -> GetChisquare(), fit -> GetNDF() ) << std::endl;
    }
    leg -> Draw();
    PlotUtils::DrawLabel( simulation ? PlotUtils::kSimulation : PlotUtils::kInternal,
                          { system, Form( "Random cones R = 0.%d, |z_{vtx}| < %s cm", radius, zclass.substr( 1 ).c_str() ),
                            Form( "Tower set: %s, lines: #Gamma fits", set.c_str() ) } );
    gPad -> RedrawAxis();
    PlotUtils::Save( c_dist, Form( "plots/rc/rc_dist_%s_%s_%s_%s.pdf", tag.c_str(), set.c_str(), r.c_str(), zclass.c_str() ) );
    return 0;
}

#endif  // _PLOT_RC_DIST_C_
