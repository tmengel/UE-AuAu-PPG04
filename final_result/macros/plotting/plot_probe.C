// plot_probe.C
//
// Embedded-probe delta E_T ( PPG04Probe.C ) against the random-cone delta E_T of the same data events, one canvas
// per centrality class ( 0-10, 10-30, 30-50, 50-80 % ). Both distributions are normalized to unit area, so the
// comparison is of shape: the probe mean is expected below zero because the background estimate of the overlay
// event absorbs part of the embedded jet.
//
// Input:   merged PPG04Probe output ( h2_probe_<set>_r0X_c<k>, h_rcref_<set>_r0X_c<k> ).
// Output:  plots/probe/probe_dist_<tag>_<set>_r0X_c<k>.pdf, and one line per class with means and RMS.
// Run:     root -l -b -q 'macros/plotting/plot_probe.C("probe.root","auau_Jet20","Au+Au #sqrt{s_{NN}} = 200 GeV","PYTHIA 8 Jet20")'

#ifndef _PLOT_PROBE_C_
#define _PLOT_PROBE_C_

#include "sphenix_plot.h"

#include <TCanvas.h>
#include <TFile.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TString.h>

#include <algorithm>
#include <iostream>
#include <string>

int plot_probe( const std::string & infile = "ppg04probe.root",
                const std::string & tag = "auau_Jet20",
                const std::string & system = "Au+Au #sqrt{s_{NN}} = 200 GeV",
                const std::string & sample = "PYTHIA 8 Jet20",
                const std::string & set = "sub1",
                const int radius = 4,
                const int rebin = 8 )
{
    PlotUtils::SetStyle();
    auto * f = TFile::Open( infile.c_str() );
    if ( !f || f -> IsZombie() )
    {
        std::cout << "plot_probe - cannot open " << infile << std::endl;
        return 1;
    }
    const int k_ncent { 4 };
    const int k_edges[ k_ncent + 1 ] { 0, 10, 30, 50, 80 };
    const std::string method = ( set == "sub1" ) ? "iterative" : "#rho method";

    for ( int c = 0; c < k_ncent; ++c )
    {
        auto * h2 = dynamic_cast< TH2D * >( f -> Get( Form( "h2_probe_%s_r%02d_c%d", set.c_str(), radius, c ) ) );
        auto * h_rc = dynamic_cast< TH1D * >( f -> Get( Form( "h_rcref_%s_r%02d_c%d", set.c_str(), radius, c ) ) );
        if ( !h2 || !h_rc )
        {
            std::cout << "plot_probe - histograms missing for set " << set << " radius " << radius << std::endl;
            return 1;
        }
        auto * h_pr = h2 -> ProjectionY( Form( "h_probe_c%d", c ) );
        if ( h_pr -> Integral() <= 0 || h_rc -> Integral() <= 0 ) { continue; }

        // moments from the fine binning, before the rebin
        const double pr_mean = h_pr -> GetMean(), pr_rms = h_pr -> GetRMS();
        const double rc_mean = h_rc -> GetMean(), rc_rms = h_rc -> GetRMS();
        std::cout << Form( "PROBE %s %s R = 0.%d  %2d-%2d %%  probes %.0f  mean %+.3f  rms %.3f | random cones %.0f  mean %+.3f  rms %.3f | ratio %.3f",
                           tag.c_str(), set.c_str(), radius, k_edges[ c ], k_edges[ c + 1 ], h_pr -> GetEntries(), pr_mean, pr_rms,
                           h_rc -> GetEntries(), rc_mean, rc_rms, pr_rms / rc_rms ) << std::endl;

        h_pr -> Rebin( rebin );
        h_rc -> Rebin( rebin );
        h_pr -> Scale( 1.0 / h_pr -> Integral(), "width" );
        h_rc -> Scale( 1.0 / h_rc -> Integral(), "width" );
        PlotUtils::SetHistStyle( h_pr, 2 );
        PlotUtils::SetHistStyle( h_rc, 0, true );

        auto * c_probe = new TCanvas( Form( "c_probe_c%d", c ), "", 500, 500 );
        c_probe -> SetLogy();
        const double range = std::max( 8.0, 6.0 * std::max( pr_rms, rc_rms ) );
        const double ymax = std::max( h_pr -> GetMaximum(), h_rc -> GetMaximum() );
        auto * frame = c_probe -> DrawFrame( -range, ymax * 2e-5, range, ymax * 2e4 );
        frame -> SetTitle( ";#delta E_{T} [GeV];Probability density [GeV^{-1}]" );
        frame -> GetXaxis() -> SetNdivisions( 505 );
        h_rc -> Draw( "PE SAME" );
        h_pr -> Draw( "PE SAME" );

        auto * leg = PlotUtils::MakeLegend( 0.20, 0.60, 0.93, 0.68, 0.030 );
        leg -> AddEntry( h_pr, Form( "Embedded jets, mean %+.2f, RMS %.2f GeV", pr_mean, pr_rms ), "p" );
        leg -> AddEntry( h_rc, Form( "Random cones, mean %+.2f, RMS %.2f GeV", rc_mean, rc_rms ), "p" );
        leg -> Draw();
        PlotUtils::DrawLabel( PlotUtils::kInternal,
                              { system + Form( ", %d-%d %%", k_edges[ c ], k_edges[ c + 1 ] ),
                                sample + " embedded in min-bias data",
                                Form( "R = 0.%d, %s, p_{T}^{truth} > 10 GeV", radius, method.c_str() ) }, 0.20, 0.88, 0.035, 0.047 );
        gPad -> RedrawAxis();
        PlotUtils::Save( c_probe, Form( "plots/probe/probe_dist_%s_%s_r%02d_c%d.pdf", tag.c_str(), set.c_str(), radius, c ) );
    }
    return 0;
}

#endif
