// plot_paper_probe_dist.C
// Paper figure: delta E_T distribution of embedded jets ( reconstructed - truth, PYTHIA jet embedded into a
// minimum-bias data event ) against the distribution of random cones in data, for one system and one centrality
// class; rho method in the left panel, iterative method in the right one. The random cones are the reference: line
// with a band of the statistical uncertainty. The embedded jets are the measurement: closed markers, statistical
// bars, drawn on top. Moments ( from the fine binning, before the rebin ) are printed on lines starting with
// "PAPER probe_dist" for the caption.
// Input: merged PPG04Probe output of one jet sample. Output: plots/paper/paper_probe_dist_<tag>.pdf
#ifndef _PLOT_PAPER_PROBE_DIST_C_
#define _PLOT_PAPER_PROBE_DIST_C_

#include "paper_plot.h"

#include <TFile.h>
#include <TH1.h>
#include <TH2.h>
#include <TSystem.h>

#include <algorithm>
#include <iostream>

int plot_paper_probe_dist( const std::string & infile = "ppg04probe_auau_Jet20.root",
                           const std::string & tag    = "p1",
                           const std::string & system = "Au+Au #sqrt{s_{NN}} = 200 GeV",
                           const int cent_class       = 0,
                           const int radius           = 4,
                           const int rebin            = 8,
                           const double xmin          = -28.,
                           const double xmax          = 32.,
                           const double ymax          = 10. )
{
    const std::vector< std::string > sets = { "rho", "sub1" };
    const std::vector< std::string > set_names = { "#rho method", "Iterative" };
    const int edges[ 5 ] = { 0, 10, 30, 50, 80 };

    auto * f = TFile::Open( infile.c_str() );
    if ( !f || f -> IsZombie() )
    {
        std::cout << "plot_paper_probe_dist - cannot open " << infile << std::endl;
        return 1;
    }
    auto panels = PaperPlot::MakePanels( "c_paper_probe_dist" );
    for ( int s = 0; s < 2; ++s )
    {
        auto * h2 = dynamic_cast< TH2 * >( f -> Get( Form( "h2_probe_%s_r%02d_c%d", sets[ s ].c_str(), radius, cent_class ) ) );
        auto * h_rc = dynamic_cast< TH1 * >( f -> Get( Form( "h_rcref_%s_r%02d_c%d", sets[ s ].c_str(), radius, cent_class ) ) );
        if ( !h2 || !h_rc )
        {
            std::cout << "plot_paper_probe_dist - histograms missing for set " << sets[ s ] << std::endl;
            return 1;
        }
        auto * h_pr = h2 -> ProjectionY( Form( "h_probe_%s", sets[ s ].c_str() ) );
        const double pr_rms = h_pr -> GetRMS();
        const double rc_rms = h_rc -> GetRMS();
        std::cout << "PAPER probe_dist " << sets[ s ] << " " << edges[ cent_class ] << "-" << edges[ cent_class + 1 ] << " embedded jets mean "
                  << h_pr -> GetMean() << " rms " << pr_rms << " random cones mean " << h_rc -> GetMean() << " rms " << rc_rms << " ratio "
                  << pr_rms / rc_rms << std::endl;
        h_pr -> Rebin( rebin );
        h_rc -> Rebin( rebin );
        h_pr -> Scale( 1.0 / h_pr -> Integral(), "width" );
        h_rc -> Scale( 1.0 / h_rc -> Integral(), "width" );

        auto * pad = panels.main[ s ];
        pad -> SetLogy();
        // lower edge of the frame at the lowest populated bin of the two distributions
        double lowest = 1.;
        auto * g_rc = new TGraphErrors();
        for ( int b = 1; b <= h_rc -> GetNbinsX(); ++b )
        {
            const double x = h_rc -> GetBinCenter( b );
            if ( x < xmin || x > xmax ) { continue; }
            if ( h_pr -> GetBinContent( b ) > 0 ) { lowest = std::min( lowest, h_pr -> GetBinContent( b ) ); }
            if ( h_rc -> GetBinContent( b ) <= 0 ) { continue; }
            lowest = std::min( lowest, h_rc -> GetBinContent( b ) );
            g_rc -> SetPoint( g_rc -> GetN(), x, h_rc -> GetBinContent( b ) );
            g_rc -> SetPointError( g_rc -> GetN() - 1, 0, std::min( h_rc -> GetBinError( b ), 0.999 * h_rc -> GetBinContent( b ) ) );
        }
        PaperPlot::Frame( pad, xmin, 0.6 * lowest, xmax, ymax, ";#deltaE_{T} [GeV];Probability density [GeV^{-1}]" );
        PaperPlot::Band( g_rc, kBlack );
        h_pr -> SetMarkerStyle( 21 );
        h_pr -> SetMarkerSize( 0.8 );
        h_pr -> SetMarkerColor( kRed + 1 );
        h_pr -> SetLineColor( kRed + 1 );
        h_pr -> SetLineWidth( 2 );
        h_pr -> Draw( "PE X0 SAME" );
        auto * leg = PaperPlot::Legend( pad, 0.43, 0.40, 0.75, 2 );
        leg -> AddEntry( g_rc, "Random cones", "lf" );
        leg -> AddEntry( h_pr, "Embedded jets", "p" );
        if ( s == 0 ) { leg -> Draw(); }
        PaperPlot::Label( pad, { system, Form( "%d#minus%d %%, ", edges[ cent_class ], edges[ cent_class + 1 ] ) + set_names[ s ] } );
    }
    gSystem -> Exec( "mkdir -p plots/paper" );
    PaperPlot::Save( panels, Form( "plots/paper/paper_probe_dist_%s.pdf", tag.c_str() ) );
    return 0;
}

#endif  // _PLOT_PAPER_PROBE_DIST_C_
