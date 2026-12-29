// plot_probe_v2.C
// Decomposition of the embedded-probe delta E_T ( output of macros/analysis/PPG04Probe_v2.C, one merged file ):
//     delta = delta_data - dUE,   var( delta ) = var( delta_data ) + var( dUE ) - 2 cov( delta_data, dUE )
// delta_data is the subtracted data cone at the truth-jet axis, dUE the change of the subtracted background that
// the embedded jet causes. Upper panel: standard deviations against the centrality class for the rho and the
// iterative set, with the random cones of the same data events. Lower panel: ratio to the random cones of the
// same set. The identity is exact tower by tower, so the covariance follows from the three variances.
// The uncertainties are statistical ( RMS error of the histogram ).
// Output: plots/probe/probe_decomp_<tag>_r0X.pdf and lines starting with PROBE2.
// Run:    root -l -b -q 'macros/plotting/plot_probe_v2.C("probe.root","auau","Jet20","final")'
#ifndef _PLOT_PROBE_V2_C_
#define _PLOT_PROBE_V2_C_

#include "sphenix_plot.h"

#include <TFile.h>
#include <TGraphErrors.h>
#include <TH1.h>
#include <TH2.h>

#include <cmath>
#include <iostream>
#include <string>
#include <vector>

namespace PlotProbeV2
{
    constexpr int k_ncent { 4 };
    constexpr int k_cent_edges[ k_ncent + 1 ] { 0, 10, 30, 50, 80 };

    inline void Style( TGraphErrors * g, const int color, const int marker )
    {
        g -> SetMarkerColor( color );
        g -> SetLineColor( color );
        g -> SetMarkerStyle( marker );
        g -> SetMarkerSize( 1.2 );
        g -> SetLineWidth( 2 );
    }

    inline void SetPoint( TGraphErrors * g, const int c, const double shift, const double y, const double ey )
    {
        const int n = g -> GetN();
        g -> SetPoint( n, 0.5 * ( k_cent_edges[ c ] + k_cent_edges[ c + 1 ] ) + shift, y );
        g -> SetPointError( n, 0, ey );
    }
}

int plot_probe_v2( const std::string & infile  = "ppg04probe.root",
                   const std::string & species = "auau",
                   const std::string & sample  = "Jet20",
                   const std::string & tag     = "final" )
{
    using namespace PlotProbeV2;
    PlotUtils::SetStyle();
    auto * f = TFile::Open( infile.c_str() );
    if ( !f || f -> IsZombie() )
    {
        std::cout << "plot_probe_v2 - cannot open " << infile << std::endl;
        return 1;
    }
    const std::string system = ( species == "auau" ) ? "Au+Au #sqrt{s_{NN}} = 200 GeV" : "O+O #sqrt{s_{NN}} = 200 GeV";
    const std::vector< std::string > sets = { "rho", "sub1" };
    const std::vector< std::string > set_names = { "#rho", "iter." };
    const int colors[ 2 ] = { kAzure + 2, kRed + 1 };

    for ( const int radius : { 2, 4, 6 } )
    {
        TGraphErrors * g_rc[ 2 ];
        TGraphErrors * g_probe[ 2 ];
        TGraphErrors * g_due[ 2 ];
        TGraphErrors * g_r_data[ 2 ];
        TGraphErrors * g_r_probe[ 2 ];
        double ymax = 0;
        double ymin = 1e9;
        for ( int s = 0; s < 2; ++s )
        {
            g_rc[ s ] = new TGraphErrors();
            g_probe[ s ] = new TGraphErrors();
            g_due[ s ] = new TGraphErrors();
            g_r_data[ s ] = new TGraphErrors();
            g_r_probe[ s ] = new TGraphErrors();
            for ( int c = 0; c < k_ncent; ++c )
            {
                const std::string key = Form( "%s_r%02d_c%d", sets[ s ].c_str(), radius, c );
                auto * h2_p = dynamic_cast< TH2 * >( f -> Get( ( "h2_probe_" + key ).c_str() ) );
                auto * h2_d = dynamic_cast< TH2 * >( f -> Get( ( "h2_ddata_" + key ).c_str() ) );
                auto * h2_u = dynamic_cast< TH2 * >( f -> Get( ( "h2_due_" + key ).c_str() ) );
                auto * h_rc = dynamic_cast< TH1 * >( f -> Get( ( "h_rcref_" + key ).c_str() ) );
                if ( !h2_p || !h2_d || !h2_u || !h_rc )
                {
                    std::cout << "plot_probe_v2 - missing histograms " << key << std::endl;
                    return 1;
                }
                auto * h_p = h2_p -> ProjectionY( "h_p_tmp" );
                auto * h_d = h2_d -> ProjectionY( "h_d_tmp" );
                auto * h_u = h2_u -> ProjectionY( "h_u_tmp" );
                const double sp = h_p -> GetRMS();
                const double sd = h_d -> GetRMS();
                const double su = h_u -> GetRMS();
                const double sr = h_rc -> GetRMS();
                const double cov = 0.5 * ( sd * sd + su * su - sp * sp );
                const double shift = ( s == 0 ) ? -1.2 : 1.2;
                SetPoint( g_rc[ s ], c, shift, sr, h_rc -> GetRMSError() );
                SetPoint( g_probe[ s ], c, shift, sp, h_p -> GetRMSError() );
                SetPoint( g_due[ s ], c, shift, su, h_u -> GetRMSError() );
                SetPoint( g_r_data[ s ], c, shift, sd / sr, sd / sr * std::hypot( h_d -> GetRMSError() / sd, h_rc -> GetRMSError() / sr ) );
                SetPoint( g_r_probe[ s ], c, shift, sp / sr, sp / sr * std::hypot( h_p -> GetRMSError() / sp, h_rc -> GetRMSError() / sr ) );
                ymax = std::max( ymax, sp );
                ymin = std::min( ymin, su );
                std::cout << Form( "PROBE2 %s %s %s r%02d %2d-%2d %% probes %8.0f | delta %+.3f / %.3f | delta_data %+.3f / %.3f | dUE %+.3f / %.3f | cov %+.3f corr %+.3f | random cone %.3f | delta_data / rc %.4f +- %.4f  delta / rc %.4f  var(dUE) / var(delta) %.3f  -2cov / var(delta) %.3f",
                                   species.c_str(), sample.c_str(), sets[ s ].c_str(), radius, k_cent_edges[ c ], k_cent_edges[ c + 1 ], h_p -> GetEntries(),
                                   h_p -> GetMean(), sp, h_d -> GetMean(), sd, h_u -> GetMean(), su, cov, cov / ( sd * su ), sr,
                                   sd / sr, g_r_data[ s ] -> GetErrorY( c ), sp / sr, su * su / ( sp * sp ), -2 * cov / ( sp * sp ) ) << std::endl;
                delete h_p;
                delete h_d;
                delete h_u;
            }
            Style( g_rc[ s ], kBlack, s == 0 ? 20 : 24 );
            Style( g_probe[ s ], colors[ s ], s == 0 ? 21 : 33 );
            Style( g_due[ s ], colors[ s ], s == 0 ? 25 : 27 );
            Style( g_r_data[ s ], kBlack, s == 0 ? 20 : 24 );
            Style( g_r_probe[ s ], colors[ s ], s == 0 ? 21 : 33 );
            g_probe[ s ] -> SetMarkerSize( s == 0 ? 1.2 : 1.7 );
            g_due[ s ] -> SetMarkerSize( s == 0 ? 1.2 : 1.7 );
            g_r_probe[ s ] -> SetMarkerSize( s == 0 ? 1.2 : 1.7 );
        }

        auto * c_dec = new TCanvas( Form( "c_probe_decomp_r%02d", radius ), "", 500, 700 );
        const auto pads = PlotUtils::MakeRatioPads( c_dec );
        pads.first -> cd();
        pads.first -> SetLogy();
        auto * frame = pads.first -> DrawFrame( 0, 0.4 * ymin, 80, 300 * ymax, ";Centrality [%];Standard deviation [GeV]" );
        frame -> GetXaxis() -> SetLabelSize( 0 );
        frame -> GetYaxis() -> SetTitleSize( 0.055 );
        frame -> GetYaxis() -> SetLabelSize( 0.05 );
        frame -> GetYaxis() -> SetTitleOffset( 1.3 );
        auto * leg = PlotUtils::MakeLegend( 0.20, 0.45, 0.80, 0.63, 0.040 );
        leg -> SetNColumns( 2 );
        for ( int s = 0; s < 2; ++s )
        {
            g_rc[ s ] -> Draw( "P SAME" );
            g_probe[ s ] -> Draw( "P SAME" );
            g_due[ s ] -> Draw( "P SAME" );
        }
        for ( int s = 0; s < 2; ++s )
        {
            leg -> AddEntry( g_rc[ s ], ( "Cones, " + set_names[ s ] ).c_str(), "P" );
        }
        for ( int s = 0; s < 2; ++s )
        {
            leg -> AddEntry( g_probe[ s ], ( "Jet, " + set_names[ s ] ).c_str(), "P" );
        }
        for ( int s = 0; s < 2; ++s )
        {
            leg -> AddEntry( g_due[ s ], ( "#DeltaUE, " + set_names[ s ] ).c_str(), "P" );
        }
        leg -> Draw();
        PlotUtils::DrawLabel( PlotUtils::kInternal, { system, "PYTHIA 8 " + sample + " embedded in data",
                                                      Form( "R = 0.%d, p_{T}^{truth} > 10 GeV, |z_{vtx}| < 60 cm", radius ) }, 0.20, 0.88, 0.045, 0.06 );
        pads.first -> RedrawAxis();

        pads.second -> cd();
        auto * frame_r = pads.second -> DrawFrame( 0, 0.9, 80, 1.5, ";Centrality [%];Ratio to random cones" );
        PlotUtils::StyleRatioAxes( frame_r, "Ratio to cones", 0.92, 1.48 );
        PlotUtils::DrawUnity( 0, 80 );
        for ( int s = 0; s < 2; ++s )
        {
            g_r_probe[ s ] -> Draw( "P SAME" );
            g_r_data[ s ] -> Draw( "P SAME" );
        }
        pads.second -> RedrawAxis();
        PlotUtils::Save( c_dec, Form( "plots/probe/probe_decomp_%s_%s_%s_r%02d.pdf", tag.c_str(), species.c_str(), sample.c_str(), radius ) );
    }
    return 0;
}

#endif
