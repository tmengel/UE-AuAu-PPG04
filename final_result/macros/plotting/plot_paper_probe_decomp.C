// plot_paper_probe_decomp.C
// Paper figure: widths behind the embedded-jet ( probe ) measurement at one radius against centrality, Au+Au left
// and O+O right, for the rho method and the iterative method ( color ). Upper pads: standard deviation of
// delta E_T of random cones in data, of delta E_T of the embedded jets ( reconstructed - truth, in the overlay ) and
// of Delta E_T^UE, the change of the background estimate caused by the jet. Lower pads: ratio to the random cones of
// the embedded jets ( squares ) and of the cone at the jet axis in the data event before embedding ( crosses ).
// The overlay is the measurement here: closed markers. Statistical bars; points displaced in x.
// Inputs: merged PPG04Probe output of one jet sample for both systems ( the O+O file will be replaced by the
// re-matched pass ). Output: plots/paper/paper_probe_decomp_<tag>.pdf
#ifndef _PLOT_PAPER_PROBE_DECOMP_C_
#define _PLOT_PAPER_PROBE_DECOMP_C_

#include "paper_plot.h"

#include <TFile.h>
#include <TH1.h>
#include <TH2.h>
#include <TLine.h>
#include <TSystem.h>

#include <cmath>
#include <iostream>

int plot_paper_probe_decomp( const std::string & auau_file = "ppg04probe_auau_Jet20.root",
                             const std::string & oo_file   = "ppg04probe_oo_Jet20.root",
                             const std::string & tag       = "p1",
                             const int radius              = 4 )
{
    const std::vector< std::string > files = { auau_file, oo_file };
    const std::vector< std::string > keys = { "auau", "oo" };
    const std::vector< std::string > systems = { "Au+Au #sqrt{s_{NN}} = 200 GeV", "O+O #sqrt{s_{NN}} = 200 GeV" };
    const std::vector< std::string > sets = { "rho", "sub1" };
    const std::vector< std::string > set_names = { "#rho method", "Iterative" };
    const Color_t colors[ 2 ] = { kAzure + 2, kRed + 1 };
    const int edges[ 5 ] = { 0, 10, 30, 50, 80 };
    const std::vector< double > ymin = { 0.2, 0.1 };
    const std::vector< double > ymax = { 20., 5. };
    const int markers[ 4 ] = { 20, 21, 33, 34 };   // cones, embedded jets, Delta UE, cone at the jet axis
    const double sizes[ 4 ] = { 1.2, 1.2, 1.8, 1.5 };

    auto panels = PaperPlot::MakePanels( "c_paper_probe_decomp", true );
    for ( int s = 0; s < 2; ++s )
    {
        auto * f = TFile::Open( files[ s ].c_str() );
        if ( !f || f -> IsZombie() )
        {
            std::cout << "plot_paper_probe_decomp - cannot open " << files[ s ] << std::endl;
            return 1;
        }
        auto * pad = panels.main[ s ];
        auto * pad_ratio = panels.ratio[ s ];
        pad -> SetLogy();
        PaperPlot::Frame( pad, 0, ymin[ s ], 80, ymax[ s ], ";Centrality [%];Standard deviation [GeV]", 1 );
        PaperPlot::Frame( pad_ratio, 0, 0.92, 80, 1.58, ";Centrality [%];Ratio to cones", 2 );
        pad_ratio -> cd();
        auto * unity = new TLine( 0, 1, 80, 1 );
        unity -> SetLineStyle( 2 );
        unity -> SetLineColor( kGray + 2 );
        unity -> Draw();
        for ( int m = 0; m < 2; ++m )
        {
            // 0 cones, 1 embedded jets, 2 Delta UE ( upper pad ); 3 jets / cones, 4 cone at the jet axis / cones ( lower pad )
            TGraphErrors * g[ 5 ];
            for ( auto & graph : g ) { graph = new TGraphErrors(); }
            for ( int c = 0; c < 4; ++c )
            {
                const std::string key = Form( "%s_r%02d_c%d", sets[ m ].c_str(), radius, c );
                auto * h2_p = dynamic_cast< TH2 * >( f -> Get( ( "h2_probe_" + key ).c_str() ) );
                auto * h2_d = dynamic_cast< TH2 * >( f -> Get( ( "h2_ddata_" + key ).c_str() ) );
                auto * h2_u = dynamic_cast< TH2 * >( f -> Get( ( "h2_due_" + key ).c_str() ) );
                auto * h_rc = dynamic_cast< TH1 * >( f -> Get( ( "h_rcref_" + key ).c_str() ) );
                if ( !h2_p || !h2_d || !h2_u || !h_rc )
                {
                    std::cout << "plot_paper_probe_decomp - missing histograms " << key << std::endl;
                    return 1;
                }
                auto * h_p = h2_p -> ProjectionY( "h_p_tmp" );
                auto * h_d = h2_d -> ProjectionY( "h_d_tmp" );
                auto * h_u = h2_u -> ProjectionY( "h_u_tmp" );
                const double sp = h_p -> GetRMS();
                const double sd = h_d -> GetRMS();
                const double su = h_u -> GetRMS();
                const double sr = h_rc -> GetRMS();
                const double x = 0.5 * ( edges[ c ] + edges[ c + 1 ] );
                const double shift = ( m == 0 ) ? -1. : 1.;   // method; cones and jets are displaced further
                g[ 0 ] -> SetPoint( c, x + 3.6 * shift, sr );
                g[ 0 ] -> SetPointError( c, 0, h_rc -> GetRMSError() );
                g[ 1 ] -> SetPoint( c, x + 1.2 * shift, sp );
                g[ 1 ] -> SetPointError( c, 0, h_p -> GetRMSError() );
                g[ 2 ] -> SetPoint( c, x + 1.6 * shift, su );
                g[ 2 ] -> SetPointError( c, 0, h_u -> GetRMSError() );
                g[ 3 ] -> SetPoint( c, x + 1.2 * shift, sp / sr );
                g[ 3 ] -> SetPointError( c, 0, sp / sr * std::hypot( h_p -> GetRMSError() / sp, h_rc -> GetRMSError() / sr ) );
                g[ 4 ] -> SetPoint( c, x + 3.6 * shift, sd / sr );
                g[ 4 ] -> SetPointError( c, 0, sd / sr * std::hypot( h_d -> GetRMSError() / sd, h_rc -> GetRMSError() / sr ) );
                std::cout << "PAPER probe_decomp " << keys[ s ] << " " << sets[ m ] << " " << edges[ c ] << "-" << edges[ c + 1 ] << " cones " << sr
                          << " jets " << sp << " dUE " << su << " jets / cones " << sp / sr << " axis cone / cones " << sd / sr << std::endl;
                delete h_p;
                delete h_d;
                delete h_u;
            }
            const int marker_index[ 5 ] = { 0, 1, 2, 1, 3 };
            for ( int i = 0; i < 5; ++i )
            {
                g[ i ] -> SetMarkerStyle( markers[ marker_index[ i ] ] );
                g[ i ] -> SetMarkerSize( sizes[ marker_index[ i ] ] );
                g[ i ] -> SetMarkerColor( colors[ m ] );
                g[ i ] -> SetLineColor( colors[ m ] );
                g[ i ] -> SetLineWidth( 2 );
                ( i < 3 ? pad : pad_ratio ) -> cd();
                g[ i ] -> Draw( "P SAME" );
            }
        }
        // keys: quantities ( left panel ), methods ( right panel )
        pad -> cd();
        if ( s == 0 )
        {
            auto * leg = PaperPlot::Legend( pad, 0.21, 0.26, 0.60, 3 );
            const char * names[ 3 ] = { "Random cones", "Embedded jets", "#DeltaE_{T}^{UE}" };
            for ( int i = 0; i < 3; ++i )
            {
                auto * key = new TGraph();
                key -> SetMarkerStyle( markers[ i ] );
                key -> SetMarkerSize( sizes[ i ] );
                leg -> AddEntry( key, names[ i ], "p" );
            }
            leg -> Draw();
            // key of the ratio pad
            pad_ratio -> cd();
            auto * leg_ratio = new TLegend( 0.19, 0.83, 0.97, 0.97 );
            leg_ratio -> SetBorderSize( 0 );
            leg_ratio -> SetFillStyle( 0 );
            leg_ratio -> SetTextFont( 43 );
            leg_ratio -> SetTextSize( 19 );
            leg_ratio -> SetNColumns( 2 );
            leg_ratio -> SetMargin( 0.14 );
            const char * ratio_names[ 2 ] = { "Embedded jets", "Jet-axis cone, data" };
            const int ratio_markers[ 2 ] = { 1, 3 };
            for ( int i = 0; i < 2; ++i )
            {
                auto * key = new TGraph();
                key -> SetMarkerStyle( markers[ ratio_markers[ i ] ] );
                key -> SetMarkerSize( sizes[ ratio_markers[ i ] ] );
                leg_ratio -> AddEntry( key, ratio_names[ i ], "p" );
            }
            leg_ratio -> Draw();
            pad -> cd();
        }
        else
        {
            auto * leg = PaperPlot::Legend( pad, 0.21, 0.19, 0.60, 2 );
            for ( int m = 0; m < 2; ++m )
            {
                auto * key = new TGraph();
                key -> SetMarkerStyle( 20 );
                key -> SetMarkerSize( 1.3 );
                key -> SetMarkerColor( colors[ m ] );
                leg -> AddEntry( key, set_names[ m ].c_str(), "p" );
            }
            leg -> Draw();
        }
        PaperPlot::Label( pad, { systems[ s ], Form( "R = 0.%d", radius ) }, false, 0.93, 0.925, true );
    }
    gSystem -> Exec( "mkdir -p plots/paper" );
    PaperPlot::Save( panels, Form( "plots/paper/paper_probe_decomp_%s.pdf", tag.c_str() ) );
    return 0;
}

#endif  // _PLOT_PAPER_PROBE_DECOMP_C_
