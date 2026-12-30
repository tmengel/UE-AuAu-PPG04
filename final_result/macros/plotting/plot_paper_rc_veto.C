// plot_paper_rc_veto.C
// Paper figure: sigma( delta E_T ) of random cones ( rho method, one radius ) in the overlay events against
// centrality, Au+Au left and O+O right. Closed markers: the cones in the data events before embedding. Lines: the
// same cones after embedding the PYTHIA jet, all cones ( dashed ) and cones without a truth jet near them
// ( truth-jet veto, solid ). Lower pads: veto cones / data. The statistical uncertainties ( below 0.1 % ) are
// smaller than the line width and are not drawn; they are printed.
// Inputs: merged PPG04JetCone output of the overlay sample for both systems ( all three sets of cones are in the
// overlay file ). Output: plots/paper/paper_rc_veto_<tag>.pdf
#ifndef _PLOT_PAPER_RC_VETO_C_
#define _PLOT_PAPER_RC_VETO_C_

#include "paper_plot.h"

#include <TFile.h>
#include <TH1.h>
#include <TH2.h>
#include <TLine.h>
#include <TSystem.h>

#include <iostream>

int plot_paper_rc_veto( const std::string & auau_file = "ppg04jetcone_auau_overlay_Jet20.root",
                        const std::string & oo_file   = "ppg04jetcone_oo_overlay_Jet20.root",
                        const std::string & tag       = "p1",
                        const int radius              = 4 )
{
    const std::vector< std::string > files = { auau_file, oo_file };
    const std::vector< std::string > keys = { "auau", "oo" };
    const std::vector< std::string > systems = { "Au+Au #sqrt{s_{NN}} = 200 GeV", "O+O #sqrt{s_{NN}} = 200 GeV" };
    const std::vector< std::string > kinds = { "rcda", "rcov", "rcveto" };
    const std::vector< std::string > kind_names = { "Data", "Embedded, all cones", "Embedded, truth-jet veto" };
    const Color_t colors[ 3 ] = { kBlack, kRed + 1, kAzure + 2 };
    const Style_t line_styles[ 3 ] = { 1, 2, 1 };
    const int edges[ 5 ] = { 0, 10, 30, 50, 80 };
    const std::vector< double > ymax = { 10.5, 5.5 };

    auto panels = PaperPlot::MakePanels( "c_paper_rc_veto", true );
    for ( int s = 0; s < 2; ++s )
    {
        auto * f = TFile::Open( files[ s ].c_str() );
        if ( !f || f -> IsZombie() )
        {
            std::cout << "plot_paper_rc_veto - cannot open " << files[ s ] << std::endl;
            return 1;
        }
        auto * pad = panels.main[ s ];
        auto * pad_ratio = panels.ratio[ s ];
        PaperPlot::Frame( pad, 0, 0, 80, ymax[ s ], ";Centrality [%];#sigma(#deltaE_{T}) [GeV]", 1 );
        PaperPlot::Frame( pad_ratio, 0, 0.96, 80, 1.19, ";Centrality [%];Veto / data", 2 );
        pad_ratio -> cd();
        auto * unity = new TLine( 0, 1, 80, 1 );
        unity -> SetLineStyle( 2 );
        unity -> SetLineColor( kGray + 2 );
        unity -> Draw();
        auto * h2d = dynamic_cast< TH2 * >( f -> Get( Form( "h2_rcda_rho_r%02d", radius ) ) );
        TGraphErrors * g_sigma[ 3 ];
        TGraphErrors * g_ratio = new TGraphErrors();
        for ( int k = 0; k < 3; ++k )
        {
            g_sigma[ k ] = new TGraphErrors();
            auto * h2 = dynamic_cast< TH2 * >( f -> Get( Form( "h2_%s_rho_r%02d", kinds[ k ].c_str(), radius ) ) );
            if ( !h2 || !h2d )
            {
                std::cout << "plot_paper_rc_veto - missing h2_" << kinds[ k ] << "_rho_r0" << radius << std::endl;
                return 1;
            }
            for ( int c = 0; c < 4; ++c )
            {
                auto * h = h2 -> ProjectionY( "h_v_tmp", edges[ c ] + 1, edges[ c + 1 ] );
                auto * hd = h2d -> ProjectionY( "h_vd_tmp", edges[ c ] + 1, edges[ c + 1 ] );
                const double x = 0.5 * ( edges[ c ] + edges[ c + 1 ] );
                const double sig = h -> GetRMS();
                const double ratio = ( hd -> GetRMS() > 0 ) ? sig / hd -> GetRMS() : 0;
                g_sigma[ k ] -> SetPoint( c, x, sig );
                g_sigma[ k ] -> SetPointError( c, 0, h -> GetRMSError() );
                if ( k == 2 )
                {
                    g_ratio -> SetPoint( c, x, ratio );
                    g_ratio -> SetPointError( c, 0, ( sig > 0 ) ? ratio * h -> GetRMSError() / sig : 0 );
                }
                std::cout << "PAPER rc_veto " << keys[ s ] << " " << edges[ c ] << "-" << edges[ c + 1 ] << " " << kind_names[ k ] << " sigma " << sig
                          << " +- " << h -> GetRMSError() << " ratio to data " << ratio << std::endl;
                delete h;
                delete hd;
            }
        }
        pad -> cd();
        auto * leg = PaperPlot::Legend( pad, 0.42, 0.70, 0.95, 3 );
        // plain graphs for the lines: a TGraphErrors would draw its ( invisible ) bars as ticks
        TGraph * g_line[ 3 ] = { nullptr, nullptr, nullptr };
        for ( int k = 1; k < 3; ++k )
        {
            g_line[ k ] = new TGraph( g_sigma[ k ] -> GetN(), g_sigma[ k ] -> GetX(), g_sigma[ k ] -> GetY() );
            PaperPlot::Line( g_line[ k ], colors[ k ], line_styles[ k ] );
        }
        PaperPlot::StyleData( g_sigma[ 0 ], 0 );
        g_sigma[ 0 ] -> Draw( "P SAME" );
        leg -> AddEntry( g_sigma[ 0 ], kind_names[ 0 ].c_str(), "p" );
        for ( int k = 1; k < 3; ++k ) { leg -> AddEntry( g_line[ k ], kind_names[ k ].c_str(), "l" ); }
        if ( s == 0 ) { leg -> Draw(); }
        PaperPlot::Label( pad, { systems[ s ], Form( "Random cones, R = 0.%d", radius ) }, false, 0.93, 0.925, true );
        pad_ratio -> cd();
        PaperPlot::Line( new TGraph( g_ratio -> GetN(), g_ratio -> GetX(), g_ratio -> GetY() ), colors[ 2 ], line_styles[ 2 ] );
    }
    gSystem -> Exec( "mkdir -p plots/paper" );
    PaperPlot::Save( panels, Form( "plots/paper/paper_rc_veto_%s.pdf", tag.c_str() ) );
    return 0;
}

#endif  // _PLOT_PAPER_RC_VETO_C_
