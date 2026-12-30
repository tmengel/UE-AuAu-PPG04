// plot_paper_probe_v2.C
// Paper figure: embedded jets ( PYTHIA 8 jets in min-bias data ) against random cones, as lines with bands, Au+Au
// left and O+O right, color = method. ( v1 was plot_paper_probe_decomp.C and plot_paper_probe_mech_slope.C: twelve
// markers per panel on a log axis with a ratio pad, and four marker types per radius. )
//   row a: sigma( delta E_T ) of the embedded jets over that of random cones in data against centrality ( solid ),
//          and the same for the cone at the jet axis in the data event before embedding ( dotted ): the dotted line
//          tests the selection of the events, the solid line adds the jet. Band: statistical.
//   row b: slope of the change of the background estimate against the energy under the jet,
//          - d< Delta E_T^UE > / d delta E_T^data, against R. Line: mean over the four centrality classes; band:
//          their full spread. Dashed: share of the estimation area excluded by the jet ( plot_probe_mech.C ).
// Inputs: merged PPG04Probe output of one jet sample per system.
// Outputs: plots/paper/paper_probe_ratio_<tag>.pdf, paper_probe_slope_<tag>.pdf; numbers printed ( "PAPER ..." ).
// Run from the project root: root -l -b -q 'macros/plotting/plot_paper_probe_v2.C( "auau.root", "oo.root" )'
#ifndef _PLOT_PAPER_PROBE_V2_C_
#define _PLOT_PAPER_PROBE_V2_C_

#include "paper_plot.h"
#include "plot_probe_mech.C"

#include <TFile.h>
#include <TH1.h>
#include <TH2.h>
#include <TLine.h>
#include <TSystem.h>

int plot_paper_probe_v2( const std::string & auau_file = "ppg04probe_auau_Jet20.root",
                         const std::string & oo_file = "ppg04probe_oo_Jet20.root",
                         const std::string & tag = "p2",
                         const int radius = 4 )
{
    const std::vector< std::string > files = { auau_file, oo_file };
    const std::vector< std::string > keys = { "auau", "oo" };
    const std::vector< std::string > systems = { "Au+Au #sqrt{s_{NN}} = 200 GeV", "O+O #sqrt{s_{NN}} = 200 GeV" };
    const char * sets[ 2 ] = { "rho", "sub1" };
    const char * set_names[ 2 ] = { "#rho method", "Iterative method" };
    const Color_t colors[ 2 ] = { kAzure + 2, kRed + 1 };
    const int edges[ 5 ] = { 0, 10, 30, 50, 80 };
    gSystem -> Exec( "mkdir -p plots/paper" );

    auto entry = []( TLegend * leg, const std::string & label, const Color_t color, const Style_t style )
    {
        auto * g = new TGraph();
        g -> SetLineColor( color );
        g -> SetLineStyle( style );
        g -> SetLineWidth( 3 );
        leg -> AddEntry( g, label.c_str(), "l" );
    };

    auto ratio_panels = PaperPlot::MakePanels( "c_paper_probe_ratio" );
    auto slope_panels = PaperPlot::MakePanels( "c_paper_probe_slope" );
    for ( int s = 0; s < 2; ++s )
    {
        auto * f = TFile::Open( files[ s ].c_str() );
        if ( !f || f -> IsZombie() )
        {
            std::cout << "plot_paper_probe_v2 - cannot open " << files[ s ] << std::endl;
            return 1;
        }

        // ------------------------------------------------------------ row a: width ratio to random cones
        auto * pad = ratio_panels.main[ s ];
        PaperPlot::Frame( pad, 0, 0.94, 80, 1.72, ";Centrality [%];#sigma / #sigma( random cones )" );
        auto * unity = new TLine( 0, 1, 80, 1 );
        unity -> SetLineStyle( 2 );
        unity -> SetLineColor( kGray + 2 );
        unity -> Draw();
        for ( int m = 0; m < 2; ++m )
        {
            auto * g_jet = new TGraphErrors();
            auto * g_before = new TGraphErrors();
            for ( int c = 0; c < 4; ++c )
            {
                const std::string key = Form( "%s_r%02d_c%d", sets[ m ], radius, c );
                auto * h2_p = dynamic_cast< TH2 * >( f -> Get( ( "h2_probe_" + key ).c_str() ) );
                auto * h2_d = dynamic_cast< TH2 * >( f -> Get( ( "h2_ddata_" + key ).c_str() ) );
                auto * h_rc = dynamic_cast< TH1 * >( f -> Get( ( "h_rcref_" + key ).c_str() ) );
                if ( !h2_p || !h2_d || !h_rc )
                {
                    std::cout << "plot_paper_probe_v2 - missing histograms " << key << std::endl;
                    return 1;
                }
                auto * h_p = h2_p -> ProjectionY( "h_p_tmp" );
                auto * h_d = h2_d -> ProjectionY( "h_d_tmp" );
                const double sp = h_p -> GetRMS();
                const double sd = h_d -> GetRMS();
                const double sr = h_rc -> GetRMS();
                const double x = 0.5 * ( edges[ c ] + edges[ c + 1 ] );
                g_jet -> SetPoint( c, x, sp / sr );
                g_jet -> SetPointError( c, 0, sp / sr * std::hypot( h_p -> GetRMSError() / sp, h_rc -> GetRMSError() / sr ) );
                g_before -> SetPoint( c, x, sd / sr );
                g_before -> SetPointError( c, 0, sd / sr * std::hypot( h_d -> GetRMSError() / sd, h_rc -> GetRMSError() / sr ) );
                std::cout << "PAPER probe_ratio " << keys[ s ] << " " << sets[ m ] << " " << edges[ c ] << "-" << edges[ c + 1 ] << " jets "
                          << sp / sr << " +- " << g_jet -> GetErrorY( c ) << " before " << sd / sr << " +- " << g_before -> GetErrorY( c ) << std::endl;
                delete h_p;
                delete h_d;
            }
            pad -> cd();
            PaperPlot::Band( g_before, colors[ m ], 3 );
            PaperPlot::Band( g_jet, colors[ m ], 1 );
        }
        pad -> cd();
        if ( s == 0 )
        {
            auto * leg = PaperPlot::Legend( pad, 0.21, 0.70, 0.60, 2 );
            for ( int m = 0; m < 2; ++m ) { entry( leg, set_names[ m ], colors[ m ], 1 ); }
            leg -> Draw();
            PaperPlot::Label( pad, { systems[ s ], Form( "PYTHIA 8 jets in data, R = 0.%d", radius ) }, false, 0.93, 0.925, true );
        }
        else
        {
            auto * leg = PaperPlot::Legend( pad, 0.21, 0.80, 0.80, 2 );
            entry( leg, "Embedded jets", kGray + 2, 1 );
            entry( leg, "Same cones before embedding", kGray + 2, 3 );
            leg -> Draw();
            PaperPlot::Text( pad, 0.93, 0.925, systems[ s ], 33 );
        }

        // ------------------------------------------------------------ row b: slope against R
        pad = slope_panels.main[ s ];
        PaperPlot::Frame( pad, 0.14, 0, 0.66, 0.34, ";R;#minus d#LT#DeltaE_{T}^{UE}#GT / d#deltaE_{T}^{data}" );
        for ( int m = 0; m < 2; ++m )
        {
            auto * g_pred = new TGraph();
            for ( double r = 0.2; r < 0.6001; r += 0.01 ) { g_pred -> SetPoint( g_pred -> GetN(), r, m == 0 ? PlotProbeMech::RhoSlope( r ) : PlotProbeMech::IterSlope( r ) ); }
            PaperPlot::Line( g_pred, colors[ m ], 2 );
            auto * g = new TGraphErrors();
            for ( int r = 2; r <= 6; ++r )
            {
                double lo = 1e9;
                double hi = -1e9;
                double sum = 0;
                int n = 0;
                for ( int c = 0; c < 4; ++c )
                {
                    auto * h2 = dynamic_cast< TH2 * >( f -> Get( Form( "h2_cov_%s_r%02d_c%d", sets[ m ], r, c ) ) );
                    if ( !h2 || h2 -> GetEntries() < 1000 ) { continue; }
                    const double sx = h2 -> GetRMS( 1 );
                    const double sy = h2 -> GetRMS( 2 );
                    if ( sx <= 0 || sy <= 0 ) { continue; }
                    const double corr = h2 -> GetCovariance() / ( sx * sy );
                    const double slope = -corr * sy / sx;
                    const double err = std::sqrt( ( 1. - corr * corr ) / h2 -> GetEntries() ) * sy / sx;
                    lo = std::min( lo, slope - err );
                    hi = std::max( hi, slope + err );
                    sum += slope;
                    ++n;
                }
                if ( n == 0 ) { continue; }
                const int i = g -> GetN();
                g -> SetPoint( i, 0.1 * r, sum / n );
                g -> SetPointError( i, 0, 0.5 * ( hi - lo ) );
                std::cout << "PAPER probe_slope " << keys[ s ] << " " << sets[ m ] << " R 0." << r << " mean " << sum / n << " range " << lo << " " << hi << std::endl;
            }
            PaperPlot::Band( g, colors[ m ], 1 );
        }
        pad -> cd();
        if ( s == 0 )
        {
            auto * leg = PaperPlot::Legend( pad, 0.21, 0.80, 0.60, 2 );
            for ( int m = 0; m < 2; ++m ) { entry( leg, set_names[ m ], colors[ m ], 1 ); }
            leg -> Draw();
            PaperPlot::Label( pad, { systems[ s ] }, false, 0.93, 0.925, true );
        }
        else
        {
            auto * leg = PaperPlot::Legend( pad, 0.21, 0.80, 0.80, 2 );
            entry( leg, "Embedded jets, 0#minus80 %", kGray + 2, 1 );
            entry( leg, "Excluded-area share", kGray + 2, 2 );
            leg -> Draw();
            PaperPlot::Text( pad, 0.93, 0.925, systems[ s ], 33 );
        }
    }
    PaperPlot::Save( ratio_panels, Form( "plots/paper/paper_probe_ratio_%s.pdf", tag.c_str() ) );
    PaperPlot::Save( slope_panels, Form( "plots/paper/paper_probe_slope_%s.pdf", tag.c_str() ) );
    return 0;
}

#endif  // _PLOT_PAPER_PROBE_V2_C_
