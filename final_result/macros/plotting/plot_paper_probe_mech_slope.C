// plot_paper_probe_mech_slope.C
// Paper figure: response of the background estimate to the energy of the region under an embedded jet,
// - d< Delta E_T^UE > / d delta E_T^data, against the jet radius R for four centrality classes, Au+Au left and
// O+O right. Measured in the overlay ( PYTHIA jet embedded into a minimum-bias data event ), which is the
// measurement here: closed markers, color by method, marker by class, displaced in x. Dashed lines: geometric
// expectation, the share of the cone area inside the region excluded from the estimate ( PlotProbeMech ).
// Slope = - cov( x, y ) / var( x ) of h2_cov_<set>_r0X_c<c>; classes with less than 1000 probes are skipped.
// Inputs: merged PPG04Probe output of one jet sample for both systems ( the O+O file will be replaced by the
// re-matched pass ). Output: plots/paper/paper_probe_mech_slope_<tag>.pdf
#ifndef _PLOT_PAPER_PROBE_MECH_SLOPE_C_
#define _PLOT_PAPER_PROBE_MECH_SLOPE_C_

#include "paper_plot.h"
#include "plot_probe_mech.C"

int plot_paper_probe_mech_slope( const std::string & auau_file = "ppg04probe_auau_Jet20.root",
                                 const std::string & oo_file   = "ppg04probe_oo_Jet20.root",
                                 const std::string & tag       = "p1" )
{
    const std::vector< std::string > files = { auau_file, oo_file };
    const std::vector< std::string > keys = { "auau", "oo" };
    const std::vector< std::string > systems = { "Au+Au #sqrt{s_{NN}} = 200 GeV", "O+O #sqrt{s_{NN}} = 200 GeV" };
    const char * sets[ 2 ] = { "rho", "sub1" };
    const char * set_names[ 2 ] = { "#rho method", "Iterative" };
    const Color_t colors[ 2 ] = { kAzure + 2, kRed + 1 };
    const int edges[ 5 ] = { 0, 10, 30, 50, 80 };
    const double ymax = 0.25;

    auto panels = PaperPlot::MakePanels( "c_paper_probe_mech_slope" );
    for ( int s = 0; s < 2; ++s )
    {
        auto * f = TFile::Open( files[ s ].c_str() );
        if ( !f || f -> IsZombie() )
        {
            std::cout << "plot_paper_probe_mech_slope - cannot open " << files[ s ] << std::endl;
            return 1;
        }
        auto * pad = panels.main[ s ];
        PaperPlot::Frame( pad, 0.14, 0, 0.66, ymax, ";R;#minus d#LT#DeltaE_{T}^{UE}#GT / d#deltaE_{T}^{data}" );
        auto * leg_class = PaperPlot::Legend( pad, 0.21, 0.70, 0.80, 2, 2 );
        auto * leg_set = PaperPlot::Legend( pad, 0.21, 0.70, 0.80, 2, 2 );
        for ( int m = 0; m < 2; ++m )
        {
            auto * g_pred = new TGraph();
            for ( double radius = 0.2; radius < 0.6001; radius += 0.01 )
            {
                g_pred -> SetPoint( g_pred -> GetN(), radius, m == 0 ? PlotProbeMech::RhoSlope( radius ) : PlotProbeMech::IterSlope( radius ) );
            }
            PaperPlot::Line( g_pred, colors[ m ], 2 );
        }
        for ( int m = 0; m < 2; ++m )
        {
            for ( int c = 0; c < 4; ++c )
            {
                auto * g = new TGraphErrors();
                for ( int r = 2; r <= 6; ++r )
                {
                    auto * h2 = dynamic_cast< TH2 * >( f -> Get( Form( "h2_cov_%s_r%02d_c%d", sets[ m ], r, c ) ) );
                    if ( !h2 || h2 -> GetEntries() < 1000 ) { continue; }
                    const double sx = h2 -> GetRMS( 1 );
                    const double sy = h2 -> GetRMS( 2 );
                    if ( sx <= 0 || sy <= 0 ) { continue; }
                    const double corr = h2 -> GetCovariance() / ( sx * sy );
                    const int i = g -> GetN();
                    g -> SetPoint( i, 0.1 * r + 0.009 * ( c - 1.5 ), -corr * sy / sx );
                    g -> SetPointError( i, 0, std::sqrt( ( 1. - corr * corr ) / h2 -> GetEntries() ) * sy / sx );
                    if ( r == 4 )
                    {
                        std::cout << "PAPER probe_mech_slope " << keys[ s ] << " " << sets[ m ] << " R 0.4 " << edges[ c ] << "-" << edges[ c + 1 ]
                                  << " slope " << corr * sy / sx << " +- " << g -> GetErrorY( i ) << std::endl;
                    }
                }
                PaperPlot::StyleData( g, c, 1.15 );
                g -> SetMarkerColor( colors[ m ] );
                g -> SetLineColor( colors[ m ] );
                g -> Draw( "P SAME" );
                if ( m == 0 )
                {
                    auto * key = new TGraph();
                    PaperPlot::StyleData( key, c, 1.15 );
                    key -> SetMarkerColor( kBlack );
                    leg_class -> AddEntry( key, Form( "%d#minus%d %%", edges[ c ], edges[ c + 1 ] ), "p" );
                }
                if ( c == 0 )
                {
                    auto * key = new TGraph();
                    key -> SetMarkerStyle( 20 );
                    key -> SetMarkerSize( 1.3 );
                    key -> SetMarkerColor( colors[ m ] );
                    leg_set -> AddEntry( key, set_names[ m ], "p" );
                }
            }
        }
        auto * key_line = new TGraph();
        key_line -> SetLineStyle( 2 );
        key_line -> SetLineWidth( 3 );
        key_line -> SetLineColor( kGray + 2 );
        leg_set -> AddEntry( key_line, "Excluded-area share", "l" );
        if ( s == 0 ) { leg_class -> Draw(); }
        else { leg_set -> Draw(); }
        PaperPlot::Label( pad, { systems[ s ], "Embedded jets" } );
    }
    gSystem -> Exec( "mkdir -p plots/paper" );
    PaperPlot::Save( panels, Form( "plots/paper/paper_probe_mech_slope_%s.pdf", tag.c_str() ) );
    return 0;
}

#endif  // _PLOT_PAPER_PROBE_MECH_SLOPE_C_
