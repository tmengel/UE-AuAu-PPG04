// plot_rc_cum_flow.C
// kappa_4 / kappa_3 of the random-cone delta E_T distribution against centrality for the rho method with and
// without flow modulation and for shuffled-tower cones, one figure per R ( Au+Au data, merged histogram pass ).
//   plots/rc/rc_k4k3_flow_<tag>_auau_r0X.pdf
// Purpose: test whether the azimuthal modulation of the background drives the rise of kappa_4 / kappa_3 with R.
// An unsubtracted A cos( 2 dphi ) term has kappa_3 = 0 and kappa_4 = -3 A^4 / 8 at fixed A, so it can only
// lower the ratio. Cumulants and uncertainties from RcCumulants::Graphs of plot_rc_cumulants.C.
#ifndef _PLOT_RC_CUM_FLOW_C_
#define _PLOT_RC_CUM_FLOW_C_

#include "plot_rc_cumulants.C"

int plot_rc_cum_flow( const std::string & data_file = "ppg04hists_data.root",
                      const std::string & tag = "final",
                      const std::string & outdir = "plots/rc" )
{
    using namespace RcCumulants;
    PlotUtils::SetStyle();
    auto * fd = TFile::Open( data_file.c_str() );
    if ( !fd || fd -> IsZombie() )
    {
        std::cout << "plot_rc_cum_flow - cannot open the input" << std::endl;
        return 1;
    }
    auto * dd = dynamic_cast< TDirectory * >( fd -> Get( "z60" ) );
    if ( !dd )
    {
        std::cout << "plot_rc_cum_flow - no z60 directory" << std::endl;
        return 1;
    }
    const int q = 3;
    for ( const int r : { 2, 4, 6 } )
    {
        auto g_fl = Graphs( dd, Form( "h2_rc_rho_r%02d", r ), "auau_data", -0.8 );
        auto g_nf = Graphs( dd, Form( "h2_rc_rhonf_r%02d", r ), "auau_data", 0.8 );
        auto g_sh = Graphs( dd, Form( "h2_rcshuf_rho_r%02d", r ), "auau_data", 0. );
        if ( g_fl.empty() || g_nf.empty() || g_sh.empty() )
        {
            std::cout << "plot_rc_cum_flow - missing histograms for R = 0." << r << std::endl;
            return 1;
        }
        Style( g_fl[ q ], kBlack, 20 );
        Style( g_nf[ q ], kAzure + 2, 24 );
        Style( g_sh[ q ], kGray + 2, 25 );
        auto * c = new TCanvas( Form( "c_rc_k4k3_flow_r%02d", r ), "", 500, 500 );
        auto * frame = c -> DrawFrame( 0., 0., k_max, 1.9 * Max( { g_fl[ q ], g_nf[ q ], g_sh[ q ] } ) );
        frame -> SetTitle( ";Centrality [%];#kappa_{4} / #kappa_{3} [GeV]" );
        g_sh[ q ] -> Draw( "PE same" );
        g_nf[ q ] -> Draw( "PE same" );
        g_fl[ q ] -> Draw( "PE same" );
        auto * leg = PlotUtils::MakeLegend( 0.20, 0.57, 0.80, 0.72, 0.036 );
        leg -> AddEntry( g_fl[ q ], "#rho method, with flow modulation", "p" );
        leg -> AddEntry( g_nf[ q ], "#rho method, without flow modulation", "p" );
        leg -> AddEntry( g_sh[ q ], "Shuffled towers", "p" );
        PlotUtils::DrawLabel( PlotUtils::kInternal, { "Au+Au #sqrt{s_{NN}} = 200 GeV", Form( "Random cones R = 0.%d", r ) }, 0.20, 0.88, 0.038 );
        leg -> Draw();
        c -> RedrawAxis();
        PlotUtils::Save( c, Form( "%s/rc_k4k3_flow_%s_auau_r%02d.pdf", outdir.c_str(), tag.c_str(), r ) );
    }
    return 0;
}

#endif
