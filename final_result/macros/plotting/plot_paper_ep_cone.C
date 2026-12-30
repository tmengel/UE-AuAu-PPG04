// plot_paper_ep_cone.C
// Paper figure: event-plane dependence of the random-cone delta E_T in Au+Au. Left: in-plane minus out-of-plane
// mean; right: in-plane over out-of-plane standard deviation; both against centrality, corrected for the
// resolution of the sEPD second-order plane ( ep_plot.h ), for the rho and the iterative method with and without
// flow modulation. The sEPD plane ( 2.0 < |eta| < 4.9 ) is independent of the calorimeter fit that the modulation
// uses, so the modulated sets are a closure test of the flow subtraction.
// Input: merged output of PPG04EPDep.C. Output: plots/paper/paper_ep_cone_<tag>.pdf; numbers printed ( SUM ).
#ifndef _PLOT_PAPER_EP_CONE_C_
#define _PLOT_PAPER_EP_CONE_C_

#include "ep_plot.h"

int plot_paper_ep_cone( const std::string & infile = "epdep.root",
                        const std::string & tag = "p1",
                        const int radius = 4,
                        const int res_step = 1,
                        const double ymin_mean = -0.9,
                        const double ymax_mean = 8.0,
                        const double ymin_ratio = 0.96,
                        const double ymax_ratio = 1.42 )
{
    auto * f = TFile::Open( infile.c_str() );
    if ( !f || f -> IsZombie() )
    {
        std::cout << "plot_paper_ep_cone - cannot open " << infile << std::endl;
        return 1;
    }
    auto * p_res = dynamic_cast< TProfile * >( f -> Get( "p_res2" ) );
    if ( !p_res ) { return 1; }
    const auto res = EpPlot::Resolution( p_res, res_step );
    const std::string r = Form( "r%02d", radius );
    const auto sets = EpPlot::Sets();

    auto panels = PaperPlot::MakePanels( "c_paper_ep_cone", false );
    PaperPlot::Frame( panels.main[ 0 ], 0, ymin_mean, 80, ymax_mean,
                      ";Centrality [%];#LT#deltaE_{T}#GT_{in} #minus #LT#deltaE_{T}#GT_{out} [GeV]" );
    EpPlot::Zero( 0, 80 );
    PaperPlot::Frame( panels.main[ 1 ], 0, ymin_ratio, 80, ymax_ratio,
                      ";Centrality [%];#sigma_{in} / #sigma_{out}" );
    EpPlot::Zero( 0, 80, 1. );
    auto * leg = PaperPlot::Legend( panels.main[ 0 ], 0.52, 0.72, 0.95, 4 );
    for ( unsigned int i = sets.size(); i-- > 0; )
    {
        const auto & s = sets[ i ];
        auto get = [ & ]( const char * what ) { return dynamic_cast< TProfile * >( f -> Get( Form( "p_%s_%s_%s", what, s.set.c_str(), r.c_str() ) ) ); };
        auto * p_m = get( "m" );
        auto * p_msq = get( "msq" );
        auto * p_c = get( "c2" );
        auto * p_csq = get( "c2sq" );
        if ( !p_m || !p_msq || !p_c || !p_csq )
        {
            std::cout << "plot_paper_ep_cone - no profiles of " << s.set << std::endl;
            return 1;
        }
        auto * g_mean = new TGraphErrors();
        auto * g_ratio = new TGraphErrors();
        for ( int c = 0; c < 80; c += 10 )
        {
            const auto m = EpPlot::Modulate( p_m, p_msq, p_c, p_csq, c, c + 10, res );
            EpPlot::Add( g_mean, c + 5 + s.dx, m.mean_diff );
            EpPlot::Add( g_ratio, c + 5 + s.dx, m.sigma_ratio );
        }
        EpPlot::Print( "mean in-out " + s.set + " " + r, g_mean );
        EpPlot::Print( "sigma in/out " + s.set + " " + r, g_ratio );
        PaperPlot::StyleData( g_mean, s.style, 1.15 );
        PaperPlot::StyleData( g_ratio, s.style, 1.15 );
        panels.main[ 0 ] -> cd();
        g_mean -> Draw( "P SAME" );
        panels.main[ 1 ] -> cd();
        g_ratio -> Draw( "P SAME" );
    }
    // legend in the order of the sets
    for ( const auto & s : sets )
    {
        auto * dummy = new TGraphErrors();
        PaperPlot::StyleData( dummy, s.style, 1.15 );
        leg -> AddEntry( dummy, s.label.c_str(), "p" );
    }
    panels.main[ 0 ] -> cd();
    leg -> Draw();
    PaperPlot::Label( panels.main[ 0 ], { "Au+Au #sqrt{s_{NN}} = 200 GeV", Form( "Random cones, R = 0.%d", radius ) }, false, 0.93, 0.925, true );
    PaperPlot::Label( panels.main[ 1 ], { "sEPD #Psi_{2}, resolution corrected" }, false, 0.21, 0.925 );
    gSystem -> Exec( "mkdir -p plots/paper" );
    PaperPlot::Save( panels, Form( "plots/paper/paper_ep_cone_%s.pdf", tag.c_str() ) );
    return 0;
}

#endif  // _PLOT_PAPER_EP_CONE_C_
