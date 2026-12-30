// plot_ep_res.C
// Note figure: resolution of the full sEPD event plane ( S + N ) against centrality for the second and the third
// harmonic, from the sub-event correlation and the chi relation, in bins of res_step percent.
// Input: merged output of PPG04EPDep.C. Output: plots/ep/ep_res_<tag>.pdf.
#ifndef _PLOT_EP_RES_C_
#define _PLOT_EP_RES_C_

#include "ep_plot.h"

int plot_ep_res( const std::string & infile = "epdep.root",
                 const std::string & tag = "final",
                 const int res_step = 5 )
{
    auto * f = TFile::Open( infile.c_str() );
    if ( !f || f -> IsZombie() )
    {
        std::cout << "plot_ep_res - cannot open " << infile << std::endl;
        return 1;
    }
    auto panels = PaperPlot::MakePanels( "c_ep_res", false, 1 );
    PaperPlot::Frame( panels.main[ 0 ], 0, 0, 80, 0.85, ";Centrality [%];Event-plane resolution" );
    auto * leg = PaperPlot::Legend( panels.main[ 0 ], 0.70, 0.76, 0.93, 2 );
    for ( int n = 2; n <= 3; ++n )
    {
        auto * p = dynamic_cast< TProfile * >( f -> Get( Form( "p_res%d", n ) ) );
        if ( !p ) { return 1; }
        const auto res = EpPlot::Resolution( p, res_step );
        auto * g = new TGraphErrors();
        for ( int c = 0; c < 80; c += res_step ) { g -> SetPoint( g -> GetN(), c + 0.5 * res_step, res[ c ] ); }
        EpPlot::Print( Form( "resolution n = %d", n ), g );
        PaperPlot::StyleData( g, n - 2, 1.15 );
        g -> Draw( "P SAME" );
        leg -> AddEntry( g, Form( "n = %d", n ), "p" );
    }
    leg -> Draw();
    PaperPlot::Label( panels.main[ 0 ], { "Au+Au #sqrt{s_{NN}} = 200 GeV", "sEPD, 2.0 < |#eta| < 4.9" }, false, 0.21, 0.925 );
    gSystem -> Exec( "mkdir -p plots/ep" );
    PaperPlot::Save( panels, Form( "plots/ep/ep_res_%s.pdf", tag.c_str() ) );
    return 0;
}

#endif  // _PLOT_EP_RES_C_
