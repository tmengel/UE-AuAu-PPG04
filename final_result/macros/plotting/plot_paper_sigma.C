// plot_paper_sigma.C
// Paper figure: sigma( delta E_T ) of the default ( rho ) set against centrality for R = 0.2 ... 0.6, Au+Au in the
// left panel and O+O in the right one. Statistical bars ( smaller than the markers ) and open boxes for the total
// systematic uncertainty ( calib/paper/rc_syst_totals_v*.txt ).
// Inputs: the two merged files of the histogram pass ( corrected classes ), the systematics text file.
// Output: plots/paper/paper_sigma_<tag>.pdf
#ifndef _PLOT_PAPER_SIGMA_C_
#define _PLOT_PAPER_SIGMA_C_

#include "paper_plot.h"
#include "plot_rc_summary.C"

int plot_paper_sigma( const std::string & auau_file = "auau_data.root",
                      const std::string & oo_file = "oo_data.root",
                      const std::string & syst_file = "calib/paper/rc_syst_totals_v1.txt",
                      const std::string & tag = "p1",
                      const std::string & zclass = "z60" )
{
    const std::vector< std::string > files = { auau_file, oo_file };
    const std::vector< std::string > keys = { "auau", "oo" };
    const std::vector< std::string > systems = { "Au+Au #sqrt{s_{NN}} = 200 GeV", "O+O #sqrt{s_{NN}} = 200 GeV" };
    const std::vector< double > ymax = { 11.5, 3.1 };

    auto panels = PaperPlot::MakePanels( "c_paper_sigma" );
    for ( int s = 0; s < 2; ++s )
    {
        auto * f = TFile::Open( files[ s ].c_str() );
        if ( !f || f -> IsZombie() )
        {
            std::cout << "plot_paper_sigma - cannot open " << files[ s ] << std::endl;
            return 1;
        }
        auto * dir = f -> GetDirectory( zclass.c_str() );
        if ( !dir )
        {
            std::cout << "plot_paper_sigma - no directory " << zclass << std::endl;
            return 1;
        }
        auto * pad = panels.main[ s ];
        PaperPlot::Frame( pad, 0, 0, 80, ymax[ s ], ";Centrality [%];#sigma(#deltaE_{T}) [GeV]" );
        auto * leg = PaperPlot::Legend( pad, 0.70, 0.69, 0.95, 5 );
        for ( int rad = 6; rad >= 2; --rad )
        {
            auto * g = RcSummary::Width( dir, Form( "h2_rc_rho_r%02d", rad ) );
            if ( !g )
            {
                std::cout << "plot_paper_sigma - missing h2_rc_rho_r0" << rad << std::endl;
                return 1;
            }
            PaperPlot::StyleData( g, rad - 2 );
            PaperPlot::Boxes( g, PaperPlot::ReadSyst( syst_file, keys[ s ], rad ), 1.8 );
            g -> Draw( "P SAME" );
            leg -> AddEntry( g, Form( "R = 0.%d", rad ), "p" );
        }
        if ( s == 0 ) { leg -> Draw(); }
        PaperPlot::Label( pad, { systems[ s ], "Random cones" }, false, 0.93, 0.925, true );
    }
    gSystem -> Exec( "mkdir -p plots/paper" );
    PaperPlot::Save( panels, Form( "plots/paper/paper_sigma_%s.pdf", tag.c_str() ) );
    return 0;
}

#endif  // _PLOT_PAPER_SIGMA_C_
