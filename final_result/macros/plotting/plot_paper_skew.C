// plot_paper_skew.C
// Paper figure: skewness of the random-cone delta E_T distribution against centrality for one cone size, Au+Au
// in the left panel and O+O in the right one. Data as closed markers, the same events with shuffled towers as
// open markers ( both measured ), HIJING as a line with a band of its statistical uncertainty.
// The cumulants and their uncertainties come from RcCumulants::Graphs of plot_rc_cumulants.C, so the numbers
// are those of the single-system figures.
// Inputs: data and simulation files of the histogram pass for each system ( the simulation file is an argument:
// the single-system O+O figure used the 220 kHz sample, the reference sample of the paper is the one without
// pileup ).
// Output: plots/paper/paper_skew_<tag>.pdf
#ifndef _PLOT_PAPER_SKEW_C_
#define _PLOT_PAPER_SKEW_C_

#include "paper_plot.h"
#include "plot_rc_cumulants.C"

int plot_paper_skew( const std::string & auau_file = "auau_data.root",
                     const std::string & oo_file = "oo_data.root",
                     const std::string & auau_sim = "auau_sim_hijing.root",
                     const std::string & oo_sim = "oo_sim_nopileup.root",
                     const std::string & tag = "p1",
                     const int radius = 4,
                     const double ymax = 1.1,
                     const std::string & set = "rho",
                     const std::string & zclass = "z60" )
{
    const std::vector< std::string > files = { auau_file, oo_file };
    const std::vector< std::string > sims = { auau_sim, oo_sim };
    const std::vector< std::string > keys = { "auau", "oo" };
    const std::vector< std::string > systems = { "Au+Au #sqrt{s_{NN}} = 200 GeV", "O+O #sqrt{s_{NN}} = 200 GeV" };
    const int q = 0;  // index of the skewness in RcCumulants::Graphs

    auto panels = PaperPlot::MakePanels( "c_paper_skew" );
    for ( int s = 0; s < 2; ++s )
    {
        auto * fd = TFile::Open( files[ s ].c_str() );
        auto * fs = TFile::Open( sims[ s ].c_str() );
        if ( !fd || fd -> IsZombie() || !fs || fs -> IsZombie() )
        {
            std::cout << "plot_paper_skew - cannot open the inputs of " << keys[ s ] << std::endl;
            return 1;
        }
        auto * dd = dynamic_cast< TDirectory * >( fd -> Get( zclass.c_str() ) );
        auto * ds = dynamic_cast< TDirectory * >( fs -> Get( zclass.c_str() ) );
        if ( !dd || !ds )
        {
            std::cout << "plot_paper_skew - no directory " << zclass << std::endl;
            return 1;
        }
        const auto g_data = RcCumulants::Graphs( dd, Form( "h2_rc_%s_r%02d", set.c_str(), radius ), keys[ s ] + "_data", 0. );
        const auto g_shuf = RcCumulants::Graphs( dd, Form( "h2_rcshuf_%s_r%02d", set.c_str(), radius ), keys[ s ] + "_shuf", 0. );
        const auto g_sim = RcCumulants::Graphs( ds, Form( "h2_rc_%s_r%02d", set.c_str(), radius ), keys[ s ] + "_hijing", 0. );
        if ( g_data.empty() || g_shuf.empty() || g_sim.empty() )
        {
            std::cout << "plot_paper_skew - missing histograms" << std::endl;
            return 1;
        }
        auto * pad = panels.main[ s ];
        PaperPlot::Frame( pad, 0., 0., 80., ymax, ";Centrality [%];Skewness #gamma_{1}" );
        PaperPlot::Band( g_sim[ q ], kRed + 1 );
        PaperPlot::StyleData( g_shuf[ q ], 1 );
        g_shuf[ q ] -> SetMarkerStyle( 25 );
        g_shuf[ q ] -> Draw( "PZ SAME" );
        PaperPlot::StyleData( g_data[ q ], 0 );
        g_data[ q ] -> Draw( "PZ SAME" );
        std::cout << Form( "SKEW %s R=0.%d data first %.3f last %.3f", keys[ s ].c_str(), radius, g_data[ q ] -> GetY()[ 0 ],
                           g_data[ q ] -> GetY()[ g_data[ q ] -> GetN() - 1 ] )
                  << std::endl;
        PaperPlot::Label( pad, { systems[ s ], Form( "Random cones, R = 0.%d", radius ) }, false, 0.94, 0.925, true );
        if ( s == 0 )
        {
            // lower right corner: below every Au+Au point
            auto * leg = PaperPlot::Legend( pad, 0.42, 0.375, 0.94, 3 );
            leg -> SetMargin( 0.16 );
            leg -> AddEntry( g_data[ q ], "Data", "p" );
            leg -> AddEntry( g_shuf[ q ], "Data, shuffled towers", "p" );
            leg -> AddEntry( g_sim[ q ], "HIJING", "lf" );
            leg -> Draw();
        }
    }
    gSystem -> Exec( "mkdir -p plots/paper" );
    PaperPlot::Save( panels, Form( "plots/paper/paper_skew_%s.pdf", tag.c_str() ) );
    return 0;
}

#endif  // _PLOT_PAPER_SKEW_C_
