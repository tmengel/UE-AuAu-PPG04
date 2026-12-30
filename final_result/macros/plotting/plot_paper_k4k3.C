// plot_paper_k4k3.C
// Paper figure: ratio of the fourth to the third cumulant of the random-cone delta E_T distribution against
// centrality for R = 0.2, 0.4 and 0.6, Au+Au in the left panel and O+O in the right one. Data as markers
// ( shifted by -1.5, 0, +1.5 % in centrality so that no point hides another ), HIJING as lines with bands of
// the statistical uncertainty, in the color of the cone size and at the bin centers.
// The cumulants and their uncertainties come from RcCumulants::Graphs of plot_rc_cumulants.C, so the numbers
// are those of the single-system figures.
// Inputs: data and simulation files of the histogram pass for each system ( the simulation file is an argument:
// the single-system O+O figure used the 220 kHz sample, the reference sample of the paper is the one without
// pileup ).
// Output: plots/paper/paper_k4k3_<tag>.pdf
#ifndef _PLOT_PAPER_K4K3_C_
#define _PLOT_PAPER_K4K3_C_

#include "paper_plot.h"
#include "plot_rc_cumulants.C"

int plot_paper_k4k3( const std::string & auau_file = "auau_data.root",
                     const std::string & oo_file = "oo_data.root",
                     const std::string & auau_sim = "auau_sim_hijing.root",
                     const std::string & oo_sim = "oo_sim_nopileup.root",
                     const std::string & tag = "p1",
                     const double ymax_auau = 11.5,
                     const double ymax_oo = 8.0,
                     const std::string & set = "rho",
                     const std::string & zclass = "z60" )
{
    const std::vector< std::string > files = { auau_file, oo_file };
    const std::vector< std::string > sims = { auau_sim, oo_sim };
    const std::vector< std::string > keys = { "auau", "oo" };
    const std::vector< std::string > systems = { "Au+Au #sqrt{s_{NN}} = 200 GeV", "O+O #sqrt{s_{NN}} = 200 GeV" };
    const std::vector< double > ymax = { ymax_auau, ymax_oo };
    const std::vector< int > radii = { 2, 4, 6 };
    const std::vector< double > dodge = { -1.5, 0., 1.5 };
    const int q = 3;  // index of kappa4 / kappa3 in RcCumulants::Graphs

    auto panels = PaperPlot::MakePanels( "c_paper_k4k3" );
    for ( int s = 0; s < 2; ++s )
    {
        auto * fd = TFile::Open( files[ s ].c_str() );
        auto * fs = TFile::Open( sims[ s ].c_str() );
        if ( !fd || fd -> IsZombie() || !fs || fs -> IsZombie() )
        {
            std::cout << "plot_paper_k4k3 - cannot open the inputs of " << keys[ s ] << std::endl;
            return 1;
        }
        auto * dd = dynamic_cast< TDirectory * >( fd -> Get( zclass.c_str() ) );
        auto * ds = dynamic_cast< TDirectory * >( fs -> Get( zclass.c_str() ) );
        if ( !dd || !ds )
        {
            std::cout << "plot_paper_k4k3 - no directory " << zclass << std::endl;
            return 1;
        }
        auto * pad = panels.main[ s ];
        PaperPlot::Frame( pad, 0., 0., 80., ymax[ s ], ";Centrality [%];#kappa_{4} / #kappa_{3} [GeV]" );
        // one row along the bottom of the frame, below every point
        auto * leg = PaperPlot::Legend( pad, 0.18, 0.24, 0.95, 1, 4 );
        leg -> SetMargin( 0.22 );
        leg -> SetColumnSeparation( 0.0 );
        std::vector< TGraphErrors * > g_all;
        for ( unsigned int i = 0; i < radii.size(); ++i )
        {
            const auto g_sim = RcCumulants::Graphs( ds, Form( "h2_rc_%s_r%02d", set.c_str(), radii[ i ] ), keys[ s ] + "_hijing", 0. );
            const auto g_data = RcCumulants::Graphs( dd, Form( "h2_rc_%s_r%02d", set.c_str(), radii[ i ] ), keys[ s ] + "_data", 0. );
            if ( g_data.empty() || g_sim.empty() )
            {
                std::cout << "plot_paper_k4k3 - missing histograms" << std::endl;
                return 1;
            }
            std::cout << Form( "K4K3 %s R=0.%d data first %.3f last %.3f", keys[ s ].c_str(), radii[ i ], g_data[ q ] -> GetY()[ 0 ],
                               g_data[ q ] -> GetY()[ g_data[ q ] -> GetN() - 1 ] )
                      << std::endl;
            PaperPlot::Band( g_sim[ q ], PlotUtils::Color( i ) );
            PaperPlot::StyleData( g_data[ q ], i );
            PaperPlot::Dodge( g_data[ q ], dodge[ i ] );
            g_all.push_back( g_data[ q ] );
            leg -> AddEntry( g_data[ q ], Form( "R = 0.%d", radii[ i ] ), "p" );
        }
        for ( auto * g : g_all ) { g -> Draw( "PZ SAME" ); }
        auto * g_key = new TGraphErrors();
        g_key -> SetLineColor( kGray + 2 );
        g_key -> SetLineWidth( 2 );
        g_key -> SetFillColorAlpha( kGray + 2, 0.30 );
        leg -> AddEntry( g_key, "HIJING", "lf" );
        if ( s == 0 ) { leg -> Draw(); }
        // the label goes to the side where the points are low: right in Au+Au, left in O+O
        if ( s == 0 ) { PaperPlot::Label( pad, { systems[ s ], "Random cones" }, false, 0.94, 0.925, true ); }
        else { PaperPlot::Label( pad, { systems[ s ], "Random cones" } ); }
    }
    gSystem -> Exec( "mkdir -p plots/paper" );
    PaperPlot::Save( panels, Form( "plots/paper/paper_k4k3_%s.pdf", tag.c_str() ) );
    return 0;
}

#endif  // _PLOT_PAPER_K4K3_C_
