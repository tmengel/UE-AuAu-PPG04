// plot_paper_window_scaling.C
// Paper figure: width of the calorimeter-window E_T sum, sqrt( < sigma_evt^2 > ), against the window area n m in
// towers, Au+Au ( left ) and O+O ( right ), rho method, four well-separated centrality classes. Lines: the
// equal-weight log-log fit sigma_1 ( n m )^k ( PlotWindowKv4::LogFit ), k in the legend. Statistical uncertainties
// are smaller than the markers; the points of one class come from the same events and are correlated.
// Inputs: outputs of PPG04Hists ( p_winsig_<set>_<n>x<m>, directory z60 ) for the two systems.
// Output: plots/paper/paper_window_scaling_<tag>.pdf
#ifndef _PLOT_PAPER_WINDOW_SCALING_C_
#define _PLOT_PAPER_WINDOW_SCALING_C_

#include "paper_plot.h"
#include "plot_window_k_v4.C"

int plot_paper_window_scaling( const std::string & auau_data = "auau_data.root",
                               const std::string & oo_data = "oo_data.root",
                               const std::string & tag = "p1",
                               const std::string & set = "rho",
                               const std::string & zclass = "z60" )
{
    PlotUtils::SetStyle();
    const std::vector< std::string > systems = { "Au+Au #sqrt{s_{NN}} = 200 GeV", "O+O #sqrt{s_{NN}} = 200 GeV" };
    const std::vector< std::string > files = { auau_data, oo_data };
    const std::vector< std::pair< int, int > > classes = { { 0, 10 }, { 20, 30 }, { 40, 50 }, { 60, 70 } };
    const std::vector< Color_t > colors = { kBlack, kAzure + 2, kRed + 1, kGreen + 3 };
    // frame limits: the lines rise to the right: label in the upper left corner, legend below the lines at the lower right
    const std::vector< double > ymin = { 0.01, 0.012 };
    const std::vector< double > ymax = { 30., 8. };
    auto panels = PaperPlot::MakePanels( "c_window_scaling" );
    for ( unsigned int s = 0; s < 2; ++s )
    {
        auto * f = TFile::Open( files[ s ].c_str() );
        if ( !f || f -> IsZombie() )
        {
            std::cout << "plot_paper_window_scaling - cannot open " << files[ s ] << std::endl;
            return 1;
        }
        auto * dir = f -> GetDirectory( zclass.c_str() );
        if ( !dir )
        {
            std::cout << "plot_paper_window_scaling - no directory " << zclass << std::endl;
            return 1;
        }
        auto * pad = panels.main[ s ];
        pad -> SetLogx();
        pad -> SetLogy();
        PaperPlot::Frame( pad, 0.7, ymin[ s ], 200., ymax[ s ], ";Window area n#timesm [towers];Window width [GeV]" );
        const double y_leg = PaperPlot::Label( pad, { systems[ s ] } );
        auto * leg = PaperPlot::Legend( pad, 0.50, 0.47, 0.95, static_cast< int >( classes.size() ) );
        for ( unsigned int ic = 0; ic < classes.size(); ++ic )
        {
            auto * g = new TGraph();
            std::vector< double > area;
            std::vector< double > quad;
            for ( const auto & w : PlotWindowKv3::k_windows )
            {
                double m = 0;
                double q = 0;
                double e = 0;
                if ( !PlotWindowKv3::Point( dir, set, w, classes[ ic ].first, classes[ ic ].second, m, q, e ) ) { continue; }
                area.push_back( w.first * w.second );
                quad.push_back( q );
                g -> SetPoint( g -> GetN(), w.first * w.second, q );
            }
            double k = 0;
            double sigma1 = 0;
            if ( !PlotWindowKv4::LogFit( area, quad, k, sigma1 ) ) { continue; }
            auto * fit = new TF1( Form( "f_scaling_%u_%u", s, ic ), "[0]*pow(x,[1])", 0.8, 170. );
            fit -> SetParameters( sigma1, k );
            fit -> SetLineColor( colors[ ic ] );
            fit -> SetLineWidth( 2 );
            fit -> Draw( "SAME" );
            PaperPlot::StyleData( g, ic, 1.1 );
            g -> SetLineColor( colors[ ic ] );
            g -> SetLineWidth( 2 );
            g -> Draw( "P SAME" );
            leg -> AddEntry( g, Form( "%d#minus%d %%, k = %.3f", classes[ ic ].first, classes[ ic ].second, k ), "lp" );
            std::cout << Form( "PSCALING %s %d-%d k %.4f sigma_1 %.4f", s == 0 ? "auau" : "oo", classes[ ic ].first, classes[ ic ].second, k, sigma1 )
                      << std::endl;
        }
        leg -> Draw();
        ( void ) y_leg;
        pad -> RedrawAxis();
    }
    gSystem -> Exec( "mkdir -p plots/paper" );
    PaperPlot::Save( panels, Form( "plots/paper/paper_window_scaling_%s.pdf", tag.c_str() ) );
    return 0;
}

#endif  // _PLOT_PAPER_WINDOW_SCALING_C_
