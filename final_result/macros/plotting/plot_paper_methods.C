// plot_paper_methods.C
// Paper figure: sigma( delta E_T ) against centrality for the background estimates ( rho method with and without
// flow modulation, iterative method with and without flow modulation, multiplicity method ). Au+Au left, O+O
// right; lower pads: ratio to the default of the system ( rho method, with flow modulation in Au+Au ).
// One color and marker per method in both panels. The points of a class are displaced in x so that none hides
// another. Bars are statistical; open boxes ( default only ) and the gray band of the lower pads are the
// systematic uncertainty of the default.
// Inputs: the two merged files of the histogram pass ( corrected classes ), the systematics text file.
// Output: plots/paper/paper_methods_<tag>.pdf; the drawn numbers are printed ( lines starting with SUM ).
#ifndef _PLOT_PAPER_METHODS_C_
#define _PLOT_PAPER_METHODS_C_

#include "paper_plot.h"
#include "plot_rc_summary.C"
#include "plot_paper_pred.C"

namespace PaperMethods
{
    struct Method
    {
        std::string set;
        std::string label;
        unsigned int style;   // index of color and marker, the same in both panels
        double dx;            // displacement in x [% centrality]
    };
}

int plot_paper_methods( const std::string & auau_file = "auau_data.root",
                        const std::string & oo_file = "oo_data.root",
                        const std::string & syst_file = "calib/paper/rc_syst_totals_v1.txt",
                        const std::string & tag = "p1",
                        const int radius = 4,
                        const std::string & zclass = "z60" )
{
    const std::vector< std::string > files = { auau_file, oo_file };
    const std::vector< std::string > keys = { "auau", "oo" };
    const std::vector< std::string > systems = { "Au+Au #sqrt{s_{NN}} = 200 GeV", "O+O #sqrt{s_{NN}} = 200 GeV" };
    const std::vector< double > ymax = { 8.4, 2.25 };
    const std::string r = Form( "r%02d", radius );
    // the default comes first: rho with flow modulation in Au+Au, rho in O+O
    const std::vector< std::vector< PaperMethods::Method > > methods = {
        { { "rho", "#rho, flow modulation", 0, 0. },
          { "rhonf", "#rho", 1, -2.6 },
          { "sub1", "Iterative", 2, -1.3 },
          { "sub1fl", "Iterative, flow modulation", 3, 1.3 },
          { "mult", "Multiplicity", 4, 2.6 } },
        { { "rho", "#rho", 1, 0. },
          { "sub1", "Iterative", 2, -1.6 },
          { "mult", "Multiplicity", 4, 1.6 } } };

    auto panels = PaperPlot::MakePanels( "c_paper_methods", true );
    std::vector< TGraphErrors * > legend_graphs;   // Au+Au has all methods; the legend sits in the O+O panel
    for ( int s = 0; s < 2; ++s )
    {
        auto * f = TFile::Open( files[ s ].c_str() );
        if ( !f || f -> IsZombie() )
        {
            std::cout << "plot_paper_methods - cannot open " << files[ s ] << std::endl;
            return 1;
        }
        auto * dir = f -> GetDirectory( zclass.c_str() );
        if ( !dir ) { return 1; }
        const auto syst = PaperPlot::ReadSyst( syst_file, keys[ s ], radius );

        std::vector< TGraphErrors * > graphs;
        std::vector< TGraphErrors * > ratios;
        for ( const auto & m : methods[ s ] )
        {
            auto * g = RcSummary::Width( dir, "h2_rc_" + m.set + "_" + r );
            if ( !g )
            {
                std::cout << "plot_paper_methods - no set " << m.set << std::endl;
                return 1;
            }
            RcSummary::Print( keys[ s ] + " " + m.set + " " + r, g );
            graphs.push_back( g );
            auto * g_ratio = RcSummary::Ratio( g, graphs[ 0 ] );
            // the sets share the events: the statistical uncertainty of the ratio is far below the marker size
            for ( int i = 0; i < g_ratio -> GetN(); ++i ) { g_ratio -> SetPointError( i, 0, 0 ); }
            ratios.push_back( g_ratio );
        }

        auto * pad = panels.main[ s ];
        PaperPlot::Frame( pad, 0, 0, 80, ymax[ s ], ";Centrality [%];#sigma(#deltaE_{T}) [GeV]", 1 );
        auto * leg = ( s == 1 ) ? PaperPlot::Legend( pad, 0.24, 0.385, 0.90, 5 ) : nullptr;
        PaperPlot::Boxes( graphs[ 0 ], syst, 1.0 );
        for ( unsigned int i = methods[ s ].size(); i-- > 0; )
        {
            const auto & m = methods[ s ][ i ];
            PaperPlot::StyleData( graphs[ i ], m.style, 1.15 );
            PaperPlot::Dodge( graphs[ i ], m.dx );
            graphs[ i ] -> Draw( "P SAME" );
        }
        if ( s == 0 ) { legend_graphs = graphs; }
        if ( leg )
        {
            for ( unsigned int i = 0; i < legend_graphs.size(); ++i ) { leg -> AddEntry( legend_graphs[ i ], methods[ 0 ][ i ].label.c_str(), "p" ); }
            leg -> Draw();
        }
        PaperPlot::Label( pad, { systems[ s ], Form( "Random cones, R = 0.%d", radius ) }, false, 0.93, 0.925, true );

        auto * rpad = panels.ratio[ s ];
        PaperPlot::Frame( rpad, 0, 0.90, 80, 1.26, ";Centrality [%];Ratio to default", 2 );
        PaperPred::UnityBand( syst, RcSummary::k_step );
        auto * unity = new TLine( 0, 1, 80, 1 );
        unity -> SetLineStyle( 2 );
        unity -> SetLineColor( kGray + 2 );
        unity -> Draw();
        for ( unsigned int i = 1; i < methods[ s ].size(); ++i )
        {
            PaperPlot::StyleData( ratios[ i ], methods[ s ][ i ].style, 1.15 );
            PaperPlot::Dodge( ratios[ i ], methods[ s ][ i ].dx );
            ratios[ i ] -> Draw( "P SAME" );
            RcSummary::Print( keys[ s ] + " " + methods[ s ][ i ].set + "/default " + r, ratios[ i ] );
        }
    }
    gSystem -> Exec( "mkdir -p plots/paper" );
    PaperPlot::Save( panels, Form( "plots/paper/paper_methods_%s.pdf", tag.c_str() ) );
    return 0;
}

#endif  // _PLOT_PAPER_METHODS_C_
