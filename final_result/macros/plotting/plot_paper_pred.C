// plot_paper_pred.C
// Paper figure: sigma( delta E_T ) of the iterative set without flow modulation against centrality, compared
// with the calculations ( independent towers at fixed N, the same with the v2 term ) and with cones of shuffled
// towers. Au+Au left, O+O right; lower pads: calculation over measured cones.
// Data are markers with statistical bars and open boxes for the systematic uncertainty; the calculations are
// lines, the shuffled cones a line with its statistical band. The gray band of the lower pads is the systematic
// uncertainty of the data. The boxes use the totals of the default ( rho ) set of the same radius: no separate
// evaluation exists for the iterative set.
// Inputs: the two merged files of the histogram pass ( corrected classes ), the systematics text file.
// Output: plots/paper/paper_pred_<tag>.pdf; the drawn numbers are printed ( lines starting with SUM ).
#ifndef _PLOT_PAPER_PRED_C_
#define _PLOT_PAPER_PRED_C_

#include "paper_plot.h"
#include "plot_rc_summary.C"

namespace PaperPred
{
    // calculation over data, x matched
    inline TGraphErrors * Over( TGraph * num, TGraph * den )
    {
        auto * g = new TGraphErrors();
        for ( int i = 0; i < num -> GetN(); ++i )
        {
            for ( int j = 0; j < den -> GetN(); ++j )
            {
                if ( std::fabs( num -> GetPointX( i ) - den -> GetPointX( j ) ) > 0.1 || den -> GetPointY( j ) <= 0 ) { continue; }
                g -> SetPoint( g -> GetN(), num -> GetPointX( i ), num -> GetPointY( i ) / den -> GetPointY( j ) );
                g -> SetPointError( g -> GetN() - 1, 0, std::max( 0., num -> GetErrorY( i ) ) / den -> GetPointY( j ) );
            }
        }
        return g;
    }

    // band of the relative systematic uncertainty of the data around unity
    inline void UnityBand( const std::vector< std::pair< double, double > > & percent, const double step )
    {
        auto * band = new TGraphAsymmErrors();
        for ( unsigned int i = 0; i < percent.size(); ++i )
        {
            band -> SetPoint( i, ( i + 0.5 ) * step, 1. );
            band -> SetPointError( i, 0.5 * step, 0.5 * step, 0.01 * percent[ i ].first, 0.01 * percent[ i ].second );
        }
        band -> SetFillColorAlpha( kGray + 1, 0.45 );
        band -> SetLineWidth( 0 );
        band -> Draw( "2 SAME" );
    }
}

int plot_paper_pred( const std::string & auau_file = "auau_data.root",
                     const std::string & oo_file = "oo_data.root",
                     const std::string & syst_file = "calib/paper/rc_syst_totals_v1.txt",
                     const std::string & tag = "p1",
                     const int radius = 4,
                     const std::string & zclass = "z60" )
{
    const std::vector< std::string > files = { auau_file, oo_file };
    const std::vector< std::string > keys = { "auau", "oo" };
    const std::vector< std::string > systems = { "Au+Au #sqrt{s_{NN}} = 200 GeV", "O+O #sqrt{s_{NN}} = 200 GeV" };
    const std::vector< double > ymax = { 8.4, 2.2 };
    const std::string r = Form( "r%02d", radius );

    auto panels = PaperPlot::MakePanels( "c_paper_pred", true );
    TGraph * g_flow_legend = nullptr;   // the v2 term exists in Au+Au only; the legend sits in the O+O panel
    for ( int s = 0; s < 2; ++s )
    {
        auto * f = TFile::Open( files[ s ].c_str() );
        if ( !f || f -> IsZombie() )
        {
            std::cout << "plot_paper_pred - cannot open " << files[ s ] << std::endl;
            return 1;
        }
        auto * dir = f -> GetDirectory( zclass.c_str() );
        if ( !dir ) { return 1; }
        auto * g_obs = RcSummary::Width( dir, "h2_rc_sub1_" + r );
        auto * g_shuf = RcSummary::Width( dir, "h2_rcshuf_sub1_" + r );
        auto * g_fixed = RcSummary::Prediction( dir, radius, false );
        auto * g_flow = RcSummary::Prediction( dir, radius, true );
        if ( !g_obs || !g_shuf || !g_fixed )
        {
            std::cout << "plot_paper_pred - no iterative set" << std::endl;
            return 1;
        }
        if ( g_flow && g_flow -> GetN() == 0 ) { g_flow = nullptr; }
        const auto syst = PaperPlot::ReadSyst( syst_file, keys[ s ], radius );

        auto * pad = panels.main[ s ];
        PaperPlot::Frame( pad, 0, 0, 80, ymax[ s ], ";Centrality [%];#sigma(#deltaE_{T}) [GeV]", 1 );
        PaperPlot::Band( g_shuf, PlotUtils::Color( 3 ), 7 );
        PaperPlot::Line( g_fixed, PlotUtils::Color( 2 ), 2 );
        if ( g_flow ) { PaperPlot::Line( g_flow, PlotUtils::Color( 1 ), 1 ); }
        PaperPlot::StyleData( g_obs, 0 );
        PaperPlot::Boxes( g_obs, syst, 1.8 );
        g_obs -> Draw( "P SAME" );
        if ( g_flow ) { g_flow_legend = g_flow; }
        if ( s == 1 )
        {
            auto * leg = PaperPlot::Legend( pad, 0.24, 0.335, 0.90, 4 );
            leg -> AddEntry( g_obs, "Data", "p" );
            leg -> AddEntry( g_shuf, "Shuffled towers", "lf" );
            leg -> AddEntry( g_fixed, "Independent towers", "l" );
            if ( g_flow_legend ) { leg -> AddEntry( g_flow_legend, "Independent towers + v_{2}", "l" ); }
            leg -> Draw();
        }
        PaperPlot::Label( pad, { systems[ s ], Form( "Iterative subtraction, R = 0.%d", radius ) }, false, 0.93, 0.925, true );

        auto * rpad = panels.ratio[ s ];
        PaperPlot::Frame( rpad, 0, 0.62, 80, 1.12, ";Centrality [%];Calc. / data", 2 );
        PaperPred::UnityBand( syst, RcSummary::k_step );
        auto * unity = new TLine( 0, 1, 80, 1 );
        unity -> SetLineStyle( 2 );
        unity -> SetLineColor( kGray + 2 );
        unity -> Draw();
        auto * g_r_shuf = PaperPred::Over( g_shuf, g_obs );
        auto * g_r_fixed = PaperPred::Over( g_fixed, g_obs );
        PaperPlot::Band( g_r_shuf, PlotUtils::Color( 3 ), 7 );
        PaperPlot::Line( g_r_fixed, PlotUtils::Color( 2 ), 2 );
        RcSummary::Print( keys[ s ] + " sub1 " + r, g_obs );
        RcSummary::Print( keys[ s ] + " shuffled " + r, g_shuf );
        RcSummary::Print( keys[ s ] + " fixed-N " + r, g_fixed );
        RcSummary::Print( keys[ s ] + " fixed-N/sub1 " + r, g_r_fixed );
        if ( g_flow )
        {
            auto * g_r_flow = PaperPred::Over( g_flow, g_obs );
            PaperPlot::Line( g_r_flow, PlotUtils::Color( 1 ), 1 );
            RcSummary::Print( keys[ s ] + " fixed-N+v2 " + r, g_flow );
            RcSummary::Print( keys[ s ] + " fixed-N+v2/sub1 " + r, g_r_flow );
        }
    }
    gSystem -> Exec( "mkdir -p plots/paper" );
    PaperPlot::Save( panels, Form( "plots/paper/paper_pred_%s.pdf", tag.c_str() ) );
    return 0;
}

#endif  // _PLOT_PAPER_PRED_C_
