// plot_paper_corr_v2.C
// Paper figure: long-range v_2{2} of the subtracted tower E_T against centrality, Au+Au left and O+O right.
// v_2{2} = sign( a_2 ) sqrt( |a_2| ) from the cos( 2 delta phi ) coefficient a_2 of the tower correlator at
// |delta eta| > 1.1 divided by < E_T^raw >^2 ( fit with harmonics 1 to 3 ). Data as closed markers per tower set
// ( rho method with the flow modulation, iterative and, in Au+Au, rho method without modulation ); weighted HIJING
// for the last set as a line with a band. Sets without modulation coincide and are displaced in x.
// Inputs: merged PPG04Corr output of data and of weighted HIJING for both systems.
// Output: plots/paper/paper_corr_v2_<tag>.pdf
#ifndef _PLOT_PAPER_CORR_V2_C_
#define _PLOT_PAPER_CORR_V2_C_

#include "paper_plot.h"
#include "plot_corr.C"

namespace PaperCorrV2
{
    inline TGraphErrors * V2( TFile * f, const std::string & set, const std::string & print_tag )
    {
        auto * g = new TGraphErrors();
        for ( int k = 0; k < PlotCorr::k_nclass; ++k )
        {
            const PlotCorr::Corr r = PlotCorr::Load( f, set, "tot", k );
            if ( !r.ok || r.mean_raw <= 0 ) { continue; }
            auto * g_long = PlotCorr::LongRange( r, 12, 1. / ( r.mean_raw * r.mean_raw ) );
            TF1 fit( "fit_v2", "[0] + 2 * [1] * cos( x ) + 2 * [2] * cos( 2 * x ) + 2 * [3] * cos( 3 * x )", -3.2, 3.2 );
            g_long -> Fit( &fit, "Q0" );
            const double a2 = fit.GetParameter( 2 );
            const double e2 = fit.GetParError( 2 );
            const double v2 = ( a2 >= 0 ? 1. : -1. ) * std::sqrt( std::fabs( a2 ) );
            const double ev = ( std::fabs( a2 ) > 0 ) ? 0.5 * e2 / std::sqrt( std::fabs( a2 ) ) : 0;
            const int i = g -> GetN();
            g -> SetPoint( i, 10 * k + 5, v2 );
            g -> SetPointError( i, 0, ev );
            std::cout << "PAPER corr_v2 " << print_tag << " " << set << " " << 10 * k << "-" << 10 * k + 10 << " v2 " << v2 << " +- " << ev << std::endl;
            delete g_long;
        }
        return g;
    }
}  // namespace PaperCorrV2

int plot_paper_corr_v2( const std::string & auau_data = "ppg04corr_auau_data.root",
                        const std::string & auau_sim  = "ppg04corr_auau_sim_hijing.root",
                        const std::string & oo_data   = "ppg04corr_oo_data.root",
                        const std::string & oo_sim    = "ppg04corr_oo_sim_hijing.root",
                        const std::string & tag       = "p1" )
{
    const std::vector< std::string > data_files = { auau_data, oo_data };
    const std::vector< std::string > sim_files = { auau_sim, oo_sim };
    const std::vector< std::string > keys = { "auau", "oo" };
    const std::vector< std::string > systems = { "Au+Au #sqrt{s_{NN}} = 200 GeV", "O+O #sqrt{s_{NN}} = 200 GeV" };
    const std::vector< std::vector< std::string > > sets = { { "rho", "sub1", "rhonf" }, { "rho", "sub1" } };
    const std::vector< std::vector< std::string > > names = { { "#rho with flow", "iterative", "#rho without flow" },
                                                              { "#rho", "iterative" } };
    const std::vector< double > ymin = { -0.15, -0.15 };
    const std::vector< double > ymax = { 0.25, 0.25 };

    auto panels = PaperPlot::MakePanels( "c_paper_corr_v2" );
    for ( int s = 0; s < 2; ++s )
    {
        auto * f_data = TFile::Open( data_files[ s ].c_str() );
        auto * f_sim = TFile::Open( sim_files[ s ].c_str() );
        if ( !f_data || f_data -> IsZombie() || !f_sim || f_sim -> IsZombie() )
        {
            std::cout << "plot_paper_corr_v2 - cannot open " << data_files[ s ] << " or " << sim_files[ s ] << std::endl;
            return 1;
        }
        auto * pad = panels.main[ s ];
        PaperPlot::Frame( pad, 0, ymin[ s ], 80, ymax[ s ], ";Centrality [%];v_{2}{2}" );
        auto * zero = new TLine( 0, 0, 80, 0 );
        zero -> SetLineStyle( 2 );
        zero -> SetLineColor( kGray + 2 );
        zero -> Draw();
        const int n_set = sets[ s ].size();
        auto * leg = PaperPlot::Legend( pad, 0.21, 0.155 + 0.02 + ( n_set + 1 ) * 1.35 * 22. / 470., 0.80, n_set + 1 );
        auto * g_sim = PaperCorrV2::V2( f_sim, sets[ s ].back(), keys[ s ] + "_hijing" );
        PaperPlot::Band( g_sim, PlotUtils::Color( n_set - 1 ) );
        for ( int i = 0; i < n_set; ++i )
        {
            auto * g = PaperCorrV2::V2( f_data, sets[ s ][ i ], keys[ s ] + "_data" );
            PaperPlot::StyleData( g, i );
            if ( i > 0 ) { PaperPlot::Dodge( g, i == 1 ? -1.2 : 1.2 ); }
            g -> Draw( "P SAME" );
            leg -> AddEntry( g, ( "Data, " + names[ s ][ i ] ).c_str(), "p" );
        }
        leg -> AddEntry( g_sim, ( "HIJING, " + names[ s ].back() ).c_str(), "lf" );
        leg -> Draw();
        PaperPlot::Label( pad, { systems[ s ], "Towers, |#Delta#eta| > 1.1" } );
    }
    gSystem -> Exec( "mkdir -p plots/paper" );
    PaperPlot::Save( panels, Form( "plots/paper/paper_corr_v2_%s.pdf", tag.c_str() ) );
    return 0;
}

#endif  // _PLOT_PAPER_CORR_V2_C_
