// plot_paper_decomp_v2.C
// Paper figure: decomposition of sigma( delta E_T ) of one subtracted set ( rho or sub1 ) at one cone radius, with
// the same curves for every set ( v1, plot_paper_decomp_rho.C, was drawn for rho only and the iterative set had a
// different curve set in plot_paper_pred.C ). Measured width ( markers, open boxes: systematic uncertainty ) and,
// as lines: tower-correlator sum over all pairs of a cone, same tower + 8 neighbors, same tower, independent towers
// at fixed N, cones of shuffled towers. For a set without flow modulation in Au+Au one more line: independent
// towers + v2 term ( RcSummary::Prediction ); the term does not apply to a modulated set.
// Au+Au left, O+O right; lower pads: ratio to the measured width, gray band: systematic uncertainty of the data.
// Inputs: merged files of the histogram pass and of the correlator pass per system, the systematics text file.
// Output: plots/paper/paper_decomp_<set>_<tag>.pdf; numbers printed ( lines starting with DECOMP ).
// Run compiled from the project root: root -l -b -q 'macros/plotting/plot_paper_decomp_v2.C+( ... )'
#ifndef _PLOT_PAPER_DECOMP_V2_C_
#define _PLOT_PAPER_DECOMP_V2_C_

#include "paper_plot.h"
#include "plot_rc_decomp_rho.C"
#include "plot_paper_pred.C"

int plot_paper_decomp_v2( const std::string & auau_hists = "auau_data.root",
                           const std::string & auau_corr = "ppg04corr_auau_data.root",
                           const std::string & oo_hists = "oo_data.root",
                           const std::string & oo_corr = "ppg04corr_oo_data.root",
                           const std::string & syst_file = "calib/paper/rc_syst_totals_v1.txt",
                           const std::string & tag = "p1",
                           const int radius_index = 4,
                           const std::string & set = "rho" )
{
    const std::vector< std::string > hists = { auau_hists, oo_hists };
    const std::vector< std::string > corrs = { auau_corr, oo_corr };
    const std::vector< std::string > keys = { "auau", "oo" };
    const std::vector< std::string > systems = { "Au+Au #sqrt{s_{NN}} = 200 GeV", "O+O #sqrt{s_{NN}} = 200 GeV" };
    const std::vector< double > ymax = { 9.0, 2.3 };
    const std::vector< std::string > layers = { "em", "ih", "oh" };
    const std::vector< std::string > names = { "All tower pairs", "Same tower + 8 neighbors", "Same tower", "Independent towers", "Shuffled towers" };
    const std::vector< std::string > tags = { "all", "near", "diag", "fixed", "shuffled" };
    const std::vector< unsigned int > colors = { 1, 2, 3, 4, 5 };
    const std::vector< int > styles = { 1, 9, 7, 2, 10 };
    const std::string r = Form( "r%02d", radius_index );
    const double radius = 0.1 * radius_index;
    const std::string set_label = ( set == "rho" ) ? "#rho method" : ( set == "sub1" ) ? "Iterative method" : set;

    auto panels = PaperPlot::MakePanels( ( "c_paper_decomp_" + set ).c_str(), true );
    for ( int s = 0; s < 2; ++s )
    {
        auto * f_hists = TFile::Open( hists[ s ].c_str() );
        auto * f_corr = TFile::Open( corrs[ s ].c_str() );
        if ( !f_hists || f_hists -> IsZombie() || !f_corr || f_corr -> IsZombie() )
        {
            std::cout << "plot_paper_decomp_v2 - cannot open the files of " << keys[ s ] << std::endl;
            return 1;
        }
        auto * dir = dynamic_cast< TDirectory * >( f_hists -> Get( "z60" ) );
        auto * h_cent = dir ? dynamic_cast< TH1 * >( dir -> Get( "h_cent" ) ) : nullptr;
        auto * h2 = dir ? dynamic_cast< TH2 * >( dir -> Get( ( "h2_rc_" + set + "_" + r ).c_str() ) ) : nullptr;
        auto * h2s = dir ? dynamic_cast< TH2 * >( dir -> Get( ( "h2_rcshuf_" + set + "_" + r ).c_str() ) ) : nullptr;
        if ( !h_cent || !h2 ) { return 1; }
        const auto syst = PaperPlot::ReadSyst( syst_file, keys[ s ], radius_index );

        auto * g_meas = new TGraphErrors();
        auto * g_v2 = new TGraph();
        auto * g_v2_ratio = new TGraph();
        // the v2 term applies only to a set without flow modulation, and only Au+Au has the flow input
        const bool with_v2 = ( s == 0 && set == "sub1" );
        TGraph * g_pred_v2 = with_v2 ? RcSummary::Prediction( dir, radius_index, true ) : nullptr;
        std::vector< TGraph * > g;
        std::vector< TGraph * > g_ratio;
        for ( int j = 0; j < 5; ++j )
        {
            g.push_back( new TGraph() );
            g_ratio.push_back( new TGraph() );
        }
        for ( int k = 0; k < RcDecompRho::k_nclass; ++k )
        {
            const double measured = RcDecompRho::ClassVarianceRms( h2, k );
            const double shuffled = RcDecompRho::ClassVarianceRms( h2s, k );
            double sw = 0;
            double sv_fixed = 0;
            for ( int bin = 10 * k + 1; bin <= 10 * k + 10; ++bin )
            {
                const double w = h_cent -> GetBinContent( bin );
                if ( w <= 0 ) { continue; }
                double var = 0;
                for ( const auto & l : layers )
                {
                    auto * p_tow = dynamic_cast< TProfile * >( dir -> Get( ( "p_tow_" + set + "_" + l ).c_str() ) );
                    auto * p_n = dynamic_cast< TProfile * >( dir -> Get( ( "p_rc_ntow_" + r + "_" + l ).c_str() ) );
                    if ( !p_tow || !p_n ) { continue; }
                    var += p_n -> GetBinContent( bin ) * std::pow( p_tow -> GetBinError( bin ), 2 );
                }
                sw += w;
                sv_fixed += w * var;
            }
            if ( sw <= 0 || measured <= 0 ) { continue; }
            const auto corr = PlotCorr::Load( f_corr, set, "tot", k );
            double all = 0;
            double near = 0;
            double diag = 0;
            if ( corr.ok )
            {
                all = std::sqrt( std::max( 0., PlotCorr::ConeVariance( corr, radius ) ) );
                near = std::sqrt( std::max( 0., PlotCorr::ConeVariance( corr, radius, 1 ) ) );
                diag = std::sqrt( std::max( 0., PlotCorr::ConeVariance( corr, radius, 0 ) ) );
            }
            const double x = 10 * k + 5;
            const int i = g_meas -> GetN();
            g_meas -> SetPoint( i, x, measured );
            const double values[ 5 ] = { all, near, diag, std::sqrt( sv_fixed / sw ), shuffled };
            std::cout << "DECOMP " << keys[ s ] << " " << set << " " << r << " " << 10 * k << "-" << 10 * k + 10 << " measured " << measured;
            for ( int j = 0; j < 5; ++j )
            {
                if ( values[ j ] <= 0 ) { continue; }
                g[ j ] -> SetPoint( g[ j ] -> GetN(), x, values[ j ] );
                g_ratio[ j ] -> SetPoint( g_ratio[ j ] -> GetN(), x, values[ j ] / measured );
                std::cout << " " << tags[ j ] << " " << values[ j ];
            }
            if ( g_pred_v2 )
            {
                for ( int ip = 0; ip < g_pred_v2 -> GetN(); ++ip )
                {
                    if ( std::abs( g_pred_v2 -> GetX()[ ip ] - x ) > 0.5 ) { continue; }
                    g_v2 -> SetPoint( g_v2 -> GetN(), x, g_pred_v2 -> GetY()[ ip ] );
                    g_v2_ratio -> SetPoint( g_v2_ratio -> GetN(), x, g_pred_v2 -> GetY()[ ip ] / measured );
                    std::cout << " fixed_v2 " << g_pred_v2 -> GetY()[ ip ];
                }
            }
            std::cout << std::endl;
        }

        auto * pad = panels.main[ s ];
        PaperPlot::Frame( pad, 0, 0, 80, ymax[ s ], ";Centrality [%];#sigma(#deltaE_{T}) [GeV]", 1 );
        for ( int j = 4; j >= 0; --j ) { PaperPlot::Line( g[ j ], PlotUtils::Color( colors[ j ] ), styles[ j ] ); }
        if ( g_v2 -> GetN() > 0 ) { PaperPlot::Line( g_v2, PlotUtils::Color( 4 ), 1 ); }
        PaperPlot::StyleData( g_meas, 0 );
        PaperPlot::Boxes( g_meas, syst, 1.8 );
        g_meas -> Draw( "P SAME" );
        if ( s == 0 )
        {
            auto * leg = PaperPlot::Legend( pad, 0.31, 0.70, 0.95, 3 );
            leg -> AddEntry( g_meas, "Data", "p" );
            leg -> AddEntry( g[ 0 ], names[ 0 ].c_str(), "l" );
            leg -> AddEntry( g[ 1 ], names[ 1 ].c_str(), "l" );
            leg -> Draw();
            if ( g_v2 -> GetN() > 0 )
            {
                auto * leg_v2 = PaperPlot::Legend( pad, 0.21, 0.20, 0.80, 1 );
                leg_v2 -> AddEntry( g_v2, "Independent towers + v_{2}", "l" );
                leg_v2 -> Draw();
            }
        }
        else
        {
            auto * leg = PaperPlot::Legend( pad, 0.24, 0.27, 0.90, 3 );
            for ( int j = 2; j < 5; ++j ) { leg -> AddEntry( g[ j ], names[ j ].c_str(), "l" ); }
            leg -> Draw();
        }
        PaperPlot::Label( pad, { systems[ s ], Form( "%s, R = 0.%d", set_label.c_str(), radius_index ) }, false, 0.93, 0.925, true );

        auto * rpad = panels.ratio[ s ];
        PaperPlot::Frame( rpad, 0, 0.68, 80, 1.12, ";Centrality [%];Calc. / data", 2 );
        PaperPred::UnityBand( syst, 10. );
        auto * unity = new TLine( 0, 1, 80, 1 );
        unity -> SetLineStyle( 2 );
        unity -> SetLineColor( kGray + 2 );
        unity -> Draw();
        for ( int j = 4; j >= 0; --j ) { PaperPlot::Line( g_ratio[ j ], PlotUtils::Color( colors[ j ] ), styles[ j ] ); }
        if ( g_v2_ratio -> GetN() > 0 ) { PaperPlot::Line( g_v2_ratio, PlotUtils::Color( 4 ), 1 ); }
    }
    gSystem -> Exec( "mkdir -p plots/paper" );
    PaperPlot::Save( panels, Form( "plots/paper/paper_decomp_%s_%s.pdf", set.c_str(), tag.c_str() ) );
    return 0;
}

#endif  // _PLOT_PAPER_DECOMP_V2_C_
