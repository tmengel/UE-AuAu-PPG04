// plot_paper_corr_short_dphi_v2.C
// v2: input from PPG04Corr_v3 ( 1 % classes ), averaged over each 10 % class ( corr_range.h ).
// Paper figure: tower E_T correlator C / C( 0, 0 ) of the rho set against delta phi within one eta ring, for the
// 0-10 % and 50-60 % classes, Au+Au in the left panel and O+O in the right one. Data as closed markers with
// statistical bars, weighted HIJING as lines with a band of the statistical uncertainty. Logarithmic y axis: a line
// ends where the correlator is compatible with the lower edge of the frame ( O+O HIJING at large delta phi ).
// Inputs: merged PPG04Corr output of data and of weighted HIJING for both systems.
// Output: plots/paper/paper_corr_short_dphi_<tag>.pdf
#ifndef _PLOT_PAPER_CORR_SHORT_DPHI_V2_C_
#define _PLOT_PAPER_CORR_SHORT_DPHI_V2_C_

#include "paper_plot.h"
#include "plot_corr.C"
#include "corr_range.h"

int plot_paper_corr_short_dphi_v2( const std::string & auau_data = "ppg04corr_auau_data.root",
                                const std::string & auau_sim  = "ppg04corr_auau_sim_hijing.root",
                                const std::string & oo_data   = "ppg04corr_oo_data.root",
                                const std::string & oo_sim    = "ppg04corr_oo_sim_hijing.root",
                                const std::string & tag       = "p1" )
{
    const std::vector< std::string > data_files = { auau_data, oo_data };
    const std::vector< std::string > sim_files = { auau_sim, oo_sim };
    const std::vector< std::string > systems = { "Au+Au #sqrt{s_{NN}} = 200 GeV", "O+O #sqrt{s_{NN}} = 200 GeV" };
    const int classes[ 2 ] = { 0, 5 };
    const int n_dphi = 13;
    const double k_ymin = 2.e-4;

    auto panels = PaperPlot::MakePanels( "c_paper_corr_short_dphi" );
    for ( int s = 0; s < 2; ++s )
    {
        auto * f_data = TFile::Open( data_files[ s ].c_str() );
        auto * f_sim = TFile::Open( sim_files[ s ].c_str() );
        if ( !f_data || f_data -> IsZombie() || !f_sim || f_sim -> IsZombie() )
        {
            std::cout << "plot_paper_corr_short_dphi_v2 - cannot open " << data_files[ s ] << " or " << sim_files[ s ] << std::endl;
            return 1;
        }
        auto * pad = panels.main[ s ];
        pad -> SetLogy();
        PaperPlot::Frame( pad, 0, k_ymin, 1.36, 1.2, ";#Delta#phi [rad];C(#Delta#phi) / C(0)" );
        auto * leg = PaperPlot::Legend( pad, 0.52, 0.70, 0.95, 3 );
        std::vector< TGraphErrors * > data_graphs;
        TGraphErrors * g_first_sim = nullptr;
        for ( int j = 0; j < 2; ++j )
        {
            for ( int src = 1; src >= 0; --src )
            {
                const PlotCorr::Corr r = PlotCorr::LoadRange( src == 0 ? f_data : f_sim, "rho", "tot", 10 * classes[ j ], 10 * classes[ j ] + 10 );
                if ( !r.ok || r.c[ 0 ][ 0 ] <= 0 )
                {
                    std::cout << "plot_paper_corr_short_dphi_v2 - no correlator for class " << classes[ j ] << std::endl;
                    return 1;
                }
                auto * g = new TGraphErrors();
                for ( int d = 1; d <= n_dphi; ++d )
                {
                    // log axis: a HIJING line ends where its band reaches the lower edge of the frame
                    if ( r.c[ 0 ][ d ] - r.e[ 0 ][ d ] <= k_ymin * r.c[ 0 ][ 0 ] ) { break; }
                    g -> SetPoint( d - 1, d * PlotCorr::k_dphi, r.c[ 0 ][ d ] / r.c[ 0 ][ 0 ] );
                    g -> SetPointError( d - 1, 0, r.e[ 0 ][ d ] / r.c[ 0 ][ 0 ] );
                }
                if ( src == 1 )
                {
                    PaperPlot::Band( g, PlotUtils::Color( j ) );
                    if ( !g_first_sim ) { g_first_sim = g; }
                }
                else
                {
                    PaperPlot::StyleData( g, j );
                    data_graphs.push_back( g );
                    leg -> AddEntry( g, Form( "Data, %d#minus%d %%", 10 * classes[ j ], 10 * classes[ j ] + 10 ), "p" );
                }
                std::cout << "PAPER corr_short_dphi " << ( s == 0 ? "auau" : "oo" ) << ( src == 0 ? " data " : " hijing " )
                          << 10 * classes[ j ] << "-" << 10 * classes[ j ] + 10 << " first neighbor " << g -> GetPointY( 0 ) << std::endl;
            }
        }
        for ( auto * g : data_graphs ) { g -> Draw( "P SAME" ); }
        auto * g_key = dynamic_cast< TGraphErrors * >( g_first_sim -> Clone() );
        g_key -> SetLineColor( kGray + 2 );
        g_key -> SetFillColorAlpha( kGray + 2, 0.30 );
        leg -> AddEntry( g_key, "HIJING", "lf" );
        if ( s == 0 ) { leg -> Draw(); }
        PaperPlot::Label( pad, { systems[ s ], "Towers at equal #eta" }, false, 0.93, 0.925, true );
    }
    gSystem -> Exec( "mkdir -p plots/paper" );
    PaperPlot::Save( panels, Form( "plots/paper/paper_corr_short_dphi_%s.pdf", tag.c_str() ) );
    return 0;
}

#endif  // _PLOT_PAPER_CORR_SHORT_DPHI_V2_C_
