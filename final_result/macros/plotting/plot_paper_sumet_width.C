// plot_paper_sumet_width.C
// Paper figure: sigma( delta E_T ) against centrality in data and in HIJING. Au+Au left, O+O right ( the O+O
// simulation is the sample without pileup ); lower pads: HIJING over data.
// HIJING is shown twice: weighted so that its distribution of the calorimeter sum E_T equals that of the data
// class ( solid line, band: statistical uncertainty ), and in its own centrality classes ( dashed line ).
// Data are markers with statistical bars and open boxes for the systematic uncertainty; the gray band of the
// lower pads is the systematic uncertainty of the data.
// The widths are computed as in plot_rc_sumet.C ( its functions are reused ).
// Inputs: merged files of the histogram pass ( data and HIJING per system ), the systematics text file.
// Output: plots/paper/paper_sumet_width_<tag>.pdf; the drawn numbers are printed ( lines starting with SUMET ).
#ifndef _PLOT_PAPER_SUMET_WIDTH_C_
#define _PLOT_PAPER_SUMET_WIDTH_C_

#include "paper_plot.h"
#include "plot_rc_sumet.C"
#include "plot_paper_pred.C"

int plot_paper_sumet_width( const std::string & auau_data = "auau_data.root",
                            const std::string & auau_sim = "auau_sim_hijing.root",
                            const std::string & oo_data = "oo_data.root",
                            const std::string & oo_sim = "oo_sim_nopileup.root",
                            const std::string & syst_file = "calib/paper/rc_syst_totals_v1.txt",
                            const std::string & tag = "p1",
                            const int radius = 4,
                            const std::string & set = "rho",
                            const double min_sim = 20,
                            const std::string & zclass = "z60" )
{
    const std::vector< std::string > data_files = { auau_data, oo_data };
    const std::vector< std::string > sim_files = { auau_sim, oo_sim };
    const std::vector< std::string > keys = { "auau", "oo" };
    const std::vector< std::string > systems = { "Au+Au #sqrt{s_{NN}} = 200 GeV", "O+O #sqrt{s_{NN}} = 200 GeV" };
    const std::vector< double > ymax = { 8.4, 2.3 };
    const std::string name = set + Form( "_r%02d", radius );
    const int step = 10;

    auto panels = PaperPlot::MakePanels( "c_paper_sumet_width", true );
    for ( int s = 0; s < 2; ++s )
    {
        auto * f_data = TFile::Open( data_files[ s ].c_str() );
        auto * f_sim = TFile::Open( sim_files[ s ].c_str() );
        if ( !f_data || f_data -> IsZombie() || !f_sim || f_sim -> IsZombie() )
        {
            std::cout << "plot_paper_sumet_width - cannot open the files of " << keys[ s ] << std::endl;
            return 1;
        }
        auto * d_data = f_data -> GetDirectory( zclass.c_str() );
        auto * d_sim = f_sim -> GetDirectory( zclass.c_str() );
        if ( !d_data || !d_sim ) { return 1; }
        auto * h2_data_cx = dynamic_cast< TH2 * >( d_data -> Get( "h2_sumet_cent" ) );
        auto * h2_sim_cx = dynamic_cast< TH2 * >( d_sim -> Get( "h2_sumet_cent" ) );
        auto * h2_data_rc = dynamic_cast< TH2 * >( d_data -> Get( ( "h2_rc_" + name ).c_str() ) );
        auto * h2_sim_rc = dynamic_cast< TH2 * >( d_sim -> Get( ( "h2_rc_" + name ).c_str() ) );
        auto * h2x_sim = dynamic_cast< TH2 * >( d_sim -> Get( ( "h2x_rc_" + name ).c_str() ) );
        if ( !h2_data_cx || !h2_sim_cx || !h2_data_rc || !h2_sim_rc || !h2x_sim )
        {
            std::cout << "plot_paper_sumet_width - missing histograms for " << name << std::endl;
            return 1;
        }
        const auto syst = PaperPlot::ReadSyst( syst_file, keys[ s ], radius );

        auto * g_data = new TGraphErrors();
        auto * g_wgt = new TGraphErrors();
        auto * g_own = new TGraph();
        auto * g_ratio_wgt = new TGraphErrors();
        auto * g_ratio_own = new TGraph();
        for ( int c = 0; c < 80; c += step )
        {
            const double x = c + 0.5 * step;
            auto * p_data = h2_data_rc -> ProjectionY( "p_paper_data", c + 1, c + step );
            auto * p_own = h2_sim_rc -> ProjectionY( "p_paper_own", c + 1, c + step );
            auto * h_wgt = new TH1D( Form( "h_paper_w_%d_%d", s, c ), "", h2x_sim -> GetNbinsY(), h2x_sim -> GetYaxis() -> GetXmin(), h2x_sim -> GetYaxis() -> GetXmax() );
            h_wgt -> SetDirectory( nullptr );
            const double lost = RcSumEt::Weighted( h2_data_cx, h2_sim_cx, h2x_sim, c, c + step, min_sim, h_wgt );
            double s_data = 0;
            double e_data = 0;
            double s_own = 0;
            double e_own = 0;
            double s_wgt = 0;
            double e_wgt = 0;
            RcSumEt::Width( p_data, s_data, e_data );
            RcSumEt::Width( p_own, s_own, e_own );
            RcSumEt::Width( h_wgt, s_wgt, e_wgt );
            if ( p_data -> GetEntries() <= 20 || s_data <= 0 ) { continue; }
            g_data -> SetPoint( g_data -> GetN(), x, s_data );
            g_data -> SetPointError( g_data -> GetN() - 1, 0, e_data );
            std::cout << "SUMET " << keys[ s ] << " " << name << " " << c << "-" << c + step << " data " << s_data;
            if ( h_wgt -> GetEffectiveEntries() > 20 && lost < 0.5 )
            {
                g_wgt -> SetPoint( g_wgt -> GetN(), x, s_wgt );
                g_wgt -> SetPointError( g_wgt -> GetN() - 1, 0, e_wgt );
                g_ratio_wgt -> SetPoint( g_ratio_wgt -> GetN(), x, s_wgt / s_data );
                g_ratio_wgt -> SetPointError( g_ratio_wgt -> GetN() - 1, 0, s_wgt / s_data * std::hypot( e_wgt / s_wgt, e_data / s_data ) );
                std::cout << " weighted " << s_wgt << " ratio " << s_wgt / s_data << " lost " << lost;
            }
            if ( p_own -> GetEffectiveEntries() > 20 && s_own > 0 )
            {
                g_own -> SetPoint( g_own -> GetN(), x, s_own );
                g_ratio_own -> SetPoint( g_ratio_own -> GetN(), x, s_own / s_data );
                std::cout << " own " << s_own << " ratio " << s_own / s_data;
            }
            std::cout << std::endl;
        }

        auto * pad = panels.main[ s ];
        PaperPlot::Frame( pad, 0, 0, 80, ymax[ s ], ";Centrality [%];#sigma(#deltaE_{T}) [GeV]", 1 );
        PaperPlot::Line( g_own, PlotUtils::Color( 2 ), 2 );
        PaperPlot::Band( g_wgt, PlotUtils::Color( 1 ), 1 );
        PaperPlot::StyleData( g_data, 0 );
        PaperPlot::Boxes( g_data, syst, 1.8 );
        g_data -> Draw( "P SAME" );
        if ( s == 1 )
        {
            auto * leg = PaperPlot::Legend( pad, 0.24, 0.27, 0.90, 3 );
            leg -> AddEntry( g_data, "Data", "p" );
            leg -> AddEntry( g_wgt, "HIJING, weighted in #Sigma E_{T}", "lf" );
            leg -> AddEntry( g_own, "HIJING, own centrality", "l" );
            leg -> Draw();
        }
        PaperPlot::Label( pad, { systems[ s ], Form( "Random cones, R = 0.%d", radius ) }, false, 0.93, 0.925, true );

        auto * rpad = panels.ratio[ s ];
        PaperPlot::Frame( rpad, 0, 0.78, 80, 1.22, ";Centrality [%];HIJING / data", 2 );
        PaperPred::UnityBand( syst, step );
        auto * unity = new TLine( 0, 1, 80, 1 );
        unity -> SetLineStyle( 2 );
        unity -> SetLineColor( kGray + 2 );
        unity -> Draw();
        PaperPlot::Line( g_ratio_own, PlotUtils::Color( 2 ), 2 );
        PaperPlot::Band( g_ratio_wgt, PlotUtils::Color( 1 ), 1 );
    }
    gSystem -> Exec( "mkdir -p plots/paper" );
    PaperPlot::Save( panels, Form( "plots/paper/paper_sumet_width_%s.pdf", tag.c_str() ) );
    return 0;
}

#endif  // _PLOT_PAPER_SUMET_WIDTH_C_
