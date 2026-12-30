// plot_paper_window_k_pred.C
// Paper figure: exponent k of the calorimeter-window scaling sqrt( < sigma^2 > ) = sigma_1 ( n m )^k against
// centrality, Au+Au ( left ) and O+O ( right ), rho method. Data: closed markers, open boxes = fit range and fit
// weights added in quadrature ( as plot_window_k_v4.C ). HIJING: line with a band of the same two terms.
// Independent towers: dashed line ( PlotWindowKv4::PredictK without the v2 term, which applies only to sets
// without flow modulation ). k = 0.5 as a thin gray line. The fit logic is reused from plot_window_k_v4.C.
// Inputs: outputs of PPG04Hists ( directory z60 ) for data and HIJING of both systems.
// Output: plots/paper/paper_window_k_pred_<tag>.pdf
#ifndef _PLOT_PAPER_WINDOW_K_PRED_C_
#define _PLOT_PAPER_WINDOW_K_PRED_C_

#include "paper_plot.h"
#include "plot_window_k_v4.C"

namespace PaperWindowKPred
{
    // k and its uncertainty ( fit range (+) fit weights ) in one class
    bool KWithError( TDirectory * dir, const std::string & set, const int clo, const int chi, double & k, double & err )
    {
        double sigma1 = 0;
        if ( !PlotWindowKv4::DataK( dir, set, clo, chi, 0, 3, k, sigma1 ) ) { return false; }
        double range = 0;
        for ( int v = 1; v <= 3; ++v )
        {
            double kv = 0;
            double s = 0;
            if ( PlotWindowKv4::DataK( dir, set, clo, chi, v, 3, kv, s ) ) { range = std::max( range, std::abs( kv - k ) ); }
        }
        double k_stat = k;
        double s_stat = 0;
        PlotWindowKv4::DataK( dir, set, clo, chi, 0, 0, k_stat, s_stat );
        err = std::hypot( range, k_stat - k );
        return true;
    }
}

int plot_paper_window_k_pred( const std::string & auau_data = "auau_data.root",
                              const std::string & oo_data = "oo_data.root",
                              const std::string & auau_sim = "auau_sim_hijing.root",
                              const std::string & oo_sim = "oo_sim_nopileup.root",
                              const std::string & tag = "p1",
                              const std::string & set = "rho",
                              const std::string & zclass = "z60" )
{
    PlotUtils::SetStyle();
    const std::vector< std::string > systems = { "Au+Au #sqrt{s_{NN}} = 200 GeV", "O+O #sqrt{s_{NN}} = 200 GeV" };
    const std::vector< std::string > data_files = { auau_data, oo_data };
    const std::vector< std::string > sim_files = { auau_sim, oo_sim };
    auto panels = PaperPlot::MakePanels( "c_window_k_pred" );
    for ( unsigned int s = 0; s < 2; ++s )
    {
        auto * f_data = TFile::Open( data_files[ s ].c_str() );
        auto * f_sim = TFile::Open( sim_files[ s ].c_str() );
        if ( !f_data || f_data -> IsZombie() || !f_sim || f_sim -> IsZombie() )
        {
            std::cout << "plot_paper_window_k_pred - cannot open " << data_files[ s ] << " or " << sim_files[ s ] << std::endl;
            return 1;
        }
        auto * d_data = f_data -> GetDirectory( zclass.c_str() );
        auto * d_sim = f_sim -> GetDirectory( zclass.c_str() );
        if ( !d_data || !d_sim )
        {
            std::cout << "plot_paper_window_k_pred - no directory " << zclass << std::endl;
            return 1;
        }
        auto * g_data = new TGraphErrors();
        auto * g_box = new TGraphAsymmErrors();
        auto * g_sim = new TGraphErrors();
        auto * g_ind = new TGraph();
        for ( int clo = 0; clo < 80; clo += 10 )
        {
            const double x = clo + 5.;
            double k = 0;
            double err = 0;
            if ( PaperWindowKPred::KWithError( d_data, set, clo, clo + 10, k, err ) )
            {
                const int n = g_data -> GetN();
                g_data -> SetPoint( n, x, k );
                g_box -> SetPoint( n, x, k );
                g_box -> SetPointError( n, 2.2, 2.2, err, err );
            }
            double k_ind = 0;
            double s_ind = 0;
            if ( PlotWindowKv4::PredictK( d_data, set, clo, clo + 10, false, k_ind, s_ind ) ) { g_ind -> SetPoint( g_ind -> GetN(), x, k_ind ); }
            double k_sim = 0;
            double err_sim = 0;
            if ( PaperWindowKPred::KWithError( d_sim, set, clo, clo + 10, k_sim, err_sim ) )
            {
                const int n = g_sim -> GetN();
                g_sim -> SetPoint( n, x, k_sim );
                g_sim -> SetPointError( n, 0, err_sim );
            }
            std::cout << Form( "PKPRED %s %d-%d k %.4f +- %.4f independent %.4f hijing %.4f +- %.4f", s == 0 ? "auau" : "oo", clo, clo + 10,
                               k, err, k_ind, k_sim, err_sim ) << std::endl;
        }
        auto * pad = panels.main[ s ];
        PaperPlot::Frame( pad, 0, 0.455, 80, 0.645, ";Centrality [%];Scaling exponent k" );
        auto * half = new TLine( 0, 0.5, 80, 0.5 );
        half -> SetLineColor( kGray + 1 );
        half -> SetLineWidth( 1 );
        half -> Draw();
        PaperPlot::Band( g_sim, kAzure + 2 );
        PaperPlot::Line( g_ind, kRed + 1, 2 );
        g_box -> SetFillStyle( 0 );
        g_box -> SetLineColor( kBlack );
        g_box -> Draw( "5 SAME" );
        PaperPlot::StyleData( g_data, 0 );
        g_data -> Draw( "P SAME" );
        const double y_leg = PaperPlot::Label( pad, { systems[ s ], "Calorimeter windows" } ) + 0.035;
        // one legend for both panels: data and HIJING in the left panel, the calculation in the right one
        auto * leg = PaperPlot::Legend( pad, 0.20, y_leg, s == 0 ? 0.90 : 0.75, 1, s == 0 ? 2 : 1 );
        if ( s == 0 )
        {
            leg -> AddEntry( g_data, "Data", "p" );
            leg -> AddEntry( g_sim, "HIJING", "lf" );
        }
        else
        {
            leg -> AddEntry( g_ind, "Independent towers", "l" );
        }
        leg -> Draw();
        pad -> RedrawAxis();
    }
    gSystem -> Exec( "mkdir -p plots/paper" );
    PaperPlot::Save( panels, Form( "plots/paper/paper_window_k_pred_%s.pdf", tag.c_str() ) );
    return 0;
}

#endif  // _PLOT_PAPER_WINDOW_K_PRED_C_
