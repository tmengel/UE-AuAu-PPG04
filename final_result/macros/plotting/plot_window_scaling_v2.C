// plot_window_scaling_v2.C
// Calorimeter-window scaling as plot_window_scaling.C with the width definition adopted on 2026-12-29: quadratic
// mean of the per-event window sigma, sqrt( < sigma_evt^2 > ), against the window area n m in towers in four
// centrality intervals, with sigma = sigma_1 ( n m )^k from an unweighted straight line in log-log
// ( PlotWindowKv4::LogFit ). The points of one interval come from the same events and are correlated.
// Input: output of PPG04Hists ( p_winsig_<set>_<n>x<m> ). Output: plots/window/window_scaling_<tag>_<set>_<zclass>.pdf
#ifndef _PLOT_WINDOW_SCALING_V2_C_
#define _PLOT_WINDOW_SCALING_V2_C_

#include "plot_window_k_v4.C"

int plot_window_scaling_v2( const std::string & infile = "ppg04hists.root",
                            const std::string & tag = "auau_data",
                            const std::string & system = "Au+Au #sqrt{s_{NN}} = 200 GeV",
                            const std::string & set = "rho",
                            const bool simulation = false,
                            const std::string & zclass = "z60" )
{
    PlotUtils::SetStyle();
    auto * f = TFile::Open( infile.c_str() );
    if ( !f || f -> IsZombie() )
    {
        std::cout << "plot_window_scaling_v2 - cannot open " << infile << std::endl;
        return 1;
    }
    auto * dir = f -> GetDirectory( zclass.c_str() );
    if ( !dir )
    {
        std::cout << "plot_window_scaling_v2 - no directory " << zclass << std::endl;
        return 1;
    }
    const std::vector< std::pair< int, int > > classes = { { 0, 10 }, { 20, 30 }, { 40, 50 }, { 60, 70 } };
    auto * c_scaling = new TCanvas( "c_window_scaling", "", 500, 500 );
    c_scaling -> SetLogx();
    c_scaling -> SetLogy();
    std::vector< TGraph * > graphs;
    std::vector< TF1 * > fits;
    double ymin = 1e9;
    double ymax = 0;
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
            ymin = std::min( ymin, q );
            ymax = std::max( ymax, q );
        }
        g -> SetMarkerStyle( PlotUtils::Marker( ic ) );
        g -> SetMarkerColor( PlotUtils::Color( ic ) );
        g -> SetLineColor( PlotUtils::Color( ic ) );
        if ( PlotUtils::Marker( ic ) == 33 ) { g -> SetMarkerSize( 1.7 ); }
        auto * fit = new TF1( Form( "f_power_%u", ic ), "[0] * pow( x, [1] )", 0.8, 200 );
        double k = 0.5;
        double sigma1 = 1;
        PlotWindowKv4::LogFit( area, quad, k, sigma1 );
        fit -> SetParameters( sigma1, k );
        fit -> SetLineColor( PlotUtils::Color( ic ) );
        fit -> SetLineWidth( 1 );
        graphs.push_back( g );
        fits.push_back( fit );
    }
    if ( ymax <= 0 )
    {
        std::cout << "plot_window_scaling_v2 - no entries" << std::endl;
        return 1;
    }
    auto * frame = c_scaling -> DrawFrame( 0.7, 0.5 * ymin, 250, 60 * ymax );
    frame -> SetTitle( ";Window area n #times m [towers];#sqrt{#LT#sigma^{2}_{n#timesm}#GT} [GeV]" );
    auto * leg = PlotUtils::MakeLegend( 0.20, 0.52, 0.65, 0.68, 0.030 );
    for ( unsigned int ic = 0; ic < classes.size(); ++ic )
    {
        if ( graphs[ ic ] -> GetN() == 0 ) { continue; }
        fits[ ic ] -> Draw( "SAME" );
        graphs[ ic ] -> Draw( "P SAME" );
        leg -> AddEntry( graphs[ ic ], Form( "%d-%d%%: k = %.3f", classes[ ic ].first, classes[ ic ].second, fits[ ic ] -> GetParameter( 1 ) ), "p" );
        std::cout << Form( "SCAL %s %s %d-%d%%: sigma_1 = %.4f, k = %.4f, sigma( 1x1 ) = %.4f, sigma( 7x8 ) = %.4f",
                           tag.c_str(), set.c_str(), classes[ ic ].first, classes[ ic ].second,
                           fits[ ic ] -> GetParameter( 0 ), fits[ ic ] -> GetParameter( 1 ),
                           graphs[ ic ] -> Eval( 1 ), graphs[ ic ] -> Eval( 56 ) ) << std::endl;
    }
    leg -> Draw();
    std::string setlabel = set;
    if ( set == "rho" ) { setlabel = "#rho method"; }
    if ( set == "sub1" ) { setlabel = "Iterative"; }
    PlotUtils::DrawLabel( simulation ? PlotUtils::kSimulation : PlotUtils::kInternal,
                          { system, Form( "Calorimeter windows, |z_{vtx}| < %s cm", zclass.substr( 1 ).c_str() ),
                            Form( "%s, lines: #sigma_{1} (n m)^{k}", setlabel.c_str() ) } );
    gPad -> RedrawAxis();
    PlotUtils::Save( c_scaling, Form( "plots/window/window_scaling_%s_%s_%s.pdf", tag.c_str(), set.c_str(), zclass.c_str() ) );
    return 0;
}

#endif  // _PLOT_WINDOW_SCALING_V2_C_
