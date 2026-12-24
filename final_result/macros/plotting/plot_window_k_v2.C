// plot_window_k_v2.C
// Fitted window-scaling exponent k against centrality as plot_window_k.C, with the analytic exponent of the
// width decomposition overlaid ( one line per tower set, same color as the points ).
// Analytic width of an n ( eta ) x m ( phi ) window, as the within-event spread that the data histograms hold:
//   independent towers: sigma_t^2 times the number of towers, reduced by what the definition removes:
//     strip sets ( sub1, sub1fl ): every eta strip sums to zero, variance n sigma_t^2 m ( 64 - m ) / 63;
//     other sets: the event mean of the windows is removed, variance sigma_t^2 ( n m - ( m^2 / 64 ) sum_e c_e^2 ),
//     c_e = fraction of the eta positions of the window that contain strip e ( eta is not periodic );
//   v2 term: a window of m towers at phi_c carries 2 n a cos 2( phi_c - Psi ) sin( m d ) / sin( d ), d = 2 pi / 64,
//     a = sum_L < E_T cos 2( phi - Psi ) >_L / Res of the same tower set; variance 2 ( n a sin( m d ) / sin( d ) )^2.
//     The single-tower share 2 a^2 is taken out of sigma_t^2.
// sigma_t is the RMS of the three-layer tower sum ( p_tow_<set>_sum, option S ) per 1 % bin; the predicted
// widths are averaged over the class with the event counts and fitted with the same power law and the same
// relative point errors as the data. Without event-plane profiles ( O+O ) the v2 term is left out.
// Output: plots/window/window_k_pred_<tag>_<zclass>.pdf and "ROW" lines ( data and analytic k ).
#ifndef _PLOT_WINDOW_K_V2_C_
#define _PLOT_WINDOW_K_V2_C_

#include "plot_rc_width.C"
#include "plot_window_k.C"

#include <TGraph.h>
#include <TProfile.h>

namespace PlotWindowKv2
{
    constexpr int k_neta { 24 };
    constexpr int k_nphi { 64 };

    // variance of an n x m window of independent towers of unit variance, within one event
    double IndependentVariance( const int n, const int m, const bool strips )
    {
        if ( strips ) { return n * m * ( k_nphi - m ) / ( k_nphi - 1. ); }
        const int positions = k_neta - n + 1;
        double sum_c2 = 0;
        for ( int e = 0; e < k_neta; ++e )
        {
            const int covering = std::min( e, k_neta - n ) - std::max( 0, e - n + 1 ) + 1;
            sum_c2 += std::pow( covering / ( double ) positions, 2 );
        }
        return n * m - m * m / ( double ) k_nphi * sum_c2;
    }

    // analytic exponent for one set and class; with_flow adds the v2 term
    bool PredictK( TDirectory * dir, const std::string & set, const int clo, const int chi, const bool with_flow, double & k, double & sigma1 )
    {
        static const std::vector< std::pair< int, int > > windows = {
            { 1, 1 }, { 2, 2 }, { 3, 3 }, { 3, 4 }, { 4, 4 }, { 5, 5 }, { 5, 6 }, { 6, 6 }, { 7, 7 }, { 7, 8 },
            { 8, 8 }, { 9, 9 }, { 9, 10 }, { 10, 10 }, { 11, 11 }, { 11, 12 }, { 12, 12 } };
        auto * h_cent = dynamic_cast< TH1 * >( dir -> Get( "h_cent" ) );
        auto * p_tow = dynamic_cast< TProfile * >( dir -> Get( ( "p_tow_" + set + "_sum" ).c_str() ) );
        if ( !h_cent || !p_tow ) { return false; }
        const bool strips = ( set == "sub1" || set == "sub1fl" );
        // event-plane resolution of the class
        double res = 0;
        auto * p_epres = dynamic_cast< TProfile * >( dir -> Get( "p_epres_n2" ) );
        if ( with_flow )
        {
            if ( !p_epres ) { return false; }
            double sum_w = 0;
            double sum_cos = 0;
            for ( int bin = clo + 1; bin <= chi; ++bin )
            {
                sum_w += p_epres -> GetBinEntries( bin );
                sum_cos += p_epres -> GetBinEntries( bin ) * p_epres -> GetBinContent( bin );
            }
            res = ( sum_w > 0 ) ? RcWidth::FullResolution( sum_cos / sum_w ) : 0;
            if ( res < 0.15 ) { return false; }
        }
        const double d = 2. * TMath::Pi() / k_nphi;
        TGraphErrors g;
        for ( const auto & w : windows )
        {
            // relative error of the data point, so that the fit weights are those of the data fit
            auto * h2 = dynamic_cast< TH2 * >( dir -> Get( Form( "h2_winsig_%s_%dx%d", set.c_str(), w.first, w.second ) ) );
            if ( !h2 ) { return false; }
            auto * proj = h2 -> ProjectionY( "proj_kpred", clo + 1, chi );
            const double rel = ( proj -> GetMean() > 0 ) ? proj -> GetMeanError() / proj -> GetMean() : 0;
            const bool used = proj -> GetEntries() > 20;
            delete proj;
            if ( !used ) { continue; }
            double sum_w = 0;
            double sum_sigma = 0;
            for ( int bin = clo + 1; bin <= chi; ++bin )
            {
                const double weight = h_cent -> GetBinContent( bin );
                if ( weight <= 0 ) { continue; }
                double a = 0;
                if ( with_flow )
                {
                    for ( const std::string l : { "em", "ih", "oh" } )
                    {
                        auto * p_cos = dynamic_cast< TProfile * >( dir -> Get( ( "p_etcos_" + set + "_" + l + "_n2" ).c_str() ) );
                        if ( !p_cos ) { return false; }
                        a += p_cos -> GetBinContent( bin ) / res;
                    }
                }
                const double var_t = std::max( 0., std::pow( p_tow -> GetBinError( bin ), 2 ) - 2. * a * a );
                // both orientations of a non-square window enter one histogram
                double var = 0;
                const int orientations = ( w.first == w.second ) ? 1 : 2;
                for ( int o = 0; o < orientations; ++o )
                {
                    const int n = ( o == 0 ) ? w.first : w.second;
                    const int m = ( o == 0 ) ? w.second : w.first;
                    var += ( var_t * IndependentVariance( n, m, strips ) + 2. * std::pow( n * a * std::sin( m * d ) / std::sin( d ), 2 ) ) / orientations;
                }
                sum_w += weight;
                sum_sigma += weight * std::sqrt( var );
            }
            if ( sum_w <= 0 ) { continue; }
            const int i = g.GetN();
            g.SetPoint( i, w.first * w.second, sum_sigma / sum_w );
            g.SetPointError( i, 0, rel * sum_sigma / sum_w );
        }
        if ( g.GetN() < 4 ) { return false; }
        TF1 fit( "f_power_kpred", "[0] * pow( x, [1] )", 0.8, 200 );
        fit.SetParameters( g.GetPointY( 0 ), 0.5 );
        g.Fit( &fit, "QN0" );
        sigma1 = fit.GetParameter( 0 );
        k = fit.GetParameter( 1 );
        return true;
    }
}  // namespace PlotWindowKv2

int plot_window_k_v2( const std::string & infile = "ppg04hists.root",
                      const std::string & tag = "auau_data",
                      const std::string & system = "Au+Au #sqrt{s_{NN}} = 200 GeV",
                      const std::string & sets = "rho,sub1,raw",
                      const int class_width = 10,
                      const int cent_max = 80,
                      const std::string & zclass = "z60" )
{
    PlotUtils::SetStyle();
    auto * f = TFile::Open( infile.c_str() );
    if ( !f || f -> IsZombie() )
    {
        std::cout << "plot_window_k_v2 - cannot open " << infile << std::endl;
        return 1;
    }
    auto * dir = f -> GetDirectory( zclass.c_str() );
    if ( !dir )
    {
        std::cout << "plot_window_k_v2 - no directory " << zclass << std::endl;
        return 1;
    }
    std::vector< std::string > set_list;
    std::stringstream ss( sets );
    for ( std::string s; std::getline( ss, s, ',' ); ) { set_list.push_back( s ); }
    const bool has_planes = ( dir -> Get( "p_epres_n2" ) != nullptr );

    auto * c_k = new TCanvas( "c_window_k_pred", "", 500, 500 );
    auto * frame = c_k -> DrawFrame( 0, 0.36, cent_max, 0.74 );
    frame -> SetTitle( ";Centrality [%];Exponent k" );
    auto * unity = new TLine( 0, 0.5, cent_max, 0.5 );
    unity -> SetLineStyle( 2 );
    unity -> SetLineColor( kGray + 2 );
    unity -> Draw();
    auto * leg = PlotUtils::MakeLegend( 0.20, 0.19, 0.92, 0.19 + 0.042 * ( ( set_list.size() + 4 ) / 2 ), 0.031 );
    leg -> SetNColumns( 2 );
    const double shift_step = 0.12 * class_width;
    for ( unsigned int is = 0; is < set_list.size(); ++is )
    {
        auto * g = new TGraphErrors();
        auto * g_pred = new TGraph();
        const double shift = ( is - 0.5 * ( set_list.size() - 1. ) ) * shift_step;
        for ( int clo = 0; clo < cent_max; clo += class_width )
        {
            const int chi = clo + class_width;
            double k = 0;
            double kerr = 0;
            if ( !PlotWindowK::FitK( dir, set_list[ is ], clo, chi, 0, k, kerr ) ) { continue; }
            double syst = 0;
            for ( int v = 1; v <= 3; ++v )
            {
                double kv = 0;
                double e = 0;
                if ( PlotWindowK::FitK( dir, set_list[ is ], clo, chi, v, kv, e ) ) { syst = std::max( syst, std::abs( kv - k ) ); }
            }
            const double x = clo + 0.5 * class_width + shift;
            const int i = g -> GetN();
            g -> SetPoint( i, x, k );
            g -> SetPointError( i, 0, kerr );
            auto * box = new TBox( x - 0.3 * shift_step, k - syst, x + 0.3 * shift_step, k + syst );
            box -> SetFillStyle( 0 );
            box -> SetLineColor( PlotUtils::Color( is ) );
            box -> Draw();
            double k_ind = 0;
            double k_full = 0;
            double s_ind = 0;
            double s_full = 0;
            const bool ok_ind = PlotWindowKv2::PredictK( dir, set_list[ is ], clo, chi, false, k_ind, s_ind );
            const bool ok_full = has_planes && PlotWindowKv2::PredictK( dir, set_list[ is ], clo, chi, true, k_full, s_full );
            if ( ok_full || ok_ind )
            {
                g_pred -> SetPoint( g_pred -> GetN(), clo + 0.5 * class_width, ok_full ? k_full : k_ind );
            }
            std::cout << Form( "ROW %s %s %d-%d k_data %.4f stat %.4f range %.4f k_independent %.4f ( sigma_1 %.4f ) k_with_v2 %.4f ( sigma_1 %.4f )",
                               tag.c_str(), set_list[ is ].c_str(), clo, chi, k, kerr, syst,
                               ok_ind ? k_ind : -1., s_ind, ok_full ? k_full : -1., s_full ) << std::endl;
        }
        g_pred -> SetLineColor( PlotUtils::Color( is ) );
        g_pred -> SetLineWidth( 2 );
        g_pred -> Draw( "L SAME" );
        g -> SetMarkerStyle( PlotUtils::Marker( is ) );
        g -> SetMarkerColor( PlotUtils::Color( is ) );
        g -> SetLineColor( PlotUtils::Color( is ) );
        if ( PlotUtils::Marker( is ) == 33 ) { g -> SetMarkerSize( 1.7 ); }
        g -> Draw( "P SAME" );
        std::string label = set_list[ is ];
        if ( label == "rho" ) { label = "#rho method"; }
        if ( label == "rhonf" ) { label = "#rho method, no flow"; }
        if ( label == "sub1" ) { label = "Iterative"; }
        if ( label == "sub1fl" ) { label = "Iterative, flow"; }
        if ( label == "raw" ) { label = "No subtraction"; }
        leg -> AddEntry( g, label.c_str(), "p" );
    }
    auto * dummy = new TBox( 0, 0, 1, 1 );
    dummy -> SetFillStyle( 0 );
    dummy -> SetLineColor( kBlack );
    auto * dummy_line = new TLine( 0, 0, 1, 1 );
    dummy_line -> SetLineWidth( 2 );
    leg -> AddEntry( dummy, "Fit-range variation", "f" );
    leg -> AddEntry( dummy_line, has_planes ? "Independent towers + v_{2}" : "Independent towers", "l" );
    leg -> AddEntry( unity, "k = 0.5", "l" );
    leg -> Draw();
    PlotUtils::DrawLabel( PlotUtils::kInternal,
                          { system, Form( "Calorimeter windows, |z_{vtx}| < %s cm", zclass.substr( 1 ).c_str() ),
                            "#LT#sigma^{n#timesm}#GT = #sigma_{1} (n m)^{k}" } );
    gPad -> RedrawAxis();
    PlotUtils::Save( c_k, Form( "plots/window/window_k_pred_%s_%s.pdf", tag.c_str(), zclass.c_str() ) );
    return 0;
}

#endif  // _PLOT_WINDOW_K_V2_C_
