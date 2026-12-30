// plot_window_k_v4.C
// Window exponent k against centrality with the definition adopted on 2026-12-29:
//   width of a window size = quadratic mean of the per-event window sigma, sqrt( < sigma_evt^2 > ) ( the mean of the
//   per-event sigma is biased low for the largest windows, see plot_window_k_v3.C );
//   k = slope of an unweighted straight line in ( ln n m, ln sigma ) ( the statistical weights fix the fit at the
//   smallest windows; the difference to them is the fit-weight uncertainty ).
// Boxes: largest change of k among the fit-range variations ( n m >= 9, n m <= 64, square windows only ) added in
// quadrature to the fit-weight term | k( log ) - k( statistical weights ) |.
// Lines: independent towers ( plus the v2 term when event-plane profiles exist ) as plot_window_k_v2.C, with the
// class average taken in the variance and the same log fit.
// Input: output of PPG04Hists ( p_winsig_<set>_<n>x<m>, p_tow_<set>_sum, h_cent, p_etcos_*, p_epres_n2 ).
// Output: plots/window/window_k_pred_<tag>_<zclass>.pdf and "ROW4" lines.
#ifndef _PLOT_WINDOW_K_V4_C_
#define _PLOT_WINDOW_K_V4_C_

#include "plot_window_k_v2.C"
#include "plot_window_k_v3.C"

namespace PlotWindowKv4
{
    // unweighted straight line in log-log: sigma = sigma_1 area^k
    bool LogFit( const std::vector< double > & area, const std::vector< double > & sigma, double & k, double & sigma1 )
    {
        const int n = area.size();
        if ( n < 4 ) { return false; }
        double sx = 0;
        double sy = 0;
        double sxx = 0;
        double sxy = 0;
        for ( int i = 0; i < n; ++i )
        {
            const double x = std::log( area[ i ] );
            const double y = std::log( sigma[ i ] );
            sx += x;
            sy += y;
            sxx += x * x;
            sxy += x * y;
        }
        k = ( n * sxy - sx * sy ) / ( n * sxx - sx * sx );
        sigma1 = std::exp( ( sy - k * sx ) / n );
        return true;
    }

    bool Used( const std::pair< int, int > & w, const int variant )
    {
        const int area = w.first * w.second;
        if ( variant == 1 && area < 9 ) { return false; }
        if ( variant == 2 && area > 64 ) { return false; }
        if ( variant == 3 && w.first != w.second ) { return false; }
        return true;
    }

    // data: variant 0 all windows, 1 n m >= 9, 2 n m <= 64, 3 square; weight 3 log, 0 statistical
    bool DataK( TDirectory * dir, const std::string & set, const int clo, const int chi, const int variant, const int weight,
                double & k, double & sigma1 )
    {
        std::vector< double > area;
        std::vector< double > quad;
        std::vector< double > err;
        for ( const auto & w : PlotWindowKv3::k_windows )
        {
            if ( !Used( w, variant ) ) { continue; }
            double m = 0;
            double q = 0;
            double e = 0;
            if ( !PlotWindowKv3::Point( dir, set, w, clo, chi, m, q, e ) ) { continue; }
            area.push_back( w.first * w.second );
            quad.push_back( q );
            err.push_back( e );
        }
        if ( area.size() < 4 ) { return false; }
        if ( weight == 3 ) { return LogFit( area, quad, k, sigma1 ); }
        k = PlotWindowKv3::Fit( area, quad, err, weight );
        sigma1 = 0;
        return true;
    }

    // analytic exponent: class average in the variance, log fit
    bool PredictK( TDirectory * dir, const std::string & set, const int clo, const int chi, const bool with_flow, double & k, double & sigma1 )
    {
        auto * h_cent = dynamic_cast< TH1 * >( dir -> Get( "h_cent" ) );
        auto * p_tow = dynamic_cast< TProfile * >( dir -> Get( ( "p_tow_" + set + "_sum" ).c_str() ) );
        if ( !h_cent || !p_tow ) { return false; }
        const bool strips = ( set == "sub1" || set == "sub1fl" );
        double res = 0;
        auto * p_epres = dynamic_cast< TProfile * >( dir -> Get( "p_epres_n2" ) );
        TProfile * p_cos[ 3 ] = { nullptr, nullptr, nullptr };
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
            const std::string layers[ 3 ] = { "em", "ih", "oh" };
            for ( int l = 0; l < 3; ++l )
            {
                p_cos[ l ] = dynamic_cast< TProfile * >( dir -> Get( ( "p_etcos_" + set + "_" + layers[ l ] + "_n2" ).c_str() ) );
                if ( !p_cos[ l ] ) { return false; }
            }
        }
        const double d = 2. * TMath::Pi() / PlotWindowKv2::k_nphi;
        std::vector< double > area;
        std::vector< double > sigma;
        for ( const auto & w : PlotWindowKv3::k_windows )
        {
            double m = 0;
            double q = 0;
            double e = 0;
            if ( !PlotWindowKv3::Point( dir, set, w, clo, chi, m, q, e ) ) { continue; }
            double sum_w = 0;
            double sum_var = 0;
            for ( int bin = clo + 1; bin <= chi; ++bin )
            {
                const double weight = h_cent -> GetBinContent( bin );
                if ( weight <= 0 ) { continue; }
                double a = 0;
                if ( with_flow ) { for ( int l = 0; l < 3; ++l ) { a += p_cos[ l ] -> GetBinContent( bin ) / res; } }
                const double var_t = std::max( 0., std::pow( p_tow -> GetBinError( bin ), 2 ) - 2. * a * a );
                double var = 0;
                const int orientations = ( w.first == w.second ) ? 1 : 2;
                for ( int o = 0; o < orientations; ++o )
                {
                    const int n = ( o == 0 ) ? w.first : w.second;
                    const int mm = ( o == 0 ) ? w.second : w.first;
                    var += ( var_t * PlotWindowKv2::IndependentVariance( n, mm, strips ) + 2. * std::pow( n * a * std::sin( mm * d ) / std::sin( d ), 2 ) ) / orientations;
                }
                sum_w += weight;
                sum_var += weight * var;
            }
            if ( sum_w <= 0 ) { continue; }
            area.push_back( w.first * w.second );
            sigma.push_back( std::sqrt( sum_var / sum_w ) );
        }
        return LogFit( area, sigma, k, sigma1 );
    }
}  // namespace PlotWindowKv4

int plot_window_k_v4( const std::string & infile = "ppg04hists.root",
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
        std::cout << "plot_window_k_v4 - cannot open " << infile << std::endl;
        return 1;
    }
    auto * dir = f -> GetDirectory( zclass.c_str() );
    if ( !dir )
    {
        std::cout << "plot_window_k_v4 - no directory " << zclass << std::endl;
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
        auto * g = new TGraph();
        auto * g_pred = new TGraph();
        const double shift = ( is - 0.5 * ( set_list.size() - 1. ) ) * shift_step;
        for ( int clo = 0; clo < cent_max; clo += class_width )
        {
            const int chi = clo + class_width;
            double k = 0;
            double sigma1 = 0;
            if ( !PlotWindowKv4::DataK( dir, set_list[ is ], clo, chi, 0, 3, k, sigma1 ) ) { continue; }
            double range = 0;
            for ( int v = 1; v <= 3; ++v )
            {
                double kv = 0;
                double s = 0;
                if ( PlotWindowKv4::DataK( dir, set_list[ is ], clo, chi, v, 3, kv, s ) ) { range = std::max( range, std::abs( kv - k ) ); }
            }
            double k_stat = k;
            double s_stat = 0;
            PlotWindowKv4::DataK( dir, set_list[ is ], clo, chi, 0, 0, k_stat, s_stat );
            const double weights = std::abs( k_stat - k );
            const double syst = std::hypot( range, weights );
            const double x = clo + 0.5 * class_width + shift;
            g -> SetPoint( g -> GetN(), x, k );
            auto * box = new TBox( x - 0.3 * shift_step, k - syst, x + 0.3 * shift_step, k + syst );
            box -> SetFillStyle( 0 );
            box -> SetLineColor( PlotUtils::Color( is ) );
            box -> Draw();
            double k_ind = 0;
            double k_full = 0;
            double s_ind = 0;
            double s_full = 0;
            const bool ok_ind = PlotWindowKv4::PredictK( dir, set_list[ is ], clo, chi, false, k_ind, s_ind );
            const bool ok_full = has_planes && PlotWindowKv4::PredictK( dir, set_list[ is ], clo, chi, true, k_full, s_full );
            if ( ok_full || ok_ind ) { g_pred -> SetPoint( g_pred -> GetN(), clo + 0.5 * class_width, ok_full ? k_full : k_ind ); }
            std::cout << Form( "ROW4 %s %s %d-%d k %.4f sigma_1 %.4f range %.4f weights %.4f total %.4f k_independent %.4f ( sigma_1 %.4f ) k_with_v2 %.4f ( sigma_1 %.4f )",
                               tag.c_str(), set_list[ is ].c_str(), clo, chi, k, sigma1, range, weights, syst,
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
    leg -> AddEntry( dummy, "Fit range #oplus weights", "f" );
    leg -> AddEntry( dummy_line, has_planes ? "Independent towers + v_{2}" : "Independent towers", "l" );
    leg -> AddEntry( unity, "k = 0.5", "l" );
    leg -> Draw();
    PlotUtils::DrawLabel( PlotUtils::kInternal,
                          { system, Form( "Calorimeter windows, |z_{vtx}| < %s cm", zclass.substr( 1 ).c_str() ),
                            "#sqrt{#LT#sigma^{2}_{n#timesm}#GT} = #sigma_{1} (n m)^{k}" } );
    gPad -> RedrawAxis();
    PlotUtils::Save( c_k, Form( "plots/window/window_k_pred_%s_%s.pdf", tag.c_str(), zclass.c_str() ) );
    return 0;
}

#endif  // _PLOT_WINDOW_K_V4_C_
