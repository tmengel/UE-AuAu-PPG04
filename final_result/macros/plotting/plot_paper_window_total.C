// plot_paper_window_total.C
// Paper figures of the calorimeter windows with the window width defined by the total variance ( decision of
// 2027-01-01 ): for a window size and a percentile,
//   sigma_w^2 = < var_evt > + var( mean_evt ),
// the mean over events of the variance over the window positions of one event plus the variance over events of
// the event mean. The first term alone ( the definition used before ) depends on the tower mask of the run; the
// sum does not, and for independent towers it is n m times the tower variance, so that k = 1/2 exactly.
// Variances are averaged over the percentiles of a class with the number of events as weight.
// k = slope of an equal-weight straight line in ( ln n m, ln sigma_w ) over the 17 window sizes.
// Uncertainty of k: fit range ( largest change among n m >= 9, n m <= 64, square windows only ), fit weights
// ( equal weights against statistical weights ), class edges ( class moved by one percentile, half the sum of the
// two changes ), vertex range ( |z| < 10 cm against |z| < 60 cm ), energy scale ( difference of the EMCal share of
// the R = 0.2 and R = 0.6 cones over ln 9, times the layer-scale uncertainties; ROW lines of PPG04Syst_v3.C ).
// The band of the k figure holds the fit-range and fit-weight terms, the two that matter.
// Line "all tower pairs": sum of the measured tower-pair covariances over the pairs of the window
// ( PlotCorr::WindowVariance ), same fit.
// Inputs: directory with hists_<system>_data.root, hists_<sim>.root ( PPG04Hists: p_winsig_*, p_winmean_* ) and
// corr_<system>_data.root ( PPG04Corr ); ROW files of the two systems.
// Outputs: plots/paper/paper_window_{k_pred,scaling,k_syst}_<tag>.pdf and lines starting with WTOT.
#ifndef _PLOT_PAPER_WINDOW_TOTAL_C_
#define _PLOT_PAPER_WINDOW_TOTAL_C_

#include "paper_plot.h"
#include "plot_corr.C"
#include "corr_range.h"

#include <cmath>
#include <fstream>
#include <iostream>
#include <sstream>

namespace PaperWindowTotal
{
    const std::vector< std::pair< int, int > > k_windows = {
        { 1, 1 }, { 2, 2 }, { 3, 3 }, { 3, 4 }, { 4, 4 }, { 5, 5 }, { 5, 6 }, { 6, 6 }, { 7, 7 }, { 7, 8 },
        { 8, 8 }, { 9, 9 }, { 9, 10 }, { 10, 10 }, { 11, 11 }, { 11, 12 }, { 12, 12 } };
    const std::vector< std::string > k_keys = { "auau", "oo" };
    const std::vector< std::string > k_sims = { "auau_hijing", "oo_nopileup" };
    const std::vector< std::string > k_systems = { "Au+Au #sqrt{s_{NN}} = 200 GeV", "O+O #sqrt{s_{NN}} = 200 GeV" };
    constexpr int k_max { 80 };

    // total width of one window size in the percentiles clo .. chi - 1 and its statistical uncertainty
    inline bool Point( TDirectory * dir, const std::string & set, const std::pair< int, int > & w, const int clo, const int chi,
                       double & sigma, double & err )
    {
        auto * p = dynamic_cast< TProfile * >( dir -> Get( Form( "p_winsig_%s_%dx%d", set.c_str(), w.first, w.second ) ) );
        auto * m = dynamic_cast< TProfile * >( dir -> Get( Form( "p_winmean_%s_%dx%d", set.c_str(), w.first, w.second ) ) );
        if ( !p || !m ) { return false; }
        double n = 0;
        double sum = 0;
        for ( int bin = std::max( 1, clo + 1 ); bin <= std::min( 100, chi ); ++bin )
        {
            const double entries = p -> GetBinEntries( bin );
            if ( entries <= 0 ) { continue; }
            // option "S": the bin error is the spread over events
            n += entries;
            sum += entries * ( std::pow( p -> GetBinContent( bin ), 2 ) + std::pow( p -> GetBinError( bin ), 2 ) + std::pow( m -> GetBinError( bin ), 2 ) );
        }
        if ( n < 20 ) { return false; }
        sigma = std::sqrt( sum / n );
        // Gaussian estimate: the event mean carries most of the statistical uncertainty of the largest windows
        err = sigma / std::sqrt( 2. * n );
        return true;
    }

    inline bool Used( const std::pair< int, int > & w, const int variant )
    {
        const int area = w.first * w.second;
        if ( variant == 1 && area < 9 ) { return false; }
        if ( variant == 2 && area > 64 ) { return false; }
        if ( variant == 3 && w.first != w.second ) { return false; }
        return true;
    }

    // straight line in ( ln area, ln sigma ); weights empty = equal weights
    inline bool LogFit( const std::vector< double > & area, const std::vector< double > & sigma, const std::vector< double > & rel_err,
                        double & k, double & sigma1 )
    {
        const int n = area.size();
        if ( n < 4 ) { return false; }
        double s = 0;
        double sx = 0;
        double sy = 0;
        double sxx = 0;
        double sxy = 0;
        for ( int i = 0; i < n; ++i )
        {
            const double wgt = rel_err.empty() ? 1. : 1. / ( rel_err[ i ] * rel_err[ i ] );
            const double x = std::log( area[ i ] );
            const double y = std::log( sigma[ i ] );
            s += wgt;
            sx += wgt * x;
            sy += wgt * y;
            sxx += wgt * x * x;
            sxy += wgt * x * y;
        }
        k = ( s * sxy - sx * sy ) / ( s * sxx - sx * sx );
        sigma1 = std::exp( ( sy - k * sx ) / s );
        return true;
    }

    // variant: 0 all windows, 1 n m >= 9, 2 n m <= 64, 3 square; stat_weights: statistical instead of equal weights
    inline bool DataK( TDirectory * dir, const std::string & set, const int clo, const int chi, const int variant, const bool stat_weights,
                       double & k, double & sigma1 )
    {
        std::vector< double > area;
        std::vector< double > sigma;
        std::vector< double > rel;
        for ( const auto & w : k_windows )
        {
            if ( !Used( w, variant ) ) { continue; }
            double q = 0;
            double e = 0;
            if ( !Point( dir, set, w, clo, chi, q, e ) ) { continue; }
            area.push_back( w.first * w.second );
            sigma.push_back( q );
            // the number of window positions in an event falls with the window size: relative error of the within-event
            // part from the spread of the per-event sigma
            auto * p = dynamic_cast< TProfile * >( dir -> Get( Form( "p_winsig_%s_%dx%d", set.c_str(), w.first, w.second ) ) );
            double n = 0;
            double s1 = 0;
            double s2 = 0;
            for ( int bin = clo + 1; bin <= chi; ++bin )
            {
                const double entries = p -> GetBinEntries( bin );
                n += entries;
                s1 += entries * p -> GetBinContent( bin );
                s2 += entries * ( std::pow( p -> GetBinContent( bin ), 2 ) + std::pow( p -> GetBinError( bin ), 2 ) );
            }
            const double mean = s1 / n;
            const double rel_within = std::sqrt( std::max( 0., s2 / n - mean * mean ) / n ) / mean;
            rel.push_back( std::hypot( rel_within, e / q ) );
        }
        if ( !stat_weights ) { rel.clear(); }
        return LogFit( area, sigma, rel, k, sigma1 );
    }

    struct Terms
    {
        bool ok { false };
        double k { 0 };
        double sigma1 { 0 };
        double range { 0 };
        double weights { 0 };
        double edges { 0 };
        double vertex { 0 };
    };

    inline Terms Evaluate( TDirectory * dir, TDirectory * dir_z10, const std::string & set, const int clo, const int chi )
    {
        Terms t;
        if ( !DataK( dir, set, clo, chi, 0, false, t.k, t.sigma1 ) ) { return t; }
        t.ok = true;
        double k = 0;
        double s1 = 0;
        for ( int v = 1; v <= 3; ++v )
        {
            if ( DataK( dir, set, clo, chi, v, false, k, s1 ) ) { t.range = std::max( t.range, std::fabs( k - t.k ) ); }
        }
        if ( DataK( dir, set, clo, chi, 0, true, k, s1 ) ) { t.weights = std::fabs( k - t.k ); }
        double up = 0;
        double down = 0;
        if ( DataK( dir, set, clo + 1, chi + 1, 0, false, k, s1 ) ) { up = std::fabs( k - t.k ); }
        if ( clo > 0 && DataK( dir, set, clo - 1, chi - 1, 0, false, k, s1 ) ) { down = std::fabs( k - t.k ); }
        t.edges = ( clo > 0 ) ? 0.5 * ( up + down ) : up;
        if ( dir_z10 && DataK( dir_z10, set, clo, chi, 0, false, k, s1 ) ) { t.vertex = std::fabs( k - t.k ); }
        return t;
    }

    // all tower pairs of the window, total variance
    inline bool PairK( TFile * fc, const std::string & set, const int clo, const int chi, double & k, double & sigma1 )
    {
        const auto r = PlotCorr::LoadRange( fc, set, "tot", clo, chi );
        if ( !r.ok ) { return false; }
        std::vector< double > area;
        std::vector< double > sigma;
        for ( const auto & w : k_windows )
        {
            const double v = 0.5 * ( PlotCorr::WindowVariance( r, w.first, w.second ) + PlotCorr::WindowVariance( r, w.second, w.first ) );
            if ( v <= 0 ) { return false; }
            area.push_back( w.first * w.second );
            sigma.push_back( std::sqrt( v ) );
        }
        return LogFit( area, sigma, {}, k, sigma1 );
    }

    // energy-scale term of k per 10 % class from the ROW lines ( EMCal share of the R = 0.2 and R = 0.6 cones )
    inline std::map< int, double > ScaleTerm( const std::string & rows, const double eps_em, const double eps_had )
    {
        std::map< int, double > small;
        std::map< int, double > large;
        std::ifstream in( rows );
        for ( std::string line; std::getline( in, line ); )
        {
            std::istringstream ss( line );
            std::string first;
            ss >> first;
            if ( first != "ROW" ) { continue; }
            double r = 0;
            std::string cent;
            ss >> r >> cent;
            std::vector< double > words;
            for ( std::string w; ss >> w; )
            {
                if ( w != "|" ) { words.push_back( std::atof( w.c_str() ) ); }
            }
            if ( words.size() < 21 ) { continue; }
            if ( std::fabs( r - 0.2 ) < 0.01 ) { small[ std::atoi( cent.c_str() ) ] = words[ 18 ]; }
            if ( std::fabs( r - 0.6 ) < 0.01 ) { large[ std::atoi( cent.c_str() ) ] = words[ 18 ]; }
        }
        std::map< int, double > out;
        for ( const auto & s : small )
        {
            if ( large.count( s.first ) ) { out[ s.first ] = std::fabs( large[ s.first ] - s.second ) / std::log( 9. ) * std::hypot( eps_em, eps_had ) / 100.; }
        }
        return out;
    }

    inline void Small( TGraph * g, const unsigned int i, const double size = 0.55 )
    {
        PaperPlot::StyleData( g, i, size );
        g -> SetMarkerStyle( 20 );
        g -> SetMarkerSize( size );
    }
}  // namespace PaperWindowTotal

int plot_paper_window_total( const std::string & in = "in",
                             const std::string & auau_rows = "calib/paper/syst_v003/rows_auau_rho.txt",
                             const std::string & oo_rows = "calib/paper/syst_v003/rows_oo_rho.txt",
                             const std::string & tag = "p6",
                             const int step = 1,
                             const std::string & set = "rho",
                             const double eps_em_auau = 1.6,
                             const double eps_em_oo = 1.7,
                             const double eps_had = 3.2 )
{
    using namespace PaperWindowTotal;
    PlotUtils::SetStyle();
    gSystem -> Exec( "mkdir -p plots/paper" );
    TFile * f_data[ 2 ] = { nullptr, nullptr };
    TFile * f_sim[ 2 ] = { nullptr, nullptr };
    TFile * f_corr[ 2 ] = { nullptr, nullptr };
    for ( int s = 0; s < 2; ++s )
    {
        f_data[ s ] = TFile::Open( ( in + "/hists_" + k_keys[ s ] + "_data.root" ).c_str() );
        f_sim[ s ] = TFile::Open( ( in + "/hists_" + k_sims[ s ] + ".root" ).c_str() );
        f_corr[ s ] = TFile::Open( ( in + "/corr_" + k_keys[ s ] + "_data.root" ).c_str() );
        if ( !f_data[ s ] || f_data[ s ] -> IsZombie() || !f_sim[ s ] || f_sim[ s ] -> IsZombie() || !f_corr[ s ] || f_corr[ s ] -> IsZombie() )
        {
            std::cout << "plot_paper_window_total - cannot open the inputs of " << k_keys[ s ] << " in " << in << std::endl;
            return 1;
        }
    }

    // ---- k against centrality
    {
        auto panels = PaperPlot::MakePanels( "c_paper_window_k_total" );
        for ( int s = 0; s < 2; ++s )
        {
            auto * d = f_data[ s ] -> GetDirectory( "z60" );
            auto * d_sim = f_sim[ s ] -> GetDirectory( "z60" );
            auto * g = new TGraphErrors();
            auto * g_sim = new TGraphErrors();
            auto * g_pair = new TGraph();
            for ( int c = 0; c < k_max; c += step )
            {
                const auto t = Evaluate( d, nullptr, set, c, c + step );
                if ( t.ok )
                {
                    g -> AddPoint( c + 0.5 * step, t.k );
                    g -> SetPointError( g -> GetN() - 1, 0, std::hypot( t.range, t.weights ) );
                }
                const auto t_sim = Evaluate( d_sim, nullptr, set, c, c + step );
                if ( t_sim.ok )
                {
                    g_sim -> AddPoint( c + 0.5 * step, t_sim.k );
                    g_sim -> SetPointError( g_sim -> GetN() - 1, 0, std::hypot( t_sim.range, t_sim.weights ) );
                }
                double k = 0;
                double s1 = 0;
                if ( PairK( f_corr[ s ], set, c, c + step, k, s1 ) ) { g_pair -> AddPoint( c + 0.5 * step, k ); }
            }
            auto * pad = panels.main[ s ];
            PaperPlot::Frame( pad, 0, 0.485, k_max, 0.635, ";Centrality [%];Scaling exponent k" );
            auto * level = new TLine( 0, 0.5, k_max, 0.5 );
            level -> SetLineStyle( 2 );
            level -> SetLineColor( kGray + 2 );
            level -> SetLineWidth( 2 );
            level -> Draw();
            PaperPlot::Band( g_sim, kAzure + 2, 1, 0.25 );
            auto * g_band = dynamic_cast< TGraphErrors * >( g -> Clone() );
            g_band -> SetFillColorAlpha( kGray + 1, 0.45 );
            g_band -> Draw( "E3 SAME" );
            PaperPlot::Line( g_pair, kRed + 1, 9 );
            Small( g, 0 );
            g -> Draw( "PX SAME" );
            const double y = PaperPlot::Label( pad, { k_systems[ s ], "Calorimeter windows" } ) + 0.035;
            auto * leg = PaperPlot::Legend( pad, 0.20, y, s == 0 ? 0.90 : 0.95, 1, 2 );
            if ( s == 0 )
            {
                leg -> AddEntry( g, "Data", "p" );
                leg -> AddEntry( g_sim, "HIJING", "lf" );
            }
            else
            {
                leg -> AddEntry( g_pair, "All tower pairs", "l" );
                leg -> AddEntry( level, "Independent", "l" );
            }
            leg -> Draw();
        }
        PaperPlot::Save( panels, "plots/paper/paper_window_k_pred_" + tag + ".pdf" );
    }

    // ---- width against window area
    {
        const std::vector< std::pair< int, int > > classes = { { 0, 10 }, { 20, 30 }, { 40, 50 }, { 60, 70 } };
        const std::vector< Color_t > colors = { kBlack, kAzure + 2, kRed + 1, kGreen + 3 };
        const std::vector< double > ymin = { 0.01, 0.012 };
        const std::vector< double > ymax = { 30., 8. };
        auto panels = PaperPlot::MakePanels( "c_paper_window_scaling_total" );
        for ( int s = 0; s < 2; ++s )
        {
            auto * d = f_data[ s ] -> GetDirectory( "z60" );
            auto * pad = panels.main[ s ];
            pad -> SetLogx();
            pad -> SetLogy();
            PaperPlot::Frame( pad, 0.7, ymin[ s ], 200., ymax[ s ], ";Window area n#timesm [towers];Window width #sigma_{w} [GeV]" );
            PaperPlot::Label( pad, { k_systems[ s ] } );
            auto * leg = PaperPlot::Legend( pad, 0.50, 0.47, 0.95, static_cast< int >( classes.size() ) );
            for ( unsigned int ic = 0; ic < classes.size(); ++ic )
            {
                auto * g = new TGraph();
                for ( const auto & w : k_windows )
                {
                    double q = 0;
                    double e = 0;
                    if ( Point( d, set, w, classes[ ic ].first, classes[ ic ].second, q, e ) ) { g -> SetPoint( g -> GetN(), w.first * w.second, q ); }
                }
                double k = 0;
                double sigma1 = 0;
                if ( !DataK( d, set, classes[ ic ].first, classes[ ic ].second, 0, false, k, sigma1 ) ) { continue; }
                auto * fit = new TF1( Form( "f_scaling_total_%d_%u", s, ic ), "[0]*pow(x,[1])", 0.8, 170. );
                fit -> SetParameters( sigma1, k );
                fit -> SetLineColor( colors[ ic ] );
                fit -> SetLineWidth( 2 );
                fit -> Draw( "SAME" );
                PaperPlot::StyleData( g, ic, 1.1 );
                g -> SetLineColor( colors[ ic ] );
                g -> SetLineWidth( 2 );
                g -> Draw( "P SAME" );
                leg -> AddEntry( g, Form( "%d#minus%d %%, k = %.3f", classes[ ic ].first, classes[ ic ].second, k ), "lp" );
            }
            leg -> Draw();
            pad -> RedrawAxis();
        }
        PaperPlot::Save( panels, "plots/paper/paper_window_scaling_" + tag + ".pdf" );
    }

    // ---- uncertainty of k by source, 10 % classes
    {
        const std::vector< std::string > rows = { auau_rows, oo_rows };
        const std::vector< double > eps_em = { eps_em_auau, eps_em_oo };
        const std::vector< std::string > names = { "Total", "Fit range", "Fit weights", "Centrality", "Vertex range", "Energy scale" };
        const std::vector< int > styles = { 1, 2, 7, 9, 3, 5 };
        const std::vector< int > colors = { kBlack, kAzure + 6, kOrange + 7, kRed + 1, kGreen + 3, kViolet - 1 };
        const double ymin = 3e-5;
        const double ymax = 0.3;
        auto panels = PaperPlot::MakePanels( "c_paper_window_k_syst_total" );
        for ( int s = 0; s < 2; ++s )
        {
            auto * d = f_data[ s ] -> GetDirectory( "z60" );
            auto * d_sim = f_sim[ s ] -> GetDirectory( "z60" );
            const auto scale = ScaleTerm( rows[ s ], eps_em[ s ], eps_had );
            if ( scale.empty() ) { std::cout << "plot_paper_window_total - no ROW lines in " << rows[ s ] << ": energy-scale term set to zero" << std::endl; }
            std::vector< TGraph * > graphs;
            for ( int i = 0; i < 6; ++i ) { graphs.push_back( new TGraph() ); }
            for ( int c = 0; c < k_max; c += 10 )
            {
                const auto t = Evaluate( d, f_data[ s ] -> GetDirectory( "z10" ), set, c, c + 10 );
                const auto t_sim = Evaluate( d_sim, nullptr, set, c, c + 10 );
                if ( !t.ok ) { continue; }
                const double sc = scale.count( c ) ? scale.at( c ) : 0.;
                const double total = std::sqrt( t.range * t.range + t.weights * t.weights + t.edges * t.edges + t.vertex * t.vertex + sc * sc );
                const std::vector< double > values = { total, t.range, t.weights, t.edges, t.vertex, sc };
                for ( int i = 0; i < 6; ++i ) { graphs[ i ] -> SetPoint( graphs[ i ] -> GetN(), c + 5., std::max( values[ i ], ymin ) ); }
                double k_pair = 0;
                double s1_pair = 0;
                PairK( f_corr[ s ], set, c, c + 10, k_pair, s1_pair );
                std::cout << Form( "WTOT %s %d-%d k %.4f sigma1 %.4f | total %.4f range %.4f weights %.4f edges %.4f vertex %.4f scale %.4f | pairs k %.4f | sim k %.4f sigma1 %.4f unc %.4f",
                                   k_keys[ s ].c_str(), c, c + 10, t.k, t.sigma1, total, t.range, t.weights, t.edges, t.vertex, sc, k_pair,
                                   t_sim.k, t_sim.sigma1, std::hypot( t_sim.range, t_sim.weights ) )
                          << std::endl;
            }
            auto * pad = panels.main[ s ];
            pad -> SetLogy();
            PaperPlot::Frame( pad, 0, ymin, 80, ymax, ";Centrality [%];Uncertainty of k" );
            for ( int i = 5; i >= 0; --i )
            {
                PaperPlot::Line( graphs[ i ], colors[ i ], styles[ i ] );
                if ( i == 0 ) { graphs[ i ] -> SetLineWidth( 6 ); }
            }
            graphs[ 1 ] -> Draw( "L SAME" );
            const double y_leg = PaperPlot::Label( pad, { k_systems[ s ] } ) - 0.01;
            auto * leg = PaperPlot::Legend( pad, 0.20, y_leg, 0.96, s == 0 ? 2 : 1, 2 );
            for ( unsigned int i = ( s == 0 ? 0 : 4 ); i < ( s == 0 ? 4u : 6u ); ++i ) { leg -> AddEntry( graphs[ i ], names[ i ].c_str(), "l" ); }
            leg -> Draw();
        }
        PaperPlot::Save( panels, "plots/paper/paper_window_k_syst_" + tag + ".pdf" );
    }
    return 0;
}

#endif  // _PLOT_PAPER_WINDOW_TOTAL_C_
