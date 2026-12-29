// PPG04Syst_v2.C
// Ingredients of the systematic uncertainties of the random-cone width sigma( delta E_T ) and of the
// window exponent k, v2: variations on the 10-cones-per-event histograms ( hists_v002, PPG04Hists_v2.C )
// plus the tree-level moments of PPG04SystTree.C ( one stored cone per event, all trees ).
// Histogram level ( 10 cones per event ), per radius and 10 % class:
//     sigma, stat ( GetStdDevError: cones of one event are treated as independent, a lower bound ),
//     z10 ( |z| < 10 cm against 60 cm ), clean ( cones without masked tower against all cones ),
//     c+1 / c-1 ( class edges shifted by one percentile ).
// Tree level ( one cone per event ), relative to the same cone sample with |z| < 60 cm:
//     stat ( from the fourth moment, an upper bound for the 10-cone sample ), z30, z10, z > 0, z < 0,
//     main ( bunch class 0 against all ), sec ( bunch classes 1 + 2 against class 0 ), run ( largest
//     deviation of one run ), and the layer coefficients c_L = Cov( S_L, S ) / Var( S ).
// Window exponent k ( power-law fit of the mean window sigma against the area, as plot_window_k.C ):
//     k, stat, fit-range variations ( nm >= 9, nm <= 64, square windows only ), z10, c+1, c-1.
// Output: ROW ( cones ) and KROW ( exponent ) lines on stdout, read by plot_rc_syst_v2.C. All relative
// numbers in percent, except the k rows ( absolute differences of k ).
// Inputs: merged histogram file; merged moment file; comma-separated per-run moment files ( optional ).
#ifndef _PPG04_SYST_V2_C_
#define _PPG04_SYST_V2_C_

#include <TF1.h>
#include <TFile.h>
#include <TGraphErrors.h>
#include <TH1.h>
#include <TH2.h>

#include <cmath>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

namespace PPG04SystV2
{
    double Width( TFile * f, const std::string & name, const int first, const int last, double * err = nullptr )
    {
        auto * h2 = dynamic_cast< TH2 * >( f -> Get( name.c_str() ) );
        if ( !h2 ) { return -1; }
        auto * h = h2 -> ProjectionY( "proj_syst_v2", first, last );
        const double sigma = h -> GetStdDev();
        if ( err ) { *err = h -> GetStdDevError(); }
        delete h;
        return sigma;
    }

    struct Moments
    {
        double n { 0 };
        double sigma { 0 };
        double rel_err { 0 };
        double c[ 3 ] { 0, 0, 0 };
        bool ok { false };
    };

    // moments of the classes [ clo, chi ) of one or several selections ( summed )
    Moments Get( TFile * f, const std::string & set, const std::vector< std::string > & selections, const int radius,
                 const int clo, const int chi )
    {
        Moments out;
        double m[ 12 ] = {};
        for ( const auto & sel : selections )
        {
            auto * h = dynamic_cast< TH2 * >( f -> Get( Form( "h2_mom_%s_%s_r0%d", set.c_str(), sel.c_str(), radius ) ) );
            if ( !h ) { return out; }
            for ( int bin = clo + 1; bin <= chi; ++bin )
            {
                for ( int i = 0; i < 12; ++i ) { m[ i ] += h -> GetBinContent( bin, i + 1 ); }
            }
        }
        if ( m[ 0 ] < 100 ) { return out; }
        out.n = m[ 0 ];
        const double mean[ 3 ] = { m[ 1 ] / m[ 0 ], m[ 2 ] / m[ 0 ], m[ 3 ] / m[ 0 ] };
        const int index[ 3 ][ 3 ] = { { 4, 5, 6 }, { 5, 7, 8 }, { 6, 8, 9 } };
        double cov[ 3 ][ 3 ];
        double var = 0;
        double raw2 = 0;
        for ( int l = 0; l < 3; ++l )
        {
            for ( int k = 0; k < 3; ++k )
            {
                cov[ l ][ k ] = m[ index[ l ][ k ] ] / m[ 0 ] - mean[ l ] * mean[ k ];
                var += cov[ l ][ k ];
                raw2 += m[ index[ l ][ k ] ] / m[ 0 ];
            }
        }
        if ( var <= 0 ) { return out; }
        out.sigma = std::sqrt( var );
        for ( int l = 0; l < 3; ++l ) { out.c[ l ] = ( cov[ l ][ 0 ] + cov[ l ][ 1 ] + cov[ l ][ 2 ] ) / var; }
        const double mu = mean[ 0 ] + mean[ 1 ] + mean[ 2 ];
        const double raw3 = m[ 10 ] / m[ 0 ];
        const double raw4 = m[ 11 ] / m[ 0 ];
        const double central4 = raw4 - 4. * mu * raw3 + 6. * mu * mu * raw2 - 3. * mu * mu * mu * mu;
        out.rel_err = 0.5 * std::sqrt( std::max( 0., central4 / ( var * var ) - 1. ) / m[ 0 ] );
        out.ok = true;
        return out;
    }

    // power-law fit of the mean window sigma against the area; variant selects the windows ( plot_window_k.C )
    bool FitK( TFile * f, const std::string & zclass, const std::string & set, const int first, const int last, const int variant,
               double & k, double & kerr )
    {
        static const std::vector< std::pair< int, int > > windows = {
            { 1, 1 }, { 2, 2 }, { 3, 3 }, { 3, 4 }, { 4, 4 }, { 5, 5 }, { 5, 6 }, { 6, 6 }, { 7, 7 }, { 7, 8 },
            { 8, 8 }, { 9, 9 }, { 9, 10 }, { 10, 10 }, { 11, 11 }, { 11, 12 }, { 12, 12 } };
        TGraphErrors g;
        for ( const auto & w : windows )
        {
            const int area = w.first * w.second;
            if ( variant == 1 && area < 9 ) { continue; }
            if ( variant == 2 && area > 64 ) { continue; }
            if ( variant == 3 && w.first != w.second ) { continue; }
            auto * h2 = dynamic_cast< TH2 * >( f -> Get( Form( "%s/h2_winsig_%s_%dx%d", zclass.c_str(), set.c_str(), w.first, w.second ) ) );
            if ( !h2 ) { return false; }
            auto * proj = h2 -> ProjectionY( "proj_k_v2", first, last );
            if ( proj -> GetEntries() > 20 )
            {
                const int i = g.GetN();
                g.SetPoint( i, area, proj -> GetMean() );
                g.SetPointError( i, 0, proj -> GetMeanError() );
            }
            delete proj;
        }
        if ( g.GetN() < 4 ) { return false; }
        TF1 fit( "f_power_k_v2", "[0] * pow( x, [1] )", 0.8, 200 );
        fit.SetParameters( g.GetPointY( 0 ) / std::sqrt( g.GetPointX( 0 ) ), 0.5 );
        g.Fit( &fit, "QN0" );
        k = fit.GetParameter( 1 );
        kerr = fit.GetParError( 1 );
        return true;
    }
}  // namespace PPG04SystV2

int PPG04Syst_v2( const std::string & histfile = "ppg04hists.root",
                  const std::string & momfile = "ppg04syst.root",
                  const std::string & set = "rho",
                  const std::string & runfiles = "" )
{
    auto * f = TFile::Open( histfile.c_str() );
    auto * fm = TFile::Open( momfile.c_str() );
    if ( !f || f -> IsZombie() || !fm || fm -> IsZombie() )
    {
        std::cout << "PPG04Syst_v2 - cannot open " << histfile << " or " << momfile << std::endl;
        return 1;
    }
    std::vector< TFile * > runs;
    std::stringstream ss( runfiles );
    for ( std::string s; std::getline( ss, s, ',' ); )
    {
        auto * fr = TFile::Open( s.c_str() );
        if ( !fr || fr -> IsZombie() )
        {
            std::cout << "PPG04Syst_v2 - cannot open " << s << std::endl;
            return 1;
        }
        runs.push_back( fr );
    }
    auto pct = []( const double a, const double b ) { return ( a > 0 && b > 0 ) ? 100. * ( a / b - 1. ) : 0.; };

    std::cout << "PPG04Syst_v2 - set " << set << " hists " << histfile << " moments " << momfile << " runs " << runs.size() << std::endl;
    std::cout << "# ROW R cent sigma stat_hist z10 clean c+1 c-1 | sigma_tree stat_tree z30 z30_err tz10 zpos zneg main main_err sec sec_err run | c_em c_ih c_oh"
              << std::endl;
    for ( int r = 2; r <= 6; ++r )
    {
        const std::string tag = set + Form( "_r0%d", r );
        for ( int c = 0; c < 80; c += 10 )
        {
            double err = 0;
            const double nom = PPG04SystV2::Width( f, "z60/h2_rc_" + tag, c + 1, c + 10, &err );
            if ( nom <= 0 ) { continue; }
            const double z10 = PPG04SystV2::Width( f, "z10/h2_rc_" + tag, c + 1, c + 10 );
            const double clean = PPG04SystV2::Width( f, "z60/h2_rcclean_" + tag, c + 1, c + 10 );
            const double cup = PPG04SystV2::Width( f, "z60/h2_rc_" + tag, c + 2, c + 11 );
            const double cdn = ( c > 0 ) ? PPG04SystV2::Width( f, "z60/h2_rc_" + tag, c, c + 9 ) : -1;

            const auto all = PPG04SystV2::Get( fm, set, { "all" }, r, c, c + 10 );
            if ( !all.ok )
            {
                std::cout << "PPG04Syst_v2 - no moments for " << tag << " " << c << std::endl;
                return 1;
            }
            const auto z30 = PPG04SystV2::Get( fm, set, { "z30" }, r, c, c + 10 );
            const auto tz10 = PPG04SystV2::Get( fm, set, { "z10" }, r, c, c + 10 );
            const auto zpos = PPG04SystV2::Get( fm, set, { "zpos" }, r, c, c + 10 );
            const auto zneg = PPG04SystV2::Get( fm, set, { "zneg" }, r, c, c + 10 );
            const auto b0 = PPG04SystV2::Get( fm, set, { "b0" }, r, c, c + 10 );
            const auto sec = PPG04SystV2::Get( fm, set, { "b1", "b2" }, r, c, c + 10 );
            // a subset against the full sample: the uncorrelated part of the statistical uncertainty
            auto sub_err = [ &all ]( const PPG04SystV2::Moments & m )
            {
                return m.ok ? 100. * std::sqrt( std::max( 0., m.rel_err * m.rel_err - all.rel_err * all.rel_err ) ) : 0.;
            };
            double run_max = 0;
            for ( auto * fr : runs )
            {
                const auto mr = PPG04SystV2::Get( fr, set, { "all" }, r, c, c + 10 );
                if ( mr.ok ) { run_max = std::max( run_max, std::abs( pct( mr.sigma, all.sigma ) ) ); }
            }
            std::cout << Form( "ROW 0.%d %d-%d %.4f %.3f %.3f %.3f %.3f %.3f | %.4f %.3f %.3f %.3f %.3f %.3f %.3f %.3f %.3f %.3f %.3f %.3f | %.4f %.4f %.4f",
                               r, c, c + 10, nom, 100. * err / nom, pct( z10, nom ), pct( clean, nom ), pct( cup, nom ), pct( cdn, nom ),
                               all.sigma, 100. * all.rel_err, pct( z30.sigma, all.sigma ), sub_err( z30 ), pct( tz10.sigma, all.sigma ),
                               pct( zpos.sigma, all.sigma ), pct( zneg.sigma, all.sigma ), pct( b0.sigma, all.sigma ), sub_err( b0 ),
                               pct( sec.sigma, b0.sigma ), 100. * std::hypot( sec.rel_err, b0.rel_err ), run_max,
                               all.c[ 0 ], all.c[ 1 ], all.c[ 2 ] ) << std::endl;
        }
    }
    std::cout << "# KROW cent k stat nm>=9 nm<=64 square z10 c+1 c-1 ( differences to k )" << std::endl;
    for ( int c = 0; c < 80; c += 10 )
    {
        double k = 0;
        double kerr = 0;
        if ( !PPG04SystV2::FitK( f, "z60", set, c + 1, c + 10, 0, k, kerr ) ) { continue; }
        double d[ 6 ] = {};
        for ( int v = 1; v <= 3; ++v )
        {
            double kv = 0;
            double e = 0;
            if ( PPG04SystV2::FitK( f, "z60", set, c + 1, c + 10, v, kv, e ) ) { d[ v - 1 ] = kv - k; }
        }
        double kv = 0;
        double e = 0;
        if ( PPG04SystV2::FitK( f, "z10", set, c + 1, c + 10, 0, kv, e ) ) { d[ 3 ] = kv - k; }
        if ( PPG04SystV2::FitK( f, "z60", set, c + 2, c + 11, 0, kv, e ) ) { d[ 4 ] = kv - k; }
        if ( c > 0 && PPG04SystV2::FitK( f, "z60", set, c, c + 9, 0, kv, e ) ) { d[ 5 ] = kv - k; }
        std::cout << Form( "KROW %d-%d %.4f %.4f %.4f %.4f %.4f %.4f %.4f %.4f", c, c + 10, k, kerr, d[ 0 ], d[ 1 ], d[ 2 ], d[ 3 ], d[ 4 ], d[ 5 ] )
                  << std::endl;
    }
    std::cout << "PPG04Syst_v2 - OK" << std::endl;
    return 0;
}

#endif
