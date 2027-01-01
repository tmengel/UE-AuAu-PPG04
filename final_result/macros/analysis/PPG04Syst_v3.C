// PPG04Syst_v3.C
// Ingredients of the systematic uncertainties of the random-cone width sigma( delta E_T ), v3, for the
// extended sample: variations on the 10-cones-per-event histograms ( hists_v008, PPG04Hists_v8.C, classes in
// the corrected convention ) plus the tree-level moments of PPG04SystTree_v2.C ( one stored cone per event ).
// Changes against PPG04Syst_v2.C:
//   - class width is an argument ( 10 % default; 5, 2 or 1 % for the fine-class uncertainty );
//   - the centrality columns are the minimum-bias-efficiency variation: the class edges are scaled by
//     eff / ( eff + up ) and eff / ( eff - down ) and the 1 % bins at the edges enter with the fraction that
//     lies inside the scaled class ( the shift by one percentile of v2 was a placeholder );
//   - RUN lines give, next to the largest relative deviation of one run, the chi2 of the runs around the full
//     sample ( with 10 runs the maximum is partly statistical );
//   - no window-exponent rows ( the windows moved to the winput pass ).
// Histogram level ( 10 cones per event ): sigma, stat ( GetStdDevError, a lower bound ), z10, clean, eff+, eff-.
// Tree level ( one cone per event ), relative to the same cone sample with |z| < 60 cm: stat ( fourth moment ),
// z30, z10, z > 0, z < 0, main bunch, secondary bunches, run, layer coefficients c_L = Cov( S_L, S ) / Var( S ).
// Output: ROW lines on stdout in the column order of v2 ( read by plot_rc_syst_v5.C ), percent.
// Inputs: merged histogram file; merged moment file; comma-separated per-run moment files ( optional ).
#ifndef _PPG04_SYST_V3_C_
#define _PPG04_SYST_V3_C_

#include <TFile.h>
#include <TH1.h>
#include <TH2.h>

#include <cmath>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

namespace PPG04SystV3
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

    // width of the class [ lo, hi ) in percent, 1 % bins at the edges weighted with the fraction inside
    double WidthFrac( TFile * f, const std::string & name, const double lo, const double hi )
    {
        auto * h2 = dynamic_cast< TH2 * >( f -> Get( name.c_str() ) );
        if ( !h2 || hi <= lo ) { return -1; }
        TH1 * sum = nullptr;
        for ( int bin = 1; bin <= h2 -> GetNbinsX(); ++bin )
        {
            const double a = std::max( lo, h2 -> GetXaxis() -> GetBinLowEdge( bin ) );
            const double b = std::min( hi, h2 -> GetXaxis() -> GetBinUpEdge( bin ) );
            if ( b <= a ) { continue; }
            auto * h = h2 -> ProjectionY( Form( "proj_frac_%d", bin ), bin, bin );
            const double w = ( b - a ) / h2 -> GetXaxis() -> GetBinWidth( bin );
            if ( !sum )
            {
                sum = h;
                sum -> Scale( w );
            }
            else
            {
                sum -> Add( h, w );
                delete h;
            }
        }
        if ( !sum ) { return -1; }
        const double sigma = sum -> GetStdDev();
        delete sum;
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
}  // namespace PPG04SystV3

int PPG04Syst_v3( const std::string & histfile = "ppg04hists.root",
                  const std::string & momfile = "ppg04syst.root",
                  const std::string & set = "rho",
                  const std::string & runfiles = "",
                  const int width = 10,
                  const double eff = 93.6,
                  const double eff_up = 3.4,
                  const double eff_dn = 3.1 )
{
    auto * f = TFile::Open( histfile.c_str() );
    auto * fm = TFile::Open( momfile.c_str() );
    if ( !f || f -> IsZombie() || !fm || fm -> IsZombie() )
    {
        std::cout << "PPG04Syst_v3 - cannot open " << histfile << " or " << momfile << std::endl;
        return 1;
    }
    std::vector< TFile * > runs;
    std::stringstream ss( runfiles );
    for ( std::string s; std::getline( ss, s, ',' ); )
    {
        auto * fr = TFile::Open( s.c_str() );
        if ( !fr || fr -> IsZombie() )
        {
            std::cout << "PPG04Syst_v3 - cannot open " << s << std::endl;
            return 1;
        }
        runs.push_back( fr );
    }
    auto pct = []( const double a, const double b ) { return ( a > 0 && b > 0 ) ? 100. * ( a / b - 1. ) : 0.; };

    std::cout << "PPG04Syst_v3 - set " << set << " hists " << histfile << " moments " << momfile << " runs " << runs.size() << std::endl;
    std::cout << "# ROW R cent sigma stat_hist z10 clean eff+ eff- | sigma_tree stat_tree z30 z30_err tz10 zpos zneg main main_err sec sec_err run | c_em c_ih c_oh"
              << std::endl;
    for ( int r = 2; r <= 6; ++r )
    {
        const std::string tag = set + Form( "_r0%d", r );
        for ( int c = 0; c < 80; c += width )
        {
            double err = 0;
            const double nom = PPG04SystV3::Width( f, "z60/h2_rc_" + tag, c + 1, c + width, &err );
            if ( nom <= 0 ) { continue; }
            const double z10 = PPG04SystV3::Width( f, "z10/h2_rc_" + tag, c + 1, c + width );
            const double clean = PPG04SystV3::Width( f, "z60/h2_rcclean_" + tag, c + 1, c + width );
            const double fup = eff / ( eff + eff_up );
            const double fdn = eff / ( eff - eff_dn );
            const double cup = PPG04SystV3::WidthFrac( f, "z60/h2_rc_" + tag, c * fup, ( c + width ) * fup );
            const double cdn = PPG04SystV3::WidthFrac( f, "z60/h2_rc_" + tag, c * fdn, ( c + width ) * fdn );

            const auto all = PPG04SystV3::Get( fm, set, { "all" }, r, c, c + width );
            if ( !all.ok )
            {
                std::cout << "PPG04Syst_v3 - no moments for " << tag << " " << c << std::endl;
                return 1;
            }
            const auto z30 = PPG04SystV3::Get( fm, set, { "z30" }, r, c, c + width );
            const auto tz10 = PPG04SystV3::Get( fm, set, { "z10" }, r, c, c + width );
            const auto zpos = PPG04SystV3::Get( fm, set, { "zpos" }, r, c, c + width );
            const auto zneg = PPG04SystV3::Get( fm, set, { "zneg" }, r, c, c + width );
            const auto b0 = PPG04SystV3::Get( fm, set, { "b0" }, r, c, c + width );
            const auto sec = PPG04SystV3::Get( fm, set, { "b1", "b2" }, r, c, c + width );
            // a subset against the full sample: the uncorrelated part of the statistical uncertainty
            auto sub_err = [ &all ]( const PPG04SystV3::Moments & m )
            {
                return m.ok ? 100. * std::sqrt( std::max( 0., m.rel_err * m.rel_err - all.rel_err * all.rel_err ) ) : 0.;
            };
            double run_max = 0;
            double chi2 = 0;
            int nrun = 0;
            for ( auto * fr : runs )
            {
                const auto mr = PPG04SystV3::Get( fr, set, { "all" }, r, c, c + width );
                if ( !mr.ok ) { continue; }
                run_max = std::max( run_max, std::abs( pct( mr.sigma, all.sigma ) ) );
                const double e2 = mr.rel_err * mr.rel_err - all.rel_err * all.rel_err;
                if ( e2 > 0 )
                {
                    chi2 += std::pow( mr.sigma / all.sigma - 1., 2 ) / e2;
                    ++nrun;
                }
            }
            if ( nrun > 1 ) { std::cout << Form( "RUN 0.%d %d-%d max %.3f chi2 %.1f ndf %d", r, c, c + width, run_max, chi2, nrun - 1 ) << std::endl; }
            std::cout << Form( "ROW 0.%d %d-%d %.4f %.3f %.3f %.3f %.3f %.3f | %.4f %.3f %.3f %.3f %.3f %.3f %.3f %.3f %.3f %.3f %.3f %.3f | %.4f %.4f %.4f",
                               r, c, c + width, nom, 100. * err / nom, pct( z10, nom ), pct( clean, nom ), pct( cup, nom ), pct( cdn, nom ),
                               all.sigma, 100. * all.rel_err, pct( z30.sigma, all.sigma ), sub_err( z30 ), pct( tz10.sigma, all.sigma ),
                               pct( zpos.sigma, all.sigma ), pct( zneg.sigma, all.sigma ), pct( b0.sigma, all.sigma ), sub_err( b0 ),
                               pct( sec.sigma, b0.sigma ), 100. * std::hypot( sec.rel_err, b0.rel_err ), run_max,
                               all.c[ 0 ], all.c[ 1 ], all.c[ 2 ] ) << std::endl;
        }
    }
    std::cout << "PPG04Syst_v3 - OK" << std::endl;
    return 0;
}

#endif
