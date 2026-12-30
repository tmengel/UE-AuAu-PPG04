#ifndef _PPG04SHUFFLETERMREAD_C_
#define _PPG04SHUFFLETERMREAD_C_

// PPG04ShuffleTermRead.C -- predicted ratio shuffled / fixed-N from the event moments of PPG04ShuffleTerm.C.
//   fixed-N ( plot_rc_decomp_rho.C ):  V_fix  = < sum_L n_L ( < v_L > + Var_bin( m_L ) ) >_class   ( pooled tower RMS per 1 % bin )
//   shuffled cone, exact:              V_shuf = < sum_L n_L S_L^2 ( 1 - n_L / N_L ) >_class + Var_class( sum_L n_L m_L )
// m_L, v_L: event mean and variance of the subtracted tower E_T of layer L; n_L: towers of the cone ( p_rc_ntow of
// the merged histograms ); N_L: good towers of the layer. Terms printed per 10 % class and radius, as variances
// relative to V_fix:
//   fp     - sum n_L^2 S_L^2 / N_L            finite population ( the only term when the event mean is fixed at zero )
//   same   sum n_L ( n_L - 1 ) Var( m_L )     event-mean fluctuation of the layer, counted n_L times by fixed-N
//   cross  2 sum_{L<M} n_L n_M Cov( m_L, m_M )  event means of different layers
// Inputs: moment file; merged histogram file ( directory z60 ) for n_L.
// Output: SHUF rows: set R class ratio_predicted ( sigma ) and the three terms; MEAN rows: RMS of m_L per layer.

#include <TFile.h>
#include <TProfile.h>

#include <cmath>
#include <iostream>
#include <string>
#include <vector>

int PPG04ShuffleTermRead( const std::string & moments = "st_auau.root",
                          const std::string & hists   = "auau_data.root",
                          const std::string & species = "auau" )
{
    auto * fm = TFile::Open( moments.c_str() );
    auto * fh = TFile::Open( hists.c_str() );
    if ( !fm || fm -> IsZombie() || !fh || fh -> IsZombie() )
    {
        std::cout << "PPG04ShuffleTermRead - cannot open inputs" << std::endl;
        return 1;
    }
    const std::string layers[ 3 ] = { "em", "ih", "oh" };
    const std::vector< std::string > radii = { "r02", "r03", "r04", "r05", "r06" };
    for ( const std::string set : { "rho", "rhonf", "sub1" } )
    {
        TProfile * p_m[ 3 ];
        TProfile * p_v[ 3 ];
        TProfile * p_fp[ 3 ];
        TProfile * p_mm[ 3 ][ 3 ];
        bool ok = true;
        for ( int L = 0; L < 3; ++L )
        {
            p_m[ L ] = dynamic_cast< TProfile * >( fm -> Get( ( "p_m_" + set + "_" + layers[ L ] ).c_str() ) );
            p_v[ L ] = dynamic_cast< TProfile * >( fm -> Get( ( "p_v_" + set + "_" + layers[ L ] ).c_str() ) );
            p_fp[ L ] = dynamic_cast< TProfile * >( fm -> Get( ( "p_fp_" + set + "_" + layers[ L ] ).c_str() ) );
            if ( !p_m[ L ] || !p_v[ L ] || !p_fp[ L ] ) { ok = false; }
            for ( int M = L; M < 3 && ok; ++M )
            {
                p_mm[ L ][ M ] = dynamic_cast< TProfile * >( fm -> Get( ( "p_mm_" + set + "_" + layers[ L ] + layers[ M ] ).c_str() ) );
                p_mm[ M ][ L ] = p_mm[ L ][ M ];
            }
        }
        if ( !ok ) { continue; }
        for ( int clo = 0; clo < 80; clo += 10 )
        {
            // class moments
            double sw = 0;
            double m1[ 3 ] = { 0, 0, 0 };
            double v[ 3 ] = { 0, 0, 0 };
            double fp[ 3 ] = { 0, 0, 0 };
            double var_bin[ 3 ] = { 0, 0, 0 };
            double mm[ 3 ][ 3 ] = { { 0, 0, 0 }, { 0, 0, 0 }, { 0, 0, 0 } };
            for ( int bin = clo + 1; bin <= clo + 10; ++bin )
            {
                const double w = p_m[ 0 ] -> GetBinEntries( bin );
                if ( w <= 0 ) { continue; }
                sw += w;
                for ( int L = 0; L < 3; ++L )
                {
                    m1[ L ] += w * p_m[ L ] -> GetBinContent( bin );
                    v[ L ] += w * p_v[ L ] -> GetBinContent( bin );
                    fp[ L ] += w * p_fp[ L ] -> GetBinContent( bin );
                    var_bin[ L ] += w * ( p_mm[ L ][ L ] -> GetBinContent( bin ) - std::pow( p_m[ L ] -> GetBinContent( bin ), 2 ) );
                    for ( int M = 0; M < 3; ++M ) { mm[ L ][ M ] += w * p_mm[ L ][ M ] -> GetBinContent( bin ); }
                }
            }
            if ( sw <= 0 ) { continue; }
            double cov[ 3 ][ 3 ];
            for ( int L = 0; L < 3; ++L )
            {
                m1[ L ] /= sw;
                v[ L ] /= sw;
                fp[ L ] /= sw;
                var_bin[ L ] /= sw;
            }
            for ( int L = 0; L < 3; ++L )
            {
                for ( int M = 0; M < 3; ++M ) { cov[ L ][ M ] = mm[ L ][ M ] / sw - m1[ L ] * m1[ M ]; }
            }
            if ( set != "rhonf" || species == "auau" )
            {
                std::cout << "MEAN " << species << " " << set << " " << clo << "-" << clo + 10;
                for ( int L = 0; L < 3; ++L )
                {
                    std::cout << " " << layers[ L ] << " mean " << m1[ L ] << " rms_evt " << std::sqrt( std::max( 0., cov[ L ][ L ] ) )
                              << " tower_rms " << std::sqrt( v[ L ] );
                }
                std::cout << " corr em-ih " << cov[ 0 ][ 1 ] / std::sqrt( cov[ 0 ][ 0 ] * cov[ 1 ][ 1 ] )
                          << " em-oh " << cov[ 0 ][ 2 ] / std::sqrt( cov[ 0 ][ 0 ] * cov[ 2 ][ 2 ] ) << std::endl;
            }
            for ( const auto & r : radii )
            {
                double n[ 3 ];
                bool have = true;
                for ( int L = 0; L < 3; ++L )
                {
                    auto * p_n = dynamic_cast< TProfile * >( fh -> Get( ( "z60/p_rc_ntow_" + r + "_" + layers[ L ] ).c_str() ) );
                    if ( !p_n )
                    {
                        have = false;
                        break;
                    }
                    double s = 0;
                    double e = 0;
                    for ( int bin = clo + 1; bin <= clo + 10; ++bin )
                    {
                        s += p_n -> GetBinEntries( bin ) * p_n -> GetBinContent( bin );
                        e += p_n -> GetBinEntries( bin );
                    }
                    n[ L ] = ( e > 0 ) ? s / e : 0;
                }
                if ( !have ) { continue; }
                double v_fix = 0;
                double t_fp = 0;
                double t_same = 0;
                double t_cross = 0;
                for ( int L = 0; L < 3; ++L )
                {
                    v_fix += n[ L ] * ( v[ L ] + var_bin[ L ] );
                    t_fp -= n[ L ] * n[ L ] * fp[ L ];
                    // the class variance of the event mean enters the shuffled cone n_L^2 times, the bin variance fixed-N n_L times
                    t_same += n[ L ] * n[ L ] * cov[ L ][ L ] - n[ L ] * var_bin[ L ];
                    for ( int M = L + 1; M < 3; ++M ) { t_cross += 2. * n[ L ] * n[ M ] * cov[ L ][ M ]; }
                }
                const double ratio = std::sqrt( std::max( 0., 1. + ( t_fp + t_same + t_cross ) / v_fix ) );
                std::cout << "SHUF " << species << " " << set << " " << r << " " << clo << "-" << clo + 10 << " ratio_pred " << ratio
                          << " sigma_fixedN " << std::sqrt( v_fix ) << " terms/V_fix: fp " << t_fp / v_fix << " same " << t_same / v_fix
                          << " cross " << t_cross / v_fix << std::endl;
            }
        }
    }
    return 0;
}

#endif
