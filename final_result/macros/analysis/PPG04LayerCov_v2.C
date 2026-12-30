// PPG04LayerCov_v2.C
// Version note: as the previous version, but the centrality class uses cent_bin - 1. CentralityReco gives cent_bin
// from 1 ( most central percentile ) to 100; the previous version took it as 0 to 99, which made every class one
// percentile too peripheral. Event-weight lookups keep the raw cent_bin ( the weight files are keyed the same way ).
//
// Layer decomposition of the random-cone width, for the propagation of the calorimeter energy scales.
// For the stored cone of each event the subtracted sum E_T of a tower set is read per layer
// ( rc_sumet_<set>[radius][layer] ). With S = sum_L S_L the response of the width to a relative change
// eps_L of the scale of layer L is, to first order,
//     d ln sigma( S ) = sum_L c_L eps_L,   c_L = Cov( S_L, S ) / Var( S ),   sum_L c_L = 1,
// which includes the covariance between the layers ( the fixed-N variance fractions do not ).
// The change of the background estimate with the scale is linear in the same scale and is part of S_L.
// Input: list of tree files ( text file, one per line ). Output: table on stdout, one line per
// radius and centrality class: c_EM c_IH c_OH, sigma_L, correlation coefficients.
#ifndef _PPG04_LAYER_COV_V2_C_
#define _PPG04_LAYER_COV_V2_C_

#include <TChain.h>

#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <string>
#include <vector>

int PPG04LayerCov_v2( const std::string & inlist = "in.list",
                   const std::string & set = "sub1",
                   const float max_z = 60.0,
                   const long long max_events = -1 )
{
    TChain chain( "T" );
    std::ifstream list( inlist );
    std::string line;
    while ( std::getline( list, line ) )
    {
        if ( !line.empty() ) { chain.Add( line.c_str() ); }
    }
    if ( chain.GetNtrees() == 0 )
    {
        std::cout << "PPG04LayerCov_v2 - no input in " << inlist << std::endl;
        return 1;
    }
    int cent_bin = 0;
    float zvtx = 0;
    float rc_sumet[ 5 ][ 3 ] = {};
    chain.SetBranchStatus( "*", 0 );
    chain.SetBranchStatus( "cent_bin", 1 );
    chain.SetBranchStatus( "zvtx", 1 );
    chain.SetBranchStatus( ( "rc_sumet_" + set ).c_str(), 1 );
    chain.SetBranchAddress( "cent_bin", &cent_bin );
    chain.SetBranchAddress( "zvtx", &zvtx );
    chain.SetBranchAddress( ( "rc_sumet_" + set ).c_str(), rc_sumet );

    const int k_ncent = 8;      // 10 % classes, 0-80 %
    // sums: n, s[L], s[L]s[M]
    std::vector< double > n( 5 * k_ncent, 0 );
    std::vector< double > s1( 5 * k_ncent * 3, 0 );
    std::vector< double > s2( 5 * k_ncent * 9, 0 );

    const long long entries = chain.GetEntries();
    const long long last = ( max_events > 0 && max_events < entries ) ? max_events : entries;
    for ( long long i = 0; i < last; ++i )
    {
        chain.GetEntry( i );
        if ( std::fabs( zvtx ) > max_z || cent_bin < 1 || cent_bin > 10 * k_ncent ) { continue; }
        const int c = ( cent_bin - 1 ) / 10;
        for ( int r = 0; r < 5; ++r )
        {
            const int idx = r * k_ncent + c;
            n[ idx ] += 1;
            for ( int l = 0; l < 3; ++l )
            {
                s1[ idx * 3 + l ] += rc_sumet[ r ][ l ];
                for ( int m = 0; m < 3; ++m )
                {
                    s2[ idx * 9 + l * 3 + m ] += static_cast< double >( rc_sumet[ r ][ l ] ) * rc_sumet[ r ][ m ];
                }
            }
        }
    }

    std::cout << "PPG04LayerCov_v2 - set " << set << " events " << last << std::endl;
    std::cout << "# R cent n sigma c_em c_ih c_oh sig_em sig_ih sig_oh r_em_ih r_em_oh r_ih_oh" << std::endl;
    std::cout << std::fixed << std::setprecision( 3 );
    for ( int r = 0; r < 5; ++r )
    {
        for ( int c = 0; c < k_ncent; ++c )
        {
            const int idx = r * k_ncent + c;
            if ( n[ idx ] < 100 ) { continue; }
            double cov[ 3 ][ 3 ];
            double var_tot = 0;
            for ( int l = 0; l < 3; ++l )
            {
                for ( int m = 0; m < 3; ++m )
                {
                    cov[ l ][ m ] = s2[ idx * 9 + l * 3 + m ] / n[ idx ]
                                    - s1[ idx * 3 + l ] / n[ idx ] * s1[ idx * 3 + m ] / n[ idx ];
                    var_tot += cov[ l ][ m ];
                }
            }
            std::cout << "ROW 0." << r + 2 << " " << c * 10 << "-" << c * 10 + 10 << " " << static_cast< long long >( n[ idx ] )
                      << " " << std::sqrt( var_tot );
            for ( int l = 0; l < 3; ++l )
            {
                std::cout << " " << ( cov[ l ][ 0 ] + cov[ l ][ 1 ] + cov[ l ][ 2 ] ) / var_tot;
            }
            for ( int l = 0; l < 3; ++l ) { std::cout << " " << std::sqrt( cov[ l ][ l ] ); }
            std::cout << " " << cov[ 0 ][ 1 ] / std::sqrt( cov[ 0 ][ 0 ] * cov[ 1 ][ 1 ] )
                      << " " << cov[ 0 ][ 2 ] / std::sqrt( cov[ 0 ][ 0 ] * cov[ 2 ][ 2 ] )
                      << " " << cov[ 1 ][ 2 ] / std::sqrt( cov[ 1 ][ 1 ] * cov[ 2 ][ 2 ] ) << std::endl;
        }
    }
    std::cout << "PPG04LayerCov_v2 - OK" << std::endl;
    return 0;
}

#endif
