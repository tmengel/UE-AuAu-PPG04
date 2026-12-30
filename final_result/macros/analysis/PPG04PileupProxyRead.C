// PPG04PileupProxyRead.C
//
// Purpose: effect of removing pileup-like events on the random-cone width in O+O, with a paired statistical
//          uncertainty. Feeds the one-sided O+O pileup term of the systematics.
// Input:   merged slim tree "P" of PPG04PileupProxy.C (cent = cent_bin - 1, so class = cent / 10).
// Output:  text table on stdout: sigma_keep / sigma_all - 1 per 10 % class and R = 0.2, 0.4, 0.6.
//
// Proxies: T = quadratic mean over the MBD arms of the RMS of the PMT times (arms with fewer than two PMTs are left
//          out, events without a valid arm get T = -1 and are never in the upper tail); Z = ZDC south + north.
// Selections, thresholds per 1 % centrality bin so that the class composition does not move:
//   0 drop top 10 % in T          1 drop top 10 % in Z        2 drop either (union, up to 19 %)
//   3 drop top 10 % in max( rank T, rank Z )                  4 drop bottom 10 % in Z (control)
//   5 drop a random 10 % (control, expected 0)
// Uncertainty: delete-one jackknife over k_nsub event subsamples (event index modulo k_nsub) with the thresholds
//          fixed, so that the large common part of sigma_keep and sigma_all cancels.
// The cone is the one stored cone of the tree (1 per event), not the 10-cone pass of the final result.

#ifndef _PPG04_PILEUP_PROXY_READ_C_
#define _PPG04_PILEUP_PROXY_READ_C_

#include <TFile.h>
#include <TRandom3.h>
#include <TTree.h>

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <string>
#include <vector>

namespace PileupProxyRead
{
    const int k_nsub { 30 };
    const int k_nsel { 6 };
    const int k_nclass { 8 };
    const int k_nvar { 6 }; // rho R = 0.2, 0.4, 0.6, then iterative R = 0.2, 0.4, 0.6
    const int k_radius_index[ 3 ] { 0, 2, 4 };

    // rank fraction in [0, 1) of every entry of v
    inline std::vector< float > RankFraction( const std::vector< float > & v )
    {
        const size_t n = v.size();
        std::vector< size_t > order( n );
        std::iota( order.begin(), order.end(), 0 );
        std::sort( order.begin(), order.end(), [ & v ]( size_t a, size_t b ) { return v[ a ] < v[ b ]; } );
        std::vector< float > rank( n, 0.0 );
        for( size_t i = 0; i < n; ++i )
        {
            rank[ order[ i ] ] = static_cast< float >( i ) / static_cast< float >( n );
        }
        return rank;
    }

    struct Sums
    {
        double n { 0.0 };
        double s1 { 0.0 };
        double s2 { 0.0 };
        void add( const Sums & o, double sign = 1.0 )
        {
            n += sign * o.n;
            s1 += sign * o.s1;
            s2 += sign * o.s2;
        }
        double sigma() const
        {
            if( n < 2 )
            {
                return 0.0;
            }
            const double m = s1 / n;
            return std::sqrt( std::max( 0.0, s2 / n - m * m ) );
        }
    };
}

int PPG04PileupProxyRead( const std::string & infile = "pileupproxy.root" )
{
    using namespace PileupProxyRead;

    auto * f = TFile::Open( infile.c_str(), "READ" );
    if( !f || f -> IsZombie() )
    {
        std::cout << "PPG04PileupProxyRead - cannot open " << infile << std::endl;
        return 1;
    }
    auto * tree = dynamic_cast< TTree * >( f -> Get( "P" ) );
    if( !tree )
    {
        std::cout << "PPG04PileupProxyRead - no tree P" << std::endl;
        return 1;
    }

    int cent { 0 };
    int t_n[ 2 ] { 0, 0 };
    float t_rms[ 2 ] { 0.0, 0.0 };
    float zdc_e[ 2 ] { 0.0, 0.0 };
    float de_rho[ 5 ] { 0.0 };
    float de_sub1[ 5 ] { 0.0 };
    tree -> SetBranchStatus( "*", 0 );
    for( const char * name : { "cent", "t_n", "t_rms", "zdc_e", "de_rho", "de_sub1" } )
    {
        tree -> SetBranchStatus( name, 1 );
    }
    tree -> SetBranchAddress( "cent", &cent );
    tree -> SetBranchAddress( "t_n", t_n );
    tree -> SetBranchAddress( "t_rms", t_rms );
    tree -> SetBranchAddress( "zdc_e", zdc_e );
    tree -> SetBranchAddress( "de_rho", de_rho );
    tree -> SetBranchAddress( "de_sub1", de_sub1 );

    // events per 1 % centrality bin
    std::vector< std::vector< float > > v_t( 100 ), v_z( 100 ), v_u( 100 );
    std::vector< std::vector< float > > v_de[ k_nvar ];
    std::vector< std::vector< int > > v_sub( 100 );
    for( auto & v : v_de )
    {
        v.resize( 100 );
    }

    TRandom3 rng( 4242 );
    const long nentries = tree -> GetEntries();
    long n_no_t { 0 };
    for( long i = 0; i < nentries; ++i )
    {
        tree -> GetEntry( i );
        if( cent < 0 || cent > 99 )
        {
            continue;
        }
        double t2 { 0.0 };
        int narm { 0 };
        for( int a = 0; a < 2; ++a )
        {
            if( t_n[ a ] >= 2 && t_rms[ a ] >= 0.0 )
            {
                t2 += t_rms[ a ] * t_rms[ a ];
                ++narm;
            }
        }
        const float t = ( narm > 0 ) ? std::sqrt( t2 / narm ) : -1.0;
        if( narm == 0 )
        {
            ++n_no_t;
        }
        v_t[ cent ].push_back( t );
        v_z[ cent ].push_back( zdc_e[ 0 ] + zdc_e[ 1 ] );
        v_u[ cent ].push_back( rng.Uniform() );
        v_sub[ cent ].push_back( static_cast< int >( i % k_nsub ) );
        for( int r = 0; r < 3; ++r )
        {
            v_de[ r ][ cent ].push_back( de_rho[ k_radius_index[ r ] ] );
            v_de[ 3 + r ][ cent ].push_back( de_sub1[ k_radius_index[ r ] ] );
        }
    }

    // sums[ selection, with k_nsel = all ][ class ][ variable ][ subsample ]
    std::vector< Sums > sums( ( k_nsel + 1 ) * k_nclass * k_nvar * k_nsub );
    auto at = [ & sums ]( int s, int c, int v, int j ) -> Sums &
    {
        return sums[ ( ( s * k_nclass + c ) * k_nvar + v ) * k_nsub + j ];
    };

    for( int b = 0; b < 10 * k_nclass; ++b )
    {
        const size_t n = v_t[ b ].size();
        if( n == 0 )
        {
            continue;
        }
        const auto rank_t = RankFraction( v_t[ b ] );
        const auto rank_z = RankFraction( v_z[ b ] );
        std::vector< float > both( n );
        for( size_t i = 0; i < n; ++i )
        {
            both[ i ] = std::max( rank_t[ i ], rank_z[ i ] );
        }
        const auto rank_m = RankFraction( both );
        const int c = b / 10;
        for( size_t i = 0; i < n; ++i )
        {
            const bool keep[ k_nsel + 1 ] {
                rank_t[ i ] < 0.9,
                rank_z[ i ] < 0.9,
                rank_t[ i ] < 0.9 && rank_z[ i ] < 0.9,
                rank_m[ i ] < 0.9,
                rank_z[ i ] >= 0.1,
                v_u[ b ][ i ] < 0.9,
                true };
            for( int v = 0; v < k_nvar; ++v )
            {
                const double x = v_de[ v ][ b ][ i ];
                for( int s = 0; s <= k_nsel; ++s )
                {
                    if( keep[ s ] )
                    {
                        auto & e = at( s, c, v, v_sub[ b ][ i ] );
                        e.n += 1.0;
                        e.s1 += x;
                        e.s2 += x * x;
                    }
                }
            }
        }
    }

    const char * sel_name[ k_nsel ] { "drop top 10 % MBD time spread", "drop top 10 % ZDC", "drop either (union)",
                                      "drop top 10 % combined rank", "control: drop bottom 10 % ZDC",
                                      "control: drop random 10 %" };
    const char * var_name[ k_nvar ] { "rho R=0.2", "rho R=0.4", "rho R=0.6", "iter R=0.2", "iter R=0.4", "iter R=0.6" };

    std::cout << "PPG04PileupProxyRead - " << nentries << " events, " << n_no_t << " without a valid MBD time RMS"
              << std::endl;
    std::cout << "values: 100 * ( sigma_keep / sigma_all - 1 ) +- jackknife, classes 0-10 ... 70-80 %" << std::endl;
    std::cout << std::fixed;
    for( int s = 0; s < k_nsel; ++s )
    {
        std::cout << "== " << sel_name[ s ] << std::endl;
        for( int v = 0; v < k_nvar; ++v )
        {
            std::cout << std::setw( 11 ) << var_name[ v ] << " :";
            for( int c = 0; c < k_nclass; ++c )
            {
                Sums keep_all, all_all;
                for( int j = 0; j < k_nsub; ++j )
                {
                    keep_all.add( at( s, c, v, j ) );
                    all_all.add( at( k_nsel, c, v, j ) );
                }
                const double r = keep_all.sigma() / all_all.sigma() - 1.0;
                double m1 { 0.0 }, m2 { 0.0 };
                for( int j = 0; j < k_nsub; ++j )
                {
                    Sums k = keep_all, a = all_all;
                    k.add( at( s, c, v, j ), -1.0 );
                    a.add( at( k_nsel, c, v, j ), -1.0 );
                    const double rj = k.sigma() / a.sigma() - 1.0;
                    m1 += rj;
                    m2 += rj * rj;
                }
                m1 /= k_nsub;
                const double err = std::sqrt( std::max( 0.0, ( k_nsub - 1.0 ) * ( m2 / k_nsub - m1 * m1 ) ) );
                std::cout << " " << std::setprecision( 2 ) << std::setw( 6 ) << 100.0 * r << " +- " << std::setw( 4 )
                          << 100.0 * err;
                if( s == 0 && v == 1 )
                {
                    // kept fraction and width, once
                }
            }
            std::cout << std::endl;
        }
    }
    std::cout << "== sigma_all [GeV] and events per class" << std::endl;
    for( int v = 0; v < k_nvar; ++v )
    {
        std::cout << std::setw( 11 ) << var_name[ v ] << " :";
        for( int c = 0; c < k_nclass; ++c )
        {
            Sums all_all;
            for( int j = 0; j < k_nsub; ++j )
            {
                all_all.add( at( k_nsel, c, v, j ) );
            }
            std::cout << " " << std::setprecision( 3 ) << all_all.sigma();
            if( v == k_nvar - 1 && c == k_nclass - 1 )
            {
                std::cout << "   N(70-80 %) = " << std::setprecision( 0 ) << all_all.n;
            }
        }
        std::cout << std::endl;
    }
    std::cout << "PPG04PileupProxyRead - OK" << std::endl;
    f -> Close();
    return 0;
}

#endif
