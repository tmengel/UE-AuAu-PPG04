// PPG04ZDepRead.C
// Reads the merged output of PPG04ZDep.C and prints the numbers of the vertex / bunch-class / mask study:
//   1. bunch-class fractions and flatness of the centrality distribution per bunch class and |z| slice
//   2. against z ( 5 cm ): events in 0-5 % relative to flat, mean MBD charge, mean calorimeter sum E_T ( fixed and
//      moving window ), cone width and mean raw cone energy in 0-10 %
//   3. width inside / outside |z| < 10 cm at fixed centrality, at fixed sum E_T ( moving window ) and predicted from
//      the all-z relation sigma^2( <raw cone E_T> ) of the 1 % classes
//   4. bunch classes: width and mean sum E_T
//   5. masks: good-tower fraction per layer, clean and masked cones, width against the masked fraction
//   6. offline test: a smooth vertex scale per bunch class ( 2 cm, from the upper 5 % quantile of the charge above
//      q_min ) applied to the charge, 0-10 % class redefined at the same pooled fraction: events and width against z
// Input: merged PPG04ZDep file. Output: text on stdout.
#ifndef _PPG04_ZDEP_READ_C_
#define _PPG04_ZDEP_READ_C_

#include <TFile.h>
#include <TH1D.h>
#include <TH3D.h>
#include <TProfile2D.h>

#include <cmath>
#include <iostream>
#include <string>
#include <vector>

namespace ZDepRead
{
    struct Mom
    {
        double n { 0. };
        double s1 { 0. };
        double s2 { 0. };
        double r1 { 0. };
        double r2 { 0. };
        double mean() const { return ( n > 0. ) ? s1 / n : 0.; }
        double var() const { return ( n > 1. ) ? s2 / n - mean() * mean() : 0.; }
        double sigma() const { return std::sqrt( std::max( 0., var() ) ); }
        double err() const { return ( n > 1. ) ? sigma() / std::sqrt( 2. * n ) : 0.; }
        double raw() const { return ( n > 0. ) ? r1 / n : 0.; }
    };

    // moments summed over bins [ x1, x2 ] x [ y1, y2 ] ( 1-based, inclusive )
    Mom Get( const TH3D * h, int x1, int x2, int y1, int y2 )
    {
        Mom m;
        for ( int ix = x1; ix <= x2; ++ix )
        {
            for ( int iy = y1; iy <= y2; ++iy )
            {
                m.n += h -> GetBinContent( ix, iy, 1 );
                m.s1 += h -> GetBinContent( ix, iy, 2 );
                m.s2 += h -> GetBinContent( ix, iy, 3 );
                m.r1 += h -> GetBinContent( ix, iy, 4 );
                m.r2 += h -> GetBinContent( ix, iy, 5 );
            }
        }
        return m;
    }

    Mom Add( const Mom & a, const Mom & b )
    {
        Mom m;
        m.n = a.n + b.n;
        m.s1 = a.s1 + b.s1;
        m.s2 = a.s2 + b.s2;
        m.r1 = a.r1 + b.r1;
        m.r2 = a.r2 + b.r2;
        return m;
    }

    // mean of a profile over a bin range, weighted with the entries
    double ProfMean( const TProfile2D * p, int x1, int x2, int y1, int y2 )
    {
        double sw = 0.;
        double swy = 0.;
        for ( int ix = x1; ix <= x2; ++ix )
        {
            for ( int iy = y1; iy <= y2; ++iy )
            {
                const int bin = p -> GetBin( ix, iy );
                const double w = p -> GetBinEntries( bin );
                sw += w;
                swy += w * p -> GetBinContent( bin );
            }
        }
        return ( sw > 0. ) ? swy / sw : 0.;
    }
}

int PPG04ZDepRead( const std::string & infile = "zdep.root" )
{
    using namespace ZDepRead;
    auto * f = TFile::Open( infile.c_str() );
    if ( !f || f -> IsZombie() ) { return 1; }
    auto * h3_cent = dynamic_cast< TH3D * >( f -> Get( "h3_cent_z_b" ) );
    auto * h3_q = dynamic_cast< TH3D * >( f -> Get( "h3_q_z_b" ) );
    if ( !h3_cent || !h3_q ) { return 1; }
    const char * bname[ 4 ] = { "0", "1", "2", "a" };

    // 1. bunch fractions and flatness
    std::cout << "== 1. bunch classes and flatness ( N per 1 % relative to the mean of 10-80 % )" << std::endl;
    const double ntot = h3_cent -> Integral();
    for ( int ib = 1; ib <= 3; ++ib )
    {
        std::cout << "bunch " << ib - 1 << " fraction " << h3_cent -> Integral( 1, 100, 1, 120, ib, ib ) / ntot << std::endl;
    }
    const int zsl[ 6 ][ 2 ] = { { 1, 120 }, { 51, 70 }, { 31, 50 }, { 71, 90 }, { 1, 30 }, { 91, 120 } };
    const char * zname[ 6 ] = { "all z", "|z|<10", "-30<z<-10", "10<z<30", "-60<z<-30", "30<z<60" };
    for ( int ib = 0; ib <= 3; ++ib )
    {
        const int b1 = ( ib == 0 ) ? 1 : ib;
        const int b2 = ( ib == 0 ) ? 3 : ib;
        for ( int iz = 0; iz < 6; ++iz )
        {
            const double flat = h3_cent -> Integral( 11, 80, zsl[ iz ][ 0 ], zsl[ iz ][ 1 ], b1, b2 ) / 70.;
            std::cout << "bunch " << ( ib == 0 ? "all" : bname[ ib - 1 ] ) << " " << zname[ iz ] << " : n " << flat * 70. << " rel:";
            const int edges[ 9 ] = { 0, 1, 2, 5, 10, 20, 50, 80, 93 };
            for ( int ie = 0; ie < 8; ++ie )
            {
                const double n = h3_cent -> Integral( edges[ ie ] + 1, edges[ ie + 1 ], zsl[ iz ][ 0 ], zsl[ iz ][ 1 ], b1, b2 );
                std::cout << "  " << edges[ ie ] << "-" << edges[ ie + 1 ] << ": " << Form( "%.3f", n / ( edges[ ie + 1 ] - edges[ ie ] ) / flat );
            }
            std::cout << std::endl;
        }
    }

    // 2. against z
    auto * h3_mom = dynamic_cast< TH3D * >( f -> Get( "h3_mom_a_all_r04" ) );
    auto * p2_qemu = dynamic_cast< TProfile2D * >( f -> Get( "p2_qemu_ba" ) );
    auto * p2_fix = dynamic_cast< TProfile2D * >( f -> Get( "p2_etfix3_ba" ) );
    auto * p2_mov = dynamic_cast< TProfile2D * >( f -> Get( "p2_etmov3_ba" ) );
    std::cout << "== 2. against z, all bunches: z bin, N(0-5 %)/flat, N(0-10 %)/flat; 0-10 %: <Q>, <sum E_T fixed>, <sum E_T moving>, sigma_rho R=0.4, <raw cone>; 40-50 %: <sum E_T moving>, sigma" << std::endl;
    for ( int iz = 1; iz <= 24; ++iz )
    {
        const int z1 = ( iz - 1 ) * 5 + 1;
        const int z2 = iz * 5;
        const double flat = h3_cent -> Integral( 11, 80, z1, z2, 1, 3 ) / 70.;
        const Mom m = Get( h3_mom, 1, 10, iz, iz );
        const Mom m4 = Get( h3_mom, 41, 50, iz, iz );
        std::cout << Form( "z %4d %4d  %.3f %.3f  Q %.1f  fix %.1f  mov %.1f  sigma %.3f +- %.3f  raw %.2f | mov %.1f sigma %.3f +- %.3f",
                           -60 + ( iz - 1 ) * 5, -60 + iz * 5, h3_cent -> Integral( 1, 5, z1, z2, 1, 3 ) / 5. / flat,
                           h3_cent -> Integral( 1, 10, z1, z2, 1, 3 ) / 10. / flat, ProfMean( p2_qemu, 1, 10, iz, iz ),
                           ProfMean( p2_fix, 1, 10, iz, iz ), ProfMean( p2_mov, 1, 10, iz, iz ), m.sigma(), m.err(), m.raw(),
                           ProfMean( p2_mov, 41, 50, iz, iz ), m4.sigma(), m4.err() ) << std::endl;
    }

    // 3. inside / outside
    std::cout << "== 3. sigma_rho inside ( |z| < 10 cm ) / outside" << std::endl;
    for ( const char * rname : { "r02", "r04", "r06" } )
    {
        auto * h = dynamic_cast< TH3D * >( f -> Get( Form( "h3_mom_a_all_%s", rname ) ) );
        auto * het = dynamic_cast< TH3D * >( f -> Get( Form( "h3_momet_%s", rname ) ) );
        // all-z relation var( mean raw ) of the 1 % classes
        std::vector< double > mu( 100 );
        std::vector< double > var( 100 );
        for ( int c = 0; c < 100; ++c )
        {
            const Mom m = Get( h, c + 1, c + 1, 1, 24 );
            mu[ c ] = m.raw();
            var[ c ] = m.var();
        }
        auto predict = [ & ]( double x )
        {
            // mu falls with the class index
            for ( int c = 0; c < 92; ++c )
            {
                if ( x <= mu[ c ] && x >= mu[ c + 1 ] )
                {
                    return var[ c + 1 ] + ( var[ c ] - var[ c + 1 ] ) * ( x - mu[ c + 1 ] ) / ( mu[ c ] - mu[ c + 1 ] );
                }
            }
            return ( x > mu[ 0 ] ) ? var[ 0 ] + ( var[ 0 ] - var[ 1 ] ) / ( mu[ 0 ] - mu[ 1 ] ) * ( x - mu[ 0 ] ) : var[ 92 ];
        };
        for ( int c1 : { 0, 20, 40, 60 } )
        {
            const Mom in = Get( h, c1 + 1, c1 + 10, 11, 14 );
            const Mom out = Add( Get( h, c1 + 1, c1 + 10, 1, 10 ), Get( h, c1 + 1, c1 + 10, 15, 24 ) );
            double pred[ 2 ] = { 0., 0. };
            double wsum[ 2 ] = { 0., 0. };
            for ( int c = c1; c < c1 + 10; ++c )
            {
                for ( int iz = 1; iz <= 24; ++iz )
                {
                    const Mom m = Get( h, c + 1, c + 1, iz, iz );
                    const int g = ( iz >= 11 && iz <= 14 ) ? 0 : 1;
                    pred[ g ] += m.n * predict( m.raw() );
                    wsum[ g ] += m.n;
                }
            }
            std::cout << Form( "%s %2d-%2d %%: in %.3f +- %.3f out %.3f +- %.3f ratio %.4f +- %.4f | <raw> in %.2f out %.2f ratio %.4f | predicted from sigma^2(<raw>): ratio %.4f",
                               rname, c1, c1 + 10, in.sigma(), in.err(), out.sigma(), out.err(), in.sigma() / out.sigma(),
                               in.sigma() / out.sigma() * std::hypot( in.err() / in.sigma(), out.err() / out.sigma() ), in.raw(), out.raw(),
                               in.raw() / out.raw(), std::sqrt( ( pred[ 0 ] / wsum[ 0 ] ) / ( pred[ 1 ] / wsum[ 1 ] ) ) ) << std::endl;
        }
        // fixed sum E_T: quantile ranges of the all-z distribution
        auto * hn = het -> ProjectionX( "hn_tmp", 1, 24, 1, 1 );
        const double all = hn -> Integral( 1, 150 );
        for ( const double q : { 0.0, 0.2, 0.4 } )
        {
            int e_hi = 150;
            int e_lo = 1;
            double run = 0.;
            bool have_hi = false;
            for ( int ie = 150; ie >= 1; --ie )
            {
                run += hn -> GetBinContent( ie );
                if ( !have_hi && run >= q * all ) { e_hi = ie; have_hi = true; }
                if ( run >= ( q + 0.1 ) * all ) { e_lo = ie; break; }
            }
            double v[ 2 ] = { 0., 0. };
            double w = 0.;
            double nin = 0.;
            double nout = 0.;
            for ( int ie = e_lo; ie <= e_hi; ++ie )
            {
                const Mom in = Get( het, ie, ie, 11, 14 );
                const Mom out = Add( Get( het, ie, ie, 1, 10 ), Get( het, ie, ie, 15, 24 ) );
                if ( in.n < 50. || out.n < 50. ) { continue; }
                const double wt = in.n + out.n;
                v[ 0 ] += wt * in.var();
                v[ 1 ] += wt * out.var();
                w += wt;
                nin += in.n;
                nout += out.n;
            }
            const double ratio = std::sqrt( v[ 0 ] / v[ 1 ] );
            std::cout << Form( "%s fixed sum E_T, quantile %.0f-%.0f %% ( %.0f-%.0f GeV ): sigma in %.3f out %.3f ratio %.4f +- %.4f",
                               rname, 100. * q, 100. * ( q + 0.1 ), het -> GetXaxis() -> GetBinLowEdge( e_lo ),
                               het -> GetXaxis() -> GetBinUpEdge( e_hi ), std::sqrt( v[ 0 ] / w ), std::sqrt( v[ 1 ] / w ), ratio,
                               ratio * std::sqrt( 0.5 / nin + 0.5 / nout ) ) << std::endl;
        }
        delete hn;
    }

    // 4. bunch classes
    std::cout << "== 4. bunch classes ( all z ): sigma_rho R = 0.4, <raw cone>, <sum E_T moving>, <Q>" << std::endl;
    for ( int ib = 0; ib < 3; ++ib )
    {
        auto * h = dynamic_cast< TH3D * >( f -> Get( Form( "h3_mom_%s_all_r04", bname[ ib ] ) ) );
        auto * pm = dynamic_cast< TProfile2D * >( f -> Get( Form( "p2_etmov3_b%s", bname[ ib ] ) ) );
        auto * pq = dynamic_cast< TProfile2D * >( f -> Get( Form( "p2_qemu_b%s", bname[ ib ] ) ) );
        for ( int c1 : { 0, 20, 40 } )
        {
            const Mom m = Get( h, c1 + 1, c1 + 10, 1, 24 );
            const Mom mi = Get( h, c1 + 1, c1 + 10, 11, 14 );
            std::cout << Form( "bunch %d %2d-%2d %%: sigma %.3f +- %.3f raw %.2f sumET %.1f Q %.1f | |z|<10: sigma %.3f +- %.3f sumET %.1f",
                               ib, c1, c1 + 10, m.sigma(), m.err(), m.raw(), ProfMean( pm, c1 + 1, c1 + 10, 1, 24 ),
                               ProfMean( pq, c1 + 1, c1 + 10, 1, 24 ), mi.sigma(), mi.err(), ProfMean( pm, c1 + 1, c1 + 10, 11, 14 ) ) << std::endl;
        }
    }

    // 5. masks
    std::cout << "== 5. masks" << std::endl;
    for ( int L = 0; L < 3; ++L )
    {
        auto * p = dynamic_cast< TProfile2D * >( f -> Get( Form( "p2_good_%d", L ) ) );
        double sum = 0.;
        int ndead = 0;
        for ( int ix = 1; ix <= 24; ++ix )
        {
            for ( int iy = 1; iy <= 64; ++iy )
            {
                const double g = p -> GetBinContent( ix, iy );
                sum += g;
                if ( g < 0.01 ) { ++ndead; }
            }
        }
        std::cout << "layer " << L << " mean good fraction " << sum / ( 24. * 64. ) << " towers never good " << ndead << " of 1536" << std::endl;
    }
    for ( const char * rname : { "r02", "r04", "r06" } )
    {
        auto * ha = dynamic_cast< TH3D * >( f -> Get( Form( "h3_mom_a_all_%s", rname ) ) );
        auto * hc = dynamic_cast< TH3D * >( f -> Get( Form( "h3_mom_a_clean_%s", rname ) ) );
        auto * hm = dynamic_cast< TH3D * >( f -> Get( Form( "h3_mom_a_masked_%s", rname ) ) );
        for ( int c1 : { 0, 40 } )
        {
            const Mom a = Get( ha, c1 + 1, c1 + 10, 1, 24 );
            const Mom c = Get( hc, c1 + 1, c1 + 10, 1, 24 );
            const Mom m = Get( hm, c1 + 1, c1 + 10, 1, 24 );
            double nbad = 0.;
            double ntow = 0.;
            for ( int ix = c1 + 1; ix <= c1 + 10; ++ix )
            {
                for ( int iy = 1; iy <= 24; ++iy )
                {
                    nbad += hm -> GetBinContent( ix, iy, 8 );
                    ntow += hm -> GetBinContent( ix, iy, 9 );
                }
            }
            std::cout << Form( "%s %2d-%2d %%: masked cones %.3f ( masked tower fraction in them %.4f ) sigma all %.3f clean %.3f +- %.3f masked %.3f +- %.3f clean/all %.4f | mean d clean %.3f masked %.3f | raw clean %.2f masked %.2f ratio %.4f",
                               rname, c1, c1 + 10, m.n / a.n, ( ntow > 0. ) ? nbad / ntow : 0., a.sigma(), c.sigma(), c.err(), m.sigma(), m.err(),
                               ( a.sigma() > 0. ) ? c.sigma() / a.sigma() : 0., c.mean(), m.mean(), c.raw(), m.raw(),
                               ( c.raw() > 0. ) ? m.raw() / c.raw() : 0. ) << std::endl;
        }
    }
    for ( const char * det : { "em", "hc" } )
    {
        auto * h = dynamic_cast< TH3D * >( f -> Get( Form( "h3_mombad_%s", det ) ) );
        for ( int ic : { 1, 5 } )
        {
            std::cout << "sigma against masked fraction ( " << det << ", " << ( ic - 1 ) * 10 << "-" << ic * 10 << " % ):";
            for ( int ifr = 1; ifr <= 25; ++ifr )
            {
                const Mom m = Get( h, ic, ic, ifr, ifr );
                if ( m.n < 2000. ) { continue; }
                std::cout << Form( "  f %.2f n %.0f s %.3f+-%.3f raw %.2f", h -> GetYaxis() -> GetBinLowEdge( ifr ), m.n, m.sigma(), m.err(), m.raw() );
            }
            std::cout << std::endl;
        }
    }

    // 6. offline smooth vertex scale
    std::cout << "== 6. smooth vertex scale ( 2 cm ) from the upper 5 % quantile of the charge above q_min" << std::endl;
    const double q_min = 150.;
    const int nzb = 60;
    double scale[ 3 ][ 60 ];
    auto quantile = [ & ]( int ib, int z1, int z2, double qlow )
    {
        // charge above which lie 5 % of the events with charge above qlow ( linear inside the 10-unit bins )
        auto * h = h3_q -> ProjectionX( "hq_tmp", z1, z2, ib + 1, ib + 1 );
        const double total = h -> Integral( h -> FindBin( qlow ), 300 );
        double run = 0.;
        double result = 0.;
        for ( int iq = 300; iq >= 1; --iq )
        {
            const double c = h -> GetBinContent( iq );
            if ( run + c >= 0.05 * total )
            {
                result = h -> GetXaxis() -> GetBinUpEdge( iq ) - 10. * ( 0.05 * total - run ) / std::max( c, 1e-9 );
                break;
            }
            run += c;
        }
        delete h;
        return result;
    };
    const double q_ref = quantile( 0, 61, 62, q_min );
    for ( int ib = 0; ib < 3; ++ib )
    {
        std::cout << "bunch " << ib << " scale ( z, s ):";
        for ( int iz = 0; iz < nzb; ++iz )
        {
            double s = 1.;
            for ( int it = 0; it < 3; ++it ) { s = q_ref / std::max( 1., quantile( ib, 2 * iz + 1, 2 * iz + 2, q_min / s ) ); }
            scale[ ib ][ iz ] = s;
            std::cout << Form( " %d:%.3f", -60 + 2 * iz, s );
        }
        std::cout << std::endl;
    }
    // class threshold on the scaled charge with the pooled 0-10 % fraction of the official classes
    TH3D * h3_momq[ 3 ];
    for ( int ib = 0; ib < 3; ++ib ) { h3_momq[ ib ] = dynamic_cast< TH3D * >( f -> Get( Form( "h3_momq_b%d", ib ) ) ); }
    const double n_official = Get( h3_mom, 1, 10, 1, 24 ).n;
    auto above = [ & ]( double threshold, std::vector< Mom > & per_z )
    {
        // moments of the cones of events with scaled charge above the threshold, per 2 cm z bin ( fractional edge bin )
        per_z.assign( nzb, Mom() );
        double n = 0.;
        for ( int ib = 0; ib < 3; ++ib )
        {
            for ( int iz = 0; iz < nzb; ++iz )
            {
                const double t = threshold / scale[ ib ][ iz ];
                for ( int iq = 1; iq <= 300; ++iq )
                {
                    const double lo = h3_momq[ ib ] -> GetXaxis() -> GetBinLowEdge( iq );
                    double frac = ( lo + 10. - t ) / 10.;
                    if ( frac <= 0. ) { continue; }
                    if ( frac > 1. ) { frac = 1.; }
                    Mom m = Get( h3_momq[ ib ], iq, iq, iz + 1, iz + 1 );
                    m.n *= frac; m.s1 *= frac; m.s2 *= frac; m.r1 *= frac; m.r2 *= frac;
                    per_z[ iz ] = Add( per_z[ iz ], m );
                    n += m.n;
                }
            }
        }
        return n;
    };
    std::vector< Mom > per_z;
    double t_lo = 500.;
    double t_hi = 2500.;
    for ( int it = 0; it < 40; ++it )
    {
        const double t = 0.5 * ( t_lo + t_hi );
        if ( above( t, per_z ) > n_official ) { t_lo = t; } else { t_hi = t; }
    }
    const double n_new = above( 0.5 * ( t_lo + t_hi ), per_z );
    std::cout << "threshold " << 0.5 * ( t_lo + t_hi ) << " cones " << n_new << " ( official 0-10 %: " << n_official << " )" << std::endl;
    Mom in_new;
    Mom out_new;
    std::cout << "rescaled 0-10 % against z ( 10 cm ): z, N / official N, sigma new, sigma official" << std::endl;
    for ( int ig = 0; ig < 12; ++ig )
    {
        Mom m;
        for ( int iz = 5 * ig; iz < 5 * ig + 5; ++iz )
        {
            m = Add( m, per_z[ iz ] );
            if ( iz >= 25 && iz < 35 ) { in_new = Add( in_new, per_z[ iz ] ); } else { out_new = Add( out_new, per_z[ iz ] ); }
        }
        const Mom o = Get( h3_mom, 1, 10, 2 * ig + 1, 2 * ig + 2 );
        std::cout << Form( "z %4d %4d  %.3f  %.3f +- %.3f  %.3f  raw %.2f ( official %.2f )", -60 + 10 * ig, -50 + 10 * ig, m.n / o.n, m.sigma(), m.err(), o.sigma(),
                           m.raw(), o.raw() ) << std::endl;
    }
    std::cout << Form( "rescaled 0-10 %%: sigma in %.3f +- %.3f out %.3f +- %.3f ratio %.4f ; raw in %.2f out %.2f", in_new.sigma(), in_new.err(),
                       out_new.sigma(), out_new.err(), in_new.sigma() / out_new.sigma(), in_new.raw(), out_new.raw() ) << std::endl;
    return 0;
}

#endif
