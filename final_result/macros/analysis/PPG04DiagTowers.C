// PPG04DiagTowers.C
// Diagnostics from merged histogram files ( PPG04Hists output, directories z60 and z10 ):
//   mode "tow": per layer and centrality class, tower mean and variance ( p_tow_raw_<layer>, option S ),
//               width of the negative side of the tower E_T distribution ( h2_tow_raw_<layer>; second moment of
//               E_T < 0, equal to sigma^2 of a symmetric noise distribution ), fraction below zero and above 0.5 GeV.
//   mode "z"  : z-vertex distribution ( fractions in |z| < 10 cm ), cone width ( rho set ) for |z| < 10 cm and
//               10 < |z| < 60 cm ( z60 minus z10 ).
// Input: one merged histogram file. Output: text rows on stdout ( "TOW ..." , "Z ..." ).
#ifndef _PPG04_DIAG_TOWERS_C_
#define _PPG04_DIAG_TOWERS_C_

#include <TFile.h>
#include <TH1.h>
#include <TH2.h>
#include <TProfile.h>

#include <cmath>
#include <iostream>
#include <string>
#include <vector>

int PPG04DiagTowers( const std::string & infile = "in.root",
                     const std::string & label  = "x",
                     const std::string & mode   = "tow" )
{
    auto * f = TFile::Open( infile.c_str() );
    if ( !f || f -> IsZombie() )
    {
        return 1;
    }
    const std::vector< std::pair< int, int > > classes { { 0, 10 }, { 20, 30 }, { 40, 50 }, { 60, 70 }, { 80, 100 } };
    if ( mode == "tow" )
    {
        for ( const std::string layer : { "em", "ih", "oh" } )
        {
            auto * h2 = dynamic_cast< TH2 * >( f -> Get( ( "z60/h2_tow_raw_" + layer ).c_str() ) );
            auto * p = dynamic_cast< TProfile * >( f -> Get( ( "z60/p_tow_raw_" + layer ).c_str() ) );
            if ( !h2 || !p )
            {
                std::cout << "missing " << layer << std::endl;
                continue;
            }
            for ( const auto & c : classes )
            {
                // exact mean and variance from the profile ( merge the 1 % bins )
                double sw = 0, swy = 0, swy2 = 0;
                for ( int b = c.first + 1; b <= c.second; b++ )
                {
                    const double w = p -> GetBinEntries( b );
                    const double m = p -> GetBinContent( b );
                    const double r = p -> GetBinError( b ); // option S: RMS
                    sw += w; swy += w * m; swy2 += w * ( r * r + m * m );
                }
                const double mean = sw > 0 ? swy / sw : 0;
                const double var = sw > 0 ? swy2 / sw - mean * mean : 0;
                auto * py = h2 -> ProjectionY( "py", c.first + 1, c.second );
                double n = 0, nneg = 0, s2neg = 0, nhi = 0, s2core = 0, ncore = 0;
                for ( int b = 1; b <= py -> GetNbinsX(); b++ )
                {
                    const double x = py -> GetBinCenter( b );
                    const double w = py -> GetBinContent( b );
                    n += w;
                    if ( x < 0 ) { nneg += w; s2neg += w * x * x; }
                    if ( x > 0.5 ) { nhi += w; }
                    if ( std::abs( x ) < 0.5 ) { ncore += w; s2core += w * x * x; }
                }
                const double sneg = nneg > 0 ? std::sqrt( s2neg / nneg ) : 0;
                std::cout << "TOW " << label << " " << layer << " " << c.first << "-" << c.second << " mean " << mean << " var " << var
                          << " rms " << std::sqrt( std::max( 0., var ) ) << " sigma_neg " << sneg << " f_neg " << ( n > 0 ? nneg / n : 0 )
                          << " f>0.5 " << ( n > 0 ? nhi / n : 0 ) << " var-sneg2 " << var - sneg * sneg << " towers " << sw << std::endl;
                delete py;
            }
        }
        for ( const std::string layer : { "em", "ih", "oh" } )
        {
            auto * pn = dynamic_cast< TProfile * >( f -> Get( ( "z60/p_rc_ntow_r04_" + layer ).c_str() ) );
            if ( pn ) { std::cout << "NTOW " << label << " " << layer << " r04 " << pn -> GetMean( 2 ) << " bin1 " << pn -> GetBinContent( 5 ) << std::endl; }
        }
    }
    else
    {
        auto * hz = dynamic_cast< TH1 * >( f -> Get( "z60/h_zvtx" ) );
        if ( hz )
        {
            const double all = hz -> Integral( hz -> FindBin( -59.99 ), hz -> FindBin( 59.99 ) );
            std::cout << "Z " << label << " events " << all << " mean " << hz -> GetMean() << " rms " << hz -> GetRMS();
            for ( const double zc : { 10., 13.3, 20., 30. } )
            {
                std::cout << " f(|z|<" << zc << ") " << hz -> Integral( hz -> FindBin( -zc + 0.01 ), hz -> FindBin( zc - 0.01 ) ) / all;
            }
            std::cout << std::endl << "ZSHAPE " << label;
            for ( int z = -60; z < 60; z += 5 )
            {
                std::cout << " " << z << ":" << hz -> Integral( hz -> FindBin( z + 0.01 ), hz -> FindBin( z + 4.99 ) ) / all;
            }
            std::cout << std::endl;
        }
        for ( const std::string r : { "r02", "r04", "r06" } )
        {
            auto * a = dynamic_cast< TH2 * >( f -> Get( ( "z60/h2_rc_rho_" + r ).c_str() ) );
            auto * b = dynamic_cast< TH2 * >( f -> Get( ( "z10/h2_rc_rho_" + r ).c_str() ) );
            if ( !a || !b ) { continue; }
            auto * d = dynamic_cast< TH2 * >( a -> Clone( "d" ) );
            d -> Add( b, -1. );
            for ( const auto & c : classes )
            {
                auto * p10 = b -> ProjectionY( "p10", c.first + 1, c.second );
                auto * pout = d -> ProjectionY( "pout", c.first + 1, c.second );
                std::cout << "ZSIG " << label << " " << r << " " << c.first << "-" << c.second << " |z|<10: mean " << p10 -> GetMean() << " sigma " << p10 -> GetRMS() << " +- " << p10 -> GetRMSError()
                          << "  10<|z|<60: mean " << pout -> GetMean() << " sigma " << pout -> GetRMS() << " +- " << pout -> GetRMSError()
                          << "  ratio " << ( pout -> GetRMS() > 0 ? p10 -> GetRMS() / pout -> GetRMS() : 0 ) << " n " << p10 -> GetEntries() << " " << pout -> GetEntries() << std::endl;
                delete p10; delete pout;
            }
            delete d;
        }
    }
    f -> Close();
    return 0;
}

#endif
