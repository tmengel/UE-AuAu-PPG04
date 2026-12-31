// PPG04ClassNumbers.C
// Numbers quoted in the text from merged PPG04Hists files: events, events per percentile, widths of the 10 % classes
// ( all radii, all subtraction sets ), statistical error and neighbor scatter of the 1 % widths, |z| < 10 cm over
// |z| < 60 cm, skewness and kappa4 / kappa3 of the 10 % classes ( mean over percentiles, events as weights ).
// Input: merged file, set names. Output: lines starting with NUM.
#ifndef _PPG04_CLASS_NUMBERS_C_
#define _PPG04_CLASS_NUMBERS_C_

#include <TFile.h>
#include <TH1.h>
#include <TH2.h>
#include <TString.h>

#include <cmath>
#include <iostream>
#include <string>
#include <vector>

int PPG04ClassNumbers( const std::string & infile = "hists.root", const std::string & tag = "auau" )
{
    auto * f = TFile::Open( infile.c_str() );
    if ( !f || f -> IsZombie() ) { return 1; }
    auto * hc = dynamic_cast< TH1 * >( f -> Get( "z60/h_cent" ) );
    if ( hc )
    {
        double lo = 1e12;
        double hi = 0;
        for ( int c = 1; c <= 80; ++c ) { lo = std::min( lo, hc -> GetBinContent( c ) ); hi = std::max( hi, hc -> GetBinContent( c ) ); }
        std::cout << "NUM " << tag << Form( " events all %.0f, 0-80 %.0f, per percentile %.0f - %.0f", hc -> Integral( 0, hc -> GetNbinsX() + 1 ), hc -> Integral( 1, 80 ), lo, hi ) << std::endl;
    }
    for ( const std::string set : { "rho", "rhonf", "sub1", "sub1fl", "mult", "raw" } )
    {
        for ( const int r : { 2, 3, 4, 5, 6 } )
        {
            auto * h2 = dynamic_cast< TH2 * >( f -> Get( Form( "z60/h2_rc_%s_r%02d", set.c_str(), r ) ) );
            if ( !h2 ) { continue; }
            std::cout << "NUM " << tag << " " << set << " R" << r << " sigma10:";
            for ( int c = 0; c < 8; ++c )
            {
                auto * h = h2 -> ProjectionY( "h_num", 10 * c + 1, 10 * c + 10 );
                std::cout << Form( " %.3f", h -> GetStdDev() );
                delete h;
            }
            std::cout << std::endl;
            if ( set != "rho" ) { continue; }
            auto * hz = dynamic_cast< TH2 * >( f -> Get( Form( "z10/h2_rc_%s_r%02d", set.c_str(), r ) ) );
            std::vector< double > s;
            double emin = 1e9;
            double emax = 0;
            double zmin = 1e9;
            double zmax = 0;
            for ( int c = 0; c < 80; ++c )
            {
                auto * h = h2 -> ProjectionY( "h_num", c + 1, c + 1 );
                s.push_back( h -> GetStdDev() );
                emin = std::min( emin, h -> GetStdDevError() / h -> GetStdDev() );
                emax = std::max( emax, h -> GetStdDevError() / h -> GetStdDev() );
                delete h;
                if ( hz )
                {
                    auto * hh = hz -> ProjectionY( "h_numz", c + 1, c + 1 );
                    zmin = std::min( zmin, hh -> GetStdDev() / s.back() );
                    zmax = std::max( zmax, hh -> GetStdDev() / s.back() );
                    delete hh;
                }
            }
            double scatter = 0;
            for ( int c = 1; c < 79; ++c ) { scatter += std::pow( s[ c ] / ( 0.5 * ( s[ c - 1 ] + s[ c + 1 ] ) ) - 1., 2 ); }
            std::cout << "NUM " << tag << " R" << r << Form( " stat %.2f - %.2f %%, neighbor scatter %.2f %%, z10/z60 %.4f - %.4f",
                                                             100 * emin, 100 * emax, 100 * std::sqrt( scatter / 78 ), zmin, zmax ) << std::endl;
        }
    }
    f -> Close();
    return 0;
}

#endif  // _PPG04_CLASS_NUMBERS_C_
