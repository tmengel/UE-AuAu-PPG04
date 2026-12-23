// PPG04Syst.C
// Variations of the random-cone width sigma( delta E_T ) from the merged histogram files, as input to the
// systematic uncertainties. For each radius and 10 % centrality class it prints the nominal width
// ( directory z60, all cones ) and the relative change [%] for:
//   z10      |z| < 10 cm instead of |z| < 60 cm
//   clean    only cones without a masked tower
//   c+1/c-1  centrality class edges moved by +1 / -1 percentile
//   runs     largest deviation of a single run from the merged result ( per-run files, optional )
//   stat     statistical uncertainty of the width
// Input: merged file, tower set, comma-separated list of per-run files. Output: table on stdout
// ( lines starting with ROW ), one block per radius.
#ifndef _PPG04_SYST_C_
#define _PPG04_SYST_C_

#include <TFile.h>
#include <TH1.h>
#include <TH2.h>

#include <cmath>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

namespace PPG04SystUtils
{
    // standard deviation of the y projection for x bins [ first, last ] ( 1-based ); error optional
    double Width( TFile * f, const std::string & name, const int first, const int last, double * err = nullptr )
    {
        auto * h2 = dynamic_cast< TH2 * >( f -> Get( name.c_str() ) );
        if ( !h2 ) { return -1; }
        auto * h = h2 -> ProjectionY( "h_syst_tmp", first, last );
        const double sigma = h -> GetStdDev();
        if ( err ) { *err = h -> GetStdDevError(); }
        delete h;
        return sigma;
    }
}

int PPG04Syst( const std::string & infile = "auau_data.root",
               const std::string & set = "sub1",
               const std::string & runfiles = "" )
{
    auto * f = TFile::Open( infile.c_str() );
    if ( !f || f -> IsZombie() )
    {
        std::cout << "PPG04Syst - cannot open " << infile << std::endl;
        return 1;
    }
    std::vector< TFile * > runs;
    std::stringstream ss( runfiles );
    std::string item;
    while ( std::getline( ss, item, ',' ) )
    {
        auto * fr = TFile::Open( item.c_str() );
        if ( fr && !fr -> IsZombie() ) { runs.push_back( fr ); }
    }

    std::cout << "PPG04Syst - " << infile << " set " << set << " runs " << runs.size() << std::endl;
    std::cout << "# R cent sigma[GeV] stat[%] z10[%] clean[%] c+1[%] c-1[%] runmax[%] runs..." << std::endl;
    std::cout << std::fixed << std::setprecision( 2 );
    for ( int r = 2; r <= 6; ++r )
    {
        const std::string tag = set + "_r0" + std::to_string( r );
        for ( int c = 0; c < 80; c += 10 )
        {
            double err = 0;
            const double nom = PPG04SystUtils::Width( f, "z60/h2_rc_" + tag, c + 1, c + 10, &err );
            if ( nom <= 0 ) { continue; }
            const double z10 = PPG04SystUtils::Width( f, "z10/h2_rc_" + tag, c + 1, c + 10 );
            const double clean = PPG04SystUtils::Width( f, "z60/h2_rcclean_" + tag, c + 1, c + 10 );
            const double cup = PPG04SystUtils::Width( f, "z60/h2_rc_" + tag, c + 2, c + 11 );
            const double cdn = ( c > 0 ) ? PPG04SystUtils::Width( f, "z60/h2_rc_" + tag, c, c + 9 ) : -1;
            std::cout << "ROW 0." << r << " " << c << "-" << c + 10 << " " << std::setprecision( 3 ) << nom
                      << std::setprecision( 2 ) << " " << 100 * err / nom
                      << " " << 100 * ( z10 / nom - 1 ) << " " << 100 * ( clean / nom - 1 )
                      << " " << 100 * ( cup / nom - 1 );
            if ( cdn > 0 ) { std::cout << " " << 100 * ( cdn / nom - 1 ); }
            else { std::cout << " -"; }
            double run_max = 0;
            std::stringstream run_text;
            run_text << std::fixed << std::setprecision( 2 );
            for ( auto * fr : runs )
            {
                const double w = PPG04SystUtils::Width( fr, "z60/h2_rc_" + tag, c + 1, c + 10 );
                const double d = 100 * ( w / nom - 1 );
                if ( std::fabs( d ) > std::fabs( run_max ) ) { run_max = d; }
                run_text << " " << d;
            }
            std::cout << " " << run_max << run_text.str() << std::endl;
        }
    }
    std::cout << "PPG04Syst - OK" << std::endl;
    return 0;
}

#endif
