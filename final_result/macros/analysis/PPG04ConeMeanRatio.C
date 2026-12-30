// PPG04ConeMeanRatio.C
//
// Purpose: mean raw random-cone sum E_T of HIJING relative to data per 10 % class, before and after the layer scaling
//          of the simulation towers (cone-energy deficit of HIJING).
// Inputs:  merged histogram files in the corrected class convention (after PPG04CentShift.C): data (hists_v002),
//          simulation without tower scaling (hists_v003), simulation with scaled towers (hists_v007_scaled).
// Output:  text table on stdout. Means are taken inside the histogram range of z60/h2_rc_raw_r0X.

#ifndef _PPG04_CONE_MEAN_RATIO_C_
#define _PPG04_CONE_MEAN_RATIO_C_

#include <TFile.h>
#include <TH1.h>
#include <TH2.h>

#include <cmath>
#include <iomanip>
#include <iostream>
#include <string>

namespace ConeMeanRatio
{
    // mean and its error of the cone sum E_T in class c (10 % wide) for radius index r (2..6)
    inline bool Mean( TFile * f, int r, int c, double & mean, double & err )
    {
        auto * h2 = dynamic_cast< TH2 * >( f -> Get( Form( "z60/h2_rc_raw_r0%d", r ) ) );
        if( !h2 )
        {
            return false;
        }
        auto * h = h2 -> ProjectionY( Form( "h_tmp_%p_%d_%d", static_cast< void * >( f ), r, c ), 10 * c + 1,
                                      10 * c + 10 );
        mean = h -> GetMean();
        err = h -> GetMeanError();
        delete h;
        return true;
    }
}

int PPG04ConeMeanRatio( const std::string & data = "data.root",
                        const std::string & sim_raw = "sim.root",
                        const std::string & sim_scaled = "sim_scaled.root",
                        const std::string & label = "" )
{
    auto * f_data = TFile::Open( data.c_str(), "READ" );
    auto * f_raw = TFile::Open( sim_raw.c_str(), "READ" );
    auto * f_scaled = TFile::Open( sim_scaled.c_str(), "READ" );
    if( !f_data || f_data -> IsZombie() || !f_raw || f_raw -> IsZombie() || !f_scaled || f_scaled -> IsZombie() )
    {
        std::cout << "PPG04ConeMeanRatio - cannot open an input" << std::endl;
        return 1;
    }

    std::cout << "PPG04ConeMeanRatio - " << label << ": mean raw cone sum E_T, classes 0-10 ... 70-80 %" << std::endl;
    std::cout << std::fixed << std::setprecision( 3 );
    for( int r = 2; r <= 6; r += 2 )
    {
        double md[ 8 ], ed[ 8 ], mr[ 8 ], er[ 8 ], ms[ 8 ], es[ 8 ];
        for( int c = 0; c < 8; ++c )
        {
            if( !ConeMeanRatio::Mean( f_data, r, c, md[ c ], ed[ c ] ) ||
                !ConeMeanRatio::Mean( f_raw, r, c, mr[ c ], er[ c ] ) ||
                !ConeMeanRatio::Mean( f_scaled, r, c, ms[ c ], es[ c ] ) )
            {
                std::cout << "PPG04ConeMeanRatio - missing z60/h2_rc_raw_r0" << r << std::endl;
                return 1;
            }
        }
        std::cout << "R = 0." << r << " data mean [GeV]  :";
        for( int c = 0; c < 8; ++c )
        {
            std::cout << " " << std::setw( 7 ) << md[ c ];
        }
        std::cout << std::endl << "        HIJING / data    :";
        for( int c = 0; c < 8; ++c )
        {
            std::cout << " " << std::setw( 7 ) << mr[ c ] / md[ c ];
        }
        std::cout << std::endl << "        scaled / data    :";
        for( int c = 0; c < 8; ++c )
        {
            std::cout << " " << std::setw( 7 ) << ms[ c ] / md[ c ];
        }
        std::cout << std::endl << "        stat. of scaled  :";
        for( int c = 0; c < 8; ++c )
        {
            const double ratio = ms[ c ] / md[ c ];
            std::cout << " " << std::setw( 7 )
                      << ratio * std::sqrt( std::pow( es[ c ] / ms[ c ], 2 ) + std::pow( ed[ c ] / md[ c ], 2 ) );
        }
        std::cout << std::endl;
    }
    std::cout << "PPG04ConeMeanRatio - OK" << std::endl;
    return 0;
}

#endif
