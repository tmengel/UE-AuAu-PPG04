// Compares every histogram of file a with the histogram of the same name in file b, bin by bin.
// Inputs: two ROOT files (regenerated, stored). Output: one line per histogram on stdout:
// entries of both, integral of both, largest absolute bin difference, and the verdict
// (EXACT = all bin contents and errors equal; DIFF otherwise; MISSING = not in b).
// TProfile and TGraph objects are compared through their point values.
#ifndef _COMPARE_FILES_C_
#define _COMPARE_FILES_C_

#include <TClass.h>
#include <TFile.h>
#include <TGraph.h>
#include <TH1.h>
#include <TKey.h>

#include <cmath>
#include <iostream>
#include <string>

int compare_files( const std::string & file_a, const std::string & file_b, const int verbose = 1 )
{
    TH1::AddDirectory( false );
    auto * fa = TFile::Open( file_a.c_str(), "READ" );
    auto * fb = TFile::Open( file_b.c_str(), "READ" );
    if( !fa || fa -> IsZombie() || !fb || fb -> IsZombie() )
    {
        std::cout << "cannot open input" << std::endl;
        return 1;
    }
    int n_exact = 0, n_diff = 0, n_missing = 0;
    TIter next( fa -> GetListOfKeys() );
    while( auto * key = static_cast< TKey * >( next() ) )
    {
        auto * cl = TClass::GetClass( key -> GetClassName() );
        if( !cl )
        {
            continue;
        }
        const std::string name = key -> GetName();
        if( cl -> InheritsFrom( "TH1" ) )
        {
            auto * ha = static_cast< TH1 * >( key -> ReadObj() );
            auto * hb = dynamic_cast< TH1 * >( fb -> Get( name.c_str() ) );
            if( !hb )
            {
                n_missing++;
                if( verbose ) std::cout << "MISSING " << name << std::endl;
                continue;
            }
            double maxd = 0, maxe = 0;
            const bool same_n = ha -> GetNcells() == hb -> GetNcells();
            if( same_n )
            {
                for( int i = 0; i < ha -> GetNcells(); ++i )
                {
                    maxd = std::max( maxd, std::fabs( ha -> GetBinContent( i ) - hb -> GetBinContent( i ) ) );
                    maxe = std::max( maxe, std::fabs( ha -> GetBinError( i ) - hb -> GetBinError( i ) ) );
                }
            }
            const bool exact = same_n && maxd == 0 && maxe == 0;
            ( exact ? n_exact : n_diff )++;
            if( verbose > 1 || ( verbose && !exact ) )
            {
                std::cout << ( exact ? "EXACT " : "DIFF  " ) << name << " cells " << ha -> GetNcells() << " / " << hb -> GetNcells()
                          << " entries " << ha -> GetEntries() << " / " << hb -> GetEntries()
                          << " sum " << ha -> GetSumOfWeights() << " / " << hb -> GetSumOfWeights()
                          << " max|dc| " << maxd << " max|de| " << maxe << std::endl;
            }
        }
        else if( cl -> InheritsFrom( "TGraph" ) )
        {
            auto * ga = static_cast< TGraph * >( key -> ReadObj() );
            auto * gb = dynamic_cast< TGraph * >( fb -> Get( name.c_str() ) );
            if( !gb )
            {
                n_missing++;
                if( verbose ) std::cout << "MISSING " << name << std::endl;
                continue;
            }
            double maxd = 0;
            const bool same_n = ga -> GetN() == gb -> GetN();
            if( same_n )
            {
                for( int i = 0; i < ga -> GetN(); ++i )
                {
                    maxd = std::max( maxd, std::fabs( ga -> GetY()[ i ] - gb -> GetY()[ i ] ) );
                    maxd = std::max( maxd, std::fabs( ga -> GetX()[ i ] - gb -> GetX()[ i ] ) );
                }
            }
            const bool exact = same_n && maxd == 0;
            ( exact ? n_exact : n_diff )++;
            if( verbose > 1 || ( verbose && !exact ) )
            {
                std::cout << ( exact ? "EXACT " : "DIFF  " ) << name << " (graph) n " << ga -> GetN() << " / " << gb -> GetN() << " max|d| " << maxd << std::endl;
            }
        }
    }
    std::cout << "SUMMARY " << file_a << " vs " << file_b << ": exact " << n_exact << ", different " << n_diff << ", missing in second " << n_missing << std::endl;
    return 0;
}

#endif
