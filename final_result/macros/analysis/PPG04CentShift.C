// PPG04CentShift.C
//
// Purpose: correct the centrality axis of merged histogram files. CentralityReco stores cent_bin = 1 ... 100
// ( 1 = 0-1 % ), while PPG04Hists*.C, PPG04Thresh.C, PPG04SystTree.C, PPG04JetCone.C and PPG04WeightInput*.C
// filled the axis at cent_bin + 0.5: every class was one percentile too peripheral ( "0-10 %" was 0-9 % plus
// nothing in the first bin ) and events with cent_bin = 100 were dropped ( found 2026-12-29 ).
// All of those histograms have 1 % bins, so the fix is a shift of the contents by one bin toward central,
// done here on the merged files without a new tree pass. The last percentile ( 99-100 % ) stays empty.
//
// Input:  merged histogram file ( any directory depth ).
// Output: new file with the same objects; every TH1 / TH2 / TProfile whose x axis is "Centrality [%]" with
//         100 bins on 0-100 is shifted, everything else is copied unchanged. The input is never modified.
//
// Passes that bin in centrality classes at fill time ( PPG04Corr, PPG04Probe*, PPG04LayerCov,
// PPG04TruthRecoMap_v2 ) cannot be fixed this way and need a new pass.
//
// Run: root -l -b -q 'macros/analysis/PPG04CentShift.C("in.root","out.root")'

#ifndef _PPG04_CENT_SHIFT_C_
#define _PPG04_CENT_SHIFT_C_

#include <TDirectory.h>
#include <TFile.h>
#include <TH1.h>
#include <TKey.h>
#include <TProfile.h>

#include <cmath>
#include <iostream>
#include <string>

namespace CentShift
{
    bool is_cent_axis( const TH1 * h )
    {
        const auto * a = h -> GetXaxis();
        return std::string( a -> GetTitle() ).find( "Centrality" ) == 0 && a -> GetNbins() == 100
               && std::fabs( a -> GetXmin() ) < 1e-6 && std::fabs( a -> GetXmax() - 100. ) < 1e-6;
    }

    // returns the content that was in the first centrality bin and the underflow ( must be zero )
    double shift( TH1 * h )
    {
        const int nx = h -> GetNbinsX();
        const int ny = ( h -> GetDimension() > 1 ) ? h -> GetNbinsY() : -1;
        const double entries = h -> GetEntries();
        double lost = 0;
        auto * p = dynamic_cast< TProfile * >( h );
        for ( int iy = 0; iy <= ny + 1; ++iy )
        {
            for ( int ix = 0; ix <= nx + 1; ++ix )
            {
                const int to = ( ny < 0 ) ? ix : h -> GetBin( ix, iy );
                const bool last = ( ix == nx + 1 );
                const int from = last ? -1 : ( ( ny < 0 ) ? ix + 1 : h -> GetBin( ix + 1, iy ) );
                if ( ix == 0 )
                {
                    lost += std::fabs( p ? p -> GetBinEntries( to ) : h -> GetBinContent( to ) );
                    lost += std::fabs( p ? p -> GetBinEntries( from ) : h -> GetBinContent( from ) );
                }
                if ( p )
                {
                    p -> GetArray()[ to ] = last ? 0. : p -> GetArray()[ from ];
                    p -> GetSumw2() -> GetArray()[ to ] = last ? 0. : p -> GetSumw2() -> GetArray()[ from ];
                    p -> SetBinEntries( to, last ? 0. : p -> GetBinEntries( from ) );
                    if ( p -> GetBinSumw2() -> GetSize() > 0 )
                    {
                        p -> GetBinSumw2() -> GetArray()[ to ] = last ? 0. : p -> GetBinSumw2() -> GetArray()[ from ];
                    }
                }
                else
                {
                    const double c = last ? 0. : h -> GetBinContent( from );
                    const double e2 = ( last || h -> GetSumw2N() == 0 ) ? 0. : h -> GetSumw2() -> GetArray()[ from ];
                    h -> SetBinContent( to, c );
                    if ( h -> GetSumw2N() > 0 ) { h -> GetSumw2() -> GetArray()[ to ] = e2; }
                }
            }
        }
        h -> ResetStats();
        h -> SetEntries( entries );
        return lost;
    }

    void walk( TDirectory * in, TDirectory * out, int & n_shift, int & n_copy, double & lost )
    {
        for ( auto * o : *in -> GetListOfKeys() )
        {
            auto * key = static_cast< TKey * >( o );
            auto * obj = key -> ReadObj();
            if ( auto * dir = dynamic_cast< TDirectory * >( obj ) )
            {
                walk( dir, out -> mkdir( dir -> GetName() ), n_shift, n_copy, lost );
                continue;
            }
            auto * h = dynamic_cast< TH1 * >( obj );
            if ( h && h -> GetDimension() <= 2 && is_cent_axis( h ) )
            {
                lost += shift( h );
                ++n_shift;
            }
            else
            {
                if ( h && is_cent_axis( h ) ) { std::cout << "WARNING: not shifted ( dimension ): " << h -> GetName() << std::endl; }
                ++n_copy;
            }
            out -> cd();
            obj -> Write( key -> GetName() );
            delete obj;
        }
    }
}

int PPG04CentShift( const std::string & infile = "in.root",
                    const std::string & outfile = "out.root" )
{
    auto * fin = TFile::Open( infile.c_str(), "READ" );
    if ( !fin || fin -> IsZombie() )
    {
        std::cout << "PPG04CentShift - cannot open " << infile << std::endl;
        return 1;
    }
    auto * fout = TFile::Open( outfile.c_str(), "NEW" );
    if ( !fout || fout -> IsZombie() )
    {
        std::cout << "PPG04CentShift - cannot create ( exists? ) " << outfile << std::endl;
        return 1;
    }
    int n_shift = 0;
    int n_copy = 0;
    double lost = 0;
    CentShift::walk( fin, fout, n_shift, n_copy, lost );
    fout -> Close();
    fin -> Close();
    std::cout << "PPG04CentShift - " << outfile << ": shifted " << n_shift << ", copied " << n_copy
              << ", content in the first bin before the shift " << lost << ( lost == 0 ? " OK" : " NOT EMPTY" ) << std::endl;
    return lost == 0 ? 0 : 1;
}

#endif
