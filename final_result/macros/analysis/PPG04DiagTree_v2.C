// PPG04DiagTree_v2.C ( 2026-12-29 ): PPG04DiagTree.C with the centrality classes corrected.
// Centrality fix: cent_bin of CentralityReco is 1-100 ( 1 = most central percentile ). PPG04DiagTree.C treated it as
// 0-based, so every class was one percentile too peripheral. Here: valid range 1-100,
// 0-10 % = cent_bin 1-10, 80-100 % = cent_bin 81-100 ( the old macro used 0-9 and 80-99 ).
// Nothing else is changed.
//
// PPG04DiagTree_v2.C
// Diagnostics read directly from PPG-04 trees ( data or simulation ), work package A of 2026-12-29:
//   1. trigger: fractions of the scaled GL1 bits 10 / 12 / 13 / 14 and the z-vertex distribution per bit
//      ( only if the tree has gl1_scaled );
//   2. towers: per layer ( EMCal retowered, IHCal, OHCal ) the distribution of tower_e_raw of good towers
//      in 2 MeV bins, for the centrality classes 0-10 % and 80-100 %: mean, variance, negative-side width
//      sigma_neg = sqrt( < e^2 > of e < 0 ), fraction of exact zeros, fraction negative. A symmetric noise
//      of width sigma_neg contributes sigma_neg^2 to the variance; the rest ( var - sigma_neg^2 ) is positive
//      energy ( collision, pileup ).
// Input: text list of tree files ( one per line ) or one root file. Output: printed rows ( BIT, ZBIT, TOWF )
// and a root file with the fine tower histograms h_tow_<layer>_<class>.
// Not weighted: simulation rows are for the comparison of samples with different pileup, not for data / MC.

#ifndef _PPG04DIAGTREE_V2_C_
#define _PPG04DIAGTREE_V2_C_

#include <TChain.h>
#include <TFile.h>
#include <TH1D.h>

#include <cmath>
#include <fstream>
#include <iostream>
#include <string>

int PPG04DiagTree_v2( const std::string & input   = "trees.list",
                   const std::string & label   = "sample",
                   const std::string & outfile = "diagtree.root",
                   const Long64_t      nmax    = 0 )
{
    TChain chain( "T" );
    if ( input.size() > 5 && input.substr( input.size() - 5 ) == ".root" )
    {
        chain.Add( input.c_str() );
    }
    else
    {
        std::ifstream in( input );
        std::string line;
        while ( std::getline( in, line ) )
        {
            if ( !line.empty() ) { chain.Add( line.c_str() ); }
        }
    }
    const Long64_t nentries = chain.GetEntries();
    if ( nentries <= 0 )
    {
        std::cout << "PPG04DiagTree_v2 - no entries in " << input << std::endl;
        return 1;
    }
    const bool has_gl1 = ( chain.GetBranch( "gl1_scaled" ) != nullptr );

    ULong64_t gl1_scaled { 0 };
    float zvtx { 0 };
    int cent_bin { -1 };
    static float tower_e_raw[ 3 ][ 24 ][ 64 ];
    static unsigned char tower_good[ 3 ][ 24 ][ 64 ];
    chain.SetBranchStatus( "*", 0 );
    for ( const char * b : { "zvtx", "cent_bin", "tower_e_raw", "tower_good" } ) { chain.SetBranchStatus( b, 1 ); }
    chain.SetBranchAddress( "zvtx", &zvtx );
    chain.SetBranchAddress( "cent_bin", &cent_bin );
    chain.SetBranchAddress( "tower_e_raw", tower_e_raw );
    chain.SetBranchAddress( "tower_good", tower_good );
    if ( has_gl1 )
    {
        chain.SetBranchStatus( "gl1_scaled", 1 );
        chain.SetBranchAddress( "gl1_scaled", &gl1_scaled );
    }

    auto * fout = TFile::Open( outfile.c_str(), "RECREATE" );
    if ( !fout || fout -> IsZombie() ) { return 1; }
    const char * layers[ 3 ] = { "em", "ih", "oh" };
    const char * classes[ 2 ] = { "c0_10", "c80_100" };
    TH1D * h_tow[ 3 ][ 2 ];
    double n_zero[ 3 ][ 2 ] = {};
    for ( int il = 0; il < 3; ++il )
    {
        for ( int ic = 0; ic < 2; ++ic )
        {
            h_tow[ il ][ ic ] = new TH1D( Form( "h_tow_%s_%s", layers[ il ], classes[ ic ] ), ";Tower energy [GeV];Towers / 2 MeV", 2000, -1., 3. );
        }
    }
    const int bits[ 4 ] = { 10, 12, 13, 14 };
    TH1D * h_z_bit[ 5 ];
    for ( int ib = 0; ib < 5; ++ib )
    {
        h_z_bit[ ib ] = new TH1D( ib < 4 ? Form( "h_z_bit%d", bits[ ib ] ) : "h_z_bit14_not12", ";z_{vtx} [cm];Events / 1 cm", 120, -60., 60. );
    }
    TH1D * h_z = new TH1D( "h_z", ";z_{vtx} [cm];Events / 1 cm", 120, -60., 60. );
    double n_pattern[ 16 ] = {};

    const Long64_t nloop = ( nmax > 0 && nmax < nentries ) ? nmax : nentries;
    for ( Long64_t i = 0; i < nloop; ++i )
    {
        chain.GetEntry( i );
        h_z -> Fill( zvtx );
        if ( has_gl1 )
        {
            int pattern = 0;
            for ( int ib = 0; ib < 4; ++ib )
            {
                if ( ( gl1_scaled >> bits[ ib ] ) & 1ULL )
                {
                    pattern |= ( 1 << ib );
                    h_z_bit[ ib ] -> Fill( zvtx );
                }
            }
            n_pattern[ pattern ] += 1.;
            if ( ( pattern & 8 ) && !( pattern & 2 ) ) { h_z_bit[ 4 ] -> Fill( zvtx ); }
        }
        int ic = -1;
        if ( cent_bin >= 1 && cent_bin <= 10 ) { ic = 0; }
        if ( cent_bin >= 81 && cent_bin <= 100 ) { ic = 1; }
        if ( ic < 0 ) { continue; }
        for ( int il = 0; il < 3; ++il )
        {
            for ( int ie = 0; ie < 24; ++ie )
            {
                for ( int ip = 0; ip < 64; ++ip )
                {
                    if ( !tower_good[ il ][ ie ][ ip ] ) { continue; }
                    const float e = tower_e_raw[ il ][ ie ][ ip ];
                    if ( e == 0. ) { n_zero[ il ][ ic ] += 1.; }
                    h_tow[ il ][ ic ] -> Fill( e );
                }
            }
        }
    }

    auto fz = []( TH1D * h, const double zcut )
    {
        const double all = h -> Integral();
        return all > 0. ? h -> Integral( h -> FindBin( -zcut + 0.01 ), h -> FindBin( zcut - 0.01 ) ) / all : 0.;
    };
    std::cout << "Z " << label << " events " << nloop << " f(|z|<10) " << fz( h_z, 10. ) << " f(|z|<13) " << fz( h_z, 13. ) << " rms " << h_z -> GetRMS() << std::endl;
    if ( has_gl1 )
    {
        for ( int ib = 0; ib < 5; ++ib )
        {
            std::cout << "ZBIT " << label << " " << h_z_bit[ ib ] -> GetName() << " fraction " << h_z_bit[ ib ] -> GetEntries() / nloop
                      << " f(|z|<10) " << fz( h_z_bit[ ib ], 10. ) << " f(|z|<13) " << fz( h_z_bit[ ib ], 13. ) << " rms " << h_z_bit[ ib ] -> GetRMS() << std::endl;
        }
        for ( int ip = 0; ip < 16; ++ip )
        {
            if ( n_pattern[ ip ] > 0. )
            {
                std::cout << "BIT " << label << " pattern(10,12,13,14) " << ( ip & 1 ) << ( ( ip >> 1 ) & 1 ) << ( ( ip >> 2 ) & 1 ) << ( ( ip >> 3 ) & 1 ) << " fraction " << n_pattern[ ip ] / nloop << std::endl;
            }
        }
    }
    for ( int il = 0; il < 3; ++il )
    {
        for ( int ic = 0; ic < 2; ++ic )
        {
            auto * h = h_tow[ il ][ ic ];
            const double n = h -> GetEntries();
            if ( n <= 0. ) { continue; }
            double s2neg = 0., nneg = 0.;
            for ( int ib = 1; ib <= h -> GetNbinsX(); ++ib )
            {
                const double x = h -> GetBinCenter( ib );
                if ( x < 0. )
                {
                    s2neg += h -> GetBinContent( ib ) * x * x;
                    nneg += h -> GetBinContent( ib );
                }
            }
            s2neg += h -> GetBinContent( 0 );  // underflow at -1 GeV counted with e^2 = 1
            nneg += h -> GetBinContent( 0 );
            const double sneg = nneg > 0. ? std::sqrt( s2neg / nneg ) : 0.;
            const double var = h -> GetRMS() * h -> GetRMS();
            std::cout << "TOWF " << label << " " << layers[ il ] << " " << classes[ ic ] << " mean " << h -> GetMean() << " var " << var << " sigma_neg " << sneg
                      << " f_neg " << nneg / n << " f_zero " << n_zero[ il ][ ic ] / n << " var-sneg2 " << var - sneg * sneg
                      << " f>0.3 " << h -> Integral( h -> FindBin( 0.3001 ), h -> GetNbinsX() + 1 ) / n << " overflow " << h -> GetBinContent( h -> GetNbinsX() + 1 ) / n << " towers " << n << std::endl;
        }
    }
    fout -> Write();
    fout -> Close();
    std::cout << "Wrote " << outfile << std::endl;
    return 0;
}

#endif
