#ifndef _PPG04SHUFFLETERM_C_
#define _PPG04SHUFFLETERM_C_

// PPG04ShuffleTerm.C -- why shuffled cones exceed the fixed-N prediction in the rho set, 2026-12-29.
// A shuffled cone ( PPG04Hists_v3.C ) is the sum of n_L good towers of layer L drawn without replacement from the
// whole acceptance of the same event, each with its stored subtracted E_T. Its variance in a centrality bin is
//   Var = sum_L n_L < S_L^2 ( 1 - n_L / N_L ) >  +  sum_LM n_L n_M Cov( m_L, m_M )
// with m_L the event mean and S_L^2 the event sample variance of the subtracted tower E_T over the N_L good
// towers. The fixed-N prediction ( plot_rc_decomp_rho.C ) is sum_L n_L V_L with V_L the variance pooled over
// towers and events, V_L = < v_L > + Var( m_L ): it counts the event-mean fluctuation n_L times instead of n_L^2
// times and has no finite-population term. This macro measures m_L, v_L per event and set and stores the moments.
//
// Input:  one tree file ( or a list ) of the data production.
// Output: profiles against centrality ( 1 % bins ), |z| < 60 cm, per set s ( rho, rhonf, sub1 ) and layer:
//   p_m_<s>_<L>, p_mm_<s>_<L><M>   event mean of the subtracted tower E_T and products
//   p_v_<s>_<L>                    event population variance v_L
//   p_fp_<s>_<L>                   S_L^2 / N_L ( finite-population term per n_L^2 )
//   p_n_<L>                        number of good towers

#include <TChain.h>
#include <TFile.h>
#include <TProfile.h>
#include <TTree.h>

#include <cmath>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>

int PPG04ShuffleTerm( const std::string & infile  = "tree.root",
                      const std::string & outfile = "shuffleterm.root",
                      const Long64_t max_events   = -1 )
{
    constexpr int k_nlayers = 3;
    constexpr int k_neta = 24;
    constexpr int k_nphi = 64;
    const std::string k_layers[ k_nlayers ] = { "em", "ih", "oh" };
    const std::vector< std::string > k_sets = { "rho", "rhonf", "sub1" };

    std::vector< std::string > files;
    if ( infile.size() > 5 && infile.substr( infile.size() - 5 ) == ".root" )
    {
        files.push_back( infile );
    }
    else
    {
        std::ifstream list( infile );
        std::string line;
        while ( std::getline( list, line ) )
        {
            if ( !line.empty() ) { files.push_back( line ); }
        }
    }
    if ( files.empty() )
    {
        std::cout << "PPG04ShuffleTerm - no input" << std::endl;
        return 1;
    }
    auto * f0 = TFile::Open( files[ 0 ].c_str() );
    if ( !f0 || f0 -> IsZombie() )
    {
        std::cout << "PPG04ShuffleTerm - cannot open " << files[ 0 ] << std::endl;
        return 1;
    }
    auto * geom = dynamic_cast< TTree * >( f0 -> Get( "geom" ) );
    if ( !geom )
    {
        std::cout << "PPG04ShuffleTerm - no geom tree" << std::endl;
        return 1;
    }
    static float geom_r[ k_nlayers ][ k_neta ][ k_nphi ];
    static float geom_z[ k_nlayers ][ k_neta ][ k_nphi ];
    {
        int layer = 0;
        int ieta = 0;
        int iphi = 0;
        float r = 0;
        float z = 0;
        geom -> SetBranchAddress( "layer", &layer );
        geom -> SetBranchAddress( "ieta", &ieta );
        geom -> SetBranchAddress( "iphi", &iphi );
        geom -> SetBranchAddress( "r", &r );
        geom -> SetBranchAddress( "z", &z );
        for ( Long64_t i = 0; i < geom -> GetEntries(); ++i )
        {
            geom -> GetEntry( i );
            geom_r[ layer ][ ieta ][ iphi ] = r;
            geom_z[ layer ][ ieta ][ iphi ] = z;
        }
    }
    f0 -> Close();

    auto * T = new TChain( "T" );
    for ( const auto & name : files ) { T -> Add( name.c_str() ); }
    std::vector< std::string > sets;
    for ( const auto & s : k_sets )
    {
        if ( T -> GetBranch( ( "tower_e_" + s ).c_str() ) ) { sets.push_back( s ); }
    }
    const int nsets = sets.size();
    int cent_bin = -99;
    float zvtx = -999;
    static UChar_t tower_good[ k_nlayers ][ k_neta ][ k_nphi ];
    static float tower_e[ 3 ][ k_nlayers ][ k_neta ][ k_nphi ];
    T -> SetBranchStatus( "*", 0 );
    auto enable = [ T ]( const std::string & name, void * address )
    {
        T -> SetBranchStatus( name.c_str(), 1 );
        T -> SetBranchAddress( name.c_str(), address );
    };
    enable( "cent_bin", &cent_bin );
    enable( "zvtx", &zvtx );
    enable( "tower_good", tower_good );
    for ( int s = 0; s < nsets; ++s ) { enable( "tower_e_" + sets[ s ], tower_e[ s ] ); }

    auto * fout = TFile::Open( outfile.c_str(), "RECREATE" );
    TProfile * p_n[ k_nlayers ];
    TProfile * p_m[ 3 ][ k_nlayers ];
    TProfile * p_v[ 3 ][ k_nlayers ];
    TProfile * p_fp[ 3 ][ k_nlayers ];
    TProfile * p_mm[ 3 ][ k_nlayers ][ k_nlayers ];
    for ( int L = 0; L < k_nlayers; ++L )
    {
        p_n[ L ] = new TProfile( ( "p_n_" + k_layers[ L ] ).c_str(), ";Centrality [%];Good towers", 100, 0, 100 );
        for ( int s = 0; s < nsets; ++s )
        {
            const std::string tag = sets[ s ] + "_" + k_layers[ L ];
            p_m[ s ][ L ] = new TProfile( ( "p_m_" + tag ).c_str(), ";Centrality [%];Event mean tower E_{T} [GeV]", 100, 0, 100 );
            p_v[ s ][ L ] = new TProfile( ( "p_v_" + tag ).c_str(), ";Centrality [%];Event tower variance [GeV^{2}]", 100, 0, 100 );
            p_fp[ s ][ L ] = new TProfile( ( "p_fp_" + tag ).c_str(), ";Centrality [%];S^{2} / N [GeV^{2}]", 100, 0, 100 );
            for ( int M = L; M < k_nlayers; ++M )
            {
                p_mm[ s ][ L ][ M ] = new TProfile( ( "p_mm_" + tag + k_layers[ M ] ).c_str(), ";Centrality [%];Product of event means [GeV^{2}]", 100, 0, 100 );
            }
        }
    }

    const Long64_t nentries = ( max_events > 0 ) ? std::min( max_events, T -> GetEntries() ) : T -> GetEntries();
    Long64_t n_used = 0;
    for ( Long64_t entry = 0; entry < nentries; ++entry )
    {
        T -> GetEntry( entry );
        if ( cent_bin < 0 || cent_bin >= 100 || std::abs( zvtx ) >= 60 ) { continue; }
        const double cent = cent_bin + 0.5;
        double mean[ 3 ][ k_nlayers ];
        bool ok = true;
        for ( int L = 0; L < k_nlayers; ++L )
        {
            int n = 0;
            double s1[ 3 ] = { 0, 0, 0 };
            double s2[ 3 ] = { 0, 0, 0 };
            for ( int ieta = 0; ieta < k_neta; ++ieta )
            {
                for ( int iphi = 0; iphi < k_nphi; ++iphi )
                {
                    if ( !tower_good[ L ][ ieta ][ iphi ] ) { continue; }
                    const double inv_cosh = 1.0 / std::cosh( std::asinh( ( geom_z[ L ][ ieta ][ iphi ] - zvtx ) / geom_r[ L ][ ieta ][ iphi ] ) );
                    ++n;
                    for ( int s = 0; s < nsets; ++s )
                    {
                        const double value = tower_e[ s ][ L ][ ieta ][ iphi ] * inv_cosh;
                        s1[ s ] += value;
                        s2[ s ] += value * value;
                    }
                }
            }
            if ( n < 2 )
            {
                ok = false;
                break;
            }
            p_n[ L ] -> Fill( cent, n );
            for ( int s = 0; s < nsets; ++s )
            {
                mean[ s ][ L ] = s1[ s ] / n;
                const double v = s2[ s ] / n - mean[ s ][ L ] * mean[ s ][ L ];
                p_m[ s ][ L ] -> Fill( cent, mean[ s ][ L ] );
                p_v[ s ][ L ] -> Fill( cent, v );
                p_fp[ s ][ L ] -> Fill( cent, v / ( n - 1. ) );
            }
        }
        if ( !ok ) { continue; }
        for ( int s = 0; s < nsets; ++s )
        {
            for ( int L = 0; L < k_nlayers; ++L )
            {
                for ( int M = L; M < k_nlayers; ++M ) { p_mm[ s ][ L ][ M ] -> Fill( cent, mean[ s ][ L ] * mean[ s ][ M ] ); }
            }
        }
        ++n_used;
    }
    fout -> cd();
    fout -> Write();
    fout -> Close();
    std::cout << "PPG04ShuffleTerm - events " << nentries << ", used " << n_used << std::endl;
    std::cout << "PPG04ShuffleTerm - OK " << outfile << std::endl;
    return 0;
}

#endif
