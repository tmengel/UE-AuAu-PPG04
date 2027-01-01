// PPG04SystTree_v2.C
// As PPG04SystTree.C with the centrality convention corrected: cent_bin is 1-100, percentile p fills the bin [ p - 1, p ).
// ( PPG04Hists_v8.C, hists_v008 ) cannot give: the layer decomposition and the event-class splits.
// For the stored cone of each event ( one per event and radius ) the subtracted sum E_T of a tower set
// is read per layer ( rc_sumet_<set>[radius][layer] ) and its moments are accumulated in 1 % centrality
// bins for these event selections:
//     all ( |z| < 60 cm ), z30 ( |z| < 30 cm ), z10 ( |z| < 10 cm ), zpos ( z > 0 ), zneg ( z < 0 ),
//     b0, b1, b2 ( bunch class 0 = main, 1 and 2 = secondary bunches ).
// The moments are stored as histograms so that hadd merges jobs and runs exactly:
//     h2_mom_<set>_<selection>_r0X : x = centrality [%] ( 100 bins ), y = moment index
//         0 n; 1-3 S_L ( EM, IH, OH ); 4-9 S_L S_M ( EM-EM, EM-IH, EM-OH, IH-IH, IH-OH, OH-OH );
//         10 S^3; 11 S^4 ( S = sum_L S_L; for the statistical uncertainty of the width ).
// From these PPG04Syst_v3.C derives c_L = Cov( S_L, S ) / Var( S ) and the width per selection.
// Input:  one tree file, or a text file with one tree file per line ( tree "T" ).
// Output: ROOT file with the moment histograms; prints "PPG04SystTree_v2 - OK <entries>" at the end.
#ifndef _PPG04_SYST_TREE_V2_C_
#define _PPG04_SYST_TREE_V2_C_

#include <TChain.h>
#include <TFile.h>
#include <TH2D.h>

#include <cmath>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

int PPG04SystTree_v2( const std::string & infile = "in.list",
                   const std::string & outfile = "syst.root",
                   const std::string & sets = "rho,sub1",
                   const long long max_events = -1 )
{
    TChain chain( "T" );
    if ( infile.size() > 5 && infile.substr( infile.size() - 5 ) == ".root" )
    {
        chain.Add( infile.c_str() );
    }
    else
    {
        std::ifstream list( infile );
        std::string line;
        while ( std::getline( list, line ) )
        {
            if ( !line.empty() ) { chain.Add( line.c_str() ); }
        }
    }
    if ( chain.GetNtrees() == 0 )
    {
        std::cout << "PPG04SystTree_v2 - no input in " << infile << std::endl;
        return 1;
    }
    std::vector< std::string > set_list;
    std::stringstream ss( sets );
    for ( std::string s; std::getline( ss, s, ',' ); ) { set_list.push_back( s ); }
    const int nsets = set_list.size();

    const int k_nradii = 5;
    const int k_nlayers = 3;
    const int k_nsel = 8;
    const char * sel_name[ k_nsel ] = { "all", "z30", "z10", "zpos", "zneg", "b0", "b1", "b2" };

    int cent_bin = -1;
    int bunch_class = -99;
    float zvtx = -999;
    std::vector< std::vector< float > > rc_sumet( nsets, std::vector< float >( k_nradii * k_nlayers, 0 ) );
    chain.SetBranchStatus( "*", 0 );
    for ( const std::string name : { "cent_bin", "zvtx", "bunch_class" } )
    {
        if ( !chain.GetBranch( name.c_str() ) )
        {
            std::cout << "PPG04SystTree_v2 - no branch " << name << std::endl;
            return 1;
        }
        chain.SetBranchStatus( name.c_str(), 1 );
    }
    chain.SetBranchAddress( "cent_bin", &cent_bin );
    chain.SetBranchAddress( "zvtx", &zvtx );
    chain.SetBranchAddress( "bunch_class", &bunch_class );
    for ( int s = 0; s < nsets; ++s )
    {
        const std::string name = "rc_sumet_" + set_list[ s ];
        if ( !chain.GetBranch( name.c_str() ) )
        {
            std::cout << "PPG04SystTree_v2 - no branch " << name << std::endl;
            return 1;
        }
        chain.SetBranchStatus( name.c_str(), 1 );
        chain.SetBranchAddress( name.c_str(), rc_sumet[ s ].data() );
    }

    auto * fout = TFile::Open( ( outfile + ".tmp" ).c_str(), "RECREATE" );
    if ( !fout || fout -> IsZombie() )
    {
        std::cout << "PPG04SystTree_v2 - cannot open " << outfile << ".tmp" << std::endl;
        return 1;
    }
    std::vector< TH2D * > h_mom( nsets * k_nsel * k_nradii, nullptr );
    for ( int s = 0; s < nsets; ++s )
    {
        for ( int q = 0; q < k_nsel; ++q )
        {
            for ( int r = 0; r < k_nradii; ++r )
            {
                h_mom[ ( s * k_nsel + q ) * k_nradii + r ] =
                    new TH2D( Form( "h2_mom_%s_%s_r0%d", set_list[ s ].c_str(), sel_name[ q ], r + 2 ),
                              ";Centrality [%];Moment index", 100, 0, 100, 12, -0.5, 11.5 );
            }
        }
    }

    const long long entries = chain.GetEntries();
    const long long last = ( max_events > 0 && max_events < entries ) ? max_events : entries;
    long long used = 0;
    for ( long long i = 0; i < last; ++i )
    {
        chain.GetEntry( i );
        if ( std::fabs( zvtx ) >= 60. || cent_bin < 1 || cent_bin > 100 ) { continue; }
        ++used;
        const bool pass[ k_nsel ] = { true, std::fabs( zvtx ) < 30., std::fabs( zvtx ) < 10., zvtx > 0, zvtx < 0,
                                      bunch_class == 0, bunch_class == 1, bunch_class == 2 };
        const double x = cent_bin - 0.5;
        for ( int s = 0; s < nsets; ++s )
        {
            for ( int r = 0; r < k_nradii; ++r )
            {
                double value[ 12 ];
                const double em = rc_sumet[ s ][ r * k_nlayers + 0 ];
                const double ih = rc_sumet[ s ][ r * k_nlayers + 1 ];
                const double oh = rc_sumet[ s ][ r * k_nlayers + 2 ];
                const double sum = em + ih + oh;
                value[ 0 ] = 1;
                value[ 1 ] = em;
                value[ 2 ] = ih;
                value[ 3 ] = oh;
                value[ 4 ] = em * em;
                value[ 5 ] = em * ih;
                value[ 6 ] = em * oh;
                value[ 7 ] = ih * ih;
                value[ 8 ] = ih * oh;
                value[ 9 ] = oh * oh;
                value[ 10 ] = sum * sum * sum;
                value[ 11 ] = sum * sum * sum * sum;
                for ( int q = 0; q < k_nsel; ++q )
                {
                    if ( !pass[ q ] ) { continue; }
                    auto * h = h_mom[ ( s * k_nsel + q ) * k_nradii + r ];
                    for ( int m = 0; m < 12; ++m ) { h -> Fill( x, m, value[ m ] ); }
                }
            }
        }
    }
    fout -> Write();
    fout -> Close();
    if ( std::rename( ( outfile + ".tmp" ).c_str(), outfile.c_str() ) != 0 )
    {
        std::cout << "PPG04SystTree_v2 - cannot rename output" << std::endl;
        return 1;
    }
    std::cout << "PPG04SystTree_v2 - OK " << used << " of " << last << std::endl;
    return 0;
}

#endif
