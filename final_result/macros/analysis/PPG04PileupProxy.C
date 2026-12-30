// PPG04PileupProxy.C
// Slim tree for the pileup-proxy test of the random-cone width ( O+O, 2026-12-29 rerun on the corrected
// centrality convention ). In-time pileup cannot be tagged event by event, so two proxies are stored that grow
// when a second collision is in the crossing:
//     time spread: RMS of the MBD PMT times ( mbd_pmt_tt, PMTs with a finite time ) per arm; a second collision
//                  at another z widens it;
//     ZDC energy : zdc_e south + north; spectator neutrons of a second collision add to it.
// The reader ( PPG04PileupProxyRead.C ) removes the upper tail of each proxy inside 1 % centrality bins and
// compares the width of the same events with and without the removed ones ( paired ).
// The cone is the stored one ( one per event and radius ): delta E_T = sum over layers of rc_sumet_<set>.
// Centrality: cent_bin of CentralityReco is 1-100; the stored percentile is cent = cent_bin - 1 ( 0 = 0-1 % ).
// Input:  one tree file, or a text file with one tree file per line ( tree "T" ).
// Output: ROOT file with the tree "P" ( one entry per selected event, |z| < 60 cm ); prints
//         "PPG04PileupProxy - OK <entries>" at the end.
#ifndef _PPG04_PILEUP_PROXY_C_
#define _PPG04_PILEUP_PROXY_C_

#include <TChain.h>
#include <TFile.h>
#include <TTree.h>

#include <cmath>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <string>

int PPG04PileupProxy( const std::string & infile = "in.list",
                      const std::string & outfile = "pileupproxy.root",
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
        std::cout << "PPG04PileupProxy - no input in " << infile << std::endl;
        return 1;
    }

    const int k_nradii = 5;
    const int k_nlayers = 3;
    const int k_npmt = 128;
    const int k_nsets = 2;
    const char * set_name[ k_nsets ] = { "rho", "sub1" };

    int run = 0;
    int cent_bin = -1;
    int bunch_class = -99;
    float zvtx = -999;
    float mbd_q[ 2 ] = { 0, 0 };
    float mbd_pmt_tt[ k_npmt ];
    float zdc_e[ 2 ] = { 0, 0 };
    float rc_sumet[ k_nsets ][ k_nradii * k_nlayers ];
    chain.SetBranchStatus( "*", 0 );
    for ( const std::string name : { "run", "cent_bin", "zvtx", "bunch_class", "mbd_q", "mbd_pmt_tt", "zdc_e",
                                     "rc_sumet_rho", "rc_sumet_sub1" } )
    {
        if ( !chain.GetBranch( name.c_str() ) )
        {
            std::cout << "PPG04PileupProxy - no branch " << name << std::endl;
            return 1;
        }
        chain.SetBranchStatus( name.c_str(), 1 );
    }
    chain.SetBranchAddress( "run", &run );
    chain.SetBranchAddress( "cent_bin", &cent_bin );
    chain.SetBranchAddress( "zvtx", &zvtx );
    chain.SetBranchAddress( "bunch_class", &bunch_class );
    chain.SetBranchAddress( "mbd_q", mbd_q );
    chain.SetBranchAddress( "mbd_pmt_tt", mbd_pmt_tt );
    chain.SetBranchAddress( "zdc_e", zdc_e );
    for ( int s = 0; s < k_nsets; ++s )
    {
        chain.SetBranchAddress( ( std::string( "rc_sumet_" ) + set_name[ s ] ).c_str(), rc_sumet[ s ] );
    }

    auto * fout = TFile::Open( ( outfile + ".tmp" ).c_str(), "RECREATE" );
    if ( !fout || fout -> IsZombie() )
    {
        std::cout << "PPG04PileupProxy - cannot open " << outfile << ".tmp" << std::endl;
        return 1;
    }
    int cent = -1;
    int t_n[ 2 ] = { 0, 0 };
    float t_rms[ 2 ] = { 0, 0 };
    float de[ k_nsets ][ k_nradii ];
    auto * tree = new TTree( "P", "pileup proxies and stored-cone delta E_T" );
    tree -> Branch( "run", &run, "run/I" );
    tree -> Branch( "cent", &cent, "cent/I" );
    tree -> Branch( "bunch_class", &bunch_class, "bunch_class/I" );
    tree -> Branch( "zvtx", &zvtx, "zvtx/F" );
    tree -> Branch( "mbd_q", mbd_q, "mbd_q[2]/F" );
    tree -> Branch( "t_n", t_n, "t_n[2]/I" );
    tree -> Branch( "t_rms", t_rms, "t_rms[2]/F" );
    tree -> Branch( "zdc_e", zdc_e, "zdc_e[2]/F" );
    tree -> Branch( "de_rho", de[ 0 ], "de_rho[5]/F" );
    tree -> Branch( "de_sub1", de[ 1 ], "de_sub1[5]/F" );

    const long long entries = chain.GetEntries();
    const long long last = ( max_events > 0 && max_events < entries ) ? max_events : entries;
    long long used = 0;
    for ( long long i = 0; i < last; ++i )
    {
        chain.GetEntry( i );
        if ( std::fabs( zvtx ) >= 60. || cent_bin < 1 || cent_bin > 100 ) { continue; }
        cent = cent_bin - 1;
        for ( int a = 0; a < 2; ++a )
        {
            double s0 = 0;
            double s1 = 0;
            double s2 = 0;
            for ( int p = a * k_npmt / 2; p < ( a + 1 ) * k_npmt / 2; ++p )
            {
                const double t = mbd_pmt_tt[ p ];
                if ( !std::isfinite( t ) || std::fabs( t ) > 50. ) { continue; }
                s0 += 1;
                s1 += t;
                s2 += t * t;
            }
            t_n[ a ] = s0;
            const double var = ( s0 > 1 ) ? s2 / s0 - ( s1 / s0 ) * ( s1 / s0 ) : 0.;
            t_rms[ a ] = ( s0 > 1 && var > 0 ) ? std::sqrt( var * s0 / ( s0 - 1 ) ) : -1.;
        }
        for ( int s = 0; s < k_nsets; ++s )
        {
            for ( int r = 0; r < k_nradii; ++r )
            {
                de[ s ][ r ] = rc_sumet[ s ][ r * k_nlayers ] + rc_sumet[ s ][ r * k_nlayers + 1 ]
                               + rc_sumet[ s ][ r * k_nlayers + 2 ];
            }
        }
        tree -> Fill();
        ++used;
    }
    fout -> Write();
    fout -> Close();
    if ( std::rename( ( outfile + ".tmp" ).c_str(), outfile.c_str() ) != 0 )
    {
        std::cout << "PPG04PileupProxy - cannot rename output" << std::endl;
        return 1;
    }
    std::cout << "PPG04PileupProxy - OK " << used << " of " << last << std::endl;
    return 0;
}

#endif
