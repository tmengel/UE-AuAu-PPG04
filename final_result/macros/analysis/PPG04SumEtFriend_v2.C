#ifndef _PPG04SUMETFRIEND_V2_C_
#define _PPG04SUMETFRIEND_V2_C_

// PPG04SumEtFriend_v2.C -- per-event summary of a simulation tree file joined with the truth sum E_T of its
// HIJING event, 2026-12-28. Second step of the PPG-22 form of the event-activity weight
// ( PPG04TruthSumEt.C -> this macro -> PPG04TruthRecoMap.C ).
//
// Input:  one tree file ( tree "T", geometry tree "geom" ) and the truth file of PPG04TruthSumEt.C ( tree "H",
//         one file or a list ) that covers the DST segments of the tree file.
// Output: tree "X", one entry per tree entry, in the order of "T" ( usable as a friend ):
//         evtseq, segment, cent_bin, zvtx, sim_b
//         x_raw      E'_T of the raw towers ( definition of PPG04WeightInput.C )
//         x_hij      E'_T of the HIJING-only towers, -1 if the tree has none
//         matched    1 if a truth event with the same ( segment, evtseq ) exists and its impact parameter
//                    agrees with sim_b within 1e-3 fm
//         t_vtx[3]   truth sum E_T pointing into the EMCal / IHCal / OHCal acceptance, t_eta ( |eta| < 1.1 ),
//         t_b, t_vtx_z
// v2 ( 2026-12-28 ): the join key is evtseq alone and the segment is taken from the truth file. evtseq of the
// run 35 DSTs is 1000 * ( segment mod 100 ) + i + 1: it wraps at 100000, so segment = ( evtseq - 1 ) / 1000 of
// the first version is right only for segments 0 to 99 ( sumet_v001 matched nothing above ). The truth file of
// a job covers five consecutive segments, where evtseq is unique; a repeated evtseq in the truth input is an
// error. The impact-parameter comparison stays as the check of the match.
// Join key: O+O run 35 DSTs have 1000 events per segment and evtseq = 1000 * segment + i + 1; the Jet and the
// min-bias DSTs of one segment hold the same HIJING event, so the truth pass runs once on the min-bias G4Hits.
// E'_T = sum_L scale_L * ( E_T of the good towers of layer L ), eta seen from the event vertex.

#include <TChain.h>
#include <TFile.h>
#include <TTree.h>

#include <cmath>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <map>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

namespace PPG04SF
{
    const int k_nlayers = 3;
    const int k_neta = 24;
    const int k_nphi = 64;
    const int k_events_per_segment = 1000;

    struct Truth
    {
        float t_vtx[ 3 ];
        float t_eta;
        float b;
        float vtx_z;
    };
}  // namespace PPG04SF

int PPG04SumEtFriend_v2( const std::string & infile       = "ppg04tree.root",
                      const std::string & truthfile    = "ppg04truth.root",
                      const std::string & outfile      = "ppg04sumet.root",
                      const std::string & sumet_scales = "1.20,1.30,1.32",
                      const Long64_t max_events        = -1 )
{
    using namespace PPG04SF;

    double scale[ k_nlayers ] = { 1, 1, 1 };
    {
        std::stringstream ss( sumet_scales );
        std::string item;
        int n = 0;
        while ( std::getline( ss, item, ',' ) && n < k_nlayers )
        {
            scale[ n++ ] = std::stod( item );
        }
        if ( n != k_nlayers )
        {
            std::cout << "PPG04SumEtFriend_v2 - bad scales" << std::endl;
            return 1;
        }
    }

    // truth events by evtseq, with their segment
    std::map< int, std::pair< int, Truth > > truth;
    {
        auto * H = new TChain( "H" );
        if ( truthfile.size() > 5 && truthfile.substr( truthfile.size() - 5 ) == ".root" )
        {
            H -> Add( truthfile.c_str() );
        }
        else
        {
            std::ifstream list( truthfile );
            std::string line;
            while ( std::getline( list, line ) )
            {
                if ( !line.empty() ) { H -> Add( line.c_str() ); }
            }
        }
        int segment = -1;
        int evtseq = -1;
        Truth row {};
        H -> SetBranchStatus( "*", 0 );
        auto enable = [ H ]( const std::string & name, void * address )
        {
            H -> SetBranchStatus( name.c_str(), 1 );
            H -> SetBranchAddress( name.c_str(), address );
        };
        enable( "segment", &segment );
        enable( "evtseq", &evtseq );
        enable( "et_vtx", row.t_vtx );
        enable( "et_eta", &row.t_eta );
        enable( "b", &row.b );
        enable( "vtx_z", &row.vtx_z );
        const Long64_t n = H -> GetEntries();
        for ( Long64_t i = 0; i < n; ++i )
        {
            H -> GetEntry( i );
            if ( truth.count( evtseq ) )
            {
                std::cout << "PPG04SumEtFriend_v2 - evtseq " << evtseq << " twice in the truth input" << std::endl;
                return 1;
            }
            truth[ evtseq ] = { segment, row };
        }
        delete H;
        if ( truth.empty() )
        {
            std::cout << "PPG04SumEtFriend_v2 - no truth events in " << truthfile << std::endl;
            return 1;
        }
    }

    auto * fin = TFile::Open( infile.c_str() );
    if ( !fin || fin -> IsZombie() )
    {
        std::cout << "PPG04SumEtFriend_v2 - cannot open " << infile << std::endl;
        return 1;
    }
    auto * geom = dynamic_cast< TTree * >( fin -> Get( "geom" ) );
    auto * T = dynamic_cast< TTree * >( fin -> Get( "T" ) );
    if ( !T || !geom || geom -> GetEntries() != k_nlayers * k_neta * k_nphi )
    {
        std::cout << "PPG04SumEtFriend_v2 - no usable T / geom tree in " << infile << std::endl;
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

    const bool have_hij = T -> GetBranch( "tower_e_hij" );
    if ( !T -> GetBranch( "tower_e_raw" ) || !T -> GetBranch( "tower_good" ) )
    {
        std::cout << "PPG04SumEtFriend_v2 - tree without tower maps" << std::endl;
        return 1;
    }
    int cent_bin = -99;
    int evtseq = -1;
    float zvtx = -999;
    float sim_b = -1;
    static UChar_t tower_good[ k_nlayers ][ k_neta ][ k_nphi ];
    static float tower_raw[ k_nlayers ][ k_neta ][ k_nphi ];
    static float tower_hij[ k_nlayers ][ k_neta ][ k_nphi ];
    T -> SetBranchStatus( "*", 0 );
    auto enable = [ T ]( const std::string & name, void * address )
    {
        T -> SetBranchStatus( name.c_str(), 1 );
        T -> SetBranchAddress( name.c_str(), address );
    };
    enable( "cent_bin", &cent_bin );
    enable( "evtseq", &evtseq );
    enable( "zvtx", &zvtx );
    enable( "sim_b", &sim_b );
    enable( "tower_good", tower_good );
    enable( "tower_e_raw", tower_raw );
    if ( have_hij ) { enable( "tower_e_hij", tower_hij ); }

    auto * fout = TFile::Open( ( outfile + ".tmp" ).c_str(), "RECREATE" );
    if ( !fout || fout -> IsZombie() )
    {
        std::cout << "PPG04SumEtFriend_v2 - cannot open " << outfile << ".tmp" << std::endl;
        return 1;
    }
    auto * X = new TTree( "X", "event summary with truth sum E_T" );
    int segment = -1;
    int matched = 0;
    float x_raw = 0;
    float x_hij = -1;
    Truth row {};
    X -> Branch( "evtseq", &evtseq, "evtseq/I" );
    X -> Branch( "segment", &segment, "segment/I" );
    X -> Branch( "cent_bin", &cent_bin, "cent_bin/I" );
    X -> Branch( "zvtx", &zvtx, "zvtx/F" );
    X -> Branch( "sim_b", &sim_b, "sim_b/F" );
    X -> Branch( "x_raw", &x_raw, "x_raw/F" );
    X -> Branch( "x_hij", &x_hij, "x_hij/F" );
    X -> Branch( "matched", &matched, "matched/I" );
    X -> Branch( "t_vtx", row.t_vtx, "t_vtx[3]/F" );
    X -> Branch( "t_eta", &row.t_eta, "t_eta/F" );
    X -> Branch( "t_b", &row.b, "t_b/F" );
    X -> Branch( "t_vtx_z", &row.vtx_z, "t_vtx_z/F" );

    const Long64_t nentries = ( max_events > 0 ) ? std::min( max_events, T -> GetEntries() ) : T -> GetEntries();
    Long64_t n_matched = 0;
    Long64_t n_no_truth = 0;
    Long64_t n_b_differs = 0;
    for ( Long64_t entry = 0; entry < nentries; ++entry )
    {
        T -> GetEntry( entry );
        double sum_raw = 0;
        double sum_hij = 0;
        for ( int L = 0; L < k_nlayers; ++L )
        {
            for ( int ieta = 0; ieta < k_neta; ++ieta )
            {
                for ( int iphi = 0; iphi < k_nphi; ++iphi )
                {
                    if ( !tower_good[ L ][ ieta ][ iphi ] ) { continue; }
                    const double cosh_eta = std::cosh( std::asinh( ( geom_z[ L ][ ieta ][ iphi ] - zvtx ) / geom_r[ L ][ ieta ][ iphi ] ) );
                    sum_raw += scale[ L ] * tower_raw[ L ][ ieta ][ iphi ] / cosh_eta;
                    if ( have_hij ) { sum_hij += scale[ L ] * tower_hij[ L ][ ieta ][ iphi ] / cosh_eta; }
                }
            }
        }
        x_raw = sum_raw;
        x_hij = have_hij ? sum_hij : -1;
        segment = -1;
        matched = 0;
        row = Truth { { -1, -1, -1 }, -1, -1, -999 };
        const auto it = truth.find( evtseq );
        if ( it == truth.end() )
        {
            ++n_no_truth;
        }
        else if ( std::abs( it -> second.second.b - sim_b ) > 1e-3 )
        {
            ++n_b_differs;
        }
        else
        {
            segment = it -> second.first;
            row = it -> second.second;
            matched = 1;
            ++n_matched;
        }
        X -> Fill();
    }
    fout -> cd();
    X -> Write();
    fout -> Close();
    fin -> Close();
    if ( std::rename( ( outfile + ".tmp" ).c_str(), outfile.c_str() ) != 0 )
    {
        std::cout << "PPG04SumEtFriend_v2 - cannot rename the output to " << outfile << std::endl;
        return 1;
    }
    std::cout << "PPG04SumEtFriend_v2 - OK " << nentries << " entries, matched " << n_matched << ", no truth event " << n_no_truth
              << ", impact parameter differs " << n_b_differs << ". Wrote " << outfile << std::endl;
    return 0;
}

#endif  // _PPG04SUMETFRIEND_V2_C_
