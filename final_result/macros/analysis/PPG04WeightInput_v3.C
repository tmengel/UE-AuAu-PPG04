#ifndef _PPG04WEIGHTINPUT_V3_C_
#define _PPG04WEIGHTINPUT_V3_C_

// PPG04WeightInput_v3.C ( 2026-12-31, weight audit "wtr" ) -- as PPG04WeightInput_v2.C with the corrected centrality
// convention: cent_bin is 1-100, percentile p fills the bin [ p - 1, p ) ( Fill( cent_bin - 0.5 ) ), events with
// 1 <= cent_bin <= 100 are kept. v2 filled cent_bin + 0.5 and dropped cent_bin = 100. Weights made from these inputs
// are read with weights_old_convention = false in PPG04Hists_v8.C.
// Text of v2:
// PPG04WeightInput_v2.C -- as PPG04WeightInput.C, with one more argument ( 2026-12-28 ): xmap_list, a file or a
// list of files with the tree "M" of PPG04TruthRecoMap.C ( apply mode ), one per tree file and in the same
// order. If given, E'_T of a simulated event is x_map, the truth sum E_T of its HIJING event passed through
// the truth -> reco map of min-bias HIJING ( PPG-22 form ), and not a tower sum: for samples whose trees have
// no HIJING-only towers ( O+O Jet12/20/30 ). Events without a matched truth event are skipped and counted.
// The jet-like histogram is then filled with x_map as well ( the embedded jet is not in x_map ).
// Text of the first version:
// PPG04WeightInput.C -- unweighted inputs for the simulation event weights ( PPG04Weights.C ), 2026-12-23.
// The scheme is the one of PPG-14 ( createResponse_exclusive_v2_AA.cxx, DESK_RESP_WEIGHT=classsumet ): a
// simulated event is kept in its own centrality class and carries w_z( class, z_vtx ) * w_x( class, E'_T ),
// both data / simulation ratios inside the class. E'_T of a simulated event is built from the HIJING-only
// towers ( branch tower_e_hij ) when the tree has them, so the embedded PYTHIA jet does not enter the event
// activity; for data and for HIJING-only trees it is the raw towers.
//
// Input:  one tree file or a list of tree files ( tree "T", geometry tree "geom" ).
// Output: h3_cent_z_x     ( centrality 1 % bins, z_vtx 1 cm bins, E'_T ), all events with centrality
//         h3_cent_z_xjet  the same for events with a leading R = 0.4 jet ( set rho, |eta| < 0.7 ) above
//                         jet_pt_min, with the raw E_T of the towers within R = 0.4 of that jet removed
//                         from E'_T: the jet-like target of PPG-14 ( filled only if jet_pt_min > 0 )
//         h_config        arguments ( summed by hadd: divide by the "jobs" bin )
// E'_T = sum_L scale_L * ( E_T of the good towers of layer L ), eta seen from the event vertex.

#include <TChain.h>
#include <TFile.h>
#include <TH1D.h>
#include <TH3F.h>
#include <TTree.h>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

namespace PPG04WI3
{
    const int k_nlayers = 3;
    const int k_neta = 24;
    const int k_nphi = 64;
}  // namespace PPG04WI3

int PPG04WeightInput_v3( const std::string & infile       = "ppg04tree.root",
                      const std::string & outfile      = "ppg04winput.root",
                      const Long64_t max_events        = -1,
                      const std::string & sumet_scales = "1,1,1",
                      const int sumet_nbins            = 240,
                      const double sumet_max           = 2400.,
                      const double jet_pt_min          = 0.,
                      const std::string & xmap_list    = "" )
{
    using namespace PPG04WI3;

    double scale[ k_nlayers ] = { 1, 1, 1 };
    {
        std::stringstream ss( sumet_scales );
        std::string item;
        int n = 0;
        while ( std::getline( ss, item, ',' ) && n < k_nlayers )
        {
            scale[ n++ ] = std::stod( item );
        }
        if ( n != k_nlayers || sumet_nbins < 1 )
        {
            std::cout << "PPG04WeightInput_v3 - bad arguments" << std::endl;
            return 1;
        }
    }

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
        std::cout << "PPG04WeightInput_v3 - no input files in " << infile << std::endl;
        return 1;
    }
    auto * f0 = TFile::Open( files[ 0 ].c_str() );
    if ( !f0 || f0 -> IsZombie() )
    {
        std::cout << "PPG04WeightInput_v3 - cannot open " << files[ 0 ] << std::endl;
        return 1;
    }
    auto * geom = dynamic_cast< TTree * >( f0 -> Get( "geom" ) );
    if ( !geom || geom -> GetEntries() != k_nlayers * k_neta * k_nphi )
    {
        std::cout << "PPG04WeightInput_v3 - no usable geom tree in " << files[ 0 ] << std::endl;
        return 1;
    }
    static float geom_r[ k_nlayers ][ k_neta ][ k_nphi ];
    static float geom_z[ k_nlayers ][ k_neta ][ k_nphi ];
    static float geom_phi[ k_nlayers ][ k_neta ][ k_nphi ];
    {
        int layer = 0;
        int ieta = 0;
        int iphi = 0;
        float r = 0;
        float z = 0;
        float phi = 0;
        geom -> SetBranchAddress( "layer", &layer );
        geom -> SetBranchAddress( "ieta", &ieta );
        geom -> SetBranchAddress( "iphi", &iphi );
        geom -> SetBranchAddress( "r", &r );
        geom -> SetBranchAddress( "z", &z );
        geom -> SetBranchAddress( "phi", &phi );
        for ( Long64_t i = 0; i < geom -> GetEntries(); ++i )
        {
            geom -> GetEntry( i );
            geom_r[ layer ][ ieta ][ iphi ] = r;
            geom_z[ layer ][ ieta ][ iphi ] = z;
            geom_phi[ layer ][ ieta ][ iphi ] = phi;
        }
    }
    f0 -> Close();

    auto * T = new TChain( "T" );
    for ( const auto & name : files )
    {
        T -> Add( name.c_str() );
    }
    // --- mapped E'_T ( tree "M", entry-aligned with "T" )
    TChain * M = nullptr;
    int m_evtseq = 0;
    int m_matched = 0;
    float m_x_map = -1;
    if ( !xmap_list.empty() )
    {
        M = new TChain( "M" );
        if ( xmap_list.size() > 5 && xmap_list.substr( xmap_list.size() - 5 ) == ".root" )
        {
            M -> Add( xmap_list.c_str() );
        }
        else
        {
            std::ifstream mlist( xmap_list );
            std::string line;
            while ( std::getline( mlist, line ) )
            {
                if ( !line.empty() ) { M -> Add( line.c_str() ); }
            }
        }
        if ( M -> GetEntries() != T -> GetEntries() )
        {
            std::cout << "PPG04WeightInput_v3 - " << M -> GetEntries() << " entries in M, " << T -> GetEntries() << " in T" << std::endl;
            return 1;
        }
        M -> SetBranchAddress( "evtseq", &m_evtseq );
        M -> SetBranchAddress( "matched", &m_matched );
        M -> SetBranchAddress( "x_map", &m_x_map );
    }
    const bool have_hij = M || T -> GetBranch( "tower_e_hij" );
    const bool hij_towers = T -> GetBranch( "tower_e_hij" );
    const bool use_jet = jet_pt_min > 0 && T -> GetBranch( "jet_rho_r04_pt" );
    if ( !T -> GetBranch( "tower_e_raw" ) || !T -> GetBranch( "tower_good" ) )
    {
        std::cout << "PPG04WeightInput_v3 - tree without tower maps" << std::endl;
        return 1;
    }

    int cent_bin = -99;
    float zvtx = -999;
    int evtseq = 0;
    static UChar_t tower_good[ k_nlayers ][ k_neta ][ k_nphi ];
    static float tower_e[ k_nlayers ][ k_neta ][ k_nphi ];
    static float tower_raw[ k_nlayers ][ k_neta ][ k_nphi ];
    std::vector< float > * jet_pt = nullptr;
    std::vector< float > * jet_eta = nullptr;
    std::vector< float > * jet_phi = nullptr;
    T -> SetBranchStatus( "*", 0 );
    auto enable = [ T ]( const std::string & name, void * address )
    {
        T -> SetBranchStatus( name.c_str(), 1 );
        T -> SetBranchAddress( name.c_str(), address );
    };
    enable( "cent_bin", &cent_bin );
    enable( "zvtx", &zvtx );
    enable( "tower_good", tower_good );
    enable( "evtseq", &evtseq );
    enable( hij_towers ? "tower_e_hij" : "tower_e_raw", tower_e );
    if ( use_jet )
    {
        if ( hij_towers ) { enable( "tower_e_raw", tower_raw ); }
        enable( "jet_rho_r04_pt", &jet_pt );
        enable( "jet_rho_r04_eta", &jet_eta );
        enable( "jet_rho_r04_phi", &jet_phi );
    }

    auto * fout = TFile::Open( ( outfile + ".tmp" ).c_str(), "RECREATE" );
    if ( !fout || fout -> IsZombie() )
    {
        std::cout << "PPG04WeightInput_v3 - cannot write " << outfile << std::endl;
        return 1;
    }
    const char * title = ";Centrality [%];z_{vtx} [cm];#Sigma E'_{T} [GeV]";
    auto * h3 = new TH3F( "h3_cent_z_x", title, 100, 0, 100, 120, -60, 60, sumet_nbins, 0, sumet_max );
    auto * h3jet = new TH3F( "h3_cent_z_xjet", title, 100, 0, 100, 120, -60, 60, sumet_nbins, 0, sumet_max );
    auto * h_config = new TH1D( "h_config", ";;Value", 8, 0, 8 );
    {
        const char * labels[ 8 ] = { "jobs", "hij_towers", "scale_em", "scale_ih", "scale_oh", "sumet_nbins", "sumet_max", "jet_pt_min" };
        const double values[ 8 ] = { 1., have_hij ? 1. : 0., scale[ 0 ], scale[ 1 ], scale[ 2 ], 1. * sumet_nbins, sumet_max, jet_pt_min };
        for ( int i = 0; i < 8; ++i )
        {
            h_config -> GetXaxis() -> SetBinLabel( i + 1, labels[ i ] );
            h_config -> SetBinContent( i + 1, values[ i ] );
        }
    }

    const Long64_t nentries = ( max_events > 0 ) ? std::min( max_events, T -> GetEntries() ) : T -> GetEntries();
    std::cout << "PPG04WeightInput_v3 - " << files.size() << " files, " << nentries << " entries, HIJING-only towers " << have_hij << ", jet target " << use_jet << std::endl;
    Long64_t n_no_cent = 0;
    Long64_t n_no_map = 0;
    static float eta[ k_nlayers ][ k_neta ][ k_nphi ];
    for ( Long64_t entry = 0; entry < nentries; ++entry )
    {
        T -> GetEntry( entry );
        if ( cent_bin < 1 || cent_bin > 100 )
        {
            ++n_no_cent;
            continue;
        }
        double sumet = 0;
        for ( int L = 0; L < k_nlayers; ++L )
        {
            for ( int ieta = 0; ieta < k_neta; ++ieta )
            {
                for ( int iphi = 0; iphi < k_nphi; ++iphi )
                {
                    eta[ L ][ ieta ][ iphi ] = std::asinh( ( geom_z[ L ][ ieta ][ iphi ] - zvtx ) / geom_r[ L ][ ieta ][ iphi ] );
                    if ( tower_good[ L ][ ieta ][ iphi ] )
                    {
                        sumet += scale[ L ] * tower_e[ L ][ ieta ][ iphi ] / std::cosh( eta[ L ][ ieta ][ iphi ] );
                    }
                }
            }
        }
        if ( M )
        {
            M -> GetEntry( entry );
            if ( m_evtseq != evtseq )
            {
                std::cout << "PPG04WeightInput_v3 - entry " << entry << ": evtseq " << evtseq << " in T, " << m_evtseq << " in M" << std::endl;
                return 1;
            }
            if ( !m_matched )
            {
                ++n_no_map;
                continue;
            }
            sumet = m_x_map;
        }
        const double edge = sumet_max * ( 1. - 1e-9 );
        h3 -> Fill( cent_bin - 0.5, zvtx, std::min( edge, std::max( 0., sumet ) ) );
        if ( !use_jet )
        {
            continue;
        }
        int lead = -1;
        for ( unsigned int i = 0; i < jet_pt -> size(); ++i )
        {
            if ( std::abs( jet_eta -> at( i ) ) < 0.7 && jet_pt -> at( i ) > jet_pt_min && ( lead < 0 || jet_pt -> at( i ) > jet_pt -> at( lead ) ) )
            {
                lead = i;
            }
        }
        if ( lead < 0 )
        {
            continue;
        }
        double in_jet = 0;
        const auto & raw = hij_towers ? tower_raw : tower_e;
        for ( int L = 0; L < k_nlayers; ++L )
        {
            for ( int ieta = 0; ieta < k_neta; ++ieta )
            {
                for ( int iphi = 0; iphi < k_nphi; ++iphi )
                {
                    if ( !tower_good[ L ][ ieta ][ iphi ] ) { continue; }
                    const float deta = eta[ L ][ ieta ][ iphi ] - jet_eta -> at( lead );
                    float dphi = geom_phi[ L ][ ieta ][ iphi ] - jet_phi -> at( lead );
                    while ( dphi > M_PI ) { dphi -= 2 * M_PI; }
                    while ( dphi < -M_PI ) { dphi += 2 * M_PI; }
                    if ( deta * deta + dphi * dphi < 0.16 )
                    {
                        in_jet += scale[ L ] * raw[ L ][ ieta ][ iphi ] / std::cosh( eta[ L ][ ieta ][ iphi ] );
                    }
                }
            }
        }
        // data: raw towers minus the jet; simulation: the HIJING-only sum is already without the embedded jet
        const double xjet = have_hij ? sumet : sumet - in_jet;
        h3jet -> Fill( cent_bin - 0.5, zvtx, std::min( edge, std::max( 0., xjet ) ) );
    }

    fout -> Write();
    fout -> Close();
    if ( std::rename( ( outfile + ".tmp" ).c_str(), outfile.c_str() ) != 0 )
    {
        std::cout << "PPG04WeightInput_v3 - cannot rename the output to " << outfile << std::endl;
        return 1;
    }
    std::cout << "PPG04WeightInput_v3 - OK " << nentries << " entries read, " << n_no_cent << " without centrality, " << n_no_map << " without map. Wrote " << outfile << std::endl;
    (void) h_config;
    return 0;
}

#endif  // _PPG04WEIGHTINPUT_V3_C_
