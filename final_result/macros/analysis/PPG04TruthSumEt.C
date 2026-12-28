#ifndef _PPG04TRUTHSUMET_C_
#define _PPG04TRUTHSUMET_C_

// PPG04TruthSumEt.C -- truth sum E_T of the HIJING event, 2026-12-28.
// First step of the PPG-22 form of the event-activity weight for samples whose trees have no HIJING-only
// towers ( O+O Jet12 / 20 / 30 ): truth sum E_T -> reco sum E'_T map from min-bias HIJING, applied to the HIJING
// event under the embedded PYTHIA jet ( as in PPG-14, hijing_truth_sumet_v2.C; own code ).
//
// Input:  a G4Hits ( or DST_TRUTH_G4HIT ) file or a list of them; only DST#PHHepMCGenEventMap and
//         DST#EventHeader are read as plain branches ( no Fun4All ).
// Output: tree "H", one entry per event:
//         segment ( from the file name ), entry, evtseq, n_genevt, embid, b [fm], npart, vtx_z [cm], n_fs,
//         et_eta      sum E_T of the final-state particles with |eta| < 1.1 ( eta of the momentum )
//         et_vtx[3]   sum E_T of the particles that point from their production vertex into the tower
//                     acceptance of the EMCal / IHCal / OHCal ( straight line to the radius R, |z| < Z )
// Definition: the HIJING GenEvent = the one with the lowest non-negative embedding id ( min bias: the only
// one; embedded: the background event, not the PYTHIA event; pileup events, if stored, have negative ids ),
// HepMC status 1, no neutrinos, no threshold, E_T = E / cosh( eta ).
// The acceptance moves with the vertex as the tower sums of the trees do ( eta seen from the event vertex ).
// Built standalone ( cling fails on the HepMC2 / HepMC3 dictionary clash of the release ):
//   g++ -O2 -std=c++17 -o ppg04truth PPG04TruthSumEt.C -I$OFFLINE_MAIN/include $( root-config --cflags --libs )
//       -L$OFFLINE_MAIN/lib -lphhepmc_io -lffaobjects -lHepMC
//   ./ppg04truth g4hits.list truth.root [max events]

#include <phhepmc/PHHepMCGenEvent.h>
#include <phhepmc/PHHepMCGenEventMap.h>

#include <ffaobjects/EventHeader.h>

#include <HepMC/GenEvent.h>
#include <HepMC/HeavyIon.h>

#include <TFile.h>
#include <TTree.h>

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>

namespace PPG04TS
{
    const int k_nlayers = 3;
    // radius and half length [cm] of the tower acceptance, EMCal / IHCal / OHCal ( PPG-14 AnaUtils::accept_jet_eta )
    const double k_r[ k_nlayers ] = { 93.5, 127.503, 225.87 };
    const double k_z[ k_nlayers ] = { 130.23, 170.299, 301.683 };
}  // namespace PPG04TS

int PPG04TruthSumEt( const std::string & infile  = "g4hits.list",
                     const std::string & outfile = "ppg04truth.root",
                     const Long64_t max_events   = -1 )
{
    using namespace PPG04TS;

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
        std::cout << "PPG04TruthSumEt - no input files in " << infile << std::endl;
        return 1;
    }

    auto * fout = TFile::Open( ( outfile + ".tmp" ).c_str(), "RECREATE" );
    if ( !fout || fout -> IsZombie() )
    {
        std::cout << "PPG04TruthSumEt - cannot write " << outfile << std::endl;
        return 1;
    }
    int segment = -1;
    int entry = -1;
    int evtseq = -1;
    int n_genevt = 0;
    int embid = -999;
    int npart = -1;
    int n_fs = 0;
    float b = -1;
    float vtx_z = 0;
    float et_eta = 0;
    float et_vtx[ k_nlayers ] = { 0, 0, 0 };
    auto * H = new TTree( "H", "HIJING truth sum E_T" );
    H -> Branch( "segment", &segment, "segment/I" );
    H -> Branch( "entry", &entry, "entry/I" );
    H -> Branch( "evtseq", &evtseq, "evtseq/I" );
    H -> Branch( "n_genevt", &n_genevt, "n_genevt/I" );
    H -> Branch( "embid", &embid, "embid/I" );
    H -> Branch( "b", &b, "b/F" );
    H -> Branch( "npart", &npart, "npart/I" );
    H -> Branch( "vtx_z", &vtx_z, "vtx_z/F" );
    H -> Branch( "n_fs", &n_fs, "n_fs/I" );
    H -> Branch( "et_eta", &et_eta, "et_eta/F" );
    H -> Branch( "et_vtx", et_vtx, "et_vtx[3]/F" );

    Long64_t n_total = 0;
    for ( const auto & name : files )
    {
        if ( max_events > 0 && n_total >= max_events ) { break; }
        const auto dash = name.rfind( '-' );
        segment = ( dash == std::string::npos ) ? -1 : std::atoi( name.substr( dash + 1, 6 ).c_str() );
        auto * fin = TFile::Open( name.c_str() );
        if ( !fin || fin -> IsZombie() )
        {
            std::cout << "PPG04TruthSumEt - cannot open " << name << std::endl;
            return 1;
        }
        auto * T = dynamic_cast< TTree * >( fin -> Get( "T" ) );
        if ( !T || !T -> GetBranch( "DST#PHHepMCGenEventMap" ) || !T -> GetBranch( "DST#EventHeader" ) )
        {
            std::cout << "PPG04TruthSumEt - no HepMC map or event header in " << name << std::endl;
            return 1;
        }
        PHHepMCGenEventMap * genmap = nullptr;
        EventHeader * header = nullptr;
        T -> SetBranchStatus( "*", 0 );
        T -> SetBranchStatus( "DST#PHHepMCGenEventMap*", 1 );
        T -> SetBranchStatus( "DST#EventHeader*", 1 );
        T -> SetBranchAddress( "DST#PHHepMCGenEventMap", &genmap );
        T -> SetBranchAddress( "DST#EventHeader", &header );
        for ( Long64_t i = 0; i < T -> GetEntries(); ++i )
        {
            if ( max_events > 0 && n_total >= max_events ) { break; }
            T -> GetEntry( i );
            if ( !genmap || !header || genmap -> size() == 0 )
            {
                std::cout << "PPG04TruthSumEt - no GenEvent in " << name << " entry " << i << std::endl;
                return 1;
            }
            entry = i;
            evtseq = header -> get_EvtSequence();
            n_genevt = genmap -> size();
            const PHHepMCGenEvent * hijing = nullptr;
            for ( auto it = genmap -> begin(); it != genmap -> end(); ++it )
            {
                const int id = it -> second -> get_embedding_id();
                if ( id >= 0 && ( !hijing || id < hijing -> get_embedding_id() ) ) { hijing = it -> second; }
            }
            if ( !hijing || !hijing -> getEvent() )
            {
                std::cout << "PPG04TruthSumEt - no HIJING GenEvent in " << name << " entry " << i << std::endl;
                return 1;
            }
            const auto * event = hijing -> getEvent();
            embid = hijing -> get_embedding_id();
            vtx_z = hijing -> get_collision_vertex().z();
            b = -1;
            npart = -1;
            if ( event -> heavy_ion() )
            {
                b = event -> heavy_ion() -> impact_parameter();
                npart = event -> heavy_ion() -> Npart_proj() + event -> heavy_ion() -> Npart_targ();
            }
            n_fs = 0;
            et_eta = 0;
            for ( auto & x : et_vtx ) { x = 0; }
            for ( auto it = event -> particles_begin(); it != event -> particles_end(); ++it )
            {
                const auto * particle = *it;
                if ( particle -> status() != 1 ) { continue; }
                const int pdg = std::abs( particle -> pdg_id() );
                if ( pdg == 12 || pdg == 14 || pdg == 16 ) { continue; }
                const auto & p = particle -> momentum();
                if ( p.perp() <= 0 ) { continue; }
                const double eta = p.pseudoRapidity();
                const double et = p.e() / std::cosh( eta );
                if ( std::abs( eta ) < 1.1 )
                {
                    et_eta += et;
                    ++n_fs;
                }
                // production point: collision vertex [cm] + HepMC production vertex [mm]
                double z0 = vtx_z;
                double r0 = 0;
                if ( const auto * vertex = particle -> production_vertex() )
                {
                    z0 += 0.1 * vertex -> position().z();
                    r0 = 0.1 * vertex -> position().perp();
                }
                for ( int L = 0; L < k_nlayers; ++L )
                {
                    if ( r0 < k_r[ L ] && std::abs( z0 + ( k_r[ L ] - r0 ) * std::sinh( eta ) ) < k_z[ L ] ) { et_vtx[ L ] += et; }
                }
            }
            fout -> cd();
            H -> Fill();
            ++n_total;
        }
        fin -> Close();
    }

    fout -> cd();
    H -> Write();
    fout -> Close();
    if ( std::rename( ( outfile + ".tmp" ).c_str(), outfile.c_str() ) != 0 )
    {
        std::cout << "PPG04TruthSumEt - cannot rename the output to " << outfile << std::endl;
        return 1;
    }
    std::cout << "PPG04TruthSumEt - OK " << files.size() << " files, " << n_total << " events. Wrote " << outfile << std::endl;
    return 0;
}

#ifndef __CLING__
int main( int argc, char ** argv )
{
    if ( argc < 3 )
    {
        std::cout << "Usage: ppg04truth <file or list> <output> [max events]" << std::endl;
        return 1;
    }
    return PPG04TruthSumEt( argv[ 1 ], argv[ 2 ], argc > 3 ? std::atoll( argv[ 3 ] ) : -1 );
}
#endif

#endif  // _PPG04TRUTHSUMET_C_
