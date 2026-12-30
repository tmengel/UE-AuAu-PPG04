// PPG04TruthPsi.C ( 2026-12-30 )
// Generator-level symmetry-plane angles of the Au+Au simulation ( run 31, HIJING with the flow afterburner ): the
// simulation trees keep only the reconstructed sEPD plane, the angles of the afterburner are in the EventHeader of
// the input DSTs. This macro reads the EventHeader branch of the DST tree directly ( no Fun4All, one small branch per
// file ) and writes one row per event, to be joined to the trees on ( sim_segment, sim_half, evtseq ).
//
// Input:  text file with one DST per line; segment and half are parsed from the file name
//         ( ...-<segment 6 digits>-<half>.root, as in PPG04Treev1 ).
// Output: tree "P": sim_segment, sim_half, evtseq, psi[6] ( Psi_1 ... Psi_6 of the afterburner ), rplane ( HIJING
//         reaction-plane angle ), sim_b.
// Run: root -l -b -q 'macros/analysis/PPG04TruthPsi.C("dst.list","truthpsi.root")'

#ifndef _PPG04TRUTHPSI_C_
#define _PPG04TRUTHPSI_C_

#include <ffaobjects/EventHeader.h>

#include <TFile.h>
#include <TTree.h>

#include <cmath>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>

R__LOAD_LIBRARY( libffaobjects.so )

int PPG04TruthPsi( const std::string & inlist  = "dst.list",
                   const std::string & outfile = "truthpsi.root" )
{
    std::vector< std::string > files;
    {
        std::ifstream list( inlist );
        std::string line;
        while ( std::getline( list, line ) )
        {
            if ( !line.empty() ) { files.push_back( line ); }
        }
    }
    if ( files.empty() )
    {
        std::cout << "PPG04TruthPsi - no input files in " << inlist << std::endl;
        return 1;
    }

    auto * fout = TFile::Open( outfile.c_str(), "RECREATE" );
    if ( !fout || fout -> IsZombie() )
    {
        std::cout << "PPG04TruthPsi - cannot write " << outfile << std::endl;
        return 1;
    }
    int sim_segment = -1;
    int sim_half = -1;
    int evtseq = -1;
    float psi[ 6 ] {};
    float rplane = 0;
    float sim_b = 0;
    auto * P = new TTree( "P", "generator-level plane angles" );
    P -> Branch( "sim_segment", &sim_segment, "sim_segment/I" );
    P -> Branch( "sim_half", &sim_half, "sim_half/I" );
    P -> Branch( "evtseq", &evtseq, "evtseq/I" );
    P -> Branch( "psi", psi, "psi[6]/F" );
    P -> Branch( "rplane", &rplane, "rplane/F" );
    P -> Branch( "sim_b", &sim_b, "sim_b/F" );

    Long64_t n_bad = 0;
    int n_files_bad = 0;
    for ( const auto & name : files )
    {
        const size_t dot = name.rfind( ".root" );
        const size_t dash2 = name.rfind( '-', dot );
        const size_t dash1 = ( dash2 == std::string::npos || dash2 == 0 ) ? std::string::npos : name.rfind( '-', dash2 - 1 );
        if ( dot == std::string::npos || dash1 == std::string::npos )
        {
            std::cout << "PPG04TruthPsi - cannot parse " << name << std::endl;
            ++n_files_bad;
            continue;
        }
        sim_segment = std::stoi( name.substr( dash1 + 1, dash2 - dash1 - 1 ) );
        sim_half = std::stoi( name.substr( dash2 + 1, dot - dash2 - 1 ) );

        auto * f = TFile::Open( name.c_str() );
        auto * t = ( f && !f -> IsZombie() ) ? dynamic_cast< TTree * >( f -> Get( "T" ) ) : nullptr;
        if ( !t || !t -> GetBranch( "DST#EventHeader" ) )
        {
            std::cout << "PPG04TruthPsi - no tree or EventHeader in " << name << std::endl;
            ++n_files_bad;
            continue;
        }
        t -> SetBranchStatus( "*", 0 );
        t -> SetBranchStatus( "DST#EventHeader*", 1 );
        EventHeader * header = nullptr;
        t -> SetBranchAddress( "DST#EventHeader", &header );
        for ( Long64_t i = 0; i < t -> GetEntries(); ++i )
        {
            t -> GetEntry( i );
            evtseq = header -> get_EvtSequence();
            for ( int n = 1; n <= 6; ++n )
            {
                psi[ n - 1 ] = header -> get_FlowPsiN( n );
            }
            rplane = header -> get_EventPlaneAngle();
            sim_b = header -> get_ImpactParameter();
            if ( !std::isfinite( psi[ 1 ] ) || !std::isfinite( psi[ 2 ] ) ) { ++n_bad; }
            P -> Fill();
        }
        t -> ResetBranchAddresses();
        delete header;
        f -> Close();
        delete f;
    }
    fout -> cd();
    P -> Write();
    const Long64_t n_rows = P -> GetEntries();
    fout -> Close();
    std::cout << "PPG04TruthPsi - files " << files.size() << ", bad files " << n_files_bad << ", rows " << n_rows << ", rows without Psi_2 / Psi_3 " << n_bad << std::endl;
    std::cout << "Wrote " << outfile << std::endl;
    const bool ok = ( n_files_bad == 0 && n_bad == 0 && n_rows > 0 );
    if ( ok ) { std::cout << "OK PPG04TruthPsi" << std::endl; }
    return ok ? 0 : 1;
}

#endif
