#ifndef _FUN4ALL_PPG04TREE_SIMOO_C_
#define _FUN4ALL_PPG04TREE_SIMOO_C_

// PPG-04 final analysis: O+O simulation tree from the standard run-35 production DSTs
// (PYTHIA8 jets in HIJING O+O 0-15 fm, or minimum-bias HIJING O+O alone).
// Input:  one DST_CALO_CLUSTER file or a ".list" of them. The DST_GLOBAL, DST_MBD_EPD and (mode "embed")
//         DST_TRUTH_JET files of the same segments must be in the same directory under the same name with
//         the type replaced (the condor wrapper copies all of them to the scratch directory).
// Output: PPG04Treev1 tree with the branches of the O+O data tree (no flow chains) plus sim_b, sim_npart,
//         sim_ncoll and, in mode "embed", the truth jets at R = 0.2 - 0.6.
//         sim_segment is the run (35) and sim_half the DST segment for these file names.
// Differences from the Au+Au simulation macro: these DSTs have no HIJING-only towers (no "hij" tower set, no
// HIJING scaling) and no minimum-bias or centrality objects, so MinimumBiasClassifier (O+O, simulation) and
// CentralityReco run here; the truth jets of all radii come from the DST.
// No event selection beyond a valid MBD vertex with |z| < 60 cm; is_minbias is in the tree.
//
//   root -l -b -q 'Fun4All_PPG04Tree_SimOO.C(10, "<DST_CALO_CLUSTER>", "tree.root", "embed", "knee.txt", "smap.root", "ue.root")'

#include <GlobalVariables.C>

#include <PPG04Jets.C>

#include <calotrigger/MinimumBiasClassifier.h>
#include <calotrigger/MinimumBiasInfo.h>

#include <centrality/CentralityReco.h>

#include <ffamodules/CDBInterface.h>
#include <ffamodules/FlagHandler.h>

#include <fun4all/Fun4AllDstInputManager.h>
#include <fun4all/Fun4AllReturnCodes.h>
#include <fun4all/Fun4AllRunNodeInputManager.h>
#include <fun4all/Fun4AllServer.h>

#include <phool/recoConsts.h>

#include <ppg04tree/PPG04Treev1.h>

#include <TSystem.h>

#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

R__LOAD_LIBRARY( libfun4all.so )
R__LOAD_LIBRARY( libffamodules.so )
R__LOAD_LIBRARY( libcalo_io.so )
R__LOAD_LIBRARY( libcalotrigger.so )
R__LOAD_LIBRARY( libcalotrigger_io.so )
R__LOAD_LIBRARY( libcentrality.so )
R__LOAD_LIBRARY( libcentrality_io.so )
R__LOAD_LIBRARY( libeventplaneinfo_io.so )
R__LOAD_LIBRARY( libglobalvertex.so )
R__LOAD_LIBRARY( libmbd_io.so )
R__LOAD_LIBRARY( libjetbase.so )
R__LOAD_LIBRARY( libjetbackground.so )
R__LOAD_LIBRARY( libppg04tree.so )

void Fun4All_PPG04Tree_SimOO(
    const int           nEvents       = 10,
    const std::string & infile        = "DST_CALO_CLUSTER_pythia8_Jet20_sHijing_OO_0_15fm_220kHz_bkg_0_15fm-0000000035-000000.root",
    const std::string & outfile       = "ppg04_tree.root",
    const std::string & mode          = "embed",         // "embed" (with truth jets) or "hijing"
    const std::string & knee_table    = "",              // columns run, knee, ...
    const std::string & smap_payload  = "",
    const std::string & ue_payload    = "",
    const int           sim_run       = 35,
    const float         min_jet_pt    = 5.0,
    const float         min_truth_pt  = 5.0,
    const bool          centrality    = true )
{
    const std::string me = "Fun4All_PPG04Tree_SimOO: ";
    if ( mode != "embed" && mode != "hijing" )
    {
        std::cout << me << "mode " << mode << " unknown" << std::endl;
        gSystem -> Exit( 1 );
    }
    const bool is_embed = ( mode == "embed" );

    std::vector< std::string > files;
    if ( infile.size() > 5 && infile.substr( infile.size() - 5 ) == ".list" )
    {
        std::ifstream in( infile );
        std::string line;
        while ( in >> line )
        {
            files.push_back( line );
        }
    }
    else
    {
        files.push_back( infile );
    }
    if ( files.empty() )
    {
        std::cout << me << "no input in " << infile << std::endl;
        gSystem -> Exit( 1 );
    }
    for ( const auto & f : { knee_table, smap_payload, ue_payload } )
    {
        if ( f.empty() || gSystem -> AccessPathName( f.c_str() ) )
        {
            std::cout << me << "calibration file \"" << f << "\" missing" << std::endl;
            gSystem -> Exit( 1 );
        }
    }
    float run_knee = -1;
    {
        std::ifstream in( knee_table );
        std::string line;
        while ( std::getline( in, line ) )
        {
            std::istringstream ss( line );
            int r = 0;
            double k = -1;
            if ( ( ss >> r >> k ) && r == sim_run )
            {
                run_knee = k;
            }
        }
    }
    if ( !( run_knee > 0 ) )
    {
        std::cout << me << "run " << sim_run << " has no knee in " << knee_table << std::endl;
        gSystem -> Exit( 1 );
    }

    Enable::VERBOSITY = 0;
    auto * se = Fun4AllServer::instance();
    se -> Verbosity( 0 );
    auto * rc = recoConsts::instance();
    rc -> set_StringFlag( "CDB_GLOBALTAG", "MDC2" );
    rc -> set_uint64Flag( "TIMESTAMP", sim_run );
    CDBInterface::instance() -> Verbosity( 0 );
    se -> registerSubsystem( new FlagHandler() );

    // the calorimeter DST first: its input manager gives the file name for sim_segment and sim_half
    std::vector< std::pair< std::string, std::string > > types { { "DST_CALO_CLUSTER", "DSTINPUT" }, { "DST_GLOBAL", "DSTINPUT_GLOBAL" }, { "DST_MBD_EPD", "DSTINPUT_MBDEPD" } };
    if ( is_embed )
    {
        types.emplace_back( "DST_TRUTH_JET", "DSTINPUT_TRUTHJET" );
    }
    const std::string calo_type = "DST_CALO_CLUSTER";
    for ( const auto & [ type, name ] : types )
    {
        auto * in = new Fun4AllDstInputManager( name );
        for ( const auto & f : files )
        {
            std::string sibling = f;
            const auto pos = sibling.rfind( calo_type );
            if ( pos == std::string::npos )
            {
                std::cout << me << f << " is not a DST_CALO_CLUSTER name" << std::endl;
                gSystem -> Exit( 1 );
            }
            sibling.replace( pos, calo_type.size(), type );
            if ( gSystem -> AccessPathName( sibling.c_str() ) )
            {
                std::cout << me << sibling << " missing" << std::endl;
                gSystem -> Exit( 1 );
            }
            in -> AddFile( sibling );
        }
        se -> registerInputManager( in );
    }
    auto * ingeom = new Fun4AllRunNodeInputManager( "DST_GEO" );
    ingeom -> AddFile( CDBInterface::instance() -> getUrl( "calo_geo" ) );
    se -> registerInputManager( ingeom );

    // 1. minimum bias and centrality from the simulated MBD (as in the derivation of the O+O simulation payloads)
    auto * mb = new MinimumBiasClassifier();
    mb -> setSpecies( MinimumBiasInfo::SPECIES::OO );
    mb -> setIsSim( true );
    se -> registerSubsystem( mb );
    if ( centrality )
    {
        se -> registerSubsystem( new CentralityReco() );
    }

    // 2. backgrounds and jets, same chains as the O+O data (no flow)
    PPG04::jet_reco( smap_payload, ue_payload, run_knee, false );

    // 3. tree
    auto * tree = new PPG04Treev1( outfile );
    PPG04::configure_tree( tree, false, min_jet_pt );
    tree -> set_zvtx_max( 60. );
    tree -> set_save_towers( true );
    tree -> set_is_sim( true );
    tree -> set_gl1_node( "" );
    tree -> set_eventplane_node( "" );
    tree -> set_sim_input_manager( "DSTINPUT" );
    if ( is_embed )
    {
        for ( const float radius : PPG04::k_radii )
        {
            const std::string tag = PPG04::radius_tag( radius );
            tree -> add_jet_node( "truth_" + tag, "AntiKt_Truth_" + tag, min_truth_pt );
        }
    }
    for ( const auto & f : files )
    {
        tree -> add_provenance( "input", f );
    }
    tree -> add_provenance( "sample", "sim oo " + mode );
    tree -> add_provenance( "release", gSystem -> Getenv( "OFFLINE_MAIN" ) );
    tree -> add_provenance( "rho_install", gSystem -> Getenv( "PPG04_RHO_INSTALL" ) );
    tree -> add_provenance( "install", gSystem -> Getenv( "INSTALLDIR" ) );
    tree -> add_provenance( "cdbtag", "MDC2" );
    tree -> add_provenance( "selection", "MBD vertex, |z|<60" );
    tree -> add_provenance( "knee_table", knee_table );
    tree -> add_provenance( "knee", std::to_string( run_knee ) );
    tree -> add_provenance( "smap_payload", smap_payload );
    tree -> add_provenance( "ue_payload", ue_payload );
    se -> registerSubsystem( tree );

    const int status = se -> run( nEvents );
    const int nread = se -> EventCounter();
    se -> End();
    CDBInterface::instance() -> Print();
    se -> PrintTimer();
    delete se;
    std::cout << me << nread << " events read, run status " << status << std::endl;
    if ( nread <= 0 || status == Fun4AllReturnCodes::ABORTRUN )
    {
        gSystem -> Exit( 1 );
    }
    std::cout << "Done4All" << std::endl;
    gSystem -> Exit( 0 );
}

#endif
