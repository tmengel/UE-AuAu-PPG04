#ifndef _FUN4ALL_PPG04TREE_SIM_C_
#define _FUN4ALL_PPG04TREE_SIM_C_

// PPG-04 final analysis: simulation tree from the PYTHIA8-in-HIJING DSTs (run 31, DST_EMBEDCALO_<sample>_sHijing).
// Input:  one DST or a ".list" of them. The DST holds the calibrated towers of the embedded event
//         (TOWERINFO_CALIB_*) and of the HIJING event alone with the same noise (TOWERINFO_CALIB_HIJ_*), the
//         MBD, vertex, minimum-bias, centrality and sEPD event-plane objects of the HIJING event, and the
//         truth jets at R = 0.2 and 0.4.
// Output: PPG04Treev1 tree with the branches of the data tree (same background chains, PPG04Jets.C) plus
//         sim_b, sim_npart, sim_ncoll, sim_segment, sim_half.
//   mode "embed":  towers = PYTHIA + HIJING. Extra tower set "hij" (HIJING alone, unsubtracted), so that
//                  raw - hij is the PYTHIA deposit per tower; truth jets truth_r02 and truth_r04. Truth jets
//                  of the other radii: join truth_regen trees on (sim_segment, sim_half, evtseq).
//   mode "hijing": towers = HIJING alone = minimum-bias HIJING (b = 0 - 20 fm). The jet samples share the
//                  HIJING events, so this mode is run on the DSTs of one sample only.
// HIJING scale s_cemc, s_ihcal, s_ohcal: E -> PYTHIA + s x HIJING per layer (1 = as generated). The UE payload
// must be the one derived with the same scales.
// No event selection beyond a valid MBD vertex with |z| < 60 cm; is_minbias of the DST is in the tree.
// No GL1, ZDC or MBD PMT information in these DSTs: those branches are absent or at their defaults.
//
//   root -l -b -q 'Fun4All_PPG04Tree_Sim.C(10, "<DST>", "tree.root", "embed", "knee.txt", "smap.root", "ue.root")'

#include <GlobalVariables.C>

#include <PPG04Jets.C>

#include <ffamodules/CDBInterface.h>
#include <ffamodules/FlagHandler.h>

#include <fun4all/Fun4AllDstInputManager.h>
#include <fun4all/Fun4AllReturnCodes.h>
#include <fun4all/Fun4AllRunNodeInputManager.h>
#include <fun4all/Fun4AllServer.h>

#include <jetbackground/RetowerCEMC.h>

#include <phool/recoConsts.h>

#include <ppg04tree/PPG04HijingMixv1.h>
#include <ppg04tree/PPG04Treev1.h>

#include <TSystem.h>

#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

R__LOAD_LIBRARY( libfun4all.so )
R__LOAD_LIBRARY( libffamodules.so )
R__LOAD_LIBRARY( libcalo_io.so )
R__LOAD_LIBRARY( libcalotrigger_io.so )
R__LOAD_LIBRARY( libcentrality_io.so )
R__LOAD_LIBRARY( libeventplaneinfo_io.so )
R__LOAD_LIBRARY( libglobalvertex.so )
R__LOAD_LIBRARY( libmbd_io.so )
R__LOAD_LIBRARY( libjetbase.so )
R__LOAD_LIBRARY( libjetbackground.so )
R__LOAD_LIBRARY( libppg04tree.so )

void Fun4All_PPG04Tree_Sim(
    const int           nEvents       = 10,
    const std::string & infile        = "DST_EMBEDCALO_Jet30_sHijing_0_20fm-0000000031-000000-0.root",
    const std::string & outfile       = "ppg04_tree.root",
    const std::string & mode          = "embed",         // "embed" or "hijing"
    const std::string & knee_table    = "",              // columns run, knee, ...
    const std::string & smap_payload  = "",
    const std::string & ue_payload    = "",
    const float         s_cemc        = 1.0,
    const float         s_ihcal       = 1.0,
    const float         s_ohcal       = 1.0,
    const int           sim_run       = 31,
    const float         min_jet_pt    = 5.0,
    const float         min_truth_pt  = 5.0 )
{
    const std::string me = "Fun4All_PPG04Tree_Sim: ";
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
    auto * in = new Fun4AllDstInputManager( "DSTINPUT" );
    for ( const auto & f : files )
    {
        in -> AddFile( f );
    }
    se -> registerInputManager( in );
    auto * ingeom = new Fun4AllRunNodeInputManager( "DST_GEO" );
    ingeom -> AddFile( CDBInterface::instance() -> getUrl( "calo_geo" ) );
    se -> registerInputManager( ingeom );

    // 1. towers of the event: PYTHIA + s x HIJING (embed) or s x HIJING (hijing), in place
    auto * mix = new PPG04HijingMixv1();
    mix -> set_tower_prefix( "TOWERINFO_CALIB" );
    mix -> set_hijing_prefix( "TOWERINFO_CALIB_HIJ" );
    mix -> set_signal_weight( is_embed ? 1.0 : 0.0 );
    mix -> set_hijing_scales( s_cemc, s_ihcal, s_ohcal );
    se -> registerSubsystem( mix );

    // 2. backgrounds and jets, same chains as data; event plane from the DST
    PPG04::jet_reco( smap_payload, ue_payload, run_knee, true );

    // 3. the HIJING-only EMCal on the HCal grid, same settings as the retowering of HIJetReco()
    if ( is_embed )
    {
        auto * retower = new RetowerCEMC( "RetowerCEMC_HIJ" );
        retower -> set_towerinfo( true );
        retower -> set_frac_cut( 1 );
        retower -> set_mask_fully_dead( HIJETS::retower_mask_fully_dead );
        retower -> set_do_rescale( false );
        retower -> set_towerNodePrefix( "TOWERINFO_CALIB_HIJ" );
        se -> registerSubsystem( retower );
    }

    // 4. tree
    auto * tree = new PPG04Treev1( outfile );
    PPG04::configure_tree( tree, true, min_jet_pt );
    tree -> set_zvtx_max( 60. );
    tree -> set_save_towers( true );
    tree -> set_is_sim( true );
    tree -> set_gl1_node( "" );
    tree -> set_sim_input_manager( "DSTINPUT" );
    if ( is_embed )
    {
        tree -> add_tower_set( "hij", "TOWERINFO_CALIB_HIJ" );
        tree -> add_jet_node( "truth_r02", "AntiKt_Truth_r02", min_truth_pt );
        tree -> add_jet_node( "truth_r04", "AntiKt_Truth_r04", min_truth_pt );
    }
    for ( const auto & f : files )
    {
        tree -> add_provenance( "input", f );
    }
    tree -> add_provenance( "sample", "sim " + mode );
    tree -> add_provenance( "release", gSystem -> Getenv( "OFFLINE_MAIN" ) );
    tree -> add_provenance( "rho_install", gSystem -> Getenv( "PPG04_RHO_INSTALL" ) );
    tree -> add_provenance( "install", gSystem -> Getenv( "INSTALLDIR" ) );
    tree -> add_provenance( "cdbtag", "MDC2" );
    tree -> add_provenance( "selection", "MBD vertex, |z|<60" );
    tree -> add_provenance( "knee_table", knee_table );
    tree -> add_provenance( "knee", std::to_string( run_knee ) );
    tree -> add_provenance( "smap_payload", smap_payload );
    tree -> add_provenance( "ue_payload", ue_payload );
    tree -> add_provenance( "hijing_scale", std::to_string( s_cemc ) + " " + std::to_string( s_ihcal ) + " " + std::to_string( s_ohcal ) );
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
