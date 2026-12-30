#ifndef _FUN4ALL_PPG04TREE_DATARHOVAR_C_
#define _FUN4ALL_PPG04TREE_DATARHOVAR_C_

// PPG-04 final analysis: data tree for the random-cone and calorimeter-window measurements.
// Input:  DST_CALOFITTING ana588_pcdb004_v001 segments of one run (a file or a ".list").
// Output: PPG04Treev1 tree (event quantities, tower maps of every background method, one random cone
//         axis per event at R = 0.2 - 0.6, jets at R = 0.2 - 0.6).
// Environment: setup.sh (ana.589, calo004, frozen rho candidate 6 install).
//
// Event selection = PPG-14 v5 (Fun4All_DijetTree_Data_v5.C of ppg14), module for module:
//   minimum bias, |z_MBD| < 60 cm, |t0 - t0(run)| < 7.5 ns (main + satellite bunches, class in the tree),
//   GL1 scaled bits 10, 12, 13 or 14, MBD TDC-flag veto.
// Backgrounds: two-pass rho (candidate 6) with the v4 payloads by path, with and without sEPD flow;
// iterative without flow and with sEPD flow. See macros/fun4all/common/PPG04Jets.C.
//
//   root -l -b -q 'Fun4All_PPG04Tree_DataRhoVar.C(10, "<DST>", "tree.root", "knee.txt", "smap.root", "ue.root", "ep.root")'

#include <GlobalVariables.C>

#include <Calo_Calib.C>
#include <PPG04Jets.C>

#include <caloreco/CaloTowerCalib.h>

#include <calotrigger/MinimumBiasClassifier.h>
#include <calotrigger/MinimumBiasInfo.h>

#include <centrality/CentralityReco.h>

#include <epd/EpdReco.h>

#include <eventplaneinfo/EventPlaneReco.h>

#include <ffamodules/CDBInterface.h>
#include <ffamodules/FlagHandler.h>

#include <fun4all/Fun4AllDstInputManager.h>
#include <fun4all/Fun4AllReturnCodes.h>
#include <fun4all/Fun4AllServer.h>
#include <fun4all/Fun4AllUtils.h>

#include <globalvertex/GlobalVertex.h>
#include <globalvertex/GlobalVertexReco.h>

#include <mbskim/MBSkimFilter.h>

#include <mbd/MbdReco.h>

#include <myana/RhoUECalibEventVeto.h>

#include <phool/recoConsts.h>

#include <ppg04tree/PPG04Treev1.h>

#include <rhocalsel/RhoCalMinBiasSelect.h>

#include <zdcinfo/ZdcReco.h>

#include <TSystem.h>

#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

R__LOAD_LIBRARY( libfun4all.so )
R__LOAD_LIBRARY( libffamodules.so )
R__LOAD_LIBRARY( libcalo_reco.so )
R__LOAD_LIBRARY( libcalotrigger.so )
R__LOAD_LIBRARY( libcentrality.so )
R__LOAD_LIBRARY( libepd.so )
R__LOAD_LIBRARY( libeventplaneinfo.so )
R__LOAD_LIBRARY( libglobalvertex.so )
R__LOAD_LIBRARY( libmbd.so )
R__LOAD_LIBRARY( libzdcinfo.so )
R__LOAD_LIBRARY( libjetbase.so )
R__LOAD_LIBRARY( libjetbackground.so )
R__LOAD_LIBRARY( librhocalsel.so )
R__LOAD_LIBRARY( libmbskim.so )
R__LOAD_LIBRARY( libmyana.so )
R__LOAD_LIBRARY( libppg04tree.so )

void Fun4All_PPG04Tree_DataRhoVar(
    const int           nEvents       = 10,
    const std::string & infile        = "DST_CALOFITTING_run2auau_ana588_pcdb004_v001-00054912-00000.root",
    const std::string & outfile       = "ppg04_tree.root",
    const std::string & knee_table    = "",              // columns run, knee, ..., t0 (column 8)
    const std::string & smap_payload  = "",
    const std::string & ue_payload    = "",
    const std::string & ep_payload    = "",              // sEPD event-plane calibration of the run (Au+Au)
    const std::string & species       = "auau",          // "auau" or "oo"
    const std::string & count_table   = "",
    const std::string & cdbtag        = "calo004",
    const std::string & trigger_bits  = "10,12,13,14",
    const float         min_jet_pt    = 5.0,
    const int           omit_nhardest = 2,               // hardest kT jets left out of rho ( both passes )
    const float         excl_pt       = 7.0 )            // pT of the pass-1 R = 0.2 jets whose towers are excluded
{
    const std::string me = "Fun4All_PPG04Tree_DataRhoVar: ";
    if ( species != "auau" && species != "oo" )
    {
        std::cout << me << "species " << species << " unknown" << std::endl;
        gSystem -> Exit( 1 );
    }
    const bool is_auau = ( species == "auau" );
    const std::string dst_type = is_auau ? "DST_CALOFITTING_run2auau_ana588_pcdb004" : "DST_CALOFITTING_run3oo_ana588_pcdb004";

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
    const auto runseg = Fun4AllUtils::GetRunSegment( files.front() );
    for ( const auto & f : files )
    {
        if ( f.find( dst_type ) == std::string::npos || Fun4AllUtils::GetRunSegment( f ).first != runseg.first )
        {
            std::cout << me << f << " is not a " << dst_type << " file of run " << runseg.first << std::endl;
            gSystem -> Exit( 1 );
        }
    }

    // every payload must exist and the run needs its own knee: no silent fallback
    std::vector< std::string > payloads { knee_table, smap_payload, ue_payload };
    if ( is_auau )
    {
        payloads.push_back( ep_payload );
    }
    for ( const auto & f : payloads )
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
            if ( ( ss >> r >> k ) && r == runseg.first )
            {
                run_knee = k;
            }
        }
    }
    if ( !( run_knee > 0 ) )
    {
        std::cout << me << "run " << runseg.first << " has no knee in " << knee_table << std::endl;
        gSystem -> Exit( 1 );
    }

    Enable::VERBOSITY = 0;
    auto * se = Fun4AllServer::instance();
    se -> Verbosity( 0 );
    auto * rc = recoConsts::instance();
    rc -> set_StringFlag( "CDB_GLOBALTAG", cdbtag );
    rc -> set_uint64Flag( "TIMESTAMP", runseg.first );
    CDBInterface::instance() -> Verbosity( 0 );
    se -> registerSubsystem( new FlagHandler() );
    auto * in = new Fun4AllDstInputManager( "DSTINPUT" );
    for ( const auto & f : files )
    {
        in -> AddFile( f );
    }
    se -> registerInputManager( in );

    // 1. MBD, ZDC, vertex, minimum bias
    se -> registerSubsystem( new MbdReco() );
    auto * zdcreco = new ZdcReco();
    zdcreco -> set_zdc1_cut( 0.0 );
    zdcreco -> set_zdc2_cut( 0.0 );
    se -> registerSubsystem( zdcreco );
    se -> registerSubsystem( new GlobalVertexReco() );
    auto * mb = new MinimumBiasClassifier();
    mb -> setSpecies( is_auau ? MinimumBiasInfo::SPECIES::AUAU : MinimumBiasInfo::SPECIES::OO );
    se -> registerSubsystem( mb );

    // 2. event selection, before any calorimeter reconstruction
    auto * veto = new RhoUECalibEventVeto();
    veto -> set_require_minbias( true );
    veto -> set_vertex_type( GlobalVertex::MBD );
    veto -> set_zvtx_max( 60. );
    veto -> set_main_bunch( true );
    veto -> set_t0_window( 7.5 );
    veto -> set_accept_satellites( true );
    veto -> set_t0_table( knee_table );
    veto -> set_tag_bunch_class( true );
    veto -> set_bunch_class_windows( 2.5, 7.5 );
    veto -> set_offband_cut( -1 );
    se -> registerSubsystem( veto );

    std::vector< int > bits;
    std::stringstream bit_list( trigger_bits );
    for ( std::string b; std::getline( bit_list, b, ',' ); )
    {
        bits.push_back( std::stoi( b ) );
    }
    auto * sel = new RhoCalMinBiasSelect();
    sel -> set_trigger_bits( bits );
    sel -> set_use_classifier( true );
    sel -> add_class( "allt0", RhoCalMinBiasSelect::ALLT0 );
    se -> registerSubsystem( sel );
    auto * filter = new MBSkimFilter();
    filter -> set_minbias_node( RhoCalMinBiasSelect::node_name( "allt0" ) );
    filter -> set_trigger_bits( bits );
    filter -> set_use_classifier( true );
    filter -> set_zmax( 60. );
    filter -> set_tdc_flag_cut( true );
    filter -> set_hit_charge( 0.5 );
    filter -> set_bunch_cut( false );
    filter -> set_count_table( count_table );
    filter -> set_label( "PPG04Tree_Data" );
    se -> registerSubsystem( filter );

    // 3. centrality, sEPD event plane (Au+Au: calibration of the run by path, abort without it)
    se -> registerSubsystem( new CentralityReco() );
    if ( is_auau )
    {
        se -> registerSubsystem( new EpdReco() );
        auto * epreco = new EventPlaneReco();
        epreco -> set_directURL_EventPlaneCalib( ep_payload );
        epreco -> set_doAbortNoEventPlaneCalib( true );
        se -> registerSubsystem( epreco );
    }

    // 4. calorimeters. The DST has TOWERS_ZDC and no ZDC packet: the ZDC builder of Calo_Calib.C is taken out
    Process_Calo_Calib();
    if ( auto * zdcbuilder = se -> getSubsysReco( "ZDCBUILDER" ) )
    {
        se -> unregisterSubsystem( zdcbuilder );
    }
    for ( const char * name : { "CEMCCALIB", "HCALOUT", "HCALIN" } )
    {
        auto * calib = dynamic_cast< CaloTowerCalib * >( se -> getSubsysReco( name ) );
        if ( !calib )
        {
            std::cout << me << "no CaloTowerCalib " << name << std::endl;
            gSystem -> Exit( 1 );
        }
        calib -> set_doZScrosscalib( true );
        calib -> set_doAbortNoZSCalib( true );
    }

    // 5. backgrounds and jets
    // rho variation: the exclusion pT is read by HIJetReco() from the namespace, the number of omitted
    // hardest jets is set on the six rho modules after they are registered. Payloads stay the default ones.
    HIJETS::rho_sub_exclusion_pt = excl_pt;
    PPG04::jet_reco( smap_payload, ue_payload, run_knee, is_auau );
    for ( const std::string & name : { "DetermineTowerRho_Pass1_CEMC", "DetermineTowerRho_Pass1_HCALIN", "DetermineTowerRho_Pass1_HCALOUT", "DetermineTowerRho_CEMC", "DetermineTowerRho_HCALIN", "DetermineTowerRho_HCALOUT" } )
    {
        auto * rho_module = dynamic_cast< DetermineTowerRho * >( se -> getSubsysReco( name ) );
        if ( !rho_module )
        {
            std::cout << me << "no " << name << std::endl;
            gSystem -> Exit( 1 );
        }
        rho_module -> set_omit_nhardest( omit_nhardest );
    }
    std::cout << me << "rho variation omit_nhardest " << omit_nhardest << " exclusion pT " << excl_pt << std::endl;

    // 6. tree
    auto * tree = new PPG04Treev1( outfile );
    PPG04::configure_tree( tree, is_auau, min_jet_pt );
    tree -> set_zvtx_max( 60. );
    tree -> set_save_towers( true );
    tree -> set_is_sim( false );
    if ( !is_auau )
    {
        tree -> set_eventplane_node( "" );
    }
    for ( const auto & f : files )
    {
        tree -> add_provenance( "input", f );
    }
    tree -> add_provenance( "sample", "data " + species );
    tree -> add_provenance( "release", gSystem -> Getenv( "OFFLINE_MAIN" ) );
    tree -> add_provenance( "rho_install", gSystem -> Getenv( "PPG04_RHO_INSTALL" ) );
    tree -> add_provenance( "install", gSystem -> Getenv( "INSTALLDIR" ) );
    tree -> add_provenance( "cdbtag", cdbtag );
    tree -> add_provenance( "selection", "minbias, |z|<60, |t0|<7.5, GL1 " + trigger_bits + ", TDC flag" );
    tree -> add_provenance( "knee_table", knee_table );
    tree -> add_provenance( "knee", std::to_string( run_knee ) );
    tree -> add_provenance( "smap_payload", smap_payload );
    tree -> add_provenance( "ue_payload", ue_payload );
    tree -> add_provenance( "ep_payload", ep_payload );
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
