#ifndef _FUN4ALL_PPG04TREE_OVERLAY_C_
#define _FUN4ALL_PPG04TREE_OVERLAY_C_

// PPG-04 final analysis: tree of PYTHIA jets embedded at waveform level into minimum-bias data.
// Inputs (same data events, synchronised by the Sync object the embedding copied from the data):
//   embed DST  Fun4All_PPG04Overlay_Embed.C: TOWERS_CEMC/HCALIN/HCALOUT refitted from data + simulation waveforms
//              (software zero suppression 60/30/15 ADC), truth jets R = 0.2 - 0.6, Sync and EventHeader of the data.
//   event DST  Fun4All_PPG04Overlay_Prep.C: GL1 packet, MbdRawContainer, TOWERS_SEPD, TOWERS_ZDC of the selected
//              data events. The embed DST holds a contiguous subset of them and is the master of the
//              synchronisation, so it is registered first.
// Output: PPG04Treev1 tree, same branches as the data tree plus truth jets truth_r02 ... truth_r06.
//
// From the event DST on this is the data macro (Fun4All_PPG04Tree_Data.C) module for module: MBD, vertex, minimum
// bias, PPG-14 v5 selection, centrality and sEPD event plane are rebuilt from the data alone (no simulated MBD or
// sEPD signal is added), the towers are calibrated with the data calibrations of the run (calo004), and the
// backgrounds use the data payloads. The embed DST has no run node, so geometry and flags are those of the data.
//
//   root -l -b -q 'Fun4All_PPG04Tree_Overlay.C(0, "<embed DST>", "<event DST>", 54911, "tree.root", "knee.txt", "smap.root", "ue.root", "ep.root")'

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

void Fun4All_PPG04Tree_Overlay(
    const int           nEvents       = 0,
    const std::string & embed_file    = "DST_PPG04_OVERLAY_EMBED.root",
    const std::string & event_file    = "DST_PPG04_OVERLAY_EVENT.root",
    const int           run           = 54911,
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
    const float         min_truth_pt  = 5.0,
    const std::string & sample        = "" )             // provenance only, e.g. "Jet10 seed 1001"
{
    const std::string me = "Fun4All_PPG04Tree_Overlay: ";
    if ( species != "auau" && species != "oo" )
    {
        std::cout << me << "species " << species << " unknown" << std::endl;
        gSystem -> Exit( 1 );
    }
    const bool is_auau = ( species == "auau" );
    for ( const auto & f : { embed_file, event_file } )
    {
        if ( gSystem -> AccessPathName( f.c_str() ) )
        {
            std::cout << me << "input \"" << f << "\" missing" << std::endl;
            gSystem -> Exit( 1 );
        }
    }
    if ( run <= 0 )
    {
        std::cout << me << "run " << run << " invalid" << std::endl;
        gSystem -> Exit( 1 );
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
            if ( ( ss >> r >> k ) && r == run )
            {
                run_knee = k;
            }
        }
    }
    if ( !( run_knee > 0 ) )
    {
        std::cout << me << "run " << run << " has no knee in " << knee_table << std::endl;
        gSystem -> Exit( 1 );
    }

    Enable::VERBOSITY = 0;
    auto * se = Fun4AllServer::instance();
    se -> Verbosity( 0 );
    auto * rc = recoConsts::instance();
    rc -> set_StringFlag( "CDB_GLOBALTAG", cdbtag );
    rc -> set_uint64Flag( "TIMESTAMP", run );
    CDBInterface::instance() -> Verbosity( 0 );
    se -> registerSubsystem( new FlagHandler() );
    // a name ending in .list is a list of DSTs (one per line, in event order), anything else one DST
    auto add_input = []( Fun4AllInputManager * in, const std::string & name )
    {
        if ( name.size() > 5 && name.substr( name.size() - 5 ) == ".list" )
        {
            in -> AddListFile( name );
        }
        else
        {
            in -> AddFile( name );
        }
    };
    auto * in_embed = new Fun4AllDstInputManager( "DSTIN_EMBED" );
    add_input( in_embed, embed_file );
    se -> registerInputManager( in_embed );
    auto * in_event = new Fun4AllDstInputManager( "DSTIN_EVENT" );
    add_input( in_event, event_file );
    se -> registerInputManager( in_event );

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
    filter -> set_label( "PPG04Tree_Overlay" );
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

    // 4. calorimeters (embedded towers). The event DST has TOWERS_ZDC and no ZDC packet: the ZDC builder of Calo_Calib.C is taken out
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
    PPG04::jet_reco( smap_payload, ue_payload, run_knee, is_auau );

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
    for ( const char * r : { "02", "03", "04", "05", "06" } )
    {
        tree -> add_jet_node( std::string( "truth_r" ) + r, std::string( "AntiKt_Truth_r" ) + r, min_truth_pt );
    }
    tree -> add_provenance( "input", embed_file );
    tree -> add_provenance( "input", event_file );
    tree -> add_provenance( "sample", "overlay " + species + " " + sample );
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
