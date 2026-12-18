#ifndef _FUN4ALL_PPG04OVERLAY_PREP_C_
#define _FUN4ALL_PPG04OVERLAY_PREP_C_

// PPG-04 final analysis, data overlay step 1: minimum-bias data events with calorimeter waveforms.
// Input:  list of the DST_TRIGGERED_EVENT_seb* files (all 20 streams, one production) of one segment.
// Output: two DSTs with the same events, written only for events passing the PPG-14 v5 selection
//         (the selection block is the one of Fun4All_PPG04Tree_Data.C, module for module):
//   <wave>  TOWERS_CEMC/HCALIN/HCALOUT with waveforms and no software zero suppression (input of the
//           waveform embedding), MbdOut (t0 for the signal timing), GlobalVertexMap (signal vertex),
//           MinimumBiasInfo, CentralityInfo
//   <event> what DST_CALOFITTING has besides the calorimeters, built with the settings of the release
//           Calo_Fitting.C: GL1 packet, MbdRawContainer, TOWERS_SEPD, TOWERS_ZDC. The overlay tree job
//           reads it next to the embedded towers and runs the data chain on it, so that every event
//           quantity of the overlay tree is the one of the data tree.
// The calorimeter towers are built after the selection: rejected events cost no template fits.
// Reference chain (not used as code): DataOverlayProduction/Fun4All_PrepDataFitting.C of B. Seidlitz.
//
//   root -l -b -q 'Fun4All_PPG04Overlay_Prep.C(200, "raw.list", "wave.root", "event.root", "knee.txt")'

#include <calobase/TowerInfoDefs.h>

#include <caloreco/CaloTowerBuilder.h>
#include <caloreco/CaloWaveformProcessing.h>

#include <calotrigger/MinimumBiasClassifier.h>
#include <calotrigger/MinimumBiasInfo.h>

#include <centrality/CentralityReco.h>

#include <ffamodules/CDBInterface.h>
#include <ffamodules/FlagHandler.h>

#include <fun4all/Fun4AllDstInputManager.h>
#include <fun4all/Fun4AllDstOutputManager.h>
#include <fun4all/Fun4AllInputManager.h>
#include <fun4all/Fun4AllReturnCodes.h>
#include <fun4all/Fun4AllServer.h>
#include <fun4all/Fun4AllUtils.h>

#include <globalvertex/GlobalVertex.h>
#include <globalvertex/GlobalVertexReco.h>

#include <mbskim/MBSkimFilter.h>

#include <mbd/MbdReco.h>

#include <myana/RhoUECalibEventVeto.h>

#include <phool/recoConsts.h>

#include <rhocalsel/RhoCalMinBiasSelect.h>

#include <zdcinfo/ZdcReco.h>

#include <TSystem.h>

#include <fstream>
#include <iostream>
#include <map>
#include <sstream>
#include <string>
#include <vector>

R__LOAD_LIBRARY( libfun4all.so )
R__LOAD_LIBRARY( libfun4allraw.so )
R__LOAD_LIBRARY( libffamodules.so )
R__LOAD_LIBRARY( libffarawobjects.so )
R__LOAD_LIBRARY( libcalo_reco.so )
R__LOAD_LIBRARY( libcalotrigger.so )
R__LOAD_LIBRARY( libcentrality.so )
R__LOAD_LIBRARY( libglobalvertex.so )
R__LOAD_LIBRARY( libmbd.so )
R__LOAD_LIBRARY( libzdcinfo.so )
R__LOAD_LIBRARY( librhocalsel.so )
R__LOAD_LIBRARY( libmbskim.so )
R__LOAD_LIBRARY( libmyana.so )

void Fun4All_PPG04Overlay_Prep(
    const int           nEvents       = 200,
    const std::string & inlist        = "raw.list",
    const std::string & out_wave      = "DST_PPG04_OVERLAY_WAVE.root",
    const std::string & out_event     = "DST_PPG04_OVERLAY_EVENT.root",
    const std::string & knee_table    = "",              // columns run, knee, ..., t0 (column 8)
    const std::string & species       = "auau",          // "auau" or "oo"
    const std::string & count_table   = "",
    const std::string & cdbtag        = "calo004",
    const std::string & trigger_bits  = "10,12,13,14",
    const int           nskip         = 0,               // raw events skipped before the first one read
    const bool          fast_fit      = true,            // see step 3
    const int           n_streams     = 20 )
{
    const std::string me = "Fun4All_PPG04Overlay_Prep: ";
    if ( species != "auau" && species != "oo" )
    {
        std::cout << me << "species " << species << " unknown" << std::endl;
        gSystem -> Exit( 1 );
    }
    const bool is_auau = ( species == "auau" );
    if ( knee_table.empty() || gSystem -> AccessPathName( knee_table.c_str() ) )
    {
        std::cout << me << "knee table \"" << knee_table << "\" missing" << std::endl;
        gSystem -> Exit( 1 );
    }

    // one input manager per stream; the stream name is the file name without -<run>-<segment>.root.
    // Exactly one production: two files of the same stream and segment would be read twice
    std::map< std::string, std::vector< std::string > > streams;
    int run = -1;
    {
        std::ifstream in( inlist );
        std::string line;
        while ( in >> line )
        {
            const auto runseg = Fun4AllUtils::GetRunSegment( line );
            if ( run < 0 )
            {
                run = runseg.first;
            }
            if ( runseg.first != run || line.find( "DST_TRIGGERED_EVENT_seb" ) == std::string::npos )
            {
                std::cout << me << line << " is not a DST_TRIGGERED_EVENT_seb file of run " << run << std::endl;
                gSystem -> Exit( 1 );
            }
            const auto slash = line.rfind( '/' );
            const std::string base = ( slash == std::string::npos ) ? line : line.substr( slash + 1 );
            streams[ base.substr( 0, base.rfind( '-', base.rfind( '-' ) - 1 ) ) ].push_back( line );
        }
    }
    if ( static_cast< int >( streams.size() ) != n_streams )
    {
        std::cout << me << streams.size() << " streams in " << inlist << ", need " << n_streams << std::endl;
        gSystem -> Exit( 1 );
    }
    for ( const auto & [ name, list ] : streams )
    {
        if ( list.size() != streams.begin() -> second.size() )
        {
            std::cout << me << "stream " << name << " has " << list.size() << " files, the first has " << streams.begin() -> second.size() << std::endl;
            gSystem -> Exit( 1 );
        }
    }

    auto * se = Fun4AllServer::instance();
    se -> Verbosity( 0 );
    auto * rc = recoConsts::instance();
    rc -> set_StringFlag( "CDB_GLOBALTAG", cdbtag );
    rc -> set_uint64Flag( "TIMESTAMP", run );
    CDBInterface::instance() -> Verbosity( 0 );
    se -> registerSubsystem( new FlagHandler() );
    int iman = 0;
    std::vector< Fun4AllInputManager * > managers;
    for ( const auto & [ name, list ] : streams )
    {
        auto * in = new Fun4AllDstInputManager( "DSTIN_" + std::to_string( iman++ ) );
        for ( const auto & f : list )
        {
            in -> AddFile( f );
        }
        se -> registerInputManager( in );
        managers.push_back( in );
    }

    // 1. MBD, ZDC, vertex, minimum bias (ZDC towers as in the release Calo_Fitting.C)
    se -> registerSubsystem( new MbdReco() );
    auto * zdcbuilder = new CaloTowerBuilder( "ZDCBUILDER" );
    zdcbuilder -> set_detector_type( CaloTowerDefs::ZDC );
    zdcbuilder -> set_builder_type( CaloTowerDefs::kPRDFTowerv4 );
    zdcbuilder -> set_processing_type( CaloWaveformProcessing::FUNCFIT );
    zdcbuilder -> set_funcfit_type( 2 );
    se -> registerSubsystem( zdcbuilder );
    auto * zdcreco = new ZdcReco();
    zdcreco -> set_zdc1_cut( 0.0 );
    zdcreco -> set_zdc2_cut( 0.0 );
    se -> registerSubsystem( zdcreco );
    se -> registerSubsystem( new GlobalVertexReco() );
    auto * mb = new MinimumBiasClassifier();
    mb -> setSpecies( is_auau ? MinimumBiasInfo::SPECIES::AUAU : MinimumBiasInfo::SPECIES::OO );
    se -> registerSubsystem( mb );

    // 2. event selection, identical to Fun4All_PPG04Tree_Data.C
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
    filter -> set_label( "PPG04Overlay_Prep" );
    se -> registerSubsystem( filter );

    se -> registerSubsystem( new CentralityReco() );

    // 3. calorimeter towers with waveforms, no software zero suppression: it is applied after the embedding.
    // The embedding uses the samples, the sample count and the not-instrumented flag of the data tower, never
    // its fitted energy or time (the sum is fitted again), so the fast processing replaces the template fit
    // here: 0.7 s per event less for the EMCal. fast_fit = false is kept for the comparison test.
    const std::vector< std::pair< std::string, CaloTowerDefs::DetectorSystem > > calos {
        { "EMCalBUILDER", CaloTowerDefs::CEMC }, { "HCALINBUILDER", CaloTowerDefs::HCALIN }, { "HCALOUTBUILDER", CaloTowerDefs::HCALOUT } };
    for ( const auto & [ name, det ] : calos )
    {
        auto * builder = new CaloTowerBuilder( name );
        builder -> set_detector_type( det );
        builder -> set_processing_type( fast_fit ? CaloWaveformProcessing::FAST : CaloWaveformProcessing::TEMPLATE );
        builder -> set_builder_type( CaloTowerDefs::kPRDFWaveform );
        builder -> set_bitFlipRecovery( true );
        builder -> set_softwarezerosuppression( false, 0 );
        se -> registerSubsystem( builder );
    }
    // sEPD towers as in the release Calo_Fitting.C
    auto * sepdbuilder = new CaloTowerBuilder( "SEPDBUILDER" );
    sepdbuilder -> set_detector_type( CaloTowerDefs::SEPD );
    sepdbuilder -> set_builder_type( CaloTowerDefs::kPRDFTowerv4 );
    sepdbuilder -> set_processing_type( CaloWaveformProcessing::TEMPLATE );
    se -> registerSubsystem( sepdbuilder );

    // 4. outputs, node by node
    auto * wave = new Fun4AllDstOutputManager( "WAVE", out_wave );
    for ( const char * node : { "Sync", "EventHeader", "TOWERS_CEMC", "TOWERS_HCALIN", "TOWERS_HCALOUT", "MbdOut", "GlobalVertexMap", "MinimumBiasInfo", "CentralityInfo" } )
    {
        wave -> AddNode( node );
    }
    se -> registerOutputManager( wave );
    auto * event = new Fun4AllDstOutputManager( "EVENT", out_event );
    for ( const char * node : { "Sync", "EventHeader", "14001", "MbdRawContainer", "TOWERS_SEPD", "TOWERS_ZDC" } )
    {
        event -> AddNode( node );
    }
    se -> registerOutputManager( event );

    if ( nskip > 0 )
    {
        // skip works on open files only
        for ( auto * in : managers )
        {
            in -> OpenNextFile();
        }
        se -> skip( nskip );
    }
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
