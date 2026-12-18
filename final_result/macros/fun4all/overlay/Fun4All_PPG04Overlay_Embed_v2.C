#ifndef _FUN4ALL_PPG04OVERLAY_EMBED_V2_C_
#define _FUN4ALL_PPG04OVERLAY_EMBED_V2_C_

// Waveform-level embedding of PYTHIA 8 jet events into selected minimum-bias data events.
//
// Input:  the WAVE DST of Fun4All_PPG04Overlay_Prep.C (unsuppressed calorimeter waveforms plus
//         MbdOut, GlobalVertexMap, MinimumBiasInfo, CentralityInfo of the selected data events)
//         and one pedestal-run DST (waveforms for towers the DAQ zero-suppressed).
// Output: one DST with the embedded TOWERS_CEMC / TOWERS_HCALIN / TOWERS_HCALOUT (raw ADC fit
//         results, to be calibrated with the data calibrations), the truth jets R = 0.2-0.6,
//         and Sync / EventHeader of the data event, so the tree job can synchronize it with the
//         EVENT DST of the prep step.
//
// One PYTHIA event per data event, generated at the data vertex (HepMCCollisionVertex), run
// through GEANT4, turned into waveforms with the data run's ADC-to-energy and timing
// calibrations (tag calo004; the sim waveform must be converted with the constants the tree
// job later calibrates with), no sim noise and no sim pedestal, added to the data waveform
// (caloTowerEmbed) and refit with the data template fit and software zero suppression
// 60 / 30 / 15 ADC (EMCal / IHCal / OHCal, as Calo_Fitting.C of ana.589).
// The GEANT4 side uses the MDC2 tag with the simulation run number, as the reference chain
// of B. Seidlitz (dataOverlayReboot/macros/DataOverlayProduction), which this macro follows.
//
// The random seed is fixed per job (argument), so a job can be reproduced.

#include <GlobalVariables.C>

#include <G4Setup_sPHENIX.C>
#include <G4_Input.C>

#include <caloembedding/CopyIODataNodes.h>
#include <caloembedding/HepMCCollisionVertex.h>
#include <caloembedding/caloTowerEmbed.h>

#include <caloreco/CaloTowerBuilder.h>
#include <caloreco/CaloWaveformProcessing.h>
#include <calowaveformsim/CaloWaveformSim.h>

#include <calobase/TowerInfoDefs.h>

#include <ffamodules/CDBInterface.h>
#include <ffamodules/FlagHandler.h>
#include <ffamodules/SyncReco.h>

#include <fun4all/Fun4AllDstInputManager.h>
#include <fun4all/Fun4AllDstOutputManager.h>
#include <fun4all/Fun4AllNoSyncDstInputManager.h>
#include <fun4all/Fun4AllRunNodeInputManager.h>
#include <fun4all/Fun4AllServer.h>
#include <fun4all/Fun4AllSyncManager.h>

#include <g4jets/TruthJetInput.h>

#include <jetbase/FastJetAlgo.h>
#include <jetbase/JetReco.h>

#include <phpythia8/PHPy8JetTrigger.h>

#include <ppg04tree/PPG04SyncCopyv1.h>

#include <phool/PHRandomSeed.h>
#include <phool/recoConsts.h>

#include <sphenixnpc/SphenixClient.h>

#include <TSystem.h>

#include <format>
#include <iostream>
#include <string>

R__LOAD_LIBRARY( libfun4all.so )
R__LOAD_LIBRARY( libffamodules.so )
R__LOAD_LIBRARY( libCaloEmbedding.so )
R__LOAD_LIBRARY( libcalo_reco.so )
R__LOAD_LIBRARY( libCaloWaveformSim.so )
R__LOAD_LIBRARY( libglobalvertex.so )
R__LOAD_LIBRARY( libcentrality.so )
R__LOAD_LIBRARY( libcalotrigger.so )
R__LOAD_LIBRARY( libjetbase.so )
R__LOAD_LIBRARY( libg4jets.so )
R__LOAD_LIBRARY( libsphenixnpc.so )
R__LOAD_LIBRARY( libppg04tree.so )

namespace PPG04Embed
{
    // data calibration of the given domain for the data run, from the data tag
    std::string data_calib_url( const std::string & domain, int run, const std::string & tag )
    {
        static SphenixClient client( tag );
        std::string url = client.getCalibration( domain, run );
        if ( url.empty() )
        {
            url = client.getCalibration( domain + "_default", run );
        }
        if ( url.empty() )
        {
            std::cout << "PPG04Embed::data_calib_url - no " << domain << " in " << tag << " for run " << run << std::endl;
            gSystem -> Exit( 1 );
        }
        return url;
    }

    void waveform_sim( CaloTowerDefs::DetectorSystem type, const std::string & detector,
                       const std::string & calib_url, const std::string & time_url, const std::string & data_top )
    {
        auto * sim = new CaloWaveformSim( "CaloWaveformSim_" + detector );
        sim -> set_detector_type( type );
        sim -> set_detector( detector );
        sim -> set_timewidth( 0 );
        sim -> set_shift_by_mbd_t0( true, data_top ); // sim pulse follows the data collision time
        sim -> set_peakpos( 6 );
        sim -> set_sampletime( 17.7623 );             // ns per sample, 6 x the 9.383 MHz beam clock
        sim -> set_noise_type( CaloWaveformSim::NOISE_NONE );
        sim -> set_fixpedestal( 0 );                  // the data waveform carries the pedestal
        sim -> set_directURL_calib( calib_url );
        sim -> set_directURL_timecalib( time_url );
        Fun4AllServer::instance() -> registerSubsystem( sim );
    }

    void embed( CaloTowerDefs::DetectorSystem type, const std::string & detector )
    {
        auto * emb = new caloTowerEmbed( "caloTowerEmbed_" + detector );
        emb -> set_detector_type( type );
        emb -> set_removeBadTowers( false );
        emb -> set_embedwaveform( true );
        emb -> set_inputNodePrefix( "TOWERS_" );
        Fun4AllServer::instance() -> registerSubsystem( emb );
    }

    void refit( CaloTowerDefs::DetectorSystem type, const std::string & detector, float zs_adc )
    {
        auto * fit = new CaloTowerBuilder( "CaloTowerBuilder_" + detector );
        fit -> set_detector_type( type );
        fit -> set_dataflag( false );
        fit -> set_processing_type( CaloWaveformProcessing::TEMPLATE );
        fit -> set_builder_type( CaloTowerDefs::kWaveformTowerSimv1 );
        fit -> set_softwarezerosuppression( true, zs_adc );
        Fun4AllServer::instance() -> registerSubsystem( fit );
    }
}

void Fun4All_PPG04Overlay_Embed_v2(
    const int nEvents                = 5,
    const std::string & wave_file    = "DST_PPG04_OVERLAY_WAVE.root",
    const std::string & pedestal_file = "pedestal.root",
    const std::string & outfile      = "DST_PPG04_OVERLAY_EMBED.root",
    const std::string & sample       = "Jet10",
    const int data_run               = 54911,
    const int nskip                  = 0,
    const int seed                   = 1,
    const std::string & data_cdbtag  = "calo004",
    const std::string & sim_cdbtag   = "MDC2",
    const int sim_run                = 21
)
{
    float min_jet_pt = 0;
    std::string pythia_cfg = std::string( getenv( "CALIBRATIONROOT" ) ) + "/Generators/JetStructure_TG/";
    if ( sample == "Jet10" )
    {
        min_jet_pt = 10;
        pythia_cfg += "phpythia8_10GeV_JS_MDC2.cfg";
    }
    else if ( sample == "Jet20" )
    {
        min_jet_pt = 20;
        pythia_cfg += "phpythia8_20GeV_JS_MDC2.cfg";
    }
    else if ( sample == "Jet30" )
    {
        min_jet_pt = 30;
        pythia_cfg += "phpythia8_30GeV_JS_MDC2.cfg";
    }
    else
    {
        std::cout << "Fun4All_PPG04Overlay_Embed_v2 - unknown sample " << sample << std::endl;
        gSystem -> Exit( 1 );
    }
    if ( nEvents <= 0 || seed <= 0 )
    {
        std::cout << "Fun4All_PPG04Overlay_Embed_v2 - need nEvents > 0 and seed > 0" << std::endl;
        gSystem -> Exit( 1 );
    }

    std::cout << "Fun4All_PPG04Overlay_Embed_v2: sample " << sample << ", data run " << data_run << ", skip " << nskip
              << ", seed " << seed << ", data tag " << data_cdbtag << std::endl;
    std::cout << "  wave " << wave_file << std::endl;
    std::cout << "  pedestal " << pedestal_file << std::endl;
    std::cout << "  pythia " << pythia_cfg << std::endl;

    gSystem -> Load( "libg4dst.so" );

    auto * se = Fun4AllServer::instance();
    se -> Verbosity( 0 );

    auto * rc = recoConsts::instance();
    rc -> set_IntFlag( "RANDOMSEED", seed );
    Enable::CDB = true;
    rc -> set_StringFlag( "CDB_GLOBALTAG", sim_cdbtag );
    rc -> set_uint64Flag( "TIMESTAMP", sim_run );
    rc -> set_IntFlag( "RUNNUMBER", sim_run );

    se -> registerSubsystem( new SyncReco() );

    // generator
    Input::VERBOSITY = 0;
    Input::EMBED = false;
    Input::BEAM_CONFIGURATION = Input::AA_COLLISION;
    Input::PYTHIA8 = true;
    PYTHIA8::config_file[0] = pythia_cfg;
    InputInit();

    auto * jet_trigger = new PHPy8JetTrigger();
    jet_trigger -> SetEtaHighLow( 1.5, -1.5 );
    jet_trigger -> SetJetR( 0.4 );
    jet_trigger -> SetMinJetPt( min_jet_pt );
    INPUTGENERATOR::Pythia8[0] -> register_trigger( jet_trigger );
    INPUTGENERATOR::Pythia8[0] -> set_trigger_AND();
    Input::ApplysPHENIXBeamParameter( INPUTGENERATOR::Pythia8[0] );

    const std::string data_top = "TOPData";

    // PYTHIA vertex = vertex of the data event
    se -> registerSubsystem( new HepMCCollisionVertex() );

    InputRegister();

    se -> registerSubsystem( new FlagHandler() );

    // EventHeader and Sync of the data event replace the simulation ones. CopyIODataNodes of ana.589 does not
    // change the Sync object (SyncReco fills it with the simulation run), so PPG04SyncCopyv1 copies it: the tree
    // job synchronises this DST with the event DST of the same data events.
    auto * copy = new CopyIODataNodes();
    copy -> CopyCentralityInfo( false );
    copy -> CopyGlobalVertexMap( false );
    copy -> CopyMinimumBiasInfo( false );
    copy -> CopyMbdOut( false );
    copy -> CopyRunHeader( false );
    copy -> CopyEventHeader( true );
    copy -> CopySyncObject( true );
    se -> registerSubsystem( copy, data_top );
    auto * sync_copy = new PPG04SyncCopyv1();
    sync_copy -> set_data_topnode( data_top );
    se -> registerSubsystem( sync_copy );

    // detector
    Enable::MBD = true;
    Enable::CEMC = true;
    Enable::HCALIN = true;
    Enable::MAGNET = true;
    Enable::HCALOUT = true;
    Enable::EPD = true;
    Enable::BLACKHOLE = true;
    Enable::BLACKHOLE_FORWARD_SAVEHITS = false;
    G4MAGNET::magfield = "FIELDMAP_GAP";
    G4MAGNET::magfield_OHCAL_steel = "FIELDMAP_STEEL";
    G4MAGNET::magfield_tracking = "FIELDMAP_TRACKING";

    G4Init();
    G4Setup();

    // truth jets
    for ( int ir = 2; ir <= 6; ++ir )
    {
        auto * truth = new JetReco( std::format( "TRUTHJETRECO{}", ir ) );
        truth -> add_input( new TruthJetInput( Jet::PARTICLE ) );
        truth -> add_algo( new FastJetAlgo( Jet::ANTIKT, 0.1 * ir ), std::format( "AntiKt_Truth_r0{}", ir ) );
        truth -> set_algo_node( "ANTIKT" );
        truth -> set_input_node( "TRUTH" );
        se -> registerSubsystem( truth );
    }

    // sim hits to waveforms with the data run's calibrations
    const std::string cemc_calib = PPG04Embed::data_calib_url( "CEMC_calib_ADC_to_ETower", data_run, data_cdbtag );
    const std::string ihcal_calib = PPG04Embed::data_calib_url( "HCALIN_calib_ADC_to_ETower", data_run, data_cdbtag );
    const std::string ohcal_calib = PPG04Embed::data_calib_url( "HCALOUT_calib_ADC_to_ETower", data_run, data_cdbtag );
    const std::string cemc_time = PPG04Embed::data_calib_url( "CEMC_meanTime", data_run, data_cdbtag );
    const std::string ihcal_time = PPG04Embed::data_calib_url( "HCALIN_meanTime", data_run, data_cdbtag );
    const std::string ohcal_time = PPG04Embed::data_calib_url( "HCALOUT_meanTime", data_run, data_cdbtag );
    std::cout << "data calibrations (" << data_cdbtag << ", run " << data_run << "):" << std::endl
              << "  " << cemc_calib << std::endl << "  " << ihcal_calib << std::endl << "  " << ohcal_calib << std::endl
              << "  " << cemc_time << std::endl << "  " << ihcal_time << std::endl << "  " << ohcal_time << std::endl;

    PPG04Embed::waveform_sim( CaloTowerDefs::CEMC, "CEMC", cemc_calib, cemc_time, data_top );
    PPG04Embed::waveform_sim( CaloTowerDefs::HCALIN, "HCALIN", ihcal_calib, ihcal_time, data_top );
    PPG04Embed::waveform_sim( CaloTowerDefs::HCALOUT, "HCALOUT", ohcal_calib, ohcal_time, data_top );

    // add the data waveforms
    PPG04Embed::embed( CaloTowerDefs::CEMC, "CEMC" );
    PPG04Embed::embed( CaloTowerDefs::HCALIN, "HCALIN" );
    PPG04Embed::embed( CaloTowerDefs::HCALOUT, "HCALOUT" );

    // refit as the data (Calo_Fitting.C of ana.589)
    PPG04Embed::refit( CaloTowerDefs::CEMC, "CEMC", 60 );
    PPG04Embed::refit( CaloTowerDefs::HCALIN, "HCALIN", 30 );
    PPG04Embed::refit( CaloTowerDefs::HCALOUT, "HCALOUT", 15 );

    // inputs
    auto * in_data = new Fun4AllDstInputManager( "DSTIN_DATA", "DST", data_top );
    in_data -> fileopen( wave_file );
    se -> registerInputManager( in_data );

    se -> getSyncManager() -> MixRunsOk( true );
    auto * in_ped = new Fun4AllNoSyncDstInputManager( "DSTIN_PEDESTAL" );
    in_ped -> AddFile( pedestal_file );
    in_ped -> Repeat();
    se -> registerInputManager( in_ped );

    auto * in_geo = new Fun4AllRunNodeInputManager( "DST_GEO" );
    in_geo -> AddFile( CDBInterface::instance() -> getUrl( "calo_geo" ) );
    se -> registerInputManager( in_geo );

    // output
    auto * out = new Fun4AllDstOutputManager( "DSTOUT", outfile );
    // the tree job reads this DST next to the data: geometry, flags and CDB urls there must be those of the data,
    // so the simulation's run-node objects are not written (PHGenIntegral stays). v2: RunHeader is stripped too. The
    // O+O pedestal DSTs (run 71668) carry one, and it gave the embed DST the pedestal run number, which the
    // Fun4AllSyncManager of the tree job refuses to mix with the data run. The Au+Au pedestal DSTs have none.
    for ( const char * node : { "RunHeader", "Flags", "CdbUrl", "FIELD_CONFIG", "GEOMETRY_IO", "TOWERGEOM_CEMC", "TOWERGEOM_CEMC_DETAILED",
                                "TOWERGEOM_HCALIN", "TOWERGEOM_HCALOUT", "CYLINDERGEOM_CEMC", "CYLINDERCELLGEOM_CEMC",
                                "CYLINDERGEOM_BH_1", "G4GEOPARAM_CEMC", "G4GEOPARAM_HCALIN", "G4GEOPARAM_HCALOUT",
                                "G4GEOPARAM_BBC", "G4GEOPARAM_CEMC_ELECTRONICS", "G4GEOPARAM_CEMC_SPT", "G4GEOPARAM_MAGNET",
                                "G4GEOPARAM_HCALIN_SPT", "G4GEOPARAM_EPD", "G4GEOPARAM_BH_1", "G4GEOPARAM_BH_FORWARD_PLUS",
                                "G4GEOPARAM_BH_FORWARD_NEG" } )
    {
        out -> StripRunNode( node );
    }
    out -> AddNode( "Sync" );
    out -> AddNode( "EventHeader" );
    out -> AddNode( "TOWERS_CEMC" );
    out -> AddNode( "TOWERS_HCALIN" );
    out -> AddNode( "TOWERS_HCALOUT" );
    for ( int ir = 2; ir <= 6; ++ir )
    {
        out -> AddNode( std::format( "AntiKt_Truth_r0{}", ir ) );
    }
    se -> registerOutputManager( out );

    if ( nskip > 0 )
    {
        se -> skip( nskip );
    }
    const int status = se -> run( nEvents );
    const int n_read = se -> EventCounter();

    se -> End();
    se -> PrintTimer();
    CDBInterface::instance() -> Print();
    std::cout << "Fun4All_PPG04Overlay_Embed_v2: " << n_read << " events read, run status " << status << std::endl;
    delete se;
    std::cout << "Done4All" << std::endl;
    gSystem -> Exit( 0 );
}

#endif
