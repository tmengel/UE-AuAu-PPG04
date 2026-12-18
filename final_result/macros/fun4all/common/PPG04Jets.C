#ifndef _PPG04_JETS_C_
#define _PPG04_JETS_C_

// Shared by the PPG-04 tree macros (data, simulation, overlay): the background chains after HIJetReco() and
// the configuration of PPG04Treev1, so that all three sample types get the same tree.
//
// HIJetReco() (rho candidate 6, frozen in install/ana.589_rho6) makes R = 0.2 - 0.5 jets only. The R = 0.6
// jets of every tower set are made here with one more JetReco per set, same inputs and vertex.
//
// Tower sets and the jet collections made from them (label: tower nodes, jets):
//   raw     TOWERINFO_CALIB_*                unsubtracted                               (no jets)
//   rho     TOWERINFO_RHOSUB_*_SUB1          two-pass rho, sEPD flow (Au+Au) or no flow AntiKt_Tower_r0X_RhoSub
//   rhonf   TOWERINFO_RHOSUBNF_*_SUB1        same rho background without modulation     AntiKt_Tower_r0X_RhoSubNoFlow
//   sub1    TOWERINFO_CALIB_*_SUB1           iterative, no flow                         AntiKt_Tower_r0X_Sub1
//   sub1fl  TOWERINFO_FLOW_*_SUB1            iterative, sEPD flow                       AntiKt_Tower_r0X_Sub1Flow
// rhonf and sub1fl exist only with flow (Au+Au).

#include <HIJetReco.C>

#include <fun4all/Fun4AllServer.h>

#include <globalvertex/GlobalVertex.h>

#include <jetbackground/DetermineTowerRho.h>
#include <jetbackground/SubtractTowers.h>
#include <jetbackground/TowerRhoToBackground.h>

#include <jetbase/JetReco.h>
#include <jetbase/TowerJetInput.h>

#include <ppg04tree/PPG04Treev1.h>

#include <TSystem.h>

#include <cmath>
#include <iostream>
#include <string>
#include <vector>

namespace PPG04
{
    const std::vector< float > k_radii { 0.2, 0.3, 0.4, 0.5, 0.6 };

    std::string radius_tag( const float radius )
    {
        return "r0" + std::to_string( static_cast< int >( std::lround( 10 * radius ) ) );
    }

    // jets from the subtracted towers <prefix>_*_SUB1 -> AntiKt_Tower_<r>_<name>
    void add_tower_jets( const std::string & name, const std::string & prefix, const std::vector< float > & radii )
    {
        auto * se = Fun4AllServer::instance();
        auto * jr = new JetReco( "TowerJetReco_" + name + "_PPG04" );
        for ( const auto src : { Jet::CEMC_TOWERINFO_SUB1, Jet::HCALIN_TOWERINFO_SUB1, Jet::HCALOUT_TOWERINFO_SUB1 } )
        {
            auto * jin = new TowerJetInput( src, prefix );
            jin -> set_GlobalVertexType( GlobalVertex::MBD );
            jr -> add_input( jin );
        }
        for ( const float radius : radii )
        {
            jr -> add_algo( HIJETS::GetFJAlgo( radius ), "AntiKt_Tower_" + radius_tag( radius ) + "_" + name );
        }
        jr -> set_algo_node( HIJETS::jet_node );
        jr -> set_input_node( "TOWER" );
        se -> registerSubsystem( jr );
    }

    // HIJetReco of the rho candidate 6 with payloads by path, plus the chains it does not make.
    // flow = true (Au+Au): sEPD modulation of the rho background and of a second iterative chain;
    // an EventPlaneReco must be registered before.
    void jet_reco( const std::string & smap_payload, const std::string & ue_payload, const float run_knee, const bool flow )
    {
        auto * se = Fun4AllServer::instance();

        Enable::HIJETS = true;
        Enable::HIJETS_MC = false;
        Enable::HIJETS_TRUTH = false;
        Enable::HIJETS_TOWER = true;
        HIJETS::is_pp = false;
        HIJETS::do_flow = 0;
        HIJETS::do_flow_variant = flow;
        HIJETS::flow_variant_mode = 3;
        HIJETS::do_raw_jets = false;
        HIJETS::do_vertex_type = true;
        HIJETS::vertex_type = GlobalVertex::MBD;
        HIJETS::tower_prefix = "TOWERINFO_CALIB";
        HIJETS::do_rho_sub = true;
        HIJETS::rho_sub_flow = flow ? 3 : 0;
        HIJETS::rho_sub_eventplane_reco = false;
        HIJETS::rho_sub_eta_calib_path = ue_payload;
        HIJETS::rho_sub_tower_shape_path = smap_payload;
        HIJetReco();

        // the run's knee on every rho and UE module, as in the derivation of the payloads
        for ( const std::string & name : { "DetermineTowerRho_Pass1_CEMC", "DetermineTowerRho_Pass1_HCALIN", "DetermineTowerRho_Pass1_HCALOUT", "DetermineTowerRho_CEMC", "DetermineTowerRho_HCALIN", "DetermineTowerRho_HCALOUT" } )
        {
            auto * rho = dynamic_cast< DetermineTowerRho * >( se -> getSubsysReco( name ) );
            if ( !rho )
            {
                std::cout << "PPG04::jet_reco - no " << name << std::endl;
                gSystem -> Exit( 1 );
            }
            rho -> set_mbd_knee( run_knee );
        }
        for ( const std::string & name : { "TowerRhoToBackground_RhoSubPass1", "TowerRhoToBackground_RhoSub" } )
        {
            auto * bkg = dynamic_cast< TowerRhoToBackground * >( se -> getSubsysReco( name ) );
            if ( !bkg )
            {
                std::cout << "PPG04::jet_reco - no " << name << std::endl;
                gSystem -> Exit( 1 );
            }
            bkg -> set_mbd_knee( run_knee );
        }

        add_tower_jets( "RhoSub", HIJETS::rho_sub_prefix, { 0.6 } );
        add_tower_jets( "Sub1", HIJETS::tower_prefix, { 0.6 } );
        if ( flow )
        {
            add_tower_jets( "Sub1Flow", HIJETS::flow_variant_prefix, { 0.6 } );

            // the same two-pass rho background without modulation
            auto * st = new SubtractTowers( "SubtractTowers_RhoSubNoFlow" );
            st -> SetFlowModulation( false );
            st -> set_ue_live_fraction( HIJETS::ue_live_fraction );
            st -> set_towerNodePrefix( HIJETS::tower_prefix );
            st -> set_inputTowerBackgroundNode( "TowerInfoBackground_RhoSub" );
            st -> set_emcal_output_node( "TOWERINFO_RHOSUBNF_CEMC_RETOWER_SUB1" );
            st -> set_ihcal_output_node( "TOWERINFO_RHOSUBNF_HCALIN_SUB1" );
            st -> set_ohcal_output_node( "TOWERINFO_RHOSUBNF_HCALOUT_SUB1" );
            se -> registerSubsystem( st );
            add_tower_jets( "RhoSubNoFlow", "TOWERINFO_RHOSUBNF", k_radii );
        }
    }

    // tower sets, rho and background nodes and jets of the chains above
    void configure_tree( PPG04Treev1 * tree, const bool flow, const float min_jet_pt )
    {
        tree -> set_cone_radii( k_radii );
        tree -> add_tower_set( "raw", "TOWERINFO_CALIB" );
        tree -> add_tower_set( "rho", "TOWERINFO_RHOSUB", "_SUB1" );
        tree -> add_tower_set( "sub1", "TOWERINFO_CALIB", "_SUB1" );
        std::vector< std::pair< std::string, std::string > > jets { { "rho", "RhoSub" }, { "sub1", "Sub1" } };
        if ( flow )
        {
            tree -> add_tower_set( "rhonf", "TOWERINFO_RHOSUBNF", "_SUB1" );
            tree -> add_tower_set( "sub1fl", "TOWERINFO_FLOW", "_SUB1" );
            jets.emplace_back( "rhonf", "RhoSubNoFlow" );
            jets.emplace_back( "sub1fl", "Sub1Flow" );
        }
        for ( const auto & [ label, name ] : jets )
        {
            for ( const float radius : k_radii )
            {
                tree -> add_jet_node( label + "_" + radius_tag( radius ), "AntiKt_Tower_" + radius_tag( radius ) + "_" + name, min_jet_pt );
            }
        }
        const std::vector< std::pair< std::string, std::string > > layers { { "em", "CEMC" }, { "ih", "HCALIN" }, { "oh", "HCALOUT" } };
        for ( const auto & [ label, layer ] : layers )
        {
            tree -> add_rho_node( label, "TowerRho_" + layer + "_MULT" );
            tree -> add_rho_node( label + "_pass1", "TowerRho_" + layer + "_MULT_Pass1" );
        }
        tree -> add_background_node( "rho", "TowerInfoBackground_RhoSub" );
        tree -> add_background_node( "rho_pass1", "TowerInfoBackground_RhoSubPass1" );
        tree -> add_background_node( "sub1", "TowerInfoBackground_Sub1" );
        tree -> add_background_node( "sub2", "TowerInfoBackground_Sub2" );
        if ( flow )
        {
            tree -> add_background_node( "sub1fl", "TowerInfoBackground_Sub1Flow" );
            tree -> add_background_node( "sub2fl", "TowerInfoBackground_Sub2Flow" );
        }
    }
}

#endif
