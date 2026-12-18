#include "PPG04Treev1.h"

#include <fun4all/Fun4AllInputManager.h>
#include <fun4all/Fun4AllReturnCodes.h>
#include <fun4all/Fun4AllServer.h>
#include <fun4all/PHTFileServer.h>

#include <phool/PHCompositeNode.h>
#include <phool/getClass.h>
#include <phool/phool.h>

#include <ffaobjects/EventHeader.h>
#include <ffarawobjects/Gl1Packet.h>

#include <calobase/RawTowerDefs.h>
#include <calobase/RawTowerGeom.h>
#include <calobase/RawTowerGeomContainer.h>
#include <calobase/TowerInfo.h>
#include <calobase/TowerInfoContainer.h>

#include <calotrigger/MinimumBiasInfo.h>
#include <centrality/CentralityInfo.h>
#include <eventplaneinfo/Eventplaneinfo.h>
#include <eventplaneinfo/EventplaneinfoMap.h>
#include <globalvertex/GlobalVertex.h>
#include <globalvertex/GlobalVertexMap.h>
#include <mbd/MbdOut.h>
#include <mbd/MbdPmtContainer.h>
#include <mbd/MbdPmtHit.h>
#include <zdcinfo/Zdcinfo.h>

#include <jetbackground/TowerBackground.h>
#include <jetbackground/TowerRho.h>
#include <jetbase/Jet.h>
#include <jetbase/JetContainer.h>

#include <TRandom3.h>
#include <TTree.h>

#include <algorithm>
#include <cmath>
#include <exception>
#include <iostream>

namespace
{
    const std::array< std::string, PPG04Treev1::k_nlayers > k_layer_node { "_CEMC_RETOWER", "_HCALIN", "_HCALOUT" };

    float dphi_wrap( const float phi1, const float phi2 )
    {
        float dphi = phi1 - phi2;
        while ( dphi > M_PI )
        {
            dphi -= 2.0 * M_PI;
        }
        while ( dphi < -M_PI )
        {
            dphi += 2.0 * M_PI;
        }
        return dphi;
    }
}

PPG04Treev1::PPG04Treev1( const std::string & outputfilename )
    : SubsysReco( "PPG04Treev1" )
    , m_output_filename( outputfilename )
{
}

void PPG04Treev1::add_tower_set( const std::string & label, const std::string & prefix, const std::string & suffix )
{
    TowerSet set;
    set.label = label;
    for ( int L = 0; L < k_nlayers; ++L )
    {
        set.nodes[ L ] = prefix + k_layer_node[ L ] + suffix;
    }
    m_tower_sets.push_back( set );
}

void PPG04Treev1::add_rho_node( const std::string & label, const std::string & node )
{
    RhoNode rho;
    rho.label = label;
    rho.node = node;
    m_rho_nodes.push_back( rho );
}

void PPG04Treev1::add_background_node( const std::string & label, const std::string & node )
{
    BackgroundNode bkg;
    bkg.label = label;
    bkg.node = node;
    m_background_nodes.push_back( bkg );
}

void PPG04Treev1::add_jet_node( const std::string & label, const std::string & node, const float min_pt )
{
    JetNode jets;
    jets.label = label;
    jets.node = node;
    jets.min_pt = min_pt;
    m_jet_nodes.push_back( jets );
}

void PPG04Treev1::add_provenance( const std::string & key, const std::string & value )
{
    m_provenance.emplace_back( key, value );
}

void PPG04Treev1::set_cone_radii( const std::vector< float > & radii )
{
    if ( radii.size() > static_cast< size_t >( k_max_radii ) )
    {
        std::cout << PHWHERE << " at most " << k_max_radii << " cone radii, keeping the first ones" << std::endl;
    }
    m_radii.assign( radii.begin(), radii.begin() + std::min( radii.size(), static_cast< size_t >( k_max_radii ) ) );
}

int PPG04Treev1::Init( PHCompositeNode * /*topNode*/ )
{
    if ( m_tower_sets.empty() )
    {
        std::cout << PHWHERE << " no tower set added. Abort." << std::endl;
        return Fun4AllReturnCodes::ABORTRUN;
    }

    PHTFileServer::get().open( m_output_filename, "RECREATE" );
    m_tree = new TTree( "T", "PPG-04 event tree" );

    const int nR = m_radii.size();
    const std::string dim_map = "[" + std::to_string( k_nlayers ) + "][" + std::to_string( k_neta ) + "][" + std::to_string( k_nphi ) + "]";
    const std::string dim_r = "[" + std::to_string( nR ) + "]";
    const std::string dim_rl = dim_r + "[" + std::to_string( k_nlayers ) + "]";

    m_tree -> Branch( "event_id", &m_event_id, "event_id/I" );
    m_tree -> Branch( "run", &m_run, "run/I" );
    m_tree -> Branch( "evtseq", &m_evtseq, "evtseq/I" );
    m_tree -> Branch( "zvtx", &m_zvtx, "zvtx/F" );
    m_tree -> Branch( "is_minbias", &m_is_minbias, "is_minbias/I" );
    m_tree -> Branch( "bunch_class", &m_bunch_class, "bunch_class/I" );
    m_tree -> Branch( "mbd_t0_corr", &m_mbd_t0_corr, "mbd_t0_corr/F" );
    m_tree -> Branch( "cent_bin", &m_cent_bin, "cent_bin/I" );
    m_tree -> Branch( "centile", &m_centile, "centile/F" );
    m_tree -> Branch( "mbd_q", m_mbd_q, "mbd_q[2]/F" );
    m_tree -> Branch( "mbd_t", m_mbd_t, "mbd_t[2]/F" );
    m_tree -> Branch( "mbd_npmt", m_mbd_npmt, "mbd_npmt[2]/I" );
    m_tree -> Branch( "mbd_t0", &m_mbd_t0, "mbd_t0/F" );
    m_tree -> Branch( "mbd_pmt_q", m_mbd_pmt_q, ( "mbd_pmt_q[" + std::to_string( k_npmt ) + "]/F" ).c_str() );
    m_tree -> Branch( "mbd_pmt_tt", m_mbd_pmt_tt, ( "mbd_pmt_tt[" + std::to_string( k_npmt ) + "]/F" ).c_str() );
    m_tree -> Branch( "zdc_e", m_zdc_e, "zdc_e[2]/F" );
    if ( m_is_sim )
    {
        m_tree -> Branch( "sim_b", &m_sim_b, "sim_b/F" );
        m_tree -> Branch( "sim_npart", &m_sim_npart, "sim_npart/I" );
        m_tree -> Branch( "sim_ncoll", &m_sim_ncoll, "sim_ncoll/I" );
        m_tree -> Branch( "sim_segment", &m_sim_segment, "sim_segment/I" );
        m_tree -> Branch( "sim_half", &m_sim_half, "sim_half/I" );
    }
    if ( !m_gl1_node.empty() )
    {
        m_tree -> Branch( "gl1_scaled", &m_gl1_scaled, "gl1_scaled/l" );
        m_tree -> Branch( "gl1_live", &m_gl1_live, "gl1_live/l" );
        m_tree -> Branch( "gl1_bunch", &m_gl1_bunch, "gl1_bunch/I" );
    }
    if ( !m_eventplane_node.empty() )
    {
        m_tree -> Branch( "ep_ok", &m_ep_ok, "ep_ok/I" );
        m_tree -> Branch( "ep_psi", m_ep_psi, "ep_psi[3][2]/F" );
        m_tree -> Branch( "ep_qx", m_ep_qx, "ep_qx[3][2]/F" );
        m_tree -> Branch( "ep_qy", m_ep_qy, "ep_qy[3][2]/F" );
    }

    for ( auto & rho : m_rho_nodes )
    {
        m_tree -> Branch( ( "rho_" + rho.label ).c_str(), &rho.rho, ( "rho_" + rho.label + "/F" ).c_str() );
        m_tree -> Branch( ( "rho_sigma_" + rho.label ).c_str(), &rho.sigma, ( "rho_sigma_" + rho.label + "/F" ).c_str() );
    }
    for ( auto & bkg : m_background_nodes )
    {
        const std::string b = "bkg_" + bkg.label;
        m_tree -> Branch( ( b + "_v2" ).c_str(), &bkg.v2, ( b + "_v2/F" ).c_str() );
        m_tree -> Branch( ( b + "_psi2" ).c_str(), &bkg.psi2, ( b + "_psi2/F" ).c_str() );
        m_tree -> Branch( ( b + "_flow_fail" ).c_str(), &bkg.flow_fail, ( b + "_flow_fail/I" ).c_str() );
        m_tree -> Branch( ( b + "_ntowers" ).c_str(), &bkg.ntowers, ( b + "_ntowers/I" ).c_str() );
        m_tree -> Branch( ( b + "_ue" ).c_str(), bkg.ue, ( b + "_ue[" + std::to_string( k_nlayers ) + "][" + std::to_string( k_neta ) + "]/F" ).c_str() );
    }

    m_tree -> Branch( "rc_u", &m_rc_u, "rc_u/F" );
    m_tree -> Branch( "rc_phi", &m_rc_phi, "rc_phi/F" );
    m_tree -> Branch( "rc_eta", m_rc_eta, ( "rc_eta" + dim_r + "/F" ).c_str() );
    m_tree -> Branch( "rc_eta_min", m_rc_eta_min, ( "rc_eta_min" + dim_r + "/F" ).c_str() );
    m_tree -> Branch( "rc_eta_max", m_rc_eta_max, ( "rc_eta_max" + dim_r + "/F" ).c_str() );
    m_tree -> Branch( "rc_valid", m_rc_valid, ( "rc_valid" + dim_r + "/I" ).c_str() );
    m_tree -> Branch( "rc_ntow", m_rc_ntow, ( "rc_ntow" + dim_rl + "/I" ).c_str() );
    m_tree -> Branch( "rc_nbad", m_rc_nbad, ( "rc_nbad" + dim_rl + "/I" ).c_str() );
    for ( auto & set : m_tower_sets )
    {
        m_tree -> Branch( ( "rc_sumet_" + set.label ).c_str(), set.rc_sumet, ( "rc_sumet_" + set.label + dim_rl + "/F" ).c_str() );
    }

    if ( m_save_towers )
    {
        m_tree -> Branch( "tower_good", m_tower_good, ( "tower_good" + dim_map + "/b" ).c_str() );
        for ( auto & set : m_tower_sets )
        {
            m_tree -> Branch( ( "tower_e_" + set.label ).c_str(), set.e, ( "tower_e_" + set.label + dim_map + "/F" ).c_str() );
        }
    }

    for ( auto & jets : m_jet_nodes )
    {
        const std::string b = "jet_" + jets.label;
        m_tree -> Branch( ( b + "_pt" ).c_str(), &jets.pt );
        m_tree -> Branch( ( b + "_eta" ).c_str(), &jets.eta );
        m_tree -> Branch( ( b + "_phi" ).c_str(), &jets.phi );
        m_tree -> Branch( ( b + "_e" ).c_str(), &jets.e );
    }

    if ( Verbosity() > 0 )
    {
        std::cout << "PPG04Treev1::Init - output " << m_output_filename << ", " << m_tower_sets.size() << " tower sets, "
                  << m_rho_nodes.size() << " rho nodes, " << m_background_nodes.size() << " backgrounds, "
                  << m_jet_nodes.size() << " jet nodes, " << nR << " cone radii" << std::endl;
    }

    return Fun4AllReturnCodes::EVENT_OK;
}

int PPG04Treev1::InitRun( PHCompositeNode * topNode )
{
    return get_geometry( topNode );
}

int PPG04Treev1::get_geometry( PHCompositeNode * topNode )
{
    // same tower kinematics as TowerJetInput: z0 = r sinh( eta_tower ), with the EMCal radius
    // for the retowered EMCal (which has the IHCal tower grid)
    auto * geom_em = findNode::getClass< RawTowerGeomContainer >( topNode, "TOWERGEOM_CEMC" );
    auto * geom_ih = findNode::getClass< RawTowerGeomContainer >( topNode, "TOWERGEOM_HCALIN" );
    auto * geom_oh = findNode::getClass< RawTowerGeomContainer >( topNode, "TOWERGEOM_HCALOUT" );
    if ( !geom_em || !geom_ih || !geom_oh )
    {
        std::cout << PHWHERE << " missing tower geometry node. Abort." << std::endl;
        return Fun4AllReturnCodes::ABORTRUN;
    }

    auto * em_tower = geom_em -> get_tower_geometry( RawTowerDefs::encode_towerid( RawTowerDefs::CalorimeterId::CEMC, 0, 0 ) );
    if ( !em_tower )
    {
        std::cout << PHWHERE << " no EMCal tower geometry. Abort." << std::endl;
        return Fun4AllReturnCodes::ABORTRUN;
    }
    const float r_em = em_tower -> get_center_radius();

    RawTowerGeomContainer * geoms[ k_nlayers ] = { geom_ih, geom_ih, geom_oh };
    const RawTowerDefs::CalorimeterId ids[ k_nlayers ] = { RawTowerDefs::CalorimeterId::HCALIN, RawTowerDefs::CalorimeterId::HCALIN, RawTowerDefs::CalorimeterId::HCALOUT };
    for ( int L = 0; L < k_nlayers; ++L )
    {
        double sum_r = 0;
        for ( int ieta = 0; ieta < k_neta; ++ieta )
        {
            for ( int iphi = 0; iphi < k_nphi; ++iphi )
            {
                auto * tower = geoms[ L ] -> get_tower_geometry( RawTowerDefs::encode_towerid( ids[ L ], ieta, iphi ) );
                if ( !tower )
                {
                    std::cout << PHWHERE << " no geometry for layer " << L << " tower " << ieta << ", " << iphi << ". Abort." << std::endl;
                    return Fun4AllReturnCodes::ABORTRUN;
                }
                const float r = ( L == 0 ) ? r_em : tower -> get_center_radius();
                m_geom_r[ L ][ ieta ][ iphi ] = r;
                m_geom_z[ L ][ ieta ][ iphi ] = r * std::sinh( tower -> get_eta() );
                m_geom_phi[ L ][ ieta ][ iphi ] = std::atan2( tower -> get_center_y(), tower -> get_center_x() );
                sum_r += r;
            }
        }
        m_layer_r[ L ] = sum_r / ( k_neta * k_nphi );
    }
    m_have_geometry = true;

    if ( Verbosity() > 0 )
    {
        std::cout << "PPG04Treev1::get_geometry - layer radii " << m_layer_r[ 0 ] << ", " << m_layer_r[ 1 ] << ", " << m_layer_r[ 2 ] << " cm" << std::endl;
    }
    return Fun4AllReturnCodes::EVENT_OK;
}

float PPG04Treev1::tower_eta( const int layer, const int ieta, const int iphi, const float zvtx ) const
{
    return std::asinh( ( m_geom_z[ layer ][ ieta ][ iphi ] - zvtx ) / m_geom_r[ layer ][ ieta ][ iphi ] );
}

std::pair< float, float > PPG04Treev1::cone_eta_range( const float radius, const float zvtx ) const
{
    // each layer covers |eta| < k_eta_edge seen from z = 0; seen from the vertex the edges move
    float eta_min = -999;
    float eta_max = 999;
    for ( int L = 0; L < k_nlayers; ++L )
    {
        const float z_edge = m_layer_r[ L ] * std::sinh( k_eta_edge );
        eta_min = std::max( eta_min, static_cast< float >( std::asinh( ( -z_edge - zvtx ) / m_layer_r[ L ] ) ) );
        eta_max = std::min( eta_max, static_cast< float >( std::asinh( ( z_edge - zvtx ) / m_layer_r[ L ] ) ) );
    }
    return { eta_min + radius, eta_max - radius };
}

void PPG04Treev1::reset_event()
{
    m_run = 0;
    m_evtseq = 0;
    m_zvtx = -999;
    m_is_minbias = 0;
    m_bunch_class = -99;
    m_mbd_t0_corr = -999;
    m_cent_bin = -99;
    m_centile = -99;
    m_mbd_t0 = -999;
    m_gl1_scaled = 0;
    m_gl1_live = 0;
    m_gl1_bunch = -1;
    m_sim_b = -999;
    m_sim_npart = -999;
    m_sim_ncoll = -999;
    m_ep_ok = 0;
    for ( int a = 0; a < 2; ++a )
    {
        m_mbd_q[ a ] = 0;
        m_mbd_t[ a ] = -999;
        m_mbd_npmt[ a ] = 0;
        m_zdc_e[ a ] = -999;
    }
    std::fill_n( m_mbd_pmt_q, k_npmt, 0.0F );
    std::fill_n( m_mbd_pmt_tt, k_npmt, -999.0F );
    for ( int i = 0; i < 3; ++i )
    {
        for ( int n = 0; n < 2; ++n )
        {
            m_ep_psi[ i ][ n ] = -999;
            m_ep_qx[ i ][ n ] = -999;
            m_ep_qy[ i ][ n ] = -999;
        }
    }
    for ( auto & rho : m_rho_nodes )
    {
        rho.rho = -999;
        rho.sigma = -999;
    }
    for ( auto & bkg : m_background_nodes )
    {
        bkg.v2 = -999;
        bkg.psi2 = -999;
        bkg.flow_fail = -1;
        bkg.ntowers = -1;
        std::fill_n( &bkg.ue[ 0 ][ 0 ], k_nlayers * k_neta, 0.0F );
    }
    for ( auto & jets : m_jet_nodes )
    {
        jets.pt.clear();
        jets.eta.clear();
        jets.phi.clear();
        jets.e.clear();
    }
}

int PPG04Treev1::process_event( PHCompositeNode * topNode )
{
    ++m_event_id;
    ++m_n_seen;
    reset_event();

    if ( !m_have_geometry )
    {
        const int ret = get_geometry( topNode );
        if ( ret != Fun4AllReturnCodes::EVENT_OK )
        {
            return ret;
        }
    }

    int ret = fill_event( topNode );
    if ( ret != Fun4AllReturnCodes::EVENT_OK )
    {
        return ret;
    }
    ret = fill_towers( topNode );
    if ( ret != Fun4AllReturnCodes::EVENT_OK )
    {
        return ret;
    }
    fill_cones();
    fill_eventplane( topNode );
    ret = fill_backgrounds( topNode );
    if ( ret != Fun4AllReturnCodes::EVENT_OK )
    {
        return ret;
    }
    ret = fill_jets( topNode );
    if ( ret != Fun4AllReturnCodes::EVENT_OK )
    {
        return ret;
    }

    m_tree -> Fill();
    ++m_n_filled;
    return Fun4AllReturnCodes::EVENT_OK;
}

int PPG04Treev1::fill_event( PHCompositeNode * topNode )
{
    auto * header = findNode::getClass< EventHeader >( topNode, "EventHeader" );
    auto * vertices = findNode::getClass< GlobalVertexMap >( topNode, "GlobalVertexMap" );
    auto * mbd = findNode::getClass< MbdOut >( topNode, "MbdOut" );
    auto * pmts = findNode::getClass< MbdPmtContainer >( topNode, "MbdPmtContainer" );
    // the simulation DSTs carry MbdOut only: the PMT branches then stay at their defaults
    if ( !header || !vertices || !mbd || ( !pmts && !m_is_sim ) )
    {
        std::cout << "PPG04Treev1::process_event - missing EventHeader, GlobalVertexMap, MbdOut or MbdPmtContainer. Abort." << std::endl;
        return Fun4AllReturnCodes::ABORTRUN;
    }

    m_run = header -> get_RunNumber();
    m_evtseq = header -> get_EvtSequence();
    if ( m_is_sim )
    {
        m_sim_b = header -> get_ImpactParameter();
        m_sim_npart = header -> get_npart();
        m_sim_ncoll = header -> get_ncoll();
        if ( !m_sim_input_manager.empty() )
        {
            auto * input = Fun4AllServer::instance() -> getInputManager( m_sim_input_manager );
            const std::string file = input ? input -> FileName() : "";
            if ( file != m_sim_file )
            {
                // "...-<segment>-<half>.root"
                m_sim_file = file;
                m_sim_segment = -1;
                m_sim_half = -1;
                const auto dot = file.rfind( ".root" );
                const auto dash2 = file.rfind( '-', dot );
                const auto dash1 = ( dash2 == std::string::npos || dash2 == 0 ) ? std::string::npos : file.rfind( '-', dash2 - 1 );
                if ( dot != std::string::npos && dash1 != std::string::npos )
                {
                    try
                    {
                        m_sim_segment = std::stoi( file.substr( dash1 + 1, dash2 - dash1 - 1 ) );
                        m_sim_half = std::stoi( file.substr( dash2 + 1, dot - dash2 - 1 ) );
                    }
                    catch ( const std::exception & )
                    {
                        m_sim_segment = -1;
                        m_sim_half = -1;
                    }
                }
            }
            if ( m_sim_segment < 0 || m_sim_half < 0 )
            {
                std::cout << "PPG04Treev1::process_event - no segment and half in input file \"" << file << "\". Abort." << std::endl;
                return Fun4AllReturnCodes::ABORTRUN;
            }
        }
    }

    // MBD vertex, the one the jet reconstruction uses
    bool have_vertex = false;
    for ( auto iter = vertices -> begin(); iter != vertices -> end() && !have_vertex; ++iter )
    {
        auto * vertex = iter -> second;
        if ( !vertex )
        {
            continue;
        }
        const auto mbd_vertex = vertex -> find_vertexes( GlobalVertex::MBD );
        if ( mbd_vertex != vertex -> end_vertexes() && !mbd_vertex -> second.empty() && mbd_vertex -> second.front() )
        {
            m_zvtx = mbd_vertex -> second.front() -> get_z();
            have_vertex = std::isfinite( m_zvtx );
        }
    }
    if ( !have_vertex )
    {
        ++m_n_no_vertex;
        return Fun4AllReturnCodes::ABORTEVENT;
    }
    if ( std::abs( m_zvtx ) > m_zvtx_max )
    {
        ++m_n_zvtx;
        return Fun4AllReturnCodes::ABORTEVENT;
    }

    for ( int a = 0; a < 2; ++a )
    {
        m_mbd_q[ a ] = mbd -> get_q( a );
        m_mbd_t[ a ] = mbd -> get_time( a );
        m_mbd_npmt[ a ] = mbd -> get_npmt( a );
    }
    m_mbd_t0 = mbd -> get_t0();
    for ( int i = 0; pmts && i < pmts -> get_npmt() && i < k_npmt; ++i )
    {
        auto * hit = pmts -> get_pmt( i );
        if ( !hit )
        {
            continue;
        }
        m_mbd_pmt_q[ i ] = hit -> get_q();
        m_mbd_pmt_tt[ i ] = hit -> get_tt();
    }

    if ( !m_minbias_node.empty() )
    {
        auto * minbias = findNode::getClass< MinimumBiasInfo >( topNode, m_minbias_node );
        if ( !minbias )
        {
            std::cout << "PPG04Treev1::process_event - missing " << m_minbias_node << ". Abort." << std::endl;
            return Fun4AllReturnCodes::ABORTRUN;
        }
        m_is_minbias = minbias -> isAuAuMinimumBias() ? 1 : 0;
        m_bunch_class = minbias -> getBunchClass();
        m_mbd_t0_corr = minbias -> getT0Corrected();
    }

    auto * cent = findNode::getClass< CentralityInfo >( topNode, "CentralityInfo" );
    if ( !cent )
    {
        std::cout << "PPG04Treev1::process_event - missing CentralityInfo. Abort." << std::endl;
        return Fun4AllReturnCodes::ABORTRUN;
    }
    if ( cent -> has_centrality_bin( CentralityInfo::PROP::mbd_NS ) )
    {
        m_cent_bin = cent -> get_centrality_bin( CentralityInfo::PROP::mbd_NS );
    }
    if ( cent -> has_centile( CentralityInfo::PROP::mbd_NS ) )
    {
        m_centile = cent -> get_centile( CentralityInfo::PROP::mbd_NS );
    }

    auto * zdc = findNode::getClass< Zdcinfo >( topNode, "Zdcinfo" );
    if ( zdc )
    {
        m_zdc_e[ 0 ] = zdc -> get_zdc_energy( 0 );
        m_zdc_e[ 1 ] = zdc -> get_zdc_energy( 1 );
    }

    if ( !m_gl1_node.empty() )
    {
        auto * gl1 = findNode::getClass< Gl1Packet >( topNode, m_gl1_node );
        if ( !gl1 )
        {
            std::cout << "PPG04Treev1::process_event - missing GL1 packet " << m_gl1_node << ". Abort." << std::endl;
            return Fun4AllReturnCodes::ABORTRUN;
        }
        m_gl1_scaled = gl1 -> getScaledVector();
        m_gl1_live = gl1 -> getLiveVector();
        m_gl1_bunch = gl1 -> getBunchNumber();
    }

    return Fun4AllReturnCodes::EVENT_OK;
}

int PPG04Treev1::fill_towers( PHCompositeNode * topNode )
{
    bool first = true;
    for ( auto & set : m_tower_sets )
    {
        for ( int L = 0; L < k_nlayers; ++L )
        {
            auto * towers = findNode::getClass< TowerInfoContainer >( topNode, set.nodes[ L ] );
            if ( !towers )
            {
                std::cout << "PPG04Treev1::process_event - missing tower node " << set.nodes[ L ] << ". Abort." << std::endl;
                return Fun4AllReturnCodes::ABORTRUN;
            }
            if ( towers -> size() != static_cast< unsigned int >( k_neta * k_nphi ) )
            {
                std::cout << "PPG04Treev1::process_event - " << set.nodes[ L ] << " has " << towers -> size() << " towers. Abort." << std::endl;
                return Fun4AllReturnCodes::ABORTRUN;
            }
            for ( unsigned int ch = 0; ch < towers -> size(); ++ch )
            {
                const auto key = towers -> encode_key( ch );
                const int ieta = towers -> getTowerEtaBin( key );
                const int iphi = towers -> getTowerPhiBin( key );
                auto * tower = towers -> get_tower_at_channel( ch );
                const float e = tower -> get_energy();
                set.e[ L ][ ieta ][ iphi ] = e;
                if ( first )
                {
                    m_tower_good[ L ][ ieta ][ iphi ] = ( tower -> get_isGood() && std::isfinite( e ) ) ? 1 : 0;
                }
            }
        }
        first = false;
    }
    return Fun4AllReturnCodes::EVENT_OK;
}

void PPG04Treev1::fill_cones()
{
    // independent of the job splitting: seeded from the event itself
    // simulation: run and event sequence repeat from file to file, the file key makes the seed unique
    const unsigned int file_key = ( m_sim_segment >= 0 ) ? static_cast< unsigned int >( 2 * m_sim_segment + m_sim_half + 1 ) * 2654435761U : 0U;
    const unsigned int seed = ( static_cast< unsigned int >( m_run ) * 1000003U + static_cast< unsigned int >( m_evtseq ) + m_seed_offset * 7919U + file_key ) ^ 0x9e3779b9U;
    TRandom3 rng( seed == 0 ? 1 : seed );
    m_rc_u = rng.Uniform( 0.0, 1.0 );
    m_rc_phi = rng.Uniform( -M_PI, M_PI );

    const int nR = m_radii.size();
    for ( int iR = 0; iR < nR; ++iR )
    {
        const float radius = m_radii[ iR ];
        const auto range = cone_eta_range( radius, m_zvtx );
        m_rc_eta_min[ iR ] = range.first;
        m_rc_eta_max[ iR ] = range.second;
        m_rc_valid[ iR ] = ( range.second > range.first ) ? 1 : 0;
        m_rc_eta[ iR ] = m_rc_valid[ iR ] ? range.first + m_rc_u * ( range.second - range.first ) : -999;
        for ( int L = 0; L < k_nlayers; ++L )
        {
            m_rc_ntow[ iR ][ L ] = 0;
            m_rc_nbad[ iR ][ L ] = 0;
            for ( auto & set : m_tower_sets )
            {
                set.rc_sumet[ iR ][ L ] = 0;
            }
        }
        if ( !m_rc_valid[ iR ] )
        {
            continue;
        }

        for ( int L = 0; L < k_nlayers; ++L )
        {
            for ( int ieta = 0; ieta < k_neta; ++ieta )
            {
                for ( int iphi = 0; iphi < k_nphi; ++iphi )
                {
                    const float eta = tower_eta( L, ieta, iphi, m_zvtx );
                    const float deta = eta - m_rc_eta[ iR ];
                    if ( std::abs( deta ) > radius )
                    {
                        continue;
                    }
                    const float dphi = dphi_wrap( m_geom_phi[ L ][ ieta ][ iphi ], m_rc_phi );
                    if ( deta * deta + dphi * dphi > radius * radius )
                    {
                        continue;
                    }
                    ++m_rc_ntow[ iR ][ L ];
                    if ( !m_tower_good[ L ][ ieta ][ iphi ] )
                    {
                        ++m_rc_nbad[ iR ][ L ];
                        continue;
                    }
                    const float inv_cosh = 1.0 / std::cosh( eta );
                    for ( auto & set : m_tower_sets )
                    {
                        set.rc_sumet[ iR ][ L ] += set.e[ L ][ ieta ][ iphi ] * inv_cosh;
                    }
                }
            }
        }
    }
}

void PPG04Treev1::fill_eventplane( PHCompositeNode * topNode )
{
    if ( m_eventplane_node.empty() )
    {
        return;
    }
    auto * epmap = findNode::getClass< EventplaneinfoMap >( topNode, m_eventplane_node );
    if ( !epmap || epmap -> empty() )
    {
        return;
    }
    const EventplaneinfoMap::EPTYPE types[ 3 ] = { EventplaneinfoMap::sEPDS, EventplaneinfoMap::sEPDN, EventplaneinfoMap::sEPDNS };
    m_ep_ok = 1;
    for ( int i = 0; i < 3; ++i )
    {
        auto * ep = epmap -> get( types[ i ] );
        if ( !ep )
        {
            m_ep_ok = 0;
            continue;
        }
        for ( int n = 0; n < 2; ++n )
        {
            const unsigned int order = n + 2;
            m_ep_psi[ i ][ n ] = ep -> get_shifted_psi( order );
            const auto q = ep -> get_qvector( order );
            m_ep_qx[ i ][ n ] = q.first;
            m_ep_qy[ i ][ n ] = q.second;
            if ( !std::isfinite( m_ep_psi[ i ][ n ] ) )
            {
                m_ep_ok = 0;
            }
        }
    }
}

int PPG04Treev1::fill_backgrounds( PHCompositeNode * topNode )
{
    for ( auto & rho : m_rho_nodes )
    {
        auto * obj = findNode::getClass< TowerRho >( topNode, rho.node );
        if ( !obj )
        {
            std::cout << "PPG04Treev1::process_event - missing rho node " << rho.node << ". Abort." << std::endl;
            return Fun4AllReturnCodes::ABORTRUN;
        }
        rho.rho = obj -> get_rho();
        rho.sigma = obj -> get_sigma();
    }
    for ( auto & bkg : m_background_nodes )
    {
        auto * obj = findNode::getClass< TowerBackground >( topNode, bkg.node );
        if ( !obj )
        {
            std::cout << "PPG04Treev1::process_event - missing background node " << bkg.node << ". Abort." << std::endl;
            return Fun4AllReturnCodes::ABORTRUN;
        }
        bkg.v2 = obj -> get_v2();
        bkg.psi2 = obj -> get_Psi2();
        bkg.flow_fail = obj -> get_flow_failure_flag() ? 1 : 0;
        bkg.ntowers = obj -> get_nTowersUsedForBkg();
        for ( int L = 0; L < k_nlayers; ++L )
        {
            const auto ue = obj -> get_UE( L );
            for ( size_t ieta = 0; ieta < ue.size() && ieta < static_cast< size_t >( k_neta ); ++ieta )
            {
                bkg.ue[ L ][ ieta ] = ue[ ieta ];
            }
        }
    }
    return Fun4AllReturnCodes::EVENT_OK;
}

int PPG04Treev1::fill_jets( PHCompositeNode * topNode )
{
    for ( auto & jets : m_jet_nodes )
    {
        auto * container = findNode::getClass< JetContainer >( topNode, jets.node );
        if ( !container )
        {
            std::cout << "PPG04Treev1::process_event - missing jet node " << jets.node << ". Abort." << std::endl;
            return Fun4AllReturnCodes::ABORTRUN;
        }
        for ( auto * jet : *container )
        {
            if ( !jet || jet -> get_pt() < jets.min_pt )
            {
                continue;
            }
            jets.pt.push_back( jet -> get_pt() );
            jets.eta.push_back( jet -> get_eta() );
            jets.phi.push_back( jet -> get_phi() );
            jets.e.push_back( jet -> get_e() );
        }
    }
    return Fun4AllReturnCodes::EVENT_OK;
}

int PPG04Treev1::End( PHCompositeNode * /*topNode*/ )
{
    std::cout << "PPG04Treev1::End - events seen " << m_n_seen << ", no vertex " << m_n_no_vertex
              << ", |z| > " << m_zvtx_max << " cm " << m_n_zvtx << ", filled " << m_n_filled << std::endl;

    PHTFileServer::get().cd( m_output_filename );
    m_tree -> Write();

    // tower positions (z = 0 frame): eta seen from a vertex at zvtx is asinh( ( z - zvtx ) / r )
    auto * geom = new TTree( "geom", "tower positions" );
    int layer = 0;
    int ieta = 0;
    int iphi = 0;
    float r = 0;
    float z = 0;
    float phi = 0;
    geom -> Branch( "layer", &layer, "layer/I" );
    geom -> Branch( "ieta", &ieta, "ieta/I" );
    geom -> Branch( "iphi", &iphi, "iphi/I" );
    geom -> Branch( "r", &r, "r/F" );
    geom -> Branch( "z", &z, "z/F" );
    geom -> Branch( "phi", &phi, "phi/F" );
    if ( m_have_geometry )
    {
        for ( layer = 0; layer < k_nlayers; ++layer )
        {
            for ( ieta = 0; ieta < k_neta; ++ieta )
            {
                for ( iphi = 0; iphi < k_nphi; ++iphi )
                {
                    r = m_geom_r[ layer ][ ieta ][ iphi ];
                    z = m_geom_z[ layer ][ ieta ][ iphi ];
                    phi = m_geom_phi[ layer ][ ieta ][ iphi ];
                    geom -> Fill();
                }
            }
        }
    }
    geom -> Write();

    auto * prov = new TTree( "provenance", "provenance" );
    std::string key;
    std::string value;
    prov -> Branch( "key", &key );
    prov -> Branch( "value", &value );
    auto all = m_provenance;
    all.emplace_back( "events_seen", std::to_string( m_n_seen ) );
    all.emplace_back( "events_no_vertex", std::to_string( m_n_no_vertex ) );
    all.emplace_back( "events_zvtx_cut", std::to_string( m_n_zvtx ) );
    all.emplace_back( "events_filled", std::to_string( m_n_filled ) );
    all.emplace_back( "zvtx_max", std::to_string( m_zvtx_max ) );
    all.emplace_back( "seed_offset", std::to_string( m_seed_offset ) );
    for ( size_t iR = 0; iR < m_radii.size(); ++iR )
    {
        all.emplace_back( "cone_radius_" + std::to_string( iR ), std::to_string( m_radii[ iR ] ) );
    }
    for ( const auto & set : m_tower_sets )
    {
        all.emplace_back( "tower_set_" + set.label, set.nodes[ 0 ] + " " + set.nodes[ 1 ] + " " + set.nodes[ 2 ] );
    }
    for ( const auto & rho : m_rho_nodes )
    {
        all.emplace_back( "rho_" + rho.label, rho.node );
    }
    for ( const auto & bkg : m_background_nodes )
    {
        all.emplace_back( "bkg_" + bkg.label, bkg.node );
    }
    for ( const auto & jets : m_jet_nodes )
    {
        all.emplace_back( "jet_" + jets.label, jets.node + " min_pt " + std::to_string( jets.min_pt ) );
    }
    for ( const auto & entry : all )
    {
        key = entry.first;
        value = entry.second;
        prov -> Fill();
    }
    prov -> Write();

    PHTFileServer::get().close();
    return Fun4AllReturnCodes::EVENT_OK;
}
