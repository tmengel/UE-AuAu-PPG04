#ifndef _PPG04TREEV1_H_
#define _PPG04TREEV1_H_

/*!
 * \file PPG04Treev1.h
 * \brief Flat event tree for the PPG-04 underlying-event analysis (random cones, calorimeter windows)
 * \author Tanner Mengel <tmengel@bnl.gov>
 * \date December 2026
 *
 * One entry per selected event. The event selection is made upstream (the module only requires an
 * MBD vertex inside |z| < zvtx_max). Stored per event:
 *   - event scalars: run, event, GL1 vectors and bunch number, MBD charge/time/hits per arm and per PMT,
 *     bunch class and corrected t0, centrality bin and centile, ZDC, vertex
 *   - tower energy maps [layer][ieta][iphi] (layers: retowered EMCal, IHCal, OHCal) for every tower
 *     set added with add_tower_set (unsubtracted, rho subtracted, iteratively subtracted, ...), and the
 *     good-tower mask of the first set. Energies, not E_T: the "geom" tree has the tower positions
 *   - rho per layer, tower backgrounds (v2, Psi2, flow flag, UE per eta ring), sEPD event planes
 *   - one random cone axis per event and, for every radius and tower set, the signed scalar sum of
 *     tower E_T per layer. E_T = E / cosh( eta ) with the tower eta seen from the event vertex.
 *     The same ( u, phi ) pair is used for all radii: eta = eta_min( R, z ) + u * ( eta_max - eta_min ),
 *     where the range is the vertex-dependent acceptance of the three layers shrunk by R, so every
 *     cone is fully contained. A radius without acceptance at this vertex has rc_valid = 0.
 *     Cones are never thrown again: masked towers are counted (rc_nbad) and cut offline.
 *     The random generator is seeded per event from ( run, event sequence, seed offset ).
 *   - jets of every jet node added with add_jet_node
 * Trees "geom" (tower positions) and "provenance" (key, value strings) are written once.
 */

#include <fun4all/SubsysReco.h>

#include <array>
#include <string>
#include <utility>
#include <vector>

class PHCompositeNode;
class TTree;

class PPG04Treev1 : public SubsysReco
{
 public:

    static constexpr int k_nlayers { 3 };
    static constexpr int k_neta { 24 };
    static constexpr int k_nphi { 64 };
    static constexpr int k_max_radii { 8 };
    static constexpr int k_npmt { 128 };
    static constexpr float k_eta_edge { 1.1 };

    explicit PPG04Treev1( const std::string & outputfilename = "ppg04_tree.root" );
    ~PPG04Treev1() override = default;

    int Init( PHCompositeNode * topNode ) override;
    int InitRun( PHCompositeNode * topNode ) override;
    int process_event( PHCompositeNode * topNode ) override;
    int End( PHCompositeNode * topNode ) override;

    // tower set: nodes <prefix>_CEMC_RETOWER<suffix>, <prefix>_HCALIN<suffix>, <prefix>_HCALOUT<suffix>.
    // the first set added defines the good-tower mask
    void add_tower_set( const std::string & label, const std::string & prefix, const std::string & suffix = "" );
    void add_rho_node( const std::string & label, const std::string & node );
    void add_background_node( const std::string & label, const std::string & node );
    void add_jet_node( const std::string & label, const std::string & node, const float min_pt = 0.0 );
    void add_provenance( const std::string & key, const std::string & value );

    void set_cone_radii( const std::vector< float > & radii );
    void set_seed_offset( const unsigned int offset ) { m_seed_offset = offset; }
    void set_zvtx_max( const float zmax ) { m_zvtx_max = zmax; }
    void set_save_towers( const bool val ) { m_save_towers = val; }
    void set_is_sim( const bool val ) { m_is_sim = val; }
    void set_minbias_node( const std::string & name ) { m_minbias_node = name; }
    // simulation: the segment and half of the input file ("...-<segment>-<half>.root") of this input manager go
    // into sim_segment and sim_half (event key of the truth trees) and into the random-cone seed
    void set_sim_input_manager( const std::string & name ) { m_sim_input_manager = name; }
    void set_gl1_node( const std::string & name ) { m_gl1_node = name; }
    void set_eventplane_node( const std::string & name ) { m_eventplane_node = name; }

 private:

    struct TowerSet
    {
        std::string label {};
        std::array< std::string, k_nlayers > nodes {};
        float e[ k_nlayers ][ k_neta ][ k_nphi ] {};
        float rc_sumet[ k_max_radii ][ k_nlayers ] {};
    };

    struct RhoNode
    {
        std::string label {};
        std::string node {};
        float rho { 0.0 };
        float sigma { 0.0 };
    };

    struct BackgroundNode
    {
        std::string label {};
        std::string node {};
        float v2 { 0.0 };
        float psi2 { 0.0 };
        int flow_fail { 0 };
        int ntowers { 0 };
        float ue[ k_nlayers ][ k_neta ] {};
    };

    struct JetNode
    {
        std::string label {};
        std::string node {};
        float min_pt { 0.0 };
        std::vector< float > pt {};
        std::vector< float > eta {};
        std::vector< float > phi {};
        std::vector< float > e {};
    };

    int get_geometry( PHCompositeNode * topNode );
    int fill_event( PHCompositeNode * topNode );
    int fill_towers( PHCompositeNode * topNode );
    void fill_cones();
    void fill_eventplane( PHCompositeNode * topNode );
    int fill_backgrounds( PHCompositeNode * topNode );
    int fill_jets( PHCompositeNode * topNode );
    void reset_event();

    // tower eta seen from a vertex at z
    float tower_eta( const int layer, const int ieta, const int iphi, const float zvtx ) const;
    // eta range in which a cone of radius R is contained in all three layers
    std::pair< float, float > cone_eta_range( const float radius, const float zvtx ) const;

    std::string m_output_filename { "ppg04_tree.root" };
    TTree * m_tree { nullptr };

    std::vector< TowerSet > m_tower_sets {};
    std::vector< RhoNode > m_rho_nodes {};
    std::vector< BackgroundNode > m_background_nodes {};
    std::vector< JetNode > m_jet_nodes {};
    std::vector< std::pair< std::string, std::string > > m_provenance {};
    std::vector< float > m_radii { 0.2, 0.3, 0.4, 0.5, 0.6 };

    unsigned int m_seed_offset { 0 };
    float m_zvtx_max { 60.0 };
    bool m_save_towers { true };
    bool m_is_sim { false };
    bool m_have_geometry { false };
    std::string m_minbias_node { "MinimumBiasInfo" };
    std::string m_sim_input_manager { "" };
    std::string m_sim_file { "" };
    std::string m_gl1_node { "14001" };
    std::string m_eventplane_node { "EventplaneinfoMap" };

    // geometry: tower position per layer (the retowered EMCal has the IHCal towers at the EMCal radius)
    float m_geom_r[ k_nlayers ][ k_neta ][ k_nphi ] {};
    float m_geom_z[ k_nlayers ][ k_neta ][ k_nphi ] {};
    float m_geom_phi[ k_nlayers ][ k_neta ][ k_nphi ] {};
    float m_layer_r[ k_nlayers ] {};

    // counters
    int m_event_id { -1 };
    int m_n_seen { 0 };
    int m_n_no_vertex { 0 };
    int m_n_zvtx { 0 };
    int m_n_filled { 0 };

    // event
    int m_run { 0 };
    int m_evtseq { 0 };
    float m_zvtx { -999.0 };
    int m_is_minbias { 0 };
    int m_bunch_class { -99 };
    float m_mbd_t0_corr { -999.0 };
    int m_cent_bin { -99 };
    float m_centile { -99.0 };
    float m_mbd_q[ 2 ] {};
    float m_mbd_t[ 2 ] {};
    int m_mbd_npmt[ 2 ] {};
    float m_mbd_t0 { -999.0 };
    float m_mbd_pmt_q[ k_npmt ] {};
    float m_mbd_pmt_tt[ k_npmt ] {};
    float m_zdc_e[ 2 ] {};
    unsigned long long m_gl1_scaled { 0 };
    unsigned long long m_gl1_live { 0 };
    int m_gl1_bunch { -1 };
    float m_sim_b { -999.0 };
    int m_sim_npart { -999 };
    int m_sim_ncoll { -999 };
    int m_sim_segment { -1 };
    int m_sim_half { -1 };

    // event planes: [ sEPD S, N, NS ][ order 2, 3 ]
    float m_ep_psi[ 3 ][ 2 ] {};
    float m_ep_qx[ 3 ][ 2 ] {};
    float m_ep_qy[ 3 ][ 2 ] {};
    int m_ep_ok { 0 };

    // towers
    unsigned char m_tower_good[ k_nlayers ][ k_neta ][ k_nphi ] {};

    // cones
    float m_rc_u { 0.0 };
    float m_rc_phi { 0.0 };
    float m_rc_eta[ k_max_radii ] {};
    float m_rc_eta_min[ k_max_radii ] {};
    float m_rc_eta_max[ k_max_radii ] {};
    int m_rc_valid[ k_max_radii ] {};
    int m_rc_ntow[ k_max_radii ][ k_nlayers ] {};
    int m_rc_nbad[ k_max_radii ][ k_nlayers ] {};
};

#endif // _PPG04TREEV1_H_
