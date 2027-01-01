// HOTMASK VERSION ( 2026-12-31 ): PPG04JetCone_v2.C with one change: the towers listed in the file named by the
// environment variable PPG04_HOTMASK ( lines "layer ieta iphi", calib/oo/hotmask_emcal_v1.txt ) are skipped in every
// cone sum ( overlay event and data partner ), as the towers masked in the production. The macro stops if
// PPG04_HOTMASK is not set. Jets, truth jets and the stored UE estimates are unchanged; h_rc_check_* is not 0 for a
// stored cone that holds a hot tower.
//
// PPG04JetCone_v3_hotmask.C ( 2026-12-29 ): PPG04JetCone.C with the centrality classes corrected.
// Centrality fix: cent_bin of CentralityReco is 1-100 ( 1 = most central percentile ). PPG04JetCone.C treated it as
// 0-based, so every class was one percentile too peripheral. Here: valid range 1-100,
// wake class k from ( cent_bin - 1 ) in [ edge_k, edge_k+1 ), 1 % axis of the h2_rc* histograms filled at cent_bin - 0.5.
// Nothing else is changed.
// The class histograms ( h2_jc_*, h2_jcm_*, h_ntrig*, h_rcall_* ) of the old macro cannot be repaired by an axis
// shift ( PPG04CentShift.C repairs only the 1 % axes ): they need a rerun with this version.
//
// PPG04JetCone_v3_hotmask.C
//
// Two cone measurements that need a jet axis in the event ( 2026-12-29 ):
//
// 1. Jet-conditioned cones ( "wake" pass ). For every event with a reconstructed R = 0.4 trigger jet ( leading
//    jet of the same subtraction set, |eta| < 0.7, p_T > 15 GeV ) n_wake cones of radius R = 0.2 and 0.4 are thrown
//    with eta uniform in the cone acceptance of the event and phi = phi_jet + dphi, dphi stratified over 2 pi.
//        h2_jc_<set>_r0X_c<k>_p<j>     |dphi| against delta E_T, centrality class k, trigger p_T bin j
//        h2_jcm_<set>_r0X_c<k>_p<j>    the same, trigger jet within 0.2 of a truth jet above 10 GeV ( overlay only )
//        h_ntrig_<set>_c<k>            trigger jets per p_T bin ( h_ntrigm: matched )
//        h_rcall_<set>_r0X_c<k>        delta E_T of the stored random cone of every event ( reference, no trigger )
//    A medium response to the jet would be a dphi-dependent shift of the mean that the overlay ( PYTHIA jets in
//    min-bias data, no medium response by construction ) does not have. In min-bias data most trigger jets are
//    upward fluctuations of the background: the data histograms then measure the correlation of the background
//    with itself ( flow residual, tower-tower correlation ), which is the baseline any wake search has to beat.
//
// 2. Overlay random cones with a truth-jet veto. n_cones cones per event and radius ( cone 0 = stored axis,
//    checked against the stored sums ); a cone is "vetoed" if it is closer than R + 0.4 to a truth R = 0.4 jet
//    above veto_pt ( the tree stores truth jets above 5 GeV ).
//        h2_rcov_<set>_r0X, h2_rcveto_<set>_r0X      centrality ( 1 % ) against delta E_T: all cones, cones passing the veto
//    and, if the data tree of the same run and segment is given ( same evtseq ), for the same cone in the data event
//        h2_rcda_<set>_r0X, h2_rcdaveto_<set>_r0X    delta E_T of the data event
//        h2_rcdiff_<set>_r0X, h2_rcdiffveto_<set>_r0X  overlay - data, cone by cone: what the embedded event adds to a
//                                                     cone away from its jets ( soft particles and the shift of the
//                                                     background estimate )
//        h_rc_check_<set>                             stored cone sum - recomputed ( must be 0 )
//
// Inputs:  tree file ( data or overlay ), data tree file or "NONE", output file.
// Sets:    rho, sub1, rhonf ( a set without branches in the tree is skipped ).
// Run:     root -l -b -q 'macros/analysis/PPG04JetCone_v3_hotmask.C+("tree.root","NONE","out.root")'

#ifndef _PPG04JETCONE_V3_HOTMASK_C_
#define _PPG04JETCONE_V3_HOTMASK_C_

#include <TFile.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TRandom3.h>
#include <TString.h>
#include <TSystem.h>
#include <TTree.h>

#include <cmath>
#include <fstream>
#include <iostream>
#include <map>
#include <sstream>
#include <string>
#include <vector>

namespace PPG04JetCone_v3_hotmaskUtils
{
    constexpr int k_nlayers { 3 };
    constexpr int k_neta { 24 };
    constexpr int k_nphi { 64 };
    constexpr int k_nradii { 5 };
    constexpr float k_radii[ k_nradii ] { 0.2, 0.3, 0.4, 0.5, 0.6 };
    constexpr int k_nsets { 3 };
    const char * const k_sets[ k_nsets ] { "rho", "sub1", "rhonf" };
    constexpr int k_ncent { 4 };
    constexpr int k_cent_edges[ k_ncent + 1 ] { 0, 10, 30, 50, 80 };
    constexpr int k_nwake_radii { 2 };
    constexpr int k_wake_radii[ k_nwake_radii ] { 0, 2 };
    constexpr int k_npt { 3 };
    constexpr float k_pt_edges[ k_npt + 1 ] { 15, 20, 30, 1000 };

    struct Event
    {
        int evtseq { 0 };
        int run { 0 };
        int cent_bin { -1 };
        float zvtx { 0 };
        float rc_phi { 0 };
        float rc_eta[ k_nradii ] {};
        float rc_eta_min[ k_nradii ] {};
        float rc_eta_max[ k_nradii ] {};
        int rc_valid[ k_nradii ] {};
        float rc_sumet[ k_nsets ][ k_nradii ][ k_nlayers ] {};
        UChar_t good[ k_nlayers ][ k_neta ][ k_nphi ] {};
        float e_set[ k_nsets ][ k_nlayers ][ k_neta ][ k_nphi ] {};
    };

    static bool hot[ k_nlayers ][ k_neta ][ k_nphi ] {};

    inline int load_hotmask()
    {
        const char * hotmask_file = gSystem -> Getenv( "PPG04_HOTMASK" );
        if ( !hotmask_file )
        {
            return 0;
        }
        std::ifstream in( hotmask_file );
        std::string line;
        int n = 0;
        while ( std::getline( in, line ) )
        {
            if ( line.empty() || line[ 0 ] == '#' ) { continue; }
            std::istringstream ss( line );
            int hl = -1, he = -1, hp = -1;
            if ( ss >> hl >> he >> hp && hl >= 0 && hl < k_nlayers && he >= 0 && he < k_neta && hp >= 0 && hp < k_nphi ) { hot[ hl ][ he ][ hp ] = true; ++n; }
        }
        return n;
    }

    inline float dphi_wrap( const float a, const float b )
    {
        float d = a - b;
        while ( d > M_PI ) { d -= 2 * M_PI; }
        while ( d < -M_PI ) { d += 2 * M_PI; }
        return d;
    }

    inline void connect( TTree * tree, Event & ev, const bool have_set[ k_nsets ] )
    {
        tree -> SetBranchStatus( "*", 0 );
        auto enable = [ & ]( const std::string & name, void * address )
        {
            tree -> SetBranchStatus( name.c_str(), 1 );
            tree -> SetBranchAddress( name.c_str(), address );
        };
        enable( "evtseq", &ev.evtseq );
        enable( "run", &ev.run );
        enable( "cent_bin", &ev.cent_bin );
        enable( "zvtx", &ev.zvtx );
        enable( "rc_phi", &ev.rc_phi );
        enable( "rc_eta", ev.rc_eta );
        enable( "rc_eta_min", ev.rc_eta_min );
        enable( "rc_eta_max", ev.rc_eta_max );
        enable( "rc_valid", ev.rc_valid );
        enable( "tower_good", ev.good );
        for ( int s = 0; s < k_nsets; ++s )
        {
            if ( have_set[ s ] )
            {
                enable( Form( "rc_sumet_%s", k_sets[ s ] ), ev.rc_sumet[ s ] );
                enable( Form( "tower_e_%s", k_sets[ s ] ), ev.e_set[ s ] );
            }
        }
    }

    // sum of tower E_T of every set in a cone; towers good in the event ( and in the partner event, if given )
    inline void cone_sum( const Event & ev, const Event * partner, const float eta[ k_nlayers ][ k_neta ][ k_nphi ],
                          const float geom_phi[ k_nlayers ][ k_neta ][ k_nphi ], const float c_eta, const float c_phi,
                          const float radius, const bool have_set[ k_nsets ], double sum[ k_nsets ], double sum_partner[ k_nsets ] )
    {
        const float r2 = radius * radius;
        for ( int s = 0; s < k_nsets; ++s )
        {
            sum[ s ] = 0;
            sum_partner[ s ] = 0;
        }
        for ( int L = 0; L < k_nlayers; ++L )
        {
            for ( int ieta = 0; ieta < k_neta; ++ieta )
            {
                // towers of one eta ring have the same eta to better than the cut needs: skip the ring early
                if ( std::abs( eta[ L ][ ieta ][ 0 ] - c_eta ) > radius + 0.05 )
                {
                    continue;
                }
                for ( int iphi = 0; iphi < k_nphi; ++iphi )
                {
                    if ( hot[ L ][ ieta ][ iphi ] || !ev.good[ L ][ ieta ][ iphi ] || ( partner && !partner -> good[ L ][ ieta ][ iphi ] ) )
                    {
                        continue;
                    }
                    const float de = eta[ L ][ ieta ][ iphi ] - c_eta;
                    const float dp = dphi_wrap( geom_phi[ L ][ ieta ][ iphi ], c_phi );
                    if ( de * de + dp * dp > r2 )
                    {
                        continue;
                    }
                    const double inv_cosh = 1.0 / std::cosh( eta[ L ][ ieta ][ iphi ] );
                    for ( int s = 0; s < k_nsets; ++s )
                    {
                        if ( !have_set[ s ] )
                        {
                            continue;
                        }
                        sum[ s ] += ev.e_set[ s ][ L ][ ieta ][ iphi ] * inv_cosh;
                        if ( partner )
                        {
                            sum_partner[ s ] += partner -> e_set[ s ][ L ][ ieta ][ iphi ] * inv_cosh;
                        }
                    }
                }
            }
        }
    }
}

int PPG04JetCone_v3_hotmask( const std::string & tree_file = "tree.root",
                  const std::string & data_file = "NONE",
                  const std::string & outfile   = "ppg04jetcone.root",
                  const int n_wake              = 16,
                  const int n_cones             = 10,
                  const float veto_pt           = 5.0,
                  const Long64_t max_events     = -1 )
{
    using namespace PPG04JetCone_v3_hotmaskUtils;

    const int n_hot = load_hotmask();
    std::cout << "PPG04JetCone_v3_hotmask - hot towers masked: " << n_hot << std::endl;
    if ( n_hot <= 0 )
    {
        std::cout << "PPG04JetCone_v3_hotmask - PPG04_HOTMASK not set or empty" << std::endl;
        return 1;
    }

    auto * f_in = TFile::Open( tree_file.c_str() );
    if ( !f_in || f_in -> IsZombie() )
    {
        std::cout << "PPG04JetCone_v3_hotmask - cannot open " << tree_file << std::endl;
        return 1;
    }
    auto * tree = dynamic_cast< TTree * >( f_in -> Get( "T" ) );
    auto * geom = dynamic_cast< TTree * >( f_in -> Get( "geom" ) );
    if ( !tree || !geom || geom -> GetEntries() != k_nlayers * k_neta * k_nphi )
    {
        std::cout << "PPG04JetCone_v3_hotmask - missing tree T or geom" << std::endl;
        return 1;
    }
    TTree * t_da = nullptr;
    if ( data_file != "NONE" )
    {
        auto * f_da = TFile::Open( data_file.c_str() );
        if ( !f_da || f_da -> IsZombie() )
        {
            std::cout << "PPG04JetCone_v3_hotmask - cannot open " << data_file << std::endl;
            return 1;
        }
        t_da = dynamic_cast< TTree * >( f_da -> Get( "T" ) );
        if ( !t_da )
        {
            std::cout << "PPG04JetCone_v3_hotmask - no tree T in " << data_file << std::endl;
            return 1;
        }
    }

    static float geom_r[ k_nlayers ][ k_neta ][ k_nphi ];
    static float geom_z[ k_nlayers ][ k_neta ][ k_nphi ];
    static float geom_phi[ k_nlayers ][ k_neta ][ k_nphi ];
    {
        int layer = 0;
        int ieta = 0;
        int iphi = 0;
        float r = 0;
        float z = 0;
        float phi = 0;
        geom -> SetBranchAddress( "layer", &layer );
        geom -> SetBranchAddress( "ieta", &ieta );
        geom -> SetBranchAddress( "iphi", &iphi );
        geom -> SetBranchAddress( "r", &r );
        geom -> SetBranchAddress( "z", &z );
        geom -> SetBranchAddress( "phi", &phi );
        for ( Long64_t i = 0; i < geom -> GetEntries(); ++i )
        {
            geom -> GetEntry( i );
            geom_r[ layer ][ ieta ][ iphi ] = r;
            geom_z[ layer ][ ieta ][ iphi ] = z;
            geom_phi[ layer ][ ieta ][ iphi ] = phi;
        }
    }

    bool have_set[ k_nsets ] {};
    for ( int s = 0; s < k_nsets; ++s )
    {
        have_set[ s ] = tree -> GetBranch( Form( "tower_e_%s", k_sets[ s ] ) ) && tree -> GetBranch( Form( "jet_%s_r04_pt", k_sets[ s ] ) )
                        && ( !t_da || t_da -> GetBranch( Form( "tower_e_%s", k_sets[ s ] ) ) );
        std::cout << "PPG04JetCone_v3_hotmask - set " << k_sets[ s ] << ( have_set[ s ] ? " used" : " not in the tree, skipped" ) << std::endl;
    }
    const bool have_truth = tree -> GetBranch( "jet_truth_r04_pt" ) != nullptr;

    static Event ev;
    static Event da;
    connect( tree, ev, have_set );
    std::vector< float > * jet_pt[ k_nsets ] {};
    std::vector< float > * jet_eta[ k_nsets ] {};
    std::vector< float > * jet_phi[ k_nsets ] {};
    for ( int s = 0; s < k_nsets; ++s )
    {
        if ( !have_set[ s ] )
        {
            continue;
        }
        const std::string base = Form( "jet_%s_r04", k_sets[ s ] );
        tree -> SetBranchStatus( ( base + "_pt" ).c_str(), 1 );
        tree -> SetBranchStatus( ( base + "_eta" ).c_str(), 1 );
        tree -> SetBranchStatus( ( base + "_phi" ).c_str(), 1 );
        tree -> SetBranchAddress( ( base + "_pt" ).c_str(), &jet_pt[ s ] );
        tree -> SetBranchAddress( ( base + "_eta" ).c_str(), &jet_eta[ s ] );
        tree -> SetBranchAddress( ( base + "_phi" ).c_str(), &jet_phi[ s ] );
    }
    std::vector< float > * tj_pt { nullptr };
    std::vector< float > * tj_eta { nullptr };
    std::vector< float > * tj_phi { nullptr };
    if ( have_truth )
    {
        for ( const char * q : { "jet_truth_r04_pt", "jet_truth_r04_eta", "jet_truth_r04_phi" } )
        {
            tree -> SetBranchStatus( q, 1 );
        }
        tree -> SetBranchAddress( "jet_truth_r04_pt", &tj_pt );
        tree -> SetBranchAddress( "jet_truth_r04_eta", &tj_eta );
        tree -> SetBranchAddress( "jet_truth_r04_phi", &tj_phi );
    }

    // index of the data events: ( run, evtseq ) -> entry
    std::map< std::pair< int, int >, Long64_t > index;
    if ( t_da )
    {
        t_da -> SetBranchStatus( "*", 0 );
        t_da -> SetBranchStatus( "run", 1 );
        t_da -> SetBranchStatus( "evtseq", 1 );
        t_da -> SetBranchAddress( "run", &da.run );
        t_da -> SetBranchAddress( "evtseq", &da.evtseq );
        for ( Long64_t i = 0; i < t_da -> GetEntries(); ++i )
        {
            t_da -> GetEntry( i );
            index[ { da.run, da.evtseq } ] = i;
        }
        connect( t_da, da, have_set );
    }

    auto * f_out = TFile::Open( outfile.c_str(), "RECREATE" );
    TH2D * h2_jc[ k_nsets ][ k_nwake_radii ][ k_ncent ][ k_npt ] {};
    TH2D * h2_jcm[ k_nsets ][ k_nwake_radii ][ k_ncent ][ k_npt ] {};
    TH1D * h_ntrig[ k_nsets ][ k_ncent ] {};
    TH1D * h_ntrigm[ k_nsets ][ k_ncent ] {};
    TH1D * h_rcall[ k_nsets ][ k_nradii ][ k_ncent ] {};
    TH2D * h2_rc[ 6 ][ k_nsets ][ k_nradii ] {};
    const char * const rc_names[ 6 ] { "rcov", "rcveto", "rcda", "rcdaveto", "rcdiff", "rcdiffveto" };
    TH1D * h_check[ k_nsets ] {};
    for ( int s = 0; s < k_nsets; ++s )
    {
        if ( !have_set[ s ] )
        {
            continue;
        }
        h_check[ s ] = new TH1D( Form( "h_rc_check_%s", k_sets[ s ] ), ";stored - recomputed [GeV];Cones", 200, -0.01, 0.01 );
        for ( int c = 0; c < k_ncent; ++c )
        {
            h_ntrig[ s ][ c ] = new TH1D( Form( "h_ntrig_%s_c%d", k_sets[ s ], c ), ";trigger p_{T} bin;Trigger jets", k_npt, -0.5, k_npt - 0.5 );
            h_ntrigm[ s ][ c ] = new TH1D( Form( "h_ntrigm_%s_c%d", k_sets[ s ], c ), ";trigger p_{T} bin;Matched trigger jets", k_npt, -0.5, k_npt - 0.5 );
            for ( int w = 0; w < k_nwake_radii; ++w )
            {
                const int r10 = static_cast< int >( std::lround( k_radii[ k_wake_radii[ w ] ] * 10 ) );
                for ( int j = 0; j < k_npt; ++j )
                {
                    h2_jc[ s ][ w ][ c ][ j ] = new TH2D( Form( "h2_jc_%s_r%02d_c%d_p%d", k_sets[ s ], r10, c, j ),
                                                          ";|#Delta#phi| [rad];#delta E_{T} [GeV]", 16, 0, M_PI, 600, -50, 100 );
                    h2_jcm[ s ][ w ][ c ][ j ] = new TH2D( Form( "h2_jcm_%s_r%02d_c%d_p%d", k_sets[ s ], r10, c, j ),
                                                           ";|#Delta#phi| [rad];#delta E_{T} [GeV]", 16, 0, M_PI, 600, -50, 100 );
                }
            }
            for ( int iR = 0; iR < k_nradii; ++iR )
            {
                h_rcall[ s ][ iR ][ c ] = new TH1D( Form( "h_rcall_%s_r%02d_c%d", k_sets[ s ], static_cast< int >( std::lround( k_radii[ iR ] * 10 ) ), c ),
                                                    ";#delta E_{T} [GeV];Cones", 600, -50, 100 );
            }
        }
        if ( !have_truth )
        {
            continue;
        }
        for ( int iR = 0; iR < k_nradii; ++iR )
        {
            const int r10 = static_cast< int >( std::lround( k_radii[ iR ] * 10 ) );
            for ( int k = 0; k < 6; ++k )
            {
                if ( k >= 2 && !t_da )
                {
                    continue;
                }
                const bool diff = ( k >= 4 );
                h2_rc[ k ][ s ][ iR ] = new TH2D( Form( "h2_%s_%s_r%02d", rc_names[ k ], k_sets[ s ], r10 ), ";Centrality [%];#delta E_{T} [GeV]",
                                                  100, 0, 100, diff ? 1200 : 1500, diff ? -30 : -50, diff ? 30 : 100 );
            }
        }
    }
    auto * h_events = new TH1D( "h_events", ";0 read, 1 with centrality class, 2 matched to data;Events", 3, -0.5, 2.5 );

    static float eta[ k_nlayers ][ k_neta ][ k_nphi ];
    TRandom3 rng;
    double sum[ k_nsets ] {};
    double sum_da[ k_nsets ] {};
    const Long64_t nentries = ( max_events > 0 && max_events < tree -> GetEntries() ) ? max_events : tree -> GetEntries();
    for ( Long64_t i = 0; i < nentries; ++i )
    {
        tree -> GetEntry( i );
        h_events -> Fill( 0 );
        int c = -1;
        for ( int k = 0; k < k_ncent; ++k )
        {
            if ( ev.cent_bin - 1 >= k_cent_edges[ k ] && ev.cent_bin - 1 < k_cent_edges[ k + 1 ] )
            {
                c = k;
            }
        }
        if ( ev.cent_bin < 1 || ev.cent_bin > 100 )
        {
            continue;
        }
        rng.SetSeed( 7919u * static_cast< unsigned int >( ev.run ) + static_cast< unsigned int >( ev.evtseq ) + 104729u );
        for ( int L = 0; L < k_nlayers; ++L )
        {
            for ( int ieta = 0; ieta < k_neta; ++ieta )
            {
                for ( int iphi = 0; iphi < k_nphi; ++iphi )
                {
                    eta[ L ][ ieta ][ iphi ] = std::asinh( ( geom_z[ L ][ ieta ][ iphi ] - ev.zvtx ) / geom_r[ L ][ ieta ][ iphi ] );
                }
            }
        }

        // 1. jet-conditioned cones
        if ( c >= 0 )
        {
            h_events -> Fill( 1 );
            for ( int s = 0; s < k_nsets; ++s )
            {
                if ( !have_set[ s ] )
                {
                    continue;
                }
                for ( int iR = 0; iR < k_nradii; ++iR )
                {
                    if ( ev.rc_valid[ iR ] )
                    {
                        h_rcall[ s ][ iR ][ c ] -> Fill( ev.rc_sumet[ s ][ iR ][ 0 ] + ev.rc_sumet[ s ][ iR ][ 1 ] + ev.rc_sumet[ s ][ iR ][ 2 ] );
                    }
                }
                int lead = -1;
                for ( size_t j = 0; j < jet_pt[ s ] -> size(); ++j )
                {
                    if ( std::abs( jet_eta[ s ] -> at( j ) ) < 0.7 && ( lead < 0 || jet_pt[ s ] -> at( j ) > jet_pt[ s ] -> at( lead ) ) )
                    {
                        lead = j;
                    }
                }
                if ( lead < 0 || jet_pt[ s ] -> at( lead ) < k_pt_edges[ 0 ] )
                {
                    continue;
                }
                int pbin = 0;
                while ( pbin < k_npt - 1 && jet_pt[ s ] -> at( lead ) >= k_pt_edges[ pbin + 1 ] )
                {
                    ++pbin;
                }
                const float j_eta = jet_eta[ s ] -> at( lead );
                const float j_phi = jet_phi[ s ] -> at( lead );
                bool matched = false;
                if ( have_truth )
                {
                    for ( size_t t = 0; t < tj_pt -> size(); ++t )
                    {
                        const float de = tj_eta -> at( t ) - j_eta;
                        const float dp = dphi_wrap( tj_phi -> at( t ), j_phi );
                        if ( tj_pt -> at( t ) > 10 && de * de + dp * dp < 0.04 )
                        {
                            matched = true;
                        }
                    }
                }
                h_ntrig[ s ][ c ] -> Fill( pbin );
                if ( matched )
                {
                    h_ntrigm[ s ][ c ] -> Fill( pbin );
                }
                for ( int w = 0; w < k_nwake_radii; ++w )
                {
                    const int iR = k_wake_radii[ w ];
                    if ( !ev.rc_valid[ iR ] )
                    {
                        continue;
                    }
                    for ( int k = 0; k < n_wake; ++k )
                    {
                        const float dphi = ( k + rng.Uniform() ) * 2 * M_PI / n_wake;
                        const float c_eta = ev.rc_eta_min[ iR ] + rng.Uniform() * ( ev.rc_eta_max[ iR ] - ev.rc_eta_min[ iR ] );
                        bool only[ k_nsets ] {};
                        only[ s ] = true;
                        cone_sum( ev, nullptr, eta, geom_phi, c_eta, j_phi + dphi, k_radii[ iR ], only, sum, sum_da );
                        const float adphi = std::abs( dphi_wrap( dphi, 0 ) );
                        h2_jc[ s ][ w ][ c ][ pbin ] -> Fill( adphi, sum[ s ] );
                        if ( matched )
                        {
                            h2_jcm[ s ][ w ][ c ][ pbin ] -> Fill( adphi, sum[ s ] );
                        }
                    }
                }
            }
        }

        // 2. cones with a truth-jet veto
        if ( !have_truth )
        {
            continue;
        }
        const Event * partner = nullptr;
        if ( t_da )
        {
            const auto it = index.find( { ev.run, ev.evtseq } );
            if ( it != index.end() )
            {
                t_da -> GetEntry( it -> second );
                if ( std::abs( ev.zvtx - da.zvtx ) < 0.01 && ev.cent_bin == da.cent_bin )
                {
                    partner = &da;
                    h_events -> Fill( 2 );
                }
            }
        }
        for ( int iR = 0; iR < k_nradii; ++iR )
        {
            if ( !ev.rc_valid[ iR ] )
            {
                continue;
            }
            for ( int k = 0; k < n_cones; ++k )
            {
                const float c_eta = ( k == 0 ) ? ev.rc_eta[ iR ] : ev.rc_eta_min[ iR ] + rng.Uniform() * ( ev.rc_eta_max[ iR ] - ev.rc_eta_min[ iR ] );
                const float c_phi = ( k == 0 ) ? ev.rc_phi : rng.Uniform( -M_PI, M_PI );
                bool veto = true;
                for ( size_t t = 0; t < tj_pt -> size(); ++t )
                {
                    const float de = tj_eta -> at( t ) - c_eta;
                    const float dp = dphi_wrap( tj_phi -> at( t ), c_phi );
                    const float dmin = k_radii[ iR ] + 0.4;
                    if ( tj_pt -> at( t ) > veto_pt && de * de + dp * dp < dmin * dmin )
                    {
                        veto = false;
                    }
                }
                // cone sums over the towers good in the overlay event ( as the stored sums and the data cones )
                cone_sum( ev, nullptr, eta, geom_phi, c_eta, c_phi, k_radii[ iR ], have_set, sum, sum_da );
                for ( int s = 0; s < k_nsets; ++s )
                {
                    if ( !have_set[ s ] )
                    {
                        continue;
                    }
                    if ( k == 0 )
                    {
                        h_check[ s ] -> Fill( ev.rc_sumet[ s ][ iR ][ 0 ] + ev.rc_sumet[ s ][ iR ][ 1 ] + ev.rc_sumet[ s ][ iR ][ 2 ] - sum[ s ] );
                    }
                    h2_rc[ 0 ][ s ][ iR ] -> Fill( ev.cent_bin - 0.5, sum[ s ] );
                    if ( veto )
                    {
                        h2_rc[ 1 ][ s ][ iR ] -> Fill( ev.cent_bin - 0.5, sum[ s ] );
                    }
                }
                if ( !partner )
                {
                    continue;
                }
                // paired: towers good in both events
                cone_sum( ev, partner, eta, geom_phi, c_eta, c_phi, k_radii[ iR ], have_set, sum, sum_da );
                for ( int s = 0; s < k_nsets; ++s )
                {
                    if ( !have_set[ s ] )
                    {
                        continue;
                    }
                    h2_rc[ 2 ][ s ][ iR ] -> Fill( ev.cent_bin - 0.5, sum_da[ s ] );
                    h2_rc[ 4 ][ s ][ iR ] -> Fill( ev.cent_bin - 0.5, sum[ s ] - sum_da[ s ] );
                    if ( veto )
                    {
                        h2_rc[ 3 ][ s ][ iR ] -> Fill( ev.cent_bin - 0.5, sum_da[ s ] );
                        h2_rc[ 5 ][ s ][ iR ] -> Fill( ev.cent_bin - 0.5, sum[ s ] - sum_da[ s ] );
                    }
                }
            }
        }
    }

    f_out -> Write();
    std::cout << "PPG04JetCone_v3_hotmask - read " << h_events -> GetBinContent( 1 ) << " events, in a class " << h_events -> GetBinContent( 2 )
              << ", matched to data " << h_events -> GetBinContent( 3 ) << std::endl;
    for ( int s = 0; s < k_nsets; ++s )
    {
        if ( !have_set[ s ] )
        {
            continue;
        }
        std::cout << k_sets[ s ] << " check rms " << h_check[ s ] -> GetRMS() << " mean " << h_check[ s ] -> GetMean()
                  << " under/over " << h_check[ s ] -> GetBinContent( 0 ) + h_check[ s ] -> GetBinContent( 201 ) << std::endl;
        for ( int c = 0; c < k_ncent; ++c )
        {
            std::cout << Form( "  %2d-%2d %%  triggers %5.0f %5.0f %5.0f  matched %5.0f %5.0f %5.0f", k_cent_edges[ c ], k_cent_edges[ c + 1 ],
                               h_ntrig[ s ][ c ] -> GetBinContent( 1 ), h_ntrig[ s ][ c ] -> GetBinContent( 2 ), h_ntrig[ s ][ c ] -> GetBinContent( 3 ),
                               h_ntrigm[ s ][ c ] -> GetBinContent( 1 ), h_ntrigm[ s ][ c ] -> GetBinContent( 2 ), h_ntrigm[ s ][ c ] -> GetBinContent( 3 ) ) << std::endl;
        }
        if ( have_truth )
        {
            for ( int k = 0; k < 6; ++k )
            {
                if ( h2_rc[ k ][ s ][ 2 ] )
                {
                    auto * h = h2_rc[ k ][ s ][ 2 ] -> ProjectionY( "h_tmp", 1, 10 );
                    std::cout << Form( "  R = 0.4, 0-10 %%  %-10s n %8.0f mean %+7.3f rms %6.3f", rc_names[ k ], h -> GetEntries(), h -> GetMean(), h -> GetRMS() ) << std::endl;
                    delete h;
                }
            }
        }
    }
    f_out -> Close();
    std::cout << "Wrote " << outfile << std::endl;
    return 0;
}

#endif
