// PPG04EPDepTruth.C ( 2026-12-30 )
// Event-plane dependence of the random-cone delta E_T and of the jet response in the Au+Au simulation ( run 31,
// HIJING with the flow afterburner ), evaluated against two planes:
//   t   the generator-level Psi_n of the afterburner ( from the DST EventHeader, PPG04TruthPsi.C ): independent of
//       the subtraction
//   r   the reconstructed sEPD Psi_n ( combined N+S plane ): the plane the flow modulation of the subtraction uses
// The subtraction is the one stored in the trees ( modulation with the reconstructed sEPD Psi_2 and an event-wise
// v2 from the calorimeter ). In data the evaluation plane and the subtraction plane are the same angle
// ( PPG04EPDep.C ); here the evaluation against t removes that dependence, and r repeats the data procedure.
// Forked from PPG04EPDep.C ( cones ) and PPG04ProbeEP.C ( response ); the simulation event weights are those of
// PPG04Hists_v8.C: w = w_z( cent, z ) * w_x( cent, E'_T ) with E'_T from the HIJING-only towers ( set hij if stored,
// raw otherwise ) scaled per layer; weight files of calib/sim are in the old class convention ( x bin
// cent_bin + 1 ). The jet fills use the jet-target weight where it is defined. Without weight files all weights
// are 1.
//
// Inputs: tree file or text file with one tree file per line ( trees "T", "geom" ); file with the tree "P" of
//         PPG04TruthPsi.C ( all segments; joined on sim_segment, sim_half, evtseq; sim_b must agree ).
// Cones are filled only for trees without truth jets ( HIJING-only towers ); the response only for trees with
// truth jets ( embedded PYTHIA; the jet is isotropic with respect to the HIJING plane ).
// Events without a partner row are counted and skipped.
//
// Histograms ( plane <p> = t, r; <set>; radius tag r0X; n = 2, 3 ):
//   cones, sets raw, rho ( with modulation ), rhonf, sub1, sub1fl; class c<k> = 10 % classes of 0-80 %:
//     h2_dphi2_<p>_<set>_r0X_c<k>     delta E_T against |phi_cone - Psi_2| folded into [ 0, pi / 2 ] ( 6 bins )
//     p_m_<set>_r0X, p_msq_           < delta >, < delta^2 > against cent_bin - 0.5
//     p_c<n>_<p>_<set>_r0X, p_c<n>sq_ < delta cos n( phi - Psi_n ) >, < delta^2 cos n( phi - Psi_n ) >
//   response, sets sub1, rho, rhonf, sub1fl; class c<k> of 0-10, 10-30, 30-50, 50-80 %; truth pT t<j> of 10-20,
//   20-30, 30-40, 40-80 GeV ( closest reconstructed jet within 0.75 R of the truth axis ):
//     h2_jes_dphi_<p>_<set>_r0X_c<k>_t<j>, p_eff_dphi_<p>_...
//     p_jes_ / p_jessq_<set>_r0X_t<j>, p_jesc2_ / p_jessqc2_<p>_<set>_r0X_t<j> against cent_bin - 0.5
//   planes ( against cent_bin - 0.5 ):
//     p_rt<n>, p_st<n>, p_nt<n>       < cos n( Psi_reco - Psi_truth ) > for N+S, S, N: the true resolution
//     p_res<n>                        < cos n( Psi_S - Psi_N ) >: sub-event estimate as in data
//     p_v2sub_<set>                   event-wise v2 of the subtraction ( rho, sub1fl )
//     p_v2subt_<set>                  v2 cos 2( Psi_sub - Psi_truth ): modulation removed along the true plane
//     p_fail_<set>                    fraction of events with the flow fit failed
//   h_events                          0 read, 1 centrality, 2 vertex, 3 event plane, 4 with truth row, 5 weight > 0
// Run: root -l -b -q 'macros/analysis/PPG04EPDepTruth.C+("in.list","truthpsi.root","out.root","weights.root")'

#ifndef _PPG04EPDEPTRUTH_C_
#define _PPG04EPDEPTRUTH_C_

#include <TChain.h>
#include <TFile.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TProfile.h>
#include <TRandom3.h>
#include <TString.h>
#include <TTree.h>

#include <array>
#include <cmath>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <unordered_map>
#include <vector>

namespace PPG04EPDepTruthUtils
{
    constexpr int k_nlayers { 3 };
    constexpr int k_neta { 24 };
    constexpr int k_nphi { 64 };
    constexpr int k_nradii { 5 };
    constexpr int k_nsets { 5 };
    constexpr int k_nclass { 8 };
    constexpr int k_ndphi { 6 };
    constexpr int k_nplanes { 2 };
    constexpr float k_radii[ k_nradii ] { 0.2, 0.3, 0.4, 0.5, 0.6 };
    const char * const k_sets[ k_nsets ] { "raw", "rho", "rhonf", "sub1", "sub1fl" };
    const char * const k_planes[ k_nplanes ] { "t", "r" };
    constexpr int k_njsets { 4 };
    const char * const k_jsets[ k_njsets ] { "sub1", "rho", "rhonf", "sub1fl" };
    constexpr int k_ncent { 4 };
    constexpr int k_cent_edges[ k_ncent + 1 ] { 0, 10, 30, 50, 80 };
    constexpr int k_npt { 4 };
    constexpr float k_pt_edges[ k_npt + 1 ] { 10, 20, 30, 40, 80 };

    inline float dphi_wrap( const float a, const float b )
    {
        float d = a - b;
        while ( d > M_PI ) { d -= 2 * M_PI; }
        while ( d < -M_PI ) { d += 2 * M_PI; }
        return d;
    }

    // | phi - psi | folded into [ 0, pi / n ]
    inline double fold( const double phi, const double psi, const int n )
    {
        const double period = 2 * M_PI / n;
        double d = std::fmod( phi - psi, period );
        if ( d < 0 ) { d += period; }
        if ( d > period / 2 ) { d = period - d; }
        return d;
    }

    inline ULong64_t key( const int segment, const int half, const int evtseq )
    {
        return ( static_cast< ULong64_t >( segment ) << 33 ) | ( static_cast< ULong64_t >( half & 1 ) << 32 ) | static_cast< ULong64_t >( static_cast< unsigned int >( evtseq ) );
    }
}

int PPG04EPDepTruth( const std::string & infile          = "in.list",
                     const std::string & truth_file      = "truthpsi.root",
                     const std::string & outfile         = "ppg04epdeptruth.root",
                     const std::string & weight_file     = "",
                     const std::string & jet_weight_file = "",
                     const std::string & scales          = "1.01,1.31,1.34",
                     const Long64_t max_events           = -1,
                     const int ncones                    = 10,
                     const float zmax                    = 60.,
                     const float min_pt                  = 10. )
{
    using namespace PPG04EPDepTruthUtils;

    std::vector< std::string > files;
    if ( infile.size() > 5 && infile.substr( infile.size() - 5 ) == ".root" )
    {
        files.push_back( infile );
    }
    else
    {
        std::ifstream list( infile );
        std::string line;
        while ( std::getline( list, line ) )
        {
            if ( !line.empty() ) { files.push_back( line ); }
        }
    }
    if ( files.empty() )
    {
        std::cout << "PPG04EPDepTruth - no input files in " << infile << std::endl;
        return 1;
    }
    double scale[ k_nlayers ] { 1, 1, 1 };
    {
        std::stringstream ss( scales );
        std::string item;
        int n = 0;
        while ( std::getline( ss, item, ',' ) && n < k_nlayers )
        {
            scale[ n++ ] = std::stod( item );
        }
    }

    // --- generator-level planes
    std::unordered_map< ULong64_t, std::array< float, 3 > > truth;    // Psi_2, Psi_3, b
    {
        auto * ft = TFile::Open( truth_file.c_str() );
        auto * P = ( ft && !ft -> IsZombie() ) ? dynamic_cast< TTree * >( ft -> Get( "P" ) ) : nullptr;
        if ( !P )
        {
            std::cout << "PPG04EPDepTruth - no tree P in " << truth_file << std::endl;
            return 1;
        }
        int p_segment = 0;
        int p_half = 0;
        int p_evtseq = 0;
        float p_psi[ 6 ];
        float p_b = 0;
        P -> SetBranchAddress( "sim_segment", &p_segment );
        P -> SetBranchAddress( "sim_half", &p_half );
        P -> SetBranchAddress( "evtseq", &p_evtseq );
        P -> SetBranchAddress( "psi", p_psi );
        P -> SetBranchAddress( "sim_b", &p_b );
        truth.reserve( P -> GetEntries() );
        Long64_t n_dup = 0;
        for ( Long64_t i = 0; i < P -> GetEntries(); ++i )
        {
            P -> GetEntry( i );
            const auto result = truth.emplace( key( p_segment, p_half, p_evtseq ), std::array< float, 3 > { p_psi[ 1 ], p_psi[ 2 ], p_b } );
            if ( !result.second ) { ++n_dup; }
        }
        std::cout << "PPG04EPDepTruth - truth rows " << truth.size() << ", duplicate keys " << n_dup << std::endl;
        ft -> Close();
        if ( n_dup > 0 )
        {
            return 1;
        }
    }

    // --- event weights
    TH2D * h2_zweight = nullptr;
    TH2D * h2_xweight = nullptr;
    TH2D * h2_xweight_jet = nullptr;
    if ( !weight_file.empty() )
    {
        auto * fw = TFile::Open( weight_file.c_str() );
        if ( !fw || fw -> IsZombie() )
        {
            std::cout << "PPG04EPDepTruth - cannot open " << weight_file << std::endl;
            return 1;
        }
        h2_zweight = dynamic_cast< TH2D * >( fw -> Get( "h2_zweight" ) );
        h2_xweight = dynamic_cast< TH2D * >( fw -> Get( "h2_xweight" ) );
        if ( !h2_zweight || !h2_xweight )
        {
            std::cout << "PPG04EPDepTruth - no h2_zweight / h2_xweight in " << weight_file << std::endl;
            return 1;
        }
        h2_zweight -> SetDirectory( nullptr );
        h2_xweight -> SetDirectory( nullptr );
        fw -> Close();
        if ( !jet_weight_file.empty() )
        {
            auto * fj = TFile::Open( jet_weight_file.c_str() );
            h2_xweight_jet = ( fj && !fj -> IsZombie() ) ? dynamic_cast< TH2D * >( fj -> Get( "h2_xweight" ) ) : nullptr;
            if ( !h2_xweight_jet )
            {
                std::cout << "PPG04EPDepTruth - no h2_xweight in " << jet_weight_file << std::endl;
                return 1;
            }
            h2_xweight_jet -> SetDirectory( nullptr );
            fj -> Close();
        }
    }

    // --- geometry
    auto * f0 = TFile::Open( files[ 0 ].c_str() );
    if ( !f0 || f0 -> IsZombie() )
    {
        std::cout << "PPG04EPDepTruth - cannot open " << files[ 0 ] << std::endl;
        return 1;
    }
    auto * geom = dynamic_cast< TTree * >( f0 -> Get( "geom" ) );
    if ( !geom || geom -> GetEntries() != k_nlayers * k_neta * k_nphi )
    {
        std::cout << "PPG04EPDepTruth - no usable geom tree in " << files[ 0 ] << std::endl;
        return 1;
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
    f0 -> Close();

    auto * T = new TChain( "T" );
    for ( const auto & name : files )
    {
        T -> Add( name.c_str() );
    }
    if ( !T -> GetBranch( "ep_ok" ) || !T -> GetBranch( "ep_psi" ) || !T -> GetBranch( "tower_good" ) || !T -> GetBranch( "sim_segment" ) )
    {
        std::cout << "PPG04EPDepTruth - tree without event planes, tower maps or simulation segment" << std::endl;
        return 1;
    }
    const bool has_jets = ( T -> GetBranch( "jet_truth_r04_pt" ) != nullptr );
    const bool has_hij = ( T -> GetBranch( "tower_e_hij" ) != nullptr );
    const bool do_cones = !has_jets;

    int run = 0;
    int evtseq = 0;
    int cent_bin = -99;
    float zvtx = -999;
    int sim_segment = -1;
    int sim_half = -1;
    float sim_b = 0;
    int ep_ok = 0;
    float ep_psi[ 3 ][ 2 ];
    float sub_v2[ 2 ] {};
    float sub_psi2[ 2 ] {};
    int sub_fail[ 2 ] {};
    const char * const sub_names[ 2 ] { "rho", "sub1fl" };
    float rc_phi = 0;
    float rc_eta[ k_nradii ];
    float rc_eta_min[ k_nradii ];
    float rc_eta_max[ k_nradii ];
    int rc_valid[ k_nradii ];
    static UChar_t tower_good[ k_nlayers ][ k_neta ][ k_nphi ];
    static float tower_e[ k_nsets ][ k_nlayers ][ k_neta ][ k_nphi ];
    static float tower_e_hij[ k_nlayers ][ k_neta ][ k_nphi ];
    static float rc_sumet[ k_nsets ][ k_nradii ][ k_nlayers ];
    std::vector< float > * tj_pt[ k_nradii ] {};
    std::vector< float > * tj_eta[ k_nradii ] {};
    std::vector< float > * tj_phi[ k_nradii ] {};
    std::vector< float > * rj_pt[ k_njsets ][ k_nradii ] {};
    std::vector< float > * rj_eta[ k_njsets ][ k_nradii ] {};
    std::vector< float > * rj_phi[ k_njsets ][ k_nradii ] {};
    bool jet_radius[ k_nradii ] {};

    T -> SetBranchStatus( "*", 0 );
    auto enable = [ T ]( const std::string & name, void * address )
    {
        T -> SetBranchStatus( name.c_str(), 1 );
        T -> SetBranchAddress( name.c_str(), address );
    };
    enable( "run", &run );
    enable( "evtseq", &evtseq );
    enable( "cent_bin", &cent_bin );
    enable( "zvtx", &zvtx );
    enable( "sim_segment", &sim_segment );
    enable( "sim_half", &sim_half );
    enable( "sim_b", &sim_b );
    enable( "ep_ok", &ep_ok );
    enable( "ep_psi", ep_psi );
    for ( int k = 0; k < 2; ++k )
    {
        enable( Form( "bkg_%s_v2", sub_names[ k ] ), &sub_v2[ k ] );
        enable( Form( "bkg_%s_psi2", sub_names[ k ] ), &sub_psi2[ k ] );
        enable( Form( "bkg_%s_flow_fail", sub_names[ k ] ), &sub_fail[ k ] );
    }
    enable( "rc_phi", &rc_phi );
    enable( "rc_eta", rc_eta );
    enable( "rc_eta_min", rc_eta_min );
    enable( "rc_eta_max", rc_eta_max );
    enable( "rc_valid", rc_valid );
    enable( "tower_good", tower_good );
    enable( "tower_e_raw", tower_e[ 0 ] );
    if ( has_hij )
    {
        enable( "tower_e_hij", tower_e_hij );
    }
    if ( do_cones )
    {
        for ( int s = 0; s < k_nsets; ++s )
        {
            if ( s > 0 ) { enable( Form( "tower_e_%s", k_sets[ s ] ), tower_e[ s ] ); }
            enable( Form( "rc_sumet_%s", k_sets[ s ] ), rc_sumet[ s ] );
        }
    }
    else
    {
        for ( int iR = 0; iR < k_nradii; ++iR )
        {
            const int r10 = static_cast< int >( std::lround( k_radii[ iR ] * 10 ) );
            if ( !T -> GetBranch( Form( "jet_truth_r%02d_pt", r10 ) ) )
            {
                continue;
            }
            jet_radius[ iR ] = true;
            enable( Form( "jet_truth_r%02d_pt", r10 ), &tj_pt[ iR ] );
            enable( Form( "jet_truth_r%02d_eta", r10 ), &tj_eta[ iR ] );
            enable( Form( "jet_truth_r%02d_phi", r10 ), &tj_phi[ iR ] );
            for ( int s = 0; s < k_njsets; ++s )
            {
                enable( Form( "jet_%s_r%02d_pt", k_jsets[ s ], r10 ), &rj_pt[ s ][ iR ] );
                enable( Form( "jet_%s_r%02d_eta", k_jsets[ s ], r10 ), &rj_eta[ s ][ iR ] );
                enable( Form( "jet_%s_r%02d_phi", k_jsets[ s ], r10 ), &rj_phi[ s ][ iR ] );
            }
        }
    }

    auto * fout = TFile::Open( outfile.c_str(), "RECREATE" );
    if ( !fout || fout -> IsZombie() )
    {
        std::cout << "PPG04EPDepTruth - cannot write " << outfile << std::endl;
        return 1;
    }
    const char * cx = ";Centrality [%]";
    TH2D * h2_dphi[ k_nplanes ][ k_nsets ][ k_nradii ][ k_nclass ] {};
    TProfile * p_m[ k_nsets ][ k_nradii ] {};
    TProfile * p_msq[ k_nsets ][ k_nradii ] {};
    TProfile * p_c[ k_nplanes ][ 2 ][ k_nsets ][ k_nradii ] {};
    TProfile * p_csq[ k_nplanes ][ 2 ][ k_nsets ][ k_nradii ] {};
    if ( do_cones )
    {
        for ( int s = 0; s < k_nsets; ++s )
        {
            const double lo = ( s == 0 ) ? -20. : -60.;
            const double hi = ( s == 0 ) ? 380. : 140.;
            for ( int iR = 0; iR < k_nradii; ++iR )
            {
                const int r10 = static_cast< int >( std::lround( k_radii[ iR ] * 10 ) );
                p_m[ s ][ iR ] = new TProfile( Form( "p_m_%s_r%02d", k_sets[ s ], r10 ), Form( "%s;< #delta E_{T} > [GeV]", cx ), 100, 0, 100 );
                p_msq[ s ][ iR ] = new TProfile( Form( "p_msq_%s_r%02d", k_sets[ s ], r10 ), Form( "%s;< #delta E_{T}^{2} > [GeV^{2}]", cx ), 100, 0, 100 );
                for ( int p = 0; p < k_nplanes; ++p )
                {
                    for ( int c = 0; c < k_nclass; ++c )
                    {
                        h2_dphi[ p ][ s ][ iR ][ c ] = new TH2D( Form( "h2_dphi2_%s_%s_r%02d_c%d", k_planes[ p ], k_sets[ s ], r10, c ),
                                                                 ";|#phi^{cone} - #Psi_{2}| [rad];#delta E_{T} [GeV]", k_ndphi, 0, M_PI / 2, 800, lo, hi );
                        h2_dphi[ p ][ s ][ iR ][ c ] -> Sumw2();
                    }
                    for ( int n = 2; n <= 3; ++n )
                    {
                        p_c[ p ][ n - 2 ][ s ][ iR ] = new TProfile( Form( "p_c%d_%s_%s_r%02d", n, k_planes[ p ], k_sets[ s ], r10 ), Form( "%s;< #delta E_{T} cos > [GeV]", cx ), 100, 0, 100 );
                        p_csq[ p ][ n - 2 ][ s ][ iR ] = new TProfile( Form( "p_c%dsq_%s_%s_r%02d", n, k_planes[ p ], k_sets[ s ], r10 ), Form( "%s;< #delta E_{T}^{2} cos > [GeV^{2}]", cx ), 100, 0, 100 );
                    }
                }
            }
        }
    }
    TH2D * h2_jes[ k_nplanes ][ k_njsets ][ k_nradii ][ k_ncent ][ k_npt ] {};
    TProfile * p_eff[ k_nplanes ][ k_njsets ][ k_nradii ][ k_ncent ][ k_npt ] {};
    TProfile * p_jes[ 2 ][ k_njsets ][ k_nradii ][ k_npt ] {};
    TProfile * p_jesc[ k_nplanes ][ 2 ][ k_njsets ][ k_nradii ][ k_npt ] {};
    if ( has_jets )
    {
        for ( int s = 0; s < k_njsets; ++s )
        {
            for ( int iR = 0; iR < k_nradii; ++iR )
            {
                if ( !jet_radius[ iR ] )
                {
                    continue;
                }
                const int r10 = static_cast< int >( std::lround( k_radii[ iR ] * 10 ) );
                for ( int j = 0; j < k_npt; ++j )
                {
                    p_jes[ 0 ][ s ][ iR ][ j ] = new TProfile( Form( "p_jes_%s_r%02d_t%d", k_jsets[ s ], r10, j ), Form( "%s;< p_{T}^{reco} / p_{T}^{truth} >", cx ), 100, 0, 100 );
                    p_jes[ 1 ][ s ][ iR ][ j ] = new TProfile( Form( "p_jessq_%s_r%02d_t%d", k_jsets[ s ], r10, j ), Form( "%s;< response^{2} >", cx ), 100, 0, 100 );
                    for ( int p = 0; p < k_nplanes; ++p )
                    {
                        p_jesc[ p ][ 0 ][ s ][ iR ][ j ] = new TProfile( Form( "p_jesc2_%s_%s_r%02d_t%d", k_planes[ p ], k_jsets[ s ], r10, j ), Form( "%s;< response cos >", cx ), 100, 0, 100 );
                        p_jesc[ p ][ 1 ][ s ][ iR ][ j ] = new TProfile( Form( "p_jessqc2_%s_%s_r%02d_t%d", k_planes[ p ], k_jsets[ s ], r10, j ), Form( "%s;< response^{2} cos >", cx ), 100, 0, 100 );
                        for ( int c = 0; c < k_ncent; ++c )
                        {
                            h2_jes[ p ][ s ][ iR ][ c ][ j ] = new TH2D( Form( "h2_jes_dphi_%s_%s_r%02d_c%d_t%d", k_planes[ p ], k_jsets[ s ], r10, c, j ),
                                                                         ";|#phi^{jet} - #Psi_{2}| [rad];p_{T}^{reco} / p_{T}^{truth}", k_ndphi, 0, M_PI / 2, 300, 0, 3 );
                            h2_jes[ p ][ s ][ iR ][ c ][ j ] -> Sumw2();
                            p_eff[ p ][ s ][ iR ][ c ][ j ] = new TProfile( Form( "p_eff_dphi_%s_%s_r%02d_c%d_t%d", k_planes[ p ], k_jsets[ s ], r10, c, j ),
                                                                            ";|#phi^{jet} - #Psi_{2}| [rad];Matched fraction", k_ndphi, 0, M_PI / 2 );
                        }
                    }
                }
            }
        }
    }
    TProfile * p_rt[ 3 ][ 2 ];    // N+S, S, N against truth
    const char * const sub_event[ 3 ] { "rt", "st", "nt" };
    const int sub_index[ 3 ] { 2, 0, 1 };
    TProfile * p_res[ 2 ];
    for ( int n = 2; n <= 3; ++n )
    {
        for ( int k = 0; k < 3; ++k )
        {
            p_rt[ k ][ n - 2 ] = new TProfile( Form( "p_%s%d", sub_event[ k ], n ), Form( "%s;< cos %d( #Psi^{reco} - #Psi^{truth} ) >", cx, n ), 100, 0, 100 );
        }
        p_res[ n - 2 ] = new TProfile( Form( "p_res%d", n ), Form( "%s;< cos %d( #Psi_{S} - #Psi_{N} ) >", cx, n ), 100, 0, 100 );
    }
    TProfile * p_v2sub[ 2 ];
    TProfile * p_v2subt[ 2 ];
    TProfile * p_fail[ 2 ];
    for ( int k = 0; k < 2; ++k )
    {
        p_v2sub[ k ] = new TProfile( Form( "p_v2sub_%s", sub_names[ k ] ), Form( "%s;< v_{2}^{sub} >", cx ), 100, 0, 100 );
        p_v2subt[ k ] = new TProfile( Form( "p_v2subt_%s", sub_names[ k ] ), Form( "%s;< v_{2}^{sub} cos 2( #Psi^{sub} - #Psi^{truth} ) >", cx ), 100, 0, 100 );
        p_fail[ k ] = new TProfile( Form( "p_fail_%s", sub_names[ k ] ), Form( "%s;Flow fit failed", cx ), 100, 0, 100 );
    }
    auto * h2_dpsi = new TH2D( "h2_dpsi2_cent", Form( "%s;#Psi_{2}^{reco} - #Psi_{2}^{truth} [rad]", cx ), 100, 0, 100, 60, -M_PI / 2, M_PI / 2 );
    auto * h_events = new TH1D( "h_events", ";0 read, 1 centrality, 2 vertex, 3 event plane, 4 truth row, 5 weight;Events", 6, -0.5, 5.5 );

    static float eta[ k_nlayers ][ k_neta ][ k_nphi ];
    static float et[ k_nsets ][ k_nlayers ][ k_neta ][ k_nphi ];
    TRandom3 rng( 0 );
    Long64_t n_check_bad = 0;
    Long64_t n_b_bad = 0;

    const Long64_t nentries = ( max_events > 0 && max_events < T -> GetEntries() ) ? max_events : T -> GetEntries();
    std::cout << "PPG04EPDepTruth - " << files.size() << " files, " << nentries << " entries, cones " << do_cones << ", jets " << has_jets << ", hij towers " << has_hij
              << ", weights " << ( h2_zweight != nullptr ) << std::endl;
    for ( Long64_t entry = 0; entry < nentries; ++entry )
    {
        T -> GetEntry( entry );
        h_events -> Fill( 0 );
        if ( cent_bin < 1 || cent_bin > 10 * k_nclass )
        {
            continue;
        }
        h_events -> Fill( 1 );
        if ( std::abs( zvtx ) >= zmax )
        {
            continue;
        }
        h_events -> Fill( 2 );
        if ( !ep_ok )
        {
            continue;
        }
        h_events -> Fill( 3 );
        const auto row = truth.find( key( sim_segment, sim_half, evtseq ) );
        if ( row == truth.end() )
        {
            continue;
        }
        if ( std::abs( row -> second[ 2 ] - sim_b ) > 1e-3 )
        {
            ++n_b_bad;
            continue;
        }
        h_events -> Fill( 4 );
        const double psi[ k_nplanes ][ 2 ] { { row -> second[ 0 ], row -> second[ 1 ] }, { ep_psi[ 2 ][ 0 ], ep_psi[ 2 ][ 1 ] } };
        const int c = ( cent_bin - 1 ) / 10;
        const double cent = cent_bin - 0.5;

        // --- tower eta and the event weight
        double sumet = 0;
        for ( int L = 0; L < k_nlayers; ++L )
        {
            for ( int ieta = 0; ieta < k_neta; ++ieta )
            {
                for ( int iphi = 0; iphi < k_nphi; ++iphi )
                {
                    eta[ L ][ ieta ][ iphi ] = std::asinh( ( geom_z[ L ][ ieta ][ iphi ] - zvtx ) / geom_r[ L ][ ieta ][ iphi ] );
                    const float inv_cosh = 1.0 / std::cosh( eta[ L ][ ieta ][ iphi ] );
                    if ( tower_good[ L ][ ieta ][ iphi ] )
                    {
                        sumet += scale[ L ] * ( has_hij ? tower_e_hij[ L ][ ieta ][ iphi ] : tower_e[ 0 ][ L ][ ieta ][ iphi ] ) * inv_cosh;
                    }
                    if ( do_cones )
                    {
                        for ( int s = 0; s < k_nsets; ++s )
                        {
                            et[ s ][ L ][ ieta ][ iphi ] = tower_e[ s ][ L ][ ieta ][ iphi ] * inv_cosh;
                        }
                    }
                }
            }
        }
        double w = 1.;
        double w_jet = 1.;
        if ( h2_zweight )
        {
            const int wbin = cent_bin + 1;    // old class convention of the weight files
            const int bz = std::min( h2_zweight -> GetNbinsY(), std::max( 1, h2_zweight -> GetYaxis() -> FindBin( zvtx ) ) );
            const int bx = std::min( h2_xweight -> GetNbinsY(), std::max( 1, h2_xweight -> GetYaxis() -> FindBin( sumet ) ) );
            w = h2_zweight -> GetBinContent( wbin, bz ) * h2_xweight -> GetBinContent( wbin, bx );
            w_jet = w;
            if ( h2_xweight_jet )
            {
                const int bj = std::min( h2_xweight_jet -> GetNbinsY(), std::max( 1, h2_xweight_jet -> GetYaxis() -> FindBin( sumet ) ) );
                const double wj = h2_zweight -> GetBinContent( wbin, bz ) * h2_xweight_jet -> GetBinContent( wbin, bj );
                if ( wj > 0 ) { w_jet = wj; }
            }
        }
        if ( w <= 0 )
        {
            continue;
        }
        h_events -> Fill( 5 );

        // --- planes
        for ( int n = 2; n <= 3; ++n )
        {
            for ( int k = 0; k < 3; ++k )
            {
                p_rt[ k ][ n - 2 ] -> Fill( cent, std::cos( n * ( ep_psi[ sub_index[ k ] ][ n - 2 ] - psi[ 0 ][ n - 2 ] ) ), w );
            }
            p_res[ n - 2 ] -> Fill( cent, std::cos( n * ( ep_psi[ 0 ][ n - 2 ] - ep_psi[ 1 ][ n - 2 ] ) ), w );
        }
        {
            double d = std::fmod( psi[ 1 ][ 0 ] - psi[ 0 ][ 0 ], M_PI );
            if ( d > M_PI / 2 ) { d -= M_PI; }
            if ( d < -M_PI / 2 ) { d += M_PI; }
            h2_dpsi -> Fill( cent, d, w );
        }
        for ( int k = 0; k < 2; ++k )
        {
            p_fail[ k ] -> Fill( cent, sub_fail[ k ] ? 1. : 0., w );
            if ( !sub_fail[ k ] )
            {
                p_v2sub[ k ] -> Fill( cent, sub_v2[ k ], w );
                p_v2subt[ k ] -> Fill( cent, sub_v2[ k ] * std::cos( 2 * ( sub_psi2[ k ] - psi[ 0 ][ 0 ] ) ), w );
            }
        }

        // --- random cones
        if ( do_cones )
        {
            rng.SetSeed( ( static_cast< unsigned int >( 2 * sim_segment + sim_half + 1 ) * 1000003U + static_cast< unsigned int >( evtseq ) ) ^ 0x2545f491U );
            for ( int iR = 0; iR < k_nradii; ++iR )
            {
                if ( !rc_valid[ iR ] )
                {
                    continue;
                }
                const float radius = k_radii[ iR ];
                for ( int ic = 0; ic < ncones; ++ic )
                {
                    const float c_phi = ( ic == 0 ) ? rc_phi : rng.Uniform( -M_PI, M_PI );
                    const float c_eta = ( ic == 0 ) ? rc_eta[ iR ] : rc_eta_min[ iR ] + rng.Uniform() * ( rc_eta_max[ iR ] - rc_eta_min[ iR ] );
                    double delta[ k_nsets ] {};
                    for ( int L = 0; L < k_nlayers; ++L )
                    {
                        for ( int ieta = 0; ieta < k_neta; ++ieta )
                        {
                            if ( std::abs( eta[ L ][ ieta ][ 0 ] - c_eta ) > radius + 0.05 )
                            {
                                continue;
                            }
                            for ( int iphi = 0; iphi < k_nphi; ++iphi )
                            {
                                if ( !tower_good[ L ][ ieta ][ iphi ] )
                                {
                                    continue;
                                }
                                const float de = eta[ L ][ ieta ][ iphi ] - c_eta;
                                const float dp = dphi_wrap( geom_phi[ L ][ ieta ][ iphi ], c_phi );
                                if ( std::abs( de ) > radius || de * de + dp * dp > radius * radius )
                                {
                                    continue;
                                }
                                for ( int s = 0; s < k_nsets; ++s )
                                {
                                    delta[ s ] += et[ s ][ L ][ ieta ][ iphi ];
                                }
                            }
                        }
                    }
                    if ( ic == 0 )
                    {
                        for ( int s = 0; s < k_nsets; ++s )
                        {
                            const double stored = rc_sumet[ s ][ iR ][ 0 ] + rc_sumet[ s ][ iR ][ 1 ] + rc_sumet[ s ][ iR ][ 2 ];
                            if ( std::abs( stored - delta[ s ] ) > 0.01 ) { ++n_check_bad; }
                        }
                    }
                    for ( int s = 0; s < k_nsets; ++s )
                    {
                        p_m[ s ][ iR ] -> Fill( cent, delta[ s ], w );
                        p_msq[ s ][ iR ] -> Fill( cent, delta[ s ] * delta[ s ], w );
                        for ( int p = 0; p < k_nplanes; ++p )
                        {
                            for ( int n = 2; n <= 3; ++n )
                            {
                                const double cos_n = std::cos( n * ( c_phi - psi[ p ][ n - 2 ] ) );
                                p_c[ p ][ n - 2 ][ s ][ iR ] -> Fill( cent, delta[ s ] * cos_n, w );
                                p_csq[ p ][ n - 2 ][ s ][ iR ] -> Fill( cent, delta[ s ] * delta[ s ] * cos_n, w );
                            }
                            h2_dphi[ p ][ s ][ iR ][ c ] -> Fill( fold( c_phi, psi[ p ][ 0 ], 2 ), delta[ s ], w );
                        }
                    }
                }
            }
        }

        // --- jet response
        if ( has_jets )
        {
            int cj = -1;
            for ( int k = 0; k < k_ncent; ++k )
            {
                if ( cent_bin > k_cent_edges[ k ] && cent_bin <= k_cent_edges[ k + 1 ] ) { cj = k; }
            }
            for ( int iR = 0; iR < k_nradii; ++iR )
            {
                if ( !jet_radius[ iR ] || cj < 0 )
                {
                    continue;
                }
                for ( size_t j = 0; j < tj_pt[ iR ] -> size(); ++j )
                {
                    const float pt = tj_pt[ iR ] -> at( j );
                    const float j_eta = tj_eta[ iR ] -> at( j );
                    const float j_phi = tj_phi[ iR ] -> at( j );
                    if ( pt < min_pt || j_eta < rc_eta_min[ iR ] || j_eta > rc_eta_max[ iR ] )
                    {
                        continue;
                    }
                    int ipt = -1;
                    for ( int k = 0; k < k_npt; ++k )
                    {
                        if ( pt >= k_pt_edges[ k ] && pt < k_pt_edges[ k + 1 ] ) { ipt = k; }
                    }
                    if ( ipt < 0 )
                    {
                        continue;
                    }
                    for ( int s = 0; s < k_njsets; ++s )
                    {
                        double best = 0.75 * k_radii[ iR ];
                        double best_pt = -1;
                        for ( size_t r = 0; r < rj_pt[ s ][ iR ] -> size(); ++r )
                        {
                            const double de = rj_eta[ s ][ iR ] -> at( r ) - j_eta;
                            const double dp = dphi_wrap( rj_phi[ s ][ iR ] -> at( r ), j_phi );
                            const double dr = std::sqrt( de * de + dp * dp );
                            if ( dr < best )
                            {
                                best = dr;
                                best_pt = rj_pt[ s ][ iR ] -> at( r );
                            }
                        }
                        const double resp = best_pt / pt;
                        if ( best_pt > 0 )
                        {
                            p_jes[ 0 ][ s ][ iR ][ ipt ] -> Fill( cent, resp, w_jet );
                            p_jes[ 1 ][ s ][ iR ][ ipt ] -> Fill( cent, resp * resp, w_jet );
                        }
                        for ( int p = 0; p < k_nplanes; ++p )
                        {
                            const double dphi = fold( j_phi, psi[ p ][ 0 ], 2 );
                            p_eff[ p ][ s ][ iR ][ cj ][ ipt ] -> Fill( dphi, best_pt > 0 ? 1.0 : 0.0, w_jet );
                            if ( best_pt > 0 )
                            {
                                const double c2 = std::cos( 2 * ( j_phi - psi[ p ][ 0 ] ) );
                                h2_jes[ p ][ s ][ iR ][ cj ][ ipt ] -> Fill( dphi, resp, w_jet );
                                p_jesc[ p ][ 0 ][ s ][ iR ][ ipt ] -> Fill( cent, resp * c2, w_jet );
                                p_jesc[ p ][ 1 ][ s ][ iR ][ ipt ] -> Fill( cent, resp * resp * c2, w_jet );
                            }
                        }
                    }
                }
            }
        }
    }

    fout -> Write();
    const double n_plane = h_events -> GetBinContent( 4 );
    const double n_truth = h_events -> GetBinContent( 5 );
    std::cout << "PPG04EPDepTruth - events read " << h_events -> GetBinContent( 1 ) << ", centrality " << h_events -> GetBinContent( 2 ) << ", vertex " << h_events -> GetBinContent( 3 )
              << ", event plane " << n_plane << ", truth row " << n_truth << ", weight > 0 " << h_events -> GetBinContent( 6 ) << ", b mismatches " << n_b_bad
              << ", stored-cone mismatches " << n_check_bad << std::endl;
    for ( int c = 0; c < k_nclass; ++c )
    {
        const int b1 = 10 * c + 1;
        const int b2 = 10 * c + 10;
        auto mean = [ b1, b2 ]( TProfile * p )
        {
            double sum = 0;
            double n = 0;
            for ( int b = b1; b <= b2; ++b )
            {
                sum += p -> GetBinContent( b ) * p -> GetBinEntries( b );
                n += p -> GetBinEntries( b );
            }
            return n > 0 ? sum / n : 0.;
        };
        TString line = Form( "%2d-%2d %%  <cos 2( reco - truth )> %.3f  sub-event %.3f  v2 sub %.4f  along truth %.4f", 10 * c, 10 * c + 10, mean( p_rt[ 0 ][ 0 ] ),
                             mean( p_res[ 0 ] ), mean( p_v2sub[ 0 ] ), mean( p_v2subt[ 0 ] ) );
        if ( do_cones )
        {
            line += Form( " | R = 0.4 4 a2: rhonf t %+.3f r %+.3f  rho t %+.3f r %+.3f", 4 * mean( p_c[ 0 ][ 0 ][ 2 ][ 2 ] ), 4 * mean( p_c[ 1 ][ 0 ][ 2 ][ 2 ] ),
                          4 * mean( p_c[ 0 ][ 0 ][ 1 ][ 2 ] ), 4 * mean( p_c[ 1 ][ 0 ][ 1 ][ 2 ] ) );
        }
        std::cout << line << std::endl;
    }
    const bool ok = ( n_check_bad == 0 && n_b_bad == 0 && n_truth > 0 && ( has_jets || n_truth == n_plane ) );
    fout -> Close();
    std::cout << "Wrote " << outfile << std::endl;
    if ( ok ) { std::cout << "OK PPG04EPDepTruth" << std::endl; }
    return ok ? 0 : 1;
}

#endif
