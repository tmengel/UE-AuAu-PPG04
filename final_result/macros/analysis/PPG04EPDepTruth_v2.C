// PPG04EPDepTruth_v2.C ( 2026-12-30 )
// Event-plane dependence of the random-cone delta E_T and of the jet response in the Au+Au simulation ( run 31,
// HIJING with the flow afterburner ) against the generator-level planes, with the flow term of the rho subtraction
// redone offline for other planes. New version of PPG04EPDepTruth.C ( not edited: epdeptruth_v001 depends on it ).
//
// The stored flow set is, tower by tower, e_rho = e_rhonf - UE[ L ][ ieta ] * 2 v2 cos 2( phi - Psi_2 ) ( checked
// here for every cone 0: counter "emulation mismatches" ). The same term is built for other planes:
//   rho    stored: sEPD Psi_2, v2 of the tree production ( DetermineTowerBackground mode 3 )
//   rhoc   calorimeter plane: Psi_2 and v2 = | Q_2 | / sum E from the raw tower energies of all good towers of
//          the three layers ( the event-wise second Fourier coefficient of the calorimeter itself )
//   rhocx  the same with the eta strips within R + 0.1 of the cone or jet excluded from Q_2 and sum E ( the object
//          does not enter its own plane )
//   rhoc3  rhoc plus the third harmonic ( Psi_3, v3 from Q_3 of the calorimeter )
//   rhot   generated Psi_2 with the calorimeter amplitude along it, v2 = sum E_T cos 2( phi - Psi_2^true ) / sum E_T:
//          the limit of a perfect plane; rhot3 adds the same for the third harmonic
//   rhonf  no flow term
// Cones are scalar sums of tower E_T ( E / cosh eta ); jets are the four-vector pT of the stored jets.
// Jet response = pT^reco / pT^truth of the closest reconstructed jet within 0.75 R of the truth axis ( stored
// reconstructed jets have pT > 5 GeV, uncalibrated ). Kinds:
//   rho, rhonf, sub1, sub1fl          stored jets of that set
//   rhoe, rhoc, rhocx, rhoc3, rhot(3) matched rhonf jet minus the flow term summed over the good towers within R
//                                     of its axis ( rhoe = sEPD term: validation against the stored rho jets,
//                                     p_emul_r0X_t<j> )
//   tcnf, tcrho, tcc, tccx, tcc3, tct(3) tower E_T sum within R of the truth-jet axis over truth pT: no jet finding,
//                                     no threshold
// Event weights, inputs and the join with the truth rows as in PPG04EPDepTruth.C.
//
// Histograms ( plane <p> = t generated, r sEPD; n = 2, 3; against cent_bin - 0.5 unless stated ):
//   cones ( trees without truth jets ), <set> above, radius r0X:
//     p_m_ / p_msq_<set>_r0X, p_c<n>_ / p_c<n>sq_<p>_<set>_r0X     as in v1
//     p_dphi2_ / p_dphi2sq_<p>_<set>_r0X_c<k>                       < delta >, < delta^2 > against the folded angle
//     p_cxt2_r0X                                                    < cos 2( Psi_2^cx - Psi_2^true ) > per cone
//   response ( trees with truth jets ), <kind> above, truth pT bin t<j> of 10-20, 20-30, 30-40, 40-80 GeV:
//     p_jes_ / p_jessq_ / p_jd_<kind>_r0X_t<j>                      < R >, < R^2 >, < pT^reco - pT^truth >
//     p_jesc<n>_ / p_jdc<n>_<p>_<kind>_r0X_t<j>                     < R cos n dphi >, < ( reco - truth ) cos n dphi >
//     p_jesphi_<p>_<kind>_r0X_c<k>_t<j>                             < R > against the folded angle, classes 0-10,
//                                                                   10-30, 30-50, 50-80 %
//     p_eff_ / p_effc2_t_<kind>_r0X_t<j>                            matched fraction and its cos 2 moment ( stored )
//     p_tpt_r0X_t<j>                                                < pT^truth >
//   planes:
//     p_rt<n>, p_res<n>     sEPD N+S against truth, sEPD S against N
//     p_ct<n>, p_cres<n>, p_cht<n>   calorimeter plane against truth, eta < 0 against eta > 0, halves against truth
//     p_v2sub, p_v2subt     stored v2 and v2 cos 2( Psi_sub - Psi_true )
//     p_v<n>c, p_v<n>ct, p_v<n>t     calorimeter v_n, v_n cos n( Psi_c - Psi_true ), v_n along the true plane
//   h_events                0 read, 1 centrality, 2 vertex, 3 event plane, 4 with truth row, 5 weight > 0
// Run: root -l -b -q 'macros/analysis/PPG04EPDepTruth_v2.C+("in.list","truthpsi.root","out.root","weights.root")'

#ifndef _PPG04EPDEPTRUTH_V2_C_
#define _PPG04EPDEPTRUTH_V2_C_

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

namespace PPG04EPDepTruthv2Utils
{
    constexpr int k_nlayers { 3 };
    constexpr int k_neta { 24 };
    constexpr int k_nphi { 64 };
    constexpr int k_nradii { 5 };
    constexpr int k_nsets { 7 };
    constexpr int k_nclass { 8 };
    constexpr int k_ndphi { 6 };
    constexpr int k_nplanes { 2 };
    constexpr float k_radii[ k_nradii ] { 0.2, 0.3, 0.4, 0.5, 0.6 };
    const char * const k_sets[ k_nsets ] { "rhonf", "rho", "rhoc", "rhocx", "rhoc3", "rhot", "rhot3" };
    const char * const k_planes[ k_nplanes ] { "t", "r" };
    constexpr int k_njsets { 4 };    // stored jets
    constexpr int k_nkinds { 17 };
    const char * const k_kinds[ k_nkinds ] { "rho", "rhonf", "sub1", "sub1fl", "rhoe", "rhoc", "rhocx", "rhoc3", "rhot", "rhot3", "tcnf", "tcrho", "tcc", "tccx", "tcc3", "tct", "tct3" };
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

    struct Plane
    {
        double psi2 { 0 };
        double v2 { 0 };
        double psi3 { 0 };
        double v3 { 0 };
    };

    struct ConeSum
    {
        double nf { 0 };
        double rho { 0 };
        double c[ 2 ] {};    // sum of UE_T cos n phi, n = 2, 3
        double s[ 2 ] {};

        double term( const Plane & plane, const bool third = false ) const
        {
            double value = 2 * plane.v2 * ( c[ 0 ] * std::cos( 2 * plane.psi2 ) + s[ 0 ] * std::sin( 2 * plane.psi2 ) );
            if ( third )
            {
                value += 2 * plane.v3 * ( c[ 1 ] * std::cos( 3 * plane.psi3 ) + s[ 1 ] * std::sin( 3 * plane.psi3 ) );
            }
            return value;
        }
    };

    inline ULong64_t key( const int segment, const int half, const int evtseq )
    {
        return ( static_cast< ULong64_t >( segment ) << 33 ) | ( static_cast< ULong64_t >( half & 1 ) << 32 ) | static_cast< ULong64_t >( static_cast< unsigned int >( evtseq ) );
    }
}

int PPG04EPDepTruth_v2( const std::string & infile       = "in.list",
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
    using namespace PPG04EPDepTruthv2Utils;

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
        std::cout << "PPG04EPDepTruth_v2 - no input files in " << infile << std::endl;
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
            std::cout << "PPG04EPDepTruth_v2 - no tree P in " << truth_file << std::endl;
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
        std::cout << "PPG04EPDepTruth_v2 - truth rows " << truth.size() << ", duplicate keys " << n_dup << std::endl;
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
            std::cout << "PPG04EPDepTruth_v2 - cannot open " << weight_file << std::endl;
            return 1;
        }
        h2_zweight = dynamic_cast< TH2D * >( fw -> Get( "h2_zweight" ) );
        h2_xweight = dynamic_cast< TH2D * >( fw -> Get( "h2_xweight" ) );
        if ( !h2_zweight || !h2_xweight )
        {
            std::cout << "PPG04EPDepTruth_v2 - no h2_zweight / h2_xweight in " << weight_file << std::endl;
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
                std::cout << "PPG04EPDepTruth_v2 - no h2_xweight in " << jet_weight_file << std::endl;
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
        std::cout << "PPG04EPDepTruth_v2 - cannot open " << files[ 0 ] << std::endl;
        return 1;
    }
    auto * geom = dynamic_cast< TTree * >( f0 -> Get( "geom" ) );
    if ( !geom || geom -> GetEntries() != k_nlayers * k_neta * k_nphi )
    {
        std::cout << "PPG04EPDepTruth_v2 - no usable geom tree in " << files[ 0 ] << std::endl;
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

    // cos n phi, sin n phi of the towers ( n = 2, 3 )
    static float geom_cos[ 2 ][ k_nlayers ][ k_neta ][ k_nphi ];
    static float geom_sin[ 2 ][ k_nlayers ][ k_neta ][ k_nphi ];
    for ( int L = 0; L < k_nlayers; ++L )
    {
        for ( int ieta = 0; ieta < k_neta; ++ieta )
        {
            for ( int iphi = 0; iphi < k_nphi; ++iphi )
            {
                for ( int n = 2; n <= 3; ++n )
                {
                    geom_cos[ n - 2 ][ L ][ ieta ][ iphi ] = std::cos( n * geom_phi[ L ][ ieta ][ iphi ] );
                    geom_sin[ n - 2 ][ L ][ ieta ][ iphi ] = std::sin( n * geom_phi[ L ][ ieta ][ iphi ] );
                }
            }
        }
    }

    auto * T = new TChain( "T" );
    for ( const auto & name : files )
    {
        T -> Add( name.c_str() );
    }
    if ( !T -> GetBranch( "ep_ok" ) || !T -> GetBranch( "ep_psi" ) || !T -> GetBranch( "tower_good" ) || !T -> GetBranch( "sim_segment" ) || !T -> GetBranch( "bkg_rho_ue" ) )
    {
        std::cout << "PPG04EPDepTruth_v2 - tree without event planes, tower maps, UE densities or simulation segment" << std::endl;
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
    float sub_v2 = 0;
    float sub_psi2 = 0;
    int sub_fail = 0;
    float sub_ue[ k_nlayers ][ k_neta ];
    float rc_phi = 0;
    float rc_eta[ k_nradii ];
    float rc_eta_min[ k_nradii ];
    float rc_eta_max[ k_nradii ];
    int rc_valid[ k_nradii ];
    static UChar_t tower_good[ k_nlayers ][ k_neta ][ k_nphi ];
    static float tower_e_raw[ k_nlayers ][ k_neta ][ k_nphi ];
    static float tower_e_nf[ k_nlayers ][ k_neta ][ k_nphi ];
    static float tower_e_rho[ k_nlayers ][ k_neta ][ k_nphi ];
    static float tower_e_hij[ k_nlayers ][ k_neta ][ k_nphi ];
    static float rc_sumet_nf[ k_nradii ][ k_nlayers ];
    static float rc_sumet_rho[ k_nradii ][ k_nlayers ];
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
    enable( "bkg_rho_v2", &sub_v2 );
    enable( "bkg_rho_psi2", &sub_psi2 );
    enable( "bkg_rho_flow_fail", &sub_fail );
    enable( "bkg_rho_ue", sub_ue );
    enable( "rc_phi", &rc_phi );
    enable( "rc_eta", rc_eta );
    enable( "rc_eta_min", rc_eta_min );
    enable( "rc_eta_max", rc_eta_max );
    enable( "rc_valid", rc_valid );
    enable( "rc_sumet_rhonf", rc_sumet_nf );
    enable( "rc_sumet_rho", rc_sumet_rho );
    enable( "tower_good", tower_good );
    enable( "tower_e_raw", tower_e_raw );
    enable( "tower_e_rhonf", tower_e_nf );
    enable( "tower_e_rho", tower_e_rho );
    if ( has_hij )
    {
        enable( "tower_e_hij", tower_e_hij );
    }
    if ( has_jets )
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
                enable( Form( "jet_%s_r%02d_pt", k_kinds[ s ], r10 ), &rj_pt[ s ][ iR ] );
                enable( Form( "jet_%s_r%02d_eta", k_kinds[ s ], r10 ), &rj_eta[ s ][ iR ] );
                enable( Form( "jet_%s_r%02d_phi", k_kinds[ s ], r10 ), &rj_phi[ s ][ iR ] );
            }
        }
    }

    auto * fout = TFile::Open( outfile.c_str(), "RECREATE" );
    if ( !fout || fout -> IsZombie() )
    {
        std::cout << "PPG04EPDepTruth_v2 - cannot write " << outfile << std::endl;
        return 1;
    }
    const char * cx = ";Centrality [%]";
    auto prof = [ cx ]( const TString & name, const char * ytitle )
    {
        return new TProfile( name, Form( "%s;%s", cx, ytitle ), 100, 0, 100 );
    };
    TProfile * p_m[ k_nsets ][ k_nradii ] {};
    TProfile * p_msq[ k_nsets ][ k_nradii ] {};
    TProfile * p_c[ k_nplanes ][ 2 ][ k_nsets ][ k_nradii ] {};
    TProfile * p_csq[ k_nplanes ][ 2 ][ k_nsets ][ k_nradii ] {};
    TProfile * p_dphi[ 2 ][ k_nplanes ][ k_nsets ][ k_nradii ][ k_nclass ] {};
    TProfile * p_cxt[ k_nradii ] {};
    if ( do_cones )
    {
        for ( int iR = 0; iR < k_nradii; ++iR )
        {
            const int r10 = static_cast< int >( std::lround( k_radii[ iR ] * 10 ) );
            p_cxt[ iR ] = prof( Form( "p_cxt2_r%02d", r10 ), "< cos 2( #Psi_{2}^{cx} - #Psi_{2}^{truth} ) >" );
            for ( int s = 0; s < k_nsets; ++s )
            {
                p_m[ s ][ iR ] = prof( Form( "p_m_%s_r%02d", k_sets[ s ], r10 ), "< #delta E_{T} > [GeV]" );
                p_msq[ s ][ iR ] = prof( Form( "p_msq_%s_r%02d", k_sets[ s ], r10 ), "< #delta E_{T}^{2} > [GeV^{2}]" );
                for ( int p = 0; p < k_nplanes; ++p )
                {
                    for ( int c = 0; c < k_nclass; ++c )
                    {
                        p_dphi[ 0 ][ p ][ s ][ iR ][ c ] = new TProfile( Form( "p_dphi2_%s_%s_r%02d_c%d", k_planes[ p ], k_sets[ s ], r10, c ),
                                                                         ";|#phi^{cone} - #Psi_{2}| [rad];< #delta E_{T} > [GeV]", k_ndphi, 0, M_PI / 2 );
                        p_dphi[ 1 ][ p ][ s ][ iR ][ c ] = new TProfile( Form( "p_dphi2sq_%s_%s_r%02d_c%d", k_planes[ p ], k_sets[ s ], r10, c ),
                                                                         ";|#phi^{cone} - #Psi_{2}| [rad];< #delta E_{T}^{2} > [GeV^{2}]", k_ndphi, 0, M_PI / 2 );
                    }
                    for ( int n = 2; n <= 3; ++n )
                    {
                        p_c[ p ][ n - 2 ][ s ][ iR ] = prof( Form( "p_c%d_%s_%s_r%02d", n, k_planes[ p ], k_sets[ s ], r10 ), "< #delta E_{T} cos > [GeV]" );
                        p_csq[ p ][ n - 2 ][ s ][ iR ] = prof( Form( "p_c%dsq_%s_%s_r%02d", n, k_planes[ p ], k_sets[ s ], r10 ), "< #delta E_{T}^{2} cos > [GeV^{2}]" );
                    }
                }
            }
        }
    }
    TProfile * p_jes[ 3 ][ k_nkinds ][ k_nradii ][ k_npt ] {};                    // R, R^2, reco - truth
    TProfile * p_jesc[ 3 ][ k_nplanes ][ 2 ][ k_nkinds ][ k_nradii ][ k_npt ] {};    // the same times cos n dphi
    TProfile * p_jesphi[ k_nplanes ][ k_nkinds ][ k_nradii ][ k_ncent ][ k_npt ] {};
    TProfile * p_eff[ k_njsets ][ k_nradii ][ k_npt ] {};
    TProfile * p_effc[ k_njsets ][ k_nradii ][ k_npt ] {};
    TProfile * p_tpt[ k_nradii ][ k_npt ] {};
    TProfile * p_emul[ 2 ][ k_nradii ][ k_npt ] {};
    if ( has_jets )
    {
        const char * const quantity[ 3 ] { "jes", "jessq", "jd" };
        for ( int iR = 0; iR < k_nradii; ++iR )
        {
            if ( !jet_radius[ iR ] )
            {
                continue;
            }
            const int r10 = static_cast< int >( std::lround( k_radii[ iR ] * 10 ) );
            for ( int j = 0; j < k_npt; ++j )
            {
                p_tpt[ iR ][ j ] = prof( Form( "p_tpt_r%02d_t%d", r10, j ), "< p_{T}^{truth} > [GeV]" );
                p_emul[ 0 ][ iR ][ j ] = prof( Form( "p_emul_r%02d_t%d", r10, j ), "< ( p_{T}^{emulated} - p_{T}^{stored} ) / p_{T}^{truth} >" );
                p_emul[ 1 ][ iR ][ j ] = prof( Form( "p_emulsq_r%02d_t%d", r10, j ), "< ( ( p_{T}^{emulated} - p_{T}^{stored} ) / p_{T}^{truth} )^{2} >" );
                for ( int s = 0; s < k_njsets; ++s )
                {
                    p_eff[ s ][ iR ][ j ] = prof( Form( "p_eff_%s_r%02d_t%d", k_kinds[ s ], r10, j ), "Matched fraction" );
                    p_effc[ s ][ iR ][ j ] = prof( Form( "p_effc2_t_%s_r%02d_t%d", k_kinds[ s ], r10, j ), "< matched cos 2 #Delta#phi >" );
                }
                for ( int s = 0; s < k_nkinds; ++s )
                {
                    for ( int q = 0; q < 3; ++q )
                    {
                        p_jes[ q ][ s ][ iR ][ j ] = prof( Form( "p_%s_%s_r%02d_t%d", quantity[ q ], k_kinds[ s ], r10, j ), quantity[ q ] );
                        for ( int p = 0; p < k_nplanes; ++p )
                        {
                            for ( int n = 2; n <= 3; ++n )
                            {
                                p_jesc[ q ][ p ][ n - 2 ][ s ][ iR ][ j ] = prof( Form( "p_%sc%d_%s_%s_r%02d_t%d", quantity[ q ], n, k_planes[ p ], k_kinds[ s ], r10, j ), quantity[ q ] );
                            }
                        }
                    }
                    for ( int p = 0; p < k_nplanes; ++p )
                    {
                        for ( int c = 0; c < k_ncent; ++c )
                        {
                            p_jesphi[ p ][ s ][ iR ][ c ][ j ] = new TProfile( Form( "p_jesphi_%s_%s_r%02d_c%d_t%d", k_planes[ p ], k_kinds[ s ], r10, c, j ),
                                                                               ";|#phi^{jet} - #Psi_{2}| [rad];< p_{T}^{reco} / p_{T}^{truth} >", k_ndphi, 0, M_PI / 2 );
                        }
                    }
                }
            }
        }
    }
    TProfile * p_rt[ 2 ];
    TProfile * p_res[ 2 ];
    TProfile * p_ct[ 2 ];
    TProfile * p_cres[ 2 ];
    TProfile * p_cht[ 2 ];
    TProfile * p_vc[ 2 ];
    TProfile * p_vct[ 2 ];
    TProfile * p_vt[ 2 ];
    for ( int n = 2; n <= 3; ++n )
    {
        p_rt[ n - 2 ] = prof( Form( "p_rt%d", n ), "< cos n( #Psi^{sEPD} - #Psi^{truth} ) >" );
        p_res[ n - 2 ] = prof( Form( "p_res%d", n ), "< cos n( #Psi_{S} - #Psi_{N} ) >" );
        p_ct[ n - 2 ] = prof( Form( "p_ct%d", n ), "< cos n( #Psi^{calo} - #Psi^{truth} ) >" );
        p_cres[ n - 2 ] = prof( Form( "p_cres%d", n ), "< cos n( #Psi^{calo}_{#eta < 0} - #Psi^{calo}_{#eta > 0} ) >" );
        p_cht[ n - 2 ] = prof( Form( "p_cht%d", n ), "< cos n( #Psi^{calo half} - #Psi^{truth} ) >" );
        p_vc[ n - 2 ] = prof( Form( "p_v%dc", n ), "< v_{n}^{calo} >" );
        p_vct[ n - 2 ] = prof( Form( "p_v%dct", n ), "< v_{n}^{calo} cos n( #Psi^{calo} - #Psi^{truth} ) >" );
        p_vt[ n - 2 ] = prof( Form( "p_v%dt", n ), "< v_{n} along the generated plane >" );
    }
    auto * p_v2sub = prof( "p_v2sub", "< v_{2}^{sub} >" );
    auto * p_v2subt = prof( "p_v2subt", "< v_{2}^{sub} cos 2( #Psi^{sub} - #Psi^{truth} ) >" );
    auto * p_fail = prof( "p_fail", "Flow fit failed" );
    auto * h_events = new TH1D( "h_events", ";0 read, 1 centrality, 2 vertex, 3 event plane, 4 truth row, 5 weight;Events", 6, -0.5, 5.5 );

    static float eta[ k_nlayers ][ k_neta ][ k_nphi ];
    static float icosh[ k_nlayers ][ k_neta ][ k_nphi ];
    double q_x[ 2 ][ k_nlayers ][ k_neta ];
    double q_y[ 2 ][ k_nlayers ][ k_neta ];
    double q_e[ k_nlayers ][ k_neta ];
    TRandom3 rng( 0 );
    Long64_t n_check_bad = 0;
    Long64_t n_emul_bad = 0;
    Long64_t n_emul = 0;
    Long64_t n_b_bad = 0;

    // sums over the good towers within the radius of an axis
    auto cone_sum = [ & ]( const float c_eta, const float c_phi, const float radius )
    {
        ConeSum sum;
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
                    const double ic = icosh[ L ][ ieta ][ iphi ];
                    const double ue = sub_ue[ L ][ ieta ] * ic;
                    sum.nf += tower_e_nf[ L ][ ieta ][ iphi ] * ic;
                    sum.rho += tower_e_rho[ L ][ ieta ][ iphi ] * ic;
                    for ( int n = 0; n < 2; ++n )
                    {
                        sum.c[ n ] += ue * geom_cos[ n ][ L ][ ieta ][ iphi ];
                        sum.s[ n ] += ue * geom_sin[ n ][ L ][ ieta ][ iphi ];
                    }
                }
            }
        }
        return sum;
    };
    // plane and v_n from the strip sums; strips within the exclusion of an axis are left out ( exclusion < 0: none )
    auto calo_plane = [ & ]( const float c_eta, const float exclusion, const int half )
    {
        double x[ 2 ] {};
        double y[ 2 ] {};
        double e = 0;
        for ( int L = 0; L < k_nlayers; ++L )
        {
            for ( int ieta = 0; ieta < k_neta; ++ieta )
            {
                const float strip = eta[ L ][ ieta ][ 0 ];
                if ( exclusion > 0 && std::abs( strip - c_eta ) < exclusion )
                {
                    continue;
                }
                if ( ( half < 0 && strip >= 0 ) || ( half > 0 && strip < 0 ) )
                {
                    continue;
                }
                e += q_e[ L ][ ieta ];
                for ( int n = 0; n < 2; ++n )
                {
                    x[ n ] += q_x[ n ][ L ][ ieta ];
                    y[ n ] += q_y[ n ][ L ][ ieta ];
                }
            }
        }
        Plane plane;
        if ( e > 0 )
        {
            plane.psi2 = std::atan2( y[ 0 ], x[ 0 ] ) / 2;
            plane.v2 = std::sqrt( x[ 0 ] * x[ 0 ] + y[ 0 ] * y[ 0 ] ) / e;
            plane.psi3 = std::atan2( y[ 1 ], x[ 1 ] ) / 3;
            plane.v3 = std::sqrt( x[ 1 ] * x[ 1 ] + y[ 1 ] * y[ 1 ] ) / e;
        }
        return plane;
    };

    const Long64_t nentries = ( max_events > 0 && max_events < T -> GetEntries() ) ? max_events : T -> GetEntries();
    std::cout << "PPG04EPDepTruth_v2 - " << files.size() << " files, " << nentries << " entries, cones " << do_cones << ", jets " << has_jets << ", hij towers " << has_hij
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

        // --- tower eta, the event weight and the strip sums of the calorimeter flow vectors ( raw tower E_T )
        double sumet = 0;
        for ( int L = 0; L < k_nlayers; ++L )
        {
            for ( int ieta = 0; ieta < k_neta; ++ieta )
            {
                q_e[ L ][ ieta ] = 0;
                for ( int n = 0; n < 2; ++n )
                {
                    q_x[ n ][ L ][ ieta ] = 0;
                    q_y[ n ][ L ][ ieta ] = 0;
                }
                for ( int iphi = 0; iphi < k_nphi; ++iphi )
                {
                    eta[ L ][ ieta ][ iphi ] = std::asinh( ( geom_z[ L ][ ieta ][ iphi ] - zvtx ) / geom_r[ L ][ ieta ][ iphi ] );
                    icosh[ L ][ ieta ][ iphi ] = 1.0 / std::cosh( eta[ L ][ ieta ][ iphi ] );
                    if ( !tower_good[ L ][ ieta ][ iphi ] )
                    {
                        continue;
                    }
                    sumet += scale[ L ] * ( has_hij ? tower_e_hij[ L ][ ieta ][ iphi ] : tower_e_raw[ L ][ ieta ][ iphi ] ) * icosh[ L ][ ieta ][ iphi ];
                    const double e_t = tower_e_raw[ L ][ ieta ][ iphi ] * icosh[ L ][ ieta ][ iphi ];
                    q_e[ L ][ ieta ] += e_t;
                    for ( int n = 0; n < 2; ++n )
                    {
                        q_x[ n ][ L ][ ieta ] += e_t * geom_cos[ n ][ L ][ ieta ][ iphi ];
                        q_y[ n ][ L ][ ieta ] += e_t * geom_sin[ n ][ L ][ ieta ][ iphi ];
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

        // --- planes of the subtraction
        Plane plane_sepd;
        plane_sepd.psi2 = sub_psi2;
        plane_sepd.v2 = sub_v2;
        const Plane plane_calo = calo_plane( 0, -1, 0 );
        const Plane plane_half[ 2 ] { calo_plane( 0, -1, -1 ), calo_plane( 0, -1, 1 ) };
        // perfect plane: generated Psi_n with the calorimeter amplitude along it
        Plane plane_true;
        plane_true.psi2 = psi[ 0 ][ 0 ];
        plane_true.v2 = plane_calo.v2 * std::cos( 2 * ( plane_calo.psi2 - psi[ 0 ][ 0 ] ) );
        plane_true.psi3 = psi[ 0 ][ 1 ];
        plane_true.v3 = plane_calo.v3 * std::cos( 3 * ( plane_calo.psi3 - psi[ 0 ][ 1 ] ) );
        const double calo_psi[ 2 ] { plane_calo.psi2, plane_calo.psi3 };
        const double calo_v[ 2 ] { plane_calo.v2, plane_calo.v3 };
        const double half_psi[ 2 ][ 2 ] { { plane_half[ 0 ].psi2, plane_half[ 0 ].psi3 }, { plane_half[ 1 ].psi2, plane_half[ 1 ].psi3 } };
        for ( int n = 2; n <= 3; ++n )
        {
            const int i = n - 2;
            p_rt[ i ] -> Fill( cent, std::cos( n * ( ep_psi[ 2 ][ i ] - psi[ 0 ][ i ] ) ), w );
            p_res[ i ] -> Fill( cent, std::cos( n * ( ep_psi[ 0 ][ i ] - ep_psi[ 1 ][ i ] ) ), w );
            p_ct[ i ] -> Fill( cent, std::cos( n * ( calo_psi[ i ] - psi[ 0 ][ i ] ) ), w );
            p_cres[ i ] -> Fill( cent, std::cos( n * ( half_psi[ 0 ][ i ] - half_psi[ 1 ][ i ] ) ), w );
            p_cht[ i ] -> Fill( cent, std::cos( n * ( half_psi[ 0 ][ i ] - psi[ 0 ][ i ] ) ), w );
            p_cht[ i ] -> Fill( cent, std::cos( n * ( half_psi[ 1 ][ i ] - psi[ 0 ][ i ] ) ), w );
            p_vc[ i ] -> Fill( cent, calo_v[ i ], w );
            p_vct[ i ] -> Fill( cent, calo_v[ i ] * std::cos( n * ( calo_psi[ i ] - psi[ 0 ][ i ] ) ), w );
        }
        p_vt[ 0 ] -> Fill( cent, plane_true.v2, w );
        p_vt[ 1 ] -> Fill( cent, plane_true.v3, w );
        p_fail -> Fill( cent, sub_fail ? 1. : 0., w );
        if ( !sub_fail )
        {
            p_v2sub -> Fill( cent, sub_v2, w );
            p_v2subt -> Fill( cent, sub_v2 * std::cos( 2 * ( sub_psi2 - psi[ 0 ][ 0 ] ) ), w );
        }
        // values of the sets for the sums of one axis: rhonf, rho ( emulated ), rhoc, rhocx, rhoc3, rhot, rhot3
        auto set_values = [ & ]( const ConeSum & sum, const float axis_eta, const float radius, double * value )
        {
            const Plane plane_cx = calo_plane( axis_eta, radius + 0.1, 0 );
            value[ 0 ] = sum.nf;
            value[ 1 ] = sum.nf - sum.term( plane_sepd );
            value[ 2 ] = sum.nf - sum.term( plane_calo );
            value[ 3 ] = sum.nf - sum.term( plane_cx );
            value[ 4 ] = sum.nf - sum.term( plane_calo, true );
            value[ 5 ] = sum.nf - sum.term( plane_true );
            value[ 6 ] = sum.nf - sum.term( plane_true, true );
            return plane_cx.psi2;
        };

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
                    const ConeSum sum = cone_sum( c_eta, c_phi, radius );
                    double delta[ k_nsets ];
                    const double psi_cx = set_values( sum, c_eta, radius, delta );
                    ++n_emul;
                    if ( std::abs( delta[ 1 ] - sum.rho ) > 0.01 ) { ++n_emul_bad; }
                    delta[ 1 ] = sum.rho;
                    if ( ic == 0 )
                    {
                        const double stored_nf = rc_sumet_nf[ iR ][ 0 ] + rc_sumet_nf[ iR ][ 1 ] + rc_sumet_nf[ iR ][ 2 ];
                        const double stored_rho = rc_sumet_rho[ iR ][ 0 ] + rc_sumet_rho[ iR ][ 1 ] + rc_sumet_rho[ iR ][ 2 ];
                        if ( std::abs( stored_nf - sum.nf ) > 0.01 || std::abs( stored_rho - sum.rho ) > 0.01 ) { ++n_check_bad; }
                    }
                    p_cxt[ iR ] -> Fill( cent, std::cos( 2 * ( psi_cx - psi[ 0 ][ 0 ] ) ), w );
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
                            const double dphi = fold( c_phi, psi[ p ][ 0 ], 2 );
                            p_dphi[ 0 ][ p ][ s ][ iR ][ c ] -> Fill( dphi, delta[ s ], w );
                            p_dphi[ 1 ][ p ][ s ][ iR ][ c ] -> Fill( dphi, delta[ s ] * delta[ s ], w );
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
                const float radius = k_radii[ iR ];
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
                    p_tpt[ iR ][ ipt ] -> Fill( cent, pt, w_jet );
                    double reco[ k_nkinds ];    // reconstructed pT of each kind, < 0: none
                    double nf_eta = 0;
                    double nf_phi = 0;
                    for ( int s = 0; s < k_njsets; ++s )
                    {
                        double best = 0.75 * radius;
                        reco[ s ] = -1;
                        for ( size_t r = 0; r < rj_pt[ s ][ iR ] -> size(); ++r )
                        {
                            const double de = rj_eta[ s ][ iR ] -> at( r ) - j_eta;
                            const double dp = dphi_wrap( rj_phi[ s ][ iR ] -> at( r ), j_phi );
                            const double dr = std::sqrt( de * de + dp * dp );
                            if ( dr < best )
                            {
                                best = dr;
                                reco[ s ] = rj_pt[ s ][ iR ] -> at( r );
                                if ( s == 1 )
                                {
                                    nf_eta = rj_eta[ s ][ iR ] -> at( r );
                                    nf_phi = rj_phi[ s ][ iR ] -> at( r );
                                }
                            }
                        }
                        p_eff[ s ][ iR ][ ipt ] -> Fill( cent, reco[ s ] > 0 ? 1. : 0., w_jet );
                        p_effc[ s ][ iR ][ ipt ] -> Fill( cent, reco[ s ] > 0 ? std::cos( 2 * ( j_phi - psi[ 0 ][ 0 ] ) ) : 0., w_jet );
                    }
                    // emulated flow term on the matched rhonf jet: kinds 4-9 = sets 1-6
                    for ( int s = 4; s < 10; ++s ) { reco[ s ] = -1; }
                    if ( reco[ 1 ] > 0 )
                    {
                        double value[ k_nsets ];
                        const ConeSum sum = cone_sum( nf_eta, nf_phi, radius );
                        set_values( sum, nf_eta, radius, value );
                        for ( int s = 1; s < k_nsets; ++s )
                        {
                            reco[ 3 + s ] = reco[ 1 ] + ( value[ s ] - value[ 0 ] );
                        }
                        if ( reco[ 0 ] > 0 )
                        {
                            const double d = ( reco[ 4 ] - reco[ 0 ] ) / pt;
                            p_emul[ 0 ][ iR ][ ipt ] -> Fill( cent, d, w_jet );
                            p_emul[ 1 ][ iR ][ ipt ] -> Fill( cent, d * d, w_jet );
                        }
                    }
                    // tower E_T sum at the truth axis: kinds 10-16 = sets 0-6 ( rho from the stored towers )
                    {
                        double value[ k_nsets ];
                        const ConeSum sum = cone_sum( j_eta, j_phi, radius );
                        set_values( sum, j_eta, radius, value );
                        value[ 1 ] = sum.rho;
                        for ( int s = 0; s < k_nsets; ++s )
                        {
                            reco[ 10 + s ] = value[ s ];
                        }
                    }
                    for ( int s = 0; s < k_nkinds; ++s )
                    {
                        if ( s < 10 && reco[ s ] <= 0 && !( s >= 4 && reco[ 1 ] > 0 ) )
                        {
                            continue;
                        }
                        const double q[ 3 ] { reco[ s ] / pt, reco[ s ] * reco[ s ] / ( pt * pt ), reco[ s ] - pt };
                        for ( int k = 0; k < 3; ++k )
                        {
                            p_jes[ k ][ s ][ iR ][ ipt ] -> Fill( cent, q[ k ], w_jet );
                        }
                        for ( int p = 0; p < k_nplanes; ++p )
                        {
                            for ( int n = 2; n <= 3; ++n )
                            {
                                const double cos_n = std::cos( n * ( j_phi - psi[ p ][ n - 2 ] ) );
                                for ( int k = 0; k < 3; ++k )
                                {
                                    p_jesc[ k ][ p ][ n - 2 ][ s ][ iR ][ ipt ] -> Fill( cent, q[ k ] * cos_n, w_jet );
                                }
                            }
                            p_jesphi[ p ][ s ][ iR ][ cj ][ ipt ] -> Fill( fold( j_phi, psi[ p ][ 0 ], 2 ), q[ 0 ], w_jet );
                        }
                    }
                }
            }
        }
    }

    fout -> Write();
    const double n_plane = h_events -> GetBinContent( 4 );
    const double n_truth = h_events -> GetBinContent( 5 );
    std::cout << "PPG04EPDepTruth_v2 - events read " << h_events -> GetBinContent( 1 ) << ", centrality " << h_events -> GetBinContent( 2 ) << ", vertex " << h_events -> GetBinContent( 3 )
              << ", event plane " << n_plane << ", truth row " << n_truth << ", weight > 0 " << h_events -> GetBinContent( 6 ) << ", b mismatches " << n_b_bad
              << ", stored-cone mismatches " << n_check_bad << ", emulation mismatches " << n_emul_bad << " of " << n_emul << std::endl;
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
        TString line = Form( "%2d-%2d %%  res2 sEPD %.3f calo %.3f  res3 sEPD %.3f calo %.3f  v2 sub %.4f calo %.4f true %.4f  v3 calo %.4f true %.4f", 10 * c, 10 * c + 10,
                             mean( p_rt[ 0 ] ), mean( p_ct[ 0 ] ), mean( p_rt[ 1 ] ), mean( p_ct[ 1 ] ), mean( p_v2sub ), mean( p_vc[ 0 ] ), mean( p_vt[ 0 ] ), mean( p_vc[ 1 ] ),
                             mean( p_vt[ 1 ] ) );
        std::cout << line << std::endl;
        if ( do_cones )
        {
            line = "       R = 0.4, 4 a2 ( 4 a3 ) against truth:";
            for ( int s = 0; s < k_nsets; ++s )
            {
                line += Form( "  %s %+.2f ( %+.2f )", k_sets[ s ], 4 * mean( p_c[ 0 ][ 0 ][ s ][ 2 ] ), 4 * mean( p_c[ 0 ][ 1 ][ s ][ 2 ] ) );
            }
            std::cout << line << std::endl;
        }
        if ( has_jets && jet_radius[ 2 ] )
        {
            for ( int j = 0; j < k_npt; ++j )
            {
                if ( p_jes[ 0 ][ 0 ][ 2 ][ j ] -> GetEntries() < 1 )
                {
                    continue;
                }
                line = Form( "       R = 0.4, t%d: emulated - stored rho %+.4f ( rms %.4f ); JES in / out", j, mean( p_emul[ 0 ][ 2 ][ j ] ), std::sqrt( mean( p_emul[ 1 ][ 2 ][ j ] ) ) );
                for ( int s = 0; s < k_nkinds; ++s )
                {
                    const double j0 = mean( p_jes[ 0 ][ s ][ 2 ][ j ] );
                    const double j2 = mean( p_jesc[ 0 ][ 0 ][ 0 ][ s ][ 2 ][ j ] );
                    line += Form( "  %s %.3f / %.3f", k_kinds[ s ], j0 + 2 * j2, j0 - 2 * j2 );
                }
                std::cout << line << std::endl;
            }
        }
    }
    const bool ok = ( n_check_bad == 0 && n_b_bad == 0 && n_truth > 0 && ( has_jets || ( n_truth == n_plane && n_emul_bad == 0 ) ) );
    fout -> Close();
    std::cout << "Wrote " << outfile << std::endl;
    if ( ok ) { std::cout << "OK PPG04EPDepTruth_v2" << std::endl; }
    return ok ? 0 : 1;
}

#endif
