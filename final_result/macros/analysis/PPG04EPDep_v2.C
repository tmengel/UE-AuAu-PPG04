// PPG04EPDep_v2.C ( 2026-12-30 )
// Flow terms with a calorimeter plane and a third harmonic in Au+Au data: the data version of
// PPG04EPDepTruth_v2.C ( same tower-level construction of the flow term; no generated plane, no event weight ).
// PPG04EPDep.C is not edited ( epdep_v001 depends on it ).
//
// The stored flow set is, tower by tower, e_rho = e_rhonf - UE * 2 v2 cos 2( phi - Psi_2 ) with UE = e_raw - e_rhonf ( checked
// for every cone: counter "emulation mismatches" ). The same term is built for other planes:
//   rhonf   no flow term
//   rho     stored: sEPD Psi_2, v2 of the tree production
//   rhoc    calorimeter plane: Psi_2 and v2 = | Q_2 | / sum E_T from the raw tower E_T of all good towers
//   rhocx   the same with the eta strips within R + 0.1 of the cone axis left out of Q_2 and sum E_T
//   rhoc3   rhoc plus the third harmonic ( Psi_3, v3 from Q_3 of the calorimeter )
//   rhocx3  rhocx plus the third harmonic from the same strip-excluded flow vector
//   rhox3   stored rho ( sEPD second harmonic ) plus the strip-excluded calorimeter third harmonic: the smallest
//           change of the default that adds a v3 term
// Cones: scalar sums of tower E_T over the good towers, ncones per event and radius as in PPG04EPDep.C ( same
// random sequence ). Centrality: cent_bin 1-100, class c = ( cent_bin - 1 ) / 10.
//
// Evaluation planes <p>: r = sEPD N+S ( independent of every calorimeter term ), x = strip-excluded calorimeter
// plane of the cone ( independent of the cone, not of the rhocx / rhocx3 / rhox3 terms that use it ).
// Histograms ( against cent_bin - 0.5 unless stated; n = 2, 3 ):
//   p_m_ / p_msq_<set>_r0X                    < delta >, < delta^2 >
//   p_c<n>_ / p_c<n>sq_<p>_<set>_r0X          < delta cos n( phi - Psi_n ) >, < delta^2 cos n( phi - Psi_n ) >
//   p_dphi<n>_ / p_dphi<n>sq_<p>_<set>_r0X_c<k>  < delta >, < delta^2 > against the folded angle ( 6 bins )
//   p_res<n>                                  cos n( Psi_S - Psi_N ) of the sEPD
//   p_xs<n>_r0X, p_xn<n>_r0X                  cos n( Psi_x - Psi_S ), cos n( Psi_x - Psi_N ): three-sub-event
//                                             resolution of the strip-excluded calorimeter plane
//   p_cr<n>, p_cres<n>                        cos n( Psi_calo - Psi_sEPD ), calorimeter eta < 0 against eta > 0
//   p_v<n>c, p_v<n>x_r0X                      calorimeter v_n, strip excluded v_n
//   p_t<n>_, p_tsq<n>_, p_tnf<n>_, p_trho<n>_r0X  moments of the strip-excluded term T_n: < T >, < T^2 >, < rhonf T >,
//                                             < rho T >; give the width of delta - k T_n for any scale k
//   p_v2sub, p_fail                           stored v2, fraction of events with the flow fit failed
//   h_events                                  0 read, 1 centrality, 2 vertex, 3 event plane
// Run: root -l -b -q 'macros/analysis/PPG04EPDep_v2.C+("in.list","epdep2.root")'

#ifndef _PPG04EPDEP_V2_C_
#define _PPG04EPDEP_V2_C_

#include <TChain.h>
#include <TFile.h>
#include <TH1D.h>
#include <TProfile.h>
#include <TRandom3.h>
#include <TString.h>
#include <TTree.h>

#include <cmath>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>

namespace PPG04EPDepv2Utils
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
    const char * const k_sets[ k_nsets ] { "rhonf", "rho", "rhoc", "rhocx", "rhoc3", "rhocx3", "rhox3" };
    const char * const k_planes[ k_nplanes ] { "r", "x" };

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
        double psi[ 2 ] {};
        double v[ 2 ] {};
    };

    struct ConeSum
    {
        double nf { 0 };
        double rho { 0 };
        double c[ 2 ] {};    // sum of UE_T cos n phi, n = 2, 3
        double s[ 2 ] {};

        double term( const Plane & plane, const int i ) const
        {
            return 2 * plane.v[ i ] * ( c[ i ] * std::cos( ( i + 2 ) * plane.psi[ i ] ) + s[ i ] * std::sin( ( i + 2 ) * plane.psi[ i ] ) );
        }
    };
}

int PPG04EPDep_v2( const std::string & infile  = "in.list",
                   const std::string & outfile = "ppg04epdep2.root",
                   const Long64_t max_events   = -1,
                   const int ncones            = 10,
                   const float zmax            = 60. )
{
    using namespace PPG04EPDepv2Utils;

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
        std::cout << "PPG04EPDep_v2 - no input files in " << infile << std::endl;
        return 1;
    }

    // --- geometry
    auto * f0 = TFile::Open( files[ 0 ].c_str() );
    if ( !f0 || f0 -> IsZombie() )
    {
        std::cout << "PPG04EPDep_v2 - cannot open " << files[ 0 ] << std::endl;
        return 1;
    }
    auto * geom = dynamic_cast< TTree * >( f0 -> Get( "geom" ) );
    if ( !geom || geom -> GetEntries() != k_nlayers * k_neta * k_nphi )
    {
        std::cout << "PPG04EPDep_v2 - no usable geom tree in " << files[ 0 ] << std::endl;
        return 1;
    }
    static float geom_r[ k_nlayers ][ k_neta ][ k_nphi ];
    static float geom_z[ k_nlayers ][ k_neta ][ k_nphi ];
    static float geom_phi[ k_nlayers ][ k_neta ][ k_nphi ];
    static float geom_cos[ 2 ][ k_nlayers ][ k_neta ][ k_nphi ];
    static float geom_sin[ 2 ][ k_nlayers ][ k_neta ][ k_nphi ];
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
            for ( int n = 2; n <= 3; ++n )
            {
                geom_cos[ n - 2 ][ layer ][ ieta ][ iphi ] = std::cos( n * phi );
                geom_sin[ n - 2 ][ layer ][ ieta ][ iphi ] = std::sin( n * phi );
            }
        }
    }
    f0 -> Close();

    auto * T = new TChain( "T" );
    for ( const auto & name : files )
    {
        T -> Add( name.c_str() );
    }
    if ( !T -> GetBranch( "ep_ok" ) || !T -> GetBranch( "ep_psi" ) || !T -> GetBranch( "tower_good" ) || !T -> GetBranch( "bkg_rho_ue" ) )
    {
        std::cout << "PPG04EPDep_v2 - tree without event planes, tower maps or UE densities" << std::endl;
        return 1;
    }

    int run = 0;
    int evtseq = 0;
    int cent_bin = -99;
    float zvtx = -999;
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
    static float rc_sumet_nf[ k_nradii ][ k_nlayers ];
    static float rc_sumet_rho[ k_nradii ][ k_nlayers ];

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

    auto * fout = TFile::Open( outfile.c_str(), "RECREATE" );
    if ( !fout || fout -> IsZombie() )
    {
        std::cout << "PPG04EPDep_v2 - cannot write " << outfile << std::endl;
        return 1;
    }
    auto prof = []( const TString & name, const char * ytitle )
    {
        return new TProfile( name, Form( ";Centrality [%%];%s", ytitle ), 100, 0, 100 );
    };
    TProfile * p_m[ k_nsets ][ k_nradii ] {};
    TProfile * p_msq[ k_nsets ][ k_nradii ] {};
    TProfile * p_c[ k_nplanes ][ 2 ][ k_nsets ][ k_nradii ] {};
    TProfile * p_csq[ k_nplanes ][ 2 ][ k_nsets ][ k_nradii ] {};
    TProfile * p_dphi[ 2 ][ 2 ][ k_nplanes ][ k_nsets ][ k_nradii ][ k_nclass ] {};    // moment, harmonic
    TProfile * p_xs[ 2 ][ k_nradii ] {};
    TProfile * p_xn[ 2 ][ k_nradii ] {};
    TProfile * p_vx[ 2 ][ k_nradii ] {};
    TProfile * p_t[ 4 ][ 2 ][ k_nradii ] {};    // T, T^2, rhonf * T, rho * T of the strip-excluded term
    for ( int iR = 0; iR < k_nradii; ++iR )
    {
        const int r10 = static_cast< int >( std::lround( k_radii[ iR ] * 10 ) );
        for ( int n = 2; n <= 3; ++n )
        {
            p_xs[ n - 2 ][ iR ] = prof( Form( "p_xs%d_r%02d", n, r10 ), "< cos n( #Psi_{x} - #Psi_{S} ) >" );
            p_xn[ n - 2 ][ iR ] = prof( Form( "p_xn%d_r%02d", n, r10 ), "< cos n( #Psi_{x} - #Psi_{N} ) >" );
            p_vx[ n - 2 ][ iR ] = prof( Form( "p_v%dx_r%02d", n, r10 ), "< v_{n}^{calo}, strip excluded >" );
            const char * const tname[ 4 ] { "t", "tsq", "tnf", "trho" };
            for ( int k = 0; k < 4; ++k )
            {
                p_t[ k ][ n - 2 ][ iR ] = prof( Form( "p_%s%d_r%02d", tname[ k ], n, r10 ), "Strip-excluded flow term moment" );
            }
        }
        for ( int s = 0; s < k_nsets; ++s )
        {
            p_m[ s ][ iR ] = prof( Form( "p_m_%s_r%02d", k_sets[ s ], r10 ), "< #delta E_{T} > [GeV]" );
            p_msq[ s ][ iR ] = prof( Form( "p_msq_%s_r%02d", k_sets[ s ], r10 ), "< #delta E_{T}^{2} > [GeV^{2}]" );
            for ( int p = 0; p < k_nplanes; ++p )
            {
                for ( int n = 2; n <= 3; ++n )
                {
                    p_c[ p ][ n - 2 ][ s ][ iR ] = prof( Form( "p_c%d_%s_%s_r%02d", n, k_planes[ p ], k_sets[ s ], r10 ), "< #delta E_{T} cos > [GeV]" );
                    p_csq[ p ][ n - 2 ][ s ][ iR ] = prof( Form( "p_c%dsq_%s_%s_r%02d", n, k_planes[ p ], k_sets[ s ], r10 ), "< #delta E_{T}^{2} cos > [GeV^{2}]" );
                    for ( int c = 0; c < k_nclass; ++c )
                    {
                        p_dphi[ 0 ][ n - 2 ][ p ][ s ][ iR ][ c ] = new TProfile( Form( "p_dphi%d_%s_%s_r%02d_c%d", n, k_planes[ p ], k_sets[ s ], r10, c ),
                                                                                  ";|#phi^{cone} - #Psi_{n}| [rad];< #delta E_{T} > [GeV]", k_ndphi, 0, M_PI / n );
                        p_dphi[ 1 ][ n - 2 ][ p ][ s ][ iR ][ c ] = new TProfile( Form( "p_dphi%dsq_%s_%s_r%02d_c%d", n, k_planes[ p ], k_sets[ s ], r10, c ),
                                                                                  ";|#phi^{cone} - #Psi_{n}| [rad];< #delta E_{T}^{2} > [GeV^{2}]", k_ndphi, 0, M_PI / n );
                    }
                }
            }
        }
    }
    TProfile * p_res[ 2 ];
    TProfile * p_cr[ 2 ];
    TProfile * p_cres[ 2 ];
    TProfile * p_vc[ 2 ];
    for ( int n = 2; n <= 3; ++n )
    {
        p_res[ n - 2 ] = prof( Form( "p_res%d", n ), "< cos n( #Psi_{S} - #Psi_{N} ) >" );
        p_cr[ n - 2 ] = prof( Form( "p_cr%d", n ), "< cos n( #Psi^{calo} - #Psi^{sEPD} ) >" );
        p_cres[ n - 2 ] = prof( Form( "p_cres%d", n ), "< cos n( #Psi^{calo}_{#eta < 0} - #Psi^{calo}_{#eta > 0} ) >" );
        p_vc[ n - 2 ] = prof( Form( "p_v%dc", n ), "< v_{n}^{calo} >" );
    }
    auto * p_v2sub = prof( "p_v2sub", "< v_{2}^{sub} >" );
    auto * p_fail = prof( "p_fail", "Flow fit failed" );
    auto * h_events = new TH1D( "h_events", ";0 read, 1 centrality, 2 vertex, 3 event plane;Events", 4, -0.5, 3.5 );

    static float eta[ k_nlayers ][ k_neta ][ k_nphi ];
    static float icosh[ k_nlayers ][ k_neta ][ k_nphi ];
    double q_x[ 2 ][ k_nlayers ][ k_neta ];
    double q_y[ 2 ][ k_nlayers ][ k_neta ];
    double q_e[ k_nlayers ][ k_neta ];
    TRandom3 rng( 0 );
    Long64_t n_check_bad = 0;
    Long64_t n_emul_bad = 0;
    Long64_t n_emul = 0;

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
                    // subtracted UE of the tower: equals bkg_rho_ue[ L ][ ieta ] in the HCals and in simulation, in the data EMCal
                    // it carries a tower factor ( 1.04 for most towers, lower for towers with masked cells )
                    const double ue = ( tower_e_raw[ L ][ ieta ][ iphi ] - tower_e_nf[ L ][ ieta ][ iphi ] ) * ic;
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
            for ( int n = 0; n < 2; ++n )
            {
                plane.psi[ n ] = std::atan2( y[ n ], x[ n ] ) / ( n + 2 );
                plane.v[ n ] = std::sqrt( x[ n ] * x[ n ] + y[ n ] * y[ n ] ) / e;
            }
        }
        return plane;
    };

    const Long64_t nentries = ( max_events > 0 && max_events < T -> GetEntries() ) ? max_events : T -> GetEntries();
    std::cout << "PPG04EPDep_v2 - " << files.size() << " files, " << nentries << " entries" << std::endl;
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
        const int c = ( cent_bin - 1 ) / 10;
        const double cent = cent_bin - 0.5;

        // --- tower eta and the strip sums of the calorimeter flow vectors ( raw tower E_T )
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

        // --- planes
        Plane plane_sepd;
        plane_sepd.psi[ 0 ] = sub_psi2;
        plane_sepd.v[ 0 ] = sub_v2;
        const Plane plane_calo = calo_plane( 0, -1, 0 );
        const Plane plane_half[ 2 ] { calo_plane( 0, -1, -1 ), calo_plane( 0, -1, 1 ) };
        for ( int i = 0; i < 2; ++i )
        {
            const int n = i + 2;
            p_res[ i ] -> Fill( cent, std::cos( n * ( ep_psi[ 0 ][ i ] - ep_psi[ 1 ][ i ] ) ) );
            p_cr[ i ] -> Fill( cent, std::cos( n * ( plane_calo.psi[ i ] - ep_psi[ 2 ][ i ] ) ) );
            p_cres[ i ] -> Fill( cent, std::cos( n * ( plane_half[ 0 ].psi[ i ] - plane_half[ 1 ].psi[ i ] ) ) );
            p_vc[ i ] -> Fill( cent, plane_calo.v[ i ] );
        }
        p_fail -> Fill( cent, sub_fail ? 1. : 0. );
        if ( !sub_fail )
        {
            p_v2sub -> Fill( cent, sub_v2 );
        }

        // --- random cones
        rng.SetSeed( ( static_cast< unsigned int >( run ) * 1000003U + static_cast< unsigned int >( evtseq ) ) ^ 0x2545f491U );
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
                const Plane plane_cx = calo_plane( c_eta, radius + 0.1, 0 );
                double delta[ k_nsets ];
                delta[ 0 ] = sum.nf;
                delta[ 1 ] = sum.rho;
                delta[ 2 ] = sum.nf - sum.term( plane_calo, 0 );
                delta[ 3 ] = sum.nf - sum.term( plane_cx, 0 );
                delta[ 4 ] = delta[ 2 ] - sum.term( plane_calo, 1 );
                delta[ 5 ] = delta[ 3 ] - sum.term( plane_cx, 1 );
                delta[ 6 ] = sum.rho - sum.term( plane_cx, 1 );
                ++n_emul;
                if ( std::abs( sum.nf - sum.term( plane_sepd, 0 ) - sum.rho ) > 0.01 ) { ++n_emul_bad; }
                if ( ic == 0 )
                {
                    const double stored_nf = rc_sumet_nf[ iR ][ 0 ] + rc_sumet_nf[ iR ][ 1 ] + rc_sumet_nf[ iR ][ 2 ];
                    const double stored_rho = rc_sumet_rho[ iR ][ 0 ] + rc_sumet_rho[ iR ][ 1 ] + rc_sumet_rho[ iR ][ 2 ];
                    if ( std::abs( stored_nf - sum.nf ) > 0.01 || std::abs( stored_rho - sum.rho ) > 0.01 ) { ++n_check_bad; }
                }
                const double psi[ k_nplanes ][ 2 ] { { ep_psi[ 2 ][ 0 ], ep_psi[ 2 ][ 1 ] }, { plane_cx.psi[ 0 ], plane_cx.psi[ 1 ] } };
                for ( int i = 0; i < 2; ++i )
                {
                    const int n = i + 2;
                    p_xs[ i ][ iR ] -> Fill( cent, std::cos( n * ( plane_cx.psi[ i ] - ep_psi[ 0 ][ i ] ) ) );
                    p_xn[ i ][ iR ] -> Fill( cent, std::cos( n * ( plane_cx.psi[ i ] - ep_psi[ 1 ][ i ] ) ) );
                    p_vx[ i ][ iR ] -> Fill( cent, plane_cx.v[ i ] );
                    const double t = sum.term( plane_cx, i );
                    p_t[ 0 ][ i ][ iR ] -> Fill( cent, t );
                    p_t[ 1 ][ i ][ iR ] -> Fill( cent, t * t );
                    p_t[ 2 ][ i ][ iR ] -> Fill( cent, sum.nf * t );
                    p_t[ 3 ][ i ][ iR ] -> Fill( cent, sum.rho * t );
                }
                for ( int s = 0; s < k_nsets; ++s )
                {
                    p_m[ s ][ iR ] -> Fill( cent, delta[ s ] );
                    p_msq[ s ][ iR ] -> Fill( cent, delta[ s ] * delta[ s ] );
                    for ( int p = 0; p < k_nplanes; ++p )
                    {
                        for ( int i = 0; i < 2; ++i )
                        {
                            const int n = i + 2;
                            const double cos_n = std::cos( n * ( c_phi - psi[ p ][ i ] ) );
                            p_c[ p ][ i ][ s ][ iR ] -> Fill( cent, delta[ s ] * cos_n );
                            p_csq[ p ][ i ][ s ][ iR ] -> Fill( cent, delta[ s ] * delta[ s ] * cos_n );
                            const double dphi = fold( c_phi, psi[ p ][ i ], n );
                            p_dphi[ 0 ][ i ][ p ][ s ][ iR ][ c ] -> Fill( dphi, delta[ s ] );
                            p_dphi[ 1 ][ i ][ p ][ s ][ iR ][ c ] -> Fill( dphi, delta[ s ] * delta[ s ] );
                        }
                    }
                }
            }
        }
    }

    fout -> Write();
    const double n_plane = h_events -> GetBinContent( 4 );
    std::cout << "PPG04EPDep_v2 - events read " << h_events -> GetBinContent( 1 ) << ", centrality " << h_events -> GetBinContent( 2 )
              << ", vertex " << h_events -> GetBinContent( 3 ) << ", event plane " << n_plane << ", stored-cone mismatches " << n_check_bad
              << ", emulation mismatches " << n_emul_bad << " of " << n_emul << std::endl;
    // class averages of a 1 % profile
    auto average = []( TProfile * p, const int c )
    {
        double sum = 0;
        double n = 0;
        for ( int b = 10 * c + 1; b <= 10 * c + 10; ++b )
        {
            sum += p -> GetBinContent( b ) * p -> GetBinEntries( b );
            n += p -> GetBinEntries( b );
        }
        return n > 0 ? sum / n : 0.;
    };
    for ( int c = 0; c < k_nclass; ++c )
    {
        TString line = Form( "%2d-%2d %%  R = 0.4 sigma:", 10 * c, 10 * c + 10 );
        for ( int s = 0; s < k_nsets; ++s )
        {
            const double m = average( p_m[ s ][ 2 ], c );
            line += Form( " %s %.3f", k_sets[ s ], std::sqrt( std::max( 0., average( p_msq[ s ][ 2 ], c ) - m * m ) ) );
        }
        line += " | 4 a3 ( x plane, raw ):";
        for ( int s : { 0, 1, 6 } )
        {
            line += Form( " %s %+.3f", k_sets[ s ], 4 * average( p_c[ 1 ][ 1 ][ s ][ 2 ], c ) );
        }
        std::cout << line << std::endl;
    }
    const bool ok = ( n_check_bad == 0 && n_emul_bad == 0 && n_plane > 0 );
    fout -> Close();
    std::cout << "Wrote " << outfile << std::endl;
    if ( ok ) { std::cout << "OK PPG04EPDep_v2" << std::endl; }
    return ok ? 0 : 1;
}

#endif
