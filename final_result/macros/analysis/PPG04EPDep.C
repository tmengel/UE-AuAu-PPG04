// PPG04EPDep.C ( 2026-12-30 )
// Event-plane dependence of the random-cone delta E_T in Au+Au data: mean and width of delta E_T against the
// azimuth of the cone axis relative to the sEPD event planes Psi_2 and Psi_3 ( combined N+S plane, calibrated in
// the tree production with the ppg14 payloads ), for the subtraction sets raw, rho ( with flow modulation ),
// rhonf ( rho without modulation ), sub1 ( iterative without modulation ), sub1fl ( iterative with modulation ).
//
// Input:  one tree file, or a text file with one tree file per line ( tree "T", geometry tree "geom" ); the tree
//         needs ep_ok / ep_psi ( Au+Au data and overlay trees; O+O and simulation trees have none ).
// Output: one histogram file. Only events with ep_ok and |z| < zmax are used.
//
// Cones: ncones per event and radius as in PPG04Hists_v8.C ( cone 0 = stored axis, the others phi uniform and eta
// uniform in the stored valid range; sums over the good towers ). Cones of one event are correlated.
// Centrality: cent_bin is 1-100; class c = ( cent_bin - 1 ) / 10, 0-80 % ( 8 classes ). The Fourier profiles are on
// the 1 % axis so that the resolution correction can be applied per percentile.
//
// Histograms ( <set>, radius tag r0X, class c<k>, harmonic n = 2, 3 ):
//   h2_dphi<n>_<set>_r0X_c<k>   delta E_T against |phi_cone - Psi_n| folded into [ 0, pi / n ] ( 6 bins )
//   h2_mix<n>_<set>_r0X_c<k>    the same with Psi_n of the previous event of the same class ( null test )
//   p_m_<set>_r0X, p_msq_       < delta >, < delta^2 > against cent_bin - 0.5
//   p_c<n>_<set>_r0X, p_c<n>sq_ < delta cos n( phi - Psi_n ) >, < delta^2 cos n( phi - Psi_n ) >
//   p_c4_ / p_c4sq_             the cos 4( phi - Psi_2 ) terms
//   With < delta >( dphi ) = a0 + 2 a_n cos( n dphi ), a_n = p_c<n>; the true coefficient is a_n / Res_n.
//   p_res<n>                    cos n( Psi_S - Psi_N ) against cent_bin - 0.5: sub-event resolution squared
//   p_res<n>_c                  the same against the class
//   h2_psi<n>_cent              Psi_n ( N+S ) against centrality: flatness of the calibrated plane
//   h_events                    0 read, 1 with centrality 0-80 %, 2 in |z|, 3 with ep_ok
// Run: root -l -b -q 'macros/analysis/PPG04EPDep.C+("in.list","epdep.root")'

#ifndef _PPG04EPDEP_C_
#define _PPG04EPDEP_C_

#include <TChain.h>
#include <TFile.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TProfile.h>
#include <TRandom3.h>
#include <TString.h>
#include <TTree.h>

#include <cmath>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>

namespace PPG04EPDepUtils
{
    constexpr int k_nlayers { 3 };
    constexpr int k_neta { 24 };
    constexpr int k_nphi { 64 };
    constexpr int k_nradii { 5 };
    constexpr int k_nsets { 5 };
    constexpr int k_nclass { 8 };
    constexpr int k_ndphi { 6 };
    constexpr float k_radii[ k_nradii ] { 0.2, 0.3, 0.4, 0.5, 0.6 };
    const char * const k_sets[ k_nsets ] { "raw", "rho", "rhonf", "sub1", "sub1fl" };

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
}

int PPG04EPDep( const std::string & infile  = "in.list",
                const std::string & outfile = "ppg04epdep.root",
                const Long64_t max_events   = -1,
                const int ncones            = 10,
                const float zmax            = 60. )
{
    using namespace PPG04EPDepUtils;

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
        std::cout << "PPG04EPDep - no input files in " << infile << std::endl;
        return 1;
    }
    auto * f0 = TFile::Open( files[ 0 ].c_str() );
    if ( !f0 || f0 -> IsZombie() )
    {
        std::cout << "PPG04EPDep - cannot open " << files[ 0 ] << std::endl;
        return 1;
    }
    auto * geom = dynamic_cast< TTree * >( f0 -> Get( "geom" ) );
    if ( !geom || geom -> GetEntries() != k_nlayers * k_neta * k_nphi )
    {
        std::cout << "PPG04EPDep - no usable geom tree in " << files[ 0 ] << std::endl;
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
    if ( !T -> GetBranch( "ep_ok" ) || !T -> GetBranch( "ep_psi" ) || !T -> GetBranch( "tower_good" ) )
    {
        std::cout << "PPG04EPDep - tree without event planes or tower maps" << std::endl;
        return 1;
    }
    for ( const char * s : k_sets )
    {
        if ( !T -> GetBranch( Form( "tower_e_%s", s ) ) )
        {
            std::cout << "PPG04EPDep - no branch tower_e_" << s << std::endl;
            return 1;
        }
    }

    int run = 0;
    int evtseq = 0;
    int cent_bin = -99;
    float zvtx = -999;
    int ep_ok = 0;
    float ep_psi[ 3 ][ 2 ];
    float rc_phi = 0;
    float rc_eta[ k_nradii ];
    float rc_eta_min[ k_nradii ];
    float rc_eta_max[ k_nradii ];
    int rc_valid[ k_nradii ];
    static UChar_t tower_good[ k_nlayers ][ k_neta ][ k_nphi ];
    static float tower_e[ k_nsets ][ k_nlayers ][ k_neta ][ k_nphi ];
    static float rc_sumet[ k_nsets ][ k_nradii ][ k_nlayers ];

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
    enable( "rc_phi", &rc_phi );
    enable( "rc_eta", rc_eta );
    enable( "rc_eta_min", rc_eta_min );
    enable( "rc_eta_max", rc_eta_max );
    enable( "rc_valid", rc_valid );
    enable( "tower_good", tower_good );
    for ( int s = 0; s < k_nsets; ++s )
    {
        enable( Form( "tower_e_%s", k_sets[ s ] ), tower_e[ s ] );
        enable( Form( "rc_sumet_%s", k_sets[ s ] ), rc_sumet[ s ] );
    }

    auto * fout = TFile::Open( outfile.c_str(), "RECREATE" );
    if ( !fout || fout -> IsZombie() )
    {
        std::cout << "PPG04EPDep - cannot write " << outfile << std::endl;
        return 1;
    }
    TH2D * h2_dphi[ 2 ][ k_nsets ][ k_nradii ][ k_nclass ];
    TH2D * h2_mix[ 2 ][ k_nsets ][ k_nradii ][ k_nclass ];
    TProfile * p_m[ k_nsets ][ k_nradii ];
    TProfile * p_msq[ k_nsets ][ k_nradii ];
    TProfile * p_c[ 3 ][ k_nsets ][ k_nradii ];    // n = 2, 3 and cos 4( phi - Psi_2 )
    TProfile * p_csq[ 3 ][ k_nsets ][ k_nradii ];
    const char * const harm[ 3 ] { "c2", "c3", "c4" };
    for ( int s = 0; s < k_nsets; ++s )
    {
        // raw cones are not centered on zero: wide axis
        const double lo = ( s == 0 ) ? -20. : -60.;
        const double hi = ( s == 0 ) ? 380. : 140.;
        for ( int iR = 0; iR < k_nradii; ++iR )
        {
            const int r10 = static_cast< int >( std::lround( k_radii[ iR ] * 10 ) );
            for ( int c = 0; c < k_nclass; ++c )
            {
                for ( int n = 2; n <= 3; ++n )
                {
                    h2_dphi[ n - 2 ][ s ][ iR ][ c ] = new TH2D( Form( "h2_dphi%d_%s_r%02d_c%d", n, k_sets[ s ], r10, c ),
                                                                 Form( ";|#phi^{cone} - #Psi_{%d}| [rad];#delta E_{T} [GeV]", n ),
                                                                 k_ndphi, 0, M_PI / n, 800, lo, hi );
                    h2_mix[ n - 2 ][ s ][ iR ][ c ] = new TH2D( Form( "h2_mix%d_%s_r%02d_c%d", n, k_sets[ s ], r10, c ),
                                                                Form( ";|#phi^{cone} - #Psi_{%d}^{mixed}| [rad];#delta E_{T} [GeV]", n ),
                                                                k_ndphi, 0, M_PI / n, 800, lo, hi );
                }
            }
            p_m[ s ][ iR ] = new TProfile( Form( "p_m_%s_r%02d", k_sets[ s ], r10 ), ";Centrality [%];< #delta E_{T} > [GeV]", 100, 0, 100 );
            p_msq[ s ][ iR ] = new TProfile( Form( "p_msq_%s_r%02d", k_sets[ s ], r10 ), ";Centrality [%];< #delta E_{T}^{2} > [GeV^{2}]", 100, 0, 100 );
            for ( int k = 0; k < 3; ++k )
            {
                p_c[ k ][ s ][ iR ] = new TProfile( Form( "p_%s_%s_r%02d", harm[ k ], k_sets[ s ], r10 ), ";Centrality [%];< #delta E_{T} cos > [GeV]", 100, 0, 100 );
                p_csq[ k ][ s ][ iR ] = new TProfile( Form( "p_%ssq_%s_r%02d", harm[ k ], k_sets[ s ], r10 ), ";Centrality [%];< #delta E_{T}^{2} cos > [GeV^{2}]", 100, 0, 100 );
            }
        }
    }
    TProfile * p_res[ 2 ];
    TProfile * p_res_c[ 2 ];
    TH2D * h2_psi[ 2 ];
    for ( int n = 2; n <= 3; ++n )
    {
        p_res[ n - 2 ] = new TProfile( Form( "p_res%d", n ), Form( ";Centrality [%%];< cos %d( #Psi_{S} - #Psi_{N} ) >", n ), 100, 0, 100 );
        p_res_c[ n - 2 ] = new TProfile( Form( "p_res%d_c", n ), Form( ";Centrality class;< cos %d( #Psi_{S} - #Psi_{N} ) >", n ), k_nclass, 0, k_nclass );
        h2_psi[ n - 2 ] = new TH2D( Form( "h2_psi%d_cent", n ), Form( ";Centrality [%%];#Psi_{%d} [rad]", n ), 100, 0, 100, 60, -M_PI / n, M_PI / n );
    }
    auto * h_events = new TH1D( "h_events", ";0 read, 1 centrality, 2 vertex, 3 event plane;Events", 4, -0.5, 3.5 );

    static float eta[ k_nlayers ][ k_neta ][ k_nphi ];
    static float et[ k_nsets ][ k_nlayers ][ k_neta ][ k_nphi ];
    float psi_prev[ k_nclass ][ 2 ];
    bool have_prev[ k_nclass ] {};
    TRandom3 rng( 0 );
    Long64_t n_check_bad = 0;

    const Long64_t nentries = ( max_events > 0 && max_events < T -> GetEntries() ) ? max_events : T -> GetEntries();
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
        for ( int n = 2; n <= 3; ++n )
        {
            const double value = std::cos( n * ( ep_psi[ 0 ][ n - 2 ] - ep_psi[ 1 ][ n - 2 ] ) );
            p_res[ n - 2 ] -> Fill( cent, value );
            p_res_c[ n - 2 ] -> Fill( c + 0.5, value );
            h2_psi[ n - 2 ] -> Fill( cent, ep_psi[ 2 ][ n - 2 ] );
        }
        rng.SetSeed( ( static_cast< unsigned int >( run ) * 1000003U + static_cast< unsigned int >( evtseq ) ) ^ 0x2545f491U );

        for ( int L = 0; L < k_nlayers; ++L )
        {
            for ( int ieta = 0; ieta < k_neta; ++ieta )
            {
                for ( int iphi = 0; iphi < k_nphi; ++iphi )
                {
                    eta[ L ][ ieta ][ iphi ] = std::asinh( ( geom_z[ L ][ ieta ][ iphi ] - zvtx ) / geom_r[ L ][ ieta ][ iphi ] );
                    const float inv_cosh = 1.0 / std::cosh( eta[ L ][ ieta ][ iphi ] );
                    for ( int s = 0; s < k_nsets; ++s )
                    {
                        et[ s ][ L ][ ieta ][ iphi ] = tower_e[ s ][ L ][ ieta ][ iphi ] * inv_cosh;
                    }
                }
            }
        }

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
                    // the stored cone must be reproduced
                    for ( int s = 0; s < k_nsets; ++s )
                    {
                        const double stored = rc_sumet[ s ][ iR ][ 0 ] + rc_sumet[ s ][ iR ][ 1 ] + rc_sumet[ s ][ iR ][ 2 ];
                        if ( std::abs( stored - delta[ s ] ) > 0.01 ) { ++n_check_bad; }
                    }
                }
                const double cos_n[ 3 ] { std::cos( 2 * ( c_phi - ep_psi[ 2 ][ 0 ] ) ), std::cos( 3 * ( c_phi - ep_psi[ 2 ][ 1 ] ) ),
                                          std::cos( 4 * ( c_phi - ep_psi[ 2 ][ 0 ] ) ) };
                for ( int s = 0; s < k_nsets; ++s )
                {
                    p_m[ s ][ iR ] -> Fill( cent, delta[ s ] );
                    p_msq[ s ][ iR ] -> Fill( cent, delta[ s ] * delta[ s ] );
                    for ( int k = 0; k < 3; ++k )
                    {
                        p_c[ k ][ s ][ iR ] -> Fill( cent, delta[ s ] * cos_n[ k ] );
                        p_csq[ k ][ s ][ iR ] -> Fill( cent, delta[ s ] * delta[ s ] * cos_n[ k ] );
                    }
                    for ( int n = 2; n <= 3; ++n )
                    {
                        h2_dphi[ n - 2 ][ s ][ iR ][ c ] -> Fill( fold( c_phi, ep_psi[ 2 ][ n - 2 ], n ), delta[ s ] );
                        if ( have_prev[ c ] )
                        {
                            h2_mix[ n - 2 ][ s ][ iR ][ c ] -> Fill( fold( c_phi, psi_prev[ c ][ n - 2 ], n ), delta[ s ] );
                        }
                    }
                }
            }
        }
        psi_prev[ c ][ 0 ] = ep_psi[ 2 ][ 0 ];
        psi_prev[ c ][ 1 ] = ep_psi[ 2 ][ 1 ];
        have_prev[ c ] = true;
    }

    fout -> Write();
    std::cout << "PPG04EPDep - events read " << h_events -> GetBinContent( 1 ) << ", centrality " << h_events -> GetBinContent( 2 )
              << ", vertex " << h_events -> GetBinContent( 3 ) << ", event plane " << h_events -> GetBinContent( 4 )
              << ", stored-cone mismatches " << n_check_bad << std::endl;
    for ( int c = 0; c < k_nclass; ++c )
    {
        const double r2 = p_res_c[ 0 ] -> GetBinContent( c + 1 );
        auto * h2 = h2_dphi[ 0 ][ 1 ][ 2 ][ c ];
        auto * h_in = h2 -> ProjectionY( "h_tmp_in", 1, 1 );
        auto * h_out = h2 -> ProjectionY( "h_tmp_out", k_ndphi, k_ndphi );
        auto * g2 = h2_dphi[ 0 ][ 2 ][ 2 ][ c ];
        auto * g_in = g2 -> ProjectionY( "g_tmp_in", 1, 1 );
        auto * g_out = g2 -> ProjectionY( "g_tmp_out", k_ndphi, k_ndphi );
        std::cout << Form( "%2d-%2d %%  <cos 2 dPsi_SN> %.3f | R = 0.4 rho: in-plane %+.3f / %.3f  out %+.3f / %.3f | rhonf: in %+.3f / %.3f  out %+.3f / %.3f",
                           10 * c, 10 * c + 10, r2, h_in -> GetMean(), h_in -> GetRMS(), h_out -> GetMean(), h_out -> GetRMS(),
                           g_in -> GetMean(), g_in -> GetRMS(), g_out -> GetMean(), g_out -> GetRMS() ) << std::endl;
        delete h_in;
        delete h_out;
        delete g_in;
        delete g_out;
    }
    const bool ok = ( n_check_bad == 0 && h_events -> GetBinContent( 4 ) > 0 );
    fout -> Close();
    std::cout << "Wrote " << outfile << std::endl;
    if ( ok ) { std::cout << "OK PPG04EPDep" << std::endl; }
    return ok ? 0 : 1;
}

#endif
