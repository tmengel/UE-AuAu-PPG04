// PPG04ProbeEP.C ( 2026-12-30 )
// Event-plane dependence of the embedded probe and of the jet response in the Au+Au overlay: PYTHIA jets embedded
// into min-bias data events, against the azimuth of the truth-jet axis relative to the sEPD Psi_2 ( combined N+S
// plane of the data event; the embedded jet does not reach the sEPD plane calibration, it is random in azimuth ).
// Forked from PPG04Probe_v4.C ( same event matching, same cone sums ); the sets are the four stored ones:
// sub1 ( iterative ), rho ( with flow modulation ), rhonf ( rho without ), sub1fl ( iterative with modulation ).
//
// Per truth jet ( pT >= min_pt, axis inside the cone acceptance ) and set:
//   delta_probe = sum of subtracted E_T in the cone of radius R at the truth axis in the overlay event
//                 - embedded E_T ( raw overlay - raw data ) in that cone
//   delta_data  = sum of subtracted E_T of the data event in that cone ( no jet: must follow the random cones )
//   response    = pT of the closest reconstructed jet of the set within 0.75 R of the truth axis / truth pT
//
// Histograms ( <set>, r0X, class c<k> of 0-10, 10-30, 30-50, 50-80 %; truth pT bins t<j> of 10-20, 20-30, 30-40,
// 40-80 GeV ):
//   h2_probe_dphi_<set>_r0X_c<k>      delta_probe against |phi_jet - Psi_2| folded into [ 0, pi / 2 ] ( 6 bins )
//   h2_ddata_dphi_<set>_r0X_c<k>      delta_data against the same
//   h2_jes_dphi_<set>_r0X_c<k>_t<j>   response against the same
//   p_eff_dphi_<set>_r0X_c<k>_t<j>    fraction of truth jets with a matched reconstructed jet
//   p_probe_ / p_probesq_ / p_probec2_ / p_probesqc2_<set>_r0X   < delta >, < delta^2 >, < delta cos 2 dphi >,
//                                     < delta^2 cos 2 dphi > against cent_bin - 0.5 ( resolution correction per
//                                     percentile at the plot stage )
//   p_jes_ / p_jessq_ / p_jesc2_ / p_jessqc2_<set>_r0X_t<j>      the same for the response
//   p_res2             < cos 2( Psi_S - Psi_N ) > against cent_bin - 0.5 for the matched events
//   h_match            0 read, 1 matched, 2 vertex or centrality differs, 3 without event plane
// Inputs:  overlay tree file, data tree file of the same run and segment ( trees "T" and "geom" ), output file.
// Run:     root -l -b -q 'macros/analysis/PPG04ProbeEP.C+("overlay.root","data.root","out.root")'

#ifndef _PPG04PROBEEP_C_
#define _PPG04PROBEEP_C_

#include <TFile.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TProfile.h>
#include <TString.h>
#include <TTree.h>

#include <cmath>
#include <iostream>
#include <map>
#include <string>
#include <vector>

namespace PPG04ProbeEPUtils
{
    constexpr int k_nlayers { 3 };
    constexpr int k_neta { 24 };
    constexpr int k_nphi { 64 };
    constexpr int k_nradii { 5 };
    constexpr float k_radii[ k_nradii ] { 0.2, 0.3, 0.4, 0.5, 0.6 };
    constexpr int k_nsets { 4 };
    const char * const k_sets[ k_nsets ] { "sub1", "rho", "rhonf", "sub1fl" };
    constexpr int k_ncent { 4 };
    constexpr int k_cent_edges[ k_ncent + 1 ] { 0, 10, 30, 50, 80 };
    constexpr int k_npt { 4 };
    constexpr float k_pt_edges[ k_npt + 1 ] { 10, 20, 30, 40, 80 };
    constexpr int k_ndphi { 6 };

    struct Event
    {
        int evtseq { 0 };
        int run { 0 };
        int cent_bin { -1 };
        float zvtx { 0 };
        int ep_ok { 0 };
        float ep_psi[ 3 ][ 2 ] {};
        float rc_eta_min[ k_nradii ] {};
        float rc_eta_max[ k_nradii ] {};
        UChar_t good[ k_nlayers ][ k_neta ][ k_nphi ] {};
        float e_raw[ k_nlayers ][ k_neta ][ k_nphi ] {};
        float e_set[ k_nsets ][ k_nlayers ][ k_neta ][ k_nphi ] {};
    };

    inline float dphi_wrap( const float a, const float b )
    {
        float d = a - b;
        while ( d > M_PI ) { d -= 2 * M_PI; }
        while ( d < -M_PI ) { d += 2 * M_PI; }
        return d;
    }

    // | phi - psi | folded into [ 0, pi / 2 ]
    inline double fold2( const double phi, const double psi )
    {
        double d = std::fmod( phi - psi, M_PI );
        if ( d < 0 ) { d += M_PI; }
        if ( d > M_PI / 2 ) { d = M_PI - d; }
        return d;
    }

    inline bool connect( TTree * tree, Event & ev )
    {
        tree -> SetBranchStatus( "*", 0 );
        bool ok = true;
        auto enable = [ & ]( const std::string & name, void * address )
        {
            if ( !tree -> GetBranch( name.c_str() ) )
            {
                std::cout << "PPG04ProbeEP - no branch " << name << std::endl;
                ok = false;
                return;
            }
            tree -> SetBranchStatus( name.c_str(), 1 );
            tree -> SetBranchAddress( name.c_str(), address );
        };
        enable( "evtseq", &ev.evtseq );
        enable( "run", &ev.run );
        enable( "cent_bin", &ev.cent_bin );
        enable( "zvtx", &ev.zvtx );
        enable( "ep_ok", &ev.ep_ok );
        enable( "ep_psi", ev.ep_psi );
        enable( "rc_eta_min", ev.rc_eta_min );
        enable( "rc_eta_max", ev.rc_eta_max );
        enable( "tower_good", ev.good );
        enable( "tower_e_raw", ev.e_raw );
        for ( int s = 0; s < k_nsets; ++s )
        {
            enable( Form( "tower_e_%s", k_sets[ s ] ), ev.e_set[ s ] );
        }
        return ok;
    }
}

int PPG04ProbeEP( const std::string & overlay_file = "overlay.root",
                  const std::string & data_file    = "data.root",
                  const std::string & outfile      = "ppg04probeep.root",
                  const float min_pt               = 10.0,
                  const Long64_t max_events        = -1 )
{
    using namespace PPG04ProbeEPUtils;

    auto * f_ov = TFile::Open( overlay_file.c_str() );
    auto * f_da = TFile::Open( data_file.c_str() );
    if ( !f_ov || f_ov -> IsZombie() || !f_da || f_da -> IsZombie() )
    {
        std::cout << "PPG04ProbeEP - cannot open the inputs" << std::endl;
        return 1;
    }
    auto * t_ov = dynamic_cast< TTree * >( f_ov -> Get( "T" ) );
    auto * t_da = dynamic_cast< TTree * >( f_da -> Get( "T" ) );
    auto * geom = dynamic_cast< TTree * >( f_ov -> Get( "geom" ) );
    if ( !t_ov || !t_da || !geom || geom -> GetEntries() != k_nlayers * k_neta * k_nphi )
    {
        std::cout << "PPG04ProbeEP - missing tree T or geom" << std::endl;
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

    static Event ov;
    static Event da;
    if ( !connect( t_ov, ov ) || !connect( t_da, da ) )
    {
        return 1;
    }
    std::vector< float > * tj_pt[ k_nradii ] {};
    std::vector< float > * tj_eta[ k_nradii ] {};
    std::vector< float > * tj_phi[ k_nradii ] {};
    std::vector< float > * rj_pt[ k_nsets ][ k_nradii ] {};
    std::vector< float > * rj_eta[ k_nsets ][ k_nradii ] {};
    std::vector< float > * rj_phi[ k_nsets ][ k_nradii ] {};
    auto enable_jets = [ t_ov ]( const std::string & base, std::vector< float > ** pt, std::vector< float > ** eta_v, std::vector< float > ** phi )
    {
        if ( !t_ov -> GetBranch( ( base + "_pt" ).c_str() ) )
        {
            std::cout << "PPG04ProbeEP - no branch " << base << "_pt" << std::endl;
            return false;
        }
        for ( const char * q : { "_pt", "_eta", "_phi" } )
        {
            t_ov -> SetBranchStatus( ( base + q ).c_str(), 1 );
        }
        t_ov -> SetBranchAddress( ( base + "_pt" ).c_str(), pt );
        t_ov -> SetBranchAddress( ( base + "_eta" ).c_str(), eta_v );
        t_ov -> SetBranchAddress( ( base + "_phi" ).c_str(), phi );
        return true;
    };
    for ( int iR = 0; iR < k_nradii; ++iR )
    {
        const int r10 = static_cast< int >( std::lround( k_radii[ iR ] * 10 ) );
        if ( !enable_jets( Form( "jet_truth_r%02d", r10 ), &tj_pt[ iR ], &tj_eta[ iR ], &tj_phi[ iR ] ) )
        {
            return 1;
        }
        for ( int s = 0; s < k_nsets; ++s )
        {
            if ( !enable_jets( Form( "jet_%s_r%02d", k_sets[ s ], r10 ), &rj_pt[ s ][ iR ], &rj_eta[ s ][ iR ], &rj_phi[ s ][ iR ] ) )
            {
                return 1;
            }
        }
    }

    // index of the data events: ( run, evtseq ) -> entry; towers off for this pass
    std::vector< std::string > heavy { "tower_good", "tower_e_raw" };
    for ( const char * s : k_sets )
    {
        heavy.push_back( Form( "tower_e_%s", s ) );
    }
    std::map< std::pair< int, int >, Long64_t > index;
    for ( const auto & b : heavy )
    {
        t_da -> SetBranchStatus( b.c_str(), 0 );
    }
    for ( Long64_t i = 0; i < t_da -> GetEntries(); ++i )
    {
        t_da -> GetEntry( i );
        index[ { da.run, da.evtseq } ] = i;
    }
    for ( const auto & b : heavy )
    {
        t_da -> SetBranchStatus( b.c_str(), 1 );
    }

    auto * f_out = TFile::Open( outfile.c_str(), "RECREATE" );
    TH2D * h2_probe[ k_nsets ][ k_nradii ][ k_ncent ];
    TH2D * h2_ddata[ k_nsets ][ k_nradii ][ k_ncent ];
    TH2D * h2_jes[ k_nsets ][ k_nradii ][ k_ncent ][ k_npt ];
    TProfile * p_eff[ k_nsets ][ k_nradii ][ k_ncent ][ k_npt ];
    TProfile * p_probe[ 4 ][ k_nsets ][ k_nradii ];
    TProfile * p_jes[ 4 ][ k_nsets ][ k_nradii ][ k_npt ];
    const char * const mom[ 4 ] { "", "sq", "c2", "sqc2" };
    for ( int s = 0; s < k_nsets; ++s )
    {
        for ( int iR = 0; iR < k_nradii; ++iR )
        {
            const int r10 = static_cast< int >( std::lround( k_radii[ iR ] * 10 ) );
            for ( int c = 0; c < k_ncent; ++c )
            {
                h2_probe[ s ][ iR ][ c ] = new TH2D( Form( "h2_probe_dphi_%s_r%02d_c%d", k_sets[ s ], r10, c ),
                                                     ";|#phi^{jet} - #Psi_{2}| [rad];#delta E_{T}^{probe} [GeV]", k_ndphi, 0, M_PI / 2, 1500, -50, 100 );
                h2_ddata[ s ][ iR ][ c ] = new TH2D( Form( "h2_ddata_dphi_%s_r%02d_c%d", k_sets[ s ], r10, c ),
                                                     ";|#phi^{jet} - #Psi_{2}| [rad];#delta E_{T}^{data} [GeV]", k_ndphi, 0, M_PI / 2, 1500, -50, 100 );
                for ( int j = 0; j < k_npt; ++j )
                {
                    h2_jes[ s ][ iR ][ c ][ j ] = new TH2D( Form( "h2_jes_dphi_%s_r%02d_c%d_t%d", k_sets[ s ], r10, c, j ),
                                                            ";|#phi^{jet} - #Psi_{2}| [rad];p_{T}^{reco} / p_{T}^{truth}", k_ndphi, 0, M_PI / 2, 300, 0, 3 );
                    p_eff[ s ][ iR ][ c ][ j ] = new TProfile( Form( "p_eff_dphi_%s_r%02d_c%d_t%d", k_sets[ s ], r10, c, j ),
                                                               ";|#phi^{jet} - #Psi_{2}| [rad];Matched fraction", k_ndphi, 0, M_PI / 2 );
                }
            }
            for ( int m = 0; m < 4; ++m )
            {
                p_probe[ m ][ s ][ iR ] = new TProfile( Form( "p_probe%s_%s_r%02d", mom[ m ], k_sets[ s ], r10 ), ";Centrality [%];Moment", 100, 0, 100 );
                for ( int j = 0; j < k_npt; ++j )
                {
                    p_jes[ m ][ s ][ iR ][ j ] = new TProfile( Form( "p_jes%s_%s_r%02d_t%d", mom[ m ], k_sets[ s ], r10, j ), ";Centrality [%];Moment", 100, 0, 100 );
                }
            }
        }
    }
    auto * p_res2 = new TProfile( "p_res2", ";Centrality [%];< cos 2( #Psi_{S} - #Psi_{N} ) >", 100, 0, 100 );
    auto * h_match = new TH1D( "h_match", ";0 read, 1 matched, 2 vertex or centrality differs, 3 no event plane;Events", 4, -0.5, 3.5 );

    static float eta[ k_nlayers ][ k_neta ][ k_nphi ];
    const Long64_t nentries = ( max_events > 0 && max_events < t_ov -> GetEntries() ) ? max_events : t_ov -> GetEntries();
    for ( Long64_t i = 0; i < nentries; ++i )
    {
        t_ov -> GetEntry( i );
        h_match -> Fill( 0 );
        const auto it = index.find( { ov.run, ov.evtseq } );
        if ( it == index.end() )
        {
            continue;
        }
        t_da -> GetEntry( it -> second );
        h_match -> Fill( 1 );
        if ( std::abs( ov.zvtx - da.zvtx ) > 0.01 || ov.cent_bin != da.cent_bin )
        {
            h_match -> Fill( 2 );
            continue;
        }
        // the plane of the data event: the overlay tree carries the same values
        if ( !da.ep_ok )
        {
            h_match -> Fill( 3 );
            continue;
        }
        int c = -1;
        for ( int k = 0; k < k_ncent; ++k )
        {
            if ( da.cent_bin - 1 >= k_cent_edges[ k ] && da.cent_bin - 1 < k_cent_edges[ k + 1 ] )
            {
                c = k;
            }
        }
        if ( c < 0 )
        {
            continue;
        }
        const double cent = da.cent_bin - 0.5;
        const double psi2 = da.ep_psi[ 2 ][ 0 ];
        p_res2 -> Fill( cent, std::cos( 2 * ( da.ep_psi[ 0 ][ 0 ] - da.ep_psi[ 1 ][ 0 ] ) ) );
        for ( int L = 0; L < k_nlayers; ++L )
        {
            for ( int ieta = 0; ieta < k_neta; ++ieta )
            {
                for ( int iphi = 0; iphi < k_nphi; ++iphi )
                {
                    eta[ L ][ ieta ][ iphi ] = std::asinh( ( geom_z[ L ][ ieta ][ iphi ] - ov.zvtx ) / geom_r[ L ][ ieta ][ iphi ] );
                }
            }
        }
        for ( int iR = 0; iR < k_nradii; ++iR )
        {
            const float r2 = k_radii[ iR ] * k_radii[ iR ];
            for ( size_t j = 0; j < tj_pt[ iR ] -> size(); ++j )
            {
                const float pt = tj_pt[ iR ] -> at( j );
                const float j_eta = tj_eta[ iR ] -> at( j );
                const float j_phi = tj_phi[ iR ] -> at( j );
                if ( pt < min_pt || j_eta < ov.rc_eta_min[ iR ] || j_eta > ov.rc_eta_max[ iR ] )
                {
                    continue;
                }
                const double dphi = fold2( j_phi, psi2 );
                const double c2 = std::cos( 2 * ( j_phi - psi2 ) );
                double probe = 0;
                double sum[ k_nsets ] {};
                double ddata[ k_nsets ] {};
                for ( int L = 0; L < k_nlayers; ++L )
                {
                    for ( int ieta = 0; ieta < k_neta; ++ieta )
                    {
                        if ( std::abs( eta[ L ][ ieta ][ 0 ] - j_eta ) > k_radii[ iR ] + 0.05 )
                        {
                            continue;
                        }
                        for ( int iphi = 0; iphi < k_nphi; ++iphi )
                        {
                            if ( !ov.good[ L ][ ieta ][ iphi ] || !da.good[ L ][ ieta ][ iphi ] )
                            {
                                continue;
                            }
                            const float de = eta[ L ][ ieta ][ iphi ] - j_eta;
                            if ( std::abs( de ) > k_radii[ iR ] )
                            {
                                continue;
                            }
                            const float dp = dphi_wrap( geom_phi[ L ][ ieta ][ iphi ], j_phi );
                            if ( de * de + dp * dp > r2 )
                            {
                                continue;
                            }
                            const double inv_cosh = 1.0 / std::cosh( eta[ L ][ ieta ][ iphi ] );
                            probe += ( ov.e_raw[ L ][ ieta ][ iphi ] - da.e_raw[ L ][ ieta ][ iphi ] ) * inv_cosh;
                            for ( int s = 0; s < k_nsets; ++s )
                            {
                                sum[ s ] += ov.e_set[ s ][ L ][ ieta ][ iphi ] * inv_cosh;
                                ddata[ s ] += da.e_set[ s ][ L ][ ieta ][ iphi ] * inv_cosh;
                            }
                        }
                    }
                }
                int ipt = -1;
                for ( int k = 0; k < k_npt; ++k )
                {
                    if ( pt >= k_pt_edges[ k ] && pt < k_pt_edges[ k + 1 ] ) { ipt = k; }
                }
                for ( int s = 0; s < k_nsets; ++s )
                {
                    const double delta = sum[ s ] - probe;
                    h2_probe[ s ][ iR ][ c ] -> Fill( dphi, delta );
                    h2_ddata[ s ][ iR ][ c ] -> Fill( dphi, ddata[ s ] );
                    p_probe[ 0 ][ s ][ iR ] -> Fill( cent, delta );
                    p_probe[ 1 ][ s ][ iR ] -> Fill( cent, delta * delta );
                    p_probe[ 2 ][ s ][ iR ] -> Fill( cent, delta * c2 );
                    p_probe[ 3 ][ s ][ iR ] -> Fill( cent, delta * delta * c2 );
                    if ( ipt < 0 )
                    {
                        continue;
                    }
                    // closest reconstructed jet of the set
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
                    p_eff[ s ][ iR ][ c ][ ipt ] -> Fill( dphi, best_pt > 0 ? 1.0 : 0.0 );
                    if ( best_pt > 0 )
                    {
                        const double resp = best_pt / pt;
                        h2_jes[ s ][ iR ][ c ][ ipt ] -> Fill( dphi, resp );
                        p_jes[ 0 ][ s ][ iR ][ ipt ] -> Fill( cent, resp );
                        p_jes[ 1 ][ s ][ iR ][ ipt ] -> Fill( cent, resp * resp );
                        p_jes[ 2 ][ s ][ iR ][ ipt ] -> Fill( cent, resp * c2 );
                        p_jes[ 3 ][ s ][ iR ][ ipt ] -> Fill( cent, resp * resp * c2 );
                    }
                }
            }
        }
    }

    f_out -> Write();
    std::cout << "PPG04ProbeEP - read " << h_match -> GetBinContent( 1 ) << " overlay events, matched " << h_match -> GetBinContent( 2 )
              << ", vertex or centrality differs " << h_match -> GetBinContent( 3 ) << ", no event plane " << h_match -> GetBinContent( 4 ) << std::endl;
    for ( int c = 0; c < k_ncent; ++c )
    {
        for ( int s = 0; s < k_nsets; ++s )
        {
            auto * h2 = h2_probe[ s ][ 2 ][ c ];
            auto * h_in = h2 -> ProjectionY( "h_tmp_in", 1, 1 );
            auto * h_out = h2 -> ProjectionY( "h_tmp_out", k_ndphi, k_ndphi );
            auto * j_in = h2_jes[ s ][ 2 ][ c ][ 1 ] -> ProjectionY( "j_tmp_in", 1, 1 );
            auto * j_out = h2_jes[ s ][ 2 ][ c ][ 1 ] -> ProjectionY( "j_tmp_out", k_ndphi, k_ndphi );
            std::cout << Form( "%2d-%2d %%  %-6s R = 0.4  probe in-plane %+.3f / %.3f ( %.0f )  out %+.3f / %.3f | response 20-30 GeV in %.3f / %.3f ( %.0f )  out %.3f / %.3f",
                               k_cent_edges[ c ], k_cent_edges[ c + 1 ], k_sets[ s ], h_in -> GetMean(), h_in -> GetRMS(), h_in -> GetEntries(),
                               h_out -> GetMean(), h_out -> GetRMS(), j_in -> GetMean(), j_in -> GetRMS(), j_in -> GetEntries(),
                               j_out -> GetMean(), j_out -> GetRMS() ) << std::endl;
            delete h_in;
            delete h_out;
            delete j_in;
            delete j_out;
        }
    }
    const bool ok = h_match -> GetBinContent( 2 ) > 0;
    f_out -> Close();
    std::cout << "Wrote " << outfile << std::endl;
    if ( ok ) { std::cout << "OK PPG04ProbeEP" << std::endl; }
    return ok ? 0 : 1;
}

#endif
