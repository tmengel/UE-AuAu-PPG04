// PPG04Probe.C
//
// Embedded-probe delta E_T from the PYTHIA-in-data overlay: the fluctuation of the subtracted background under a
// real jet, to be compared with the random-cone width in the same data events.
//
// For every overlay event that has its data event in the data tree (same evtseq, same run) and for every truth jet
// (radius R, p_T above min_pt, axis inside the cone acceptance of the event), a cone of radius R at the truth axis:
//     probe   = sum over cone towers of ( overlay raw E_T - data raw E_T )     the embedded signal at detector level
//     delta   = sum over cone towers of overlay subtracted E_T  -  probe       what the background adds to the jet
// No jet finder and no jet response enter: delta is zero for a perfect subtraction. The rho of the overlay event
// contains part of the embedded event (overlay - data rho_EM = +0.006 to +0.008 GeV per tower), so <delta> is
// expected below the random-cone mean by about 0.4 GeV (O+O) to 0.6 GeV (central Au+Au) at R = 0.4.
// The reference in the same events is the stored random cone of the data tree (rc_sumet_<set>).
//
// Inputs:  overlay tree file, data tree file (trees "T" and "geom"), output file.
// Output:  h2_probe_<set>_r0X_c<k>   truth p_T against delta, centrality class k (0-10, 10-30, 30-50, 50-80 %)
//          h_rcref_<set>_r0X_c<k>    random-cone delta E_T of the matched data events
//          p_resp_r0X_c<k>           probe / truth p_T against truth p_T
//          h_match                   overlay events read, matched, with a different vertex or centrality
// Run:     root -l -b -q 'macros/analysis/PPG04Probe.C+("overlay.root","data.root","out.root")'

#ifndef _PPG04PROBE_C_
#define _PPG04PROBE_C_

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

namespace PPG04ProbeUtils
{
    constexpr int k_nlayers { 3 };
    constexpr int k_neta { 24 };
    constexpr int k_nphi { 64 };
    constexpr int k_nradii { 5 };
    constexpr float k_radii[ k_nradii ] { 0.2, 0.3, 0.4, 0.5, 0.6 };
    constexpr int k_nsets { 2 };
    const char * const k_sets[ k_nsets ] { "sub1", "rho" };
    constexpr int k_ncent { 4 };
    constexpr int k_cent_edges[ k_ncent + 1 ] { 0, 10, 30, 50, 80 };

    struct Event
    {
        int evtseq { 0 };
        int run { 0 };
        int cent_bin { -1 };
        float zvtx { 0 };
        float rc_eta_min[ k_nradii ] {};
        float rc_eta_max[ k_nradii ] {};
        float rc_sumet[ k_nsets ][ k_nradii ][ k_nlayers ] {};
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

    inline void connect( TTree * tree, Event & ev, const bool with_sets )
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
        enable( "rc_eta_min", ev.rc_eta_min );
        enable( "rc_eta_max", ev.rc_eta_max );
        enable( "tower_good", ev.good );
        enable( "tower_e_raw", ev.e_raw );
        for ( int s = 0; s < k_nsets; ++s )
        {
            enable( Form( "rc_sumet_%s", k_sets[ s ] ), ev.rc_sumet[ s ] );
            if ( with_sets )
            {
                enable( Form( "tower_e_%s", k_sets[ s ] ), ev.e_set[ s ] );
            }
        }
    }
}

int PPG04Probe( const std::string & overlay_file = "overlay.root",
                const std::string & data_file    = "data.root",
                const std::string & outfile      = "ppg04probe.root",
                const float min_pt               = 10.0,
                const Long64_t max_events        = -1 )
{
    using namespace PPG04ProbeUtils;

    auto * f_ov = TFile::Open( overlay_file.c_str() );
    auto * f_da = TFile::Open( data_file.c_str() );
    if ( !f_ov || f_ov -> IsZombie() || !f_da || f_da -> IsZombie() )
    {
        std::cout << "PPG04Probe - cannot open the inputs" << std::endl;
        return 1;
    }
    auto * t_ov = dynamic_cast< TTree * >( f_ov -> Get( "T" ) );
    auto * t_da = dynamic_cast< TTree * >( f_da -> Get( "T" ) );
    auto * geom = dynamic_cast< TTree * >( f_ov -> Get( "geom" ) );
    if ( !t_ov || !t_da || !geom || geom -> GetEntries() != k_nlayers * k_neta * k_nphi )
    {
        std::cout << "PPG04Probe - missing tree T or geom" << std::endl;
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
    connect( t_ov, ov, true );
    connect( t_da, da, false );
    std::vector< float > * jet_pt[ k_nradii ] {};
    std::vector< float > * jet_eta[ k_nradii ] {};
    std::vector< float > * jet_phi[ k_nradii ] {};
    for ( int iR = 0; iR < k_nradii; ++iR )
    {
        const std::string base = Form( "jet_truth_r%02d", static_cast< int >( std::lround( k_radii[ iR ] * 10 ) ) );
        if ( !t_ov -> GetBranch( ( base + "_pt" ).c_str() ) )
        {
            std::cout << "PPG04Probe - no branch " << base << "_pt" << std::endl;
            return 1;
        }
        for ( const char * q : { "_pt", "_eta", "_phi" } )
        {
            t_ov -> SetBranchStatus( ( base + q ).c_str(), 1 );
        }
        t_ov -> SetBranchAddress( ( base + "_pt" ).c_str(), &jet_pt[ iR ] );
        t_ov -> SetBranchAddress( ( base + "_eta" ).c_str(), &jet_eta[ iR ] );
        t_ov -> SetBranchAddress( ( base + "_phi" ).c_str(), &jet_phi[ iR ] );
    }

    // index of the data events: ( run, evtseq ) -> entry; towers off for this pass
    std::map< std::pair< int, int >, Long64_t > index;
    t_da -> SetBranchStatus( "tower_good", 0 );
    t_da -> SetBranchStatus( "tower_e_raw", 0 );
    for ( Long64_t i = 0; i < t_da -> GetEntries(); ++i )
    {
        t_da -> GetEntry( i );
        index[ { da.run, da.evtseq } ] = i;
    }
    t_da -> SetBranchStatus( "tower_good", 1 );
    t_da -> SetBranchStatus( "tower_e_raw", 1 );

    auto * f_out = TFile::Open( outfile.c_str(), "RECREATE" );
    TH2D * h2_probe[ k_nsets ][ k_nradii ][ k_ncent ];
    TH1D * h_rcref[ k_nsets ][ k_nradii ][ k_ncent ];
    TProfile * p_resp[ k_nradii ][ k_ncent ];
    for ( int iR = 0; iR < k_nradii; ++iR )
    {
        const int r10 = static_cast< int >( std::lround( k_radii[ iR ] * 10 ) );
        for ( int c = 0; c < k_ncent; ++c )
        {
            for ( int s = 0; s < k_nsets; ++s )
            {
                h2_probe[ s ][ iR ][ c ] = new TH2D( Form( "h2_probe_%s_r%02d_c%d", k_sets[ s ], r10, c ),
                                                     ";p_{T}^{truth} [GeV];#delta E_{T}^{probe} [GeV]", 14, 10, 80, 1500, -50, 100 );
                h_rcref[ s ][ iR ][ c ] = new TH1D( Form( "h_rcref_%s_r%02d_c%d", k_sets[ s ], r10, c ),
                                                    ";#delta E_{T} [GeV];Cones", 1500, -50, 100 );
            }
            p_resp[ iR ][ c ] = new TProfile( Form( "p_resp_r%02d_c%d", r10, c ), ";p_{T}^{truth} [GeV];E_{T}^{probe} / p_{T}^{truth}", 14, 10, 80 );
        }
    }
    auto * h_match = new TH1D( "h_match", ";0 read, 1 matched, 2 vertex or centrality differs;Events", 3, -0.5, 2.5 );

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
        int c = -1;
        for ( int k = 0; k < k_ncent; ++k )
        {
            if ( da.cent_bin >= k_cent_edges[ k ] && da.cent_bin < k_cent_edges[ k + 1 ] )
            {
                c = k;
            }
        }
        if ( c < 0 )
        {
            continue;
        }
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
            for ( int s = 0; s < k_nsets; ++s )
            {
                h_rcref[ s ][ iR ][ c ] -> Fill( da.rc_sumet[ s ][ iR ][ 0 ] + da.rc_sumet[ s ][ iR ][ 1 ] + da.rc_sumet[ s ][ iR ][ 2 ] );
            }
            const float r2 = k_radii[ iR ] * k_radii[ iR ];
            for ( size_t j = 0; j < jet_pt[ iR ] -> size(); ++j )
            {
                const float pt = jet_pt[ iR ] -> at( j );
                const float j_eta = jet_eta[ iR ] -> at( j );
                const float j_phi = jet_phi[ iR ] -> at( j );
                if ( pt < min_pt || j_eta < ov.rc_eta_min[ iR ] || j_eta > ov.rc_eta_max[ iR ] )
                {
                    continue;
                }
                double probe = 0;
                double sum[ k_nsets ] {};
                for ( int L = 0; L < k_nlayers; ++L )
                {
                    for ( int ieta = 0; ieta < k_neta; ++ieta )
                    {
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
                            }
                        }
                    }
                }
                for ( int s = 0; s < k_nsets; ++s )
                {
                    h2_probe[ s ][ iR ][ c ] -> Fill( pt, sum[ s ] - probe );
                }
                p_resp[ iR ][ c ] -> Fill( pt, probe / pt );
            }
        }
    }

    f_out -> Write();
    std::cout << "PPG04Probe - read " << h_match -> GetBinContent( 1 ) << " overlay events, matched " << h_match -> GetBinContent( 2 )
              << ", vertex or centrality differs " << h_match -> GetBinContent( 3 ) << std::endl;
    for ( int c = 0; c < k_ncent; ++c )
    {
        for ( int iR = 0; iR < k_nradii; ++iR )
        {
            auto * h = h2_probe[ 0 ][ iR ][ c ] -> ProjectionY( "h_tmp" );
            std::cout << Form( "%2d-%2d %%  R = %.1f  probes %6.0f  mean %+6.3f  rms %6.3f | data random cone mean %+6.3f  rms %6.3f | <probe / pT> %.3f",
                               k_cent_edges[ c ], k_cent_edges[ c + 1 ], k_radii[ iR ], h -> GetEntries(), h -> GetMean(), h -> GetRMS(),
                               h_rcref[ 0 ][ iR ][ c ] -> GetMean(), h_rcref[ 0 ][ iR ][ c ] -> GetRMS(), p_resp[ iR ][ c ] -> GetMean( 2 ) ) << std::endl;
            delete h;
        }
    }
    f_out -> Close();
    std::cout << "Wrote " << outfile << std::endl;
    return 0;
}

#endif
