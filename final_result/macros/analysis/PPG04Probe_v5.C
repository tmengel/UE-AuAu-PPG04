// PPG04Probe_v5.C
// Version note ( v5, 2026-12-30 ): as v4 plus histograms per centrality percentile ( x axis cent_bin - 0.5, 0-80 % ),
// all truth pT above min_pt: h2c_{probe,ddata,due,rcref}_<set>_r0X and the profiles p1c_{x,y,xy,xx}_<set>_r0X of
// x = delta E_T^data, y = Delta UE for the slope cov( x, y ) / var( x ).
// Version note: as the previous version, but the centrality class uses cent_bin - 1. CentralityReco gives cent_bin
// from 1 ( most central percentile ) to 100; the previous version took it as 0 to 99, which made every class one
// percentile too peripheral. Event-weight lookups keep the raw cent_bin ( the weight files are keyed the same way ).
//
//
// PPG04Probe_v2.C with the jet exclusion of the background estimate switched off, to test what makes the slope of
// dUE against delta_data.
//
// The exclusion is not in the probe macro: the trees store towers that were subtracted in the Fun4All chain. The
// trees also store the background per layer and eta ring, which is all that is needed to redo the subtraction:
//   iterative ( set sub1 ): the stored towers use the second-pass background ( bkg_sub2_ue ), the mean raw energy
//       of the good towers of the ring that are not within R = 0.4 of a seed. Exclusion off = the ring mean over all
//       good towers, recomputed here from tower_e_raw ( equal to the stored value to float precision in events
//       without seeds ).
//   rho ( candidate 6 ): the stored towers use pass 2 ( bkg_rho_ue ), where the towers within R = 0.4 of a first-pass
//       R = 0.2 jet above 7 GeV are removed before the median. Exclusion off = pass 1 ( bkg_rho_pass1_ue ), the same
//       estimator on all towers. The omission of the two hardest k_T jets from the median is part of the estimator
//       and stays on in both.
// The subtracted energy of a tower is ue[ layer ][ ring ] times factors that do not depend on the exclusion ( flow
// modulation in Au+Au rho, live fraction of the retowered EMCal tower ), so for the sets without exclusion
//     UE_off( tower ) = ( raw - stored subtracted ) x ue_off[ layer ][ ring ] / ue_on[ layer ][ ring ],
// which keeps those factors as they were. A ring with ue_on = 0 takes ue_off unmodified. The first-pass rho has no
// flow modulation of its own; here it inherits the modulation of pass 2, so on / off differ by the exclusion only.
//
// Sets: sub1, rho ( as v2, exclusion on ), sub1off, rhooff ( exclusion off ). The random-cone reference h_rcref of
// the off sets is that of the stored sets. All other definitions and histograms as PPG04Probe_v2.C; the summary
// adds the slope b = cov( delta_data, dUE ) / var( delta_data ) ( "SLOPE" rows ).
//
// Inputs:  overlay tree file, data tree file (trees "T" and "geom"), output file.
// Run:     root -l -b -q 'macros/analysis/PPG04Probe_v5.C+("overlay.root","data.root","out.root")'

#ifndef _PPG04PROBE_V5_C_
#define _PPG04PROBE_V5_C_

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

namespace PPG04ProbeV5Utils
{
    constexpr int k_nlayers { 3 };
    constexpr int k_neta { 24 };
    constexpr int k_nphi { 64 };
    constexpr int k_nradii { 5 };
    constexpr float k_radii[ k_nradii ] { 0.2, 0.3, 0.4, 0.5, 0.6 };
    constexpr int k_nbase { 2 };
    constexpr int k_nsets { 4 };
    const char * const k_sets[ k_nsets ] { "sub1", "rho", "sub1off", "rhooff" };
    const char * const k_ue_on[ k_nbase ] { "bkg_sub2_ue", "bkg_rho_ue" };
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
        float ue_on[ k_nbase ][ k_nlayers ][ k_neta ] {};
        float ue_rho_pass1[ k_nlayers ][ k_neta ] {};
    };

    // towers of the sets without jet exclusion, from the stored towers and ring backgrounds
    inline void fill_off( Event & ev )
    {
        for ( int L = 0; L < k_nlayers; ++L )
        {
            for ( int ieta = 0; ieta < k_neta; ++ieta )
            {
                double sum = 0;
                int n = 0;
                for ( int iphi = 0; iphi < k_nphi; ++iphi )
                {
                    if ( ev.good[ L ][ ieta ][ iphi ] )
                    {
                        sum += ev.e_raw[ L ][ ieta ][ iphi ];
                        ++n;
                    }
                }
                const float ue_off[ k_nbase ] { n > 0 ? static_cast< float >( sum / n ) : 0.0f, ev.ue_rho_pass1[ L ][ ieta ] };
                for ( int s = 0; s < k_nbase; ++s )
                {
                    const float on = ev.ue_on[ s ][ L ][ ieta ];
                    for ( int iphi = 0; iphi < k_nphi; ++iphi )
                    {
                        const float raw = ev.e_raw[ L ][ ieta ][ iphi ];
                        const float ue = ( on != 0 ) ? ( raw - ev.e_set[ s ][ L ][ ieta ][ iphi ] ) * ue_off[ s ] / on : ue_off[ s ];
                        ev.e_set[ k_nbase + s ][ L ][ ieta ][ iphi ] = raw - ue;
                    }
                }
            }
        }
    }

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
        enable( "bkg_rho_pass1_ue", ev.ue_rho_pass1 );
        for ( int s = 0; s < k_nbase; ++s )
        {
            enable( k_ue_on[ s ], ev.ue_on[ s ] );
            enable( Form( "rc_sumet_%s", k_sets[ s ] ), ev.rc_sumet[ s ] );
            if ( with_sets )
            {
                enable( Form( "tower_e_%s", k_sets[ s ] ), ev.e_set[ s ] );
            }
        }
    }
}

int PPG04Probe_v5( const std::string & overlay_file = "overlay.root",
                   const std::string & data_file    = "data.root",
                   const std::string & outfile      = "ppg04probe.root",
                   const float min_pt               = 10.0,
                   const Long64_t max_events        = -1 )
{
    using namespace PPG04ProbeV5Utils;

    auto * f_ov = TFile::Open( overlay_file.c_str() );
    auto * f_da = TFile::Open( data_file.c_str() );
    if ( !f_ov || f_ov -> IsZombie() || !f_da || f_da -> IsZombie() )
    {
        std::cout << "PPG04Probe_v5 - cannot open the inputs" << std::endl;
        return 1;
    }
    auto * t_ov = dynamic_cast< TTree * >( f_ov -> Get( "T" ) );
    auto * t_da = dynamic_cast< TTree * >( f_da -> Get( "T" ) );
    auto * geom = dynamic_cast< TTree * >( f_ov -> Get( "geom" ) );
    if ( !t_ov || !t_da || !geom || geom -> GetEntries() != k_nlayers * k_neta * k_nphi )
    {
        std::cout << "PPG04Probe_v5 - missing tree T or geom" << std::endl;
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
    connect( t_da, da, true );
    std::vector< float > * jet_pt[ k_nradii ] {};
    std::vector< float > * jet_eta[ k_nradii ] {};
    std::vector< float > * jet_phi[ k_nradii ] {};
    for ( int iR = 0; iR < k_nradii; ++iR )
    {
        const std::string base = Form( "jet_truth_r%02d", static_cast< int >( std::lround( k_radii[ iR ] * 10 ) ) );
        if ( !t_ov -> GetBranch( ( base + "_pt" ).c_str() ) )
        {
            std::cout << "PPG04Probe_v5 - no branch " << base << "_pt" << std::endl;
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
    for ( const char * b : { "tower_good", "tower_e_raw", "tower_e_sub1", "tower_e_rho" } )
    {
        t_da -> SetBranchStatus( b, 0 );
    }
    for ( Long64_t i = 0; i < t_da -> GetEntries(); ++i )
    {
        t_da -> GetEntry( i );
        index[ { da.run, da.evtseq } ] = i;
    }
    for ( const char * b : { "tower_good", "tower_e_raw", "tower_e_sub1", "tower_e_rho" } )
    {
        t_da -> SetBranchStatus( b, 1 );
    }

    auto * f_out = TFile::Open( outfile.c_str(), "RECREATE" );
    TH2D * h2_probe[ k_nsets ][ k_nradii ][ k_ncent ];
    TH2D * h2_ddata[ k_nsets ][ k_nradii ][ k_ncent ];
    TH2D * h2_due[ k_nsets ][ k_nradii ][ k_ncent ];
    TH2D * h2_cov[ k_nsets ][ k_nradii ][ k_ncent ];
    TProfile * p_cov[ k_nsets ][ k_nradii ][ k_ncent ];
    TH1D * h_rcref[ k_nsets ][ k_nradii ][ k_ncent ];
    TProfile * p_resp[ k_nradii ][ k_ncent ];
    TH2F * h2c[ 4 ][ k_nsets ][ k_nradii ];
    TProfile * p1c[ 4 ][ k_nsets ][ k_nradii ];
    const char * h2c_names[ 4 ] = { "probe", "ddata", "due", "rcref" };
    const char * p1c_names[ 4 ] = { "x", "y", "xy", "xx" };
    for ( int iR = 0; iR < k_nradii; ++iR )
    {
        const int r10 = static_cast< int >( std::lround( k_radii[ iR ] * 10 ) );
        for ( int s = 0; s < k_nsets; ++s )
        {
            for ( int q = 0; q < 4; ++q )
            {
                h2c[ q ][ s ][ iR ] = new TH2F( Form( "h2c_%s_%s_r%02d", h2c_names[ q ], k_sets[ s ], r10 ), ";Centrality [%];E_{T} [GeV]", 80, 0, 80,
                                                q == 2 ? 1200 : 1500, q == 2 ? -30 : -50, q == 2 ? 30 : 100 );
                p1c[ q ][ s ][ iR ] = new TProfile( Form( "p1c_%s_%s_r%02d", p1c_names[ q ], k_sets[ s ], r10 ), ";Centrality [%]", 80, 0, 80 );
            }
        }
    }
    for ( int iR = 0; iR < k_nradii; ++iR )
    {
        const int r10 = static_cast< int >( std::lround( k_radii[ iR ] * 10 ) );
        for ( int c = 0; c < k_ncent; ++c )
        {
            for ( int s = 0; s < k_nsets; ++s )
            {
                h2_probe[ s ][ iR ][ c ] = new TH2D( Form( "h2_probe_%s_r%02d_c%d", k_sets[ s ], r10, c ),
                                                     ";p_{T}^{truth} [GeV];#delta E_{T}^{probe} [GeV]", 14, 10, 80, 1500, -50, 100 );
                h2_ddata[ s ][ iR ][ c ] = new TH2D( Form( "h2_ddata_%s_r%02d_c%d", k_sets[ s ], r10, c ),
                                                     ";p_{T}^{truth} [GeV];#delta E_{T}^{data} [GeV]", 14, 10, 80, 1500, -50, 100 );
                h2_due[ s ][ iR ][ c ] = new TH2D( Form( "h2_due_%s_r%02d_c%d", k_sets[ s ], r10, c ),
                                                   ";p_{T}^{truth} [GeV];#Delta UE [GeV]", 14, 10, 80, 1200, -30, 30 );
                h2_cov[ s ][ iR ][ c ] = new TH2D( Form( "h2_cov_%s_r%02d_c%d", k_sets[ s ], r10, c ),
                                                   ";#delta E_{T}^{data} [GeV];#Delta UE [GeV]", 300, -50, 100, 300, -30, 30 );
                p_cov[ s ][ iR ][ c ] = new TProfile( Form( "p_cov_%s_r%02d_c%d", k_sets[ s ], r10, c ),
                                                      ";p_{T}^{truth} [GeV];#delta E_{T}^{data} #Delta UE [GeV^{2}]", 14, 10, 80 );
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
        fill_off( ov );
        fill_off( da );
        if ( std::abs( ov.zvtx - da.zvtx ) > 0.01 || ov.cent_bin != da.cent_bin )
        {
            h_match -> Fill( 2 );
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
                h_rcref[ s ][ iR ][ c ] -> Fill( da.rc_sumet[ s % k_nbase ][ iR ][ 0 ] + da.rc_sumet[ s % k_nbase ][ iR ][ 1 ] + da.rc_sumet[ s % k_nbase ][ iR ][ 2 ] );
                h2c[ 3 ][ s ][ iR ] -> Fill( cent, da.rc_sumet[ s % k_nbase ][ iR ][ 0 ] + da.rc_sumet[ s % k_nbase ][ iR ][ 1 ] + da.rc_sumet[ s % k_nbase ][ iR ][ 2 ] );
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
                double ddata[ k_nsets ] {};
                double due[ k_nsets ] {};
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
                                ddata[ s ] += da.e_set[ s ][ L ][ ieta ][ iphi ] * inv_cosh;
                                due[ s ] += ( ( ov.e_raw[ L ][ ieta ][ iphi ] - ov.e_set[ s ][ L ][ ieta ][ iphi ] )
                                              - ( da.e_raw[ L ][ ieta ][ iphi ] - da.e_set[ s ][ L ][ ieta ][ iphi ] ) ) * inv_cosh;
                            }
                        }
                    }
                }
                for ( int s = 0; s < k_nsets; ++s )
                {
                    h2_probe[ s ][ iR ][ c ] -> Fill( pt, sum[ s ] - probe );
                    h2_ddata[ s ][ iR ][ c ] -> Fill( pt, ddata[ s ] );
                    h2_due[ s ][ iR ][ c ] -> Fill( pt, due[ s ] );
                    h2_cov[ s ][ iR ][ c ] -> Fill( ddata[ s ], due[ s ] );
                    p_cov[ s ][ iR ][ c ] -> Fill( pt, ddata[ s ] * due[ s ] );
                    h2c[ 0 ][ s ][ iR ] -> Fill( cent, sum[ s ] - probe );
                    h2c[ 1 ][ s ][ iR ] -> Fill( cent, ddata[ s ] );
                    h2c[ 2 ][ s ][ iR ] -> Fill( cent, due[ s ] );
                    p1c[ 0 ][ s ][ iR ] -> Fill( cent, ddata[ s ] );
                    p1c[ 1 ][ s ][ iR ] -> Fill( cent, due[ s ] );
                    p1c[ 2 ][ s ][ iR ] -> Fill( cent, ddata[ s ] * due[ s ] );
                    p1c[ 3 ][ s ][ iR ] -> Fill( cent, ddata[ s ] * ddata[ s ] );
                }
                p_resp[ iR ][ c ] -> Fill( pt, probe / pt );
            }
        }
    }

    f_out -> Write();
    std::cout << "PPG04Probe_v5 - read " << h_match -> GetBinContent( 1 ) << " overlay events, matched " << h_match -> GetBinContent( 2 )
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
            for ( int s = 0; s < k_nsets; ++s )
            {
                auto * hp = h2_probe[ s ][ iR ][ c ] -> ProjectionY( "h_tmp_p" );
                auto * hd = h2_ddata[ s ][ iR ][ c ] -> ProjectionY( "h_tmp_d" );
                auto * hu = h2_due[ s ][ iR ][ c ] -> ProjectionY( "h_tmp_u" );
                std::cout << Form( "    %-7s delta %+6.3f / %6.3f  delta_data %+6.3f / %6.3f  dUE %+6.3f / %6.3f  cov %+7.3f  random cone %+6.3f / %6.3f",
                                   k_sets[ s ], hp -> GetMean(), hp -> GetRMS(), hd -> GetMean(), hd -> GetRMS(), hu -> GetMean(), hu -> GetRMS(),
                                   h2_cov[ s ][ iR ][ c ] -> GetCovariance(), h_rcref[ s ][ iR ][ c ] -> GetMean(), h_rcref[ s ][ iR ][ c ] -> GetRMS() ) << std::endl;
                const double var = h2_cov[ s ][ iR ][ c ] -> GetRMS( 1 ) * h2_cov[ s ][ iR ][ c ] -> GetRMS( 1 );
                std::cout << Form( "SLOPE %s R 0.%d c%d n %.0f dUE %+.4f / %.4f slope %+.4f", k_sets[ s ],
                                   static_cast< int >( std::lround( k_radii[ iR ] * 10 ) ), c, hp -> GetEntries(), hu -> GetMean(), hu -> GetRMS(),
                                   var > 0 ? h2_cov[ s ][ iR ][ c ] -> GetCovariance() / var : 0.0 ) << std::endl;
                delete hp;
                delete hd;
                delete hu;
            }
        }
    }
    f_out -> Close();
    std::cout << "Wrote " << outfile << std::endl;
    return 0;
}

#endif
