#ifndef _PPG04SHOWERKAPPA_C_
#define _PPG04SHOWERKAPPA_C_

// PPG04ShowerKappa.C -- from the particle-level slope of the cone variance to the detector-level one, 2026-12-29.
// Question: the measured slope kappa of sigma^2 = s^2 + kappa <E_T^cone> is 0.63-0.78 of the particle-level slope
// ( PPG04TruthKappa_v2.C ) while the mean response is 0.88. This program follows the same HIJING events through
// GEANT, in four levels that use the same cone axes:
//   pt   truth primaries at their truth direction, E_T = E / cosh( eta )           ( particle level )
//   dep  each primary's calorimeter light yield, per layer, at its truth direction  ( response and its fluctuation )
//   pos  the same deposit at the light-yield-weighted position of its hits, per layer ( + bending, shower position )
//   tow  all hits ( also those of no primary shower ) in a 24 x 64 tower grid per layer, cone = towers with the
//        center inside R                                                           ( + shower sharing, tower size )
// Layers: EMCal, IHCal, OHCal ( G4HIT_CEMC, G4HIT_HCALIN, G4HIT_HCALOUT ), light yield of the hit ( energy deposit
// if the light yield is not set ), hits with t < 60 ns ( assumption: the tower simulation integrates a window of
// this order ). The layer scales are NOT set here: first moments and all layer-pair second moments are stored, so
// that the fit macro can combine the layers with scales fixed from mean energies only. No noise, no zero
// suppression, no tile tilt, towers and deposits projective to the origin, |z_vtx| < 10 cm.
//
// Input:  G4Hits files ( or a list ): DST#PHHepMCGenEventMap ( b ), DST#G4TruthInfo, the three G4HIT containers.
// Output: against the impact parameter b ( 0.5 fm bins ), 10 cones per event, |eta_axis| < 1.1 - R, R = 0.2, 0.4, 0.6:
//   p_raw_<lvl>_r0X_<a>, p_raw_<lvl>_r0X_<a><b>   mean of the cone sum of layer a and of the product of layers a, b
//   p_del_<lvl>_r0X_<a>, p_del_<lvl>_r0X_<a><b>   the same after subtraction of the event average ( area fraction
//                                                 x event sum; towers: number of towers x mean tower )
//   ( lvl pt has one component, a = b = 0 ); layers 0 EMCal, 1 IHCal, 2 OHCal )
//   h_n, h_se, h_se2             primaries with |eta| < 1.1: number, sum e_T, sum e_T^2
//   h_sd_<a>, h_sdd_<a><b>       sum over these primaries of the deposit ( x 1 / cosh eta ) and of products
//   h_tow_<a>, h_lost_<a>        light yield in the grid: all hits, and hits of no primary shower
//   p_resp_<cls>_<a>, p_resp2_<cls>_<a><b>, p_zero_<cls>   deposit, products and the fraction without any deposit
//                                against the truth energy, classes ch ( charged hadrons ), em ( e, gamma ), pi0, nh
// Built standalone ( cling fails on the HepMC2 / HepMC3 dictionary clash ):
//   g++ -O2 -std=c++17 -w -o showerkappa PPG04ShowerKappa.C -I$OFFLINE_MAIN/include $( root-config --cflags --libs )
//       -L$OFFLINE_MAIN/lib -lphhepmc_io -lffaobjects -lHepMC -lphg4hit
//   ./showerkappa g4hits.list out.root [max events] [seed]

#include <g4main/PHG4Hit.h>
#include <g4main/PHG4HitContainer.h>
#include <g4main/PHG4Particle.h>
#include <g4main/PHG4Shower.h>
#include <g4main/PHG4TruthInfoContainer.h>
#include <g4main/PHG4VtxPoint.h>

#include <phhepmc/PHHepMCGenEvent.h>
#include <phhepmc/PHHepMCGenEventMap.h>

#include <HepMC/GenEvent.h>
#include <HepMC/HeavyIon.h>

#include <TFile.h>
#include <TH1D.h>
#include <TMath.h>
#include <TProfile.h>
#include <TRandom3.h>
#include <TTree.h>

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <map>
#include <string>
#include <vector>

namespace PPG04SK
{
    const int k_nl = 3;
    const char * const k_branch[ k_nl ] = { "DST#CEMC#G4HIT_CEMC", "DST#HCALIN#G4HIT_HCALIN", "DST#HCALOUT#G4HIT_HCALOUT" };
    const int k_nr = 3;
    const int k_radius[ k_nr ] = { 2, 4, 6 };
    const double k_eta_max = 1.1;
    const int k_neta = 24;
    const int k_nphi = 64;
    const int k_ncones = 10;
    const double k_tmax = 60;
    const int k_nlvl = 4;
    const char * const k_lvl[ k_nlvl ] = { "pt", "dep", "pos", "tow" };
    const int k_ncls = 4;
    const char * const k_cls[ k_ncls ] = { "ch", "em", "pi0", "nh" };

    inline int Class( const int pid )
    {
        const int pdg = std::abs( pid );
        if ( pdg == 11 || pdg == 22 ) { return 1; }
        if ( pdg == 111 ) { return 2; }
        if ( pdg == 13 || pdg == 211 || pdg == 321 || pdg == 2212 || pdg == 3112 || pdg == 3222 || pdg == 3312 || pdg == 3334 ) { return 0; }
        return 3;
    }

    inline double DeltaPhi( double dphi )
    {
        while ( dphi > TMath::Pi() ) { dphi -= 2 * TMath::Pi(); }
        while ( dphi < -TMath::Pi() ) { dphi += 2 * TMath::Pi(); }
        return dphi;
    }

    struct Point
    {
        float eta;
        float phi;
        float v[ k_nl ];
    };
}  // namespace PPG04SK

int PPG04ShowerKappa( const std::string & infile  = "g4hits.list",
                      const std::string & outfile = "showerkappa.root",
                      const Long64_t max_events   = -1,
                      const int seed              = 4357 )
{
    using namespace PPG04SK;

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
        std::cout << "PPG04ShowerKappa - no input files in " << infile << std::endl;
        return 1;
    }

    auto * fout = TFile::Open( ( outfile + ".tmp" ).c_str(), "RECREATE" );
    if ( !fout || fout -> IsZombie() )
    {
        std::cout << "PPG04ShowerKappa - cannot write " << outfile << std::endl;
        return 1;
    }
    const int nb = 40;
    const double b_max = 20;
    auto * h_events = new TH1D( "h_events", ";b [fm];Events", nb, 0, b_max );
    auto * h_n = new TH1D( "h_n", ";b [fm];Primaries", nb, 0, b_max );
    auto * h_se = new TH1D( "h_se", ";b [fm];Sum e_{T} [GeV]", nb, 0, b_max );
    auto * h_se2 = new TH1D( "h_se2", ";b [fm];Sum e_{T}^{2} [GeV^{2}]", nb, 0, b_max );
    TH1D * h_sd[ k_nl ];
    TH1D * h_sdd[ k_nl ][ k_nl ];
    TH1D * h_tow[ k_nl ];
    TH1D * h_lost[ k_nl ];
    // [ level ][ radius ][ a ][ b ]: first moments on [ a ][ a ] of the "1" arrays
    TProfile * p_raw1[ k_nlvl ][ k_nr ][ k_nl ];
    TProfile * p_del1[ k_nlvl ][ k_nr ][ k_nl ];
    TProfile * p_raw2[ k_nlvl ][ k_nr ][ k_nl ][ k_nl ];
    TProfile * p_del2[ k_nlvl ][ k_nr ][ k_nl ][ k_nl ];
    for ( int a = 0; a < k_nl; ++a )
    {
        h_sd[ a ] = new TH1D( Form( "h_sd_%d", a ), ";b [fm];Sum d_{T}", nb, 0, b_max );
        h_tow[ a ] = new TH1D( Form( "h_tow_%d", a ), ";b [fm];Sum tower light yield", nb, 0, b_max );
        h_lost[ a ] = new TH1D( Form( "h_lost_%d", a ), ";b [fm];Light yield of no primary shower", nb, 0, b_max );
        for ( int c = a; c < k_nl; ++c )
        {
            h_sdd[ a ][ c ] = new TH1D( Form( "h_sdd_%d%d", a, c ), ";b [fm];Sum d_{T} d_{T}", nb, 0, b_max );
        }
    }
    for ( int l = 0; l < k_nlvl; ++l )
    {
        const int nc = ( l == 0 ) ? 1 : k_nl;
        for ( int r = 0; r < k_nr; ++r )
        {
            for ( int a = 0; a < nc; ++a )
            {
                p_raw1[ l ][ r ][ a ] = new TProfile( Form( "p_raw_%s_r%02d_%d", k_lvl[ l ], k_radius[ r ], a ), ";b [fm];Cone sum", nb, 0, b_max );
                p_del1[ l ][ r ][ a ] = new TProfile( Form( "p_del_%s_r%02d_%d", k_lvl[ l ], k_radius[ r ], a ), ";b [fm];#delta", nb, 0, b_max );
                for ( int c = a; c < nc; ++c )
                {
                    p_raw2[ l ][ r ][ a ][ c ] = new TProfile( Form( "p_raw_%s_r%02d_%d%d", k_lvl[ l ], k_radius[ r ], a, c ), ";b [fm];Cone sum product", nb, 0, b_max );
                    p_del2[ l ][ r ][ a ][ c ] = new TProfile( Form( "p_del_%s_r%02d_%d%d", k_lvl[ l ], k_radius[ r ], a, c ), ";b [fm];#delta product", nb, 0, b_max );
                }
            }
        }
    }
    // response against the truth energy: 40 logarithmic bins from 0.05 to 50 GeV
    const int ne = 40;
    double e_edge[ ne + 1 ];
    for ( int i = 0; i <= ne; ++i ) { e_edge[ i ] = 0.05 * std::pow( 1000., double( i ) / ne ); }
    TProfile * p_resp[ k_ncls ][ k_nl ];
    TProfile * p_resp2[ k_ncls ][ k_nl ][ k_nl ];
    TProfile * p_zero[ k_ncls ];
    for ( int c = 0; c < k_ncls; ++c )
    {
        p_zero[ c ] = new TProfile( Form( "p_zero_%s", k_cls[ c ] ), ";E [GeV];Fraction without deposit", ne, e_edge );
        for ( int a = 0; a < k_nl; ++a )
        {
            p_resp[ c ][ a ] = new TProfile( Form( "p_resp_%s_%d", k_cls[ c ], a ), ";E [GeV];Deposit", ne, e_edge );
            for ( int d = a; d < k_nl; ++d )
            {
                p_resp2[ c ][ a ][ d ] = new TProfile( Form( "p_resp2_%s_%d%d", k_cls[ c ], a, d ), ";E [GeV];Deposit product", ne, e_edge );
            }
        }
    }
    TRandom3 rng( seed );

    Long64_t n_total = 0;
    Long64_t n_read = 0;
    std::vector< Point > points[ k_nlvl - 1 ];   // pt, dep, pos
    std::vector< double > tower[ k_nl ];
    for ( int a = 0; a < k_nl; ++a ) { tower[ a ].assign( k_neta * k_nphi, 0. ); }
    for ( const auto & name : files )
    {
        if ( max_events > 0 && n_total >= max_events ) { break; }
        auto * fin = TFile::Open( name.c_str() );
        if ( !fin || fin -> IsZombie() )
        {
            std::cout << "PPG04ShowerKappa - cannot open " << name << std::endl;
            return 1;
        }
        auto * T = dynamic_cast< TTree * >( fin -> Get( "T" ) );
        if ( !T || !T -> GetBranch( "DST#PHHepMCGenEventMap" ) || !T -> GetBranch( "DST#G4TruthInfo" ) )
        {
            std::cout << "PPG04ShowerKappa - no HepMC map or truth info in " << name << std::endl;
            return 1;
        }
        PHHepMCGenEventMap * genmap = nullptr;
        PHG4TruthInfoContainer * truth = nullptr;
        PHG4HitContainer * hits[ k_nl ] = { nullptr, nullptr, nullptr };
        T -> SetBranchStatus( "*", 0 );
        T -> SetBranchStatus( "DST#PHHepMCGenEventMap*", 1 );
        T -> SetBranchAddress( "DST#PHHepMCGenEventMap", &genmap );
        T -> SetBranchStatus( "DST#G4TruthInfo*", 1 );
        T -> SetBranchAddress( "DST#G4TruthInfo", &truth );
        for ( int a = 0; a < k_nl; ++a )
        {
            if ( !T -> GetBranch( k_branch[ a ] ) )
            {
                std::cout << "PPG04ShowerKappa - no branch " << k_branch[ a ] << " in " << name << std::endl;
                return 1;
            }
            T -> SetBranchStatus( ( std::string( k_branch[ a ] ) + "*" ).c_str(), 1 );
            T -> SetBranchAddress( k_branch[ a ], &hits[ a ] );
        }
        for ( Long64_t i = 0; i < T -> GetEntries(); ++i )
        {
            if ( max_events > 0 && n_total >= max_events ) { break; }
            T -> GetEntry( i );
            ++n_read;
            if ( !genmap || genmap -> size() == 0 || !truth ) { continue; }
            const PHHepMCGenEvent * hijing = nullptr;
            for ( auto it = genmap -> begin(); it != genmap -> end(); ++it )
            {
                const int id = it -> second -> get_embedding_id();
                if ( id >= 0 && ( !hijing || id < hijing -> get_embedding_id() ) ) { hijing = it -> second; }
            }
            if ( !hijing || !hijing -> getEvent() || !hijing -> getEvent() -> heavy_ion() ) { continue; }
            const double b = hijing -> getEvent() -> heavy_ion() -> impact_parameter();
            const auto * vertex = truth -> GetVtx( truth -> GetPrimaryVertexIndex() );
            if ( !vertex || std::abs( vertex -> get_z() ) > 10 ) { continue; }

            // primaries
            std::map< int, int > index_of_track;
            std::vector< double > p_eta;
            std::vector< double > p_phi;
            std::vector< double > p_e;
            std::vector< int > p_cls;
            const auto prange = truth -> GetPrimaryParticleRange();
            for ( auto it = prange.first; it != prange.second; ++it )
            {
                const auto * particle = it -> second;
                const int pdg = std::abs( particle -> get_pid() );
                if ( pdg == 12 || pdg == 14 || pdg == 16 ) { continue; }
                const double px = particle -> get_px();
                const double py = particle -> get_py();
                const double pz = particle -> get_pz();
                const double pt = std::sqrt( px * px + py * py );
                if ( pt <= 0 ) { continue; }
                index_of_track[ particle -> get_track_id() ] = p_e.size();
                p_eta.push_back( std::asinh( pz / pt ) );
                p_phi.push_back( std::atan2( py, px ) );
                p_e.push_back( particle -> get_e() );
                p_cls.push_back( Class( pdg ) );
            }
            const int np = p_e.size();
            std::map< int, int > index_of_shower;
            const auto srange = truth -> GetPrimaryShowerRange();
            for ( auto it = srange.first; it != srange.second; ++it )
            {
                const auto found = index_of_track.find( it -> second -> get_parent_particle_id() );
                if ( found != index_of_track.end() ) { index_of_shower[ it -> second -> get_id() ] = found -> second; }
            }

            // hits: per primary and per tower
            std::vector< double > dep[ k_nl ];
            std::vector< double > sx[ k_nl ];
            std::vector< double > sy[ k_nl ];
            std::vector< double > sz[ k_nl ];
            double lost[ k_nl ] = { 0, 0, 0 };
            double total[ k_nl ] = { 0, 0, 0 };
            for ( int a = 0; a < k_nl; ++a )
            {
                dep[ a ].assign( np, 0. );
                sx[ a ].assign( np, 0. );
                sy[ a ].assign( np, 0. );
                sz[ a ].assign( np, 0. );
                std::fill( tower[ a ].begin(), tower[ a ].end(), 0. );
                if ( !hits[ a ] ) { continue; }
                const auto hrange = hits[ a ] -> getHits();
                for ( auto it = hrange.first; it != hrange.second; ++it )
                {
                    const auto * hit = it -> second;
                    if ( hit -> get_avg_t() > k_tmax ) { continue; }
                    double ly = hit -> get_light_yield();
                    if ( !std::isfinite( ly ) ) { ly = hit -> get_edep(); }
                    if ( !std::isfinite( ly ) || ly <= 0 ) { continue; }
                    const double x = hit -> get_avg_x();
                    const double y = hit -> get_avg_y();
                    const double z = hit -> get_avg_z();
                    const double rho = std::sqrt( x * x + y * y );
                    if ( rho <= 0 ) { continue; }
                    const double eta = std::asinh( z / rho );
                    const auto found = index_of_shower.find( hit -> get_shower_id() );
                    if ( found != index_of_shower.end() )
                    {
                        const int j = found -> second;
                        dep[ a ][ j ] += ly;
                        sx[ a ][ j ] += ly * x;
                        sy[ a ][ j ] += ly * y;
                        sz[ a ][ j ] += ly * z;
                    }
                    if ( std::abs( eta ) >= k_eta_max ) { continue; }
                    const double phi = std::atan2( y, x );
                    const int ieta = std::min( k_neta - 1, int( ( eta + k_eta_max ) / ( 2 * k_eta_max ) * k_neta ) );
                    const int iphi = std::min( k_nphi - 1, int( ( phi + TMath::Pi() ) / ( 2 * TMath::Pi() ) * k_nphi ) );
                    const double eta_c = -k_eta_max + ( ieta + 0.5 ) * 2 * k_eta_max / k_neta;
                    tower[ a ][ ieta * k_nphi + iphi ] += ly / std::cosh( eta_c );
                    total[ a ] += ly / std::cosh( eta_c );
                    if ( found == index_of_shower.end() ) { lost[ a ] += ly / std::cosh( eta_c ); }
                }
                h_tow[ a ] -> Fill( b, total[ a ] );
                h_lost[ a ] -> Fill( b, lost[ a ] );
            }

            // points of the three particle levels and the single-particle sums
            for ( auto & v : points ) { v.clear(); }
            double sum[ k_nlvl ][ k_nl ] = { { 0 } };
            for ( int j = 0; j < np; ++j )
            {
                const bool in = std::abs( p_eta[ j ] ) < k_eta_max;
                const double inv = 1. / std::cosh( p_eta[ j ] );
                if ( in )
                {
                    const double et = p_e[ j ] * inv;
                    h_n -> Fill( b );
                    h_se -> Fill( b, et );
                    h_se2 -> Fill( b, et * et );
                    points[ 0 ].push_back( { float( p_eta[ j ] ), float( p_phi[ j ] ), { float( et ), 0, 0 } } );
                    sum[ 0 ][ 0 ] += et;
                    const int c = p_cls[ j ];
                    p_zero[ c ] -> Fill( p_e[ j ], ( dep[ 0 ][ j ] + dep[ 1 ][ j ] + dep[ 2 ][ j ] ) > 0 ? 0. : 1. );
                    for ( int a = 0; a < k_nl; ++a )
                    {
                        p_resp[ c ][ a ] -> Fill( p_e[ j ], dep[ a ][ j ] );
                        h_sd[ a ] -> Fill( b, dep[ a ][ j ] * inv );
                        for ( int d = a; d < k_nl; ++d )
                        {
                            p_resp2[ c ][ a ][ d ] -> Fill( p_e[ j ], dep[ a ][ j ] * dep[ d ][ j ] );
                            h_sdd[ a ][ d ] -> Fill( b, dep[ a ][ j ] * dep[ d ][ j ] * inv * inv );
                        }
                    }
                    if ( dep[ 0 ][ j ] + dep[ 1 ][ j ] + dep[ 2 ][ j ] > 0 )
                    {
                        points[ 1 ].push_back( { float( p_eta[ j ] ), float( p_phi[ j ] ), { float( dep[ 0 ][ j ] * inv ), float( dep[ 1 ][ j ] * inv ), float( dep[ 2 ][ j ] * inv ) } } );
                        for ( int a = 0; a < k_nl; ++a ) { sum[ 1 ][ a ] += dep[ a ][ j ] * inv; }
                    }
                }
                // position level: one point per layer, also for primaries from outside the acceptance
                for ( int a = 0; a < k_nl; ++a )
                {
                    if ( dep[ a ][ j ] <= 0 ) { continue; }
                    const double rho = std::sqrt( sx[ a ][ j ] * sx[ a ][ j ] + sy[ a ][ j ] * sy[ a ][ j ] );
                    if ( rho <= 0 ) { continue; }
                    const double eta = std::asinh( sz[ a ][ j ] / rho );
                    if ( std::abs( eta ) >= k_eta_max ) { continue; }
                    Point point = { float( eta ), float( std::atan2( sy[ a ][ j ], sx[ a ][ j ] ) ), { 0, 0, 0 } };
                    point.v[ a ] = dep[ a ][ j ] / std::cosh( eta );
                    points[ 2 ].push_back( point );
                    sum[ 2 ][ a ] += point.v[ a ];
                }
            }
            for ( int a = 0; a < k_nl; ++a ) { sum[ 3 ][ a ] = total[ a ]; }
            h_events -> Fill( b );

            for ( int r = 0; r < k_nr; ++r )
            {
                const double R = 0.1 * k_radius[ r ];
                const double area_fraction = TMath::Pi() * R * R / ( 2 * TMath::Pi() * 2 * k_eta_max );
                for ( int n = 0; n < k_ncones; ++n )
                {
                    const double eta0 = rng.Uniform( -( k_eta_max - R ), k_eta_max - R );
                    const double phi0 = rng.Uniform( -TMath::Pi(), TMath::Pi() );
                    double cone[ k_nlvl ][ k_nl ] = { { 0 } };
                    double sub[ k_nlvl ][ k_nl ] = { { 0 } };
                    for ( int l = 0; l < k_nlvl - 1; ++l )
                    {
                        for ( const auto & point : points[ l ] )
                        {
                            const double deta = point.eta - eta0;
                            if ( std::abs( deta ) > R ) { continue; }
                            const double dphi = DeltaPhi( point.phi - phi0 );
                            if ( deta * deta + dphi * dphi > R * R ) { continue; }
                            for ( int a = 0; a < k_nl; ++a ) { cone[ l ][ a ] += point.v[ a ]; }
                        }
                        for ( int a = 0; a < k_nl; ++a ) { sub[ l ][ a ] = area_fraction * sum[ l ][ a ]; }
                    }
                    int ntow = 0;
                    for ( int ieta = 0; ieta < k_neta; ++ieta )
                    {
                        const double deta = -k_eta_max + ( ieta + 0.5 ) * 2 * k_eta_max / k_neta - eta0;
                        if ( std::abs( deta ) > R ) { continue; }
                        for ( int iphi = 0; iphi < k_nphi; ++iphi )
                        {
                            const double dphi = DeltaPhi( -TMath::Pi() + ( iphi + 0.5 ) * 2 * TMath::Pi() / k_nphi - phi0 );
                            if ( deta * deta + dphi * dphi > R * R ) { continue; }
                            ++ntow;
                            for ( int a = 0; a < k_nl; ++a ) { cone[ 3 ][ a ] += tower[ a ][ ieta * k_nphi + iphi ]; }
                        }
                    }
                    for ( int a = 0; a < k_nl; ++a ) { sub[ 3 ][ a ] = ntow * sum[ 3 ][ a ] / ( k_neta * k_nphi ); }
                    for ( int l = 0; l < k_nlvl; ++l )
                    {
                        const int nc = ( l == 0 ) ? 1 : k_nl;
                        for ( int a = 0; a < nc; ++a )
                        {
                            const double da = cone[ l ][ a ] - sub[ l ][ a ];
                            p_raw1[ l ][ r ][ a ] -> Fill( b, cone[ l ][ a ] );
                            p_del1[ l ][ r ][ a ] -> Fill( b, da );
                            for ( int c = a; c < nc; ++c )
                            {
                                p_raw2[ l ][ r ][ a ][ c ] -> Fill( b, cone[ l ][ a ] * cone[ l ][ c ] );
                                p_del2[ l ][ r ][ a ][ c ] -> Fill( b, da * ( cone[ l ][ c ] - sub[ l ][ c ] ) );
                            }
                        }
                    }
                }
            }
            ++n_total;
        }
        fin -> Close();
    }

    fout -> cd();
    fout -> Write();
    fout -> Close();
    if ( std::rename( ( outfile + ".tmp" ).c_str(), outfile.c_str() ) != 0 )
    {
        std::cout << "PPG04ShowerKappa - cannot rename the output to " << outfile << std::endl;
        return 1;
    }
    std::cout << "PPG04ShowerKappa - events read " << n_read << ", used " << n_total << std::endl;
    std::cout << "PPG04ShowerKappa - OK " << outfile << std::endl;
    return 0;
}

int main( int argc, char ** argv )
{
    if ( argc < 3 )
    {
        std::cout << "Usage: showerkappa <g4hits file or list> <out.root> [max events] [seed]" << std::endl;
        return 1;
    }
    return PPG04ShowerKappa( argv[ 1 ], argv[ 2 ], argc > 3 ? std::atoll( argv[ 3 ] ) : -1, argc > 4 ? std::atoi( argv[ 4 ] ) : 4357 );
}

#endif
