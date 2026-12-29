#ifndef _PPG04TRUTHKAPPA_C_
#define _PPG04TRUTHKAPPA_C_

// PPG04TruthKappa.C -- particle-level slope of the cone variance in HIJING, 2026-12-28.
// Question: the measured cone variance follows sigma^2 = s^2 + kappa <E_T^cone> ( plot_rc_var_mu.C ). For
// independent particles kappa = <e^2> / <e> of the single-particle E_T spectrum. This program gives, from the
// HIJING final state alone ( no detector ), both numbers: the spectrum value and the slope of truth random cones,
// so that their ratio is the effect of particle correlations ( decays, minijets ) without any detector effect.
//
// Input:  G4Hits files ( or a list ); only DST#PHHepMCGenEventMap is read ( as in PPG04TruthSumEt.C ).
// Output: histograms against the impact parameter b ( 0.5 fm bins ), particles with |eta| < 1.1, status 1,
//         no neutrinos, E_T = E / cosh( eta ), categories all / charged / photons ( suffix _all, _ch, _ph ):
//         h_n_<cat>, h_e_<cat>, h_e2_<cat>   number of particles, sum e, sum e^2 ( kappa_indep = e2 / e )
//         p_cone_<cat>_r0X      profile ( option S ) of the cone E_T: mean and RMS
//         p_delta_<cat>_r0X     the same after subtraction of the event density, cone - A rho, with
//                               rho = sum E_T( |eta| < 1.1 ) / ( 2 pi 2.2 ) of the category, A = pi R^2
//         h_events
//         10 cones per event, axis flat in phi and in |eta| < 1.1 - R, R = 0.2, 0.4, 0.6.
// Built standalone as PPG04TruthSumEt.C:
//   g++ -O2 -std=c++17 -o ppg04kappa PPG04TruthKappa.C -I$OFFLINE_MAIN/include $( root-config --cflags --libs )
//       -L$OFFLINE_MAIN/lib -lphhepmc_io -lffaobjects -lHepMC
//   ./ppg04kappa g4hits.list kappa.root [max events]

#include <phhepmc/PHHepMCGenEvent.h>
#include <phhepmc/PHHepMCGenEventMap.h>

#include <HepMC/GenEvent.h>
#include <HepMC/HeavyIon.h>

#include <TFile.h>
#include <TMath.h>
#include <TH1D.h>
#include <TProfile.h>
#include <TRandom3.h>
#include <TTree.h>

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>

namespace PPG04TK
{
    const int k_ncat = 3;
    const char * const k_cat[ k_ncat ] = { "all", "ch", "ph" };
    const int k_nr = 3;
    const int k_radius[ k_nr ] = { 2, 4, 6 };
    const double k_eta_max = 1.1;
    const int k_ncones = 10;

    // charged final-state particles of HIJING: e, mu, pi, K, p and the charged hyperons
    inline bool IsCharged( const int pdg )
    {
        return pdg == 11 || pdg == 13 || pdg == 211 || pdg == 321 || pdg == 2212 || pdg == 3112 || pdg == 3222
               || pdg == 3312 || pdg == 3334;
    }
}  // namespace PPG04TK

int PPG04TruthKappa( const std::string & infile  = "g4hits.list",
                     const std::string & outfile = "ppg04kappa.root",
                     const Long64_t max_events   = -1 )
{
    using namespace PPG04TK;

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
        std::cout << "PPG04TruthKappa - no input files in " << infile << std::endl;
        return 1;
    }

    auto * fout = TFile::Open( ( outfile + ".tmp" ).c_str(), "RECREATE" );
    if ( !fout || fout -> IsZombie() )
    {
        std::cout << "PPG04TruthKappa - cannot write " << outfile << std::endl;
        return 1;
    }
    const int nb = 40;
    const double b_max = 20;
    auto * h_events = new TH1D( "h_events", ";b [fm];Events", nb, 0, b_max );
    TH1D * h_n[ k_ncat ];
    TH1D * h_e[ k_ncat ];
    TH1D * h_e2[ k_ncat ];
    TProfile * p_cone[ k_ncat ][ k_nr ];
    TProfile * p_delta[ k_ncat ][ k_nr ];
    for ( int c = 0; c < k_ncat; ++c )
    {
        h_n[ c ] = new TH1D( Form( "h_n_%s", k_cat[ c ] ), ";b [fm];Particles", nb, 0, b_max );
        h_e[ c ] = new TH1D( Form( "h_e_%s", k_cat[ c ] ), ";b [fm];Sum e [GeV]", nb, 0, b_max );
        h_e2[ c ] = new TH1D( Form( "h_e2_%s", k_cat[ c ] ), ";b [fm];Sum e^{2} [GeV^{2}]", nb, 0, b_max );
        for ( int r = 0; r < k_nr; ++r )
        {
            p_cone[ c ][ r ] = new TProfile( Form( "p_cone_%s_r%02d", k_cat[ c ], k_radius[ r ] ), ";b [fm];Cone E_{T} [GeV]", nb, 0, b_max, "S" );
            p_delta[ c ][ r ] = new TProfile( Form( "p_delta_%s_r%02d", k_cat[ c ], k_radius[ r ] ), ";b [fm];#delta E_{T} [GeV]", nb, 0, b_max, "S" );
        }
    }
    TRandom3 rng( 4357 );

    Long64_t n_total = 0;
    std::vector< float > v_eta;
    std::vector< float > v_phi;
    std::vector< float > v_et;
    std::vector< int > v_cat;
    for ( const auto & name : files )
    {
        if ( max_events > 0 && n_total >= max_events ) { break; }
        auto * fin = TFile::Open( name.c_str() );
        if ( !fin || fin -> IsZombie() )
        {
            std::cout << "PPG04TruthKappa - cannot open " << name << std::endl;
            return 1;
        }
        auto * T = dynamic_cast< TTree * >( fin -> Get( "T" ) );
        if ( !T || !T -> GetBranch( "DST#PHHepMCGenEventMap" ) )
        {
            std::cout << "PPG04TruthKappa - no HepMC map in " << name << std::endl;
            return 1;
        }
        PHHepMCGenEventMap * genmap = nullptr;
        T -> SetBranchStatus( "*", 0 );
        T -> SetBranchStatus( "DST#PHHepMCGenEventMap*", 1 );
        T -> SetBranchAddress( "DST#PHHepMCGenEventMap", &genmap );
        for ( Long64_t i = 0; i < T -> GetEntries(); ++i )
        {
            if ( max_events > 0 && n_total >= max_events ) { break; }
            T -> GetEntry( i );
            if ( !genmap || genmap -> size() == 0 ) { continue; }
            const PHHepMCGenEvent * hijing = nullptr;
            for ( auto it = genmap -> begin(); it != genmap -> end(); ++it )
            {
                const int id = it -> second -> get_embedding_id();
                if ( id >= 0 && ( !hijing || id < hijing -> get_embedding_id() ) ) { hijing = it -> second; }
            }
            if ( !hijing || !hijing -> getEvent() || !hijing -> getEvent() -> heavy_ion() ) { continue; }
            const auto * event = hijing -> getEvent();
            const double b = event -> heavy_ion() -> impact_parameter();
            v_eta.clear();
            v_phi.clear();
            v_et.clear();
            v_cat.clear();
            double sum[ k_ncat ] = { 0, 0, 0 };
            for ( auto it = event -> particles_begin(); it != event -> particles_end(); ++it )
            {
                const auto * particle = *it;
                if ( particle -> status() != 1 ) { continue; }
                const int pdg = std::abs( particle -> pdg_id() );
                if ( pdg == 12 || pdg == 14 || pdg == 16 ) { continue; }
                const auto & p = particle -> momentum();
                if ( p.perp() <= 0 ) { continue; }
                const double eta = p.pseudoRapidity();
                if ( std::abs( eta ) >= k_eta_max ) { continue; }
                const double et = p.e() / std::cosh( eta );
                const int cat = IsCharged( pdg ) ? 1 : ( pdg == 22 ? 2 : 0 );
                v_eta.push_back( eta );
                v_phi.push_back( p.phi() );
                v_et.push_back( et );
                v_cat.push_back( cat );
                for ( int c = 0; c < k_ncat; ++c )
                {
                    if ( c != 0 && c != cat ) { continue; }
                    h_n[ c ] -> Fill( b );
                    h_e[ c ] -> Fill( b, et );
                    h_e2[ c ] -> Fill( b, et * et );
                    sum[ c ] += et;
                }
            }
            h_events -> Fill( b );
            for ( int r = 0; r < k_nr; ++r )
            {
                const double R = 0.1 * k_radius[ r ];
                const double area_fraction = TMath::Pi() * R * R / ( 2 * TMath::Pi() * 2 * k_eta_max );
                for ( int n = 0; n < k_ncones; ++n )
                {
                    const double eta0 = rng.Uniform( -( k_eta_max - R ), k_eta_max - R );
                    const double phi0 = rng.Uniform( -TMath::Pi(), TMath::Pi() );
                    double cone[ k_ncat ] = { 0, 0, 0 };
                    for ( unsigned int j = 0; j < v_et.size(); ++j )
                    {
                        const double deta = v_eta[ j ] - eta0;
                        if ( std::abs( deta ) > R ) { continue; }
                        double dphi = v_phi[ j ] - phi0;
                        if ( dphi > TMath::Pi() ) { dphi -= 2 * TMath::Pi(); }
                        if ( dphi < -TMath::Pi() ) { dphi += 2 * TMath::Pi(); }
                        if ( deta * deta + dphi * dphi > R * R ) { continue; }
                        cone[ 0 ] += v_et[ j ];
                        if ( v_cat[ j ] > 0 ) { cone[ v_cat[ j ] ] += v_et[ j ]; }
                    }
                    for ( int c = 0; c < k_ncat; ++c )
                    {
                        p_cone[ c ][ r ] -> Fill( b, cone[ c ] );
                        p_delta[ c ][ r ] -> Fill( b, cone[ c ] - area_fraction * sum[ c ] );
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
        std::cout << "PPG04TruthKappa - cannot rename the output to " << outfile << std::endl;
        return 1;
    }
    std::cout << "PPG04TruthKappa - OK " << files.size() << " files, " << n_total << " events. Wrote " << outfile << std::endl;
    return 0;
}

#ifndef __CLING__
int main( int argc, char ** argv )
{
    if ( argc < 3 )
    {
        std::cout << "Usage: ppg04kappa <file or list> <output> [max events]" << std::endl;
        return 1;
    }
    return PPG04TruthKappa( argv[ 1 ], argv[ 2 ], argc > 3 ? std::atoll( argv[ 3 ] ) : -1 );
}
#endif

#endif  // _PPG04TRUTHKAPPA_C_
