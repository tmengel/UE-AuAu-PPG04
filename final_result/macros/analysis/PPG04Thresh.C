// PPG04Thresh.C
// Minimum tower E_T threshold study for the random cones: does a threshold turn the fixed number of
// towers in a cone into a fluctuating number of "sources", so that the Poisson form
// sqrt( <N> ( sigma^2 + mu^2 ) ) describes the cone width?
// Input: one ppg04 tree file or a text list of them. Output: profiles ( option S: mean and RMS ) against
// centrality in 1 % bins, |z| < 60 cm, raw tower set, per threshold index t and radius:
//   p_sum_t<t>_r0X    cone sum E_T of good towers with E_T > threshold
//   p_n_t<t>_r0X      number of those towers in the cone
//   p_shsum_, p_shn_  the same for a cone of the same number of good towers per layer drawn at random
//                     positions in the event ( no spatial correlation left )
//   p_tow_t<t>        E_T of all good towers above threshold ( mu and sigma of one source )
//   p_occ_t<t>        fraction of good towers above threshold
//   h_thresholds      the threshold values [GeV]; index 0 is "no threshold"
// Widths must be evaluated in the 1 % bins and averaged: the mean of the unsubtracted sum moves with centrality.
// Run compiled: root -l -b -q 'PPG04Thresh.C+("in.root","out.root",6000)'

#ifndef _PPG04THRESH_C_
#define _PPG04THRESH_C_

#include <TChain.h>
#include <TFile.h>
#include <TH1.h>
#include <TProfile.h>
#include <TRandom3.h>
#include <TString.h>
#include <TTree.h>

#include <cmath>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>

namespace PPG04Thr
{
    constexpr int k_nlayers { 3 };
    constexpr int k_neta { 24 };
    constexpr int k_nphi { 64 };
    constexpr int k_nradii { 5 };
    constexpr int k_nthr { 9 };
    const float k_radii[ k_nradii ] = { 0.2, 0.3, 0.4, 0.5, 0.6 };
    const float k_thr[ k_nthr ] = { -1e9, 0.0, 0.05, 0.1, 0.2, 0.3, 0.5, 0.75, 1.0 };
    const std::string k_layers[ k_nlayers ] = { "em", "ih", "oh" };

    inline float dphi_wrap( const float a, const float b )
    {
        float d = a - b;
        while ( d > M_PI ) { d -= 2 * M_PI; }
        while ( d < -M_PI ) { d += 2 * M_PI; }
        return d;
    }
}  // namespace PPG04Thr

int PPG04Thresh( const std::string & infile = "ppg04tree.root",
                 const std::string & outfile = "ppg04thresh.root",
                 const Long64_t max_events = -1 )
{
    using namespace PPG04Thr;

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
        std::cout << "PPG04Thresh - no input files in " << infile << std::endl;
        return 1;
    }
    auto * f0 = TFile::Open( files[ 0 ].c_str() );
    if ( !f0 || f0 -> IsZombie() )
    {
        std::cout << "PPG04Thresh - cannot open " << files[ 0 ] << std::endl;
        return 1;
    }
    auto * geom = dynamic_cast< TTree * >( f0 -> Get( "geom" ) );
    if ( !geom || geom -> GetEntries() != k_nlayers * k_neta * k_nphi )
    {
        std::cout << "PPG04Thresh - no usable geom tree in " << files[ 0 ] << std::endl;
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

    int run = 0;
    int evtseq = 0;
    int cent_bin = -99;
    float zvtx = -999;
    float rc_phi = 0;
    float rc_eta[ k_nradii ];
    int rc_valid[ k_nradii ];
    static UChar_t tower_good[ k_nlayers ][ k_neta ][ k_nphi ];
    static float tower_e[ k_nlayers ][ k_neta ][ k_nphi ];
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
    enable( "rc_phi", &rc_phi );
    enable( "rc_eta", rc_eta );
    enable( "rc_valid", rc_valid );
    enable( "tower_good", tower_good );
    enable( "tower_e_raw", tower_e );

    auto * fout = TFile::Open( outfile.c_str(), "RECREATE" );
    if ( !fout || fout -> IsZombie() )
    {
        std::cout << "PPG04Thresh - cannot write " << outfile << std::endl;
        return 1;
    }
    auto * h_thresholds = new TH1D( "h_thresholds", ";Threshold index;Tower E_{T} threshold [GeV]", k_nthr, -0.5, k_nthr - 0.5 );
    for ( int t = 0; t < k_nthr; ++t )
    {
        h_thresholds -> SetBinContent( t + 1, k_thr[ t ] );
    }
    auto book = []( const std::string & name, const std::string & ytitle )
    {
        return new TProfile( name.c_str(), ( ";Centrality [%];" + ytitle ).c_str(), 100, 0, 100, "S" );
    };
    TProfile * p_sum[ k_nthr ][ k_nradii ];
    TProfile * p_n[ k_nthr ][ k_nradii ];
    TProfile * p_shsum[ k_nthr ][ k_nradii ];
    TProfile * p_shn[ k_nthr ][ k_nradii ];
    TProfile * p_tow[ k_nthr ];
    TProfile * p_occ[ k_nthr ];
    for ( int t = 0; t < k_nthr; ++t )
    {
        p_tow[ t ] = book( Form( "p_tow_t%d", t ), "Tower E_{T} [GeV]" );
        p_occ[ t ] = book( Form( "p_occ_t%d", t ), "Fraction of towers above threshold" );
        for ( int iR = 0; iR < k_nradii; ++iR )
        {
            const std::string tag = Form( "t%d_r%02d", t, static_cast< int >( std::lround( k_radii[ iR ] * 10 ) ) );
            p_sum[ t ][ iR ] = book( "p_sum_" + tag, "Cone #Sigma E_{T} [GeV]" );
            p_n[ t ][ iR ] = book( "p_n_" + tag, "Towers above threshold in cone" );
            p_shsum[ t ][ iR ] = book( "p_shsum_" + tag, "Shuffled cone #Sigma E_{T} [GeV]" );
            p_shn[ t ][ iR ] = book( "p_shn_" + tag, "Towers above threshold in shuffled cone" );
        }
    }

    static float eta[ k_nlayers ][ k_neta ][ k_nphi ];
    static float et[ k_nlayers ][ k_neta ][ k_nphi ];
    std::vector< int > good_index[ k_nlayers ];
    TRandom3 rng( 1 );
    const Long64_t nentries = ( max_events > 0 ) ? std::min( max_events, T -> GetEntries() ) : T -> GetEntries();
    Long64_t nused = 0;
    for ( Long64_t entry = 0; entry < nentries; ++entry )
    {
        T -> GetEntry( entry );
        if ( cent_bin < 0 || cent_bin > 99 || std::abs( zvtx ) >= 60 )
        {
            continue;
        }
        ++nused;
        const float cent = cent_bin + 0.5;
        rng.SetSeed( ( static_cast< unsigned int >( run ) * 1000003U + static_cast< unsigned int >( evtseq ) ) ^ 0x2545f491U );
        int nabove[ k_nthr ] = {};
        int ngood_all = 0;
        for ( int L = 0; L < k_nlayers; ++L )
        {
            good_index[ L ].clear();
            for ( int ieta = 0; ieta < k_neta; ++ieta )
            {
                for ( int iphi = 0; iphi < k_nphi; ++iphi )
                {
                    eta[ L ][ ieta ][ iphi ] = std::asinh( ( geom_z[ L ][ ieta ][ iphi ] - zvtx ) / geom_r[ L ][ ieta ][ iphi ] );
                    et[ L ][ ieta ][ iphi ] = tower_e[ L ][ ieta ][ iphi ] / std::cosh( eta[ L ][ ieta ][ iphi ] );
                    if ( !tower_good[ L ][ ieta ][ iphi ] )
                    {
                        continue;
                    }
                    good_index[ L ].push_back( ieta * k_nphi + iphi );
                    ++ngood_all;
                    for ( int t = 0; t < k_nthr; ++t )
                    {
                        if ( et[ L ][ ieta ][ iphi ] > k_thr[ t ] )
                        {
                            p_tow[ t ] -> Fill( cent, et[ L ][ ieta ][ iphi ] );
                            ++nabove[ t ];
                        }
                    }
                }
            }
        }
        if ( ngood_all == 0 )
        {
            continue;
        }
        for ( int t = 0; t < k_nthr; ++t )
        {
            p_occ[ t ] -> Fill( cent, static_cast< double >( nabove[ t ] ) / ngood_all );
        }
        for ( int iR = 0; iR < k_nradii; ++iR )
        {
            if ( !rc_valid[ iR ] )
            {
                continue;
            }
            const float radius = k_radii[ iR ];
            double sum[ k_nthr ] = {};
            int n[ k_nthr ] = {};
            double shsum[ k_nthr ] = {};
            int shn[ k_nthr ] = {};
            for ( int L = 0; L < k_nlayers; ++L )
            {
                int ncone = 0;
                for ( int ieta = 0; ieta < k_neta; ++ieta )
                {
                    if ( std::abs( eta[ L ][ ieta ][ 0 ] - rc_eta[ iR ] ) > radius + 0.05 )
                    {
                        continue;
                    }
                    for ( int iphi = 0; iphi < k_nphi; ++iphi )
                    {
                        const float de = eta[ L ][ ieta ][ iphi ] - rc_eta[ iR ];
                        const float dp = dphi_wrap( geom_phi[ L ][ ieta ][ iphi ], rc_phi );
                        if ( std::abs( de ) > radius || de * de + dp * dp > radius * radius || !tower_good[ L ][ ieta ][ iphi ] )
                        {
                            continue;
                        }
                        ++ncone;
                        for ( int t = 0; t < k_nthr; ++t )
                        {
                            if ( et[ L ][ ieta ][ iphi ] > k_thr[ t ] )
                            {
                                sum[ t ] += et[ L ][ ieta ][ iphi ];
                                ++n[ t ];
                            }
                        }
                    }
                }
                // the same number of good towers of this layer at random positions, without replacement
                auto & pool = good_index[ L ];
                const int npool = pool.size();
                for ( int k = 0; k < ncone && k < npool; ++k )
                {
                    const int j = k + static_cast< int >( rng.Integer( npool - k ) );
                    std::swap( pool[ k ], pool[ j ] );
                    const float value = et[ L ][ pool[ k ] / k_nphi ][ pool[ k ] % k_nphi ];
                    for ( int t = 0; t < k_nthr; ++t )
                    {
                        if ( value > k_thr[ t ] )
                        {
                            shsum[ t ] += value;
                            ++shn[ t ];
                        }
                    }
                }
            }
            for ( int t = 0; t < k_nthr; ++t )
            {
                p_sum[ t ][ iR ] -> Fill( cent, sum[ t ] );
                p_n[ t ][ iR ] -> Fill( cent, n[ t ] );
                p_shsum[ t ][ iR ] -> Fill( cent, shsum[ t ] );
                p_shn[ t ][ iR ] -> Fill( cent, shn[ t ] );
            }
        }
    }
    fout -> Write();
    fout -> Close();
    std::cout << "PPG04Thresh - OK " << nentries << " entries read, " << nused << " used. Wrote " << outfile << std::endl;
    return 0;
}

#endif
