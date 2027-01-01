// HOTMASK VERSION ( 2026-12-31 ): copy of the macro named below with one change: the towers listed in the file named by
// the environment variable PPG04_HOTMASK ( lines "layer ieta iphi", calib/oo/hotmask_emcal_v1.txt ) are set to
// tower_good = 0 after every GetEntry, so cones, windows, tower profiles and correlators treat them exactly as the
// towers masked in the production ( skipped, no area correction ). The event activity E'_T ( sum-E_T axis, event
// weights ) keeps the production mask ( tower_good_all ), so the weight files stay valid. The UE estimates stored in
// the tree ( rho, iterative ) were computed with the hot towers included: not redone here. The macro stops if
// PPG04_HOTMASK is not set. The stored-cone count check reports mismatches by construction.
//
// PPG04Corr_v4_hotmask.C
// Version note ( v3, 2026-12-30 ): as v2, with the class width as an argument ( default 1 %, 0-80 %, so 80 classes;
// class_width = 10 reproduces v2 ). h_norm bin 4 holds the class width times the number of merged files.
// v2 note: the centrality class uses cent_bin - 1. CentralityReco gives cent_bin
// from 1 ( most central percentile ) to 100; the previous version took it as 0 to 99, which made every class one
// percentile too peripheral. Event-weight lookups keep the raw cent_bin ( the weight files are keyed the same way ).
//
// Two-point correlator of the subtracted tower E_T: the covariance of two tower positions ( three layers
// added, or EMCal and HCal separately ) against their separation in tower units ( d_ieta, d_iphi ). The
// variance of any window or cone is the sum of this function over its tower pairs, so it holds everything
// the cone widths and the window exponent k contain, resolved in ( delta eta, delta phi ): short-range part
// ( showers, clusters, jets ), cos( 2 delta phi ) part at large delta eta ( flow ), away side.
//
// Input:  one ppg04 tree file or a text list of them; optional event weights of PPG04Weights.C for simulation
//         ( w = w_z * w_x as in PPG04Hists_v3.C, E'_T from the "hij" towers if stored, else raw ).
// Output, per tower set s ( rho, sub1, rhonf if stored ), component c ( tot, em, had ) and class k = 0..80 / class_width - 1:
//   h2_sxy_<s>_<c>_c<k>    sum over events of w * sum over tower pairs of x_1 x_2, against ( d_ieta, d_iphi ),
//                          d_ieta = ieta_2 - ieta_1 >= 0, d_iphi = ( iphi_2 - iphi_1 ) mod 64
//   h2_sxy2_<s>_<c>_c<k>   the same with w^2 * ( event pair sum )^2 ( statistical uncertainty )
//   h2_npair_c<k>          sum of w * number of pairs ( a position is used if all three layers are good )
//   p2_mean_<s>_<c>_c<k>   mean of x per tower position ( the product of means is removed at the plot stage;
//                          exact for a constant mask ); also for the raw set ( flow prediction needs <E_T> )
//   h_norm                 sum of w and of w^2 per class
// The em x had term follows from tot = em + had. Tower E_T = E / cosh( eta ) with eta from the event vertex;
// the separation is in tower indices ( 0.092 x 0.098 at z = 0 ), |z| < 60 cm.
// Run compiled: root -l -b -q 'PPG04Corr_v4_hotmask.C+("in.list","out.root",-1,"weights.root","1.01,1.31,1.34")'

#ifndef _PPG04CORR_V4_HOTMASK_C_
#define _PPG04CORR_V4_HOTMASK_C_

#include <TChain.h>
#include <TFile.h>
#include <TH1.h>
#include <TH2.h>
#include <TProfile2D.h>
#include <TString.h>
#include <TSystem.h>
#include <TTree.h>

#include <cmath>
#include <cstring>
#include <sstream>
#include <cstring>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

namespace PPG04CorrUtils
{
    constexpr int k_nlayers { 3 };
    constexpr int k_neta { 24 };
    constexpr int k_nphi { 64 };
    constexpr int k_nclass_max { 80 };
    constexpr int k_ncomp { 3 };
    const std::string k_comp[ k_ncomp ] = { "tot", "em", "had" };

    // circular cross-correlation of two tower rows, added to out[ d_iphi ]
    inline void correlate( const double * a, const double * b, double * out )
    {
        for ( int i = 0; i < k_nphi; ++i )
        {
            const double ai = a[ i ];
            if ( ai == 0 ) { continue; }
            for ( int d = 0; d < k_nphi - i; ++d ) { out[ d ] += ai * b[ i + d ]; }
            for ( int d = k_nphi - i; d < k_nphi; ++d ) { out[ d ] += ai * b[ i + d - k_nphi ]; }
        }
    }
}  // namespace PPG04CorrUtils

int PPG04Corr_v4_hotmask( const std::string & infile = "ppg04tree.root",
               const std::string & outfile = "ppg04corr.root",
               const Long64_t max_events = -1,
               const std::string & weight_file = "",
               const std::string & sumet_scales = "1,1,1",
               const int class_width = 1 )
{
    using namespace PPG04CorrUtils;

    if ( class_width < 1 || k_nclass_max % class_width != 0 )
    {
        std::cout << "PPG04Corr_v4_hotmask - class width " << class_width << " does not divide 80" << std::endl;
        return 1;
    }
    const int nclass = k_nclass_max / class_width;

    TH2D * h2_zweight = nullptr;
    TH2D * h2_xweight = nullptr;
    if ( !weight_file.empty() )
    {
        auto * fw = TFile::Open( weight_file.c_str() );
        if ( !fw || fw -> IsZombie() )
        {
            std::cout << "PPG04Corr_v4_hotmask - cannot open " << weight_file << std::endl;
            return 1;
        }
        h2_zweight = dynamic_cast< TH2D * >( fw -> Get( "h2_zweight" ) );
        h2_xweight = dynamic_cast< TH2D * >( fw -> Get( "h2_xweight" ) );
        if ( !h2_zweight || !h2_xweight )
        {
            std::cout << "PPG04Corr_v4_hotmask - no h2_zweight / h2_xweight in " << weight_file << std::endl;
            return 1;
        }
        h2_zweight -> SetDirectory( nullptr );
        h2_xweight -> SetDirectory( nullptr );
        fw -> Close();
    }
    double scale[ k_nlayers ] = { 1, 1, 1 };
    {
        std::stringstream ss( sumet_scales );
        std::string item;
        int n = 0;
        while ( std::getline( ss, item, ',' ) && n < k_nlayers )
        {
            scale[ n++ ] = std::stod( item );
        }
        if ( n != k_nlayers )
        {
            std::cout << "PPG04Corr_v4_hotmask - bad arguments" << std::endl;
            return 1;
        }
    }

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
        std::cout << "PPG04Corr_v4_hotmask - no input files in " << infile << std::endl;
        return 1;
    }
    auto * f0 = TFile::Open( files[ 0 ].c_str() );
    if ( !f0 || f0 -> IsZombie() )
    {
        std::cout << "PPG04Corr_v4_hotmask - cannot open " << files[ 0 ] << std::endl;
        return 1;
    }
    auto * geom = dynamic_cast< TTree * >( f0 -> Get( "geom" ) );
    if ( !geom || geom -> GetEntries() != k_nlayers * k_neta * k_nphi )
    {
        std::cout << "PPG04Corr_v4_hotmask - no usable geom tree in " << files[ 0 ] << std::endl;
        return 1;
    }
    static float geom_r[ k_nlayers ][ k_neta ][ k_nphi ];
    static float geom_z[ k_nlayers ][ k_neta ][ k_nphi ];
    {
        int layer = 0;
        int ieta = 0;
        int iphi = 0;
        float r = 0;
        float z = 0;
        geom -> SetBranchAddress( "layer", &layer );
        geom -> SetBranchAddress( "ieta", &ieta );
        geom -> SetBranchAddress( "iphi", &iphi );
        geom -> SetBranchAddress( "r", &r );
        geom -> SetBranchAddress( "z", &z );
        for ( Long64_t i = 0; i < geom -> GetEntries(); ++i )
        {
            geom -> GetEntry( i );
            geom_r[ layer ][ ieta ][ iphi ] = r;
            geom_z[ layer ][ ieta ][ iphi ] = z;
        }
    }
    f0 -> Close();

    auto * T = new TChain( "T" );
    for ( const auto & name : files )
    {
        T -> Add( name.c_str() );
    }
    // tower sets: index 0 = activity set ( hij or raw ), 1 = raw ( means only ), then the correlated sets
    std::vector< std::string > sets;
    for ( const std::string s : { "rho", "sub1", "rhonf" } )
    {
        if ( T -> GetBranch( ( "tower_e_" + s ).c_str() ) ) { sets.push_back( s ); }
    }
    const int nsets = sets.size();
    if ( nsets == 0 || !T -> GetBranch( "tower_e_raw" ) || !T -> GetBranch( "tower_good" ) )
    {
        std::cout << "PPG04Corr_v4_hotmask - tree without tower maps" << std::endl;
        return 1;
    }
    const bool have_hij = T -> GetBranch( "tower_e_hij" );

    int cent_bin = -99;
    float zvtx = -999;
    static UChar_t tower_good[ k_nlayers ][ k_neta ][ k_nphi ];
    static UChar_t tower_good_all[ k_nlayers ][ k_neta ][ k_nphi ];
    std::vector< std::vector< int > > hotmask;
    {
        const char * hotmask_file = gSystem -> Getenv( "PPG04_HOTMASK" );
        if ( !hotmask_file )
        {
            std::cout << "hotmask - PPG04_HOTMASK not set" << std::endl;
            return 1;
        }
        std::ifstream hotmask_in( hotmask_file );
        std::string hotmask_line;
        while ( std::getline( hotmask_in, hotmask_line ) )
        {
            if ( hotmask_line.empty() || hotmask_line[ 0 ] == '#' ) { continue; }
            std::istringstream hotmask_ss( hotmask_line );
            int hl = -1, he = -1, hp = -1;
            if ( hotmask_ss >> hl >> he >> hp && hl >= 0 && hl < k_nlayers && he >= 0 && he < k_neta && hp >= 0 && hp < k_nphi ) { hotmask.push_back( { hl, he, hp } ); }
        }
        if ( hotmask.empty() )
        {
            std::cout << "hotmask - no towers in " << hotmask_file << std::endl;
            return 1;
        }
        std::cout << "hotmask - " << hotmask.size() << " towers from " << hotmask_file << std::endl;
    }
    static float tower_raw[ k_nlayers ][ k_neta ][ k_nphi ];
    static float tower_hij[ k_nlayers ][ k_neta ][ k_nphi ];
    static float tower_e[ 3 ][ k_nlayers ][ k_neta ][ k_nphi ];
    T -> SetBranchStatus( "*", 0 );
    auto enable = [ T ]( const std::string & name, void * address )
    {
        T -> SetBranchStatus( name.c_str(), 1 );
        T -> SetBranchAddress( name.c_str(), address );
    };
    enable( "cent_bin", &cent_bin );
    enable( "zvtx", &zvtx );
    enable( "tower_good", tower_good );
    enable( "tower_e_raw", tower_raw );
    if ( have_hij ) { enable( "tower_e_hij", tower_hij ); }
    for ( int s = 0; s < nsets; ++s )
    {
        enable( "tower_e_" + sets[ s ], tower_e[ s ] );
    }

    auto * fout = TFile::Open( outfile.c_str(), "RECREATE" );
    if ( !fout || fout -> IsZombie() )
    {
        std::cout << "PPG04Corr_v4_hotmask - cannot write " << outfile << std::endl;
        return 1;
    }
    auto * h_norm = new TH2D( "h_norm", ";Class;0: sum w, 1: sum w^{2}, 2: events, 3: class width x files", nclass, -0.5, nclass - 0.5, 4, -0.5, 3.5 );
    TH2D * h2_sxy[ 3 ][ k_ncomp ][ k_nclass_max ] {};
    TH2D * h2_sxy2[ 3 ][ k_ncomp ][ k_nclass_max ] {};
    TProfile2D * p2_mean[ 4 ][ k_ncomp ][ k_nclass_max ] {};
    TH2D * h2_npair[ k_nclass_max ] {};
    const char * axes = ";#Delta i_{#eta};#Delta i_{#phi}";
    for ( int k = 0; k < nclass; ++k )
    {
        h_norm -> Fill( k, 3., class_width );
        h2_npair[ k ] = new TH2D( Form( "h2_npair_c%d", k ), axes, k_neta, -0.5, k_neta - 0.5, k_nphi, -0.5, k_nphi - 0.5 );
        for ( int c = 0; c < k_ncomp; ++c )
        {
            for ( int s = 0; s <= nsets; ++s )
            {
                const std::string tag = ( s < nsets ? sets[ s ] : std::string( "raw" ) ) + "_" + k_comp[ c ] + Form( "_c%d", k );
                p2_mean[ s ][ c ][ k ] = new TProfile2D( ( "p2_mean_" + tag ).c_str(), ";i_{#eta};i_{#phi}", k_neta, -0.5, k_neta - 0.5,
                                                         k_nphi, -0.5, k_nphi - 0.5 );
                if ( s == nsets ) { continue; }
                h2_sxy[ s ][ c ][ k ] = new TH2D( ( "h2_sxy_" + tag ).c_str(), axes, k_neta, -0.5, k_neta - 0.5, k_nphi, -0.5, k_nphi - 0.5 );
                h2_sxy2[ s ][ c ][ k ] = new TH2D( ( "h2_sxy2_" + tag ).c_str(), axes, k_neta, -0.5, k_neta - 0.5, k_nphi, -0.5, k_nphi - 0.5 );
            }
        }
    }

    static double x[ 4 ][ k_ncomp ][ k_neta ][ k_nphi ];
    static double good[ k_neta ][ k_nphi ];
    static double good_prev[ k_neta ][ k_nphi ];
    static double npair[ k_neta ][ k_nphi ];
    static double pair[ k_neta ][ k_nphi ];
    bool have_prev = false;
    const Long64_t nentries = ( max_events > 0 ) ? std::min( max_events, T -> GetEntries() ) : T -> GetEntries();
    Long64_t nused = 0;
    for ( Long64_t entry = 0; entry < nentries; ++entry )
    {
        T -> GetEntry( entry );
        std::memcpy( tower_good_all, tower_good, sizeof( tower_good ) );
        for ( const auto & hot : hotmask ) { tower_good[ hot[ 0 ] ][ hot[ 1 ] ][ hot[ 2 ] ] = 0; }
        if ( cent_bin < 1 || cent_bin > k_nclass_max || std::abs( zvtx ) >= 60 )
        {
            continue;
        }
        const int k = ( cent_bin - 1 ) / class_width;      // cent_bin is 1 to 100: class k holds class_width * [ k, k + 1 ) %
        double sumet = 0;
        for ( int ieta = 0; ieta < k_neta; ++ieta )
        {
            for ( int iphi = 0; iphi < k_nphi; ++iphi )
            {
                bool all_good = true;
                double et[ 4 ][ k_nlayers ];
                for ( int L = 0; L < k_nlayers; ++L )
                {
                    const double cosh_eta = std::cosh( std::asinh( ( geom_z[ L ][ ieta ][ iphi ] - zvtx ) / geom_r[ L ][ ieta ][ iphi ] ) );
                    if ( !tower_good[ L ][ ieta ][ iphi ] )
                    {
                        all_good = false;
                    }
                    if ( tower_good_all[ L ][ ieta ][ iphi ] )
                    {
                        sumet += scale[ L ] * ( have_hij ? tower_hij[ L ][ ieta ][ iphi ] : tower_raw[ L ][ ieta ][ iphi ] ) / cosh_eta;
                    }
                    for ( int s = 0; s < nsets; ++s ) { et[ s ][ L ] = tower_e[ s ][ L ][ ieta ][ iphi ] / cosh_eta; }
                    et[ nsets ][ L ] = tower_raw[ L ][ ieta ][ iphi ] / cosh_eta;
                }
                good[ ieta ][ iphi ] = all_good ? 1. : 0.;
                for ( int s = 0; s <= nsets; ++s )
                {
                    x[ s ][ 1 ][ ieta ][ iphi ] = all_good ? et[ s ][ 0 ] : 0.;
                    x[ s ][ 2 ][ ieta ][ iphi ] = all_good ? et[ s ][ 1 ] + et[ s ][ 2 ] : 0.;
                    x[ s ][ 0 ][ ieta ][ iphi ] = x[ s ][ 1 ][ ieta ][ iphi ] + x[ s ][ 2 ][ ieta ][ iphi ];
                }
            }
        }
        double w = 1.;
        if ( h2_zweight )
        {
            const int bx = std::min( h2_xweight -> GetNbinsY(), std::max( 1, h2_xweight -> GetYaxis() -> FindBin( sumet ) ) );
            const int bz = std::min( h2_zweight -> GetNbinsY(), std::max( 1, h2_zweight -> GetYaxis() -> FindBin( zvtx ) ) );
            w = h2_zweight -> GetBinContent( cent_bin + 1, bz ) * h2_xweight -> GetBinContent( cent_bin + 1, bx );
        }
        if ( w <= 0 )
        {
            continue;
        }
        ++nused;
        h_norm -> Fill( k, 0., w );
        h_norm -> Fill( k, 1., w * w );
        h_norm -> Fill( k, 2., 1. );
        // pair counts: only when the mask changed
        if ( !have_prev || std::memcmp( good, good_prev, sizeof( good ) ) != 0 )
        {
            std::memset( npair, 0, sizeof( npair ) );
            for ( int i1 = 0; i1 < k_neta; ++i1 )
            {
                for ( int i2 = i1; i2 < k_neta; ++i2 ) { correlate( good[ i1 ], good[ i2 ], npair[ i2 - i1 ] ); }
            }
            std::memcpy( good_prev, good, sizeof( good ) );
            have_prev = true;
        }
        for ( int de = 0; de < k_neta; ++de )
        {
            for ( int dp = 0; dp < k_nphi; ++dp ) { h2_npair[ k ] -> AddBinContent( h2_npair[ k ] -> GetBin( de + 1, dp + 1 ), w * npair[ de ][ dp ] ); }
        }
        for ( int s = 0; s <= nsets; ++s )
        {
            for ( int c = 0; c < k_ncomp; ++c )
            {
                for ( int ieta = 0; ieta < k_neta; ++ieta )
                {
                    for ( int iphi = 0; iphi < k_nphi; ++iphi )
                    {
                        if ( good[ ieta ][ iphi ] > 0 ) { p2_mean[ s ][ c ][ k ] -> Fill( ieta, iphi, x[ s ][ c ][ ieta ][ iphi ], w ); }
                    }
                }
                if ( s == nsets ) { continue; }
                std::memset( pair, 0, sizeof( pair ) );
                for ( int i1 = 0; i1 < k_neta; ++i1 )
                {
                    for ( int i2 = i1; i2 < k_neta; ++i2 ) { correlate( x[ s ][ c ][ i1 ], x[ s ][ c ][ i2 ], pair[ i2 - i1 ] ); }
                }
                auto * h = h2_sxy[ s ][ c ][ k ];
                auto * h2 = h2_sxy2[ s ][ c ][ k ];
                for ( int de = 0; de < k_neta; ++de )
                {
                    for ( int dp = 0; dp < k_nphi; ++dp )
                    {
                        const int bin = h -> GetBin( de + 1, dp + 1 );
                        h -> AddBinContent( bin, w * pair[ de ][ dp ] );
                        h2 -> AddBinContent( bin, w * w * pair[ de ][ dp ] * pair[ de ][ dp ] );
                    }
                }
            }
        }
    }
    fout -> Write();
    fout -> Close();
    std::cout << "PPG04Corr_v4_hotmask - OK " << nentries << " entries read, " << nused << " used. Wrote " << outfile << std::endl;
    return 0;
}

#endif
