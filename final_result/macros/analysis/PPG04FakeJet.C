// PPG04FakeJet.C ( 2026-12-30 )
// Inclusive reconstructed jet yield per event against the yield expected from background fluctuations alone, for
// the subtraction sets rho, rhonf, sub1, sub1fl and R = 0.2-0.6, in classes of 10 % centrality.
//
// Fluctuation-only reference: a random cone is one trial for a region of area pi R^2 to fluctuate to delta E_T,
// and the fiducial region of an event holds N_trial = ( eta_max - eta_min ) * 2 pi / ( pi R^2 ) such regions, so
//   dN_fake / dp_T  ~  N_trial * P( delta E_T = p_T ).
// It is a lower estimate of the combinatorial yield ( anti-kT picks the local maxima, the cone is placed blindly )
// and it contains the real jets that fall into the cone. No truth information is used: the trees of the HIJING
// min-bias sample carry no truth jets. Jets: stored jets ( pT > 5 GeV, uncalibrated ) with the axis inside the
// fiducial range of the cones of the same radius ( rc_eta_min, rc_eta_max: moves with the vertex ).
// No event weights ( for HIJING: unweighted, comparison with data is qualitative ).
//
// Histograms ( x: pT or delta E_T in 1 GeV bins, y: centrality class 0-7 ):
//   h_jet_<set>_r0X     jets
//   h_lead_<set>_r0X    leading jet of the event
//   h_rc_<set>_r0X      stored random cone ( one per event )
//   h_rcw_<set>_r0X     the same weighted with N_trial of the event
//   h_events            events per class;  p_ntrial_r0X  < N_trial > per class
// Run: root -l -b -q 'macros/analysis/PPG04FakeJet.C+("in.list","fakejet.root")'

#ifndef _PPG04FAKEJET_C_
#define _PPG04FAKEJET_C_

#include <TChain.h>
#include <TFile.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TProfile.h>
#include <TString.h>

#include <cmath>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>

namespace PPG04FakeJetUtils
{
    constexpr int k_nlayers { 3 };
    constexpr int k_nradii { 5 };
    constexpr int k_nsets { 4 };
    constexpr int k_nclass { 8 };
    constexpr float k_radii[ k_nradii ] { 0.2, 0.3, 0.4, 0.5, 0.6 };
    const char * const k_sets[ k_nsets ] { "rho", "rhonf", "sub1", "sub1fl" };
}

int PPG04FakeJet( const std::string & infile  = "in.list",
                  const std::string & outfile = "ppg04fakejet.root",
                  const Long64_t max_events   = -1,
                  const float zmax            = 60. )
{
    using namespace PPG04FakeJetUtils;

    auto * T = new TChain( "T" );
    int nfiles = 0;
    if ( infile.size() > 5 && infile.substr( infile.size() - 5 ) == ".root" )
    {
        T -> Add( infile.c_str() );
        ++nfiles;
    }
    else
    {
        std::ifstream list( infile );
        std::string line;
        while ( std::getline( list, line ) )
        {
            if ( !line.empty() )
            {
                T -> Add( line.c_str() );
                ++nfiles;
            }
        }
    }
    if ( nfiles == 0 || T -> GetEntries() == 0 )
    {
        std::cout << "PPG04FakeJet - no input in " << infile << std::endl;
        return 1;
    }

    int cent_bin = -99;
    float zvtx = -999;
    float rc_eta_min[ k_nradii ];
    float rc_eta_max[ k_nradii ];
    int rc_valid[ k_nradii ];
    float rc_sumet[ k_nsets ][ k_nradii ][ k_nlayers ];
    std::vector< float > * jet_pt[ k_nsets ][ k_nradii ] {};
    std::vector< float > * jet_eta[ k_nsets ][ k_nradii ] {};

    T -> SetBranchStatus( "*", 0 );
    auto enable = [ T ]( const std::string & name, void * address )
    {
        T -> SetBranchStatus( name.c_str(), 1 );
        T -> SetBranchAddress( name.c_str(), address );
    };
    enable( "cent_bin", &cent_bin );
    enable( "zvtx", &zvtx );
    enable( "rc_eta_min", rc_eta_min );
    enable( "rc_eta_max", rc_eta_max );
    enable( "rc_valid", rc_valid );

    auto * fout = TFile::Open( outfile.c_str(), "RECREATE" );
    if ( !fout || fout -> IsZombie() )
    {
        std::cout << "PPG04FakeJet - cannot write " << outfile << std::endl;
        return 1;
    }
    TH2D * h_jet[ k_nsets ][ k_nradii ];
    TH2D * h_lead[ k_nsets ][ k_nradii ];
    TH2D * h_rc[ k_nsets ][ k_nradii ];
    TH2D * h_rcw[ k_nsets ][ k_nradii ];
    TProfile * p_ntrial[ k_nradii ];
    for ( int iR = 0; iR < k_nradii; ++iR )
    {
        const int r10 = static_cast< int >( std::lround( k_radii[ iR ] * 10 ) );
        p_ntrial[ iR ] = new TProfile( Form( "p_ntrial_r%02d", r10 ), ";Centrality class;< N_{trial} >", k_nclass, 0, k_nclass );
        for ( int s = 0; s < k_nsets; ++s )
        {
            enable( Form( "rc_sumet_%s", k_sets[ s ] ), rc_sumet[ s ] );
            enable( Form( "jet_%s_r%02d_pt", k_sets[ s ], r10 ), &jet_pt[ s ][ iR ] );
            enable( Form( "jet_%s_r%02d_eta", k_sets[ s ], r10 ), &jet_eta[ s ][ iR ] );
            h_jet[ s ][ iR ] = new TH2D( Form( "h_jet_%s_r%02d", k_sets[ s ], r10 ), ";p_{T}^{jet} [GeV];Centrality class", 100, 0, 100, k_nclass, 0, k_nclass );
            h_lead[ s ][ iR ] = new TH2D( Form( "h_lead_%s_r%02d", k_sets[ s ], r10 ), ";Leading p_{T}^{jet} [GeV];Centrality class", 100, 0, 100, k_nclass, 0, k_nclass );
            h_rc[ s ][ iR ] = new TH2D( Form( "h_rc_%s_r%02d", k_sets[ s ], r10 ), ";#delta E_{T} [GeV];Centrality class", 150, -50, 100, k_nclass, 0, k_nclass );
            h_rcw[ s ][ iR ] = new TH2D( Form( "h_rcw_%s_r%02d", k_sets[ s ], r10 ), ";#delta E_{T} [GeV];Centrality class", 150, -50, 100, k_nclass, 0, k_nclass );
            h_rcw[ s ][ iR ] -> Sumw2();
        }
    }
    auto * h_events = new TH1D( "h_events", ";Centrality class;Events", k_nclass, 0, k_nclass );

    const Long64_t nentries = ( max_events > 0 && max_events < T -> GetEntries() ) ? max_events : T -> GetEntries();
    std::cout << "PPG04FakeJet - " << nfiles << " files, " << nentries << " entries" << std::endl;
    for ( Long64_t entry = 0; entry < nentries; ++entry )
    {
        T -> GetEntry( entry );
        if ( cent_bin < 1 || cent_bin > 10 * k_nclass || std::abs( zvtx ) >= zmax )
        {
            continue;
        }
        const double c = ( cent_bin - 1 ) / 10 + 0.5;
        h_events -> Fill( c );
        for ( int iR = 0; iR < k_nradii; ++iR )
        {
            if ( !rc_valid[ iR ] )
            {
                continue;
            }
            const double ntrial = ( rc_eta_max[ iR ] - rc_eta_min[ iR ] ) * 2. / ( k_radii[ iR ] * k_radii[ iR ] );
            p_ntrial[ iR ] -> Fill( c, ntrial );
            for ( int s = 0; s < k_nsets; ++s )
            {
                const double delta = rc_sumet[ s ][ iR ][ 0 ] + rc_sumet[ s ][ iR ][ 1 ] + rc_sumet[ s ][ iR ][ 2 ];
                h_rc[ s ][ iR ] -> Fill( delta, c );
                h_rcw[ s ][ iR ] -> Fill( delta, c, ntrial );
                double lead = -1;
                for ( size_t j = 0; j < jet_pt[ s ][ iR ] -> size(); ++j )
                {
                    const float eta = jet_eta[ s ][ iR ] -> at( j );
                    if ( eta < rc_eta_min[ iR ] || eta > rc_eta_max[ iR ] )
                    {
                        continue;
                    }
                    const double pt = jet_pt[ s ][ iR ] -> at( j );
                    h_jet[ s ][ iR ] -> Fill( pt, c );
                    if ( pt > lead ) { lead = pt; }
                }
                if ( lead > 0 ) { h_lead[ s ][ iR ] -> Fill( lead, c ); }
            }
        }
    }

    const double n_events = h_events -> GetEntries();
    for ( int c = 0; c < k_nclass; c += 3 )
    {
        const double n = h_events -> GetBinContent( c + 1 );
        TString line = Form( "%2d-%2d %%  R = 0.4, jets / event above 10, 20, 30 GeV:", 10 * c, 10 * c + 10 );
        for ( int s = 0; s < k_nsets; ++s )
        {
            line += Form( "  %s", k_sets[ s ] );
            for ( int t = 10; t <= 30; t += 10 )
            {
                line += Form( " %.2e", n > 0 ? h_jet[ s ][ 2 ] -> Integral( t + 1, 100, c + 1, c + 1 ) / n : 0. );
            }
        }
        std::cout << line << std::endl;
    }
    fout -> Write();
    fout -> Close();
    std::cout << "Wrote " << outfile << std::endl;
    if ( n_events > 0 ) { std::cout << "OK PPG04FakeJet" << std::endl; }
    return n_events > 0 ? 0 : 1;
}

#endif
