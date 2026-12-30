// PPG04ZDep_v2.C
// v2: centrality from cent_bin = 1-100 ( v1 took it as 0-based: every class one percentile off and the 99-100 %
// bin dropped ); the range of the charge axis is an argument ( q_max ) so that O+O is resolved.
// Vertex, bunch-class and mask dependence of the centrality classes and of the random-cone width, from the trees.
// Question: why is sigma( delta E_T ) in Au+Au data 2-3 % larger at |z| < 10 cm than outside in the same class,
// and does the masked-tower treatment ( masked towers contribute zero to a cone, no area correction ) need a
// correction. All output is histograms that hadd merges exactly ( moments, not widths ).
//   h3_cent_z_b          : centrality [%] ( 100 ) x z ( 120, 1 cm ) x bunch class ( 0 main, 1 = -5 ns, 2 = +5 ns )
//   h3_q_z_b             : MBD charge as CentralityReco sums it ( tubes q > 0.4, |t| < 25 ns, no scale ) x z x bunch
//   p2_<q>_b<k>          : profile of an event quantity against ( centrality, z in 5 cm ), k = 0, 1, 2 or "a" ( all ):
//                          mbdq ( arm sum ), qemu ( as above ), etfix<L> ( sum E_T of all good towers of layer L, scaled
//                          by N_all / N_good ), etmov<L> ( same, towers with |eta| < 0.6 from the vertex ), L = 0, 1, 2
//                          and 3 = sum of layers
//   h3_mom_<b>_<m>_r0X   : cone moments, centrality x z ( 5 cm ) x index: 0 n, 1 d_rho, 2 d_rho^2, 3 raw, 4 raw^2,
//                          5 d_sub1, 6 d_sub1^2, 7 n_bad, 8 n_tow ( the stored cone, one per event );
//                          b = a, 0, 1, 2; m = all, clean ( no masked tower ), masked
//   h3_momet_r0X         : the same moments ( 0-4 ) against ( etmov3 in 10 GeV bins, z ): width at fixed sum E_T
//   h3_momq_b<k>         : moments 0-4 of the R = 0.4 cone against ( qemu, z in 2 cm ): for an offline vertex scale
//   h3_mombad_<em|hc>    : moments 0-4 of the R = 0.4 cone against ( centrality in 10 % bins, masked fraction of the
//                          cone towers in the EMCal or in the two HCal layers )
//   p2_towet_<L>_c<i>    : mean E_T per good tower against ( ieta, z ), i = 0: 0-10 %, 1: 40-50 %
//   p2_toweta_<L>_c<i>   : the same against ( eta from the vertex, z )
//   p2_good_<L>          : fraction of events in which a tower is good, ( ieta, iphi )
// Tower E_T = E / cosh( eta ), eta from the tower position ( tree "geom" ) and the event vertex, as in PPG04Treev1.
// Input:  a tree file or a list of tree files ( tree "T", tree "geom" in the first ). Output: ROOT file.
// Prints "PPG04ZDep_v2 - OK <entries>" at the end.
#ifndef _PPG04_ZDEP_V2_C_
#define _PPG04_ZDEP_V2_C_

#include <TChain.h>
#include <TFile.h>
#include <TH3D.h>
#include <TProfile2D.h>
#include <TTree.h>

#include <cmath>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>

int PPG04ZDep_v2( const std::string & infile = "in.list",
                  const std::string & outfile = "zdep.root",
                  const long long max_events = -1,
                  const double q_max = 3000. )
{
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
        std::cout << "PPG04ZDep_v2 - no input in " << infile << std::endl;
        return 1;
    }
    const int k_nlayers = 3;
    const int k_neta = 24;
    const int k_nphi = 64;
    const int k_nradii = 5;
    const int k_nr = 3;
    const int k_radius_index[ k_nr ] = { 0, 2, 4 };
    const char * k_radius_name[ k_nr ] = { "r02", "r04", "r06" };

    static float geom_r[ k_nlayers ][ k_neta ][ k_nphi ];
    static float geom_z[ k_nlayers ][ k_neta ][ k_nphi ];
    {
        auto * f0 = TFile::Open( files[ 0 ].c_str() );
        if ( !f0 || f0 -> IsZombie() ) { return 1; }
        auto * geom = dynamic_cast< TTree * >( f0 -> Get( "geom" ) );
        if ( !geom || geom -> GetEntries() != k_nlayers * k_neta * k_nphi )
        {
            std::cout << "PPG04ZDep_v2 - no usable geom tree in " << files[ 0 ] << std::endl;
            return 1;
        }
        int layer = 0;
        int ieta = 0;
        int iphi = 0;
        float r = 0.;
        float z = 0.;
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
        f0 -> Close();
    }

    TChain chain( "T" );
    for ( const auto & name : files ) { chain.Add( name.c_str() ); }

    int cent_bin = -1;
    int bunch_class = -99;
    float zvtx = 0.;
    float mbd_q[ 2 ] = { 0., 0. };
    static float mbd_pmt_q[ 128 ];
    static float mbd_pmt_tt[ 128 ];
    int rc_valid[ k_nradii ];
    int rc_ntow[ k_nradii ][ k_nlayers ];
    int rc_nbad[ k_nradii ][ k_nlayers ];
    float rc_raw[ k_nradii ][ k_nlayers ];
    float rc_rho[ k_nradii ][ k_nlayers ];
    float rc_sub1[ k_nradii ][ k_nlayers ];
    static unsigned char tower_good[ k_nlayers ][ k_neta ][ k_nphi ];
    static float tower_e[ k_nlayers ][ k_neta ][ k_nphi ];
    chain.SetBranchStatus( "*", 0 );
    for ( const std::string name : { "cent_bin", "bunch_class", "zvtx", "mbd_q", "mbd_pmt_q", "mbd_pmt_tt", "rc_valid", "rc_ntow",
                                     "rc_nbad", "rc_sumet_raw", "rc_sumet_rho", "rc_sumet_sub1", "tower_good", "tower_e_raw" } )
    {
        chain.SetBranchStatus( name.c_str(), 1 );
    }
    chain.SetBranchAddress( "cent_bin", &cent_bin );
    chain.SetBranchAddress( "bunch_class", &bunch_class );
    chain.SetBranchAddress( "zvtx", &zvtx );
    chain.SetBranchAddress( "mbd_q", mbd_q );
    chain.SetBranchAddress( "mbd_pmt_q", mbd_pmt_q );
    chain.SetBranchAddress( "mbd_pmt_tt", mbd_pmt_tt );
    chain.SetBranchAddress( "rc_valid", rc_valid );
    chain.SetBranchAddress( "rc_ntow", rc_ntow );
    chain.SetBranchAddress( "rc_nbad", rc_nbad );
    chain.SetBranchAddress( "rc_sumet_raw", rc_raw );
    chain.SetBranchAddress( "rc_sumet_rho", rc_rho );
    chain.SetBranchAddress( "rc_sumet_sub1", rc_sub1 );
    chain.SetBranchAddress( "tower_good", tower_good );
    chain.SetBranchAddress( "tower_e_raw", tower_e );

    auto * fout = TFile::Open( outfile.c_str(), "RECREATE" );
    if ( !fout || fout -> IsZombie() ) { return 1; }
    const char * k_bname[ 4 ] = { "0", "1", "2", "a" };
    const char * k_mname[ 3 ] = { "all", "clean", "masked" };

    auto * h3_cent_z_b = new TH3D( "h3_cent_z_b", ";Centrality [%];z [cm];bunch class", 100, 0., 100., 120, -60., 60., 3, -0.5, 2.5 );
    auto * h3_q_z_b = new TH3D( "h3_q_z_b", ";MBD charge;z [cm];bunch class", 300, 0., q_max, 120, -60., 60., 3, -0.5, 2.5 );
    const int k_nq = 10;
    const char * k_qname[ k_nq ] = { "mbdq", "qemu", "etfix0", "etfix1", "etfix2", "etfix3", "etmov0", "etmov1", "etmov2", "etmov3" };
    TProfile2D * p2_q[ k_nq ][ 4 ];
    for ( int iq = 0; iq < k_nq; ++iq )
    {
        for ( int ib = 0; ib < 4; ++ib )
        {
            p2_q[ iq ][ ib ] = new TProfile2D( Form( "p2_%s_b%s", k_qname[ iq ], k_bname[ ib ] ), ";Centrality [%];z [cm]", 100, 0., 100., 24, -60., 60. );
        }
    }
    TH3D * h3_mom[ 4 ][ 3 ][ k_nr ];
    TH3D * h3_momet[ k_nr ];
    for ( int ir = 0; ir < k_nr; ++ir )
    {
        for ( int ib = 0; ib < 4; ++ib )
        {
            for ( int im = 0; im < 3; ++im )
            {
                h3_mom[ ib ][ im ][ ir ] = new TH3D( Form( "h3_mom_%s_%s_%s", k_bname[ ib ], k_mname[ im ], k_radius_name[ ir ] ),
                                                     ";Centrality [%];z [cm];moment", 100, 0., 100., 24, -60., 60., 9, -0.5, 8.5 );
            }
        }
        h3_momet[ ir ] = new TH3D( Form( "h3_momet_%s", k_radius_name[ ir ] ), ";#Sigma E_{T} (|#eta| < 0.6) [GeV];z [cm];moment",
                                   150, 0., 1500., 24, -60., 60., 5, -0.5, 4.5 );
    }
    TH3D * h3_momq[ 3 ];
    for ( int ib = 0; ib < 3; ++ib )
    {
        h3_momq[ ib ] = new TH3D( Form( "h3_momq_b%d", ib ), ";MBD charge;z [cm];moment", 300, 0., q_max, 60, -60., 60., 5, -0.5, 4.5 );
    }
    auto * h3_mombad_em = new TH3D( "h3_mombad_em", ";Centrality [%];masked fraction;moment", 10, 0., 100., 25, 0., 0.25, 5, -0.5, 4.5 );
    auto * h3_mombad_hc = new TH3D( "h3_mombad_hc", ";Centrality [%];masked fraction;moment", 10, 0., 100., 25, 0., 0.25, 5, -0.5, 4.5 );
    TProfile2D * p2_towet[ k_nlayers ][ 2 ];
    TProfile2D * p2_toweta[ k_nlayers ][ 2 ];
    TProfile2D * p2_good[ k_nlayers ];
    for ( int L = 0; L < k_nlayers; ++L )
    {
        for ( int ic = 0; ic < 2; ++ic )
        {
            p2_towet[ L ][ ic ] = new TProfile2D( Form( "p2_towet_%d_c%d", L, ic ), ";ieta;z [cm]", k_neta, -0.5, k_neta - 0.5, 24, -60., 60. );
            p2_toweta[ L ][ ic ] = new TProfile2D( Form( "p2_toweta_%d_c%d", L, ic ), ";#eta;z [cm]", 60, -1.5, 1.5, 24, -60., 60. );
        }
        p2_good[ L ] = new TProfile2D( Form( "p2_good_%d", L ), ";ieta;iphi", k_neta, -0.5, k_neta - 0.5, k_nphi, -0.5, k_nphi - 0.5 );
    }

    const Long64_t nentries = chain.GetEntries();
    const Long64_t nloop = ( max_events > 0 && max_events < nentries ) ? max_events : nentries;
    Long64_t nused = 0;
    for ( Long64_t entry = 0; entry < nloop; ++entry )
    {
        chain.GetEntry( entry );
        if ( std::fabs( zvtx ) >= 60. || cent_bin < 1 || cent_bin > 100 ) { continue; }
        // simulation trees carry no bunch class: counted as main
        const int bunch = ( bunch_class >= 0 && bunch_class <= 2 ) ? bunch_class : 0;
        ++nused;
        const double cent = cent_bin - 0.5;

        double qemu = 0.;
        for ( int i = 0; i < 128; ++i )
        {
            if ( mbd_pmt_q[ i ] > 0.4 && std::fabs( mbd_pmt_tt[ i ] ) < 25. ) { qemu += mbd_pmt_q[ i ]; }
        }
        h3_cent_z_b -> Fill( cent, zvtx, bunch );
        h3_q_z_b -> Fill( qemu, zvtx, bunch );

        const int ic = ( cent_bin <= 10 ) ? 0 : ( ( cent_bin > 40 && cent_bin <= 50 ) ? 1 : -1 );
        double et_fix[ k_nlayers + 1 ] = { 0., 0., 0., 0. };
        double et_mov[ k_nlayers + 1 ] = { 0., 0., 0., 0. };
        for ( int L = 0; L < k_nlayers; ++L )
        {
            int n_fix = 0;
            int n_fix_good = 0;
            int n_mov = 0;
            int n_mov_good = 0;
            for ( int ieta = 0; ieta < k_neta; ++ieta )
            {
                for ( int iphi = 0; iphi < k_nphi; ++iphi )
                {
                    const double eta = std::asinh( ( geom_z[ L ][ ieta ][ iphi ] - zvtx ) / geom_r[ L ][ ieta ][ iphi ] );
                    const bool good = tower_good[ L ][ ieta ][ iphi ];
                    const bool moving = std::fabs( eta ) < 0.6;
                    p2_good[ L ] -> Fill( ieta, iphi, good ? 1. : 0. );
                    ++n_fix;
                    if ( moving ) { ++n_mov; }
                    if ( !good ) { continue; }
                    const double et = tower_e[ L ][ ieta ][ iphi ] / std::cosh( eta );
                    ++n_fix_good;
                    et_fix[ L ] += et;
                    if ( moving )
                    {
                        ++n_mov_good;
                        et_mov[ L ] += et;
                    }
                    if ( ic >= 0 )
                    {
                        p2_towet[ L ][ ic ] -> Fill( ieta, zvtx, et );
                        p2_toweta[ L ][ ic ] -> Fill( eta, zvtx, et );
                    }
                }
            }
            et_fix[ L ] *= ( n_fix_good > 0 ) ? double( n_fix ) / n_fix_good : 0.;
            et_mov[ L ] *= ( n_mov_good > 0 ) ? double( n_mov ) / n_mov_good : 0.;
            et_fix[ k_nlayers ] += et_fix[ L ];
            et_mov[ k_nlayers ] += et_mov[ L ];
        }
        const double q_values[ k_nq ] = { mbd_q[ 0 ] + mbd_q[ 1 ], qemu, et_fix[ 0 ], et_fix[ 1 ], et_fix[ 2 ], et_fix[ 3 ],
                                          et_mov[ 0 ], et_mov[ 1 ], et_mov[ 2 ], et_mov[ 3 ] };
        for ( int iq = 0; iq < k_nq; ++iq )
        {
            p2_q[ iq ][ bunch ] -> Fill( cent, zvtx, q_values[ iq ] );
            p2_q[ iq ][ 3 ] -> Fill( cent, zvtx, q_values[ iq ] );
        }

        for ( int ir = 0; ir < k_nr; ++ir )
        {
            const int iR = k_radius_index[ ir ];
            if ( !rc_valid[ iR ] ) { continue; }
            double raw = 0.;
            double rho = 0.;
            double sub1 = 0.;
            int nbad = 0;
            int ntow = 0;
            for ( int L = 0; L < k_nlayers; ++L )
            {
                raw += rc_raw[ iR ][ L ];
                rho += rc_rho[ iR ][ L ];
                sub1 += rc_sub1[ iR ][ L ];
                nbad += rc_nbad[ iR ][ L ];
                ntow += rc_ntow[ iR ][ L ];
            }
            const double mom[ 9 ] = { 1., rho, rho * rho, raw, raw * raw, sub1, sub1 * sub1, double( nbad ), double( ntow ) };
            const int im = ( nbad == 0 ) ? 1 : 2;
            for ( int k = 0; k < 9; ++k )
            {
                for ( const int ib : { bunch, 3 } )
                {
                    h3_mom[ ib ][ 0 ][ ir ] -> Fill( cent, zvtx, k, mom[ k ] );
                    h3_mom[ ib ][ im ][ ir ] -> Fill( cent, zvtx, k, mom[ k ] );
                }
                if ( k < 5 ) { h3_momet[ ir ] -> Fill( et_mov[ k_nlayers ], zvtx, k, mom[ k ] ); }
            }
            if ( iR == 2 )
            {
                const double f_em = ( rc_ntow[ iR ][ 0 ] > 0 ) ? double( rc_nbad[ iR ][ 0 ] ) / rc_ntow[ iR ][ 0 ] : 0.;
                const int n_hc = rc_ntow[ iR ][ 1 ] + rc_ntow[ iR ][ 2 ];
                const double f_hc = ( n_hc > 0 ) ? double( rc_nbad[ iR ][ 1 ] + rc_nbad[ iR ][ 2 ] ) / n_hc : 0.;
                for ( int k = 0; k < 5; ++k )
                {
                    h3_momq[ bunch ] -> Fill( qemu, zvtx, k, mom[ k ] );
                    h3_mombad_em -> Fill( cent, f_em, k, mom[ k ] );
                    h3_mombad_hc -> Fill( cent, f_hc, k, mom[ k ] );
                }
            }
        }
    }
    fout -> cd();
    fout -> Write();
    fout -> Close();
    std::cout << "PPG04ZDep_v2 - OK " << nused << " entries of " << nloop << std::endl;
    return 0;
}

#endif
