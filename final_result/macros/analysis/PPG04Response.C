// PPG04Response.C
// Mean calorimeter response to the HIJING event: reconstructed sum E_T of the towers ( plain sum, no layer
// scales, good towers only ) against the truth sum E_T of the final-state particles with |eta| < 1.1.
// Input: simulation tree files <treedir>/<sample>/ppg04tree_sim_oo_<sample>_NNNNN.root ( tree T, geom ) and the
// summary trees of the same index <sumetdir>/<sample>/ppg04sumet_<sample>_NNNNN.root ( tree X of
// PPG04SumEtFriend.C, same entry order: t_eta, matched ). Files are read directly ( few branches ).
// Output: profiles of the reconstructed sum E_T per layer and in total against the truth sum E_T, for
// |zvtx| < zmax, and the mean fraction of good towers per layer. A straight-line fit gives the response as
// the slope ( noise, pedestal and pileup only move the offset ) ; printed as RESPONSE lines.
// The response is an average over the HIJING particle mix and spectrum ( soft hadrons and photons ), not a
// single-particle response.
#ifndef _PPG04_RESPONSE_C_
#define _PPG04_RESPONSE_C_

#include <TF1.h>
#include <TFile.h>
#include <TProfile.h>
#include <TSystem.h>
#include <TTree.h>

#include <cmath>
#include <iostream>
#include <string>

int PPG04Response( const std::string & treedir  = "",
                   const std::string & sumetdir = "",
                   const std::string & sample   = "hijing",
                   const std::string & outfile  = "response.root",
                   const int first_file         = 0,
                   const int n_files            = 10,
                   const float zmax             = 10.0,
                   const float fit_lo           = 5.0,
                   const float fit_hi           = 80.0 )
{
    const int k_nlayers = 3;
    const int k_neta = 24;
    const int k_nphi = 64;
    const char * layer_name[ 4 ] = { "emcal", "ihcal", "ohcal", "total" };

    auto * fout = TFile::Open( outfile.c_str(), "RECREATE" );
    if ( !fout || fout -> IsZombie() )
    {
        std::cout << "PPG04Response - cannot write " << outfile << std::endl;
        return 1;
    }
    TProfile * p_reco[ 4 ];
    TProfile * p_reco_x[ 4 ];
    for ( int L = 0; L < 4; ++L )
    {
        p_reco[ L ] = new TProfile( Form( "p_reco_%s", layer_name[ L ] ),
                                    ";truth #Sigma E_{T} (|#eta| < 1.1) [GeV];#LT reconstructed #Sigma E_{T} #GT [GeV]", 60, 0.0, 120.0 );
        // regression of the truth sum on the reconstructed sum is not used; second profile: reconstructed sum
        // corrected for the masked towers of the layer
        p_reco_x[ L ] = new TProfile( Form( "p_recocorr_%s", layer_name[ L ] ),
                                      ";truth #Sigma E_{T} (|#eta| < 1.1) [GeV];#LT reconstructed #Sigma E_{T} / f_{good} #GT [GeV]", 60, 0.0, 120.0 );
    }
    auto * p_good = new TProfile( "p_good", ";layer;fraction of good towers", 3, 0.0, 3.0 );

    static float geom_r[ 3 ][ 24 ][ 64 ];
    static float geom_z[ 3 ][ 24 ][ 64 ];
    static UChar_t tower_good[ 3 ][ 24 ][ 64 ];
    static float tower_raw[ 3 ][ 24 ][ 64 ];
    Long64_t n_used = 0;
    int n_read = 0;
    for ( int i = first_file; i < first_file + n_files; ++i )
    {
        const std::string tname = treedir + "/" + sample + "/ppg04tree_sim_oo_" + sample + Form( "_%05d.root", i );
        const std::string xname = sumetdir + "/" + sample + "/ppg04sumet_" + sample + Form( "_%05d.root", i );
        if ( gSystem -> AccessPathName( tname.c_str() ) || gSystem -> AccessPathName( xname.c_str() ) ) { continue; }
        auto * fin = TFile::Open( tname.c_str() );
        auto * fx = TFile::Open( xname.c_str() );
        if ( !fin || fin -> IsZombie() || !fx || fx -> IsZombie() ) { continue; }
        auto * geom = dynamic_cast< TTree * >( fin -> Get( "geom" ) );
        auto * T = dynamic_cast< TTree * >( fin -> Get( "T" ) );
        auto * X = dynamic_cast< TTree * >( fx -> Get( "X" ) );
        if ( !geom || !T || !X || T -> GetEntries() != X -> GetEntries() )
        {
            std::cout << "PPG04Response - skip " << tname << " ( trees missing or of different length )" << std::endl;
            fin -> Close();
            fx -> Close();
            continue;
        }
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
            for ( Long64_t j = 0; j < geom -> GetEntries(); ++j )
            {
                geom -> GetEntry( j );
                geom_r[ layer ][ ieta ][ iphi ] = r;
                geom_z[ layer ][ ieta ][ iphi ] = z;
            }
        }
        float zvtx = -999;
        int evtseq = -1;
        T -> SetBranchStatus( "*", 0 );
        T -> SetBranchStatus( "zvtx", 1 );
        T -> SetBranchStatus( "evtseq", 1 );
        T -> SetBranchStatus( "tower_good", 1 );
        T -> SetBranchStatus( "tower_e_raw", 1 );
        T -> SetBranchAddress( "zvtx", &zvtx );
        T -> SetBranchAddress( "evtseq", &evtseq );
        T -> SetBranchAddress( "tower_good", tower_good );
        T -> SetBranchAddress( "tower_e_raw", tower_raw );
        float t_eta = -1;
        int matched = 0;
        int x_evtseq = -1;
        X -> SetBranchAddress( "t_eta", &t_eta );
        X -> SetBranchAddress( "matched", &matched );
        X -> SetBranchAddress( "evtseq", &x_evtseq );
        const Long64_t n = T -> GetEntries();
        for ( Long64_t j = 0; j < n; ++j )
        {
            T -> GetEntry( j );
            X -> GetEntry( j );
            if ( x_evtseq != evtseq || !matched || std::fabs( zvtx ) > zmax ) { continue; }
            double total = 0;
            double total_corr = 0;
            for ( int L = 0; L < k_nlayers; ++L )
            {
                double sum = 0;
                int n_good = 0;
                for ( int ieta = 0; ieta < k_neta; ++ieta )
                {
                    for ( int iphi = 0; iphi < k_nphi; ++iphi )
                    {
                        if ( !tower_good[ L ][ ieta ][ iphi ] ) { continue; }
                        ++n_good;
                        sum += tower_raw[ L ][ ieta ][ iphi ] / std::cosh( std::asinh( ( geom_z[ L ][ ieta ][ iphi ] - zvtx ) / geom_r[ L ][ ieta ][ iphi ] ) );
                    }
                }
                const double f_good = double( n_good ) / ( k_neta * k_nphi );
                p_good -> Fill( L + 0.5, f_good );
                p_reco[ L ] -> Fill( t_eta, sum );
                if ( f_good > 0 ) { p_reco_x[ L ] -> Fill( t_eta, sum / f_good ); }
                total += sum;
                if ( f_good > 0 ) { total_corr += sum / f_good; }
            }
            p_reco[ 3 ] -> Fill( t_eta, total );
            p_reco_x[ 3 ] -> Fill( t_eta, total_corr );
            ++n_used;
        }
        fin -> Close();
        fx -> Close();
        ++n_read;
    }
    std::cout << "PPG04Response - " << sample << " " << n_read << " files, " << n_used << " events with |zvtx| < " << zmax << std::endl;
    for ( int L = 0; L < 3; ++L )
    {
        std::cout << "GOOD " << layer_name[ L ] << " " << p_good -> GetBinContent( L + 1 ) << std::endl;
    }
    for ( int L = 0; L < 4; ++L )
    {
        for ( auto * p : { p_reco[ L ], p_reco_x[ L ] } )
        {
            TF1 line( "line", "pol1", fit_lo, fit_hi );
            p -> Fit( &line, "QRN" );
            std::cout << "RESPONSE " << p -> GetName() << "  slope " << line.GetParameter( 1 ) << " +- " << line.GetParError( 1 )
                      << "  offset " << line.GetParameter( 0 ) << " +- " << line.GetParError( 0 )
                      << "  chi2/ndf " << line.GetChisquare() << "/" << line.GetNDF() << std::endl;
        }
    }
    fout -> cd();
    fout -> Write();
    fout -> Close();
    std::cout << "PPG04Response - OK. Wrote " << outfile << std::endl;
    return n_used > 0 ? 0 : 1;
}

#endif
