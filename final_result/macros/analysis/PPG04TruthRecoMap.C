#ifndef _PPG04TRUTHRECOMAP_C_
#define _PPG04TRUTHRECOMAP_C_

// PPG04TruthRecoMap.C -- truth sum E_T -> reco sum E'_T map of the HIJING event, 2026-12-28.
// Third step of the PPG-22 form of the event-activity weight ( as in PPG-14, ue_truth_reco_map_v3.C; own code ):
// in slices of the truth sum E_T t of min-bias HIJING the reco E'_T x has mean mu( t ) and width sigma( t );
// smooth forms mu = pol2( t ), sigma^2 = pol2( t ) are fitted, and an event without HIJING-only towers gets
// x_map = mu( t ) + sigma( t ) * g with a unit Gaussian g seeded by the event key.
//
// Two modes:
//   derive ( mapfile does not exist ): infile = min-bias summary files of PPG04SumEtFriend.C ( one file or a list );
//       writes mapfile with f_mu, f_sig2, the slice graphs, h2_x_t, the pooled residual h_res and the closure
//       histograms h2_cent_x ( reco ) and h2_cent_xmap ( smeared truth ), and prints the closure per 10 % class.
//   apply ( mapfile exists ): infile = one summary file; writes outfile with tree "M" ( same order as "X" and "T" ):
//       evtseq, segment, x_map, x_mean ( = mu( t ) ), matched. Unmatched events get x_map = x_mean = -1.
// Slice width: mean and RMS of x, not a Gaussian fit: the residual has a positive tail ( pileup ) on a symmetric
// core ( noise ), and the RMS is what the width of the x distribution inside a centrality class needs.
// Outside the fitted t range sigma is frozen at its value at the edge.

#include <TChain.h>
#include <TF1.h>
#include <TFile.h>
#include <TGraphErrors.h>
#include <TH1D.h>
#include <TH2F.h>
#include <TRandom3.h>
#include <TSystem.h>
#include <TTree.h>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>

namespace PPG04TM
{
    const int k_truth_index = 1;     // t = t_vtx[ 1 ]: IHCal acceptance, as PPG-14
    const int k_min_slice = 50;      // minimum events of a truth slice

    double sigma_of( const TF1 * f_sig2, const double t, const double t_lo, const double t_hi )
    {
        const double s2 = f_sig2 -> Eval( std::min( t_hi, std::max( t_lo, t ) ) );
        return s2 > 0 ? std::sqrt( s2 ) : 0.;
    }

    double gauss_of( const int segment, const int evtseq )
    {
        TRandom3 rng( 1000003u * static_cast< unsigned int >( segment + 1 ) + static_cast< unsigned int >( evtseq ) );
        return rng.Gaus( 0., 1. );
    }
}  // namespace PPG04TM

int PPG04TruthRecoMap( const std::string & infile  = "ppg04sumet.list",
                       const std::string & mapfile = "truthreco_map.root",
                       const std::string & outfile = "ppg04xmap.root",
                       const double t_max          = 300.,
                       const double t_step         = 4. )
{
    using namespace PPG04TM;

    auto * X = new TChain( "X" );
    if ( infile.size() > 5 && infile.substr( infile.size() - 5 ) == ".root" )
    {
        X -> Add( infile.c_str() );
    }
    else
    {
        std::ifstream list( infile );
        std::string line;
        while ( std::getline( list, line ) )
        {
            if ( !line.empty() ) { X -> Add( line.c_str() ); }
        }
    }
    int evtseq = -1;
    int segment = -1;
    int cent_bin = -99;
    int matched = 0;
    float x_raw = 0;
    float t_vtx[ 3 ] = { 0, 0, 0 };
    X -> SetBranchAddress( "evtseq", &evtseq );
    X -> SetBranchAddress( "segment", &segment );
    X -> SetBranchAddress( "cent_bin", &cent_bin );
    X -> SetBranchAddress( "matched", &matched );
    X -> SetBranchAddress( "x_raw", &x_raw );
    X -> SetBranchAddress( "t_vtx", t_vtx );
    const Long64_t nentries = X -> GetEntries();
    if ( nentries < 1 )
    {
        std::cout << "PPG04TruthRecoMap - no entries in " << infile << std::endl;
        return 1;
    }

    const bool apply = !gSystem -> AccessPathName( mapfile.c_str() );
    if ( apply )
    {
        auto * fmap = TFile::Open( mapfile.c_str() );
        auto * f_mu = fmap ? dynamic_cast< TF1 * >( fmap -> Get( "f_mu" ) ) : nullptr;
        auto * f_sig2 = fmap ? dynamic_cast< TF1 * >( fmap -> Get( "f_sig2" ) ) : nullptr;
        if ( !f_mu || !f_sig2 )
        {
            std::cout << "PPG04TruthRecoMap - no map in " << mapfile << std::endl;
            return 1;
        }
        const double t_lo = f_sig2 -> GetXmin();
        const double t_hi = f_sig2 -> GetXmax();
        auto * fout = TFile::Open( ( outfile + ".tmp" ).c_str(), "RECREATE" );
        if ( !fout || fout -> IsZombie() )
        {
            std::cout << "PPG04TruthRecoMap - cannot open " << outfile << ".tmp" << std::endl;
            return 1;
        }
        auto * M = new TTree( "M", "mapped sum E'_T of the HIJING event" );
        float x_map = -1;
        float x_mean = -1;
        M -> Branch( "evtseq", &evtseq, "evtseq/I" );
        M -> Branch( "segment", &segment, "segment/I" );
        M -> Branch( "matched", &matched, "matched/I" );
        M -> Branch( "x_map", &x_map, "x_map/F" );
        M -> Branch( "x_mean", &x_mean, "x_mean/F" );
        Long64_t n_matched = 0;
        for ( Long64_t i = 0; i < nentries; ++i )
        {
            X -> GetEntry( i );
            x_map = -1;
            x_mean = -1;
            if ( matched )
            {
                const double t = t_vtx[ k_truth_index ];
                x_mean = f_mu -> Eval( t );
                x_map = x_mean + sigma_of( f_sig2, t, t_lo, t_hi ) * gauss_of( segment, evtseq );
                ++n_matched;
            }
            M -> Fill();
        }
        fout -> cd();
        M -> Write();
        fout -> Close();
        if ( std::rename( ( outfile + ".tmp" ).c_str(), outfile.c_str() ) != 0 )
        {
            std::cout << "PPG04TruthRecoMap - cannot rename the output to " << outfile << std::endl;
            return 1;
        }
        std::cout << "PPG04TruthRecoMap - OK applied to " << nentries << " entries, matched " << n_matched << ". Wrote " << outfile << std::endl;
        return 0;
    }

    // derive
    const int nslices = static_cast< int >( t_max / t_step );
    std::vector< double > sum_n( nslices, 0. );
    std::vector< double > sum_t( nslices, 0. );
    std::vector< double > sum_x( nslices, 0. );
    std::vector< double > sum_xx( nslices, 0. );
    auto * fout = TFile::Open( ( mapfile + ".tmp" ).c_str(), "RECREATE" );
    if ( !fout || fout -> IsZombie() )
    {
        std::cout << "PPG04TruthRecoMap - cannot open " << mapfile << ".tmp" << std::endl;
        return 1;
    }
    auto * h2_x_t = new TH2F( "h2_x_t", ";truth #Sigma E_{T} [GeV];reco #Sigma E'_{T} [GeV]", 150, 0., t_max, 180, -60., 1.2 * t_max );
    for ( Long64_t i = 0; i < nentries; ++i )
    {
        X -> GetEntry( i );
        if ( !matched ) { continue; }
        const double t = t_vtx[ k_truth_index ];
        h2_x_t -> Fill( t, x_raw );
        const int s = static_cast< int >( t / t_step );
        if ( s < 0 || s >= nslices ) { continue; }
        sum_n[ s ] += 1;
        sum_t[ s ] += t;
        sum_x[ s ] += x_raw;
        sum_xx[ s ] += 1. * x_raw * x_raw;
    }
    auto * g_mu = new TGraphErrors();
    auto * g_sig2 = new TGraphErrors();
    g_mu -> SetName( "g_mu" );
    g_sig2 -> SetName( "g_sig2" );
    // merge neighboring slices until the minimum is reached
    double n = 0;
    double st = 0;
    double sx = 0;
    double sxx = 0;
    for ( int s = 0; s < nslices; ++s )
    {
        n += sum_n[ s ];
        st += sum_t[ s ];
        sx += sum_x[ s ];
        sxx += sum_xx[ s ];
        if ( n < k_min_slice ) { continue; }
        const double mean = sx / n;
        const double var = sxx / n - mean * mean;
        const int p = g_mu -> GetN();
        g_mu -> SetPoint( p, st / n, mean );
        g_mu -> SetPointError( p, 0., std::sqrt( var / n ) );
        g_sig2 -> SetPoint( p, st / n, var );
        g_sig2 -> SetPointError( p, 0., var * std::sqrt( 2. / n ) );
        n = st = sx = sxx = 0;
    }
    if ( g_mu -> GetN() < 4 )
    {
        std::cout << "PPG04TruthRecoMap - fewer than 4 truth slices" << std::endl;
        return 1;
    }
    const double t_lo = g_mu -> GetX()[ 0 ];
    const double t_hi = g_mu -> GetX()[ g_mu -> GetN() - 1 ];
    auto * f_mu = new TF1( "f_mu", "pol2", 0., t_max );
    auto * f_sig2 = new TF1( "f_sig2", "pol2", t_lo, t_hi );
    g_mu -> Fit( f_mu, "Q0", "", t_lo, t_hi );
    g_sig2 -> Fit( f_sig2, "Q0", "", t_lo, t_hi );

    // closure: smeared truth against reco, per centrality percentile; pooled residual
    auto * h2_cent_x = new TH2F( "h2_cent_x", ";centrality [%];reco #Sigma E'_{T} [GeV]", 100, 0., 100., 720, -60., 300. );
    auto * h2_cent_xmap = new TH2F( "h2_cent_xmap", ";centrality [%];mapped #Sigma E'_{T} [GeV]", 100, 0., 100., 720, -60., 300. );
    auto * h_res = new TH1D( "h_res", ";x - #mu( t ) [GeV];Events / 0.5 GeV", 400, -100., 100. );
    for ( Long64_t i = 0; i < nentries; ++i )
    {
        X -> GetEntry( i );
        if ( !matched ) { continue; }
        const double t = t_vtx[ k_truth_index ];
        const double mu = f_mu -> Eval( t );
        h_res -> Fill( x_raw - mu );
        if ( cent_bin < 0 || cent_bin >= 100 ) { continue; }
        h2_cent_x -> Fill( cent_bin + 0.5, x_raw );
        h2_cent_xmap -> Fill( cent_bin + 0.5, mu + sigma_of( f_sig2, t, t_lo, t_hi ) * gauss_of( segment, evtseq ) );
    }
    std::cout << "PPG04TruthRecoMap - " << nentries << " entries, " << g_mu -> GetN() << " truth slices, t = " << t_lo << " to " << t_hi << " GeV" << std::endl;
    std::cout << "  mu( t )      = " << f_mu -> GetParameter( 0 ) << " + " << f_mu -> GetParameter( 1 ) << " t + " << f_mu -> GetParameter( 2 )
              << " t^2, chi2 / ndf " << f_mu -> GetChisquare() << " / " << f_mu -> GetNDF() << std::endl;
    std::cout << "  sigma^2( t ) = " << f_sig2 -> GetParameter( 0 ) << " + " << f_sig2 -> GetParameter( 1 ) << " t + " << f_sig2 -> GetParameter( 2 )
              << " t^2, chi2 / ndf " << f_sig2 -> GetChisquare() << " / " << f_sig2 -> GetNDF() << std::endl;
    std::cout << "  sigma at t = " << t_lo << ", 50, " << t_hi << " GeV: " << sigma_of( f_sig2, t_lo, t_lo, t_hi ) << ", " << sigma_of( f_sig2, 50., t_lo, t_hi )
              << ", " << sigma_of( f_sig2, t_hi, t_lo, t_hi ) << " GeV; pooled residual mean " << h_res -> GetMean() << ", RMS " << h_res -> GetRMS()
              << ", skewness " << h_res -> GetSkewness() << std::endl;
    std::cout << "  closure, class: events, mean reco / mapped, RMS reco / mapped [GeV]" << std::endl;
    for ( int c = 0; c < 10; ++c )
    {
        auto * a = h2_cent_x -> ProjectionY( "a", 10 * c + 1, 10 * c + 10 );
        auto * b = h2_cent_xmap -> ProjectionY( "b", 10 * c + 1, 10 * c + 10 );
        std::cout << "  ROW " << 10 * c << "-" << 10 * c + 10 << " % " << a -> GetEntries() << " " << a -> GetMean() << " " << b -> GetMean() << " "
                  << a -> GetRMS() << " " << b -> GetRMS() << std::endl;
        delete a;
        delete b;
    }
    fout -> cd();
    g_mu -> Write();
    g_sig2 -> Write();
    f_mu -> Write();
    f_sig2 -> Write();
    fout -> Write();
    fout -> Close();
    if ( std::rename( ( mapfile + ".tmp" ).c_str(), mapfile.c_str() ) != 0 )
    {
        std::cout << "PPG04TruthRecoMap - cannot rename the output to " << mapfile << std::endl;
        return 1;
    }
    std::cout << "PPG04TruthRecoMap - OK derived. Wrote " << mapfile << std::endl;
    return 0;
}

#endif  // _PPG04TRUTHRECOMAP_C_
