// PPG04TruthRecoMap_v3.C ( 2026-12-29 ): PPG04TruthRecoMap_v2.C with the centrality classes corrected.
// Centrality fix: cent_bin of CentralityReco is 1-100 ( 1 = most central percentile ). v2 treated it as
// 0-based, so every class was one percentile too peripheral. Here: valid range 1-100,
// class = ( cent_bin - 1 ) / 10 in the derivation, the closure and the application; h2_cent_x* filled at cent_bin - 0.5.
// Nothing else is changed.
// A map file derived with v2 is in the old convention ( class c = cent_bin 10c .. 10c+9 ): do not apply it with v3,
// derive the map again with v3.
//
#ifndef _PPG04TRUTHRECOMAP_V3_C_
#define _PPG04TRUTHRECOMAP_V3_C_

// PPG04TruthRecoMap_v3.C -- truth sum E_T -> reco sum E'_T map of the HIJING event per centrality class, 2026-12-28.
// v1 used one map mu( t ), sigma( t ) for all events and a Gaussian residual: the mapped width was 5-20 % too
// large inside a class and 10-17 % of the peripheral events came out below zero, because the residual x - mu( t )
// is correlated with the MBD class and positively skewed. v2 ( Tanner, 2026-12-28 ):
//   - per 10 % class c of the min-bias HIJING event: mu_c( t ) = pol1 ( the t range of a class is narrow ),
//   - residual r = x - mu_c( t ) drawn from the measured residual distribution of the class ( h_res_c<c>, inverse
//     CDF with a uniform number seeded by the event key ): keeps the skewness, no Gaussian tail below zero.
// The class is the one of the HIJING event alone. For a Jet sample that is the class of the min-bias partner event
// ( same HIJING event, same evtseq, summary file of the hijing sample with the same index = partner file ), not
// the class of the Jet event, which is about 8 percentiles more central ( the PYTHIA event adds MBD charge ).
// A Jet event without a partner with a class ( about 11 %: the HIJING event alone fails the min-bias selection )
// gets the most peripheral class ( cls_src = 0 ).
//
// Two modes:
//   derive ( mapfile does not exist ): infile = min-bias summary files of PPG04SumEtFriend_v2.C ( file or list );
//       writes f_mu_c<c>, g_mu_c<c>, h_res_c<c>, closure histograms; prints per class mean, RMS, skewness and the
//       fraction below zero of reco and mapped x. Even evtseq derive the map, the closure uses odd evtseq.
//   apply ( mapfile exists ): infile = one summary file, partner = hijing summary file of the same index ( "" or
//       "none": the class of the event itself ); writes outfile with tree "M" ( same order as "X" ): evtseq, segment,
//       matched, x_map, x_mean, cls, cls_src ( 1 partner or own class, 0 fallback ).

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
#include <map>
#include <string>
#include <vector>

namespace PPG04TM2
{
    const int k_truth_index = 1;     // t = t_vtx[ 1 ]: IHCal acceptance, as PPG-14
    const int k_min_slice = 200;     // minimum events of a truth slice
    const int k_classes = 10;
    const int k_res_bins = 1200;     // residual histogram: 0.25 GeV bins
    const double k_res_min = -100.;
    const double k_res_max = 200.;

    double uniform_of( const int segment, const int evtseq )
    {
        TRandom3 rng( 1000003u * static_cast< unsigned int >( segment + 1 ) + static_cast< unsigned int >( evtseq ) );
        return rng.Uniform();
    }

    // inverse CDF of a histogram, linear inside the bin
    struct Sampler
    {
        std::vector< double > cdf;
        double lo { 0 };
        double width { 1 };

        void set( const TH1D * h )
        {
            const int n = h -> GetNbinsX();
            lo = h -> GetXaxis() -> GetXmin();
            width = h -> GetXaxis() -> GetBinWidth( 1 );
            cdf.assign( n + 1, 0. );
            for ( int i = 1; i <= n; ++i ) { cdf[ i ] = cdf[ i - 1 ] + h -> GetBinContent( i ); }
            const double total = cdf[ n ];
            for ( auto & v : cdf ) { v = total > 0 ? v / total : 0.; }
        }

        double draw( const double u ) const
        {
            const auto it = std::upper_bound( cdf.begin(), cdf.end(), u );
            int i = static_cast< int >( it - cdf.begin() ) - 1;
            i = std::max( 0, std::min( static_cast< int >( cdf.size() ) - 2, i ) );
            const double d = cdf[ i + 1 ] - cdf[ i ];
            return lo + width * ( i + ( d > 0 ? ( u - cdf[ i ] ) / d : 0.5 ) );
        }
    };
}  // namespace PPG04TM2

int PPG04TruthRecoMap_v3( const std::string & infile  = "ppg04sumet.list",
                          const std::string & mapfile = "truthreco_map_v2.root",
                          const std::string & outfile = "ppg04xmap.root",
                          const std::string & partner = "",
                          const double t_max          = 300.,
                          const double t_step         = 2. )
{
    using namespace PPG04TM2;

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
        std::cout << "PPG04TruthRecoMap_v3 - no entries in " << infile << std::endl;
        return 1;
    }

    const bool apply = !gSystem -> AccessPathName( mapfile.c_str() );
    if ( apply )
    {
        auto * fmap = TFile::Open( mapfile.c_str() );
        std::vector< TF1 * > f_mu( k_classes, nullptr );
        std::vector< Sampler > sampler( k_classes );
        for ( int c = 0; c < k_classes; ++c )
        {
            f_mu[ c ] = fmap ? dynamic_cast< TF1 * >( fmap -> Get( Form( "f_mu_c%d", c ) ) ) : nullptr;
            auto * h = fmap ? dynamic_cast< TH1D * >( fmap -> Get( Form( "h_res_c%d", c ) ) ) : nullptr;
            if ( !f_mu[ c ] || !h )
            {
                std::cout << "PPG04TruthRecoMap_v3 - no map of class " << c << " in " << mapfile << std::endl;
                return 1;
            }
            sampler[ c ].set( h );
        }
        // class of the HIJING event alone, from the partner file
        const bool have_partner = !partner.empty() && partner != "none";
        std::map< int, int > partner_cent;
        if ( have_partner )
        {
            auto * fp = TFile::Open( partner.c_str() );
            auto * P = fp ? dynamic_cast< TTree * >( fp -> Get( "X" ) ) : nullptr;
            if ( !P )
            {
                std::cout << "PPG04TruthRecoMap_v3 - no tree X in " << partner << std::endl;
                return 1;
            }
            int p_evtseq = -1;
            int p_cent = -99;
            P -> SetBranchAddress( "evtseq", &p_evtseq );
            P -> SetBranchAddress( "cent_bin", &p_cent );
            for ( Long64_t i = 0; i < P -> GetEntries(); ++i )
            {
                P -> GetEntry( i );
                if ( !partner_cent.emplace( p_evtseq, p_cent ).second )
                {
                    std::cout << "PPG04TruthRecoMap_v3 - evtseq " << p_evtseq << " twice in " << partner << std::endl;
                    return 1;
                }
            }
        }
        auto * fout = TFile::Open( ( outfile + ".tmp" ).c_str(), "RECREATE" );
        if ( !fout || fout -> IsZombie() )
        {
            std::cout << "PPG04TruthRecoMap_v3 - cannot open " << outfile << ".tmp" << std::endl;
            return 1;
        }
        auto * M = new TTree( "M", "mapped sum E'_T of the HIJING event, map per centrality class" );
        float x_map = -1;
        float x_mean = -1;
        int cls = -1;
        int cls_src = 0;
        M -> Branch( "evtseq", &evtseq, "evtseq/I" );
        M -> Branch( "segment", &segment, "segment/I" );
        M -> Branch( "matched", &matched, "matched/I" );
        M -> Branch( "x_map", &x_map, "x_map/F" );
        M -> Branch( "x_mean", &x_mean, "x_mean/F" );
        M -> Branch( "cls", &cls, "cls/I" );
        M -> Branch( "cls_src", &cls_src, "cls_src/I" );
        Long64_t n_matched = 0;
        Long64_t n_fallback = 0;
        for ( Long64_t i = 0; i < nentries; ++i )
        {
            X -> GetEntry( i );
            x_map = -1;
            x_mean = -1;
            cls = -1;
            cls_src = 0;
            if ( matched )
            {
                int cent = cent_bin;
                if ( have_partner )
                {
                    const auto it = partner_cent.find( evtseq );
                    cent = it != partner_cent.end() ? it -> second : -99;
                }
                if ( cent >= 1 && cent <= 100 )
                {
                    cls = ( cent - 1 ) / 10;
                    cls_src = 1;
                }
                else
                {
                    cls = k_classes - 1;
                    ++n_fallback;
                }
                const double t = t_vtx[ k_truth_index ];
                x_mean = f_mu[ cls ] -> Eval( t );
                x_map = x_mean + sampler[ cls ].draw( uniform_of( segment, evtseq ) );
                ++n_matched;
            }
            M -> Fill();
        }
        fout -> cd();
        M -> Write();
        fout -> Close();
        if ( std::rename( ( outfile + ".tmp" ).c_str(), outfile.c_str() ) != 0 )
        {
            std::cout << "PPG04TruthRecoMap_v3 - cannot rename the output to " << outfile << std::endl;
            return 1;
        }
        std::cout << "PPG04TruthRecoMap_v3 - OK applied to " << nentries << " entries, matched " << n_matched << ", class fallback " << n_fallback
                  << ". Wrote " << outfile << std::endl;
        return 0;
    }

    // derive: even evtseq
    const int nslices = static_cast< int >( t_max / t_step );
    std::vector< std::vector< double > > sum_n( k_classes, std::vector< double >( nslices, 0. ) );
    auto sum_t = sum_n;
    auto sum_x = sum_n;
    auto sum_xx = sum_n;
    auto * fout = TFile::Open( ( mapfile + ".tmp" ).c_str(), "RECREATE" );
    if ( !fout || fout -> IsZombie() )
    {
        std::cout << "PPG04TruthRecoMap_v3 - cannot open " << mapfile << ".tmp" << std::endl;
        return 1;
    }
    for ( Long64_t i = 0; i < nentries; ++i )
    {
        X -> GetEntry( i );
        if ( !matched || evtseq % 2 != 0 || cent_bin < 1 || cent_bin > 100 ) { continue; }
        const double t = t_vtx[ k_truth_index ];
        const int s = static_cast< int >( t / t_step );
        if ( s < 0 || s >= nslices ) { continue; }
        const int c = ( cent_bin - 1 ) / 10;
        sum_n[ c ][ s ] += 1;
        sum_t[ c ][ s ] += t;
        sum_x[ c ][ s ] += x_raw;
        sum_xx[ c ][ s ] += 1. * x_raw * x_raw;
    }
    std::vector< TF1 * > f_mu( k_classes, nullptr );
    std::vector< TH1D * > h_res( k_classes, nullptr );
    for ( int c = 0; c < k_classes; ++c )
    {
        auto * g_mu = new TGraphErrors();
        g_mu -> SetName( Form( "g_mu_c%d", c ) );
        double n = 0;
        double st = 0;
        double sx = 0;
        double sxx = 0;
        for ( int s = 0; s < nslices; ++s )
        {
            n += sum_n[ c ][ s ];
            st += sum_t[ c ][ s ];
            sx += sum_x[ c ][ s ];
            sxx += sum_xx[ c ][ s ];
            if ( n < k_min_slice ) { continue; }
            const double mean = sx / n;
            const double var = sxx / n - mean * mean;
            const int p = g_mu -> GetN();
            g_mu -> SetPoint( p, st / n, mean );
            g_mu -> SetPointError( p, 0., std::sqrt( var / n ) );
            n = st = sx = sxx = 0;
        }
        if ( g_mu -> GetN() < 3 )
        {
            std::cout << "PPG04TruthRecoMap_v3 - class " << c << ": fewer than 3 truth slices" << std::endl;
            return 1;
        }
        f_mu[ c ] = new TF1( Form( "f_mu_c%d", c ), "pol1", 0., t_max );
        g_mu -> Fit( f_mu[ c ], "Q0" );
        h_res[ c ] = new TH1D( Form( "h_res_c%d", c ), ";x - #mu_{c}( t ) [GeV];Events / 0.25 GeV", k_res_bins, k_res_min, k_res_max );
        fout -> cd();
        g_mu -> Write();
        f_mu[ c ] -> Write();
    }
    for ( Long64_t i = 0; i < nentries; ++i )
    {
        X -> GetEntry( i );
        if ( !matched || evtseq % 2 != 0 || cent_bin < 1 || cent_bin > 100 ) { continue; }
        const int c = ( cent_bin - 1 ) / 10;
        h_res[ c ] -> Fill( x_raw - f_mu[ c ] -> Eval( t_vtx[ k_truth_index ] ) );
    }
    std::vector< Sampler > sampler( k_classes );
    for ( int c = 0; c < k_classes; ++c ) { sampler[ c ].set( h_res[ c ] ); }

    // closure on odd evtseq
    auto * h2_cent_x = new TH2F( "h2_cent_x", ";centrality [%];reco #Sigma E'_{T} [GeV]", 100, 0., 100., 1440, -60., 300. );
    auto * h2_cent_xmap = new TH2F( "h2_cent_xmap", ";centrality [%];mapped #Sigma E'_{T} [GeV]", 100, 0., 100., 1440, -60., 300. );
    for ( Long64_t i = 0; i < nentries; ++i )
    {
        X -> GetEntry( i );
        if ( !matched || evtseq % 2 == 0 || cent_bin < 1 || cent_bin > 100 ) { continue; }
        const int c = ( cent_bin - 1 ) / 10;
        h2_cent_x -> Fill( cent_bin - 0.5, x_raw );
        h2_cent_xmap -> Fill( cent_bin - 0.5, f_mu[ c ] -> Eval( t_vtx[ k_truth_index ] ) + sampler[ c ].draw( uniform_of( segment, evtseq ) ) );
    }
    std::cout << "PPG04TruthRecoMap_v3 - " << nentries << " entries" << std::endl;
    std::cout << "  class: mu_c( t ) = p0 + p1 t, chi2 / ndf, residual RMS, skewness" << std::endl;
    for ( int c = 0; c < k_classes; ++c )
    {
        std::cout << "  MAP " << 10 * c << "-" << 10 * c + 10 << " % " << f_mu[ c ] -> GetParameter( 0 ) << " " << f_mu[ c ] -> GetParameter( 1 ) << " "
                  << f_mu[ c ] -> GetChisquare() << " / " << f_mu[ c ] -> GetNDF() << " " << h_res[ c ] -> GetRMS() << " " << h_res[ c ] -> GetSkewness() << std::endl;
    }
    std::cout << "  closure ( odd evtseq ), class: events, mean reco / mapped, RMS reco / mapped [GeV], skewness reco / mapped, fraction below 0 reco / mapped"
              << std::endl;
    for ( int c = 0; c < k_classes; ++c )
    {
        auto * a = h2_cent_x -> ProjectionY( "a", 10 * c + 1, 10 * c + 10 );
        auto * b = h2_cent_xmap -> ProjectionY( "b", 10 * c + 1, 10 * c + 10 );
        const int zero = a -> GetXaxis() -> FindBin( -1e-6 );
        std::cout << "  ROW " << 10 * c << "-" << 10 * c + 10 << " % " << a -> GetEntries() << " " << a -> GetMean() << " " << b -> GetMean() << " "
                  << a -> GetRMS() << " " << b -> GetRMS() << " " << a -> GetSkewness() << " " << b -> GetSkewness() << " "
                  << a -> Integral( 0, zero ) / a -> Integral( 0, -1 ) << " " << b -> Integral( 0, zero ) / b -> Integral( 0, -1 ) << std::endl;
        delete a;
        delete b;
    }
    fout -> cd();
    fout -> Write();
    fout -> Close();
    if ( std::rename( ( mapfile + ".tmp" ).c_str(), mapfile.c_str() ) != 0 )
    {
        std::cout << "PPG04TruthRecoMap_v3 - cannot rename the output to " << mapfile << std::endl;
        return 1;
    }
    std::cout << "PPG04TruthRecoMap_v3 - OK derived. Wrote " << mapfile << std::endl;
    return 0;
}

#endif  // _PPG04TRUTHRECOMAP_V3_C_
