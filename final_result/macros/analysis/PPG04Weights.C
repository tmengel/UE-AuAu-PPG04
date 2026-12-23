#ifndef _PPG04WEIGHTS_C_
#define _PPG04WEIGHTS_C_

// PPG04Weights.C -- event weights for one simulation sample from the PPG04WeightInput.C histograms of the
// data and of that sample ( 2026-12-23 ). Scheme of PPG-14: the simulated event stays in its own centrality
// class and carries w = w_z( class, z_vtx ) * w_x( class, E'_T ).
//   w_z: ratio of the unit-normalized z_vtx distributions of data and simulation in the class, capped at
//        z_cap ( 3, as PPG-14 ); 1 cm bins.
//   w_x: ratio of the unit-normalized target E'_T distribution in the class to that of the z-weighted
//        simulation, in bins of x_rebin input bins ( 0: about a tenth of the target RMS of the class ).
//        Bins with fewer than min_entries ( 20 ) simulated events are not used: they take the
//        weight of the nearest used bin ( the end bins outside the used range ). Optional cap x_cap.
//   The product is normalized to mean 1 over the simulated events of the class: no centrality weight.
// Target: "mb" = all data events of the class ( h3_cent_z_x ); "jet" = data events with a jet, E'_T
// without the jet ( h3_cent_z_xjet ), the jet-like target of PPG-14.
//
// Output: h2_zweight ( centrality 1 % bins, z ), h2_xweight ( centrality 1 % bins, E'_T ) for
//         PPG04Hists_v3.C; per class h_ztarget / h_zsim / h_xtarget / h_xsim / h_xsimz / h_xsimw
//         _c<lo>_<hi> ( unit normalized: target, simulation, simulation with w_z, simulation with w_z w_x )
//         for the control figure; ROW lines with the tails.

#include <TFile.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TH3.h>

#include <algorithm>
#include <cmath>
#include <iostream>
#include <string>
#include <vector>

int PPG04Weights( const std::string & data_file = "winput_data.root",
                  const std::string & sim_file  = "winput_sim.root",
                  const std::string & outfile   = "weights.root",
                  const std::string & target    = "mb",
                  const int class_width         = 10,
                  const int x_rebin             = 0,
                  const double z_cap            = 3.,
                  const double x_cap            = 0.,
                  const double min_entries      = 20.,
                  const double min_target       = 0. )
{
    auto * fd = TFile::Open( data_file.c_str() );
    auto * fs = TFile::Open( sim_file.c_str() );
    if ( !fd || fd -> IsZombie() || !fs || fs -> IsZombie() )
    {
        std::cout << "PPG04Weights - cannot open the inputs" << std::endl;
        return 1;
    }
    auto * h3d_all = dynamic_cast< TH3 * >( fd -> Get( "h3_cent_z_x" ) );
    auto * h3d = dynamic_cast< TH3 * >( fd -> Get( target == "jet" ? "h3_cent_z_xjet" : "h3_cent_z_x" ) );
    auto * h3s = dynamic_cast< TH3 * >( fs -> Get( "h3_cent_z_x" ) );
    if ( !h3d || !h3d_all || !h3s || h3d -> GetNbinsZ() != h3s -> GetNbinsZ() || ( target != "mb" && target != "jet" ) )
    {
        std::cout << "PPG04Weights - missing or incompatible histograms" << std::endl;
        return 1;
    }
    if ( h3d -> GetEntries() == 0 )
    {
        std::cout << "PPG04Weights - empty target " << h3d -> GetName() << ": all weights 0" << std::endl;
    }
    const int nz = h3s -> GetNbinsY();
    const int nx_fine = h3s -> GetNbinsZ();
    const double xmax = h3s -> GetZaxis() -> GetBinUpEdge( nx_fine );

    auto * fout = TFile::Open( outfile.c_str(), "RECREATE" );
    auto * h2_zweight = new TH2D( "h2_zweight", ";Centrality [%];z_{vtx} [cm];Weight", 100, 0, 100, nz, -60, 60 );
    auto * h2_xweight = new TH2D( "h2_xweight", ";Centrality [%];#Sigma E'_{T} [GeV];Weight", 100, 0, 100, nx_fine, 0, xmax );

    for ( int clo = 0; clo < 100; clo += class_width )
    {
        const int chi = std::min( 100, clo + class_width );
        const std::string tag = Form( "_c%d_%d", clo, chi );
        // E'_T bin width of the class: x_rebin fine bins, or ( x_rebin <= 0 ) about a tenth of the target RMS
        int rebin = x_rebin;
        if ( rebin <= 0 )
        {
            auto * h_fine = h3d -> ProjectionZ( "h_fine_tmp", clo + 1, chi, 1, nz );
            rebin = std::max( 1, static_cast< int >( 0.1 * h_fine -> GetRMS() / h3s -> GetZaxis() -> GetBinWidth( 1 ) ) );
            while ( nx_fine % rebin != 0 ) { --rebin; }
            delete h_fine;
        }
        const int nx = nx_fine / rebin;
        // z: the z target is always the full data class ( the jet target only changes E'_T )
        auto * h_zt = new TH1D( ( "h_ztarget" + tag ).c_str(), ";z_{vtx} [cm];Probability / 1 cm", nz, -60, 60 );
        auto * h_zs = new TH1D( ( "h_zsim" + tag ).c_str(), ";z_{vtx} [cm];Probability / 1 cm", nz, -60, 60 );
        const char * xt = ";#Sigma E'_{T} [GeV];Probability per bin";
        auto * h_xt = new TH1D( ( "h_xtarget" + tag ).c_str(), xt, nx, 0, xmax );
        auto * h_xs = new TH1D( ( "h_xsim" + tag ).c_str(), xt, nx, 0, xmax );
        auto * h_xsz = new TH1D( ( "h_xsimz" + tag ).c_str(), xt, nx, 0, xmax );
        auto * h_xsw = new TH1D( ( "h_xsimw" + tag ).c_str(), xt, nx, 0, xmax );
        for ( int iz = 1; iz <= nz; ++iz )
        {
            h_zt -> SetBinContent( iz, h3d_all -> Integral( clo + 1, chi, iz, iz, 0, nx_fine + 1 ) );
            h_zs -> SetBinContent( iz, h3s -> Integral( clo + 1, chi, iz, iz, 0, nx_fine + 1 ) );
        }
        const double nsim = h_zs -> Integral();
        const double ndata = h_zt -> Integral();
        if ( nsim <= 0 || ndata <= 0 )
        {
            std::cout << "ROW " << clo << "-" << chi << " empty class: data " << ndata << " sim " << nsim << ", weights 0" << std::endl;
            continue;
        }
        h_zt -> Scale( 1. / ndata );
        h_zs -> Scale( 1. / nsim );
        std::vector< double > wz( nz + 1, 0. );
        double z_capped = 0;
        for ( int iz = 1; iz <= nz; ++iz )
        {
            if ( h_zs -> GetBinContent( iz ) > 0 )
            {
                wz[ iz ] = h_zt -> GetBinContent( iz ) / h_zs -> GetBinContent( iz );
            }
            if ( z_cap > 0 && wz[ iz ] > z_cap )
            {
                z_capped += h_zs -> GetBinContent( iz );
                wz[ iz ] = z_cap;
            }
        }
        // E'_T: target, simulation raw counts, simulation with the z weight
        std::vector< double > count( nx + 1, 0. );
        for ( int ix = 1; ix <= nx; ++ix )
        {
            const int lo = ( ix - 1 ) * rebin + 1;
            const int hi = ix * rebin;
            h_xt -> SetBinContent( ix, h3d -> Integral( clo + 1, chi, 1, nz, lo, hi ) );
            double sum = 0;
            for ( int iz = 1; iz <= nz; ++iz )
            {
                const double n = h3s -> Integral( clo + 1, chi, iz, iz, lo, hi );
                count[ ix ] += n;
                sum += wz[ iz ] * n;
            }
            h_xs -> SetBinContent( ix, count[ ix ] );
            h_xsz -> SetBinContent( ix, sum );
        }
        if ( h_xt -> Integral() <= 0 || h_xsz -> Integral() <= 0 )
        {
            std::cout << "ROW " << clo << "-" << chi << " empty target or simulation in E'_T, weights 0" << std::endl;
            continue;
        }
        // a class with fewer than min_target target events gets no weight ( the user of the file falls back )
        if ( h_xt -> Integral() < min_target )
        {
            std::cout << "ROW " << clo << "-" << chi << " target has " << h_xt -> Integral() << " events, below " << min_target << ", weights 0" << std::endl;
            continue;
        }
        h_xt -> Scale( 1. / h_xt -> Integral() );
        h_xs -> Scale( 1. / h_xs -> Integral() );
        h_xsz -> Scale( 1. / h_xsz -> Integral() );
        std::vector< double > wx( nx + 1, -1. );
        int first = 0;
        int last = 0;
        for ( int ix = 1; ix <= nx; ++ix )
        {
            if ( count[ ix ] >= min_entries && h_xsz -> GetBinContent( ix ) > 0 )
            {
                wx[ ix ] = h_xt -> GetBinContent( ix ) / h_xsz -> GetBinContent( ix );
                if ( first == 0 ) { first = ix; }
                last = ix;
            }
        }
        if ( first == 0 )
        {
            std::cout << "ROW " << clo << "-" << chi << " no E'_T bin with " << min_entries << " simulated events, weights 0" << std::endl;
            continue;
        }
        double uncovered = 0;
        for ( int ix = 1; ix <= nx; ++ix )
        {
            if ( wx[ ix ] < 0 )
            {
                uncovered += h_xt -> GetBinContent( ix );
                int near = std::min( last, std::max( first, ix ) );
                while ( wx[ near ] < 0 ) { --near; }
                wx[ ix ] = wx[ near ];
            }
            if ( x_cap > 0 ) { wx[ ix ] = std::min( wx[ ix ], x_cap ); }
        }
        // normalization to mean 1 over the simulated events of the class, effective entries
        double sw = 0;
        double sw2 = 0;
        for ( int ix = 1; ix <= nx; ++ix )
        {
            for ( int iz = 1; iz <= nz; ++iz )
            {
                const double n = h3s -> Integral( clo + 1, chi, iz, iz, ( ix - 1 ) * rebin + 1, ix * rebin );
                sw += n * wz[ iz ] * wx[ ix ];
                sw2 += n * wz[ iz ] * wz[ iz ] * wx[ ix ] * wx[ ix ];
            }
        }
        const double norm = nsim / sw;
        double wx_max = 0;
        for ( int ix = 1; ix <= nx; ++ix )
        {
            wx[ ix ] *= norm;
            if ( count[ ix ] >= min_entries ) { wx_max = std::max( wx_max, wx[ ix ] ); }
            h_xsw -> SetBinContent( ix, h_xsz -> GetBinContent( ix ) * wx[ ix ] );
            for ( int c = clo + 1; c <= chi; ++c )
            {
                for ( int fine = ( ix - 1 ) * rebin + 1; fine <= ix * rebin; ++fine ) { h2_xweight -> SetBinContent( c, fine, wx[ ix ] ); }
            }
        }
        h_xsw -> Scale( 1. / h_xsw -> Integral() );
        for ( int iz = 1; iz <= nz; ++iz )
        {
            for ( int c = clo + 1; c <= chi; ++c ) { h2_zweight -> SetBinContent( c, iz, wz[ iz ] ); }
        }
        std::cout << "ROW " << clo << "-" << chi << " data " << ndata << " sim " << nsim << " <x> target " << h_xt -> GetMean() << " sim " << h_xs -> GetMean()
                  << " weighted " << h_xsw -> GetMean() << " rms target " << h_xt -> GetRMS() << " weighted " << h_xsw -> GetRMS()
                  << " | sim fraction at the z cap " << z_capped << " target fraction outside used bins " << uncovered << " max w_x " << wx_max
                  << " N_eff / N " << sw * sw / sw2 / nsim << " bin " << rebin * h3s -> GetZaxis() -> GetBinWidth( 1 ) << " GeV" << std::endl;
    }
    fout -> Write();
    fout -> Close();
    std::cout << "PPG04Weights - OK target " << target << ". Wrote " << outfile << std::endl;
    return 0;
}

#endif  // _PPG04WEIGHTS_C_
