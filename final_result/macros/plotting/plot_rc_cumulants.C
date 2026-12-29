// plot_rc_cumulants.C
// Third and fourth cumulants of the random-cone delta E_T distribution against centrality, from the output of
// the histogram pass ( PPG04Hists_v2.C data, PPG04Hists_v3.C weighted simulation; one merged file each ).
//   plots/rc/rc_skew_<tag>_<species>_r0X.pdf       skewness gamma_1 = kappa_3 / kappa_2^1.5
//   plots/rc/rc_kurt_<tag>_<species>_r0X.pdf       excess kurtosis gamma_2 = kappa_4 / kappa_2^2, with the Gamma
//                                                  relation gamma_2 = 1.5 gamma_1^2 evaluated with the measured gamma_1
//   plots/rc/rc_k3k2_<tag>_<species>.pdf           kappa_3 / kappa_2 [GeV] for R = 0.2, 0.4, 0.6
//   plots/rc/rc_k4k3_<tag>_<species>.pdf           kappa_4 / kappa_3 [GeV]
// Series: cones in data, shuffled-tower cones in data ( same single-tower distribution, no tower-tower
// correlation ), cones in weighted HIJING.
// Why the ratios: for a sum of independent sources of energy e, kappa_n = N <e^n>, so kappa_3 / kappa_2 =
// <e^3> / <e^2> and kappa_4 / kappa_3 = <e^4> / <e^3> do not depend on the number of sources ( centrality, R ).
// Gaussian tower noise adds to kappa_2 only: kappa_4 / kappa_3 is free of it. A Gamma distribution of scale
// theta has kappa_2 / mean = theta, kappa_3 / kappa_2 = 2 theta, kappa_4 / kappa_3 = 3 theta.
// The moments are taken about the mean of each 1 % centrality bin and kappa_4 = < m_4 - 3 m_2^2 > is averaged
// over the 1 % bins of the class, so the change of the width inside a 10 % class ( a scale mixture, which
// would add 3 Var( sigma^2 ) to kappa_4 ) does not enter.
// Uncertainties: first-order ( delta method ) from the moments up to the eighth, with the number of events
// ( entries / cones per event; effective entries for the weighted simulation ) as the sample size, since the
// cones of one event are not independent. Each point is printed ( lines starting with CUM ).
#ifndef _PLOT_RC_CUMULANTS_C_
#define _PLOT_RC_CUMULANTS_C_

#include "sphenix_plot.h"

#include <TFile.h>
#include <TGraph.h>
#include <TGraphErrors.h>
#include <TH1.h>
#include <TH2.h>

#include <cmath>
#include <iostream>
#include <string>
#include <vector>

namespace RcCumulants
{
    const int k_step = 10;
    const int k_max = 80;

    struct Result
    {
        double n { 0 };
        double sigma { 0 };
        double val[ 4 ] { 0, 0, 0, 0 };  // gamma_1, gamma_2, kappa_3 / kappa_2, kappa_4 / kappa_3
        double err[ 4 ] { 0, 0, 0, 0 };
    };

    // h2: ( centrality in 1 % bins, delta E_T ); class = x bins first ... last
    inline Result Cumulants( TH2 * h2, const int first, const int last, const double cones_per_event )
    {
        Result r;
        double sumw = 0;
        double sumw2 = 0;
        double mu[ 9 ] = { 1, 0, 0, 0, 0, 0, 0, 0, 0 };
        double m2_sq = 0;
        const int ny = h2 -> GetNbinsY();
        for ( int bx = first; bx <= last; ++bx )
        {
            double w_bin = 0;
            double mean = 0;
            for ( int by = 1; by <= ny; ++by )
            {
                const double w = h2 -> GetBinContent( bx, by );
                const double e = h2 -> GetBinError( bx, by );
                w_bin += w;
                sumw2 += e * e;
                mean += w * h2 -> GetYaxis() -> GetBinCenter( by );
            }
            if ( w_bin <= 0 ) { continue; }
            mean /= w_bin;
            double m2_bin = 0;
            for ( int by = 1; by <= ny; ++by )
            {
                const double w = h2 -> GetBinContent( bx, by );
                if ( w == 0 ) { continue; }
                const double d = h2 -> GetYaxis() -> GetBinCenter( by ) - mean;
                double p = d;
                for ( int j = 2; j <= 8; ++j )
                {
                    p *= d;
                    mu[ j ] += w * p;
                }
                m2_bin += w * d * d;
            }
            m2_sq += m2_bin * m2_bin / w_bin;
            sumw += w_bin;
        }
        if ( sumw <= 0 || sumw2 <= 0 ) { return r; }
        for ( int j = 2; j <= 8; ++j ) { mu[ j ] /= sumw; }
        m2_sq /= sumw;
        r.n = sumw * sumw / sumw2 / cones_per_event;
        r.sigma = std::sqrt( mu[ 2 ] );
        // covariance of the sample central moments m_2, m_3, m_4 ( first order )
        double cov[ 3 ][ 3 ];
        for ( int j = 2; j <= 4; ++j )
        {
            for ( int k = 2; k <= 4; ++k )
            {
                cov[ j - 2 ][ k - 2 ] = ( mu[ j + k ] - mu[ j ] * mu[ k ] + j * k * mu[ 2 ] * mu[ j - 1 ] * mu[ k - 1 ] - j * mu[ j - 1 ] * mu[ k + 1 ] -
                                          k * mu[ j + 1 ] * mu[ k - 1 ] ) /
                                        r.n;
            }
        }
        const double m2 = mu[ 2 ];
        const double m3 = mu[ 3 ];
        const double m4 = mu[ 4 ];
        const double k4 = m4 - 3 * m2_sq;
        r.val[ 0 ] = m3 / std::pow( m2, 1.5 );
        r.val[ 1 ] = k4 / ( m2 * m2 );
        r.val[ 2 ] = m3 / m2;
        r.val[ 3 ] = k4 / m3;
        const double grad[ 4 ][ 3 ] = { { -1.5 * m3 / std::pow( m2, 2.5 ), 1. / std::pow( m2, 1.5 ), 0. },
                                        { -2. * m4 / ( m2 * m2 * m2 ), 0., 1. / ( m2 * m2 ) },
                                        { -m3 / ( m2 * m2 ), 1. / m2, 0. },
                                        { -6. * m2 / m3, -k4 / ( m3 * m3 ), 1. / m3 } };
        for ( int q = 0; q < 4; ++q )
        {
            double var = 0;
            for ( int j = 0; j < 3; ++j )
            {
                for ( int k = 0; k < 3; ++k ) { var += grad[ q ][ j ] * grad[ q ][ k ] * cov[ j ][ k ]; }
            }
            r.err[ q ] = std::sqrt( std::max( 0., var ) );
        }
        return r;
    }

    // graphs of the four quantities against centrality; empty vector if the histogram is missing
    inline std::vector< TGraphErrors * > Graphs( TDirectory * dir, const std::string & name, const std::string & print_tag, const double offset )
    {
        std::vector< TGraphErrors * > g;
        auto * h2 = dynamic_cast< TH2 * >( dir -> Get( name.c_str() ) );
        if ( !h2 ) { return g; }
        for ( int q = 0; q < 4; ++q ) { g.push_back( new TGraphErrors() ); }
        for ( int c = 0; c < k_max; c += k_step )
        {
            const auto r = Cumulants( h2, c + 1, c + k_step, 10. );
            if ( r.n <= 0 ) { continue; }
            std::cout << "CUM " << print_tag << " " << name << " " << c << "-" << c + k_step << " n " << r.n << " sigma " << r.sigma << " g1 " << r.val[ 0 ]
                      << " +- " << r.err[ 0 ] << " g2 " << r.val[ 1 ] << " +- " << r.err[ 1 ] << " k3/k2 " << r.val[ 2 ] << " +- " << r.err[ 2 ] << " k4/k3 "
                      << r.val[ 3 ] << " +- " << r.err[ 3 ] << " g2/g1^2 " << r.val[ 1 ] / ( r.val[ 0 ] * r.val[ 0 ] ) << std::endl;
            for ( int q = 0; q < 4; ++q )
            {
                const int i = g[ q ] -> GetN();
                g[ q ] -> SetPoint( i, c + 0.5 * k_step + offset, r.val[ q ] );
                g[ q ] -> SetPointError( i, 0., r.err[ q ] );
            }
        }
        return g;
    }

    inline void Style( TGraph * g, const int color, const int marker )
    {
        g -> SetMarkerStyle( marker );
        g -> SetMarkerColor( color );
        g -> SetLineColor( color );
        g -> SetMarkerSize( marker == 33 || marker == 27 ? 1.6 : 1.1 );
        g -> SetLineWidth( 2 );
    }

    inline double Max( const std::vector< TGraph * > & graphs )
    {
        double ymax = 0;
        for ( auto * g : graphs )
        {
            for ( int i = 0; i < g -> GetN(); ++i ) { ymax = std::max( ymax, g -> GetY()[ i ] ); }
        }
        return ymax;
    }
}  // namespace RcCumulants

int plot_rc_cumulants( const std::string & data_file = "ppg04hists_data.root",
                       const std::string & sim_file = "ppg04hists_sim_hijing.root",
                       const std::string & species = "auau",
                       const std::string & tag = "final",
                       const std::string & set = "rho",
                       const std::string & outdir = "plots/rc" )
{
    using namespace RcCumulants;
    PlotUtils::SetStyle();
    auto * fd = TFile::Open( data_file.c_str() );
    auto * fs = TFile::Open( sim_file.c_str() );
    if ( !fd || fd -> IsZombie() || !fs || fs -> IsZombie() )
    {
        std::cout << "plot_rc_cumulants - cannot open the inputs" << std::endl;
        return 1;
    }
    auto * dd = dynamic_cast< TDirectory * >( fd -> Get( "z60" ) );
    auto * ds = dynamic_cast< TDirectory * >( fs -> Get( "z60" ) );
    if ( !dd || !ds )
    {
        std::cout << "plot_rc_cumulants - no z60 directory" << std::endl;
        return 1;
    }
    const std::string system = ( species == "auau" ) ? "Au+Au #sqrt{s_{NN}} = 200 GeV" : "O+O #sqrt{s_{NN}} = 200 GeV";
    const std::string method = ( set == "rho" ) ? ( species == "auau" ? "#rho method, with flow" : "#rho method" ) : "iterative method";
    const char * ytitle[ 4 ] = { "Skewness #gamma_{1}", "Excess kurtosis #gamma_{2}", "#kappa_{3} / #kappa_{2} [GeV]", "#kappa_{4} / #kappa_{3} [GeV]" };
    const char * fname[ 4 ] = { "skew", "kurt", "k3k2", "k4k3" };

    const std::vector< int > radii = { 2, 4, 6 };
    std::vector< std::vector< TGraphErrors * > > g_data;
    std::vector< std::vector< TGraphErrors * > > g_shuf;
    std::vector< std::vector< TGraphErrors * > > g_sim;
    for ( const int r : radii )
    {
        g_data.push_back( Graphs( dd, Form( "h2_rc_%s_r%02d", set.c_str(), r ), species + "_data", 0. ) );
        g_shuf.push_back( Graphs( dd, Form( "h2_rcshuf_%s_r%02d", set.c_str(), r ), species + "_data", 0. ) );
        g_sim.push_back( Graphs( ds, Form( "h2_rc_%s_r%02d", set.c_str(), r ), species + "_hijing", 0. ) );
        if ( g_data.back().empty() || g_shuf.back().empty() || g_sim.back().empty() )
        {
            std::cout << "plot_rc_cumulants - missing histograms for R = 0." << r << std::endl;
            return 1;
        }
    }

    // skewness and kurtosis, one figure per radius
    for ( size_t ir = 0; ir < radii.size(); ++ir )
    {
        for ( int q = 0; q < 2; ++q )
        {
            auto * c = new TCanvas( Form( "c_rc_%s_r%02d", fname[ q ], radii[ ir ] ), "", 500, 500 );
            c -> SetLogy();
            auto * gd = g_data[ ir ][ q ];
            auto * gsh = g_shuf[ ir ][ q ];
            auto * gs = g_sim[ ir ][ q ];
            Style( gd, kBlack, 20 );
            Style( gsh, kAzure + 2, 21 );
            Style( gs, kRed + 1, 24 );
            TGraph * g_gamma = nullptr;
            if ( q == 1 )
            {
                g_gamma = new TGraph();
                for ( int i = 0; i < g_data[ ir ][ 0 ] -> GetN(); ++i )
                {
                    const double g1 = g_data[ ir ][ 0 ] -> GetY()[ i ];
                    g_gamma -> SetPoint( i, g_data[ ir ][ 0 ] -> GetX()[ i ], 1.5 * g1 * g1 );
                }
                g_gamma -> SetLineColor( kGray + 2 );
                g_gamma -> SetLineStyle( 2 );
                g_gamma -> SetLineWidth( 2 );
            }
            double ymin = 1e9;
            for ( auto * g : { gd, gsh, gs } )
            {
                for ( int i = 0; i < g -> GetN(); ++i )
                {
                    if ( g -> GetY()[ i ] > 0 ) { ymin = std::min( ymin, g -> GetY()[ i ] ); }
                }
            }
            const double ymax = Max( { gd, gsh, gs } );
            auto * frame = c -> DrawFrame( 0., 0.5 * ymin, k_max, ymax * std::pow( ymax / ymin, 0.9 ) * 4. );
            frame -> SetTitle( Form( ";Centrality [%%];%s", ytitle[ q ] ) );
            if ( g_gamma ) { g_gamma -> Draw( "L same" ); }
            gsh -> Draw( "PE same" );
            gs -> Draw( "PE same" );
            gd -> Draw( "PE same" );
            PlotUtils::DrawLabel( PlotUtils::kInternal, { system, Form( "Random cones R = 0.%d, %s", radii[ ir ], method.c_str() ) }, 0.20, 0.88, 0.038 );
            auto * leg = PlotUtils::MakeLegend( 0.20, g_gamma ? 0.56 : 0.60, 0.70, 0.73, 0.036 );
            leg -> AddEntry( gd, "Data", "p" );
            leg -> AddEntry( gsh, "Data, shuffled towers", "p" );
            leg -> AddEntry( gs, "HIJING (weighted)", "p" );
            if ( g_gamma ) { leg -> AddEntry( g_gamma, "1.5 #gamma_{1}^{2} (Gamma), data", "l" ); }
            leg -> Draw();
            c -> RedrawAxis();
            PlotUtils::Save( c, Form( "%s/rc_%s_%s_%s_r%02d.pdf", outdir.c_str(), fname[ q ], tag.c_str(), species.c_str(), radii[ ir ] ) );
        }
    }

    // cumulant ratios, all radii
    for ( int q = 2; q < 4; ++q )
    {
        auto * c = new TCanvas( Form( "c_rc_%s", fname[ q ] ), "", 500, 500 );
        std::vector< TGraph * > all;
        for ( size_t ir = 0; ir < radii.size(); ++ir )
        {
            Style( g_data[ ir ][ q ], PlotUtils::Color( ir ), PlotUtils::Marker( ir ) );
            Style( g_sim[ ir ][ q ], PlotUtils::Color( ir ), PlotUtils::k_markers.at( 5 + ir ) );
            all.push_back( g_data[ ir ][ q ] );
            all.push_back( g_sim[ ir ][ q ] );
        }
        auto * frame = c -> DrawFrame( 0., 0., k_max, 2.1 * Max( all ) );
        frame -> SetTitle( Form( ";Centrality [%%];%s", ytitle[ q ] ) );
        auto * leg = PlotUtils::MakeLegend( 0.20, 0.60, 0.80, 0.73, 0.036 );
        leg -> SetNColumns( 2 );
        for ( size_t ir = 0; ir < radii.size(); ++ir )
        {
            g_sim[ ir ][ q ] -> Draw( "PE same" );
            g_data[ ir ][ q ] -> Draw( "PE same" );
            leg -> AddEntry( g_data[ ir ][ q ], Form( "Data, R = 0.%d", radii[ ir ] ), "p" );
            leg -> AddEntry( g_sim[ ir ][ q ], Form( "HIJING, R = 0.%d", radii[ ir ] ), "p" );
        }
        PlotUtils::DrawLabel( PlotUtils::kInternal, { system, Form( "Random cones, %s", method.c_str() ) }, 0.20, 0.88, 0.038 );
        leg -> Draw();
        c -> RedrawAxis();
        PlotUtils::Save( c, Form( "%s/rc_%s_%s_%s.pdf", outdir.c_str(), fname[ q ], tag.c_str(), species.c_str() ) );
    }
    return 0;
}

#endif
