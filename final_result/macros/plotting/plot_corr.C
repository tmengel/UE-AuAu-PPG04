// plot_corr.C
// Two-point correlator of the subtracted tower E_T from the PPG04Corr.C output:
//   C( d_ieta, d_iphi ) = < x_1 x_2 > - < x_1 >< x_2 >  per pair of tower positions ( three layers added ).
// Figures ( plots/corr/corr_*_<tag>_<species>*.pdf ):
//   map      C / C( 0, 0 ) against ( delta eta, delta phi ), central class
//   short    C / C( 0, 0 ) along delta phi ( same eta ring ) and along delta eta ( same phi ), data and HIJING
//   dphi     long-range part ( |delta eta| > 1.1 ) against delta phi, divided by < E_T^raw >^2, per tower set
//   v2       v_2{2} = sqrt( a_2 / 2 ) from the cos( 2 delta phi ) coefficient a_2 of the long-range part
//   win      window sigma against area: measured ( per-event standard deviation, PPG04Hists ) and the sum of
//            C over the tower pairs of the window ( minus the variance of the event mean ), with the diagonal
//            term alone ( independent towers ) and diagonal + nearest neighbors
//   rc       the same for cones of R = 0.2 ... 0.6 against the measured sigma( delta E_T )
// Inputs: merged PPG04Corr output of data and of weighted HIJING ( may be empty ), merged PPG04Hists output of
// data ( measured sigma ). Numbers are printed on lines starting with "CORR".
// The product of means uses the mean per tower position; statistical uncertainties from the event-by-event
// spread of the pair sums ( h2_sxy2 ).

#ifndef _PLOT_CORR_C_
#define _PLOT_CORR_C_

#include "sphenix_plot.h"

#include <TCanvas.h>
#include <TF1.h>
#include <TFile.h>
#include <TGraphErrors.h>
#include <TH1.h>
#include <TH2.h>
#include <TLegend.h>
#include <TLine.h>
#include <TMath.h>
#include <TProfile.h>
#include <TProfile2D.h>
#include <TStyle.h>
#include <TSystem.h>

#include <cmath>
#include <iostream>
#include <string>
#include <vector>

namespace PlotCorr
{
    constexpr int k_neta { 24 };
    constexpr int k_nphi { 64 };
    constexpr int k_nclass { 8 };
    constexpr double k_deta { 2.2 / 24. };
    const double k_dphi { 2. * TMath::Pi() / 64. };

    struct Corr
    {
        bool ok { false };
        double c[ k_neta ][ k_nphi ] {};
        double e[ k_neta ][ k_nphi ] {};
        double mean_raw { 0 };   // mean raw E_T per tower position
        double at( int de, int dp ) const
        {
            if ( de < 0 ) { de = -de; dp = -dp; }
            return c[ de ][ ( ( dp % k_nphi ) + k_nphi ) % k_nphi ];
        }
    };

    inline Corr Load( TFile * f, const std::string & set, const std::string & comp, const int k )
    {
        Corr r;
        if ( !f ) { return r; }
        const std::string tag = set + "_" + comp + Form( "_c%d", k );
        auto * h_sxy = dynamic_cast< TH2 * >( f -> Get( ( "h2_sxy_" + tag ).c_str() ) );
        auto * h_sxy2 = dynamic_cast< TH2 * >( f -> Get( ( "h2_sxy2_" + tag ).c_str() ) );
        auto * h_npair = dynamic_cast< TH2 * >( f -> Get( Form( "h2_npair_c%d", k ) ) );
        auto * p_mean = dynamic_cast< TProfile2D * >( f -> Get( ( "p2_mean_" + tag ).c_str() ) );
        auto * p_raw = dynamic_cast< TProfile2D * >( f -> Get( ( "p2_mean_raw_" + comp + Form( "_c%d", k ) ).c_str() ) );
        auto * h_norm = dynamic_cast< TH2 * >( f -> Get( "h_norm" ) );
        if ( !h_sxy || !h_sxy2 || !h_npair || !p_mean || !h_norm ) { return r; }
        const double sumw = h_norm -> GetBinContent( k + 1, 1 );
        const double sumw2 = h_norm -> GetBinContent( k + 1, 2 );
        if ( sumw <= 0 ) { return r; }
        // mean and occupancy per position
        double m[ k_neta ][ k_nphi ];
        double n[ k_neta ][ k_nphi ];
        double raw_sum = 0;
        double raw_n = 0;
        for ( int ie = 0; ie < k_neta; ++ie )
        {
            for ( int ip = 0; ip < k_nphi; ++ip )
            {
                const int bin = p_mean -> GetBin( ie + 1, ip + 1 );
                m[ ie ][ ip ] = p_mean -> GetBinContent( bin );
                n[ ie ][ ip ] = p_mean -> GetBinEntries( bin );
                if ( p_raw )
                {
                    raw_sum += p_raw -> GetBinContent( bin ) * p_raw -> GetBinEntries( bin );
                    raw_n += p_raw -> GetBinEntries( bin );
                }
            }
        }
        r.mean_raw = ( raw_n > 0 ) ? raw_sum / raw_n : 0;
        for ( int de = 0; de < k_neta; ++de )
        {
            for ( int dp = 0; dp < k_nphi; ++dp )
            {
                double mm = 0;
                double nn = 0;
                for ( int ie = 0; ie + de < k_neta; ++ie )
                {
                    for ( int ip = 0; ip < k_nphi; ++ip )
                    {
                        const int jp = ( ip + dp ) % k_nphi;
                        const double w = n[ ie ][ ip ] * n[ ie + de ][ jp ];
                        mm += w * m[ ie ][ ip ] * m[ ie + de ][ jp ];
                        nn += w;
                    }
                }
                const double np = h_npair -> GetBinContent( de + 1, dp + 1 );
                if ( np <= 0 || nn <= 0 ) { continue; }
                const double s = h_sxy -> GetBinContent( de + 1, dp + 1 );
                const double s2 = h_sxy2 -> GetBinContent( de + 1, dp + 1 );
                r.c[ de ][ dp ] = s / np - mm / nn;
                r.e[ de ][ dp ] = std::sqrt( std::max( 0., s2 - s * s * sumw2 / ( sumw * sumw ) ) ) / np;
            }
        }
        r.ok = true;
        return r;
    }

    // ensemble variance of an n x m window: sum of C over its ordered tower pairs; range = largest
    // max( |de|, |dp| ) kept ( 0: diagonal only, 1: nearest neighbors, ... )
    inline double WindowVariance( const Corr & r, const int n, const int m, const int range = 1000 )
    {
        double v = 0;
        for ( int de = -( n - 1 ); de <= n - 1; ++de )
        {
            for ( int dp = -( m - 1 ); dp <= m - 1; ++dp )
            {
                if ( std::max( std::abs( de ), std::abs( dp ) ) > range ) { continue; }
                v += ( n - std::abs( de ) ) * ( m - std::abs( dp ) ) * r.at( de, dp );
            }
        }
        return v;
    }

    // variance of the per-event mean over all sliding positions of an n x m window ( no masked towers ):
    // a tower in ring ie is covered by c( ie ) eta positions and m phi positions
    inline double WindowMeanVariance( const Corr & r, const int n, const int m )
    {
        const int npos = k_neta - n + 1;
        std::vector< double > cover( k_neta, 0 );
        for ( int e = 0; e < npos; ++e )
        {
            for ( int ie = e; ie < e + n; ++ie ) { cover[ ie ] += 1; }
        }
        double v = 0;
        for ( int i1 = 0; i1 < k_neta; ++i1 )
        {
            for ( int i2 = 0; i2 < k_neta; ++i2 )
            {
                double ring = 0;
                for ( int dp = 0; dp < k_nphi; ++dp ) { ring += r.at( i2 - i1, dp ); }
                v += cover[ i1 ] * cover[ i2 ] * ring;
            }
        }
        return v * double( m ) * m / ( double( npos ) * npos * k_nphi );
    }

    // variance of the sum of all towers
    inline double TotalVariance( const Corr & r )
    {
        double v = 0;
        for ( int de = -( k_neta - 1 ); de <= k_neta - 1; ++de )
        {
            for ( int dp = 0; dp < k_nphi; ++dp ) { v += ( k_neta - std::abs( de ) ) * k_nphi * r.at( de, dp ); }
        }
        return v;
    }

    // variance of a cone of radius R: tower centers within R of the axis, axis averaged over a tower cell
    inline double ConeVariance( const Corr & r, const double radius, const int range = 1000 )
    {
        const int nsub = 6;
        const int span = int( radius / k_deta ) + 2;
        double v = 0;
        for ( int a = 0; a < nsub; ++a )
        {
            for ( int b = 0; b < nsub; ++b )
            {
                const double eta0 = ( a + 0.5 ) / nsub - 0.5;
                const double phi0 = ( b + 0.5 ) / nsub - 0.5;
                std::vector< std::pair< int, int > > towers;
                for ( int ie = -span; ie <= span; ++ie )
                {
                    for ( int ip = -span; ip <= span; ++ip )
                    {
                        if ( std::hypot( ( ie - eta0 ) * k_deta, ( ip - phi0 ) * k_dphi ) < radius ) { towers.push_back( { ie, ip } ); }
                    }
                }
                for ( const auto & t1 : towers )
                {
                    for ( const auto & t2 : towers )
                    {
                        const int de = t2.first - t1.first;
                        const int dp = t2.second - t1.second;
                        if ( std::max( std::abs( de ), std::abs( dp ) ) > range ) { continue; }
                        v += r.at( de, dp );
                    }
                }
            }
        }
        return v / ( nsub * nsub );
    }

    // long-range part against delta phi: mean of C over de >= de_min, weights 1 / e^2
    inline TGraphErrors * LongRange( const Corr & r, const int de_min, const double scale )
    {
        auto * g = new TGraphErrors();
        for ( int dp = 0; dp < k_nphi; ++dp )
        {
            double sw = 0;
            double sc = 0;
            for ( int de = de_min; de < k_neta; ++de )
            {
                if ( r.e[ de ][ dp ] <= 0 ) { continue; }
                const double w = 1. / ( r.e[ de ][ dp ] * r.e[ de ][ dp ] );
                sw += w;
                sc += w * r.c[ de ][ dp ];
            }
            if ( sw <= 0 ) { continue; }
            const int shifted = ( dp > k_nphi / 2 ) ? dp - k_nphi : dp;
            const int i = g -> GetN();
            g -> SetPoint( i, shifted * k_dphi, sc / sw * scale );
            g -> SetPointError( i, 0, std::sqrt( 1. / sw ) * scale );
        }
        g -> Sort();
        return g;
    }

    inline void Style( TGraph * g, const unsigned int i, const bool open = false )
    {
        const Style_t closed[ 4 ] = { 20, 21, 33, 34 };
        const Style_t opened[ 4 ] = { 24, 25, 27, 28 };
        g -> SetMarkerStyle( open ? opened[ i % 4 ] : closed[ i % 4 ] );
        g -> SetMarkerColor( PlotUtils::Color( i ) );
        g -> SetLineColor( PlotUtils::Color( i ) );
        g -> SetMarkerSize( ( i % 4 == 2 ) ? 1.5 : 1.0 );
    }
}

int plot_corr( const std::string & data_file  = "corr_data.root",
               const std::string & sim_file   = "",
               const std::string & hists_file = "",
               const std::string & species    = "auau",
               const std::string & tag        = "final",
               const std::string & outdir     = "plots/corr" )
{
    using namespace PlotCorr;
    PlotUtils::SetStyle();
    gSystem -> Exec( ( "mkdir -p " + outdir ).c_str() );
    auto * f_data = TFile::Open( data_file.c_str() );
    if ( !f_data || f_data -> IsZombie() ) { return 1; }
    TFile * f_sim = sim_file.empty() ? nullptr : TFile::Open( sim_file.c_str() );
    TFile * f_hists = hists_file.empty() ? nullptr : TFile::Open( hists_file.c_str() );
    TDirectory * d_hists = f_hists ? dynamic_cast< TDirectory * >( f_hists -> Get( "z60" ) ) : nullptr;

    const bool auau = ( species == "auau" );
    const std::string system = auau ? "Au+Au #sqrt{s_{NN}} = 200 GeV" : "O+O #sqrt{s_{NN}} = 200 GeV";
    const std::string def_label = auau ? "#rho method, with flow" : "#rho method";
    std::vector< std::string > sets = { "rho", "sub1" };
    std::vector< std::string > set_labels = { def_label, "Iterative, no flow" };
    if ( auau )
    {
        sets.push_back( "rhonf" );
        set_labels.push_back( "#rho method, no flow" );
    }
    const std::string base = outdir + "/corr_";
    const std::string suffix = "_" + tag + "_" + species;
    const int de_long = 12;   // |delta eta| > 1.1

    // ---- numbers per class
    std::vector< Corr > data_rho( k_nclass );
    std::vector< Corr > sim_rho( k_nclass );
    for ( int k = 0; k < k_nclass; ++k )
    {
        data_rho[ k ] = Load( f_data, "rho", "tot", k );
        sim_rho[ k ] = Load( f_sim, "rho", "tot", k );
        for ( int src = 0; src < 2; ++src )
        {
            TFile * f = ( src == 0 ) ? f_data : f_sim;
            if ( !f ) { continue; }
            for ( const auto & s : sets )
            {
                const Corr r = Load( f, s, "tot", k );
                if ( !r.ok ) { continue; }
                const Corr r_em = Load( f, s, "em", k );
                const Corr r_had = Load( f, s, "had", k );
                std::cout << "CORR " << species << ( src == 0 ? "_data " : "_hijing " ) << s << " " << 10 * k << "-" << 10 * k + 10
                          << " var " << r.c[ 0 ][ 0 ] << " +- " << r.e[ 0 ][ 0 ]
                          << " r(0,1) " << r.c[ 0 ][ 1 ] / r.c[ 0 ][ 0 ] << " r(1,0) " << r.c[ 1 ][ 0 ] / r.c[ 0 ][ 0 ]
                          << " r(1,1) " << r.c[ 1 ][ 1 ] / r.c[ 0 ][ 0 ] << " r(0,2) " << r.c[ 0 ][ 2 ] / r.c[ 0 ][ 0 ]
                          << " r(2,0) " << r.c[ 2 ][ 0 ] / r.c[ 0 ][ 0 ]
                          << " var_em " << r_em.c[ 0 ][ 0 ] << " var_had " << r_had.c[ 0 ][ 0 ]
                          << " rho_emhad " << 0.5 * ( r.c[ 0 ][ 0 ] - r_em.c[ 0 ][ 0 ] - r_had.c[ 0 ][ 0 ] ) / std::sqrt( r_em.c[ 0 ][ 0 ] * r_had.c[ 0 ][ 0 ] )
                          << " mean_raw " << r.mean_raw << std::endl;
            }
        }
    }
    if ( !data_rho[ 0 ].ok ) { return 1; }

    // ---- map, central class
    {
        gStyle -> SetPalette( kBird );
        auto * c = new TCanvas( "c_map", "", 600, 500 );
        c -> SetRightMargin( 0.22 );
        c -> SetTopMargin( 0.21 );
        auto * h = new TH2D( "h_map", ";#Delta#eta;#Delta#phi [rad];C / C( 0, 0 )", k_neta, -0.5 * k_deta, ( k_neta - 0.5 ) * k_deta,
                             k_nphi, -( k_nphi / 2 - 0.5 ) * k_dphi, ( k_nphi / 2 + 0.5 ) * k_dphi );
        const Corr & r = data_rho[ 0 ];
        for ( int de = 0; de < k_neta; ++de )
        {
            for ( int dp = 0; dp < k_nphi; ++dp )
            {
                const int shifted = ( dp > k_nphi / 2 ) ? dp - k_nphi : dp;
                h -> SetBinContent( de + 1, shifted + k_nphi / 2, r.c[ de ][ dp ] / r.c[ 0 ][ 0 ] );
            }
        }
        h -> SetMaximum( 0.03 );
        h -> SetMinimum( -0.01 );
        h -> GetZaxis() -> SetTitleOffset( 1.9 );
        h -> Draw( "COLZ" );
        PlotUtils::DrawLabel( PlotUtils::kInternal, { system + ", 0-10 %", "Tower E_{T} correlator, " + def_label }, 0.16, 0.95, 0.04, 0.05 );
        PlotUtils::Save( c, base + "map" + suffix + ".pdf" );
    }

    // ---- short range: along delta phi ( same ring ) and delta eta ( same phi )
    for ( int dir = 0; dir < 2; ++dir )
    {
        auto * c = new TCanvas( Form( "c_short%d", dir ), "", 500, 500 );
        const double step = ( dir == 0 ) ? k_dphi : k_deta;
        auto * frame = c -> DrawFrame( 0, -0.02, 1.25, 0.16, dir == 0 ? ";#Delta#phi [rad] ( #Delta#eta = 0 );C / C( 0, 0 )" : ";#Delta#eta ( #Delta#phi = 0 );C / C( 0, 0 )" );
        frame -> GetYaxis() -> SetNdivisions( 505 );
        auto * leg = PlotUtils::MakeLegend( 0.36, 0.52, 0.90, 0.70, 0.032 );
        const int classes[ 2 ] = { 0, 5 };
        for ( int j = 0; j < 2; ++j )
        {
            for ( int src = 0; src < 2; ++src )
            {
                const Corr & r = ( src == 0 ) ? data_rho[ classes[ j ] ] : sim_rho[ classes[ j ] ];
                if ( !r.ok ) { continue; }
                auto * g = new TGraphErrors();
                for ( int d = 1; d <= 13; ++d )
                {
                    const double value = ( dir == 0 ) ? r.c[ 0 ][ d ] : r.c[ d ][ 0 ];
                    const double error = ( dir == 0 ) ? r.e[ 0 ][ d ] : r.e[ d ][ 0 ];
                    g -> SetPoint( d - 1, d * step, value / r.c[ 0 ][ 0 ] );
                    g -> SetPointError( d - 1, 0, error / r.c[ 0 ][ 0 ] );
                }
                Style( g, j, src == 1 );
                g -> Draw( "P SAME" );
                leg -> AddEntry( g, Form( "%s, %d-%d %%", src == 0 ? "Data" : "HIJING (weighted)", 10 * classes[ j ], 10 * classes[ j ] + 10 ), "P" );
            }
        }
        auto * zero = new TLine( 0, 0, 1.25, 0 );
        zero -> SetLineStyle( 2 );
        zero -> SetLineColor( kGray + 2 );
        zero -> Draw();
        leg -> Draw();
        PlotUtils::DrawLabel( PlotUtils::kInternal, { system, "Tower E_{T} correlator, " + def_label }, 0.20, 0.88, 0.04, 0.05 );
        PlotUtils::Save( c, base + ( dir == 0 ? "short_dphi" : "short_deta" ) + suffix + ".pdf" );
    }

    // ---- long range against delta phi, one mid-central class, per set
    const int k_mid = 2;
    {
        auto * c = new TCanvas( "c_dphi", "", 500, 500 );
        std::vector< TGraphErrors * > graphs;
        double lo = 0;
        double hi = 0;
        for ( unsigned int s = 0; s < sets.size(); ++s )
        {
            const Corr r = Load( f_data, sets[ s ], "tot", k_mid );
            if ( !r.ok || r.mean_raw <= 0 ) { graphs.push_back( nullptr ); continue; }
            auto * g = LongRange( r, de_long, 1.e3 / ( r.mean_raw * r.mean_raw ) );
            Style( g, s );
            graphs.push_back( g );
            for ( int i = 0; i < g -> GetN(); ++i )
            {
                lo = std::min( lo, g -> GetY()[ i ] );
                hi = std::max( hi, g -> GetY()[ i ] );
            }
        }
        const double span = std::max( hi - lo, 1.e-6 );
        c -> DrawFrame( -3.2, lo - 0.15 * span, 3.2, hi + 1.1 * span, ";#Delta#phi [rad];10^{3} C / #LT E_{T}^{raw} #GT^{2}" );
        auto * leg = PlotUtils::MakeLegend( 0.45, 0.58, 0.93, 0.72, 0.035 );
        for ( unsigned int s = 0; s < sets.size(); ++s )
        {
            if ( !graphs[ s ] ) { continue; }
            graphs[ s ] -> Draw( "P SAME" );
            leg -> AddEntry( graphs[ s ], set_labels[ s ].c_str(), "P" );
        }
        leg -> Draw();
        PlotUtils::DrawLabel( PlotUtils::kInternal, { system + Form( ", %d-%d %%", 10 * k_mid, 10 * k_mid + 10 ), "Tower E_{T} correlator, |#Delta#eta| > 1.1" }, 0.20, 0.88, 0.04, 0.05 );
        PlotUtils::Save( c, base + "dphi" + suffix + ".pdf" );
    }

    // ---- v2{2} against centrality
    {
        auto * c = new TCanvas( "c_v2", "", 500, 500 );
        auto * frame = c -> DrawFrame( 0, -0.14, 80, 0.30, ";Centrality [%];v_{2}{2}" );
        frame -> GetYaxis() -> SetNdivisions( 505 );
        auto * leg = PlotUtils::MakeLegend( 0.20, 0.60, 0.66, 0.74, 0.030 );
        for ( int src = 0; src < 2; ++src )
        {
            TFile * f = ( src == 0 ) ? f_data : f_sim;
            if ( !f ) { continue; }
            for ( unsigned int s = 0; s < sets.size(); ++s )
            {
                if ( src == 1 && s != sets.size() - 1 ) { continue; }   // HIJING: one set only
                auto * g = new TGraphErrors();
                for ( int k = 0; k < k_nclass; ++k )
                {
                    const Corr r = Load( f, sets[ s ], "tot", k );
                    if ( !r.ok || r.mean_raw <= 0 ) { continue; }
                    auto * g_long = LongRange( r, de_long, 1. / ( r.mean_raw * r.mean_raw ) );
                    TF1 fit( "fit_v2", "[0] + 2 * [1] * cos( x ) + 2 * [2] * cos( 2 * x ) + 2 * [3] * cos( 3 * x )", -3.2, 3.2 );
                    g_long -> Fit( &fit, "Q0" );
                    const double a2 = fit.GetParameter( 2 );
                    const double e2 = fit.GetParError( 2 );
                    const double v2 = ( a2 >= 0 ? 1. : -1. ) * std::sqrt( std::fabs( a2 ) );
                    const double ev = ( std::fabs( a2 ) > 0 ) ? 0.5 * e2 / std::sqrt( std::fabs( a2 ) ) : 0;
                    const int i = g -> GetN();
                    g -> SetPoint( i, 10 * k + 5, v2 );
                    g -> SetPointError( i, 0, ev );
                    std::cout << "CORR " << species << ( src == 0 ? "_data " : "_hijing " ) << sets[ s ] << " " << 10 * k << "-" << 10 * k + 10
                              << " longrange a0 " << fit.GetParameter( 0 ) << " a1 " << fit.GetParameter( 1 ) << " a2 " << a2 << " +- " << e2
                              << " a3 " << fit.GetParameter( 3 ) << " v2{2} " << v2 << " +- " << ev
                              << " chi2/ndf " << fit.GetChisquare() << "/" << fit.GetNDF() << std::endl;
                    delete g_long;
                }
                Style( g, s, src == 1 );
                g -> Draw( "P SAME" );
                leg -> AddEntry( g, ( std::string( src == 0 ? "Data, " : "HIJING, " ) + set_labels[ s ] ).c_str(), "P" );
            }
        }
        auto * zero = new TLine( 0, 0, 80, 0 );
        zero -> SetLineStyle( 2 );
        zero -> SetLineColor( kGray + 2 );
        zero -> Draw();
        leg -> Draw();
        PlotUtils::DrawLabel( PlotUtils::kInternal, { system, "Tower E_{T} correlator, |#Delta#eta| > 1.1" }, 0.20, 0.88, 0.04, 0.05 );
        PlotUtils::Save( c, base + "v2" + suffix + ".pdf" );
    }

    // ---- closure: windows
    const std::vector< std::pair< int, int > > windows = {
        { 1, 1 }, { 2, 2 }, { 3, 3 }, { 3, 4 }, { 4, 4 }, { 5, 5 }, { 5, 6 }, { 6, 6 }, { 7, 7 }, { 7, 8 },
        { 8, 8 }, { 9, 9 }, { 9, 10 }, { 10, 10 }, { 11, 11 }, { 11, 12 }, { 12, 12 } };
    const int closure_classes[ 2 ] = { 0, 4 };
    if ( d_hists )
    {
        auto * c = new TCanvas( "c_win", "", 500, 700 );
        auto pads = PlotUtils::MakeRatioPads( c );
        pads.first -> cd();
        pads.first -> SetLogx();
        pads.first -> SetLogy();
        auto * frame = pads.first -> DrawFrame( 0.7, auau ? 0.1 : 0.05, 250, auau ? 300 : 60, ";Window area [towers];#sigma [GeV]" );
        frame -> GetXaxis() -> SetLabelSize( 0 );
        pads.second -> cd();
        pads.second -> SetLogx();
        auto * rframe = pads.second -> DrawFrame( 0.7, 0.85, 250, 1.15, ";Window area [towers];Correlator / measured" );
        PlotUtils::StyleRatioAxes( rframe, "Correlator / measured", 0.85, 1.15 );
        PlotUtils::DrawUnity( 0.7, 250 );
        pads.first -> cd();
        auto * leg = PlotUtils::MakeLegend( 0.20, 0.50, 0.80, 0.70, 0.035 );
        for ( int j = 0; j < 2; ++j )
        {
            const int k = closure_classes[ j ];
            const Corr & r = data_rho[ k ];
            auto * g_meas = new TGraphErrors();
            auto * g_corr = new TGraph();
            auto * g_diag = new TGraph();
            auto * g_near = new TGraph();
            auto * g_ratio = new TGraph();
            for ( const auto & w : windows )
            {
                auto * p = dynamic_cast< TProfile * >( d_hists -> Get( Form( "p_winsig_rho_%dx%d", w.first, w.second ) ) );
                if ( !p ) { continue; }
                // measured: mean per-event standard deviation over the class
                double sw = 0;
                double ss = 0;
                for ( int bin = 10 * k + 1; bin <= 10 * k + 10; ++bin )
                {
                    sw += p -> GetBinEntries( bin );
                    ss += p -> GetBinEntries( bin ) * p -> GetBinContent( bin );
                }
                if ( sw <= 0 ) { continue; }
                const double mean_sigma = ss / sw;
                // quadratic mean of the per-event standard deviation: the quantity the pair sum predicts
                double measured = mean_sigma;
                auto * h2 = dynamic_cast< TH2 * >( d_hists -> Get( Form( "h2_winsig_rho_%dx%d", w.first, w.second ) ) );
                if ( h2 )
                {
                    double n0 = 0;
                    double n2 = 0;
                    for ( int bx = h2 -> GetXaxis() -> FindBin( 10. * k + 0.01 ); bx <= h2 -> GetXaxis() -> FindBin( 10. * k + 9.99 ); ++bx )
                    {
                        for ( int by = 0; by <= h2 -> GetNbinsY() + 1; ++by )
                        {
                            const double y = h2 -> GetYaxis() -> GetBinCenter( by );
                            n0 += h2 -> GetBinContent( bx, by );
                            n2 += h2 -> GetBinContent( bx, by ) * y * y;
                        }
                    }
                    if ( n0 > 0 ) { measured = std::sqrt( n2 / n0 ); }
                }
                const double area = w.first * w.second;
                const double f_mean = 0.5 * ( WindowMeanVariance( r, w.first, w.second ) + WindowMeanVariance( r, w.second, w.first ) );
                double v[ 3 ] = { 0, 0, 0 };
                const int ranges[ 3 ] = { 1000, 0, 1 };
                for ( int q = 0; q < 3; ++q )
                {
                    v[ q ] = 0.5 * ( WindowVariance( r, w.first, w.second, ranges[ q ] ) + WindowVariance( r, w.second, w.first, ranges[ q ] ) );
                }
                const double sigma = std::sqrt( std::max( 0., v[ 0 ] - f_mean ) );
                const int i = g_meas -> GetN();
                g_meas -> SetPoint( i, area, measured );
                g_corr -> SetPoint( i, area, sigma );
                g_diag -> SetPoint( i, area, std::sqrt( v[ 1 ] ) );
                g_near -> SetPoint( i, area, std::sqrt( v[ 2 ] ) );
                g_ratio -> SetPoint( i, area, sigma / measured );
                std::cout << "CORR " << species << " window " << w.first << "x" << w.second << " " << 10 * k << "-" << 10 * k + 10
                          << " measured " << measured << " mean_sigma " << mean_sigma << " correlator " << sigma << " ensemble " << std::sqrt( v[ 0 ] )
                          << " diagonal " << std::sqrt( v[ 1 ] ) << " nearest " << std::sqrt( v[ 2 ] ) << " ratio " << sigma / measured << std::endl;
            }
            // exponents of sigma = sigma_1 A^k
            TGraph * fitted[ 3 ] = { g_meas, g_corr, g_near };
            const char * names[ 3 ] = { "measured", "correlator", "nearest" };
            for ( int q = 0; q < 3; ++q )
            {
                // straight line in log( sigma ) against log( area ), equal weights
                TGraph g_log;
                for ( int i = 0; i < fitted[ q ] -> GetN(); ++i ) { g_log.SetPoint( i, std::log( fitted[ q ] -> GetX()[ i ] ), std::log( fitted[ q ] -> GetY()[ i ] ) ); }
                TF1 power( "power", "pol1", -1, 6 );
                g_log.Fit( &power, "Q0" );
                std::cout << "CORR " << species << " window_k " << names[ q ] << " " << 10 * k << "-" << 10 * k + 10 << " k " << power.GetParameter( 1 )
                          << " sigma1 " << std::exp( power.GetParameter( 0 ) ) << std::endl;
            }
            Style( g_meas, j );
            g_corr -> SetLineColor( PlotUtils::Color( j ) );
            g_corr -> SetLineWidth( 2 );
            g_diag -> SetLineColor( PlotUtils::Color( j ) );
            g_diag -> SetLineStyle( 3 );
            g_diag -> SetLineWidth( 2 );
            g_near -> SetLineColor( PlotUtils::Color( j ) );
            g_near -> SetLineStyle( 2 );
            g_near -> SetLineWidth( 2 );
            g_diag -> Draw( "L SAME" );
            g_near -> Draw( "L SAME" );
            g_corr -> Draw( "L SAME" );
            g_meas -> Draw( "P SAME" );
            leg -> AddEntry( g_meas, Form( "Measured #sqrt{#LT#sigma^{2}#GT}, %d-%d %%", 10 * k, 10 * k + 10 ), "P" );
            if ( j == 0 )
            {
                leg -> AddEntry( g_corr, "Sum of C over tower pairs", "L" );
                leg -> AddEntry( g_near, "Diagonal + nearest neighbors", "L" );
                leg -> AddEntry( g_diag, "Diagonal (independent towers)", "L" );
            }
            pads.second -> cd();
            Style( g_ratio, j );
            g_ratio -> Draw( "P SAME" );
            pads.first -> cd();
        }
        leg -> Draw();
        PlotUtils::DrawLabel( PlotUtils::kInternal, { system, "Windows, " + def_label }, 0.20, 0.88, 0.045, 0.055 );
        PlotUtils::Save( c, base + "win" + suffix + ".pdf" );
    }

    // ---- closure: cones
    if ( d_hists )
    {
        auto * c = new TCanvas( "c_rc", "", 500, 700 );
        auto pads = PlotUtils::MakeRatioPads( c );
        pads.first -> cd();
        auto * frame = pads.first -> DrawFrame( 0.1, 0, 0.7, auau ? 14 : 4, ";R;#sigma( #deltaE_{T} ) [GeV]" );
        frame -> GetXaxis() -> SetLabelSize( 0 );
        pads.second -> cd();
        auto * rframe = pads.second -> DrawFrame( 0.1, 0.85, 0.7, 1.15, ";R;Correlator / measured" );
        PlotUtils::StyleRatioAxes( rframe, "Correlator / measured", 0.85, 1.15 );
        PlotUtils::DrawUnity( 0.1, 0.7 );
        pads.first -> cd();
        auto * leg = PlotUtils::MakeLegend( 0.20, 0.47, 0.80, 0.67, 0.035 );
        for ( int j = 0; j < 2; ++j )
        {
            const int k = closure_classes[ j ];
            const Corr & r = data_rho[ k ];
            auto * g_meas = new TGraphErrors();
            auto * g_corr = new TGraph();
            auto * g_diag = new TGraph();
            auto * g_near = new TGraph();
            auto * g_ratio = new TGraph();
            for ( int ir = 2; ir <= 6; ++ir )
            {
                auto * h2 = dynamic_cast< TH2 * >( d_hists -> Get( Form( "h2_rc_rho_r0%d", ir ) ) );
                auto * h2s = dynamic_cast< TH2 * >( d_hists -> Get( Form( "h2_rcshuf_rho_r0%d", ir ) ) );
                if ( !h2 ) { continue; }
                // measured: variance about the mean of each 1 % bin, averaged over the class
                double sw = 0;
                double sv = 0;
                double sw_s = 0;
                double sv_s = 0;
                for ( int bin = 10 * k + 1; bin <= 10 * k + 10; ++bin )
                {
                    auto * proj = h2 -> ProjectionY( "proj_rc", bin, bin );
                    sw += proj -> Integral();
                    sv += proj -> Integral() * proj -> GetRMS() * proj -> GetRMS();
                    delete proj;
                    if ( h2s )
                    {
                        auto * proj_s = h2s -> ProjectionY( "proj_rcs", bin, bin );
                        sw_s += proj_s -> Integral();
                        sv_s += proj_s -> Integral() * proj_s -> GetRMS() * proj_s -> GetRMS();
                        delete proj_s;
                    }
                }
                if ( sw <= 0 ) { continue; }
                const double measured = std::sqrt( sv / sw );
                const double shuffled = ( sw_s > 0 ) ? std::sqrt( sv_s / sw_s ) : 0;
                const double radius = 0.1 * ir;
                const double sigma = std::sqrt( std::max( 0., ConeVariance( r, radius ) ) );
                const double diag = std::sqrt( ConeVariance( r, radius, 0 ) );
                const double near = std::sqrt( ConeVariance( r, radius, 1 ) );
                const int i = g_meas -> GetN();
                g_meas -> SetPoint( i, radius, measured );
                g_corr -> SetPoint( i, radius, sigma );
                g_diag -> SetPoint( i, radius, diag );
                g_near -> SetPoint( i, radius, near );
                g_ratio -> SetPoint( i, radius, sigma / measured );
                std::cout << "CORR " << species << " cone R " << radius << " " << 10 * k << "-" << 10 * k + 10 << " measured " << measured
                          << " shuffled " << shuffled << " correlator " << sigma << " diagonal " << diag << " nearest " << near
                          << " ratio " << sigma / measured << std::endl;
            }
            Style( g_meas, j );
            g_corr -> SetLineColor( PlotUtils::Color( j ) );
            g_corr -> SetLineWidth( 2 );
            g_diag -> SetLineColor( PlotUtils::Color( j ) );
            g_diag -> SetLineStyle( 3 );
            g_diag -> SetLineWidth( 2 );
            g_near -> SetLineColor( PlotUtils::Color( j ) );
            g_near -> SetLineStyle( 2 );
            g_near -> SetLineWidth( 2 );
            g_diag -> Draw( "L SAME" );
            g_near -> Draw( "L SAME" );
            g_corr -> Draw( "L SAME" );
            g_meas -> Draw( "P SAME" );
            leg -> AddEntry( g_meas, Form( "Measured, %d-%d %%", 10 * k, 10 * k + 10 ), "P" );
            if ( j == 0 )
            {
                leg -> AddEntry( g_corr, "Sum of C over tower pairs", "L" );
                leg -> AddEntry( g_near, "Diagonal + nearest neighbors", "L" );
                leg -> AddEntry( g_diag, "Diagonal (independent towers)", "L" );
            }
            pads.second -> cd();
            Style( g_ratio, j );
            g_ratio -> Draw( "P SAME" );
            pads.first -> cd();
        }
        leg -> Draw();
        PlotUtils::DrawLabel( PlotUtils::kInternal, { system, "Random cones, " + def_label }, 0.20, 0.88, 0.045, 0.055 );
        PlotUtils::Save( c, base + "rc" + suffix + ".pdf" );
    }
    return 0;
}

#endif
