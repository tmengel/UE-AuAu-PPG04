// plot_rc_decomp_rho.C
// Width decomposition of the random-cone sigma( delta E_T ) for any tower set ( default: the rho set, which is
// the default method ), per 10 % class and R = 0.2 ... 0.6, and an independent evaluation of the v2 term and of
// the fit weights of the window-exponent prediction.
//
// Inputs:  merged PPG04Hists_v2 file ( directory z60 ) and merged PPG04Corr file of the same sample.
// Outputs: plots/rc/rc_decomp_<set>_r0X_<tag>_<species>.pdf  sigma against centrality: measured, sum over all
//          tower pairs of the two-tower correlator, diagonal + 8 neighbors, diagonal, fixed-N, shuffled cones
//          plots/rc/rc_v2term_<tag>_<species>.pdf             v2 term of the cone variance, three evaluations
//          text rows DECOMP / V2TERM / V2AMP / KPRED on stdout.
//
// Reasoning:
//   - fixed-N is sum_L N_L sigma_L^2 with the per-layer tower RMS of the same set ( as plot_rc_width.C, there
//     for sub1 only ). The correlator diagonal is the variance of the three-layer tower sum, so it contains the
//     EMCal x HCal covariance of one position, which fixed-N does not.
//   - v2 term, three evaluations that share no code:
//       old   plot_rc_width.C: 2 f^2 A^2, A = sum_L <N_L> <E_T cos 2( phi - Psi )>_L / Res, class averages,
//             raw towers, f = 2 J1( 2R ) / ( 2R ), added to the fixed-N variance
//       bin   the same per 1 % bin ( resolution, amplitudes and N_L of that bin ), with the amplitudes of the
//             set itself, and the single-tower flow variance sum_L N_L 2 a_L^2 removed from fixed-N ( it is
//             already in the tower RMS ); "bin_nodc" keeps it
//       corr  no event plane: C_flow( dphi ) = 2 a_2 cos( 2 dphi ), a_2 [GeV^2] from the fit of the long-range
//             ( |d eta| > 1.1 ) correlator; summed over the tower pairs of the discretized cone, without the
//             self pairs. This is <v2^2> ( two-particle ), the quantity a variance needs.
//   - k prediction: the points of plot_window_k_v2.C are rebuilt and fitted with three weightings ( relative
//     errors of the data points as there, equal absolute errors, equal relative errors ).
// Nothing is tuned to the data.
// Run compiled: root -l -b -q 'plot_rc_decomp_rho.C+("hists.root","corr.root","auau","rho","final3")'

#ifndef _PLOT_RC_DECOMP_RHO_C_
#define _PLOT_RC_DECOMP_RHO_C_

#include "plot_corr.C"
#include "plot_window_k_v2.C"

#include <TCanvas.h>
#include <TF1.h>
#include <TFile.h>
#include <TGraphErrors.h>
#include <TH1.h>
#include <TH2.h>
#include <TMath.h>
#include <TProfile.h>
#include <TSystem.h>

#include <cmath>
#include <iostream>
#include <string>
#include <vector>

namespace RcDecompRho
{
    constexpr int k_nclass { 8 };

    // own implementation of the event-plane resolution ( not the one of plot_rc_width.C )
    inline double ResolutionOfChi( const double chi )
    {
        const double x = 0.25 * chi * chi;
        return 0.5 * std::sqrt( TMath::Pi() ) * chi / std::sqrt( 2. ) * std::exp( -x ) * ( TMath::BesselI0( x ) + TMath::BesselI1( x ) );
    }
    // full-event resolution from the sub-event correlation < cos 2( Psi_S - Psi_N ) >
    inline double FullRes( const double sub_cos )
    {
        if ( sub_cos <= 0 ) { return 0; }
        const double target = std::sqrt( sub_cos );
        double chi = 0.01;
        while ( chi < 10 && ResolutionOfChi( chi ) < target ) { chi += 1.e-4; }
        return ResolutionOfChi( std::sqrt( 2. ) * chi );
    }

    inline double ClassVarianceRms( TH2 * h2, const int k )
    {
        if ( !h2 ) { return 0; }
        double sw = 0;
        double sv = 0;
        for ( int bin = 10 * k + 1; bin <= 10 * k + 10; ++bin )
        {
            auto * proj = h2 -> ProjectionY( "proj_decomp", bin, bin );
            sw += proj -> Integral();
            sv += proj -> Integral() * proj -> GetRMS() * proj -> GetRMS();
            delete proj;
        }
        return ( sw > 0 ) ? std::sqrt( sv / sw ) : 0;
    }

    inline void Line( TGraph * g, const unsigned int color, const int style )
    {
        g -> SetLineColor( PlotUtils::Color( color ) );
        g -> SetLineStyle( style );
        g -> SetLineWidth( 2 );
    }
}  // namespace RcDecompRho

int plot_rc_decomp_rho( const std::string & hists_file = "ppg04hists.root",
                        const std::string & corr_file = "ppg04corr.root",
                        const std::string & species = "auau",
                        const std::string & set = "rho",
                        const std::string & tag = "final3",
                        const std::string & outdir = "plots/rc" )
{
    PlotUtils::SetStyle();
    gSystem -> Exec( ( "mkdir -p " + outdir ).c_str() );
    auto * f_hists = TFile::Open( hists_file.c_str() );
    auto * f_corr = TFile::Open( corr_file.c_str() );
    if ( !f_hists || f_hists -> IsZombie() || !f_corr || f_corr -> IsZombie() ) { return 1; }
    auto * dir = dynamic_cast< TDirectory * >( f_hists -> Get( "z60" ) );
    if ( !dir ) { return 1; }
    auto * h_cent = dynamic_cast< TH1 * >( dir -> Get( "h_cent" ) );
    if ( !h_cent ) { return 1; }

    const bool auau = ( species == "auau" );
    const std::string system = auau ? "Au+Au #sqrt{s_{NN}} = 200 GeV" : "O+O #sqrt{s_{NN}} = 200 GeV";
    std::string set_label = "#rho method";
    if ( set == "rho" && auau ) { set_label = "#rho method, with flow"; }
    if ( set == "rhonf" ) { set_label = "#rho method, no flow"; }
    if ( set == "sub1" ) { set_label = "Iterative, no flow"; }
    const std::vector< std::string > layers = { "em", "ih", "oh" };
    auto * p_epres = dynamic_cast< TProfile * >( dir -> Get( "p_epres_n2" ) );
    const bool has_planes = p_epres && dir -> Get( ( "p_etcos_" + set + "_em_n2" ).c_str() );

    // correlator and its long-range cos( 2 dphi ) coefficient per class
    std::vector< PlotCorr::Corr > corr( RcDecompRho::k_nclass );
    std::vector< double > a2( RcDecompRho::k_nclass, 0. );
    std::vector< double > a2_err( RcDecompRho::k_nclass, 0. );
    for ( int k = 0; k < RcDecompRho::k_nclass; ++k )
    {
        corr[ k ] = PlotCorr::Load( f_corr, set, "tot", k );
        if ( !corr[ k ].ok ) { continue; }
        auto * g_long = PlotCorr::LongRange( corr[ k ], 12, 1. );
        TF1 fit( "fit_decomp_v2", "[0] + 2 * [1] * cos( x ) + 2 * [2] * cos( 2 * x ) + 2 * [3] * cos( 3 * x )", -3.2, 3.2 );
        g_long -> Fit( &fit, "Q0" );
        a2[ k ] = fit.GetParameter( 2 );
        a2_err[ k ] = fit.GetParError( 2 );
        delete g_long;
    }

    // per-bin and class amplitudes a_L = < E_T cos 2( phi - Psi ) >_L / Res [GeV per tower]
    auto amplitude = [ & ]( const std::string & s, const std::string & l, const int lo, const int hi, const bool bin_res ) -> double
    {
        auto * p_cos = dynamic_cast< TProfile * >( dir -> Get( ( "p_etcos_" + s + "_" + l + "_n2" ).c_str() ) );
        if ( !p_cos || !p_epres ) { return 0; }
        double sw = 0;
        double sc = 0;
        double rw = 0;
        double rc = 0;
        for ( int bin = lo + 1; bin <= hi; ++bin )
        {
            sw += h_cent -> GetBinContent( bin );
            sc += h_cent -> GetBinContent( bin ) * p_cos -> GetBinContent( bin );
            rw += p_epres -> GetBinEntries( bin );
            rc += p_epres -> GetBinEntries( bin ) * p_epres -> GetBinContent( bin );
        }
        ( void ) bin_res;
        const double res = ( rw > 0 ) ? RcDecompRho::FullRes( rc / rw ) : 0;
        return ( sw > 0 && res > 0.15 ) ? sc / sw / res : 0;
    };

    if ( has_planes )
    {
        for ( int k = 0; k < RcDecompRho::k_nclass; ++k )
        {
            double a_set = 0;
            double a_raw = 0;
            for ( const auto & l : layers )
            {
                a_set += amplitude( set, l, 10 * k, 10 * k + 10, false );
                a_raw += amplitude( "raw", l, 10 * k, 10 * k + 10, false );
            }
            double rw = 0;
            double rc = 0;
            for ( int bin = 10 * k + 1; bin <= 10 * k + 10; ++bin )
            {
                rw += p_epres -> GetBinEntries( bin );
                rc += p_epres -> GetBinEntries( bin ) * p_epres -> GetBinContent( bin );
            }
            std::cout << "V2AMP " << species << " " << set << " " << 10 * k << "-" << 10 * k + 10 << " res " << RcDecompRho::FullRes( rc / rw )
                      << " a_ep_set " << a_set << " a_ep_raw " << a_raw << " sqrt(a2_corr) " << ( a2[ k ] > 0 ? std::sqrt( a2[ k ] ) : -std::sqrt( -a2[ k ] ) )
                      << " +- " << ( std::fabs( a2[ k ] ) > 0 ? 0.5 * a2_err[ k ] / std::sqrt( std::fabs( a2[ k ] ) ) : 0. )
                      << " mean_raw " << corr[ k ].mean_raw << std::endl;
        }
    }

    TGraph * g_v2[ 3 ] = { new TGraph(), new TGraph(), new TGraph() };
    for ( int ir = 2; ir <= 6; ++ir )
    {
        const std::string r = Form( "r0%d", ir );
        const double radius = 0.1 * ir;
        const double form = 2. * TMath::BesselJ1( 2. * radius ) / ( 2. * radius );
        auto * h2 = dynamic_cast< TH2 * >( dir -> Get( ( "h2_rc_" + set + "_" + r ).c_str() ) );
        auto * h2s = dynamic_cast< TH2 * >( dir -> Get( ( "h2_rcshuf_" + set + "_" + r ).c_str() ) );
        if ( !h2 ) { continue; }
        auto * g_meas = new TGraphErrors();
        TGraph * g[ 5 ];
        for ( auto *& gr : g ) { gr = new TGraph(); }
        TGraph * g_ratio[ 5 ];
        for ( auto *& gr : g_ratio ) { gr = new TGraph(); }
        // unit-amplitude flow correlator for the discretized cone sum
        PlotCorr::Corr unit;
        for ( int de = 0; de < PlotCorr::k_neta; ++de )
        {
            for ( int dp = 0; dp < PlotCorr::k_nphi; ++dp ) { unit.c[ de ][ dp ] = 2. * std::cos( 2. * dp * PlotCorr::k_dphi ); }
        }
        const double pairs_all = PlotCorr::ConeVariance( unit, radius );
        const double pairs_self = PlotCorr::ConeVariance( unit, radius, 0 );
        for ( int k = 0; k < RcDecompRho::k_nclass; ++k )
        {
            const double measured = RcDecompRho::ClassVarianceRms( h2, k );
            const double shuffled = RcDecompRho::ClassVarianceRms( h2s, k );
            // fixed-N, and the v2 term per 1 % bin
            double sw = 0;
            double sv_fixed = 0;
            double sv_flow = 0;
            double sv_self = 0;
            double n_class = 0;
            for ( int bin = 10 * k + 1; bin <= 10 * k + 10; ++bin )
            {
                const double w = h_cent -> GetBinContent( bin );
                if ( w <= 0 ) { continue; }
                double var = 0;
                double amp = 0;
                double self = 0;
                for ( const auto & l : layers )
                {
                    auto * p_tow = dynamic_cast< TProfile * >( dir -> Get( ( "p_tow_" + set + "_" + l ).c_str() ) );
                    auto * p_n = dynamic_cast< TProfile * >( dir -> Get( ( "p_rc_ntow_" + r + "_" + l ).c_str() ) );
                    if ( !p_tow || !p_n ) { continue; }
                    const double n = p_n -> GetBinContent( bin );
                    var += n * std::pow( p_tow -> GetBinError( bin ), 2 );
                    n_class += w * n / 3.;
                    if ( has_planes )
                    {
                        const double a = amplitude( set, l, bin - 1, bin, true );
                        amp += n * a;
                        self += n * 2. * a * a;
                    }
                }
                sw += w;
                sv_fixed += w * var;
                sv_flow += w * 2. * form * form * amp * amp;
                sv_self += w * self;
            }
            if ( sw <= 0 || measured <= 0 ) { continue; }
            const double fixed = std::sqrt( sv_fixed / sw );
            n_class /= sw;
            double all = 0;
            double near = 0;
            double diag = 0;
            if ( corr[ k ].ok )
            {
                all = std::sqrt( std::max( 0., PlotCorr::ConeVariance( corr[ k ], radius ) ) );
                near = std::sqrt( std::max( 0., PlotCorr::ConeVariance( corr[ k ], radius, 1 ) ) );
                diag = std::sqrt( std::max( 0., PlotCorr::ConeVariance( corr[ k ], radius, 0 ) ) );
            }
            const double x = 10 * k + 5;
            const int i = g_meas -> GetN();
            g_meas -> SetPoint( i, x, measured );
            const double values[ 5 ] = { all, near, diag, fixed, shuffled };
            for ( int j = 0; j < 5; ++j )
            {
                g[ j ] -> SetPoint( i, x, values[ j ] );
                g_ratio[ j ] -> SetPoint( i, x, values[ j ] / measured );
            }
            std::cout << "DECOMP " << species << " " << set << " R " << radius << " " << 10 * k << "-" << 10 * k + 10
                      << " fixedN " << fixed << " shuffled " << shuffled << " diagonal " << diag << " nearest " << near
                      << " allpairs " << all << " measured " << measured << " ntow " << n_class << std::endl;

            // ---- v2 term, three evaluations ( variance in GeV^2 )
            if ( !has_planes ) { continue; }
            double amp_old = 0;
            for ( const auto & l : layers )
            {
                auto * p_n = dynamic_cast< TProfile * >( dir -> Get( ( "p_rc_ntow_" + r + "_" + l ).c_str() ) );
                double w = 0;
                double mean_n = 0;
                for ( int bin = 10 * k + 1; bin <= 10 * k + 10; ++bin )
                {
                    w += h_cent -> GetBinContent( bin );
                    mean_n += h_cent -> GetBinContent( bin ) * p_n -> GetBinContent( bin );
                }
                amp_old += mean_n / w * amplitude( "raw", l, 10 * k, 10 * k + 10, false );
            }
            const double var_old = 2. * form * form * amp_old * amp_old;
            const double var_bin = sv_flow / sw;
            const double var_self = sv_self / sw;
            // pair counts scale with the cone population: the discretized cone has its own number of positions
            const double var_corr = a2[ k ] * ( pairs_all - pairs_self );
            const double var_corr_self = a2[ k ] * pairs_self;
            auto sig = [ & ]( const double v ) { return std::sqrt( std::max( 0., fixed * fixed + v ) ); };
            std::cout << "V2TERM " << species << " " << set << " R " << radius << " " << 10 * k << "-" << 10 * k + 10
                      << " var_old " << var_old << " var_bin " << var_bin << " var_self " << var_self
                      << " var_corr_offdiag " << var_corr << " var_corr_self " << var_corr_self
                      << " | sigma fixedN " << fixed << " +old " << sig( var_old ) << " +bin_nodc " << sig( var_bin )
                      << " +bin " << sig( var_bin - var_self ) << " +corr " << sig( var_corr ) << " measured " << measured
                      << " f " << form << " f_discrete " << std::sqrt( pairs_all / 2. ) / ( pairs_self / 2. ) << std::endl;
            if ( ir == 4 )
            {
                const int n = g_v2[ 0 ] -> GetN();
                g_v2[ 0 ] -> SetPoint( n, x, std::sqrt( std::max( 0., var_old ) ) );
                g_v2[ 1 ] -> SetPoint( n, x, std::sqrt( std::max( 0., var_bin - var_self ) ) );
                g_v2[ 2 ] -> SetPoint( n, x, std::sqrt( std::max( 0., var_corr ) ) );
            }
        }

        auto * c = new TCanvas( ( "c_rc_decomp_" + r ).c_str(), "", 500, 700 );
        auto pads = PlotUtils::MakeRatioPads( c );
        pads.first -> cd();
        const double ymax = 2.4 * g_meas -> GetPointY( 0 );
        auto * frame = pads.first -> DrawFrame( 0, 0, 80, ymax, ";Centrality [%];#sigma( #deltaE_{T} ) [GeV]" );
        frame -> GetXaxis() -> SetLabelSize( 0 );
        g_meas -> SetMarkerStyle( 20 );
        g_meas -> SetMarkerColor( kBlack );
        g_meas -> SetLineColor( kBlack );
        const char * labels[ 5 ] = { "All tower pairs", "Diagonal + 8 neighbors", "Diagonal", "Fixed-N, independent layers", "Shuffled cones" };
        const unsigned int colors[ 5 ] = { 1, 2, 3, 4, 5 };
        const int styles[ 5 ] = { 1, 1, 1, 2, 2 };
        auto * leg = PlotUtils::MakeLegend( 0.42, 0.40, 0.93, 0.66, 0.035 );
        leg -> AddEntry( g_meas, "Measured", "P" );
        for ( int j = 0; j < 5; ++j )
        {
            if ( j < 3 && !corr[ 0 ].ok ) { continue; }
            RcDecompRho::Line( g[ j ], colors[ j ], styles[ j ] );
            g[ j ] -> Draw( "L" );
            leg -> AddEntry( g[ j ], labels[ j ], "L" );
        }
        g_meas -> Draw( "P" );
        leg -> Draw();
        PlotUtils::DrawLabel( PlotUtils::kInternal, { system, Form( "Random cones, R = %.1f", radius ), set_label }, 0.20, 0.88, 0.045, 0.055 );
        pads.first -> RedrawAxis();
        pads.second -> cd();
        auto * rframe = pads.second -> DrawFrame( 0, 0.7, 80, 1.1, ";Centrality [%];Ratio to measured" );
        PlotUtils::StyleRatioAxes( rframe, "Ratio to measured", 0.7, 1.1 );
        PlotUtils::DrawUnity( 0, 80 );
        for ( int j = 0; j < 5; ++j )
        {
            if ( j < 3 && !corr[ 0 ].ok ) { continue; }
            RcDecompRho::Line( g_ratio[ j ], colors[ j ], styles[ j ] );
            g_ratio[ j ] -> Draw( "L" );
        }
        pads.second -> RedrawAxis();
        PlotUtils::Save( c, outdir + "/rc_decomp_" + set + "_" + r + "_" + tag + "_" + species + ".pdf" );
    }

    if ( has_planes && g_v2[ 0 ] -> GetN() > 0 )
    {
        auto * c = new TCanvas( "c_rc_v2term", "", 500, 500 );
        auto * frame = c -> DrawFrame( 0, 0, 80, 4.2, ";Centrality [%];#sqrt{v_{2} term of the cone variance} [GeV]" );
        frame -> GetYaxis() -> SetTitleOffset( 1.5 );
        const char * labels[ 3 ] = { "Event plane, class averages (previous)", "Event plane, per 1 % bin, no self pairs", "Long-range correlator, v_{2}{2}" };
        auto * leg = PlotUtils::MakeLegend( 0.20, 0.52, 0.93, 0.66, 0.035 );
        for ( int j = 0; j < 3; ++j )
        {
            g_v2[ j ] -> SetMarkerStyle( PlotUtils::Marker( j ) );
            g_v2[ j ] -> SetMarkerColor( PlotUtils::Color( j ) );
            g_v2[ j ] -> SetLineColor( PlotUtils::Color( j ) );
            g_v2[ j ] -> Draw( "PL" );
            leg -> AddEntry( g_v2[ j ], labels[ j ], "PL" );
        }
        leg -> Draw();
        PlotUtils::DrawLabel( PlotUtils::kInternal, { system, "Random cones, R = 0.4", set_label }, 0.20, 0.88, 0.045, 0.055 );
        c -> RedrawAxis();
        PlotUtils::Save( c, outdir + "/rc_v2term_" + set + "_" + tag + "_" + species + ".pdf" );
    }

    // ---- k prediction: fit weights
    static const std::vector< std::pair< int, int > > windows = {
        { 1, 1 }, { 2, 2 }, { 3, 3 }, { 3, 4 }, { 4, 4 }, { 5, 5 }, { 5, 6 }, { 6, 6 }, { 7, 7 }, { 7, 8 },
        { 8, 8 }, { 9, 9 }, { 9, 10 }, { 10, 10 }, { 11, 11 }, { 11, 12 }, { 12, 12 } };
    auto * p_tow_sum = dynamic_cast< TProfile * >( dir -> Get( ( "p_tow_" + set + "_sum" ).c_str() ) );
    const bool strips = ( set == "sub1" || set == "sub1fl" );
    const double d = PlotCorr::k_dphi;
    for ( int with_flow = 0; with_flow <= ( has_planes ? 1 : 0 ); ++with_flow )
    {
        for ( int k = 0; k < RcDecompRho::k_nclass && p_tow_sum; ++k )
        {
            TGraphErrors g_w;
            TGraphErrors g_abs;
            TGraphErrors g_rel;
            TGraphErrors g_data;
            for ( const auto & w : windows )
            {
                auto * h2 = dynamic_cast< TH2 * >( dir -> Get( Form( "h2_winsig_%s_%dx%d", set.c_str(), w.first, w.second ) ) );
                if ( !h2 ) { continue; }
                auto * proj = h2 -> ProjectionY( "proj_kcheck", 10 * k + 1, 10 * k + 10 );
                const double mean = proj -> GetMean();
                const double rel = ( mean > 0 ) ? proj -> GetMeanError() / mean : 0;
                const bool used = proj -> GetEntries() > 20;
                delete proj;
                if ( !used ) { continue; }
                double sw = 0;
                double ss = 0;
                for ( int bin = 10 * k + 1; bin <= 10 * k + 10; ++bin )
                {
                    const double weight = h_cent -> GetBinContent( bin );
                    if ( weight <= 0 ) { continue; }
                    double a = 0;
                    if ( with_flow )
                    {
                        for ( const auto & l : layers ) { a += amplitude( set, l, bin - 1, bin, true ); }
                    }
                    const double var_t = std::max( 0., std::pow( p_tow_sum -> GetBinError( bin ), 2 ) - 2. * a * a );
                    double var = 0;
                    const int orientations = ( w.first == w.second ) ? 1 : 2;
                    for ( int o = 0; o < orientations; ++o )
                    {
                        const int n = ( o == 0 ) ? w.first : w.second;
                        const int m = ( o == 0 ) ? w.second : w.first;
                        var += ( var_t * PlotWindowKv2::IndependentVariance( n, m, strips ) + 2. * std::pow( n * a * std::sin( m * d ) / std::sin( d ), 2 ) ) / orientations;
                    }
                    sw += weight;
                    ss += weight * std::sqrt( var );
                }
                if ( sw <= 0 ) { continue; }
                const int i = g_w.GetN();
                const double x = w.first * w.second;
                const double y = ss / sw;
                g_w.SetPoint( i, x, y );
                g_w.SetPointError( i, 0, rel * y );
                g_abs.SetPoint( i, x, y );
                g_abs.SetPointError( i, 0, 1. );
                g_rel.SetPoint( i, x, y );
                g_rel.SetPointError( i, 0, 0.01 * y );
                g_data.SetPoint( i, x, mean );
                g_data.SetPointError( i, 0, rel * mean );
            }
            if ( g_w.GetN() < 4 ) { continue; }
            auto fit_k = [ ]( TGraphErrors & gr ) -> double
            {
                TF1 fit( "f_power_kcheck", "[0] * pow( x, [1] )", 0.8, 200 );
                fit.SetParameters( gr.GetPointY( 0 ), 0.5 );
                gr.Fit( &fit, "QN0" );
                return fit.GetParameter( 1 );
            };
            std::cout << "KPRED " << species << " " << set << ( with_flow ? " flow " : " noflow " ) << 10 * k << "-" << 10 * k + 10
                      << " k_dataweights " << fit_k( g_w ) << " k_equal_abs " << fit_k( g_abs ) << " k_equal_rel " << fit_k( g_rel )
                      << " k_data " << fit_k( g_data ) << " relerr_1x1 " << g_w.GetErrorY( 0 ) / g_w.GetPointY( 0 )
                      << " relerr_12x12 " << g_w.GetErrorY( g_w.GetN() - 1 ) / g_w.GetPointY( g_w.GetN() - 1 ) << std::endl;
        }
    }
    return 0;
}

#endif
