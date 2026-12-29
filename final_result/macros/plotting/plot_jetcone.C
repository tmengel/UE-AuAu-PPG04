// plot_jetcone.C
// Figures of the jet-cone pass ( macros/analysis/PPG04JetCone.C, merged data and overlay files of one species ):
//  1. plots/jetcone/jetcone_dphi_<tag>_<species>_<set>_c<k>.pdf: mean of delta E_T ( upper panel ) and its standard
//     deviation over that of all cones ( lower panel ) for R = 0.4 cones at |dphi| from the leading reconstructed
//     R = 0.4 jet. Data ( two trigger p_T bins ) and PYTHIA jets embedded in data with the trigger matched to a
//     truth jet above 10 GeV. The data triggers are mostly upward fluctuations of the background ( min-bias
//     events ), so the data profile is the self-correlation of the background, not a medium response.
//  2. plots/jetcone/rc_veto_<tag>_<species>_r0X.pdf: standard deviation of delta E_T against centrality for the
//     overlay cones, the overlay cones farther than R + 0.4 from every truth jet above 5 GeV, and the same cones
//     in the matched data events; lower panel: ratio to the data cones.
// The first two |dphi| bins overlap the trigger jet and are not drawn. Uncertainties are statistical.
// Lines starting with JETCONE hold the numbers.
// Run: root -l -b -q 'macros/plotting/plot_jetcone.C("data.root","overlay.root","auau","final")'
#ifndef _PLOT_JETCONE_C_
#define _PLOT_JETCONE_C_

#include "sphenix_plot.h"

#include <TFile.h>
#include <TGraphErrors.h>
#include <TH1.h>
#include <TH2.h>
#include <TMath.h>

#include <cmath>
#include <iostream>
#include <string>
#include <vector>

namespace PlotJetCone
{
    constexpr int k_ncent { 4 };
    constexpr int k_cent_edges[ k_ncent + 1 ] { 0, 10, 30, 50, 80 };

    inline void Style( TGraphErrors * g, const int color, const int marker, const double size = 1.2 )
    {
        g -> SetMarkerColor( color );
        g -> SetLineColor( color );
        g -> SetMarkerStyle( marker );
        g -> SetMarkerSize( size );
        g -> SetLineWidth( 2 );
    }

    // mean and RMS / reference against |dphi|; returns false below min_entries
    inline bool Profile( TH2 * h2, const double ref, TGraphErrors * g_mean, TGraphErrors * g_rms, const double shift, const double min_entries = 2000 )
    {
        if ( !h2 || h2 -> GetEntries() < min_entries )
        {
            return false;
        }
        for ( int b = 3; b <= h2 -> GetNbinsX(); ++b )
        {
            auto * h = h2 -> ProjectionY( "h_jc_tmp", b, b );
            const int n = g_mean -> GetN();
            const double x = h2 -> GetXaxis() -> GetBinCenter( b ) + shift;
            g_mean -> SetPoint( n, x, h -> GetMean() );
            g_mean -> SetPointError( n, 0, h -> GetMeanError() );
            g_rms -> SetPoint( n, x, h -> GetRMS() / ref );
            g_rms -> SetPointError( n, 0, h -> GetRMSError() / ref );
            delete h;
        }
        return true;
    }
}

int plot_jetcone( const std::string & data_file    = "ppg04jetcone_data.root",
                  const std::string & overlay_file = "ppg04jetcone_overlay.root",
                  const std::string & species      = "auau",
                  const std::string & tag          = "final" )
{
    using namespace PlotJetCone;
    PlotUtils::SetStyle();
    auto * fd = TFile::Open( data_file.c_str() );
    auto * fo = TFile::Open( overlay_file.c_str() );
    if ( !fd || fd -> IsZombie() || !fo || fo -> IsZombie() )
    {
        std::cout << "plot_jetcone - cannot open the inputs" << std::endl;
        return 1;
    }
    const std::string system = ( species == "auau" ) ? "Au+Au #sqrt{s_{NN}} = 200 GeV" : "O+O #sqrt{s_{NN}} = 200 GeV";
    const std::vector< std::string > sets = { "rho", "sub1", "rhonf" };
    const std::vector< std::string > set_names = { "#rho method", "iterative method", "#rho method, no flow modulation" };
    const std::vector< std::string > pt_names = { "15-20 GeV", "20-30 GeV", "> 30 GeV" };

    // 1. cones against |dphi| from the leading jet
    for ( unsigned int s = 0; s < sets.size(); ++s )
    {
        for ( int c = 0; c < 2; ++c )
        {
            const std::string key = Form( "%s_r04_c%d", sets[ s ].c_str(), c );
            auto * h_all = dynamic_cast< TH1 * >( fd -> Get( ( "h_rcall_" + key ).c_str() ) );
            if ( !h_all || h_all -> GetEntries() == 0 )
            {
                continue;
            }
            const double ref = h_all -> GetRMS();
            std::vector< TGraphErrors * > g_mean;
            std::vector< TGraphErrors * > g_rms;
            std::vector< std::string > names;
            const int colors[ 3 ] = { kBlack, kAzure + 2, kRed + 1 };
            const int markers[ 3 ] = { 20, 21, 25 };
            for ( int i = 0; i < 3; ++i )
            {
                // i = 0, 1: data, trigger bins 0 and 1; i = 2: overlay, matched triggers, bin 1
                const int p = ( i == 2 ) ? 1 : i;
                auto * h2 = dynamic_cast< TH2 * >( ( i == 2 ? fo : fd ) -> Get( Form( "h2_jc%s_%s_p%d", i == 2 ? "m" : "", key.c_str(), p ) ) );
                auto * gm = new TGraphErrors();
                auto * gr = new TGraphErrors();
                if ( !Profile( h2, ref, gm, gr, 0.02 * ( i - 1 ) ) )
                {
                    continue;
                }
                Style( gm, colors[ i ], markers[ i ] );
                Style( gr, colors[ i ], markers[ i ] );
                g_mean.push_back( gm );
                g_rms.push_back( gr );
                names.push_back( ( i == 2 ? "Embedded jet, p_{T} " : "Data, p_{T} " ) + pt_names[ p ] );
                auto * h_n = dynamic_cast< TH1 * >( ( i == 2 ? fo : fd ) -> Get( Form( "h_ntrig%s_%s_c%d", i == 2 ? "m" : "", sets[ s ].c_str(), c ) ) );
                std::cout << Form( "JETCONE dphi %s %s %2d-%2d %% %s triggers %.0f:", species.c_str(), sets[ s ].c_str(), k_cent_edges[ c ], k_cent_edges[ c + 1 ],
                                   names.back().c_str(), h_n ? h_n -> GetBinContent( p + 1 ) : -1. );
                for ( int k = 0; k < gm -> GetN(); ++k )
                {
                    std::cout << Form( " %+.2f(%.2f)/%.3f", gm -> GetY()[ k ], gm -> GetEY()[ k ], gr -> GetY()[ k ] );
                }
                std::cout << std::endl;
            }
            if ( g_mean.empty() )
            {
                continue;
            }
            auto * c_jc = new TCanvas( Form( "c_jetcone_%s", key.c_str() ), "", 500, 700 );
            const auto pads = PlotUtils::MakeRatioPads( c_jc );
            pads.first -> cd();
            auto * frame = pads.first -> DrawFrame( 0, -1.5, TMath::Pi(), 8.5, ";|#Delta#phi| from the leading jet [rad];#LT#deltaE_{T}#GT [GeV]" );
            frame -> GetXaxis() -> SetLabelSize( 0 );
            frame -> GetYaxis() -> SetTitleSize( 0.055 );
            frame -> GetYaxis() -> SetLabelSize( 0.05 );
            frame -> GetYaxis() -> SetTitleOffset( 1.3 );
            PlotUtils::DrawUnity( 0, TMath::Pi(), 0 );
            auto * leg = PlotUtils::MakeLegend( 0.33, 0.61 - 0.06 * g_mean.size(), 0.90, 0.61, 0.042 );
            for ( unsigned int i = 0; i < g_mean.size(); ++i )
            {
                g_mean[ i ] -> Draw( "P SAME" );
                leg -> AddEntry( g_mean[ i ], names[ i ].c_str(), "P" );
            }
            leg -> Draw();
            PlotUtils::DrawLabel( PlotUtils::kInternal, { system + Form( ", %d-%d %%", k_cent_edges[ c ], k_cent_edges[ c + 1 ] ), set_names[ s ] + ", R = 0.4 cones",
                                                          "Leading R = 0.4 jet, |#eta| < 0.7" }, 0.20, 0.88, 0.045, 0.06 );
            pads.first -> RedrawAxis();
            pads.second -> cd();
            auto * frame_r = pads.second -> DrawFrame( 0, 0.9, TMath::Pi(), 1.5, ";|#Delta#phi| from the leading jet [rad];#sigma / #sigma_{all cones}" );
            PlotUtils::StyleRatioAxes( frame_r, "#sigma / #sigma_{all}", 0.92, 1.48 );
            PlotUtils::DrawUnity( 0, TMath::Pi() );
            for ( auto * g : g_rms )
            {
                g -> Draw( "P SAME" );
            }
            pads.second -> RedrawAxis();
            PlotUtils::Save( c_jc, Form( "plots/jetcone/jetcone_dphi_%s_%s_%s_c%d.pdf", tag.c_str(), species.c_str(), sets[ s ].c_str(), c ) );
        }
    }

    // 2. overlay cones with the truth-jet veto against the same cones in data
    for ( const int radius : { 2, 4, 6 } )
    {
        const std::vector< std::string > kinds = { "rcda", "rcov", "rcveto" };
        const std::vector< std::string > kind_names = { "Data", "Embedded, all cones", "Embedded, truth-jet veto" };
        const int colors[ 3 ] = { kBlack, kRed + 1, kAzure + 2 };
        const int markers[ 3 ] = { 20, 25, 21 };
        auto * c_v = new TCanvas( Form( "c_rc_veto_r%02d", radius ), "", 500, 700 );
        const auto pads = PlotUtils::MakeRatioPads( c_v );
        std::vector< TGraphErrors * > g_s;
        std::vector< TGraphErrors * > g_r;
        double ymax = 0;
        bool ok = true;
        for ( unsigned int k = 0; k < kinds.size(); ++k )
        {
            auto * gs = new TGraphErrors();
            auto * gr = new TGraphErrors();
            for ( int c = 0; c < k_ncent; ++c )
            {
                auto * h2 = dynamic_cast< TH2 * >( fo -> Get( Form( "h2_%s_rho_r%02d", kinds[ k ].c_str(), radius ) ) );
                auto * h2d = dynamic_cast< TH2 * >( fo -> Get( Form( "h2_rcda_rho_r%02d", radius ) ) );
                if ( !h2 || !h2d )
                {
                    ok = false;
                    break;
                }
                auto * h = h2 -> ProjectionY( "h_v_tmp", k_cent_edges[ c ] + 1, k_cent_edges[ c + 1 ] );
                auto * hd = h2d -> ProjectionY( "h_vd_tmp", k_cent_edges[ c ] + 1, k_cent_edges[ c + 1 ] );
                if ( hd -> GetEntries() < 1000 )
                {
                    ok = false;
                }
                const double x = 0.5 * ( k_cent_edges[ c ] + k_cent_edges[ c + 1 ] ) + 1.5 * ( int( k ) - 1 );
                const double sig = h -> GetRMS();
                const double ratio = ( hd -> GetRMS() > 0 ) ? sig / hd -> GetRMS() : 0;
                gs -> SetPoint( c, x, sig );
                gs -> SetPointError( c, 0, h -> GetRMSError() );
                gr -> SetPoint( c, x, ratio );
                gr -> SetPointError( c, 0, ( sig > 0 ) ? ratio * h -> GetRMSError() / sig : 0 );
                ymax = std::max( ymax, sig );
                std::cout << Form( "JETCONE veto %s rho r%02d %2d-%2d %% %-30s cones %9.0f mean %+.3f sigma %.3f +- %.3f ratio to data %.4f", species.c_str(), radius, k_cent_edges[ c ],
                                   k_cent_edges[ c + 1 ], kind_names[ k ].c_str(), h -> GetEntries(), h -> GetMean(), sig, h -> GetRMSError(), ratio ) << std::endl;
                delete h;
                delete hd;
            }
            Style( gs, colors[ k ], markers[ k ] );
            Style( gr, colors[ k ], markers[ k ] );
            g_s.push_back( gs );
            g_r.push_back( gr );
        }
        if ( !ok )
        {
            std::cout << "plot_jetcone - too few matched cones for the veto figure, r" << radius << std::endl;
            continue;
        }
        pads.first -> cd();
        auto * frame = pads.first -> DrawFrame( 0, 0, 80, 1.75 * ymax, ";Centrality [%];#sigma( #deltaE_{T} ) [GeV]" );
        frame -> GetXaxis() -> SetLabelSize( 0 );
        frame -> GetYaxis() -> SetTitleSize( 0.055 );
        frame -> GetYaxis() -> SetLabelSize( 0.05 );
        frame -> GetYaxis() -> SetTitleOffset( 1.3 );
        auto * leg = PlotUtils::MakeLegend( 0.33, 0.43, 0.90, 0.61, 0.042 );
        for ( unsigned int k = 0; k < g_s.size(); ++k )
        {
            g_s[ k ] -> Draw( "P SAME" );
            leg -> AddEntry( g_s[ k ], kind_names[ k ].c_str(), "P" );
        }
        leg -> Draw();
        PlotUtils::DrawLabel( PlotUtils::kInternal, { system, "PYTHIA 8 Jet20 embedded in data", Form( "#rho method, R = 0.%d, |z_{vtx}| < 60 cm", radius ) }, 0.20, 0.88, 0.045, 0.06 );
        pads.first -> RedrawAxis();
        pads.second -> cd();
        auto * frame_r = pads.second -> DrawFrame( 0, 0.9, 80, 1.3, ";Centrality [%];Ratio to data" );
        PlotUtils::StyleRatioAxes( frame_r, "Ratio to data", 0.95, 1.25 );
        PlotUtils::DrawUnity( 0, 80 );
        g_r[ 2 ] -> Draw( "P SAME" );
        pads.second -> RedrawAxis();
        PlotUtils::Save( c_v, Form( "plots/jetcone/rc_veto_%s_%s_r%02d.pdf", tag.c_str(), species.c_str(), radius ) );
    }
    return 0;
}

#endif
