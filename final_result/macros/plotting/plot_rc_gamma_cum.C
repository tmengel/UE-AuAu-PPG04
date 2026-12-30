// plot_rc_gamma_cum.C
//
// Purpose: figures for the cumulant-constrained Gamma (x) Gauss description of the random-cone delta E_T
//          distributions (output of macros/analysis/PPG04GammaCum.C).
//          1. Distribution of one class and cone size with the models (constrained Gamma (x) Gauss, Gaussian,
//             single Gamma, free fit if present) and the data / model ratio.
//          2. Parameters against centrality for R = 0.2, 0.4, 0.6: theta, k, Gaussian width over total width,
//             k * theta over the mean cone E_T of the raw set; data closed, simulation open markers.
// Inputs:  data file and (optional) simulation file from PPG04GammaCum.C.
// Outputs: plots/rc/rc_gammacum_<tag>_*.pdf
//
// No parameter of the constrained model is fitted to the shape: theta, k and the Gaussian width follow from the
// second, third and fourth cumulants of the class.

#ifndef _PLOT_RC_GAMMA_CUM_C_
#define _PLOT_RC_GAMMA_CUM_C_

#include "sphenix_plot.h"

#include <TCanvas.h>
#include <TFile.h>
#include <TGraphErrors.h>
#include <TH1D.h>
#include <TLegend.h>
#include <TPad.h>

#include <cmath>
#include <iostream>
#include <string>
#include <vector>

namespace GammaCumPlot
{
    // ratio data / model with the statistical error of the data
    TH1D * Ratio( const TH1D * h_data, const TH1D * h_model, const std::string & name, int rebin )
    {
        auto * d = static_cast< TH1D * >( h_data -> Clone( ( name + "_d" ).c_str() ) );
        auto * m = static_cast< TH1D * >( h_model -> Clone( ( name + "_m" ).c_str() ) );
        d -> Rebin( rebin );
        m -> Rebin( rebin );
        auto * r = static_cast< TH1D * >( d -> Clone( name.c_str() ) );
        r -> Reset();
        for ( int i = 1; i <= d -> GetNbinsX(); ++i )
        {
            const double a = d -> GetBinContent( i );
            const double b = m -> GetBinContent( i );
            if ( a <= 0. || b <= 0. ) { continue; }
            r -> SetBinContent( i, a / b );
            r -> SetBinError( i, d -> GetBinError( i ) / b );
        }
        return r;
    }

    int Distribution( TFile * f, const std::string & tag, const std::string & system, PlotUtils::LabelStatus status,
                      int radius, int c0, int c1 )
    {
        const std::string key = Form( "r%02d_c%d", radius, c0 );
        auto * h_data = dynamic_cast< TH1D * >( f -> Get( ( "h_data_" + key ).c_str() ) );
        if ( !h_data )
        {
            std::cout << "plot_rc_gamma_cum - missing h_data_" << key << std::endl;
            return 1;
        }
        const std::vector< std::string > model = { "cum", "gauss", "gamma", "fit" };
        const std::vector< std::string > title = { "#Gamma #otimes Gauss from #kappa_{2,3,4}", "Gaussian (#kappa_{2})",
                                                   "#Gamma from #kappa_{2,3}", "#Gamma #otimes Gauss, free fit" };
        const std::vector< Color_t > color = { kRed + 1, kGray + 2, kAzure + 2, kGreen + 3 };
        const std::vector< Style_t > style = { 1, 2, 7, 9 };

        const double mean = h_data -> GetMean();
        const double sigma = h_data -> GetStdDev();
        const double xlo = mean - 5. * sigma;
        const double xhi = mean + 8. * sigma;
        const int rebin = ( sigma > 3. ) ? 4 : ( ( sigma > 1.5 ) ? 2 : 1 );

        auto * c = new TCanvas( Form( "c_gammacum_%s_%s", tag.c_str(), key.c_str() ), "", 500, 700 );
        auto pads = PlotUtils::MakeRatioPads( c );
        pads.first -> cd();
        pads.first -> SetLogy();

        auto * d = static_cast< TH1D * >( h_data -> Clone( ( "d_" + tag + key ).c_str() ) );
        d -> Rebin( rebin );
        const double ymax = d -> GetMaximum();
        auto * frame = pads.first -> DrawFrame( xlo, ymax * 2.e-7, xhi, ymax * 1.e5 );
        frame -> GetYaxis() -> SetTitle( Form( "Cones / %.1f GeV", d -> GetBinWidth( 1 ) ) );
        frame -> GetXaxis() -> SetLabelSize( 0. );

        auto * leg = PlotUtils::MakeLegend( 0.20, 0.56, 0.62, 0.74, 0.036 );
        std::vector< TH1D * > ratios;
        for ( unsigned int i = 0; i < model.size(); ++i )
        {
            auto * h = dynamic_cast< TH1D * >( f -> Get( Form( "h_%s_%s", model[ i ].c_str(), key.c_str() ) ) );
            if ( !h || h -> Integral() <= 0. ) { continue; }
            auto * m = static_cast< TH1D * >( h -> Clone( ( "m_" + tag + model[ i ] + key ).c_str() ) );
            m -> Rebin( rebin );
            m -> SetLineColor( color[ i ] );
            m -> SetLineStyle( style[ i ] );
            m -> SetLineWidth( 2 );
            m -> SetMarkerSize( 0 );
            m -> Draw( "HIST C SAME" );
            leg -> AddEntry( m, title[ i ].c_str(), "l" );
            auto * r = Ratio( h_data, h, "r_" + tag + model[ i ] + key, rebin );
            r -> SetLineColor( color[ i ] );
            r -> SetMarkerColor( color[ i ] );
            r -> SetMarkerStyle( 20 + i );
            r -> SetMarkerSize( 0.6 );
            ratios.push_back( r );
        }
        d -> SetMarkerStyle( 20 );
        d -> SetMarkerSize( 0.7 );
        d -> Draw( "PE SAME" );
        leg -> AddEntry( d, status == PlotUtils::kSimulation ? "HIJING" : "Data", "pe" );
        leg -> Draw();
        PlotUtils::DrawLabel( status, { system, Form( "Random cones, R = %.1f, %d-%d %%", 0.1 * radius, c0, c1 ) } );
        pads.first -> RedrawAxis();

        pads.second -> cd();
        auto * rframe = pads.second -> DrawFrame( xlo, 0.5, xhi, 1.5 );
        rframe -> GetXaxis() -> SetTitle( "#delta E_{T} [GeV]" );
        PlotUtils::StyleRatioAxes( rframe, "Data / model", 0.5, 1.5 );
        PlotUtils::DrawUnity( xlo, xhi );
        for ( auto * r : ratios ) { r -> Draw( "PE SAME" ); }
        pads.second -> RedrawAxis();

        PlotUtils::Save( c, Form( "plots/rc/rc_gammacum_%s_dist_%s_cent%d-%d.pdf", tag.c_str(), Form( "r%02d", radius ), c0, c1 ) );
        return 0;
    }

    // quantity q against centrality for the three cone sizes; optional division by a second graph of the same file
    void Parameter( TFile * f_data, TFile * f_sim, const std::string & tag, const std::string & system,
                    const std::string & gname, const std::string & gden, const std::string & ytitle,
                    double ymin, double ymax, const std::string & outname )
    {
        auto * c = new TCanvas( Form( "c_gammacum_%s_%s", tag.c_str(), outname.c_str() ), "", 500, 500 );
        auto * frame = c -> DrawFrame( 0., ymin, 80., ymax );
        frame -> GetXaxis() -> SetTitle( "Centrality [%]" );
        frame -> GetYaxis() -> SetTitle( ytitle.c_str() );
        auto * leg = PlotUtils::MakeLegend( 0.63, 0.62, 0.93, 0.90, 0.032 );
        const std::vector< int > radii = { 2, 4, 6 };
        for ( unsigned int ir = 0; ir < radii.size(); ++ir )
        {
            for ( int is = 0; is < 2; ++is )
            {
                auto * f = ( is == 0 ) ? f_data : f_sim;
                if ( !f ) { continue; }
                auto * g = dynamic_cast< TGraphErrors * >( f -> Get( Form( "g_%s_r%02d", gname.c_str(), radii[ ir ] ) ) );
                if ( !g ) { continue; }
                auto * out = static_cast< TGraphErrors * >( g -> Clone() );
                if ( !gden.empty() )
                {
                    auto * den = dynamic_cast< TGraphErrors * >( f -> Get( Form( "g_%s_r%02d", gden.c_str(), radii[ ir ] ) ) );
                    if ( !den ) { continue; }
                    for ( int i = 0; i < out -> GetN(); ++i )
                    {
                        const double v = den -> GetPointY( i );
                        if ( v <= 0. ) { continue; }
                        out -> SetPoint( i, out -> GetPointX( i ), out -> GetPointY( i ) / v );
                        out -> SetPointError( i, 0., out -> GetErrorY( i ) / v );
                    }
                }
                // small horizontal offset so that the simulation points do not hide the data
                for ( int i = 0; i < out -> GetN(); ++i ) { out -> SetPointX( i, out -> GetPointX( i ) + ( is == 0 ? -0.8 : 0.8 ) ); }
                out -> SetMarkerColor( PlotUtils::Color( ir ) );
                out -> SetLineColor( PlotUtils::Color( ir ) );
                out -> SetMarkerStyle( is == 0 ? PlotUtils::Marker( ir ) : PlotUtils::k_markers.at( 5 + ir ) );
                out -> Draw( "PE SAME" );
                leg -> AddEntry( out, Form( "R = %.1f, %s", 0.1 * radii[ ir ], is == 0 ? "data" : "HIJING" ), "pe" );
            }
        }
        leg -> Draw();
        PlotUtils::DrawLabel( PlotUtils::kInternal, { system, "Random cones, #rho set" } );
        c -> RedrawAxis();
        PlotUtils::Save( c, Form( "plots/rc/rc_gammacum_%s_%s.pdf", tag.c_str(), outname.c_str() ) );
    }

    // sigma of the class from kappa2 = sigma_G^2 + k theta^2
    TGraphErrors * Share( TFile * f, int radius )
    {
        auto * g_s = dynamic_cast< TGraphErrors * >( f -> Get( Form( "g_sigg_r%02d", radius ) ) );
        auto * g_k = dynamic_cast< TGraphErrors * >( f -> Get( Form( "g_k_r%02d", radius ) ) );
        auto * g_t = dynamic_cast< TGraphErrors * >( f -> Get( Form( "g_theta_r%02d", radius ) ) );
        if ( !g_s || !g_k || !g_t ) { return nullptr; }
        auto * out = new TGraphErrors();
        for ( int i = 0; i < g_s -> GetN(); ++i )
        {
            const double vg = g_s -> GetPointY( i ) * g_s -> GetPointY( i );
            const double vgam = g_k -> GetPointY( i ) * g_t -> GetPointY( i ) * g_t -> GetPointY( i );
            if ( vg + vgam <= 0. ) { continue; }
            const double share = vg / ( vg + vgam );
            const int n = out -> GetN();
            out -> SetPoint( n, g_s -> GetPointX( i ), share );
            out -> SetPointError( n, 0., g_s -> GetPointY( i ) > 0. ? 2. * share * ( 1. - share ) * g_s -> GetErrorY( i ) / g_s -> GetPointY( i ) : 0. );
        }
        return out;
    }

    void GaussShare( TFile * f_data, TFile * f_sim, const std::string & tag, const std::string & system )
    {
        auto * c = new TCanvas( Form( "c_gammacum_%s_share", tag.c_str() ), "", 500, 500 );
        auto * frame = c -> DrawFrame( 0., 0., 80., 1.5 );
        frame -> GetXaxis() -> SetTitle( "Centrality [%]" );
        frame -> GetYaxis() -> SetTitle( "#sigma_{G}^{2} / #kappa_{2}" );
        auto * leg = PlotUtils::MakeLegend( 0.63, 0.62, 0.93, 0.90, 0.032 );
        const std::vector< int > radii = { 2, 4, 6 };
        for ( unsigned int ir = 0; ir < radii.size(); ++ir )
        {
            for ( int is = 0; is < 2; ++is )
            {
                auto * f = ( is == 0 ) ? f_data : f_sim;
                if ( !f ) { continue; }
                auto * g = Share( f, radii[ ir ] );
                if ( !g ) { continue; }
                for ( int i = 0; i < g -> GetN(); ++i ) { g -> SetPointX( i, g -> GetPointX( i ) + ( is == 0 ? -0.8 : 0.8 ) ); }
                g -> SetMarkerColor( PlotUtils::Color( ir ) );
                g -> SetLineColor( PlotUtils::Color( ir ) );
                g -> SetMarkerStyle( is == 0 ? PlotUtils::Marker( ir ) : PlotUtils::k_markers.at( 5 + ir ) );
                g -> Draw( "PE SAME" );
                leg -> AddEntry( g, Form( "R = %.1f, %s", 0.1 * radii[ ir ], is == 0 ? "data" : "HIJING" ), "pe" );
            }
        }
        leg -> Draw();
        PlotUtils::DrawLabel( PlotUtils::kInternal, { system, "Random cones, #rho set" } );
        c -> RedrawAxis();
        PlotUtils::Save( c, Form( "plots/rc/rc_gammacum_%s_gauss_share.pdf", tag.c_str() ) );
    }
}  // namespace GammaCumPlot

int plot_rc_gamma_cum( const std::string & data_file = "ppg04gammacum.root",
                       const std::string & sim_file  = "",
                       const std::string & tag       = "auau",
                       const std::string & system    = "Au+Au #sqrt{s_{NN}} = 200 GeV",
                       double theta_max              = 5.,
                       double k_max                  = 10. )
{
    PlotUtils::SetStyle();

    auto * f_data = TFile::Open( data_file.c_str(), "READ" );
    if ( !f_data || f_data -> IsZombie() )
    {
        std::cout << "plot_rc_gamma_cum - cannot open " << data_file << std::endl;
        return 1;
    }
    TFile * f_sim = nullptr;
    if ( !sim_file.empty() )
    {
        f_sim = TFile::Open( sim_file.c_str(), "READ" );
        if ( !f_sim || f_sim -> IsZombie() )
        {
            std::cout << "plot_rc_gamma_cum - cannot open " << sim_file << std::endl;
            return 1;
        }
    }

    const std::vector< int > radii = { 2, 4, 6 };
    const std::vector< int > classes = { 0, 30, 60 };
    for ( const auto & radius : radii )
    {
        for ( const auto & c0 : classes )
        {
            GammaCumPlot::Distribution( f_data, tag + "_data", system, PlotUtils::kInternal, radius, c0, c0 + 10 );
        }
    }
    if ( f_sim )
    {
        GammaCumPlot::Distribution( f_sim, tag + "_hijing", "HIJING " + system, PlotUtils::kSimulation, 4, 0, 10 );
        GammaCumPlot::Distribution( f_sim, tag + "_hijing", "HIJING " + system, PlotUtils::kSimulation, 4, 60, 70 );
    }

    GammaCumPlot::Parameter( f_data, f_sim, tag, system, "theta", "", "#theta = #kappa_{4} / 3#kappa_{3} [GeV]", 0., theta_max, "theta" );
    GammaCumPlot::Parameter( f_data, f_sim, tag, system, "k", "", "k = 27#kappa_{3}^{4} / 2#kappa_{4}^{3}", 0., k_max, "k" );
    GammaCumPlot::Parameter( f_data, f_sim, tag, system, "ktheta", "rawmean", "k#theta / #LT#Sigma E_{T}^{cone}#GT", 0., 1.0, "ktheta_over_mean" );
    GammaCumPlot::GaussShare( f_data, f_sim, tag, system );
    return 0;
}

#endif
