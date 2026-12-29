// plot_rc_var_mu.C
// Variance of the random-cone delta E_T against the mean raw E_T of the cone, <E_T^cone>, in 5 % centrality
// classes ( 0-90 % ), for Au+Au and O+O data and HIJING in one frame, from the outputs of
// macros/analysis/PPG04Hists_v2.C / _v3.C ( h2_rc_<set>_r0X and h2_rc_raw_r0X ).
// Reason: for independent sources the variance is proportional to their number, hence to <E_T^cone>, and a
// term that does not depend on the collision ( electronic noise, pileup ) adds a constant:
//   sigma^2 = s^2 + kappa <E_T^cone>,   kappa = <e^2> / <e> of the sources for no correlation.
// The line is fitted to the O+O data only and drawn over the full range, so that the Au+Au points test it.
// Each series is also fitted alone for <E_T^cone> below fit_max ( printed: s, kappa ). The second number
// printed for s is the tower estimate sqrt( sum_L N_L rms_L^2 ) from the single-tower RMS of the raw towers in
// the 90-100 % class ( p_tow_raw_<layer>, p_rc_ntow_r0X_<layer> ): the noise of uncorrelated towers.
// The centrality of the simulation is its own: the abscissa is measured in each sample, no weight is needed.
// Output: plots/rc/rc_var_mu_<tag>_<set>_r0X.pdf
#ifndef _PLOT_RC_VAR_MU_C_
#define _PLOT_RC_VAR_MU_C_

#include "sphenix_plot.h"

#include <TF1.h>
#include <TFile.h>
#include <TGraph.h>
#include <TH1.h>
#include <TH2.h>
#include <TProfile.h>

#include <cmath>
#include <iostream>
#include <string>
#include <vector>

namespace RcVarMu
{
    // variance against the raw cone mean in 5 % classes
    inline TGraph * Graph( TFile * f, const std::string & set, const int radius )
    {
        auto * h2 = dynamic_cast< TH2 * >( f -> Get( Form( "z60/h2_rc_%s_r%02d", set.c_str(), radius ) ) );
        auto * h2_raw = dynamic_cast< TH2 * >( f -> Get( Form( "z60/h2_rc_raw_r%02d", radius ) ) );
        if ( !h2 || !h2_raw ) { return nullptr; }
        auto * g = new TGraph();
        for ( int c = 0; c < 90; c += 5 )
        {
            auto * h = h2 -> ProjectionY( "h_var_tmp", c + 1, c + 5 );
            auto * h_raw = h2_raw -> ProjectionY( "h_mu_tmp", c + 1, c + 5 );
            if ( h -> GetEntries() > 1000 ) { g -> AddPoint( h_raw -> GetMean(), h -> GetStdDev() * h -> GetStdDev() ); }
            delete h;
            delete h_raw;
        }
        return g;
    }

    // sqrt( sum_L N_L rms_L^2 ) of the raw towers in the 90-100 % class
    inline double TowerNoise( TFile * f, const int radius )
    {
        double var = 0;
        for ( const std::string layer : { "em", "ih", "oh" } )
        {
            auto * p = dynamic_cast< TProfile * >( f -> Get( ( "z60/p_tow_raw_" + layer ).c_str() ) );
            auto * p_n = dynamic_cast< TProfile * >( f -> Get( Form( "z60/p_rc_ntow_r%02d_%s", radius, layer.c_str() ) ) );
            if ( !p || !p_n ) { return -1; }
            auto * q = p -> Rebin( 10, "p_noise_tmp" );
            auto * q_n = p_n -> Rebin( 10, "p_n_tmp" );
            var += q_n -> GetBinContent( 10 ) * q -> GetBinError( 10 ) * q -> GetBinError( 10 );
            delete q;
            delete q_n;
        }
        return std::sqrt( var );
    }
}

int plot_rc_var_mu( const std::string & auau_data = "auau_data.root",
                    const std::string & oo_data = "oo_data.root",
                    const std::string & auau_sim = "auau_sim_hijing.root",
                    const std::string & oo_sim = "oo_sim_hijing.root",
                    const std::string & tag = "final",
                    const std::string & set = "rho",
                    const int radius = 4,
                    const double fit_max = 6.0,
                    const std::string & setlabel = "#rho subtraction" )
{
    PlotUtils::SetStyle();
    const std::vector< std::string > files = { auau_data, oo_data, auau_sim, oo_sim };
    const std::vector< std::string > names = { "Au+Au data", "O+O data", "HIJING Au+Au", "HIJING O+O" };
    const std::vector< int > colors = { 0, 2, 0, 2 };
    const std::vector< int > markers = { 20, 21, 24, 25 };
    std::vector< TGraph * > graphs;
    std::vector< TF1 * > fits;
    double xmin = 1e9;
    double xmax = 0;
    double ymin = 1e9;
    double ymax = 0;
    for ( unsigned int i = 0; i < files.size(); ++i )
    {
        auto * f = TFile::Open( files[ i ].c_str() );
        if ( !f || f -> IsZombie() )
        {
            std::cout << "plot_rc_var_mu - cannot open " << files[ i ] << std::endl;
            return 1;
        }
        auto * g = RcVarMu::Graph( f, set, radius );
        if ( !g )
        {
            std::cout << "plot_rc_var_mu - missing histograms in " << files[ i ] << std::endl;
            return 1;
        }
        g -> SetMarkerStyle( markers[ i ] );
        g -> SetMarkerColor( PlotUtils::Color( colors[ i ] ) );
        g -> SetLineColor( PlotUtils::Color( colors[ i ] ) );
        g -> SetMarkerSize( 1.0 );
        graphs.push_back( g );
        // fit range scaled with the cone area, so that the same classes enter at every radius
        const double fmax = fit_max * radius * radius / 16.;
        auto * fit = new TF1( Form( "f_lin_%u", i ), "[0]*[0]+[1]*x", 0, 1e3 );
        fit -> SetParameters( 1.0, 0.5 );
        g -> Fit( fit, "QN", "", 0, fmax );
        fits.push_back( fit );
        std::cout << Form( "VARMU %s R = 0.%d %-13s s %.3f +- %.3f GeV  kappa %.3f +- %.3f GeV  ( fit below %.1f GeV )  tower noise %.3f GeV",
                           set.c_str(), radius, names[ i ].c_str(), std::fabs( fit -> GetParameter( 0 ) ), fit -> GetParError( 0 ),
                           fit -> GetParameter( 1 ), fit -> GetParError( 1 ), fmax, RcVarMu::TowerNoise( f, radius ) ) << std::endl;
        for ( int j = 0; j < g -> GetN(); ++j )
        {
            xmin = std::min( xmin, g -> GetPointX( j ) );
            xmax = std::max( xmax, g -> GetPointX( j ) );
            ymin = std::min( ymin, g -> GetPointY( j ) );
            ymax = std::max( ymax, g -> GetPointY( j ) );
        }
    }
    auto * line = fits[ 1 ];  // O+O data
    line -> SetLineColor( kGray + 2 );
    line -> SetLineStyle( 2 );
    line -> SetLineWidth( 2 );
    line -> SetNpx( 1000 );

    auto * c_var = new TCanvas( "c_rc_var_mu", "", 500, 700 );
    auto pads = PlotUtils::MakeRatioPads( c_var );
    pads.first -> SetLogx();
    pads.first -> SetLogy();
    pads.second -> SetLogx();
    xmin *= 0.6;
    xmax *= 1.6;
    pads.first -> cd();
    auto * frame = pads.first -> DrawFrame( xmin, ymin * 0.5, xmax, ymax * 400 );
    frame -> SetTitle( ";;#sigma^{2}( #delta E_{T} ) [GeV^{2}]" );
    frame -> GetXaxis() -> SetLabelSize( 0 );
    line -> SetRange( xmin, xmax );
    line -> Draw( "SAME" );
    auto * leg = PlotUtils::MakeLegend( 0.20, 0.46, 0.62, 0.70, 0.042 );
    for ( unsigned int i = 0; i < graphs.size(); ++i )
    {
        graphs[ i ] -> Draw( "P SAME" );
        leg -> AddEntry( graphs[ i ], names[ i ].c_str(), "p" );
    }
    leg -> AddEntry( line, "s^{2} + #kappa#LT E_{T}^{cone} #GT, O+O data", "l" );
    leg -> Draw();
    PlotUtils::DrawLabel( PlotUtils::kInternal, { "Au+Au and O+O #sqrt{s_{NN}} = 200 GeV",
                                                  Form( "Random cones R = 0.%d, %s", radius, setlabel.c_str() ) },
                          0.20, 0.88, 0.045, 0.058 );
    PlotUtils::DrawLabel( PlotUtils::kNone, { Form( "s = %.2f GeV", std::fabs( line -> GetParameter( 0 ) ) ),
                                              Form( "#kappa = %.2f GeV", line -> GetParameter( 1 ) ) }, 0.66, 0.20, 0.042, 0.058 );
    pads.second -> cd();
    auto * frame_r = pads.second -> DrawFrame( xmin, 0.5, xmax, 2.5 );
    frame_r -> SetTitle( ";#LT E_{T}^{cone} #GT [GeV];Ratio to line" );
    PlotUtils::StyleRatioAxes( frame_r, "Ratio to line", 0.5, 2.5 );
    PlotUtils::DrawUnity( xmin, xmax );
    for ( unsigned int i = 0; i < graphs.size(); ++i )
    {
        auto * g_ratio = dynamic_cast< TGraph * >( graphs[ i ] -> Clone() );
        for ( int j = 0; j < g_ratio -> GetN(); ++j )
        {
            g_ratio -> SetPointY( j, g_ratio -> GetPointY( j ) / line -> Eval( g_ratio -> GetPointX( j ) ) );
        }
        g_ratio -> Draw( "P SAME" );
    }
    pads.first -> RedrawAxis();
    pads.second -> RedrawAxis();
    PlotUtils::Save( c_var, Form( "plots/rc/rc_var_mu_%s_%s_r%02d.pdf", tag.c_str(), set.c_str(), radius ) );
    return 0;
}

#endif  // _PLOT_RC_VAR_MU_C_
