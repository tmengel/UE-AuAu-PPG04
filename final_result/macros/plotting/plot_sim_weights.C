#ifndef _PLOT_SIM_WEIGHTS_C_
#define _PLOT_SIM_WEIGHTS_C_

// Control figure of the simulation event weights ( output of PPG04Weights.C ).
// Per centrality class, two files:
//   sim_weights_x_<tag>_c<lo>_<hi>.pdf : E'_T of the target ( data ), of the simulation without weights,
//       with the z-vertex weight only, and with the full weight; ratio to the target below.
//   sim_weights_z_<tag>_c<lo>_<hi>.pdf : z vertex of data and simulation, ratio = weight before the cap.
// Input : weight file. Output : plots/weights/.

#include "sphenix_plot.h"

#include <TCanvas.h>
#include <TFile.h>
#include <TH1D.h>
#include <TLegend.h>

#include <iostream>
#include <string>
#include <vector>

int plot_sim_weights( const std::string & infile = "weights.root",
                      const std::string & tag = "auau_hijing",
                      const std::string & system = "Au+Au #sqrt{s_{NN}} = 200 GeV",
                      const std::string & sample = "HIJING",
                      const std::string & target = "min-bias data",
                      int class_width = 10,
                      int cent_max = 80 )
{
    PlotUtils::SetStyle();
    auto * f = TFile::Open( infile.c_str() );
    if ( !f || f -> IsZombie() )
    {
        std::cout << "plot_sim_weights - cannot open " << infile << std::endl;
        return 1;
    }

    for ( int clo = 0; clo < cent_max; clo += class_width )
    {
        int chi = clo + class_width;
        std::string ctag = Form( "_c%d_%d", clo, chi );
        auto * h_xt = dynamic_cast< TH1D * >( f -> Get( ( "h_xtarget" + ctag ).c_str() ) );
        auto * h_xs = dynamic_cast< TH1D * >( f -> Get( ( "h_xsim" + ctag ).c_str() ) );
        auto * h_xz = dynamic_cast< TH1D * >( f -> Get( ( "h_xsimz" + ctag ).c_str() ) );
        auto * h_xw = dynamic_cast< TH1D * >( f -> Get( ( "h_xsimw" + ctag ).c_str() ) );
        auto * h_zt = dynamic_cast< TH1D * >( f -> Get( ( "h_ztarget" + ctag ).c_str() ) );
        auto * h_zs = dynamic_cast< TH1D * >( f -> Get( ( "h_zsim" + ctag ).c_str() ) );
        if ( !h_xt || !h_xs || !h_xz || !h_xw || !h_zt || !h_zs || h_xt -> Integral() <= 0 || h_xs -> Integral() <= 0 )
        {
            std::cout << "plot_sim_weights - class " << clo << "-" << chi << " empty or missing, skipped" << std::endl;
            continue;
        }
        std::vector< std::string > lines = { system, Form( "%d-%d %%, %s", clo, chi, sample.c_str() ) };

        // ---- E'_T ----
        // display binning: about 60 bins over the populated range
        int nb = h_xt -> GetNbinsX();
        int b1 = nb, b2 = 1;
        for ( auto * h : { h_xt, h_xs } )
        {
            int first = h -> FindFirstBinAbove( 1e-5 * h -> GetMaximum() );
            int last = h -> FindLastBinAbove( 1e-5 * h -> GetMaximum() );
            if ( first < b1 ) { b1 = first; }
            if ( last > b2 ) { b2 = last; }
        }
        int rb = ( b2 - b1 + 1 ) / 60;
        if ( rb < 1 ) { rb = 1; }
        while ( nb % rb != 0 ) { --rb; }
        std::vector< TH1D * > hx;
        unsigned int ih = 0;
        for ( auto * h : { h_xt, h_xs, h_xz, h_xw } )
        {
            auto * c = dynamic_cast< TH1D * >( h -> Clone( Form( "%s_draw", h -> GetName() ) ) );
            c -> SetDirectory( nullptr );
            c -> Rebin( rb );
            if ( c -> Integral() > 0 ) { c -> Scale( 1. / c -> Integral(), "width" ); }
            PlotUtils::SetHistStyle( c, ih, ih > 0 );
            hx.push_back( c );
            ++ih;
        }
        double xlo = h_xt -> GetXaxis() -> GetBinLowEdge( b1 );
        double xhi = h_xt -> GetXaxis() -> GetBinUpEdge( b2 );
        double ymax = 0;
        for ( auto * h : hx ) { if ( h -> GetMaximum() > ymax ) { ymax = h -> GetMaximum(); } }

        auto * c_x = new TCanvas( ( "c_x" + ctag ).c_str(), "", 500, 700 );
        auto pads = PlotUtils::MakeRatioPads( c_x );
        pads.first -> cd();
        auto * fr = pads.first -> DrawFrame( xlo, 0., xhi, 1.9 * ymax );
        fr -> SetTitle( ";#Sigma E'_{T} [GeV];Probability density [GeV^{-1}]" );
        fr -> GetXaxis() -> SetLabelSize( 0 );
        fr -> GetYaxis() -> SetMaxDigits( 3 );
        fr -> GetXaxis() -> SetNdivisions( 505 );
        hx[ 1 ] -> Draw( "hist same" );
        hx[ 2 ] -> SetLineStyle( 2 );
        hx[ 2 ] -> Draw( "hist same" );
        hx[ 3 ] -> Draw( "hist same" );
        hx[ 0 ] -> Draw( "PE same" );
        PlotUtils::DrawLabel( PlotUtils::kInternal, lines );
        auto * leg = PlotUtils::MakeLegend( 0.20, 0.54, 0.60, 0.72, 0.035 );
        leg -> AddEntry( hx[ 0 ], ( "Target: " + target ).c_str(), "pe" );
        leg -> AddEntry( hx[ 1 ], "Simulation, no weight", "l" );
        leg -> AddEntry( hx[ 2 ], "Simulation, z-vertex weight", "l" );
        leg -> AddEntry( hx[ 3 ], "Simulation, full weight", "l" );
        leg -> Draw();
        pads.first -> RedrawAxis();

        pads.second -> cd();
        auto * fr2 = pads.second -> DrawFrame( xlo, 0., xhi, 2. );
        fr2 -> GetXaxis() -> SetTitle( "#Sigma E'_{T} [GeV]" );
        PlotUtils::StyleRatioAxes( fr2, "Sim. / target", 0., 2. );
        fr2 -> GetXaxis() -> SetNdivisions( 505 );
        PlotUtils::DrawUnity( xlo, xhi );
        for ( unsigned int i = 1; i < hx.size(); ++i )
        {
            auto * r = dynamic_cast< TH1D * >( hx[ i ] -> Clone( Form( "%s_ratio", hx[ i ] -> GetName() ) ) );
            r -> SetDirectory( nullptr );
            r -> Divide( hx[ 0 ] );
            for ( int ib = 0; ib <= r -> GetNbinsX() + 1; ++ib ) { r -> SetBinError( ib, 0. ); }
            r -> Draw( i == 3 ? "P same" : "hist same" );
        }
        pads.second -> RedrawAxis();
        PlotUtils::Save( c_x, Form( "plots/weights/sim_weights_x_%s_c%d_%d.pdf", tag.c_str(), clo, chi ) );

        // ---- z vertex ----
        std::vector< TH1D * > hz;
        ih = 0;
        for ( auto * h : { h_zt, h_zs } )
        {
            auto * c = dynamic_cast< TH1D * >( h -> Clone( Form( "%s_draw", h -> GetName() ) ) );
            c -> SetDirectory( nullptr );
            c -> Rebin( 4 );
            if ( c -> Integral() > 0 ) { c -> Scale( 1. / c -> Integral(), "width" ); }
            PlotUtils::SetHistStyle( c, ih, ih > 0 );
            hz.push_back( c );
            ++ih;
        }
        auto * c_z = new TCanvas( ( "c_z" + ctag ).c_str(), "", 500, 700 );
        auto zpads = PlotUtils::MakeRatioPads( c_z );
        zpads.first -> cd();
        auto * zfr = zpads.first -> DrawFrame( -60., 0., 60., 1.7 * hz[ 0 ] -> GetMaximum() );
        zfr -> SetTitle( ";z_{vtx} [cm];Probability density [cm^{-1}]" );
        zfr -> GetXaxis() -> SetLabelSize( 0 );
        hz[ 1 ] -> Draw( "hist same" );
        hz[ 0 ] -> Draw( "PE same" );
        PlotUtils::DrawLabel( PlotUtils::kInternal, lines );
        auto * zleg = PlotUtils::MakeLegend( 0.20, 0.63, 0.60, 0.72, 0.035 );
        zleg -> AddEntry( hz[ 0 ], "Data", "pe" );
        zleg -> AddEntry( hz[ 1 ], "Simulation", "l" );
        zleg -> Draw();
        zpads.first -> RedrawAxis();
        zpads.second -> cd();
        auto * zfr2 = zpads.second -> DrawFrame( -60., 0., 60., 4. );
        zfr2 -> GetXaxis() -> SetTitle( "z_{vtx} [cm]" );
        PlotUtils::StyleRatioAxes( zfr2, "Data / sim.", 0., 4. );
        PlotUtils::DrawUnity( -60., 60. );
        PlotUtils::DrawUnity( -60., 60., 3. );
        auto * zr = dynamic_cast< TH1D * >( hz[ 0 ] -> Clone( Form( "h_zratio%s", ctag.c_str() ) ) );
        zr -> SetDirectory( nullptr );
        zr -> Divide( hz[ 1 ] );
        zr -> Draw( "PE same" );
        zpads.second -> RedrawAxis();
        PlotUtils::Save( c_z, Form( "plots/weights/sim_weights_z_%s_c%d_%d.pdf", tag.c_str(), clo, chi ) );
    }
    return 0;
}

#endif  // _PLOT_SIM_WEIGHTS_C_
