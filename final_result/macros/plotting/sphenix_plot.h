#ifndef _SPHENIX_PLOT_H_
#define _SPHENIX_PLOT_H_

// sphenix_plot.h -- shared plotting helpers for this project (from .claude-brain)
//
// One place for the sPHENIX label, legends, ratio canvases and saving, so every
// macro produces consistent figures. Applies the official sPhenixStyle.
//
// Usage in a macro:
//   #include "sphenix_plot.h"
//   PlotUtils::SetStyle();
//   auto * c = new TCanvas( "c_jet_pt", "", 500, 500 );
//   ...
//   PlotUtils::DrawLabel( PlotUtils::kInternal, { "Au+Au #sqrt{s_{NN}} = 200 GeV",
//                                               "anti-k_{t} R = 0.4" } );
//   PlotUtils::Save( c, "plots/jets/jet_pt.pdf" );

#include <sPhenixStyle.C>

#include <TCanvas.h>
#include <TColor.h>
#include <TH1.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TLine.h>
#include <TPad.h>
#include <TStyle.h>
#include <TSystem.h>

#include <iostream>
#include <string>
#include <utility>
#include <vector>

namespace PlotUtils
{
    enum LabelStatus
    {
        kInternal = 0,
        kSimulation,
        kPreliminary,  // only for plots approved at a General Meeting
        kNone
    };

    // series styles: closed markers for data, open for MC/reference
    inline static const std::vector< Color_t > k_colors = { kBlack, kAzure + 2, kRed + 1, kGreen + 3, kViolet - 1, kOrange + 7 };
    inline static const std::vector< Style_t > k_markers = { 20, 21, 33, 34, 22, 24, 25, 27 };

    inline void SetStyle()
    {
        SetsPhenixStyle();
        gStyle -> SetOptStat( 0 );
    }

    inline Color_t Color( unsigned int i ) { return k_colors.at( i % k_colors.size() ); }
    inline Style_t Marker( unsigned int i ) { return k_markers.at( i % k_markers.size() ); }

    inline void SetHistStyle( TH1 * h, unsigned int i, bool is_mc = false )
    {
        h -> SetLineColor( Color( i ) );
        h -> SetMarkerColor( Color( i ) );
        h -> SetMarkerStyle( is_mc ? k_markers.at( 5 + ( i % 3 ) ) : Marker( i ) );
        h -> SetLineWidth( 2 );
    }

    // sPHENIX label + extra lines, top left in NDC. Returns y below the last line.
    inline double DrawLabel( LabelStatus status,
                             const std::vector< std::string > & lines = {},
                             double x = 0.20,
                             double y = 0.88,
                             double size = 0.04,
                             double dy = 0.05 )
    {
        TLatex tex;
        tex.SetNDC();
        tex.SetTextFont( 42 );
        tex.SetTextSize( size );
        tex.SetTextAlign( 13 );

        std::string head = "#it{#bf{sPHENIX}}";
        if ( status == kInternal ) { head += " Internal"; }
        else if ( status == kSimulation ) { head += " Simulation"; }
        else if ( status == kPreliminary ) { head += " Preliminary"; }

        if ( status != kNone )
        {
            tex.DrawLatex( x, y, head.c_str() );
            y -= dy;
        }
        for ( const auto & line : lines )
        {
            tex.DrawLatex( x, y, line.c_str() );
            y -= dy;
        }
        return y;
    }

    inline TLegend * MakeLegend( double x1 = 0.55, double y1 = 0.66, double x2 = 0.93, double y2 = 0.83, double size = 0.035 )
    {
        auto * leg = new TLegend( x1, y1, x2, y2 );
        leg -> SetBorderSize( 0 );
        leg -> SetFillStyle( 0 );
        leg -> SetTextFont( 42 );
        leg -> SetTextSize( size );
        return leg;
    }

    // Two pads split at y = split. Returns { top, bottom }; draw the main plot in
    // top, the ratio in bottom. Text sizes in the bottom pad should be scaled by
    // ( 1 - split ) / split relative to the top.
    inline std::pair< TPad *, TPad * > MakeRatioPads( TCanvas * c, double split = 0.30 )
    {
        c -> cd();
        auto * top = new TPad( Form( "%s_top", c -> GetName() ), "", 0.0, split, 1.0, 1.0 );
        top -> SetBottomMargin( 0.02 );
        top -> Draw();

        c -> cd();
        auto * bot = new TPad( Form( "%s_bot", c -> GetName() ), "", 0.0, 0.0, 1.0, split );
        bot -> SetTopMargin( 0.02 );
        bot -> SetBottomMargin( 0.35 );
        bot -> Draw();

        return { top, bot };
    }

    inline void StyleRatioAxes( TH1 * frame, const std::string & ytitle = "Ratio", double ymin = 0.0, double ymax = 2.0 )
    {
        frame -> GetYaxis() -> SetTitle( ytitle.c_str() );
        frame -> GetYaxis() -> SetRangeUser( ymin, ymax );
        frame -> GetYaxis() -> SetNdivisions( 505 );
        frame -> GetXaxis() -> SetLabelSize( 0.11 );
        frame -> GetXaxis() -> SetTitleSize( 0.11 );
        frame -> GetYaxis() -> SetLabelSize( 0.09 );
        frame -> GetYaxis() -> SetTitleSize( 0.09 );
        frame -> GetYaxis() -> SetTitleOffset( 0.7 );
        frame -> GetXaxis() -> SetTitleOffset( 1.2 );
    }

    inline TLine * DrawUnity( double xmin, double xmax, double y = 1.0 )
    {
        auto * line = new TLine( xmin, y, xmax, y );
        line -> SetLineStyle( 2 );
        line -> SetLineColor( kGray + 2 );
        line -> SetLineWidth( 2 );
        line -> Draw();
        return line;
    }

    // Save to the given path (PDF by default), creating the directory.
    inline void Save( TCanvas * c, const std::string & outfile )
    {
        std::string dir = gSystem -> DirName( outfile.c_str() );
        gSystem -> Exec( Form( "mkdir -p %s", dir.c_str() ) );
        c -> SaveAs( outfile.c_str() );
        std::cout << "Wrote " << outfile << std::endl;
    }

}  // namespace PlotUtils

#endif  // _SPHENIX_PLOT_H_
