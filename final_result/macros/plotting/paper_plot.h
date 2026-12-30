// paper_plot.h
// Shared layout of the paper figures ( macros/plotting/plot_paper_*.C ). It sits on top of the official sPHENIX
// style ( sphenix_plot.h ) and only fixes what the style leaves open:
//   - one canvas per figure, Au+Au in the left panel and O+O in the right one ( MakePanels ), so the two systems
//     are read side by side and the selection text is written once;
//   - every text in pixel units ( font 43 ): the same size in a main pad and in a ratio pad, and 10 to 11 pt on the
//     page when the canvas ( 1000 px wide ) is included at the full text width;
//   - at most three label lines in a panel ( status line, system, one selection ); the rest goes into the caption;
//   - data as closed markers with statistical bars and open boxes for the systematic uncertainty ( Boxes );
//     simulation and calculations as lines with a band for their uncertainty ( Band ), never as markers;
//   - points of several series at the same x are displaced ( Dodge ) only when they would hide each other.
// Axis ranges are set by the caller so that the data fill the frame ( legend in the free corner, no empty half ).
#ifndef _PAPER_PLOT_H_
#define _PAPER_PLOT_H_

#include "sphenix_plot.h"

#include <TGraphAsymmErrors.h>
#include <TGraphErrors.h>

#include <fstream>
#include <map>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

namespace PaperPlot
{
    const int k_font = 43;
    const int k_title_px = 28;
    const int k_label_px = 25;
    const int k_text_px = 25;
    const int k_legend_px = 22;
    const int k_panel_px = 500;      // width of one panel
    const int k_height_px = 470;     // canvas height without ratio pads
    const int k_height_ratio_px = 640;
    const double k_split = 0.31;     // height fraction of the ratio pad

    struct Panels
    {
        TCanvas * canvas { nullptr };
        std::vector< TPad * > main;
        std::vector< TPad * > ratio;
    };

    // n_panel side-by-side panels, each with its own axes; with_ratio adds a ratio pad under each
    inline Panels MakePanels( const std::string & name, const bool with_ratio = false, const int n_panel = 2 )
    {
        PlotUtils::SetStyle();
        Panels p;
        p.canvas = new TCanvas( name.c_str(), "", n_panel * k_panel_px, with_ratio ? k_height_ratio_px : k_height_px );
        for ( int i = 0; i < n_panel; ++i )
        {
            const double x1 = static_cast< double >( i ) / n_panel;
            const double x2 = static_cast< double >( i + 1 ) / n_panel;
            p.canvas -> cd();
            auto * top = new TPad( Form( "%s_main%d", name.c_str(), i ), "", x1, with_ratio ? k_split : 0., x2, 1. );
            top -> SetLeftMargin( 0.17 );
            top -> SetRightMargin( 0.03 );
            top -> SetTopMargin( 0.035 );
            top -> SetBottomMargin( with_ratio ? 0.025 : 0.155 );
            top -> Draw();
            p.main.push_back( top );
            if ( !with_ratio ) { continue; }
            p.canvas -> cd();
            auto * bot = new TPad( Form( "%s_ratio%d", name.c_str(), i ), "", x1, 0., x2, k_split );
            bot -> SetLeftMargin( 0.17 );
            bot -> SetRightMargin( 0.03 );
            bot -> SetTopMargin( 0.03 );
            bot -> SetBottomMargin( 0.37 );
            bot -> Draw();
            p.ratio.push_back( bot );
        }
        return p;
    }

    // frame with pixel-sized text. kind: 0 = single pad, 1 = main pad above a ratio pad ( no x labels ), 2 = ratio pad
    inline TH1 * Frame( TPad * pad, const double xmin, const double ymin, const double xmax, const double ymax,
                        const std::string & title, const int kind = 0 )
    {
        pad -> cd();
        auto * frame = pad -> DrawFrame( xmin, ymin, xmax, ymax );
        frame -> SetTitle( title.c_str() );
        for ( auto * axis : { frame -> GetXaxis(), frame -> GetYaxis() } )
        {
            axis -> SetTitleFont( k_font );
            axis -> SetLabelFont( k_font );
            axis -> SetTitleSize( k_title_px );
            axis -> SetLabelSize( k_label_px );
        }
        frame -> GetXaxis() -> SetNdivisions( 505 );
        frame -> GetYaxis() -> SetNdivisions( kind == 2 ? 504 : 506 );
        frame -> GetXaxis() -> SetTitleOffset( 1.05 );
        frame -> GetYaxis() -> SetTitleOffset( 1.45 );
        if ( kind == 1 )
        {
            frame -> GetXaxis() -> SetLabelSize( 0 );
            frame -> GetXaxis() -> SetTitleSize( 0 );
        }
        if ( kind == 2 )
        {
            frame -> GetXaxis() -> SetTickLength( 0.07 );
        }
        return frame;
    }

    // label block: status line and up to two more lines. Returns the y below the block.
    inline double Label( TPad * pad, const std::vector< std::string > & lines, const bool simulation = false,
                         const double x = 0.21, const double y = 0.925, const bool right = false )
    {
        pad -> cd();
        TLatex tex;
        tex.SetNDC();
        tex.SetTextFont( k_font );
        tex.SetTextSize( k_text_px );
        tex.SetTextAlign( right ? 33 : 13 );
        const double dy = 1.30 * k_text_px / ( pad -> GetWh() * pad -> GetAbsHNDC() );
        double yy = y;
        tex.DrawLatex( x, yy, simulation ? "#it{#bf{sPHENIX}} Simulation" : "#it{#bf{sPHENIX}} Internal" );
        for ( const auto & line : lines )
        {
            yy -= dy;
            tex.DrawLatex( x, yy, line.c_str() );
        }
        return yy - dy;
    }

    // one free text line ( panel tag, fit result )
    inline void Text( TPad * pad, const double x, const double y, const std::string & text, const int align = 13,
                      const Color_t color = kBlack, const int size_px = k_text_px )
    {
        pad -> cd();
        TLatex tex;
        tex.SetNDC();
        tex.SetTextFont( k_font );
        tex.SetTextSize( size_px );
        tex.SetTextAlign( align );
        tex.SetTextColor( color );
        tex.DrawLatex( x, y, text.c_str() );
    }

    // legend with n_rows rows of the legend text size, upper edge at y2
    inline TLegend * Legend( TPad * pad, const double x1, const double y2, const double x2, const int n_rows,
                             const int n_col = 1 )
    {
        const double dy = 1.35 * k_legend_px / ( pad -> GetWh() * pad -> GetAbsHNDC() );
        auto * leg = new TLegend( x1, y2 - n_rows * dy, x2, y2 );
        leg -> SetBorderSize( 0 );
        leg -> SetFillStyle( 0 );
        leg -> SetTextFont( k_font );
        leg -> SetTextSize( k_legend_px );
        leg -> SetNColumns( n_col );
        leg -> SetMargin( n_col > 1 ? 0.30 : 0.18 );
        return leg;
    }

    // data series i: closed marker, statistical bars
    inline void StyleData( TGraph * g, const unsigned int i, const double size = 1.3 )
    {
        g -> SetMarkerStyle( PlotUtils::Marker( i ) );
        g -> SetMarkerSize( ( PlotUtils::Marker( i ) == 33 ) ? 1.5 * size : size );
        g -> SetMarkerColor( PlotUtils::Color( i ) );
        g -> SetLineColor( PlotUtils::Color( i ) );
        g -> SetLineWidth( 2 );
    }

    // line with a band of its y errors ( simulation, calculation ); draw before the data
    inline void Band( TGraphErrors * g, const Color_t color, const Style_t line_style = 1, const double alpha = 0.30 )
    {
        g -> SetLineColor( color );
        g -> SetLineStyle( line_style );
        g -> SetLineWidth( 3 );
        g -> SetFillColorAlpha( color, alpha );
        g -> SetMarkerSize( 0 );
        g -> Draw( "E3 SAME" );
        g -> Draw( "LX SAME" );
    }

    // line without uncertainty
    inline void Line( TGraph * g, const Color_t color, const Style_t line_style = 1 )
    {
        g -> SetLineColor( color );
        g -> SetLineStyle( line_style );
        g -> SetLineWidth( 3 );
        g -> Draw( "L SAME" );
    }

    // open boxes of the relative systematic uncertainty ( percent, lower and upper ) around the points of g
    inline TGraphAsymmErrors * Boxes( TGraphErrors * g, const std::vector< std::pair< double, double > > & percent,
                                      const double half_width )
    {
        auto * box = new TGraphAsymmErrors();
        for ( int i = 0; i < g -> GetN() && i < static_cast< int >( percent.size() ); ++i )
        {
            const double y = g -> GetPointY( i );
            box -> SetPoint( i, g -> GetPointX( i ), y );
            box -> SetPointError( i, half_width, half_width, 0.01 * percent[ i ].first * y, 0.01 * percent[ i ].second * y );
        }
        box -> SetFillStyle( 0 );
        box -> SetLineColor( g -> GetMarkerColor() );
        box -> SetLineWidth( 1 );
        box -> Draw( "5 SAME" );
        return box;
    }

    // displace all points of g by dx
    inline void Dodge( TGraph * g, const double dx )
    {
        for ( int i = 0; i < g -> GetN(); ++i ) { g -> SetPointX( i, g -> GetPointX( i ) + dx ); }
    }

    // total systematic uncertainty of sigma ( percent, lower and upper ) per 10 % class from
    // calib/paper/rc_syst_totals_v*.txt, lines "system R class lower upper"
    inline std::vector< std::pair< double, double > > ReadSyst( const std::string & file, const std::string & system,
                                                               const int radius )
    {
        std::vector< std::pair< double, double > > out;
        std::ifstream in( file );
        std::string line;
        const std::string r = Form( "0.%d", radius );
        while ( std::getline( in, line ) )
        {
            if ( line.empty() || line[ 0 ] == '#' ) { continue; }
            std::istringstream ss( line );
            std::string sys, rad, cls;
            double lo = 0;
            double up = 0;
            ss >> sys >> rad >> cls >> lo >> up;
            if ( sys == system && rad == r ) { out.emplace_back( lo, up ); }
        }
        return out;
    }

    inline double Max( TGraph * g )
    {
        double m = -1e30;
        for ( int i = 0; i < g -> GetN(); ++i ) { m = std::max( m, g -> GetPointY( i ) ); }
        return m;
    }

    inline void Save( const Panels & p, const std::string & outfile )
    {
        for ( auto * pad : p.main ) { pad -> RedrawAxis(); }
        for ( auto * pad : p.ratio ) { pad -> RedrawAxis(); }
        PlotUtils::Save( p.canvas, outfile );
    }
}  // namespace PaperPlot

#endif  // _PAPER_PLOT_H_
