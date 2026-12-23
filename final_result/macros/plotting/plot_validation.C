// plot_validation.C
// Validation overlays of up to six PPG04Hists.C outputs ( e.g. data, overlay, simulation of one
// species ): comma-separated files and labels, the first is the reference ( closed markers ), the
// others are drawn with open markers.
//   zvtx             unit-normalized vertex distribution
//   cent             unit-normalized centrality distribution ( flat for min-bias data )
//   mbdq             mean MBD charge ( N + S ) against centrality
//   rho_<layer>      mean tower rho against centrality
//   caloet_<layer>   mean calorimeter sum E_T against centrality
//   jet_<label>_r0X  jets per event and GeV in 0-10 % and 40-60 % ( all events of the sample, no
//                    cross-section weights: jet samples differ by construction )
// Output: plots/validation/<tag>_<what>_<zclass>.pdf
#ifndef _PLOT_VALIDATION_C_
#define _PLOT_VALIDATION_C_

#include "sphenix_plot.h"

#include <TFile.h>
#include <TH1.h>
#include <TH2.h>
#include <TProfile.h>

#include <algorithm>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

namespace
{
    std::vector< std::string > split_list( const std::string & text )
    {
        std::vector< std::string > out;
        std::stringstream ss( text );
        std::string item;
        while ( std::getline( ss, item, ',' ) ) { out.push_back( item ); }
        return out;
    }
}

int plot_validation( const std::string & infiles = "data.root,overlay.root",
                     const std::string & labels = "Data,Overlay",
                     const std::string & tag = "auau",
                     const std::string & system = "Au+Au #sqrt{s_{NN}} = 200 GeV",
                     const std::string & jet_label = "sub1",
                     const bool simulation = false,
                     const std::string & zclass = "z60",
                     const int radius = 4 )
{
    PlotUtils::SetStyle();
    const auto names = split_list( infiles );
    const auto texts = split_list( labels );
    if ( names.empty() || names.size() != texts.size() )
    {
        std::cout << "plot_validation - need the same number of files and labels" << std::endl;
        return 1;
    }
    std::vector< TDirectory * > dirs;
    for ( const auto & name : names )
    {
        auto * f = TFile::Open( name.c_str() );
        if ( !f || f -> IsZombie() )
        {
            std::cout << "plot_validation - cannot open " << name << std::endl;
            return 1;
        }
        auto * dir = f -> GetDirectory( zclass.c_str() );
        if ( !dir )
        {
            std::cout << "plot_validation - no directory " << zclass << " in " << name << std::endl;
            return 1;
        }
        dirs.push_back( dir );
    }
    const auto status = simulation ? PlotUtils::kSimulation : PlotUtils::kInternal;
    const std::string zline = Form( "|z_{vtx}| < %s cm", zclass.substr( 1 ).c_str() );

    // draw one histogram per file on a common frame
    auto overlay = [ & ]( const std::string & what, std::vector< TH1 * > hists, const std::string & title,
                          const std::vector< std::string > & lines, const bool logy, const double xmin, const double xmax )
    {
        double ymax = 0;
        double ymin = 1e30;
        for ( auto * h : hists )
        {
            if ( !h ) { continue; }
            for ( int b = h -> FindBin( xmin + 1e-6 ); b <= h -> FindBin( xmax - 1e-6 ); ++b )
            {
                const double y = h -> GetBinContent( b );
                ymax = std::max( ymax, y );
                if ( y > 0 ) { ymin = std::min( ymin, y ); }
            }
        }
        if ( ymax <= 0 )
        {
            std::cout << "plot_validation - nothing to draw for " << what << std::endl;
            return;
        }
        auto * c = new TCanvas( ( "c_" + what ).c_str(), "", 500, 500 );
        if ( logy ) { c -> SetLogy(); }
        c -> SetLeftMargin( 0.19 );
        auto * frame = logy ? c -> DrawFrame( xmin, 0.3 * ymin, xmax, ymax * std::pow( ymax / ymin, 0.9 ) * 10 )
                            : c -> DrawFrame( xmin, 0, xmax, 1.9 * ymax );
        frame -> SetTitle( title.c_str() );
        frame -> GetYaxis() -> SetTitleOffset( 1.75 );
        auto * leg = PlotUtils::MakeLegend( 0.55, 0.88 - 0.05 * ( lines.size() + 1 ) - 0.04 * hists.size(), 0.93,
                                            0.88 - 0.05 * ( lines.size() + 1 ), 0.032 );
        for ( unsigned int i = 0; i < hists.size(); ++i )
        {
            if ( !hists[ i ] ) { continue; }
            PlotUtils::SetHistStyle( hists[ i ], i, i > 0 );
            hists[ i ] -> SetMarkerStyle( i == 0 ? 20 : PlotUtils::Marker( 4 + i ) );
            hists[ i ] -> SetMarkerSize( 0.9 );
            hists[ i ] -> SetFillStyle( 0 );
            hists[ i ] -> Draw( "PE SAME" );
            leg -> AddEntry( hists[ i ], texts[ i ].c_str(), "p" );
        }
        leg -> Draw();
        PlotUtils::DrawLabel( status, lines, 0.23 );
        gPad -> RedrawAxis();
        PlotUtils::Save( c, Form( "plots/validation/%s_%s_%s.pdf", tag.c_str(), what.c_str(), zclass.c_str() ) );
    };

    // unit-normalized 1D distributions
    for ( const std::string what : { "zvtx", "cent" } )
    {
        std::vector< TH1 * > hists;
        for ( unsigned int i = 0; i < dirs.size(); ++i )
        {
            auto * h = dynamic_cast< TH1 * >( dirs[ i ] -> Get( ( "h_" + what ).c_str() ) );
            if ( h )
            {
                h = dynamic_cast< TH1 * >( h -> Clone( Form( "h_%s_%u", what.c_str(), i ) ) );
                h -> Rebin( what == "zvtx" ? 4 : 5 );
                if ( h -> Integral() > 0 ) { h -> Scale( 1. / h -> Integral(), "width" ); }
            }
            hists.push_back( h );
        }
        if ( what == "zvtx" )
        {
            overlay( what, hists, ";z_{vtx} [cm];Probability density [cm^{-1}]", { system, zline }, false, -60, 60 );
        }
        else
        {
            overlay( what, hists, ";Centrality [%];Probability density [%^{-1}]", { system, zline }, false, 0, 100 );
        }
    }

    // means against centrality
    struct Mean
    {
        std::string hist;
        std::string what;
        std::string title;
        bool logy;
    };
    std::vector< Mean > means = { { "h2_mbdq_cent", "mbdq", ";Centrality [%];#LT MBD charge N + S #GT", true } };
    for ( const std::string l : { "em", "ih", "oh" } )
    {
        const std::string calo = l == "em" ? "EMCal" : ( l == "ih" ? "IHCal" : "OHCal" );
        means.push_back( { "h2_rho_" + l, "rho_" + l, ";Centrality [%];#LT #rho^{" + calo + "} #GT [GeV / tower]", false } );
        means.push_back( { "h2_caloet_" + l, "caloet_" + l, ";Centrality [%];#LT #Sigma E_{T}^{" + calo + "} #GT [GeV]", false } );
    }
    for ( const auto & m : means )
    {
        std::vector< TH1 * > hists;
        for ( unsigned int i = 0; i < dirs.size(); ++i )
        {
            auto * h2 = dynamic_cast< TH2 * >( dirs[ i ] -> Get( m.hist.c_str() ) );
            TH1 * h = nullptr;
            if ( h2 )
            {
                auto * rebinned = dynamic_cast< TH2 * >( h2 -> Clone( Form( "h2_%s_%u", m.what.c_str(), i ) ) );
                rebinned -> RebinX( 5 );
                h = rebinned -> ProfileX( Form( "p_%s_%u", m.what.c_str(), i ) );
            }
            hists.push_back( h );
        }
        overlay( m.what, hists, m.title, { system, zline }, m.logy, 0, 100 );
    }

    // jets per event
    const std::vector< std::pair< int, int > > classes = { { 0, 10 }, { 40, 60 } };
    for ( const auto & cl : classes )
    {
        std::vector< TH1 * > hists;
        for ( unsigned int i = 0; i < dirs.size(); ++i )
        {
            auto * h2 = dynamic_cast< TH2 * >( dirs[ i ] -> Get( Form( "h2_jet_%s_r%02d", jet_label.c_str(), radius ) ) );
            auto * h_cent = dynamic_cast< TH1 * >( dirs[ i ] -> Get( "h_cent" ) );
            TH1 * h = nullptr;
            if ( h2 && h_cent )
            {
                h = h2 -> ProjectionY( Form( "h_jet_%d_%u", cl.first, i ), cl.first + 1, cl.second );
                h -> Rebin( 4 );
                const double nevt = h_cent -> Integral( cl.first + 1, cl.second );
                if ( nevt > 0 ) { h -> Scale( 1. / nevt, "width" ); }
            }
            hists.push_back( h );
        }
        overlay( Form( "jet_%s_r%02d_cent%d-%d", jet_label.c_str(), radius, cl.first, cl.second ), hists,
                 ";p_{T}^{jet} [GeV];1/N_{evt} dN/dp_{T} [GeV^{-1}]",
                 { system, Form( "anti-k_{t} R = %.1f, %s jets", 0.1 * radius, jet_label.c_str() ), Form( "%d-%d%%, %s", cl.first, cl.second, zline.c_str() ) },
                 true, 0, 100 );
    }
    return 0;
}

#endif  // _PLOT_VALIDATION_C_
