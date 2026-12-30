// plot_ep_v3.C ( 2026-12-30 )
// Flow-term variants on Au+Au data ( PPG04EPDep_v2.C output ): does a third-harmonic term help the cone width?
// Input: merged ppg04epdepv2 file. Output: plots/ep/ep_v3_width_<tag>.pdf and the numbers on stdout.
//   left:  sigma( set ) / sigma( default rho set, sEPD n = 2 term ) against centrality, R = 0.4
//   right: coherent fraction k_opt = cov( delta, T_n ) / var( T_n ) of the strip-excluded calorimeter term T_n, i.e.
//          the scale at which subtracting k T_n minimizes the width ( n = 2: from the set without modulation,
//          n = 3: from the default set ). k_opt = 1 would mean the term as built is the right size.
// The scaled-term width follows from the stored moments: var( d - k T ) = var( d ) - 2 k cov + k^2 var( T ).
// Statistical uncertainties are not drawn ( sets are evaluated on the same cones, ratios are strongly correlated ).
// Run from the project root: root -l -b -q 'macros/plotting/plot_ep_v3.C("merged.root","final")'

#ifndef _PLOT_EP_V3_C_
#define _PLOT_EP_V3_C_

#include "paper_plot.h"

#include <TFile.h>
#include <TGraph.h>
#include <TProfile.h>
#include <TSystem.h>

#include <cmath>
#include <iostream>
#include <string>
#include <vector>

namespace PlotEpV3
{
    // event-weighted mean of a centrality profile over percentiles [ c0, c1 )
    double Mean( TFile * f, const std::string & name, const int c0, const int c1 )
    {
        auto * p = dynamic_cast< TProfile * >( f -> Get( name.c_str() ) );
        if ( !p )
        {
            std::cout << "plot_ep_v3 - missing " << name << std::endl;
            return 0;
        }
        double sum = 0;
        double n = 0;
        for ( int b = c0 + 1; b <= c1; ++b )
        {
            sum += p -> GetBinContent( b ) * p -> GetBinEntries( b );
            n += p -> GetBinEntries( b );
        }
        return n > 0 ? sum / n : 0;
    }

    double Var( TFile * f, const std::string & set, const std::string & r, const int c0, const int c1 )
    {
        const double m = Mean( f, "p_m_" + set + "_" + r, c0, c1 );
        return Mean( f, "p_msq_" + set + "_" + r, c0, c1 ) - m * m;
    }

    struct Scaled
    {
        double k { 0 };        // optimal scale
        double var { 0 };      // variance with the optimal scale
        double var_one { 0 };  // variance with scale 1
    };

    // base = "nf" ( set rhonf ) or "rho"
    Scaled Scale( TFile * f, const std::string & base, const int n, const std::string & r, const int c0, const int c1 )
    {
        const std::string set = base == "nf" ? "rhonf" : "rho";
        const std::string tag = std::to_string( n ) + "_" + r;
        const double t = Mean( f, "p_t" + tag, c0, c1 );
        const double var_t = Mean( f, "p_tsq" + tag, c0, c1 ) - t * t;
        const double cov = Mean( f, "p_t" + base + tag, c0, c1 ) - t * Mean( f, "p_m_" + set + "_" + r, c0, c1 );
        const double var = Var( f, set, r, c0, c1 );
        Scaled out;
        out.k = var_t > 0 ? cov / var_t : 0;
        out.var = var - ( var_t > 0 ? cov * cov / var_t : 0 );
        out.var_one = var - 2 * cov + var_t;
        return out;
    }
}

int plot_ep_v3( const std::string & infile = "ppg04epdepv2_auau_data.root",
                const std::string & tag    = "final" )
{
    auto * f = TFile::Open( infile.c_str() );
    if ( !f || f -> IsZombie() )
    {
        std::cout << "plot_ep_v3 - cannot open " << infile << std::endl;
        return 1;
    }
    gSystem -> Exec( "mkdir -p plots/ep" );
    const int step = 10;
    const int cmax = 60;

    // numbers for all radii
    for ( const std::string r : std::vector< std::string > { "r02", "r04", "r06" } )
    {
        std::cout << "== " << r << "  class: sigma rhonf rho rhoc rhocx rhoc3 rhocx3 rhox3 | rho - k T3: k sigma gain[%var] | nf - k T2: k sigma | 4 a3 (x plane, raw) rhonf rho rhox3 | R3(x) R2(x)" << std::endl;
        for ( int c = 0; c < 80; c += step )
        {
            TString line = Form( "%2d-%2d %%:", c, c + step );
            for ( const std::string set : std::vector< std::string > { "rhonf", "rho", "rhoc", "rhocx", "rhoc3", "rhocx3", "rhox3" } )
            {
                line += Form( " %.3f", std::sqrt( std::max( 0., PlotEpV3::Var( f, set, r, c, c + step ) ) ) );
            }
            const auto s3 = PlotEpV3::Scale( f, "rho", 3, r, c, c + step );
            const auto s2 = PlotEpV3::Scale( f, "nf", 2, r, c, c + step );
            const double var_rho = PlotEpV3::Var( f, "rho", r, c, c + step );
            line += Form( " | %.3f %.3f %.2f | %.3f %.3f |", s3.k, std::sqrt( std::max( 0., s3.var ) ), 100 * ( 1 - s3.var / var_rho ),
                          s2.k, std::sqrt( std::max( 0., s2.var ) ) );
            for ( const std::string set : std::vector< std::string > { "rhonf", "rho", "rhox3" } )
            {
                line += Form( " %+.3f", 4 * PlotEpV3::Mean( f, "p_c3_x_" + set + "_" + r, c, c + step ) );
            }
            for ( int n = 3; n >= 2; --n )
            {
                const double num = PlotEpV3::Mean( f, Form( "p_xs%d_%s", n, r.c_str() ), c, c + step ) * PlotEpV3::Mean( f, Form( "p_xn%d_%s", n, r.c_str() ), c, c + step );
                const double den = PlotEpV3::Mean( f, Form( "p_res%d", n ), c, c + step );
                line += Form( " %s%.3f", n == 3 ? "| " : "", ( num > 0 && den > 0 ) ? std::sqrt( num / den ) : -1. );
            }
            std::cout << line << std::endl;
        }
    }

    const std::string r = "r04";
    auto panels = PaperPlot::MakePanels( "c_ep_v3_width", false );
    PaperPlot::Frame( panels.main[ 0 ], 0, 0.90, cmax, 1.52, ";Centrality [%];#sigma / #sigma( default )" );
    PaperPlot::Frame( panels.main[ 1 ], 0, -0.1, cmax, 1.45, ";Centrality [%];Coherent fraction k_{opt}" );

    struct Curve { std::string set; std::string label; Color_t color; Style_t style; };
    const std::vector< Curve > curves {
        { "rhonf", "No flow term", kGray + 2, 2 },
        { "rhoc", "Calorimeter #Psi_{2}, full", kAzure + 2, 2 },
        { "rhocx", "Calorimeter #Psi_{2}, strip excluded", kAzure + 2, 1 },
        { "rhox3", "Default + n = 3 term", kRed + 1, 1 },
        { "opt3", "Default + k_{opt} #times n = 3 term", kGreen + 3, 1 } };
    auto * leg = PaperPlot::Legend( panels.main[ 0 ], 0.21, 0.74, 0.95, 5 );
    panels.main[ 0 ] -> cd();
    for ( const auto & cv : curves )
    {
        auto * g = new TGraph();
        for ( int c = 0; c < cmax; c += step )
        {
            const double var_rho = PlotEpV3::Var( f, "rho", r, c, c + step );
            const double var = cv.set == "opt3" ? PlotEpV3::Scale( f, "rho", 3, r, c, c + step ).var : PlotEpV3::Var( f, cv.set, r, c, c + step );
            g -> SetPoint( g -> GetN(), c + 0.5 * step, std::sqrt( var / var_rho ) );
        }
        PaperPlot::Line( g, cv.color, cv.style );
        g -> Draw( "L" );
        leg -> AddEntry( g, cv.label.c_str(), "l" );
    }
    leg -> Draw();
    PaperPlot::Label( panels.main[ 0 ], { "Au+Au #sqrt{s_{NN}} = 200 GeV", "Random cones, R = 0.4" }, false, 0.93, 0.925, true );

    panels.main[ 1 ] -> cd();
    auto * leg_k = PaperPlot::Legend( panels.main[ 1 ], 0.21, 0.925, 0.95, 2 );
    for ( int n = 2; n <= 3; ++n )
    {
        auto * g = new TGraph();
        for ( int c = 0; c < cmax; c += step )
        {
            g -> SetPoint( g -> GetN(), c + 0.5 * step, PlotEpV3::Scale( f, n == 2 ? "nf" : "rho", n, r, c, c + step ).k );
        }
        PaperPlot::Line( g, n == 2 ? kAzure + 2 : kRed + 1, 1 );
        g -> Draw( "L" );
        leg_k -> AddEntry( g, n == 2 ? "n = 2 term" : "n = 3 term", "l" );
    }
    leg_k -> Draw();
    PaperPlot::Text( panels.main[ 1 ], 0.21, 0.76, "Strip-excluded calorimeter #Psi_{n}" );
    const std::string out = "plots/ep/ep_v3_width_" + tag + ".pdf";
    PaperPlot::Save( panels, out );
    return 0;
}

#endif
