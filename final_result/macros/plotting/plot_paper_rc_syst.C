// plot_paper_rc_syst.C
// Paper figure: relative uncertainty of sigma( delta E_T ) by source against centrality for random cones of one
// radius ( default set ), Au+Au in the left panel and O+O in the right one. The numbers are those of
// plot_rc_syst_v4.C ( same ROW inputs, same combination ); only the drawing differs: lines without markers, the
// quadrature sum as a thick black line, one legend for both panels.
// Inputs: ROW files of PPG04Syst_v2.C for the two systems, text output of the rho-parameter variation ( Au+Au ).
// Output: plots/paper/paper_rc_syst_<tag>.pdf and "PSYST" lines.
#ifndef _PLOT_PAPER_RC_SYST_C_
#define _PLOT_PAPER_RC_SYST_C_

#include "paper_plot.h"
#include "plot_rc_syst_v4.C"

int plot_paper_rc_syst( const std::string & auau_rows = "rows_auau.txt",
                        const std::string & oo_rows = "rows_oo.txt",
                        const std::string & rhovar_auau = "rhovar_auau.txt",
                        const std::string & tag = "p1",
                        const int radius = 4,
                        const double eps_em_auau = 1.6,
                        const double eps_em_oo = 1.7,
                        const double eps_ih = 1.8,
                        const double eps_oh = 3.2,
                        const double pileup_oo = 0.6 )
{
    const std::vector< std::string > files = { auau_rows, oo_rows };
    const std::vector< std::string > systems = { "Au+Au #sqrt{s_{NN}} = 200 GeV", "O+O #sqrt{s_{NN}} = 200 GeV" };
    const std::vector< double > eps_em = { eps_em_auau, eps_em_oo };
    const std::vector< double > pileup = { 0., pileup_oo };
    const std::vector< double > ymax = { 12., 3.4 };
    // 0 total, 1 scale, 2 centrality, 3 vertex, 4 masked, 5 bunch, 6 stat, 7 rho exclusion, 8 pileup
    const std::vector< std::string > names = { "Total", "Energy scale", "Centrality", "Vertex range", "Masked towers",
                                               "Bunch class", "Statistical", "#rho exclusion", "Pileup (lower side)" };
    const std::vector< int > styles = { 1, 1, 7, 9, 2, 5, 3, 1, 7 };
    const std::vector< int > colors = { kBlack, kAzure + 2, kRed + 1, kGreen + 3, kViolet - 1, kOrange + 7, kGray + 2, kMagenta + 2, kCyan + 2 };

    auto panels = PaperPlot::MakePanels( "c_paper_rc_syst" );
    for ( int s = 0; s < 2; ++s )
    {
        const auto syst = RcSystV4::Read( files[ s ], 0.1 * radius );
        if ( syst.empty() )
        {
            std::cout << "plot_paper_rc_syst - no rows for R = 0." << radius << " in " << files[ s ] << std::endl;
            return 1;
        }
        const std::vector< double > rhovar = ( s == 0 && !rhovar_auau.empty() ) ? RcSystV4::ReadRhoVar( rhovar_auau, radius ) : std::vector< double >();
        if ( s == 0 && !rhovar_auau.empty() && rhovar.size() < 8 )
        {
            std::cout << "plot_paper_rc_syst - no rho variation for R = 0." << radius << std::endl;
            return 1;
        }
        std::vector< TGraph * > graphs;
        for ( unsigned int i = 0; i < names.size(); ++i ) { graphs.push_back( new TGraph() ); }
        for ( const auto & row : syst )
        {
            const auto & v = row.second;
            const double scale = std::hypot( v[ 18 ] * eps_em[ s ], v[ 19 ] * eps_ih + v[ 20 ] * eps_oh );
            const double edges = ( row.first > 0 ) ? 0.5 * ( std::fabs( v[ 4 ] ) + std::fabs( v[ 5 ] ) ) : std::fabs( v[ 4 ] );
            const double vertex = std::fabs( v[ 2 ] );
            const double masked = std::fabs( v[ 3 ] );
            const double bunch = std::fabs( v[ 13 ] );
            const double stat = v[ 7 ];
            const unsigned int cls = row.first / 10;
            const double excl = ( cls < rhovar.size() ) ? rhovar[ cls ] : 0.;
            const double total = std::sqrt( scale * scale + edges * edges + vertex * vertex + masked * masked + bunch * bunch
                                            + stat * stat + excl * excl + pileup[ s ] * pileup[ s ] );
            const std::vector< double > values = { total, scale, edges, vertex, masked, bunch, stat, excl, pileup[ s ] };
            std::cout << "PSYST " << ( s == 0 ? "auau" : "oo" ) << " R=0." << radius << " " << row.first << "-" << row.first + 10;
            for ( unsigned int i = 0; i < values.size(); ++i )
            {
                graphs[ i ] -> SetPoint( graphs[ i ] -> GetN(), row.first + 5., values[ i ] );
                std::cout << Form( "  %.2f", values[ i ] );
            }
            std::cout << std::endl;
        }
        auto * pad = panels.main[ s ];
        PaperPlot::Frame( pad, 0, 0, 80, ymax[ s ], ";Centrality [%];Relative uncertainty [%]" );
        for ( int i = static_cast< int >( graphs.size() ) - 1; i >= 0; --i )
        {
            if ( i == 7 && rhovar.empty() ) { continue; }
            if ( i == 8 && pileup[ s ] <= 0 ) { continue; }
            PaperPlot::Line( graphs[ i ], colors[ i ], styles[ i ] );
            if ( i == 0 ) { graphs[ i ] -> SetLineWidth( 5 ); }
        }
        const double y_leg = PaperPlot::Label( pad, { systems[ s ], Form( "Random cones, R = 0.%d", radius ) } ) + 0.035;
        if ( s == 0 )
        {
            auto * leg = PaperPlot::Legend( pad, 0.20, y_leg, 0.96, 3, 2 );
            for ( unsigned int i = 0; i < 6; ++i ) { leg -> AddEntry( graphs[ i ], names[ i ].c_str(), "l" ); }
            leg -> Draw();
        }
        else
        {
            // one legend for both panels, split in two: the exclusion entry needs a line of the Au+Au style
            auto * leg = PaperPlot::Legend( pad, 0.20, y_leg, 0.96, 2, 2 );
            graphs[ 7 ] -> SetLineColor( colors[ 7 ] );
            graphs[ 7 ] -> SetLineStyle( styles[ 7 ] );
            graphs[ 7 ] -> SetLineWidth( 3 );
            for ( unsigned int i = 6; i < 9; ++i ) { leg -> AddEntry( graphs[ i ], names[ i ].c_str(), "l" ); }
            leg -> Draw();
        }
    }
    gSystem -> Exec( "mkdir -p plots/paper" );
    PaperPlot::Save( panels, Form( "plots/paper/paper_rc_syst_%s.pdf", tag.c_str() ) );
    return 0;
}

#endif  // _PLOT_PAPER_RC_SYST_C_
