// plot_paper_var_mu.C
// Paper figure: variance of the random-cone delta E_T against the mean unsubtracted E_T of the cone in 5 %
// centrality classes ( 0-90 % ), Au+Au and O+O in one frame ( left panel, both axes logarithmic ), and the ratio
// to the line sigma^2 = s^2 + kappa < E_T^cone > fitted to the O+O data ( right panel ).
// Data are markers ( statistical uncertainties are smaller than the markers ), HIJING is drawn as lines in the
// color of its system, the fit as a dashed gray line. The two systems share the frame because the figure tests
// whether they follow one line; the panels are therefore not split by system.
// The graphs and the fit are those of plot_rc_var_mu.C ( its functions are reused ); s and kappa of every
// series are printed ( lines starting with VARMU ) and belong in the caption, not on the plot.
// Inputs: merged files of the histogram pass, data and HIJING of both systems.
// Output: plots/paper/paper_var_mu_<tag>.pdf
#ifndef _PLOT_PAPER_VAR_MU_C_
#define _PLOT_PAPER_VAR_MU_C_

#include "paper_plot.h"
#include "plot_rc_var_mu.C"

int plot_paper_var_mu( const std::string & auau_data = "auau_data.root",
                       const std::string & oo_data = "oo_data.root",
                       const std::string & auau_sim = "auau_sim_hijing.root",
                       const std::string & oo_sim = "oo_sim_hijing.root",
                       const std::string & tag = "p1",
                       const std::string & set = "rho",
                       const int radius = 4,
                       const double fit_max = 6.0 )
{
    const std::vector< std::string > files = { auau_data, oo_data, auau_sim, oo_sim };
    const std::vector< std::string > names = { "Au+Au data", "O+O data", "HIJING Au+Au", "HIJING O+O" };
    const std::vector< unsigned int > colors = { 0, 1, 0, 1 };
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
            std::cout << "plot_paper_var_mu - cannot open " << files[ i ] << std::endl;
            return 1;
        }
        auto * g = RcVarMu::Graph( f, set, radius );
        if ( !g )
        {
            std::cout << "plot_paper_var_mu - missing histograms in " << files[ i ] << std::endl;
            return 1;
        }
        graphs.push_back( g );
        // fit range scaled with the cone area, as in plot_rc_var_mu.C
        const double fmax = fit_max * radius * radius / 16.;
        auto * fit = new TF1( Form( "f_paper_lin_%u", i ), "[0]*[0]+[1]*x", 0, 1e3 );
        fit -> SetParameters( 1.0, 0.5 );
        g -> Fit( fit, "QN", "", 0, fmax );
        fits.push_back( fit );
        std::cout << Form( "VARMU %s R = 0.%d %-13s s %.3f +- %.3f GeV  kappa %.3f +- %.3f GeV  ( fit below %.1f GeV )",
                           set.c_str(), radius, names[ i ].c_str(), std::fabs( fit -> GetParameter( 0 ) ), fit -> GetParError( 0 ),
                           fit -> GetParameter( 1 ), fit -> GetParError( 1 ), fmax ) << std::endl;
        for ( int j = 0; j < g -> GetN(); ++j )
        {
            xmin = std::min( xmin, g -> GetPointX( j ) );
            xmax = std::max( xmax, g -> GetPointX( j ) );
            ymin = std::min( ymin, g -> GetPointY( j ) );
            ymax = std::max( ymax, g -> GetPointY( j ) );
        }
    }
    auto * line = fits[ 1 ];   // O+O data
    line -> SetLineColor( kGray + 2 );
    line -> SetLineStyle( 2 );
    line -> SetLineWidth( 3 );
    line -> SetNpx( 1000 );
    xmin *= 0.6;
    xmax *= 1.6;
    line -> SetRange( xmin, xmax );

    auto panels = PaperPlot::MakePanels( "c_paper_var_mu" );
    const std::string xtitle = "#LTE_{T}^{cone}#GT [GeV]";

    auto * pad = panels.main[ 0 ];
    pad -> SetLogx();
    pad -> SetLogy();
    PaperPlot::Frame( pad, xmin, ymin * 0.14, xmax, ymax * 3.3, ";" + xtitle + ";#sigma^{2}(#deltaE_{T}) [GeV^{2}]" );
    line -> Draw( "SAME" );
    PaperPlot::Line( graphs[ 2 ], PlotUtils::Color( colors[ 2 ] ), 1 );
    PaperPlot::Line( graphs[ 3 ], PlotUtils::Color( colors[ 3 ] ), 1 );
    for ( unsigned int i = 0; i < 2; ++i )
    {
        PaperPlot::StyleData( graphs[ i ], colors[ i ], 1.15 );
        graphs[ i ] -> Draw( "P SAME" );
    }
    auto * leg = PaperPlot::Legend( pad, 0.53, 0.515, 0.95, 5 );
    for ( unsigned int i = 0; i < graphs.size(); ++i ) { leg -> AddEntry( graphs[ i ], names[ i ].c_str(), i < 2 ? "p" : "l" ); }
    leg -> AddEntry( line, "Fit to O+O data", "l" );
    leg -> Draw();
    PaperPlot::Label( pad, { "Au+Au, O+O #sqrt{s_{NN}} = 200 GeV", Form( "Random cones, R = 0.%d", radius ) } );

    auto * rpad = panels.main[ 1 ];
    rpad -> SetLogx();
    PaperPlot::Frame( rpad, xmin, 0.6, xmax, 2.3, ";" + xtitle + ";Ratio to fit" );
    auto * unity = new TLine( xmin, 1, xmax, 1 );
    unity -> SetLineStyle( 2 );
    unity -> SetLineColor( kGray + 2 );
    unity -> SetLineWidth( 3 );
    unity -> Draw();
    for ( const unsigned int i : { 2u, 3u, 0u, 1u } )
    {
        auto * g_ratio = dynamic_cast< TGraph * >( graphs[ i ] -> Clone() );
        std::cout << "VARMU ratio to line " << names[ i ] << ":";
        for ( int j = 0; j < g_ratio -> GetN(); ++j )
        {
            g_ratio -> SetPointY( j, g_ratio -> GetPointY( j ) / line -> Eval( g_ratio -> GetPointX( j ) ) );
            std::cout << Form( " %.3f", g_ratio -> GetPointY( j ) );
        }
        std::cout << std::endl;
        g_ratio -> Draw( i < 2 ? "P SAME" : "L SAME" );
    }
    PaperPlot::Label( rpad, { "Au+Au, O+O #sqrt{s_{NN}} = 200 GeV", Form( "Random cones, R = 0.%d", radius ) }, false, 0.93, 0.925, true );

    gSystem -> Exec( "mkdir -p plots/paper" );
    PaperPlot::Save( panels, Form( "plots/paper/paper_var_mu_%s.pdf", tag.c_str() ) );
    return 0;
}

#endif  // _PLOT_PAPER_VAR_MU_C_
