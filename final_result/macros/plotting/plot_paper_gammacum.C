// plot_paper_gammacum.C
// Paper figure, two panels at the standard size of a figure with ratio pads:
//   1. delta E_T distribution of one Au+Au class and cone size ( default 0-10 %, R = 0.4 ) with the Gamma
//      function folded with a Gaussian whose three parameters follow from the second to fourth cumulants ( no
//      fit to the shape ), the Gaussian of the same variance and the Gamma function of the same variance and
//      third cumulant, all as lines, and the ratio of the data to each below;
//   2. theta = kappa_4 / 3 kappa_3 against centrality for R = 0.2, 0.4, 0.6: data as closed markers, the data
//      with shuffled towers as open markers of the same color ( shifted by 2 % in centrality ), HIJING as lines with bands of the statistical
//      uncertainty.
// Layout: MakePanels gives two single panels; the first one is split here into a main and a ratio pad whose
// x axis is at the height of the other one. The legend of panel 1 sits under the distribution, where the
// logarithmic frame is empty; those of panel 2 along the bottom, below every point.
// Inputs: outputs of macros/analysis/PPG04GammaCum.C for data, HIJING and data with shuffled towers.
// Output: plots/paper/paper_gammacum_<tag>.pdf
#ifndef _PLOT_PAPER_GAMMACUM_C_
#define _PLOT_PAPER_GAMMACUM_C_

#include "paper_plot.h"

namespace PaperGammaCum
{
    const int k_canvas_height_px = PaperPlot::k_height_ratio_px;  // the standard height of a figure with ratio pads
    const std::vector< int > k_open = { 24, 25, 27 };
    const double k_min_counts = 10.;

    // histogram as a graph of its bin centers in [ lo, hi ], scaled
    inline TGraph * Curve( const TH1 * h, const double lo, const double hi, const double scale )
    {
        auto * g = new TGraph();
        for ( int i = 1; i <= h -> GetNbinsX(); ++i )
        {
            const double x = h -> GetBinCenter( i );
            if ( x < lo || x > hi || h -> GetBinContent( i ) <= 0. ) { continue; }
            g -> SetPoint( g -> GetN(), x, h -> GetBinContent( i ) * scale );
        }
        return g;
    }
}

int plot_paper_gammacum( const std::string & data_file = "gc_auau_data_c10.root",
                         const std::string & sim_file = "gc_auau_hijing_c10.root",
                         const std::string & shuf_file = "gc_auau_data_shuf_c10.root",
                         const std::string & tag = "p1",
                         const int radius = 4,
                         const int c0 = 0,
                         const int c1 = 10,
                         const double theta_max = 3.6 )
{
    auto * fd = TFile::Open( data_file.c_str() );
    auto * fs = TFile::Open( sim_file.c_str() );
    auto * fh = TFile::Open( shuf_file.c_str() );
    if ( !fd || fd -> IsZombie() || !fs || fs -> IsZombie() || !fh || fh -> IsZombie() )
    {
        std::cout << "plot_paper_gammacum - cannot open the inputs" << std::endl;
        return 1;
    }
    const std::string system = "Au+Au #sqrt{s_{NN}} = 200 GeV";
    auto panels = PaperPlot::MakePanels( "c_paper_gammacum", false, 2 );
    panels.canvas -> SetCanvasSize( 2 * PaperPlot::k_panel_px, PaperGammaCum::k_canvas_height_px );

    // ---- panel 1: distribution and ratio ----
    const std::string key = Form( "r%02d_c%d", radius, c0 );
    auto * h_in = dynamic_cast< TH1D * >( fd -> Get( ( "h_data_" + key ).c_str() ) );
    if ( !h_in )
    {
        std::cout << "plot_paper_gammacum - missing h_data_" << key << std::endl;
        return 1;
    }
    const double sigma = h_in -> GetStdDev();
    const int rebin = ( sigma > 3. ) ? 4 : ( ( sigma > 1.5 ) ? 2 : 1 );
    auto * h_data = static_cast< TH1D * >( h_in -> Clone( "h_paper_gammacum_data" ) );
    h_data -> Rebin( rebin );
    const double scale = 1. / ( h_data -> Integral() * h_data -> GetBinWidth( 1 ) );
    double xmin = h_data -> GetMean();
    double xmax = xmin;
    auto * g_data = new TGraphErrors();
    for ( int i = 1; i <= h_data -> GetNbinsX(); ++i )
    {
        if ( h_data -> GetBinContent( i ) < PaperGammaCum::k_min_counts ) { continue; }
        xmin = std::min( xmin, h_data -> GetBinLowEdge( i ) );
        xmax = std::max( xmax, h_data -> GetBinLowEdge( i + 1 ) );
        const int n = g_data -> GetN();
        g_data -> SetPoint( n, h_data -> GetBinCenter( i ), h_data -> GetBinContent( i ) * scale );
        g_data -> SetPointError( n, 0., h_data -> GetBinError( i ) * scale );
    }
    const double lo = xmin;
    const double hi = xmax;
    xmin -= 0.04 * ( hi - lo );
    xmax += 0.04 * ( hi - lo );
    const double ymin = 0.4 * PaperGammaCum::k_min_counts * scale;
    // three label lines above the maximum
    const double ymax = std::pow( 10., ( std::log10( 1.5 * PaperPlot::Max( g_data ) ) - 0.37 * std::log10( ymin ) ) / 0.63 );

    // the ratio pad gets the bottom margin ( in pixels ) of the single panels, so that the x axes line up
    const double split = PaperPlot::k_split;
    const double bottom_px = 0.155 * PaperGammaCum::k_canvas_height_px;
    panels.main[ 0 ] -> cd();
    auto * pad_top = new TPad( "c_paper_gammacum_top", "", 0., split, 1., 1. );
    pad_top -> SetLeftMargin( 0.17 );
    pad_top -> SetRightMargin( 0.03 );
    pad_top -> SetTopMargin( 0.035 / ( 1. - split ) );
    pad_top -> SetBottomMargin( 0.025 );
    pad_top -> SetLogy();
    pad_top -> Draw();
    panels.main[ 0 ] -> cd();
    auto * pad_bot = new TPad( "c_paper_gammacum_bot", "", 0., 0., 1., split );
    pad_bot -> SetLeftMargin( 0.17 );
    pad_bot -> SetRightMargin( 0.03 );
    pad_bot -> SetTopMargin( 0.03 );
    pad_bot -> SetBottomMargin( bottom_px / ( split * PaperGammaCum::k_canvas_height_px ) );
    pad_bot -> Draw();

    PaperPlot::Frame( pad_top, xmin, ymin, xmax, ymax, ";;Probability density [GeV^{-1}]", 1 );
    PaperPlot::Frame( pad_bot, xmin, 0.35, xmax, 1.65, ";#deltaE_{T} [GeV];Data / model", 2 );
    PlotUtils::DrawUnity( xmin, xmax );
    const std::vector< std::string > model = { "gauss", "gamma", "cum" };
    const std::vector< std::string > title = { "Gaussian (#kappa_{2})", "#Gamma (#kappa_{2,3})", "#Gamma#kern[0.25]{#otimes}#kern[0.25]{G}auss (#kappa_{2,3,4})" };
    const std::vector< Color_t > color = { kGray + 2, kAzure + 2, kRed + 1 };
    const std::vector< Style_t > style = { 2, 7, 1 };
    // under the distribution: the frame is empty there
    auto * leg = PaperPlot::Legend( pad_top, 0.345, 0.37, 0.78, 4 );
    leg -> SetMargin( 0.20 );
    PaperPlot::StyleData( g_data, 0, 1.0 );
    leg -> AddEntry( g_data, "Data", "p" );
    std::vector< TGraph * > curves( model.size(), nullptr );
    for ( unsigned int i = 0; i < model.size(); ++i )
    {
        auto * h = dynamic_cast< TH1D * >( fd -> Get( Form( "h_%s_%s", model[ i ].c_str(), key.c_str() ) ) );
        if ( !h )
        {
            std::cout << "plot_paper_gammacum - missing h_" << model[ i ] << "_" << key << std::endl;
            return 1;
        }
        auto * m = static_cast< TH1D * >( h -> Clone( Form( "h_paper_gammacum_%s", model[ i ].c_str() ) ) );
        m -> Rebin( rebin );
        pad_top -> cd();
        curves[ i ] = PaperGammaCum::Curve( m, lo, hi, scale );
        PaperPlot::Line( curves[ i ], color[ i ], style[ i ] );
        // ratio data / model: a line for the two references, points with the errors of the data for the model
        pad_bot -> cd();
        auto * g_ratio = new TGraphErrors();
        for ( int j = 0; j < g_data -> GetN(); ++j )
        {
            const double v = m -> GetBinContent( m -> FindBin( g_data -> GetX()[ j ] ) ) * scale;
            if ( v <= 0. ) { continue; }
            const int n = g_ratio -> GetN();
            g_ratio -> SetPoint( n, g_data -> GetX()[ j ], g_data -> GetY()[ j ] / v );
            g_ratio -> SetPointError( n, 0., g_data -> GetEY()[ j ] / v );
        }
        if ( model[ i ] == "cum" )
        {
            PaperPlot::StyleData( g_ratio, 0, 0.9 );
            g_ratio -> SetMarkerColor( color[ i ] );
            g_ratio -> SetLineColor( color[ i ] );
            g_ratio -> Draw( "PZ SAME" );
        }
        else
        {
            PaperPlot::Line( g_ratio, color[ i ], style[ i ] );
        }
    }
    for ( int i = static_cast< int >( model.size() ) - 1; i >= 0; --i ) { leg -> AddEntry( curves[ i ], title[ i ].c_str(), "l" ); }
    pad_top -> cd();
    g_data -> Draw( "PZ SAME" );
    leg -> Draw();
    PaperPlot::Label( pad_top, { system, Form( "R = 0.%d cones, %d#minus%d%%", radius, c0, c1 ) }, false, 0.94,
                      1. - 0.075 / ( 1. - split ), true );
    pad_top -> RedrawAxis();
    pad_bot -> RedrawAxis();

    // ---- panel 2: theta against centrality, measured and with shuffled towers ----
    const std::vector< int > radii = { 2, 4, 6 };
    auto * pad = panels.main[ 1 ];
    PaperPlot::Frame( pad, 0., 0., 80., theta_max, ";Centrality [%];#theta = #kappa_{4} / 3#kappa_{3} [GeV]" );
    // two rows along the bottom of the frame, below every point
    auto * leg_r = PaperPlot::Legend( pad, 0.20, 0.275, 0.95, 1, 3 );
    leg_r -> SetMargin( 0.22 );
    auto * leg_k = PaperPlot::Legend( pad, 0.20, 0.228, 0.95, 1, 2 );
    leg_k -> SetMargin( 0.13 );
    std::vector< TGraphErrors * > g_all;
    for ( unsigned int i = 0; i < radii.size(); ++i )
    {
        const std::string name = Form( "g_theta_r%02d", radii[ i ] );
        auto * g = dynamic_cast< TGraphErrors * >( fd -> Get( name.c_str() ) );
        auto * g_shuf = dynamic_cast< TGraphErrors * >( fh -> Get( name.c_str() ) );
        auto * g_sim = dynamic_cast< TGraphErrors * >( fs -> Get( name.c_str() ) );
        if ( !g || !g_shuf || !g_sim )
        {
            std::cout << "plot_paper_gammacum - missing " << name << std::endl;
            return 1;
        }
        PaperPlot::Band( static_cast< TGraphErrors * >( g_sim -> Clone() ), PlotUtils::Color( i ) );
        auto * out = static_cast< TGraphErrors * >( g -> Clone() );
        PaperPlot::StyleData( out, i );
        auto * out_shuf = static_cast< TGraphErrors * >( g_shuf -> Clone() );
        PaperPlot::StyleData( out_shuf, i );
        out_shuf -> SetMarkerStyle( PaperGammaCum::k_open[ i ] );
        PaperPlot::Dodge( out_shuf, 2.0 );  // beside the closed markers of the smaller cones, which are at the same height
        g_all.push_back( out_shuf );
        g_all.push_back( out );
        leg_r -> AddEntry( out, Form( "R = 0.%d", radii[ i ] ), "p" );
        for ( int j = 0; j < out -> GetN(); ++j )
        {
            std::cout << Form( "THETA R=0.%d %2.0f%%  data %.3f +- %.3f  hijing %.3f +- %.3f  shuffled %.3f +- %.3f", radii[ i ], out -> GetX()[ j ],
                               out -> GetY()[ j ], out -> GetEY()[ j ], g_sim -> GetY()[ j ], g_sim -> GetEY()[ j ], out_shuf -> GetY()[ j ],
                               out_shuf -> GetEY()[ j ] )
                      << std::endl;
        }
    }
    for ( auto * g : g_all ) { g -> Draw( "PZ SAME" ); }
    auto * g_open = new TGraphErrors();
    g_open -> SetMarkerStyle( 24 );
    g_open -> SetMarkerSize( 1.2 );
    g_open -> SetMarkerColor( kGray + 2 );
    leg_k -> AddEntry( g_open, "Shuffled towers", "p" );
    auto * g_key = new TGraphErrors();
    g_key -> SetLineColor( kGray + 2 );
    g_key -> SetLineWidth( 3 );
    g_key -> SetFillColorAlpha( kGray + 2, 0.30 );
    leg_k -> AddEntry( g_key, "HIJING", "lf" );
    leg_r -> Draw();
    leg_k -> Draw();
    PaperPlot::Label( pad, { system, "Random cones" }, false, 0.94, 0.925, true );
    gSystem -> Exec( "mkdir -p plots/paper" );
    PaperPlot::Save( panels, Form( "plots/paper/paper_gammacum_%s.pdf", tag.c_str() ) );
    return 0;
}

#endif  // _PLOT_PAPER_GAMMACUM_C_
