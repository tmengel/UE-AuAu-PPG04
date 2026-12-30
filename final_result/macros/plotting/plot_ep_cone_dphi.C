// plot_ep_cone_dphi.C
// Note figure: mean ( left ) and standard deviation ( right ) of the random-cone delta E_T against the angle
// between the cone axis and the sEPD plane, | phi - Psi_n | folded to [ 0, pi/n ], for one centrality class and
// the four tower sets. As observed: not corrected for the plane resolution. Open markers: the default set with
// the plane of the previous event of the same class ( null test ).
// Input: merged output of PPG04EPDep.C. Output: plots/ep/ep_cone_dphi<n>_<tag>_r0X_c<k>.pdf.
#ifndef _PLOT_EP_CONE_DPHI_C_
#define _PLOT_EP_CONE_DPHI_C_

#include "ep_plot.h"

namespace EpConeDphi
{
    // mean and standard deviation of the y slices; returns false if the histogram is missing
    inline bool Slices( TFile * f, const std::string & name, TGraphErrors * g_mean, TGraphErrors * g_sigma, const double dx )
    {
        auto * h2 = dynamic_cast< TH2 * >( f -> Get( name.c_str() ) );
        if ( !h2 ) { return false; }
        for ( int i = 1; i <= h2 -> GetNbinsX(); ++i )
        {
            auto * h = h2 -> ProjectionY( Form( "%s_py%d", name.c_str(), i ), i, i );
            if ( h -> GetEntries() < 10 ) { continue; }
            const double x = h2 -> GetXaxis() -> GetBinCenter( i ) + dx;
            const int n = g_mean -> GetN();
            g_mean -> SetPoint( n, x, h -> GetMean() );
            g_mean -> SetPointError( n, 0, h -> GetMeanError() );
            g_sigma -> SetPoint( n, x, h -> GetStdDev() );
            g_sigma -> SetPointError( n, 0, h -> GetStdDevError() );
        }
        return true;
    }

    inline void Range( const std::vector< TGraphErrors * > & graphs, double & lo, double & hi )
    {
        lo = 1e30;
        hi = -1e30;
        for ( auto * g : graphs )
        {
            for ( int i = 0; i < g -> GetN(); ++i )
            {
                lo = std::min( lo, g -> GetPointY( i ) - g -> GetErrorY( i ) );
                hi = std::max( hi, g -> GetPointY( i ) + g -> GetErrorY( i ) );
            }
        }
    }
}

int plot_ep_cone_dphi( const std::string & infile = "epdep.root",
                       const std::string & tag = "final",
                       const int radius = 4,
                       const int cls = 2,
                       const int harmonic = 2 )
{
    auto * f = TFile::Open( infile.c_str() );
    if ( !f || f -> IsZombie() )
    {
        std::cout << "plot_ep_cone_dphi - cannot open " << infile << std::endl;
        return 1;
    }
    const auto sets = EpPlot::Sets();
    const double xmax = M_PI / harmonic;
    std::vector< TGraphErrors * > g_mean;
    std::vector< TGraphErrors * > g_sigma;
    for ( const auto & s : sets )
    {
        g_mean.push_back( new TGraphErrors() );
        g_sigma.push_back( new TGraphErrors() );
        const std::string name = Form( "h2_dphi%d_%s_r%02d_c%d", harmonic, s.set.c_str(), radius, cls );
        if ( !EpConeDphi::Slices( f, name, g_mean.back(), g_sigma.back(), s.dx * 0.012 * xmax ) )
        {
            std::cout << "plot_ep_cone_dphi - no " << name << std::endl;
            return 1;
        }
        EpPlot::Print( name + " mean", g_mean.back() );
        EpPlot::Print( name + " sigma", g_sigma.back() );
    }
    auto * g_mix_mean = new TGraphErrors();
    auto * g_mix_sigma = new TGraphErrors();
    EpConeDphi::Slices( f, Form( "h2_mix%d_rho_r%02d_c%d", harmonic, radius, cls ), g_mix_mean, g_mix_sigma, 0. );
    EpPlot::Print( "mixed plane rho mean", g_mix_mean );
    EpPlot::Print( "mixed plane rho sigma", g_mix_sigma );

    auto panels = PaperPlot::MakePanels( "c_ep_cone_dphi", false );
    const std::string xtitle = Form( "|#phi_{cone} #minus #Psi_{%d}| [rad]", harmonic );
    for ( int p = 0; p < 2; ++p )
    {
        auto graphs = ( p == 0 ) ? g_mean : g_sigma;
        auto * g_mix = ( p == 0 ) ? g_mix_mean : g_mix_sigma;
        graphs.push_back( g_mix );
        double lo = 0;
        double hi = 0;
        EpConeDphi::Range( graphs, lo, hi );
        const double span = std::max( hi - lo, 0.05 );
        PaperPlot::Frame( panels.main[ p ], 0, lo - 0.10 * span, xmax, hi + ( p == 1 ? 1.4 : 0.75 ) * span,
                          ( ";" + xtitle + ( p == 0 ? ";#LT#deltaE_{T}#GT [GeV]" : ";#sigma(#deltaE_{T}) [GeV]" ) ).c_str() );
        if ( p == 0 ) { EpPlot::Zero( 0, xmax ); }
        g_mix -> SetMarkerStyle( 24 );
        g_mix -> SetMarkerSize( 1.15 );
        g_mix -> SetMarkerColor( kGray + 2 );
        g_mix -> SetLineColor( kGray + 2 );
        g_mix -> Draw( "P SAME" );
        for ( unsigned int i = sets.size(); i-- > 0; )
        {
            PaperPlot::StyleData( graphs[ i ], sets[ i ].style, 1.15 );
            graphs[ i ] -> Draw( "P SAME" );
        }
        if ( p == 1 )
        {
            auto * leg = PaperPlot::Legend( panels.main[ p ], 0.21, 0.935, 0.90, 5 );
            for ( unsigned int i = 0; i < sets.size(); ++i ) { leg -> AddEntry( graphs[ i ], sets[ i ].label.c_str(), "p" ); }
            leg -> AddEntry( g_mix, "Mixed plane (#rho, with flow)", "p" );
            leg -> Draw();
        }
    }
    PaperPlot::Label( panels.main[ 0 ], { Form( "Au+Au #sqrt{s_{NN}} = 200 GeV, %d#minus%d %%", 10 * cls, 10 * cls + 10 ),
                                          Form( "Random cones, R = 0.%d", radius ) }, false, 0.21, 0.925 );
    gSystem -> Exec( "mkdir -p plots/ep" );
    PaperPlot::Save( panels, Form( "plots/ep/ep_cone_dphi%d_%s_r%02d_c%d.pdf", harmonic, tag.c_str(), radius, cls ) );
    return 0;
}

#endif  // _PLOT_EP_CONE_DPHI_C_
