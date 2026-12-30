// plot_ep_jet_dphi.C
// Note figure: mean jet response ( left ) and relative width of the response ( right ) against the angle between
// the truth-jet axis and the sEPD second-order plane, for one centrality class ( 0: 0-10, 1: 10-30, 2: 30-50,
// 3: 50-80 % ) and truth-pT bin, for the four tower sets. As observed: not corrected for the plane resolution.
// Input: merged output of PPG04ProbeEP.C for one overlay sample.
// Output: plots/ep/ep_jet_dphi_<tag>_r0X_c<k>_t<j>.pdf.
#ifndef _PLOT_EP_JET_DPHI_C_
#define _PLOT_EP_JET_DPHI_C_

#include "plot_ep_cone_dphi.C"

int plot_ep_jet_dphi( const std::string & infile = "probeep_Jet20.root",
                      const std::string & tag = "final",
                      const int radius = 4,
                      const int cls = 1,
                      const int tbin = 1 )
{
    auto * f = TFile::Open( infile.c_str() );
    if ( !f || f -> IsZombie() )
    {
        std::cout << "plot_ep_jet_dphi - cannot open " << infile << std::endl;
        return 1;
    }
    const std::vector< std::string > clabel = { "0#minus10 %", "10#minus30 %", "30#minus50 %", "50#minus80 %" };
    const std::vector< std::string > tlabel = { "10 < p_{T}^{truth} < 20 GeV", "20 < p_{T}^{truth} < 30 GeV",
                                                "30 < p_{T}^{truth} < 40 GeV", "40 < p_{T}^{truth} < 80 GeV" };
    const auto sets = EpPlot::Sets();
    const double xmax = M_PI / 2.;
    std::vector< TGraphErrors * > g_mean;
    std::vector< TGraphErrors * > g_rel;
    for ( const auto & s : sets )
    {
        g_mean.push_back( new TGraphErrors() );
        auto * g_sigma = new TGraphErrors();
        const std::string name = Form( "h2_jes_dphi_%s_r%02d_c%d_t%d", s.set.c_str(), radius, cls, tbin );
        if ( !EpConeDphi::Slices( f, name, g_mean.back(), g_sigma, s.dx * 0.012 * xmax ) )
        {
            std::cout << "plot_ep_jet_dphi - no " << name << std::endl;
            return 1;
        }
        auto * g = new TGraphErrors();
        for ( int i = 0; i < g_sigma -> GetN(); ++i )
        {
            const double m = g_mean.back() -> GetPointY( i );
            if ( m <= 0 ) { continue; }
            g -> SetPoint( g -> GetN(), g_sigma -> GetPointX( i ), g_sigma -> GetPointY( i ) / m );
            g -> SetPointError( g -> GetN() - 1, 0, g_sigma -> GetErrorY( i ) / m );
        }
        g_rel.push_back( g );
        EpPlot::Print( name + " mean", g_mean.back() );
        EpPlot::Print( name + " sigma/mean", g );
    }
    auto panels = PaperPlot::MakePanels( "c_ep_jet_dphi", false );
    for ( int p = 0; p < 2; ++p )
    {
        auto & graphs = ( p == 0 ) ? g_mean : g_rel;
        double lo = 0;
        double hi = 0;
        EpConeDphi::Range( graphs, lo, hi );
        const double span = std::max( hi - lo, 0.02 );
        PaperPlot::Frame( panels.main[ p ], 0, lo - 0.10 * span, xmax, hi + ( p == 1 ? 1.2 : 0.75 ) * span,
                          p == 0 ? ";|#phi_{jet} #minus #Psi_{2}| [rad];#LTp_{T}^{reco} / p_{T}^{truth}#GT"
                                 : ";|#phi_{jet} #minus #Psi_{2}| [rad];Relative width of p_{T}^{reco} / p_{T}^{truth}" );
        for ( unsigned int i = sets.size(); i-- > 0; )
        {
            PaperPlot::StyleData( graphs[ i ], sets[ i ].style, 1.15 );
            graphs[ i ] -> Draw( "P SAME" );
        }
        if ( p == 1 )
        {
            auto * leg = PaperPlot::Legend( panels.main[ p ], 0.21, 0.935, 0.90, 4 );
            for ( unsigned int i = 0; i < sets.size(); ++i ) { leg -> AddEntry( graphs[ i ], sets[ i ].label.c_str(), "p" ); }
            leg -> Draw();
        }
    }
    PaperPlot::Label( panels.main[ 0 ], { "PYTHIA 8 jets in Au+Au, " + clabel[ cls ],
                                          Form( "R = 0.%d, %s", radius, tlabel[ tbin ].c_str() ) }, false, 0.21, 0.925 );
    gSystem -> Exec( "mkdir -p plots/ep" );
    PaperPlot::Save( panels, Form( "plots/ep/ep_jet_dphi_%s_r%02d_c%d_t%d.pdf", tag.c_str(), radius, cls, tbin ) );
    return 0;
}

#endif  // _PLOT_EP_JET_DPHI_C_
