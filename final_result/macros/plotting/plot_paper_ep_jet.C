// plot_paper_ep_jet.C
// Paper figure: event-plane dependence of the response to embedded jets ( PYTHIA jets overlaid on Au+Au min-bias
// data ). Left: in-plane minus out-of-plane mean of the probe delta E_T ( subtracted cone sum at the truth-jet
// axis minus the embedded E_T ); right: in-plane minus out-of-plane mean jet response < pT reco / pT truth >,
// relative to the class mean, for truth jets of the given pT bin. Both corrected for the resolution of the sEPD
// second-order plane ( ep_plot.h ). Classes 0-10, 10-30, 30-50, 50-80 %. The embedded jets are isotropic with
// respect to the plane: every modulation is an effect of the background and of its subtraction.
// Input: merged output of PPG04ProbeEP.C for one overlay sample. Output: plots/paper/paper_ep_jet_<tag>.pdf.
#ifndef _PLOT_PAPER_EP_JET_C_
#define _PLOT_PAPER_EP_JET_C_

#include "ep_plot.h"

int plot_paper_ep_jet( const std::string & infile = "probeep_Jet20.root",
                       const std::string & tag = "p1",
                       const int radius = 4,
                       const int tbin = 1,
                       const int res_step = 1,
                       const double ymin_mean = -1.0,
                       const double ymax_mean = 10.5,
                       const double ymin_resp = -8.,
                       const double ymax_resp = 50. )
{
    auto * f = TFile::Open( infile.c_str() );
    if ( !f || f -> IsZombie() )
    {
        std::cout << "plot_paper_ep_jet - cannot open " << infile << std::endl;
        return 1;
    }
    auto * p_res = dynamic_cast< TProfile * >( f -> Get( "p_res2" ) );
    if ( !p_res ) { return 1; }
    const auto res = EpPlot::Resolution( p_res, res_step );
    const std::string r = Form( "r%02d", radius );
    const std::vector< int > edges = { 0, 10, 30, 50, 80 };
    const std::vector< std::string > tlabel = { "10 < p_{T}^{truth} < 20 GeV", "20 < p_{T}^{truth} < 30 GeV",
                                                "30 < p_{T}^{truth} < 40 GeV", "40 < p_{T}^{truth} < 80 GeV" };
    const auto sets = EpPlot::Sets();

    auto panels = PaperPlot::MakePanels( "c_paper_ep_jet", false );
    PaperPlot::Frame( panels.main[ 0 ], 0, ymin_mean, 80, ymax_mean,
                      ";Centrality [%];#LT#deltaE_{T}^{probe}#GT_{in} #minus #LT#deltaE_{T}^{probe}#GT_{out} [GeV]" );
    EpPlot::Zero( 0, 80 );
    PaperPlot::Frame( panels.main[ 1 ], 0, ymin_resp, 80, ymax_resp,
                      ";Centrality [%];( #LTr#GT_{in} #minus #LTr#GT_{out} ) / #LTr#GT [%]" );
    EpPlot::Zero( 0, 80 );
    auto * leg = PaperPlot::Legend( panels.main[ 0 ], 0.52, 0.72, 0.95, 4 );
    for ( unsigned int i = sets.size(); i-- > 0; )
    {
        const auto & s = sets[ i ];
        auto get = [ & ]( const std::string & what, const bool jet )
        {
            const std::string name = "p_" + what + "_" + s.set + "_" + r + ( jet ? Form( "_t%d", tbin ) : "" );
            return dynamic_cast< TProfile * >( f -> Get( name.c_str() ) );
        };
        auto * p_m = get( "probe", false );
        auto * p_msq = get( "probesq", false );
        auto * p_c = get( "probec2", false );
        auto * p_csq = get( "probesqc2", false );
        auto * j_m = get( "jes", true );
        auto * j_msq = get( "jessq", true );
        auto * j_c = get( "jesc2", true );
        auto * j_csq = get( "jessqc2", true );
        if ( !p_m || !p_msq || !p_c || !p_csq || !j_m || !j_msq || !j_c || !j_csq )
        {
            std::cout << "plot_paper_ep_jet - no profiles of " << s.set << std::endl;
            return 1;
        }
        auto * g_probe = new TGraphErrors();
        auto * g_probe_width = new TGraphErrors();
        auto * g_resp = new TGraphErrors();
        auto * g_resp_width = new TGraphErrors();
        for ( unsigned int c = 0; c + 1 < edges.size(); ++c )
        {
            const double x = 0.5 * ( edges[ c ] + edges[ c + 1 ] ) + s.dx;
            const auto m = EpPlot::Modulate( p_m, p_msq, p_c, p_csq, edges[ c ], edges[ c + 1 ], res );
            EpPlot::Add( g_probe, x, m.mean_diff );
            EpPlot::Add( g_probe_width, x, m.sigma_ratio );
            const auto j = EpPlot::Modulate( j_m, j_msq, j_c, j_csq, edges[ c ], edges[ c + 1 ], res );
            EpPlot::Value rel;
            if ( j.mean.v > 0 )
            {
                rel.v = 100. * j.mean_diff.v / j.mean.v;
                rel.e = 100. * j.mean_diff.e / j.mean.v;
            }
            EpPlot::Add( g_resp, x, rel );
            EpPlot::Add( g_resp_width, x, j.sigma_ratio );
        }
        EpPlot::Print( "probe mean in-out " + s.set + " " + r, g_probe );
        EpPlot::Print( "probe sigma in/out " + s.set + " " + r, g_probe_width );
        EpPlot::Print( Form( "response in-out [%%] %s %s t%d", s.set.c_str(), r.c_str(), tbin ), g_resp );
        EpPlot::Print( Form( "response sigma in/out %s %s t%d", s.set.c_str(), r.c_str(), tbin ), g_resp_width );
        PaperPlot::StyleData( g_probe, s.style, 1.15 );
        PaperPlot::StyleData( g_resp, s.style, 1.15 );
        panels.main[ 0 ] -> cd();
        g_probe -> Draw( "P SAME" );
        panels.main[ 1 ] -> cd();
        g_resp -> Draw( "P SAME" );
    }
    for ( const auto & s : sets )
    {
        auto * dummy = new TGraphErrors();
        PaperPlot::StyleData( dummy, s.style, 1.15 );
        leg -> AddEntry( dummy, s.label.c_str(), "p" );
    }
    panels.main[ 0 ] -> cd();
    leg -> Draw();
    PaperPlot::Label( panels.main[ 0 ], { "PYTHIA 8 jets in Au+Au data", Form( "Probe cones, R = 0.%d", radius ) }, false, 0.93, 0.925, true );
    PaperPlot::Label( panels.main[ 1 ], { Form( "anti-k_{T} R = 0.%d", radius ), tlabel[ tbin ] }, false, 0.93, 0.925, true );
    gSystem -> Exec( "mkdir -p plots/paper" );
    PaperPlot::Save( panels, Form( "plots/paper/paper_ep_jet_%s.pdf", tag.c_str() ) );
    return 0;
}

#endif  // _PLOT_PAPER_EP_JET_C_
