// plot_ep_truth_jet.C
// Event-plane dependence of the jet response in the Au+Au simulation ( PYTHIA jets in HIJING with the flow
// afterburner ): in-plane minus out-of-plane mean response relative to the class mean, against the generator-level
// Psi_2 and, as in data, against the reconstructed sEPD Psi_2 with the sub-event resolution correction. The
// subtraction always uses the reconstructed plane. Classes 0-10, 10-30, 30-50, 50-80 %. One panel per input
// ( sample and truth-pT bin ).
// Inputs: merged outputs of PPG04EPDepTruth.C for two samples. Output: plots/ep/ep_truth_jet_<tag>.pdf.
#ifndef _PLOT_EP_TRUTH_JET_C_
#define _PLOT_EP_TRUTH_JET_C_

#include "ep_plot.h"

int plot_ep_truth_jet( const std::string & file_a = "epdeptruth_Jet10.root",
                       const int tbin_a = 0,
                       const std::string & file_b = "epdeptruth_Jet20.root",
                       const int tbin_b = 1,
                       const std::string & tag = "v1",
                       const int radius = 4,
                       const int res_step = 1,
                       const double ymin = -15.,
                       const double ymax = 105. )
{
    const std::vector< int > edges = { 0, 10, 30, 50, 80 };
    const std::vector< std::string > tlabel = { "10 < p_{T}^{truth} < 20 GeV", "20 < p_{T}^{truth} < 30 GeV",
                                                "30 < p_{T}^{truth} < 40 GeV", "40 < p_{T}^{truth} < 80 GeV" };
    const std::string r = Form( "r%02d", radius );
    struct Series
    {
        std::string set;
        std::string plane;
        std::string label;
        unsigned int style;
        double dx;
    };
    const std::vector< Series > series = { { "rhonf", "t", "No flow term, truth #Psi_{2}", 1, -2.4 },
                                           { "rhonf", "r", "No flow term, sEPD #Psi_{2}", 3, -0.8 },
                                           { "rho", "t", "Flow term, truth #Psi_{2}", 0, 0.8 },
                                           { "rho", "r", "Flow term, sEPD #Psi_{2}", 2, 2.4 } };
    auto panels = PaperPlot::MakePanels( "c_ep_truth_jet", false );
    const std::string files[ 2 ] { file_a, file_b };
    const int tbins[ 2 ] { tbin_a, tbin_b };
    TLegend * leg = nullptr;
    for ( int ip = 0; ip < 2; ++ip )
    {
        auto * f = TFile::Open( files[ ip ].c_str() );
        if ( !f || f -> IsZombie() )
        {
            std::cout << "plot_ep_truth_jet - cannot open " << files[ ip ] << std::endl;
            return 1;
        }
        auto * p_res = dynamic_cast< TProfile * >( f -> Get( "p_res2" ) );
        if ( !p_res ) { return 1; }
        const auto res_sub = EpPlot::Resolution( p_res, res_step );
        const std::vector< double > res_one( 100, 1. );
        PaperPlot::Frame( panels.main[ ip ], 0, ymin, 80, ymax, ";Centrality [%];( #LTr#GT_{in} #minus #LTr#GT_{out} ) / #LTr#GT [%]" );
        EpPlot::Zero( 0, 80 );
        if ( ip == 0 ) { leg = PaperPlot::Legend( panels.main[ 0 ], 0.42, 0.72, 0.95, 4 ); }
        for ( const auto & s : series )
        {
            auto get = [ & ]( const std::string & name ) { return dynamic_cast< TProfile * >( f -> Get( ( name + Form( "_t%d", tbins[ ip ] ) ).c_str() ) ); };
            auto * j_m = get( "p_jes_" + s.set + "_" + r );
            auto * j_msq = get( "p_jessq_" + s.set + "_" + r );
            auto * j_c = get( "p_jesc2_" + s.plane + "_" + s.set + "_" + r );
            auto * j_csq = get( "p_jessqc2_" + s.plane + "_" + s.set + "_" + r );
            if ( !j_m || !j_msq || !j_c || !j_csq )
            {
                std::cout << "plot_ep_truth_jet - no profiles of " << s.set << " in " << files[ ip ] << std::endl;
                return 1;
            }
            auto * g = new TGraphErrors();
            auto * g_width = new TGraphErrors();
            for ( unsigned int c = 0; c + 1 < edges.size(); ++c )
            {
                const auto j = EpPlot::Modulate( j_m, j_msq, j_c, j_csq, edges[ c ], edges[ c + 1 ], s.plane == "t" ? res_one : res_sub );
                EpPlot::Value rel;
                if ( j.mean.v > 0 )
                {
                    rel.v = 100. * j.mean_diff.v / j.mean.v;
                    rel.e = 100. * j.mean_diff.e / j.mean.v;
                }
                EpPlot::Add( g, 0.5 * ( edges[ c ] + edges[ c + 1 ] ) + s.dx, rel );
                EpPlot::Add( g_width, 0.5 * ( edges[ c ] + edges[ c + 1 ] ) + s.dx, j.sigma_ratio );
            }
            EpPlot::Print( Form( "response in-out [%%] %s plane %s %s t%d", s.set.c_str(), s.plane.c_str(), r.c_str(), tbins[ ip ] ), g );
            EpPlot::Print( Form( "response sigma in/out %s plane %s %s t%d", s.set.c_str(), s.plane.c_str(), r.c_str(), tbins[ ip ] ), g_width );
            PaperPlot::StyleData( g, s.style, 1.15 );
            panels.main[ ip ] -> cd();
            g -> Draw( "P SAME" );
            if ( ip == 0 ) { leg -> AddEntry( g, s.label.c_str(), "p" ); }
        }
    }
    panels.main[ 0 ] -> cd();
    leg -> Draw();
    PaperPlot::Label( panels.main[ 0 ], { "PYTHIA 8 in HIJING Au+Au", tlabel[ tbin_a ] }, true, 0.93, 0.925, true );
    PaperPlot::Text( panels.main[ 1 ], 0.93, 0.925, Form( "#rho method, anti-k_{T} R = 0.%d", radius ), 33 );
    PaperPlot::Text( panels.main[ 1 ], 0.93, 0.855, tlabel[ tbin_b ], 33 );
    gSystem -> Exec( "mkdir -p plots/ep" );
    PaperPlot::Save( panels, Form( "plots/ep/ep_truth_jet_%s.pdf", tag.c_str() ) );
    return 0;
}

#endif  // _PLOT_EP_TRUTH_JET_C_
