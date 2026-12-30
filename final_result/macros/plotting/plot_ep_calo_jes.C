// plot_ep_calo_jes.C
// Jet energy scale JES = < pT^reco / pT^truth > of matched jets in the Au+Au simulation ( PYTHIA jets in HIJING with
// the flow afterburner ), in-plane and out-of-plane with respect to the generator-level Psi_2:
// JES_in/out = j0 +- 2 j2 with j2 = < ( pT^reco / pT^truth ) cos 2( phi^truth - Psi_2 ) >. Jets are not calibrated.
// Flow terms as in plot_ep_calo_cone.C; the calorimeter and truth-plane variants are the matched jet without flow
// term minus the flow term summed over the towers within R of its axis ( validated against the stored sEPD set ).
//   <tag>_inout: left JES in-plane ( closed ) and out-of-plane ( open ), right JES_in - JES_out for all flow terms
//   <tag>_third: left the same difference along Psi_3 ( 4 j3 ), right the class-average JES
// Classes 0-10, 10-30, 30-50, 50-80 %.
// Input: merged output of PPG04EPDepTruth_v2.C for one jet sample. Output: plots/ep/ep_calo_jes_<tag>_*.pdf.
#ifndef _PLOT_EP_CALO_JES_C_
#define _PLOT_EP_CALO_JES_C_

#include "ep_plot.h"

int plot_ep_calo_jes( const std::string & infile = "epdeptruthv2_Jet20.root",
                      const int tbin = 1,
                      const std::string & tag = "v2_t1",
                      const int radius = 4,
                      const double ymin = 0.55,
                      const double ymax = 1.25,
                      const double dmax = 0.52 )
{
    auto * f = TFile::Open( infile.c_str() );
    if ( !f || f -> IsZombie() )
    {
        std::cout << "plot_ep_calo_jes - cannot open " << infile << std::endl;
        return 1;
    }
    const std::vector< int > edges = { 0, 10, 30, 50, 80 };
    const std::vector< std::string > tlabel = { "10 < p_{T}^{truth} < 20 GeV", "20 < p_{T}^{truth} < 30 GeV",
                                                "30 < p_{T}^{truth} < 40 GeV", "40 < p_{T}^{truth} < 80 GeV" };
    const std::vector< double > res_one( 100, 1. );
    const std::string r = Form( "r%02d", radius );
    struct Series
    {
        std::string kind;
        std::string label;
        unsigned int style;
        double dx;
    };
    auto modulation = [ & ]( const std::string & stem, const std::string & kind, const int n, const int lo, const int hi )
    {
        auto get = [ & ]( const std::string & name ) { return dynamic_cast< TProfile * >( f -> Get( ( name + Form( "_t%d", tbin ) ).c_str() ) ); };
        return EpPlot::Modulate( get( "p_" + stem + "_" + kind + "_" + r ), get( "p_jessq_" + kind + "_" + r ),
                                 get( Form( "p_%sc%d_t_%s_%s", stem.c_str(), n, kind.c_str(), r.c_str() ) ),
                                 get( Form( "p_jessqc%d_t_%s_%s", n, kind.c_str(), r.c_str() ) ), lo, hi, res_one );
    };
    if ( !f -> Get( Form( "p_jessqc3_t_tct3_%s_t%d", r.c_str(), tbin ) ) ) { return 1; }
    const std::vector< Series > second = { { "rhonf", "No flow term", 1, -3.0 },
                                           { "rho", "sEPD #Psi_{2}", 0, -1.5 },
                                           { "rhoc", "Calorimeter #Psi_{2}", 2, 0. },
                                           { "rhocx", "Calo. #Psi_{2}, #eta strip excl.", 3, 1.5 },
                                           { "rhot", "Truth #Psi_{2}", 4, 3.0 } };
    const std::vector< Series > third = { { "rhonf", "No flow term", 1, -2.4 },
                                          { "rhoc", "Calorimeter, n = 2", 2, -0.8 },
                                          { "rhoc3", "Calorimeter, n = 2, 3", 3, 0.8 },
                                          { "rhot3", "Truth planes, n = 2, 3", 4, 2.4 } };
    const std::vector< Series > inout = { { "rhonf", "No flow term", 1, -2.0 }, { "rho", "sEPD #Psi_{2}", 0, 0. }, { "rhocx", "Calo. #Psi_{2}, #eta strip excl.", 3, 2.0 } };
    auto center = [ & ]( const unsigned int c ) { return 0.5 * ( edges[ c ] + edges[ c + 1 ] ); };

    // --- in-plane and out-of-plane
    auto panels = PaperPlot::MakePanels( "c_ep_calo_jes", false );
    PaperPlot::Frame( panels.main[ 0 ], 0, ymin, 80, ymax, ";Centrality [%];JES = #LTp_{T}^{reco} / p_{T}^{truth}#GT" );
    PaperPlot::Frame( panels.main[ 1 ], 0, -0.06, 80, dmax, ";Centrality [%];JES_{in} #minus JES_{out}" );
    EpPlot::Zero( 0, 80 );
    panels.main[ 0 ] -> cd();
    auto * leg = PaperPlot::Legend( panels.main[ 0 ], 0.30, 0.72, 0.95, inout.size() );
    for ( const auto & s : inout )
    {
        auto * g_in = new TGraphErrors();
        auto * g_out = new TGraphErrors();
        for ( unsigned int c = 0; c + 1 < edges.size(); ++c )
        {
            const auto j = modulation( "jes", s.kind, 2, edges[ c ], edges[ c + 1 ] );
            EpPlot::Value in { j.mean.v + 0.5 * j.mean_diff.v, std::hypot( j.mean.e, 0.5 * j.mean_diff.e ) };
            EpPlot::Value out { j.mean.v - 0.5 * j.mean_diff.v, std::hypot( j.mean.e, 0.5 * j.mean_diff.e ) };
            EpPlot::Add( g_in, center( c ) + s.dx, in );
            EpPlot::Add( g_out, center( c ) + s.dx, out );
        }
        EpPlot::Print( Form( "JES in %s %s t%d", s.kind.c_str(), r.c_str(), tbin ), g_in );
        EpPlot::Print( Form( "JES out %s %s t%d", s.kind.c_str(), r.c_str(), tbin ), g_out );
        PaperPlot::StyleData( g_in, s.style, 1.15 );
        PaperPlot::StyleData( g_out, s.style, 1.15 );
        g_out -> SetMarkerStyle( g_in -> GetMarkerStyle() == 20 ? 24 : g_in -> GetMarkerStyle() == 21 ? 25 : g_in -> GetMarkerStyle() == 33 ? 27 : 28 );
        g_in -> Draw( "P SAME" );
        g_out -> Draw( "P SAME" );
        leg -> AddEntry( g_in, s.label.c_str(), "p" );
    }
    leg -> Draw();
    PaperPlot::Label( panels.main[ 0 ], { "PYTHIA 8 in HIJING Au+Au", "Closed: in-plane, open: out-of-plane" }, true, 0.93, 0.925, true );
    panels.main[ 1 ] -> cd();
    auto * leg_b = PaperPlot::Legend( panels.main[ 1 ], 0.36, 0.78, 0.95, second.size() );
    for ( const auto & s : second )
    {
        auto * g = new TGraphErrors();
        auto * g_gev = new TGraphErrors();
        auto * g_cone = new TGraphErrors();
        for ( unsigned int c = 0; c + 1 < edges.size(); ++c )
        {
            EpPlot::Add( g, center( c ) + s.dx, modulation( "jes", s.kind, 2, edges[ c ], edges[ c + 1 ] ).mean_diff );
            EpPlot::Add( g_gev, center( c ), modulation( "jd", s.kind, 2, edges[ c ], edges[ c + 1 ] ).mean_diff );
            const std::string cone = s.kind == "rhonf" ? "tcnf" : s.kind == "rho" ? "tcrho" : "tc" + s.kind.substr( 3 );
            EpPlot::Add( g_cone, center( c ), modulation( "jd", cone, 2, edges[ c ], edges[ c + 1 ] ).mean_diff );
        }
        EpPlot::Print( Form( "JES in-out %s %s t%d", s.kind.c_str(), r.c_str(), tbin ), g );
        EpPlot::Print( Form( "pT in-out [GeV] %s %s t%d", s.kind.c_str(), r.c_str(), tbin ), g_gev );
        EpPlot::Print( Form( "tower cone at truth axis in-out [GeV] %s %s t%d", s.kind.c_str(), r.c_str(), tbin ), g_cone );
        PaperPlot::StyleData( g, s.style, 1.15 );
        g -> Draw( "P SAME" );
        leg_b -> AddEntry( g, s.label.c_str(), "p" );
    }
    leg_b -> Draw();
    PaperPlot::Text( panels.main[ 1 ], 0.93, 0.925, Form( "anti-k_{T} R = 0.%d, %s", radius, tlabel[ tbin ].c_str() ), 33 );
    PaperPlot::Text( panels.main[ 1 ], 0.93, 0.855, "#rho method, against truth #Psi_{2}", 33 );
    gSystem -> Exec( "mkdir -p plots/ep" );
    PaperPlot::Save( panels, Form( "plots/ep/ep_calo_jes_%s_inout.pdf", tag.c_str() ) );

    // --- third harmonic and average
    auto panels2 = PaperPlot::MakePanels( "c_ep_calo_jes3", false );
    PaperPlot::Frame( panels2.main[ 0 ], 0, -0.05, 80, 0.5 * dmax, ";Centrality [%];4 j_{3} along truth #Psi_{3}" );
    EpPlot::Zero( 0, 80 );
    PaperPlot::Frame( panels2.main[ 1 ], 0, ymin, 80, ymax, ";Centrality [%];JES, all angles" );
    panels2.main[ 0 ] -> cd();
    auto * leg2 = PaperPlot::Legend( panels2.main[ 0 ], 0.40, 0.80, 0.95, third.size() );
    for ( const auto & s : third )
    {
        auto * g = new TGraphErrors();
        for ( unsigned int c = 0; c + 1 < edges.size(); ++c ) { EpPlot::Add( g, center( c ) + s.dx, modulation( "jes", s.kind, 3, edges[ c ], edges[ c + 1 ] ).mean_diff ); }
        EpPlot::Print( Form( "JES 4j3 %s %s t%d", s.kind.c_str(), r.c_str(), tbin ), g );
        PaperPlot::StyleData( g, s.style, 1.15 );
        g -> Draw( "P SAME" );
        leg2 -> AddEntry( g, s.label.c_str(), "p" );
    }
    leg2 -> Draw();
    PaperPlot::Label( panels2.main[ 0 ], { "PYTHIA 8 in HIJING Au+Au" }, true, 0.93, 0.925, true );
    panels2.main[ 1 ] -> cd();
    auto * leg3 = PaperPlot::Legend( panels2.main[ 1 ], 0.36, 0.78, 0.95, second.size() );
    for ( const auto & s : second )
    {
        auto * g = new TGraphErrors();
        auto * g_sig = new TGraphErrors();
        for ( unsigned int c = 0; c + 1 < edges.size(); ++c )
        {
            const auto j = modulation( "jes", s.kind, 2, edges[ c ], edges[ c + 1 ] );
            EpPlot::Add( g, center( c ) + s.dx, j.mean );
            EpPlot::Add( g_sig, center( c ), j.sigma );
        }
        EpPlot::Print( Form( "JES mean %s %s t%d", s.kind.c_str(), r.c_str(), tbin ), g );
        EpPlot::Print( Form( "JER ( RMS of pTreco/pTtruth ) %s %s t%d", s.kind.c_str(), r.c_str(), tbin ), g_sig );
        PaperPlot::StyleData( g, s.style, 1.15 );
        g -> Draw( "P SAME" );
        leg3 -> AddEntry( g, s.label.c_str(), "p" );
    }
    leg3 -> Draw();
    PaperPlot::Text( panels2.main[ 1 ], 0.93, 0.925, Form( "anti-k_{T} R = 0.%d, %s", radius, tlabel[ tbin ].c_str() ), 33 );
    for ( const std::string kind : { "rho", "rhonf" } )
    {
        auto * p = dynamic_cast< TProfile * >( f -> Get( Form( "p_eff_%s_%s_t%d", kind.c_str(), r.c_str(), tbin ) ) );
        auto * p_c = dynamic_cast< TProfile * >( f -> Get( Form( "p_effc2_t_%s_%s_t%d", kind.c_str(), r.c_str(), tbin ) ) );
        if ( !p || !p_c ) { continue; }
        auto * g = new TGraphErrors();
        auto * g_c = new TGraphErrors();
        for ( unsigned int c = 0; c + 1 < edges.size(); ++c )
        {
            EpPlot::Add( g, center( c ), EpPlot::Average( p, edges[ c ], edges[ c + 1 ] ) );
            auto v = EpPlot::Average( p_c, edges[ c ], edges[ c + 1 ] );
            v.v *= 4;
            v.e *= 4;
            EpPlot::Add( g_c, center( c ), v );
        }
        EpPlot::Print( "matched fraction " + kind, g );
        EpPlot::Print( "matched fraction in-out " + kind, g_c );
    }
    PaperPlot::Save( panels2, Form( "plots/ep/ep_calo_jes_%s_third.pdf", tag.c_str() ) );
    return 0;
}

#endif  // _PLOT_EP_CALO_JES_C_
