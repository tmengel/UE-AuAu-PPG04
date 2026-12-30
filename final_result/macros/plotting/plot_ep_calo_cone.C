// plot_ep_calo_cone.C
// Random-cone delta E_T against the generator-level planes in the Au+Au simulation ( HIJING with the flow
// afterburner ) for different flow terms of the rho method: none, sEPD Psi_2 ( default of the trees ), calorimeter
// Psi_2 with v2 = |Q2| / sum E_T from all towers, the same with the eta strips around the cone excluded, the
// generated Psi_2 with the calorimeter amplitude projected on it, and the last two with a third-harmonic term.
//   <tag>_mean:  left in-plane minus out-of-plane mean against the generated Psi_2, right the same against Psi_3
//   <tag>_width: left standard deviation relative to the set without flow term, right the plane resolutions
//                < cos n( Psi_n - Psi_n^truth ) > of the sEPD and of the calorimeter
// Input: merged output of PPG04EPDepTruth_v2.C for the HIJING-only trees. Output: plots/ep/ep_calo_cone_<tag>_*.pdf.
#ifndef _PLOT_EP_CALO_CONE_C_
#define _PLOT_EP_CALO_CONE_C_

#include "ep_plot.h"

int plot_ep_calo_cone( const std::string & infile = "epdeptruthv2_hijing.root",
                       const std::string & tag = "v2",
                       const int radius = 4,
                       const double ymax_mean = 6.2,
                       const double ymax_third = 3.1 )
{
    auto * f = TFile::Open( infile.c_str() );
    if ( !f || f -> IsZombie() )
    {
        std::cout << "plot_ep_calo_cone - cannot open " << infile << std::endl;
        return 1;
    }
    const std::vector< double > res_one( 100, 1. );
    const std::string r = Form( "r%02d", radius );
    struct Series
    {
        std::string set;
        std::string label;
        unsigned int style;
        double dx;
    };
    auto modulation = [ & ]( const std::string & set, const int n, const int lo, const int hi )
    {
        auto get = [ & ]( const std::string & name ) { return dynamic_cast< TProfile * >( f -> Get( name.c_str() ) ); };
        return EpPlot::Modulate( get( "p_m_" + set + "_" + r ), get( "p_msq_" + set + "_" + r ), get( Form( "p_c%d_t_%s_%s", n, set.c_str(), r.c_str() ) ),
                                 get( Form( "p_c%dsq_t_%s_%s", n, set.c_str(), r.c_str() ) ), lo, hi, res_one );
    };
    if ( !f -> Get( ( "p_c3sq_t_rhot3_" + r ).c_str() ) ) { return 1; }

    const std::vector< Series > second = { { "rhonf", "No flow term", 1, -3.0 },
                                           { "rho", "sEPD #Psi_{2}", 0, -1.5 },
                                           { "rhoc", "Calorimeter #Psi_{2}", 2, 0. },
                                           { "rhocx", "Calo. #Psi_{2}, #eta strip excl.", 3, 1.5 },
                                           { "rhot", "Truth #Psi_{2}", 4, 3.0 } };
    const std::vector< Series > third = { { "rhonf", "No flow term", 1, -2.4 },
                                          { "rhoc", "Calorimeter, n = 2", 2, -0.8 },
                                          { "rhoc3", "Calorimeter, n = 2, 3", 3, 0.8 },
                                          { "rhot3", "Truth planes, n = 2, 3", 4, 2.4 } };
    auto panels = PaperPlot::MakePanels( "c_ep_calo_cone", false );
    PaperPlot::Frame( panels.main[ 0 ], 0, -0.6, 80, ymax_mean, ";Centrality [%];#LT#deltaE_{T}#GT_{in} #minus #LT#deltaE_{T}#GT_{out} [GeV]" );
    EpPlot::Zero( 0, 80 );
    PaperPlot::Frame( panels.main[ 1 ], 0, -0.3, 80, ymax_third, ";Centrality [%];4 a_{3} along truth #Psi_{3} [GeV]" );
    EpPlot::Zero( 0, 80 );
    for ( int ip = 0; ip < 2; ++ip )
    {
        const auto & series = ip == 0 ? second : third;
        panels.main[ ip ] -> cd();
        auto * leg = PaperPlot::Legend( panels.main[ ip ], 0.33, ip == 0 ? 0.80 : 0.855, 0.95, series.size() );
        for ( const auto & s : series )
        {
            auto * g = new TGraphErrors();
            for ( int c = 0; c < 80; c += 10 ) { EpPlot::Add( g, c + 5 + s.dx, modulation( s.set, ip + 2, c, c + 10 ).mean_diff ); }
            EpPlot::Print( Form( "4a%d truth plane %s %s", ip + 2, s.set.c_str(), r.c_str() ), g );
            PaperPlot::StyleData( g, s.style, 1.1 );
            g -> Draw( "P SAME" );
            leg -> AddEntry( g, s.label.c_str(), "p" );
        }
        leg -> Draw();
    }
    PaperPlot::Label( panels.main[ 0 ], { "HIJING Au+Au, against truth #Psi_{2}" }, true, 0.93, 0.925, true );
    PaperPlot::Text( panels.main[ 1 ], 0.93, 0.925, Form( "#rho method, random cones, R = 0.%d", radius ), 33 );
    gSystem -> Exec( "mkdir -p plots/ep" );
    PaperPlot::Save( panels, Form( "plots/ep/ep_calo_cone_%s_mean.pdf", tag.c_str() ) );

    // --- widths and resolutions
    auto panels2 = PaperPlot::MakePanels( "c_ep_calo_width", false );
    PaperPlot::Frame( panels2.main[ 0 ], 0, 0.84, 60, 1.30, ";Centrality [%];#sigma( #deltaE_{T} ) / #sigma( no flow term )" );
    EpPlot::Zero( 0, 60, 1. );
    PaperPlot::Frame( panels2.main[ 1 ], 0, 0., 80, 1.25, ";Centrality [%];#LTcos n( #Psi_{n} #minus #Psi_{n}^{truth} )#GT" );
    panels2.main[ 0 ] -> cd();
    const std::vector< Series > widths = { { "rho", "sEPD #Psi_{2}", 0, 0. },
                                           { "rhoc", "Calorimeter #Psi_{2}", 2, 0. },
                                           { "rhocx", "Calo. #Psi_{2}, #eta strip excl.", 3, 0. },
                                           { "rhot", "Truth #Psi_{2}", 4, 0. },
                                           { "rhoc3", "Calo., n = 2, 3", 5, 0. } };
    auto * leg2 = PaperPlot::Legend( panels2.main[ 0 ], 0.30, 0.785, 0.95, widths.size() );
    for ( const auto & s : widths )
    {
        auto * g = new TGraphErrors();
        auto * g_abs = new TGraphErrors();
        for ( int c = 0; c < 60; c += 10 )   // calorimeter amplitude is noise above 60 %
        {
            const auto with = modulation( s.set, 2, c, c + 10 );
            const auto without = modulation( "rhonf", 2, c, c + 10 );
            EpPlot::Value ratio;
            if ( without.sigma.v > 0 ) { ratio.v = with.sigma.v / without.sigma.v; }
            EpPlot::Add( g, c + 5, ratio );
            EpPlot::Add( g_abs, c + 5, with.sigma );
        }
        EpPlot::Print( "sigma / sigma rhonf " + s.set + " " + r, g );
        EpPlot::Print( "sigma " + s.set + " " + r, g_abs );
        PaperPlot::StyleData( g, s.style, 1.1 );
        g -> Draw( "PL SAME" );
        leg2 -> AddEntry( g, s.label.c_str(), "p" );
    }
    leg2 -> Draw();
    PaperPlot::Label( panels2.main[ 0 ], { Form( "HIJING Au+Au, cones, R = 0.%d", radius ) }, true, 0.93, 0.925, true );
    panels2.main[ 1 ] -> cd();
    struct Res
    {
        std::string name;
        std::string label;
        unsigned int style;
    };
    const std::vector< Res > res = { { "p_rt2", "sEPD, n = 2", 0 }, { "p_ct2", "Calo., n = 2", 2 }, { "p_rt3", "sEPD, n = 3", 1 }, { "p_ct3", "Calo., n = 3", 3 } };
    auto * leg3 = PaperPlot::Legend( panels2.main[ 1 ], 0.21, 0.925, 0.95, 2, 2 );
    for ( const auto & s : res )
    {
        auto * p = dynamic_cast< TProfile * >( f -> Get( s.name.c_str() ) );
        if ( !p ) { return 1; }
        auto * g = new TGraphErrors();
        for ( int c = 0; c < 80; c += 10 ) { EpPlot::Add( g, c + 5, EpPlot::Average( p, c, c + 10 ) ); }
        EpPlot::Print( "resolution " + s.name, g );
        PaperPlot::StyleData( g, s.style, 1.1 );
        g -> Draw( "P SAME" );
        leg3 -> AddEntry( g, s.label.c_str(), "p" );
    }
    leg3 -> Draw();
    for ( const std::string name : std::vector< std::string > { "p_v2c", "p_v2t", "p_v2sub", "p_v2subt", "p_v3c", "p_v3t", "p_cres2", "p_cres3", "p_cht2", "p_cht3", "p_cxt2_" + r, "p_fail" } )
    {
        auto * p = dynamic_cast< TProfile * >( f -> Get( name.c_str() ) );
        if ( !p ) { continue; }
        auto * g = new TGraphErrors();
        for ( int c = 0; c < 80; c += 10 ) { EpPlot::Add( g, c + 5, EpPlot::Average( p, c, c + 10 ) ); }
        EpPlot::Print( name, g );
    }
    PaperPlot::Save( panels2, Form( "plots/ep/ep_calo_cone_%s_width.pdf", tag.c_str() ) );
    return 0;
}

#endif  // _PLOT_EP_CALO_CONE_C_
