// plot_paper_epcone_v2.C
// Paper figure: event-plane dependence of random cones in Au+Au, three rows of two panels, all as lines with
// statistical bands. One line style convention for the whole figure: solid = flow term applied, dotted = no flow
// term; the color carries the other distinction of the row. ( v1 was three separate marker figures:
// plot_paper_ep_cone.C, plot_ep_truth_cone.C, plot_ep_calo_cone.C. )
//   Delta< delta E_T > = < delta E_T >_in - < delta E_T >_out = 4 a_2, from < x > ( dphi ) = a_0 + 2 a_2 cos 2 dphi
//   Delta_3< delta E_T > = 4 a_3, the same for the third harmonic.
//   row a ( data, sEPD Psi_2, resolution corrected ): Delta and sigma_in / sigma_out; color = method.
//   row b ( HIJING, flow term along the sEPD plane ): Delta against the generated and the sEPD plane, and the
//          fraction of Delta that remains with the flow term; color = plane of the evaluation.
//   row c ( HIJING, against the generated planes ): Delta and Delta_3 for flow terms along different planes;
//          color = plane of the flow term.
// Inputs: merged files of PPG04EPDep.C ( data ), PPG04EPDepTruth.C and PPG04EPDepTruth_v2.C ( HIJING ).
// Outputs: plots/paper/paper_epcone_{a,b,c}_<tag>.pdf; the drawn numbers are printed ( lines starting with SUM ).
// Run from the project root: root -l -b -q 'macros/plotting/plot_paper_epcone_v2.C( "data", "truth", "calo" )'
#ifndef _PLOT_PAPER_EPCONE_V2_C_
#define _PLOT_PAPER_EPCONE_V2_C_

#include "ep_plot.h"

namespace PaperEpCone
{
    const Style_t k_with { 1 };
    const Style_t k_without { 3 };

    // legend entry of a line that is not drawn
    inline void Entry( TLegend * leg, const std::string & label, const Color_t color, const Style_t style )
    {
        auto * g = new TGraph();
        g -> SetLineColor( color );
        g -> SetLineStyle( style );
        g -> SetLineWidth( 3 );
        leg -> AddEntry( g, label.c_str(), "l" );
    }

    // the two entries that explain the line styles
    inline void StyleLegend( TPad * pad, const double x1, const double y2, const double x2 )
    {
        pad -> cd();
        auto * leg = PaperPlot::Legend( pad, x1, y2, x2, 2 );
        Entry( leg, "With flow term", kGray + 2, k_with );
        Entry( leg, "No flow term", kGray + 2, k_without );
        leg -> Draw();
    }
}

int plot_paper_epcone_v2( const std::string & data_file = "auau_data.root",
                          const std::string & truth_file = "ppg04epdeptruth_auau_sim_hijing.root",
                          const std::string & calo_file = "ppg04epdeptruthv2_auau_sim_hijing.root",
                          const std::string & tag = "p2",
                          const int radius = 4,
                          const int step = 10 )
{
    auto * f_data = TFile::Open( data_file.c_str() );
    auto * f_truth = TFile::Open( truth_file.c_str() );
    auto * f_calo = TFile::Open( calo_file.c_str() );
    if ( !f_data || f_data -> IsZombie() || !f_truth || f_truth -> IsZombie() || !f_calo || f_calo -> IsZombie() )
    {
        std::cout << "plot_paper_epcone_v2 - cannot open the inputs" << std::endl;
        return 1;
    }
    const std::string r = Form( "r%02d", radius );
    const std::vector< double > res_one( 100, 1. );
    auto get = []( TFile * f, const std::string & name ) { return dynamic_cast< TProfile * >( f -> Get( name.c_str() ) ); };
    const std::string title_mean = ";Centrality [%];#Delta#LT#deltaE_{T}#GT [GeV]";
    const std::string cone_text = Form( "Random cones, R = 0.%d", radius );
    gSystem -> Exec( "mkdir -p plots/paper" );

    // ---------------------------------------------------------------- row a: data
    {
        auto * p_res = get( f_data, "p_res2" );
        if ( !p_res ) { return 1; }
        const auto res = EpPlot::Resolution( p_res, 1 );
        struct Series
        {
            std::string set;
            Color_t color;
            Style_t style;
        };
        const std::vector< Series > series = { { "rhonf", kAzure + 2, PaperEpCone::k_without },
                                               { "sub1", kRed + 1, PaperEpCone::k_without },
                                               { "sub1fl", kRed + 1, PaperEpCone::k_with },
                                               { "rho", kAzure + 2, PaperEpCone::k_with } };
        auto panels = PaperPlot::MakePanels( "c_paper_epcone_a", false );
        PaperPlot::Frame( panels.main[ 0 ], 0, -0.6, 80, 7.6, title_mean );
        EpPlot::Zero( 0, 80 );
        PaperPlot::Frame( panels.main[ 1 ], 0, 0.96, 80, 1.48, ";Centrality [%];#sigma_{in} / #sigma_{out}" );
        EpPlot::Zero( 0, 80, 1. );
        for ( const auto & s : series )
        {
            auto * p_m = get( f_data, "p_m_" + s.set + "_" + r );
            auto * p_msq = get( f_data, "p_msq_" + s.set + "_" + r );
            auto * p_c = get( f_data, "p_c2_" + s.set + "_" + r );
            auto * p_csq = get( f_data, "p_c2sq_" + s.set + "_" + r );
            if ( !p_m || !p_msq || !p_c || !p_csq ) { return 1; }
            auto * g_mean = new TGraphErrors();
            auto * g_ratio = new TGraphErrors();
            for ( int c = 0; c < 80; c += step )
            {
                const auto m = EpPlot::Modulate( p_m, p_msq, p_c, p_csq, c, c + step, res );
                // the iterative set with flow term has too few valid events above 60 %
                if ( m.mean_diff.e < 0.1 ) { EpPlot::Add( g_mean, c + 0.5 * step, m.mean_diff ); }
                if ( m.sigma_ratio.v > 0 && m.sigma_ratio.e < 0.03 ) { EpPlot::Add( g_ratio, c + 0.5 * step, m.sigma_ratio ); }
            }
            EpPlot::Print( "a mean in-out " + s.set + " " + r, g_mean );
            EpPlot::Print( "a sigma in/out " + s.set + " " + r, g_ratio );
            panels.main[ 0 ] -> cd();
            PaperPlot::Band( g_mean, s.color, s.style );
            panels.main[ 1 ] -> cd();
            PaperPlot::Band( g_ratio, s.color, s.style );
        }
        panels.main[ 0 ] -> cd();
        auto * leg = PaperPlot::Legend( panels.main[ 0 ], 0.56, 0.70, 0.95, 2 );
        PaperEpCone::Entry( leg, "#rho method", kAzure + 2, 1 );
        PaperEpCone::Entry( leg, "Iterative method", kRed + 1, 1 );
        leg -> Draw();
        PaperPlot::Label( panels.main[ 0 ], { "Au+Au #sqrt{s_{NN}} = 200 GeV", cone_text }, false, 0.93, 0.925, true );
        PaperEpCone::StyleLegend( panels.main[ 1 ], 0.56, 0.925, 0.95 );
        PaperPlot::Text( panels.main[ 1 ], 0.21, 0.925, "Data" );
        PaperPlot::Text( panels.main[ 1 ], 0.21, 0.855, "sEPD #Psi_{2}" );
        PaperPlot::Save( panels, Form( "plots/paper/paper_epcone_a_%s.pdf", tag.c_str() ) );
    }

    // ---------------------------------------------------------------- row b: HIJING, generated against sEPD plane
    {
        auto * p_res = get( f_truth, "p_res2" );
        auto * h2_dpsi = dynamic_cast< TH2 * >( f_truth -> Get( "h2_dpsi2_cent" ) );
        if ( !p_res || !h2_dpsi ) { return 1; }
        const auto res_sub = EpPlot::Resolution( p_res, 1 );
        auto modulation = [ & ]( const std::string & set, const std::string & plane, const int lo, const int hi )
        {
            return EpPlot::Modulate( get( f_truth, "p_m_" + set + "_" + r ), get( f_truth, "p_msq_" + set + "_" + r ),
                                     get( f_truth, "p_c2_" + plane + "_" + set + "_" + r ),
                                     get( f_truth, "p_c2sq_" + plane + "_" + set + "_" + r ), lo, hi,
                                     plane == "t" ? res_one : res_sub );
        };
        if ( !f_truth -> Get( ( "p_c2sq_t_rho_" + r ).c_str() ) ) { return 1; }
        struct Plane
        {
            std::string plane;
            std::string label;
            Color_t color;
        };
        const std::vector< Plane > planes = { { "t", "Generated #Psi_{2}", kBlack }, { "r", "sEPD #Psi_{2}", kAzure + 2 } };
        auto panels = PaperPlot::MakePanels( "c_paper_epcone_b", false );
        PaperPlot::Frame( panels.main[ 0 ], 0, -0.6, 80, 7.6, title_mean );
        EpPlot::Zero( 0, 80 );
        PaperPlot::Frame( panels.main[ 1 ], 0, -0.1, 80, 1.55,
                          ";Centrality [%];#Delta#LT#deltaE_{T}#GT: with / no flow term" );
        EpPlot::Zero( 0, 80 );
        auto * leg = PaperPlot::Legend( panels.main[ 0 ], 0.50, 0.70, 0.95, 2 );
        auto * leg_frac = PaperPlot::Legend( panels.main[ 1 ], 0.21, 0.78, 0.95, 3 );
        for ( const auto & p : planes )
        {
            auto * g_frac = new TGraphErrors();
            for ( const std::string set : std::vector< std::string > { "rhonf", "rho" } )
            {
                auto * g = new TGraphErrors();
                for ( int c = 0; c < 80; c += step ) { EpPlot::Add( g, c + 0.5 * step, modulation( set, p.plane, c, c + step ).mean_diff ); }
                EpPlot::Print( "b mean in-out " + set + " plane " + p.plane + " " + r, g );
                panels.main[ 0 ] -> cd();
                PaperPlot::Band( g, p.color, set == "rho" ? PaperEpCone::k_with : PaperEpCone::k_without );
            }
            for ( int c = 0; c < 60; c += step )   // the modulation is too small for a ratio above 60 %
            {
                const auto with = modulation( "rho", p.plane, c, c + step );
                const auto without = modulation( "rhonf", p.plane, c, c + step );
                if ( without.mean_diff.v <= 0 ) { continue; }
                EpPlot::Value frac;
                frac.v = with.mean_diff.v / without.mean_diff.v;
                frac.e = std::hypot( with.mean_diff.e, frac.v * without.mean_diff.e ) / without.mean_diff.v;
                EpPlot::Add( g_frac, c + 0.5 * step, frac );
            }
            EpPlot::Print( "b remaining fraction plane " + p.plane + " " + r, g_frac );
            panels.main[ 1 ] -> cd();
            PaperPlot::Band( g_frac, p.color, 1 );
            PaperEpCone::Entry( leg, p.label, p.color, 1 );
            PaperEpCone::Entry( leg_frac, "Against " + p.label, p.color, 1 );
        }
        // expectation for a flow term along a plane that is dPsi away from the generated one
        auto * g_expect = new TGraph();
        for ( int c = 0; c < 60; c += step )
        {
            double sum = 0;
            double n = 0;
            for ( int bx = c + 1; bx <= c + step; ++bx )
            {
                for ( int by = 1; by <= h2_dpsi -> GetNbinsY(); ++by )
                {
                    sum += h2_dpsi -> GetBinContent( bx, by ) * std::cos( 4 * h2_dpsi -> GetYaxis() -> GetBinCenter( by ) );
                    n += h2_dpsi -> GetBinContent( bx, by );
                }
            }
            if ( n > 0 ) { g_expect -> SetPoint( g_expect -> GetN(), c + 0.5 * step, 0.5 * ( 1 - sum / n ) ); }
        }
        panels.main[ 1 ] -> cd();
        PaperPlot::Line( g_expect, kGray + 2, 2 );
        leg_frac -> AddEntry( g_expect, "( 1 #minus #LTcos 4#Delta#Psi_{2}#GT ) / 2", "l" );
        leg_frac -> Draw();
        panels.main[ 0 ] -> cd();
        leg -> Draw();
        PaperPlot::Label( panels.main[ 0 ], { "HIJING Au+Au #sqrt{s_{NN}} = 200 GeV", "#rho method, sEPD flow term" }, true, 0.93, 0.925, true );
        PaperPlot::Text( panels.main[ 1 ], 0.21, 0.925, "HIJING, #rho method" );
        PaperPlot::Text( panels.main[ 1 ], 0.21, 0.855, "sEPD flow term" );
        PaperPlot::Save( panels, Form( "plots/paper/paper_epcone_b_%s.pdf", tag.c_str() ) );
    }

    // ---------------------------------------------------------------- row c: HIJING, flow terms along other planes
    {
        auto modulation = [ & ]( const std::string & set, const int n, const int lo, const int hi )
        {
            return EpPlot::Modulate( get( f_calo, "p_m_" + set + "_" + r ), get( f_calo, "p_msq_" + set + "_" + r ),
                                     get( f_calo, Form( "p_c%d_t_%s_%s", n, set.c_str(), r.c_str() ) ),
                                     get( f_calo, Form( "p_c%dsq_t_%s_%s", n, set.c_str(), r.c_str() ) ), lo, hi, res_one );
        };
        if ( !f_calo -> Get( ( "p_c3sq_t_rhot3_" + r ).c_str() ) ) { return 1; }
        struct Series
        {
            std::string set;
            std::string label;
            Color_t color;
            Style_t style;
        };
        const std::vector< Series > second = {
                                               { "rho", "sEPD #Psi_{2}", kAzure + 2, PaperEpCone::k_with },
                                               { "rhoc", "Calorimeter #Psi_{2}", kRed + 1, PaperEpCone::k_with },
                                               { "rhocx", "Calo. #Psi_{2}, #eta strip excl.", kGreen + 3, PaperEpCone::k_with },
                                               { "rhot", "Generated #Psi_{2}", kViolet - 1, PaperEpCone::k_with },
                                               { "rhonf", "No flow term", kBlack, PaperEpCone::k_without } };
        const std::vector< Series > third = {
                                              { "rhoc", "Calorimeter #Psi_{2}", kRed + 1, PaperEpCone::k_with },
                                              { "rhoc3", "Calorimeter #Psi_{2}, #Psi_{3}", kOrange + 7, PaperEpCone::k_with },
                                              { "rhot3", "Generated #Psi_{2}, #Psi_{3}", kViolet - 1, PaperEpCone::k_with },
                                              { "rhonf", "No flow term", kBlack, PaperEpCone::k_without } };
        auto panels = PaperPlot::MakePanels( "c_paper_epcone_c", false );
        PaperPlot::Frame( panels.main[ 0 ], 0, -0.6, 80, 9.8, title_mean );
        EpPlot::Zero( 0, 80 );
        PaperPlot::Frame( panels.main[ 1 ], 0, -0.3, 80, 4.2, ";Centrality [%];#Delta_{3}#LT#deltaE_{T}#GT [GeV]" );
        EpPlot::Zero( 0, 80 );
        for ( int ip = 0; ip < 2; ++ip )
        {
            const auto & series = ip == 0 ? second : third;
            panels.main[ ip ] -> cd();
            auto * leg = PaperPlot::Legend( panels.main[ ip ], 0.36, ip == 0 ? 0.78 : 0.855, 0.95, series.size() );
            for ( const auto & s : series )
            {
                auto * g = new TGraphErrors();
                for ( int c = 0; c < 80; c += step ) { EpPlot::Add( g, c + 0.5 * step, modulation( s.set, ip + 2, c, c + step ).mean_diff ); }
                EpPlot::Print( Form( "c 4a%d generated plane %s %s", ip + 2, s.set.c_str(), r.c_str() ), g );
                PaperPlot::Band( g, s.color, s.style );
                PaperEpCone::Entry( leg, s.label, s.color, s.style );
            }
            leg -> Draw();
        }
        PaperPlot::Label( panels.main[ 0 ], { "HIJING, against generated #Psi_{2}" }, true, 0.93, 0.925, true );
        PaperPlot::Text( panels.main[ 1 ], 0.93, 0.925, "HIJING, against generated #Psi_{3}", 33 );
        PaperPlot::Save( panels, Form( "plots/paper/paper_epcone_c_%s.pdf", tag.c_str() ) );
    }
    return 0;
}

#endif  // _PLOT_PAPER_EPCONE_V2_C_
