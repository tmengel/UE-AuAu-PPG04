// plot_ep_truth_cone.C
// Event-plane dependence of the random-cone delta E_T in the Au+Au simulation ( HIJING with the flow afterburner ),
// evaluated against the generator-level Psi_2 ( independent of the subtraction ) and, as in data, against the
// reconstructed sEPD Psi_2 with the sub-event resolution correction ( ep_plot.h ). The subtraction always uses the
// reconstructed plane.
//   <tag>_mean:  left in-plane minus out-of-plane mean, right in-plane over out-of-plane standard deviation
//   <tag>_frac:  left fraction of the modulation that remains with the flow term ( with / without ), with the
//                expectation ( 1 - < cos 4( Psi_reco - Psi_truth ) > ) / 2 for an amplitude fitted along the
//                reconstructed plane; right the true resolution < cos 2( Psi_reco - Psi_truth ) > against the
//                sub-event estimate
// Input: merged output of PPG04EPDepTruth.C for the HIJING-only trees. Output: plots/ep/ep_truth_cone_<tag>_*.pdf.
#ifndef _PLOT_EP_TRUTH_CONE_C_
#define _PLOT_EP_TRUTH_CONE_C_

#include "ep_plot.h"

int plot_ep_truth_cone( const std::string & infile = "epdeptruth_hijing.root",
                        const std::string & tag = "v1",
                        const int radius = 4,
                        const int res_step = 1,
                        const double ymax_mean = 6.8,
                        const double ymin_ratio = 0.90,
                        const double ymax_ratio = 1.42 )
{
    auto * f = TFile::Open( infile.c_str() );
    if ( !f || f -> IsZombie() )
    {
        std::cout << "plot_ep_truth_cone - cannot open " << infile << std::endl;
        return 1;
    }
    auto * p_res = dynamic_cast< TProfile * >( f -> Get( "p_res2" ) );
    auto * p_rt = dynamic_cast< TProfile * >( f -> Get( "p_rt2" ) );
    auto * h2_dpsi = dynamic_cast< TH2 * >( f -> Get( "h2_dpsi2_cent" ) );
    if ( !p_res || !p_rt || !h2_dpsi ) { return 1; }
    const auto res_sub = EpPlot::Resolution( p_res, res_step );
    const std::vector< double > res_one( 100, 1. );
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
    auto modulation = [ & ]( const std::string & set, const std::string & plane, const int lo, const int hi )
    {
        auto get = [ & ]( const std::string & name ) { return dynamic_cast< TProfile * >( f -> Get( name.c_str() ) ); };
        return EpPlot::Modulate( get( "p_m_" + set + "_" + r ), get( "p_msq_" + set + "_" + r ), get( "p_c2_" + plane + "_" + set + "_" + r ),
                                 get( "p_c2sq_" + plane + "_" + set + "_" + r ), lo, hi, plane == "t" ? res_one : res_sub );
    };
    if ( !f -> Get( ( "p_c2sq_t_rho_" + r ).c_str() ) ) { return 1; }

    // --- means and widths
    auto panels = PaperPlot::MakePanels( "c_ep_truth_cone", false );
    PaperPlot::Frame( panels.main[ 0 ], 0, -0.9, 80, ymax_mean, ";Centrality [%];#LT#deltaE_{T}#GT_{in} #minus #LT#deltaE_{T}#GT_{out} [GeV]" );
    EpPlot::Zero( 0, 80 );
    PaperPlot::Frame( panels.main[ 1 ], 0, ymin_ratio, 80, ymax_ratio, ";Centrality [%];#sigma_{in} / #sigma_{out}" );
    EpPlot::Zero( 0, 80, 1. );
    auto * leg = PaperPlot::Legend( panels.main[ 0 ], 0.42, 0.80, 0.95, 4 );
    for ( const auto & s : series )
    {
        auto * g_mean = new TGraphErrors();
        auto * g_ratio = new TGraphErrors();
        for ( int c = 0; c < 80; c += 10 )
        {
            const auto m = modulation( s.set, s.plane, c, c + 10 );
            EpPlot::Add( g_mean, c + 5 + s.dx, m.mean_diff );
            EpPlot::Add( g_ratio, c + 5 + s.dx, m.sigma_ratio );
        }
        EpPlot::Print( "mean in-out " + s.set + " plane " + s.plane + " " + r, g_mean );
        EpPlot::Print( "sigma in/out " + s.set + " plane " + s.plane + " " + r, g_ratio );
        PaperPlot::StyleData( g_mean, s.style, 1.15 );
        PaperPlot::StyleData( g_ratio, s.style, 1.15 );
        panels.main[ 0 ] -> cd();
        g_mean -> Draw( "P SAME" );
        panels.main[ 1 ] -> cd();
        g_ratio -> Draw( "P SAME" );
        leg -> AddEntry( g_mean, s.label.c_str(), "p" );
    }
    panels.main[ 0 ] -> cd();
    leg -> Draw();
    PaperPlot::Label( panels.main[ 0 ], { "HIJING Au+Au #sqrt{s_{NN}} = 200 GeV" }, true, 0.93, 0.925, true );
    PaperPlot::Text( panels.main[ 1 ], 0.21, 0.925, Form( "#rho method, random cones, R = 0.%d", radius ) );
    PaperPlot::Text( panels.main[ 1 ], 0.21, 0.855, "sEPD plane: resolution corrected" );
    gSystem -> Exec( "mkdir -p plots/ep" );
    PaperPlot::Save( panels, Form( "plots/ep/ep_truth_cone_%s_mean.pdf", tag.c_str() ) );

    // --- remaining fraction and resolution
    auto panels2 = PaperPlot::MakePanels( "c_ep_truth_frac", false );
    PaperPlot::Frame( panels2.main[ 0 ], 0, -0.12, 80, 1.7, ";Centrality [%];#Delta_{in#minusout}: flow term / no flow term" );
    EpPlot::Zero( 0, 80 );
    PaperPlot::Frame( panels2.main[ 1 ], 0, 0., 80, 0.62, ";Centrality [%];#Psi_{2} resolution" );
    auto * g_expect = new TGraphErrors();
    auto * g_true = new TGraphErrors();
    auto * g_sub = new TGraphErrors();
    for ( int c = 0; c < 80; c += 10 )
    {
        double sum = 0;
        double n = 0;
        for ( int bx = c + 1; bx <= c + 10; ++bx )
        {
            for ( int by = 1; by <= h2_dpsi -> GetNbinsY(); ++by )
            {
                sum += h2_dpsi -> GetBinContent( bx, by ) * std::cos( 4 * h2_dpsi -> GetYaxis() -> GetBinCenter( by ) );
                n += h2_dpsi -> GetBinContent( bx, by );
            }
        }
        const int i = g_expect -> GetN();
        g_expect -> SetPoint( i, c + 5, n > 0 ? 0.5 * ( 1 - sum / n ) : 0 );
        EpPlot::Add( g_true, c + 5 - 0.8, EpPlot::Average( p_rt, c, c + 10 ) );
        double r_sum = 0;
        double r_n = 0;
        for ( int b = c; b < c + 10; ++b )
        {
            r_sum += res_sub[ b ] * p_res -> GetBinEntries( b + 1 );
            r_n += p_res -> GetBinEntries( b + 1 );
        }
        g_sub -> SetPoint( i, c + 5 + 0.8, r_n > 0 ? r_sum / r_n : 0 );
    }
    EpPlot::Print( "expected remaining fraction", g_expect );
    EpPlot::Print( "true resolution", g_true );
    EpPlot::Print( "sub-event resolution", g_sub );
    auto * leg2 = PaperPlot::Legend( panels2.main[ 0 ], 0.21, 0.80, 0.95, 3, 2 );
    const std::vector< std::array< std::string, 3 > > pairs = { { "rho", "rhonf", "#rho" }, { "sub1fl", "sub1", "Iter." } };
    unsigned int style = 0;
    for ( const auto & p : pairs )
    {
        for ( const std::string plane : { "t", "r" } )
        {
            auto * g = new TGraphErrors();
            for ( int c = 0; c < 80; c += 10 )
            {
                const auto with = modulation( p[ 0 ], plane, c, c + 10 );
                const auto without = modulation( p[ 1 ], plane, c, c + 10 );
                EpPlot::Value frac;
                if ( without.mean_diff.v > 0 )
                {
                    frac.v = with.mean_diff.v / without.mean_diff.v;
                    frac.e = std::hypot( with.mean_diff.e, frac.v * without.mean_diff.e ) / without.mean_diff.v;
                }
                EpPlot::Add( g, c + 5 + 1.6 * ( style - 1.5 ), frac );
            }
            EpPlot::Print( "remaining fraction " + p[ 0 ] + " plane " + plane + " " + r, g );
            PaperPlot::StyleData( g, style, 1.15 );
            panels2.main[ 0 ] -> cd();
            g -> Draw( "P SAME" );
            leg2 -> AddEntry( g, ( p[ 2 ] + ( plane == "t" ? ", truth #Psi_{2}" : ", sEPD #Psi_{2}" ) ).c_str(), "p" );
            ++style;
        }
    }
    PaperPlot::Line( g_expect, kGray + 2, 1 );
    panels2.main[ 0 ] -> cd();
    g_expect -> Draw( "L SAME" );
    leg2 -> AddEntry( g_expect, "( 1 #minus #LTcos 4#Delta#Psi#GT ) / 2", "l" );
    leg2 -> Draw();
    PaperPlot::Label( panels2.main[ 0 ], { Form( "HIJING Au+Au, random cones, R = 0.%d", radius ) }, true, 0.93, 0.925, true );
    PaperPlot::StyleData( g_true, 0, 1.15 );
    PaperPlot::StyleData( g_sub, 1, 1.15 );
    panels2.main[ 1 ] -> cd();
    g_true -> Draw( "P SAME" );
    g_sub -> Draw( "P SAME" );
    auto * leg3 = PaperPlot::Legend( panels2.main[ 1 ], 0.21, 0.925, 0.95, 2 );
    leg3 -> AddEntry( g_true, "#LTcos 2( #Psi_{2}^{sEPD} #minus #Psi_{2}^{truth} )#GT", "p" );
    leg3 -> AddEntry( g_sub, "From the S, N sub-events", "p" );
    leg3 -> Draw();
    PaperPlot::Save( panels2, Form( "plots/ep/ep_truth_cone_%s_frac.pdf", tag.c_str() ) );
    return 0;
}

#endif  // _PLOT_EP_TRUTH_CONE_C_
