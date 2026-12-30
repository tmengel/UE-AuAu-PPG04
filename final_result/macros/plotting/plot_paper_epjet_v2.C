// plot_paper_epjet_v2.C
// Paper figure: event-plane dependence of the background under a jet and of the jet energy scale, as lines with
// statistical bands. Solid = flow term applied, dotted = no flow term. ( v1 was plot_paper_ep_jet.C and
// plot_ep_calo_jes.C: displaced markers, the response difference in percent of the mean and JES in / out. )
//   JES = < pT^reco / pT^truth > ( uncalibrated jets ), Delta JES = JES_in - JES_out = 4 j_2 from
//   JES( dphi ) = j_0 + 2 j_2 cos 2 dphi; Delta< delta E_T^probe > the same for the cone at the embedded jet axis.
//   row a ( PYTHIA 8 jets embedded in Au+Au data, sEPD Psi_2, resolution corrected ): left Delta< delta E_T^probe >,
//          right Delta JES for one truth-pT bin; color = method.
//   row b ( PYTHIA 8 jets in HIJING, generated Psi_2 ): Delta JES for the rho method with flow terms along
//          different planes, two truth-pT bins; color = plane of the flow term.
// Inputs: merged PPG04ProbeEP.C output ( overlay ) and PPG04EPDepTruth_v2.C output ( simulation ) of one jet sample.
// Outputs: plots/paper/paper_epjet_{a,b}_<tag>.pdf; numbers printed ( lines starting with SUM ).
// Run from the project root: root -l -b -q 'macros/plotting/plot_paper_epjet_v2.C( "overlay.root", "sim.root" )'
#ifndef _PLOT_PAPER_EPJET_V2_C_
#define _PLOT_PAPER_EPJET_V2_C_

#include "ep_plot.h"

int plot_paper_epjet_v2( const std::string & overlay_file = "auau_overlay_Jet20.root",
                         const std::string & sim_file = "ppg04epdeptruthv2_auau_sim_Jet20.root",
                         const std::string & tag = "p2",
                         const int radius = 4,
                         const int tbin = 1 )
{
    auto * f_ov = TFile::Open( overlay_file.c_str() );
    auto * f_sim = TFile::Open( sim_file.c_str() );
    if ( !f_ov || f_ov -> IsZombie() || !f_sim || f_sim -> IsZombie() )
    {
        std::cout << "plot_paper_epjet_v2 - cannot open the inputs" << std::endl;
        return 1;
    }
    const std::string r = Form( "r%02d", radius );
    const std::vector< int > edges = { 0, 10, 30, 50, 80 };
    const std::vector< std::string > tlabel = { "10 < p_{T}^{truth} < 20 GeV", "20 < p_{T}^{truth} < 30 GeV", "30 < p_{T}^{truth} < 40 GeV",
                                                "40 < p_{T}^{truth} < 80 GeV" };
    const std::vector< double > res_one( 100, 1. );
    const std::string jet_text = Form( "anti-k_{T} R = 0.%d", radius );
    gSystem -> Exec( "mkdir -p plots/paper" );
    auto entry = []( TLegend * leg, const std::string & label, const Color_t color, const Style_t style )
    {
        auto * g = new TGraph();
        g -> SetLineColor( color );
        g -> SetLineStyle( style );
        g -> SetLineWidth( 3 );
        leg -> AddEntry( g, label.c_str(), "l" );
    };
    auto center = [ & ]( const unsigned int c ) { return 0.5 * ( edges[ c ] + edges[ c + 1 ] ); };

    // ---------------------------------------------------------------- row a: overlay in data
    {
        auto * p_res = dynamic_cast< TProfile * >( f_ov -> Get( "p_res2" ) );
        if ( !p_res ) { return 1; }
        const auto res = EpPlot::Resolution( p_res, 1 );
        struct Series
        {
            std::string set;
            Color_t color;
            Style_t style;
        };
        const std::vector< Series > series = { { "rhonf", kAzure + 2, 3 }, { "sub1", kRed + 1, 3 }, { "sub1fl", kRed + 1, 1 }, { "rho", kAzure + 2, 1 } };
        auto panels = PaperPlot::MakePanels( "c_paper_epjet_a", false );
        PaperPlot::Frame( panels.main[ 0 ], 0, -0.6, 80, 9.8, ";Centrality [%];#Delta#LT#deltaE_{T}^{probe}#GT [GeV]" );
        EpPlot::Zero( 0, 80 );
        PaperPlot::Frame( panels.main[ 1 ], 0, -0.03, 80, 0.44, ";Centrality [%];#DeltaJES" );
        EpPlot::Zero( 0, 80 );
        for ( const auto & s : series )
        {
            auto get = [ & ]( const std::string & what, const bool jet )
            {
                const std::string name = "p_" + what + "_" + s.set + "_" + r + ( jet ? Form( "_t%d", tbin ) : "" );
                return dynamic_cast< TProfile * >( f_ov -> Get( name.c_str() ) );
            };
            if ( !get( "probe", false ) || !get( "jessqc2", true ) )
            {
                std::cout << "plot_paper_epjet_v2 - missing overlay profiles for " << s.set << std::endl;
                return 1;
            }
            auto * g_probe = new TGraphErrors();
            auto * g_jes = new TGraphErrors();
            for ( unsigned int c = 0; c + 1 < edges.size(); ++c )
            {
                EpPlot::Add( g_probe, center( c ), EpPlot::Modulate( get( "probe", false ), get( "probesq", false ), get( "probec2", false ),
                                                                     get( "probesqc2", false ), edges[ c ], edges[ c + 1 ], res ).mean_diff );
                EpPlot::Add( g_jes, center( c ), EpPlot::Modulate( get( "jes", true ), get( "jessq", true ), get( "jesc2", true ),
                                                                   get( "jessqc2", true ), edges[ c ], edges[ c + 1 ], res ).mean_diff );
            }
            EpPlot::Print( "a probe in-out [GeV] " + s.set, g_probe );
            EpPlot::Print( Form( "a JES in-out %s t%d", s.set.c_str(), tbin ), g_jes );
            panels.main[ 0 ] -> cd();
            PaperPlot::Band( g_probe, s.color, s.style );
            panels.main[ 1 ] -> cd();
            PaperPlot::Band( g_jes, s.color, s.style );
        }
        panels.main[ 0 ] -> cd();
        auto * leg = PaperPlot::Legend( panels.main[ 0 ], 0.56, 0.70, 0.95, 2 );
        entry( leg, "#rho method", kAzure + 2, 1 );
        entry( leg, "Iterative method", kRed + 1, 1 );
        leg -> Draw();
        PaperPlot::Label( panels.main[ 0 ], { "PYTHIA 8 jets in Au+Au data", Form( "Cone at the jet axis, R = 0.%d", radius ) }, false, 0.93, 0.925, true );
        panels.main[ 1 ] -> cd();
        auto * leg_style = PaperPlot::Legend( panels.main[ 1 ], 0.56, 0.76, 0.95, 2 );
        entry( leg_style, "With flow term", kGray + 2, 1 );
        entry( leg_style, "No flow term", kGray + 2, 3 );
        leg_style -> Draw();
        PaperPlot::Text( panels.main[ 1 ], 0.93, 0.925, jet_text + ", sEPD #Psi_{2}", 33 );
        PaperPlot::Text( panels.main[ 1 ], 0.93, 0.855, tlabel[ tbin ], 33 );
        PaperPlot::Save( panels, Form( "plots/paper/paper_epjet_a_%s.pdf", tag.c_str() ) );
    }

    // ---------------------------------------------------------------- row b: simulation, generated plane
    {
        struct Series
        {
            std::string kind;
            std::string label;
            Color_t color;
            Style_t style;
        };
        const std::vector< Series > series = { { "rho", "sEPD #Psi_{2}", kAzure + 2, 1 },
                                               { "rhoc", "Calorimeter #Psi_{2}", kRed + 1, 1 },
                                               { "rhocx", "Calo. #Psi_{2}, #eta strip excl.", kGreen + 3, 1 },
                                               { "rhot", "Generated #Psi_{2}", kViolet - 1, 1 },
                                               { "rhonf", "No flow term", kBlack, 3 } };
        auto panels = PaperPlot::MakePanels( "c_paper_epjet_b", false );
        for ( int ip = 0; ip < 2; ++ip )
        {
            const int t = tbin + ip;
            PaperPlot::Frame( panels.main[ ip ], 0, -0.03, 80, 0.58, ";Centrality [%];#DeltaJES" );
            EpPlot::Zero( 0, 80 );
            auto * leg = PaperPlot::Legend( panels.main[ ip ], 0.36, 0.78, 0.95, series.size() );
            for ( const auto & s : series )
            {
                auto get = [ & ]( const std::string & name ) { return dynamic_cast< TProfile * >( f_sim -> Get( ( name + Form( "_t%d", t ) ).c_str() ) ); };
                if ( !get( "p_jessqc2_t_" + s.kind + "_" + r ) )
                {
                    std::cout << "plot_paper_epjet_v2 - missing simulation profiles for " << s.kind << std::endl;
                    return 1;
                }
                auto * g = new TGraphErrors();
                for ( unsigned int c = 0; c + 1 < edges.size(); ++c )
                {
                    EpPlot::Add( g, center( c ), EpPlot::Modulate( get( "p_jes_" + s.kind + "_" + r ), get( "p_jessq_" + s.kind + "_" + r ),
                                                                   get( "p_jesc2_t_" + s.kind + "_" + r ), get( "p_jessqc2_t_" + s.kind + "_" + r ),
                                                                   edges[ c ], edges[ c + 1 ], res_one ).mean_diff );
                }
                EpPlot::Print( Form( "b JES in-out generated plane %s t%d", s.kind.c_str(), t ), g );
                panels.main[ ip ] -> cd();
                PaperPlot::Band( g, s.color, s.style );
                entry( leg, s.label, s.color, s.style );
            }
            if ( ip == 0 )
            {
                leg -> Draw();
                PaperPlot::Label( panels.main[ ip ], { tlabel[ t ] }, true, 0.93, 0.925, true );
            }
            else
            {
                PaperPlot::Text( panels.main[ ip ], 0.93, 0.925, "PYTHIA 8 jets in HIJING", 33 );
                PaperPlot::Text( panels.main[ ip ], 0.93, 0.855, jet_text + ", #rho method", 33 );
                PaperPlot::Text( panels.main[ ip ], 0.93, 0.785, "Against the generated #Psi_{2}", 33 );
                PaperPlot::Text( panels.main[ ip ], 0.93, 0.715, tlabel[ t ], 33 );
            }
        }
        PaperPlot::Save( panels, Form( "plots/paper/paper_epjet_b_%s.pdf", tag.c_str() ) );
    }
    return 0;
}

#endif  // _PLOT_PAPER_EPJET_V2_C_
