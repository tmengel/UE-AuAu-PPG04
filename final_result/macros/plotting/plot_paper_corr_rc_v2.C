// plot_paper_corr_rc_v2.C
// v2: input from PPG04Corr_v3 ( 1 % classes ), averaged over each 10 % class ( corr_range.h ).
// Paper figure: sigma( delta E_T ) of random cones against R ( rho set ) compared with the sum of the tower
// correlator over the tower pairs of a cone, for the 0-10 % and 40-50 % classes, Au+Au left and O+O right.
// Measured width as closed markers; the calculations as lines: all pairs ( solid ), diagonal + the eight nearest
// neighbors ( dashed ), diagonal alone, i.e. independent towers ( dotted ). Lower pads: calculation / measured.
// Inputs: merged PPG04Corr output of data and merged PPG04Hists output of data ( measured width ), both systems.
// Output: plots/paper/paper_corr_rc_<tag>.pdf
#ifndef _PLOT_PAPER_CORR_RC_V2_C_
#define _PLOT_PAPER_CORR_RC_V2_C_

#include "paper_plot.h"
#include "plot_corr.C"
#include "corr_range.h"

int plot_paper_corr_rc_v2( const std::string & auau_corr  = "ppg04corr_auau_data.root",
                        const std::string & auau_hists = "auau_data.root",
                        const std::string & oo_corr    = "ppg04corr_oo_data.root",
                        const std::string & oo_hists   = "oo_data.root",
                        const std::string & tag        = "p1",
                        const std::string & zclass     = "z60" )
{
    const std::vector< std::string > corr_files = { auau_corr, oo_corr };
    const std::vector< std::string > hists_files = { auau_hists, oo_hists };
    const std::vector< std::string > keys = { "auau", "oo" };
    const std::vector< std::string > systems = { "Au+Au #sqrt{s_{NN}} = 200 GeV", "O+O #sqrt{s_{NN}} = 200 GeV" };
    const std::vector< double > ymax = { 13.5, 3.7 };
    const int classes[ 2 ] = { 0, 4 };
    const Style_t line_styles[ 3 ] = { 1, 2, 3 };
    const int ranges[ 3 ] = { 1000, 1, 0 };

    auto panels = PaperPlot::MakePanels( "c_paper_corr_rc", true );
    for ( int s = 0; s < 2; ++s )
    {
        auto * f_corr = TFile::Open( corr_files[ s ].c_str() );
        auto * f_hists = TFile::Open( hists_files[ s ].c_str() );
        if ( !f_corr || f_corr -> IsZombie() || !f_hists || f_hists -> IsZombie() )
        {
            std::cout << "plot_paper_corr_rc_v2 - cannot open " << corr_files[ s ] << " or " << hists_files[ s ] << std::endl;
            return 1;
        }
        auto * dir = f_hists -> GetDirectory( zclass.c_str() );
        if ( !dir )
        {
            std::cout << "plot_paper_corr_rc_v2 - no directory " << zclass << std::endl;
            return 1;
        }
        auto * pad = panels.main[ s ];
        auto * pad_ratio = panels.ratio[ s ];
        PaperPlot::Frame( pad, 0.14, 0, 0.66, ymax[ s ], ";R;#sigma(#deltaE_{T}) [GeV]", 1 );
        PaperPlot::Frame( pad_ratio, 0.14, 0.62, 0.66, 1.12, ";R;Calc. / meas.", 2 );
        pad_ratio -> cd();
        auto * unity = new TLine( 0.14, 1, 0.66, 1 );
        unity -> SetLineStyle( 2 );
        unity -> SetLineColor( kGray + 2 );
        unity -> Draw();
        auto * leg = PaperPlot::Legend( pad, 0.21, 0.70, 0.60, 2 );
        auto * leg_lines = PaperPlot::Legend( pad, 0.21, 0.70, 0.75, 3 );
        std::vector< TGraphErrors * > data_graphs;
        for ( int j = 0; j < 2; ++j )
        {
            const int k = classes[ j ];
            const PlotCorr::Corr r = PlotCorr::LoadRange( f_corr, "rho", "tot", 10 * k, 10 * k + 10 );
            if ( !r.ok )
            {
                std::cout << "plot_paper_corr_rc_v2 - no correlator for class " << k << std::endl;
                return 1;
            }
            auto * g_meas = new TGraphErrors();
            TGraph * g_calc[ 3 ] = { new TGraph(), new TGraph(), new TGraph() };
            TGraph * g_ratio[ 3 ] = { new TGraph(), new TGraph(), new TGraph() };
            for ( int ir = 2; ir <= 6; ++ir )
            {
                auto * h2 = dynamic_cast< TH2 * >( dir -> Get( Form( "h2_rc_rho_r0%d", ir ) ) );
                if ( !h2 )
                {
                    std::cout << "plot_paper_corr_rc_v2 - missing h2_rc_rho_r0" << ir << std::endl;
                    return 1;
                }
                // measured: variance about the mean of each 1 % bin, averaged over the class
                double sw = 0;
                double sv = 0;
                for ( int bin = 10 * k + 1; bin <= 10 * k + 10; ++bin )
                {
                    auto * proj = h2 -> ProjectionY( "proj_rc", bin, bin );
                    sw += proj -> Integral();
                    sv += proj -> Integral() * proj -> GetRMS() * proj -> GetRMS();
                    delete proj;
                }
                if ( sw <= 0 ) { continue; }
                const double measured = std::sqrt( sv / sw );
                const double radius = 0.1 * ir;
                const int i = g_meas -> GetN();
                g_meas -> SetPoint( i, radius, measured );
                g_meas -> SetPointError( i, 0, measured / std::sqrt( 2. * sw ) );
                std::cout << "PAPER corr_rc " << keys[ s ] << " R " << radius << " " << 10 * k << "-" << 10 * k + 10 << " measured " << measured;
                for ( int c = 0; c < 3; ++c )
                {
                    const double sigma = std::sqrt( std::max( 0., PlotCorr::ConeVariance( r, radius, ranges[ c ] ) ) );
                    g_calc[ c ] -> SetPoint( i, radius, sigma );
                    g_ratio[ c ] -> SetPoint( i, radius, sigma / measured );
                    std::cout << ( c == 0 ? " all pairs " : ( c == 1 ? " nearest " : " diagonal " ) ) << sigma;
                }
                std::cout << std::endl;
            }
            for ( int c = 2; c >= 0; --c )
            {
                pad -> cd();
                PaperPlot::Line( g_calc[ c ], PlotUtils::Color( j ), line_styles[ c ] );
                pad_ratio -> cd();
                PaperPlot::Line( g_ratio[ c ], PlotUtils::Color( j ), line_styles[ c ] );
            }
            PaperPlot::StyleData( g_meas, j );
            data_graphs.push_back( g_meas );
            leg -> AddEntry( g_meas, Form( "Data, %d#minus%d %%", 10 * k, 10 * k + 10 ), "p" );
        }
        pad -> cd();
        for ( auto * g : data_graphs ) { g -> Draw( "P SAME" ); }
        const char * line_names[ 3 ] = { "All tower pairs", "Diagonal + nearest", "Diagonal" };
        for ( int c = 0; c < 3; ++c )
        {
            auto * key = new TGraph();
            key -> SetLineColor( kGray + 2 );
            key -> SetLineStyle( line_styles[ c ] );
            key -> SetLineWidth( 3 );
            leg_lines -> AddEntry( key, line_names[ c ], "l" );
        }
        if ( s == 0 ) { leg -> Draw(); }
        else { leg_lines -> Draw(); }
        PaperPlot::Label( pad, { systems[ s ], "Random cones" } );
    }
    gSystem -> Exec( "mkdir -p plots/paper" );
    PaperPlot::Save( panels, Form( "plots/paper/paper_corr_rc_%s.pdf", tag.c_str() ) );
    return 0;
}

#endif  // _PLOT_PAPER_CORR_RC_V2_C_
