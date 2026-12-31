// plot_paper_fine_v2.C
// Paper figures in 1 % centrality classes, second part ( widths against centrality, variance against cone energy and
// methods are in plot_paper_fine.C ). One function per figure, selected with the argument "what" ( comma list ):
//   decomp   decomposition of sigma( delta E_T ): measured, correlator sum over all tower pairs, same tower + 8
//            neighbors, same tower, independent towers ( fixed N ), shuffled towers; sets rho and sub1. Au+Au sub1 also
//            independent towers + v_2 term ( as RcSummary::Prediction, per percentile ); not valid for a modulated set
//   v2       long-range v_2{2} of the subtracted towers
//   window   exponent k of the window scaling, data, HIJING and independent towers
//   skew     skewness of delta E_T, data, shuffled towers, HIJING
//   k4k3     kappa_4 / kappa_3 for three radii
//   sumet    sigma( delta E_T ) in HIJING ( event weights derived per 1 % class ) against data
//   probe    width under an embedded jet over the random-cone width
// The class width of each figure is an argument: 1 % where the statistical uncertainty of one class is below the
// structure that is shown, wider for the fourth cumulant. Data are small markers or lines with a statistical band.
// Systematic uncertainties exist in 10 % classes and are interpolated ( PaperFine::SystBand ).
// Input: a directory with hists_{auau,oo}_data.root, hists_auau_hijing.root, hists_oo_nopileup.root ( PPG04Hists ),
//        corr_{auau,oo}_data.root and corr_auau_hijing.root, corr_oo_nopileup.root ( PPG04Corr_v3, class width 1 ),
//        probe_{auau,oo}_Jet20.root ( PPG04Probe_v5 ).
// Output: plots/paper/paper_<name>_<tag>.pdf, numbers on lines starting with FINE2. Run compiled from the project root.
#ifndef _PLOT_PAPER_FINE_V2_C_
#define _PLOT_PAPER_FINE_V2_C_

#include "paper_plot.h"
#include "plot_paper_fine.C"
#include "plot_rc_summary.C"
#include "plot_rc_decomp_rho.C"
#include "plot_rc_cumulants.C"
#include "plot_paper_window_k_pred.C"
#include "plot_paper_corr_v2.C"

namespace PaperFine2
{
    const std::vector< std::string > k_keys = { "auau", "oo" };
    const std::vector< std::string > k_systems = { "Au+Au #sqrt{s_{NN}} = 200 GeV", "O+O #sqrt{s_{NN}} = 200 GeV" };
    const std::vector< std::string > k_sims = { "auau_hijing", "oo_nopileup" };
    constexpr int k_max { 80 };

    inline TFile * Open( const std::string & name )
    {
        auto * f = TFile::Open( name.c_str() );
        if ( f && f -> IsZombie() ) { return nullptr; }
        if ( !f ) { std::cout << "plot_paper_fine_v2 - cannot open " << name << std::endl; }
        return f;
    }

    inline TLine * Level( const double y )
    {
        auto * l = new TLine( 0, y, k_max, y );
        l -> SetLineStyle( 2 );
        l -> SetLineColor( kGray + 2 );
        l -> SetLineWidth( 2 );
        l -> Draw();
        return l;
    }

    inline double Rms( TH2 * h2, const int lo, const int hi, double & err )
    {
        auto * h = h2 -> ProjectionY( "h_fine2_rms", lo + 1, hi );
        const double s = h -> GetStdDev();
        err = h -> GetStdDevError();
        delete h;
        return s;
    }

    inline TGraphErrors * Cumulant( TFile * f, const std::string & name, const int q, const int step )
    {
        auto * h2 = dynamic_cast< TH2 * >( f -> Get( ( "z60/" + name ).c_str() ) );
        if ( !h2 ) { return nullptr; }
        auto * g = new TGraphErrors();
        for ( int c = 0; c < k_max; c += step )
        {
            const auto r = RcCumulants::Cumulants( h2, c + 1, c + step, 10. );
            if ( r.n <= 0 ) { continue; }
            g -> AddPoint( c + 0.5 * step, r.val[ q ] );
            g -> SetPointError( g -> GetN() - 1, 0, r.err[ q ] );
        }
        return g;
    }

    inline void Print( const std::string & name, TGraph * g )
    {
        std::cout << "FINE2 " << name << ":";
        for ( int i = 0; i < g -> GetN(); ++i )
        {
            const double x = g -> GetPointX( i );
            if ( x > 1 && std::fmod( x, 10. ) > 9.9 ) { continue; }
            if ( g -> GetN() > 20 && i % 10 != 0 && i != 4 ) { continue; }
            std::cout << Form( " %.1f: %.4f", x, g -> GetPointY( i ) );
            if ( g -> GetErrorY( i ) > 0 ) { std::cout << Form( "(%.4f)", g -> GetErrorY( i ) ); }
        }
        std::cout << std::endl;
    }
}

namespace PaperFine2
{
    // variance of a cone from the elliptic modulation of the raw tower E_T in one percentile, 2 f( R )^2 A^2 with the
    // amplitude A corrected for the sEPD resolution; -1 where the resolution is below 0.15
    inline double FlowVariance( TDirectory * dir, const int radius_index, const int c )
    {
        auto * p_epres = dynamic_cast< TProfile * >( dir -> Get( "p_epres_n2" ) );
        if ( !p_epres ) { return -1; }
        const double res = RcSummary::FullResolution( p_epres -> GetBinContent( c + 1 ) );
        if ( res < 0.15 ) { return -1; }
        const double form = 2. * TMath::BesselJ1( 0.2 * radius_index ) / ( 0.2 * radius_index );
        double amplitude = 0;
        for ( const std::string l : { "em", "ih", "oh" } )
        {
            auto * p_cos = dynamic_cast< TProfile * >( dir -> Get( ( "p_etcos_raw_" + l + "_n2" ).c_str() ) );
            auto * p_n = dynamic_cast< TProfile * >( dir -> Get( Form( "p_rc_ntow_r%02d_%s", radius_index, l.c_str() ) ) );
            if ( !p_cos || !p_n ) { return -1; }
            amplitude += p_n -> GetBinContent( c + 1 ) * p_cos -> GetBinContent( c + 1 ) / res;
        }
        return 2. * form * form * amplitude * amplitude;
    }

    inline int Decomp( const std::string & in, const std::string & syst_file, const std::string & tag, const int radius_index, const std::string & set )
    {
        const std::vector< double > ymax = { 9.0, 2.4 };
        const std::vector< std::string > names = { "All tower pairs", "Same tower + 8 neighbors", "Same tower", "Independent towers", "Shuffled towers" };
        const std::vector< int > styles = { 1, 9, 7, 2, 10 };
        const std::string r = Form( "r%02d", radius_index );
        const double radius = 0.1 * radius_index;
        auto panels = PaperPlot::MakePanels( "c_paper_decomp_fine_" + set, true );
        for ( int s = 0; s < 2; ++s )
        {
            auto * f_h = Open( in + "/hists_" + k_keys[ s ] + "_data.root" );
            auto * f_c = Open( in + "/corr_" + k_keys[ s ] + "_data.root" );
            if ( !f_h || !f_c ) { return 1; }
            auto * dir = f_h -> GetDirectory( "z60" );
            auto * h2 = dynamic_cast< TH2 * >( dir -> Get( ( "h2_rc_" + set + "_" + r ).c_str() ) );
            auto * h2s = dynamic_cast< TH2 * >( dir -> Get( ( "h2_rcshuf_" + set + "_" + r ).c_str() ) );
            if ( !h2 || !h2s ) { return 1; }
            auto * g_meas = new TGraphErrors();
            std::vector< TGraph * > g( 5 );
            std::vector< TGraph * > g_ratio( 5 );
            auto * g_v2 = new TGraph();
            auto * g_v2_ratio = new TGraph();
            const bool with_v2 = ( s == 0 && set == "sub1" );
            for ( int j = 0; j < 5; ++j )
            {
                g[ j ] = new TGraph();
                g_ratio[ j ] = new TGraph();
            }
            for ( int c = 0; c < k_max; ++c )
            {
                double err = 0;
                double err_s = 0;
                const double measured = Rms( h2, c, c + 1, err );
                const double shuffled = Rms( h2s, c, c + 1, err_s );
                double fixed = 0;
                for ( const std::string l : { "em", "ih", "oh" } )
                {
                    auto * p_tow = dynamic_cast< TProfile * >( dir -> Get( ( "p_tow_" + set + "_" + l ).c_str() ) );
                    auto * p_n = dynamic_cast< TProfile * >( dir -> Get( ( "p_rc_ntow_" + r + "_" + l ).c_str() ) );
                    if ( p_tow && p_n ) { fixed += p_n -> GetBinContent( c + 1 ) * std::pow( p_tow -> GetBinError( c + 1 ), 2 ); }
                }
                const auto corr = PlotCorr::Load( f_c, set, "tot", c );
                if ( !corr.ok || measured <= 0 ) { continue; }
                const double v[ 5 ] = { std::sqrt( std::max( 0., PlotCorr::ConeVariance( corr, radius ) ) ),
                                        std::sqrt( std::max( 0., PlotCorr::ConeVariance( corr, radius, 1 ) ) ),
                                        std::sqrt( std::max( 0., PlotCorr::ConeVariance( corr, radius, 0 ) ) ), std::sqrt( fixed ), shuffled };
                g_meas -> AddPoint( c + 0.5, measured );
                const double flow = with_v2 ? FlowVariance( dir, radius_index, c ) : -1;
                if ( flow >= 0 )
                {
                    g_v2 -> AddPoint( c + 0.5, std::sqrt( fixed + flow ) );
                    g_v2_ratio -> AddPoint( c + 0.5, std::sqrt( fixed + flow ) / measured );
                }
                for ( int j = 0; j < 5; ++j )
                {
                    g[ j ] -> AddPoint( c + 0.5, v[ j ] );
                    g_ratio[ j ] -> AddPoint( c + 0.5, v[ j ] / measured );
                }
            }
            Print( "decomp " + k_keys[ s ] + " " + set + " " + r + " measured", g_meas );
            double lo = 1e9;
            double hi = 0;
            for ( int i = 0; i < g_ratio[ 0 ] -> GetN(); ++i )
            {
                lo = std::min( lo, g_ratio[ 0 ] -> GetPointY( i ) );
                hi = std::max( hi, g_ratio[ 0 ] -> GetPointY( i ) );
            }
            std::cout << Form( "FINE2 decomp %s %s %s closure range %.3f %.3f", k_keys[ s ].c_str(), set.c_str(), r.c_str(), lo, hi ) << std::endl;
            for ( int j = 0; j < 5; ++j ) { Print( "decomp " + k_keys[ s ] + " " + set + " " + r + " ratio " + names[ j ], g_ratio[ j ] ); }

            const auto syst = PaperPlot::ReadSyst( syst_file, k_keys[ s ], radius_index );
            auto * pad = panels.main[ s ];
            PaperPlot::Frame( pad, 0, 0, k_max, ( s == 0 ? 1.12 : 1. ) * ymax[ s ], ";Centrality [%];#sigma(#deltaE_{T}) [GeV]", 1 );
            auto * band = PaperFine::SystBand( g_meas, syst );
            band -> SetFillColorAlpha( kGray + 1, 0.45 );
            band -> Draw( "E3 SAME" );
            for ( int j = 4; j >= 0; --j ) { PaperPlot::Line( g[ j ], PlotUtils::Color( j + 1 ), styles[ j ] ); }
            if ( with_v2 )
            {
                Print( "decomp auau sub1 " + r + " ratio independent + v2", g_v2_ratio );
                PaperPlot::Line( g_v2, kGray + 3, 3 );
            }
            PaperFine::Small( g_meas, 0 );
            g_meas -> Draw( "PX SAME" );
            if ( s == 0 )
            {
                auto * leg = PaperPlot::Legend( pad, 0.31, 0.71, 0.97, with_v2 ? 4 : 3 );
                leg -> AddEntry( g_meas, "Data", "p" );
                for ( int j = 0; j < 2; ++j ) { leg -> AddEntry( g[ j ], names[ j ].c_str(), "l" ); }
                if ( with_v2 ) { leg -> AddEntry( g_v2, "Independent + v_{2}", "l" ); }
                leg -> Draw();
            }
            else
            {
                auto * leg = PaperPlot::Legend( pad, 0.24, 0.27, 0.90, 3 );
                for ( int j = 2; j < 5; ++j ) { leg -> AddEntry( g[ j ], names[ j ].c_str(), "l" ); }
                leg -> Draw();
            }
            PaperPlot::Label( pad, { k_systems[ s ], Form( "%s, R = 0.%d", set == "rho" ? "#rho method" : "Iterative method", radius_index ) }, false, 0.93, 0.925, true );
            PaperPlot::Frame( panels.ratio[ s ], 0, 0.68, k_max, 1.12, ";Centrality [%];Calc. / data", 2 );
            auto * uband = PaperFine::SystBand( g_meas, syst, true );
            uband -> SetFillColorAlpha( kGray + 1, 0.45 );
            uband -> Draw( "E3 SAME" );
            Level( 1 );
            for ( int j = 4; j >= 0; --j ) { PaperPlot::Line( g_ratio[ j ], PlotUtils::Color( j + 1 ), styles[ j ] ); }
            if ( with_v2 ) { PaperPlot::Line( g_v2_ratio, kGray + 3, 3 ); }
        }
        PaperPlot::Save( panels, "plots/paper/paper_decomp_" + set + "_" + tag + ".pdf" );
        return 0;
    }

    inline int V2( const std::string & in, const std::string & tag )
    {
        const std::vector< std::vector< std::string > > sets = { { "rhonf", "sub1", "rho" }, { "rho", "sub1" } };
        const std::vector< std::vector< std::string > > labels = { { "#rho", "Iterative", "#rho, flow modulation" }, { "#rho", "Iterative" } };
        const std::vector< std::vector< int > > colors = { { 1, 2, 0 }, { 1, 2 } };
        auto panels = PaperPlot::MakePanels( "c_paper_corr_v2_fine" );
        for ( int s = 0; s < 2; ++s )
        {
            auto * f = Open( in + "/corr_" + k_keys[ s ] + "_data.root" );
            auto * f_sim = Open( in + "/corr_" + k_sims[ s ] + ".root" );
            if ( !f || !f_sim ) { return 1; }
            auto * pad = panels.main[ s ];
            PaperPlot::Frame( pad, 0, s == 0 ? -0.14 : -0.10, k_max, s == 0 ? 0.18 : 0.18, ";Centrality [%];v_{2}{2}, |#Delta#eta| > 1.1" );
            Level( 0 );
            auto * leg = PaperPlot::Legend( pad, 0.21, 0.43, 0.80, sets[ s ].size() + 1 );
            auto graph = [ & ]( TFile * file, const std::string & set )
            {
                auto * g = new TGraphErrors();
                // O+O above 55 %: the second harmonic of a percentile is compatible with zero
                for ( int c = 0; c < ( s == 0 ? k_max : 55 ); ++c )
                {
                    const auto r = PlotCorr::Load( file, set, "tot", c );
                    if ( !r.ok || r.mean_raw <= 0 ) { continue; }
                    auto * g_long = PlotCorr::LongRange( r, 12, 1. / ( r.mean_raw * r.mean_raw ) );
                    TF1 fit( "fit_v2f", "[0] + 2 * [1] * cos( x ) + 2 * [2] * cos( 2 * x ) + 2 * [3] * cos( 3 * x )", -3.2, 3.2 );
                    g_long -> Fit( &fit, "Q0" );
                    const double a2 = fit.GetParameter( 2 );
                    const double e2 = fit.GetParError( 2 );
                    const double v = ( a2 >= 0 ? 1. : -1. ) * std::sqrt( std::fabs( a2 ) );
                    // above the point where a_2 is compatible with zero the square root has no symmetric error
                    g -> AddPoint( c + 0.5, v );
                    g -> SetPointError( g -> GetN() - 1, 0, std::fabs( a2 ) > e2 ? 0.5 * e2 / std::sqrt( std::fabs( a2 ) ) : std::sqrt( e2 ) );
                    delete g_long;
                }
                return g;
            };
            auto * g_sim = graph( f_sim, s == 0 ? "rhonf" : "rho" );
            PaperPlot::Band( g_sim, kGreen + 3 );
            for ( unsigned int i = 0; i < sets[ s ].size(); ++i )
            {
                auto * g = graph( f, sets[ s ][ i ] );
                Print( "v2 " + k_keys[ s ] + " " + sets[ s ][ i ], g );
                PaperFine::Small( g, colors[ s ][ i ] );
                g -> SetLineWidth( 1 );
                g -> Draw( "PZ SAME" );
                leg -> AddEntry( g, labels[ s ][ i ].c_str(), "p" );
            }
            Print( "v2 " + k_sims[ s ], g_sim );
            leg -> AddEntry( g_sim, "HIJING, #rho", "lf" );
            leg -> Draw();
            PaperPlot::Label( pad, { k_systems[ s ], "1 % centrality classes" }, false, 0.93, 0.925, true );
        }
        PaperPlot::Save( panels, "plots/paper/paper_corr_v2_" + tag + ".pdf" );
        return 0;
    }

    inline int WindowK( const std::string & in, const std::string & tag, const int step )
    {
        auto panels = PaperPlot::MakePanels( "c_paper_window_k_fine" );
        for ( int s = 0; s < 2; ++s )
        {
            auto * f = Open( in + "/hists_" + k_keys[ s ] + "_data.root" );
            auto * f_sim = Open( in + "/hists_" + k_sims[ s ] + ".root" );
            if ( !f || !f_sim ) { return 1; }
            auto * d = f -> GetDirectory( "z60" );
            auto * d_sim = f_sim -> GetDirectory( "z60" );
            auto * g = new TGraphErrors();
            auto * g_sim = new TGraphErrors();
            auto * g_ind = new TGraph();
            for ( int c = 0; c < k_max; c += step )
            {
                double k = 0;
                double e = 0;
                double s1 = 0;
                if ( PaperWindowKPred::KWithError( d, "rho", c, c + step, k, e ) )
                {
                    g -> AddPoint( c + 0.5 * step, k );
                    g -> SetPointError( g -> GetN() - 1, 0, e );
                }
                if ( PaperWindowKPred::KWithError( d_sim, "rho", c, c + step, k, e ) )
                {
                    g_sim -> AddPoint( c + 0.5 * step, k );
                    g_sim -> SetPointError( g_sim -> GetN() - 1, 0, e );
                }
                if ( PlotWindowKv4::PredictK( d, "rho", c, c + step, false, k, s1 ) ) { g_ind -> AddPoint( c + 0.5 * step, k ); }
            }
            Print( "window " + k_keys[ s ] + " data", g );
            Print( "window " + k_sims[ s ], g_sim );
            Print( "window " + k_keys[ s ] + " independent", g_ind );
            auto * pad = panels.main[ s ];
            PaperPlot::Frame( pad, 0, 0.455, k_max, 0.645, ";Centrality [%];Scaling exponent k" );
            Level( 0.5 );
            PaperPlot::Band( g_sim, kAzure + 2, 1, 0.25 );
            auto * g_band = dynamic_cast< TGraphErrors * >( g -> Clone() );
            g_band -> SetFillColorAlpha( kGray + 1, 0.45 );
            g_band -> Draw( "E3 SAME" );
            PaperPlot::Line( g_ind, kRed + 1, 9 );
            PaperFine::Small( g, 0 );
            g -> Draw( "PX SAME" );
            const double y = PaperPlot::Label( pad, { k_systems[ s ], "Calorimeter windows" } ) + 0.035;
            auto * leg = PaperPlot::Legend( pad, 0.20, y, s == 0 ? 0.90 : 0.75, 1, s == 0 ? 2 : 1 );
            if ( s == 0 )
            {
                leg -> AddEntry( g, "Data", "p" );
                leg -> AddEntry( g_sim, "HIJING", "lf" );
            }
            else { leg -> AddEntry( g_ind, "Independent towers", "l" ); }
            leg -> Draw();
        }
        PaperPlot::Save( panels, "plots/paper/paper_window_k_pred_" + tag + ".pdf" );
        return 0;
    }

    inline int Skew( const std::string & in, const std::string & tag, const int radius, const int step, const int step_sim )
    {
        auto panels = PaperPlot::MakePanels( "c_paper_skew_fine" );
        for ( int s = 0; s < 2; ++s )
        {
            auto * f = Open( in + "/hists_" + k_keys[ s ] + "_data.root" );
            auto * f_sim = Open( in + "/hists_" + k_sims[ s ] + ".root" );
            if ( !f || !f_sim ) { return 1; }
            auto * g = Cumulant( f, Form( "h2_rc_rho_r%02d", radius ), 0, step );
            auto * g_shuf = Cumulant( f, Form( "h2_rcshuf_rho_r%02d", radius ), 0, step );
            auto * g_sim = Cumulant( f_sim, Form( "h2_rc_rho_r%02d", radius ), 0, step_sim );
            Print( "skew " + k_keys[ s ] + " data", g );
            Print( "skew " + k_keys[ s ] + " shuffled", g_shuf );
            Print( "skew " + k_sims[ s ], g_sim );
            auto * pad = panels.main[ s ];
            PaperPlot::Frame( pad, 0, 0, k_max, 1.1, ";Centrality [%];Skewness #gamma_{1}" );
            PaperPlot::Band( g_sim, kRed + 1 );
            PaperPlot::Band( g_shuf, kAzure + 2, 2 );
            PaperFine::Small( g, 0 );
            g -> SetLineWidth( 1 );
            g -> Draw( "PZ SAME" );
            PaperPlot::Label( pad, { k_systems[ s ], Form( "Random cones, R = 0.%d", radius ) }, false, 0.94, 0.925, true );
            if ( s == 0 )
            {
                auto * leg = PaperPlot::Legend( pad, 0.42, 0.375, 0.94, 3 );
                leg -> AddEntry( g, "Data", "p" );
                leg -> AddEntry( g_shuf, "Data, shuffled towers", "lf" );
                leg -> AddEntry( g_sim, "HIJING", "lf" );
                leg -> Draw();
            }
        }
        PaperPlot::Save( panels, "plots/paper/paper_skew_" + tag + ".pdf" );
        return 0;
    }

    inline int K4k3( const std::string & in, const std::string & tag, const int step )
    {
        const std::vector< int > radii = { 2, 4, 6 };
        auto panels = PaperPlot::MakePanels( "c_paper_k4k3_fine" );
        for ( int s = 0; s < 2; ++s )
        {
            auto * f = Open( in + "/hists_" + k_keys[ s ] + "_data.root" );
            auto * f_sim = Open( in + "/hists_" + k_sims[ s ] + ".root" );
            if ( !f || !f_sim ) { return 1; }
            auto * pad = panels.main[ s ];
            PaperPlot::Frame( pad, 0, 0, k_max, s == 0 ? 12.5 : 8.0, ";Centrality [%];#kappa_{4} / #kappa_{3} [GeV]" );
            auto * leg = PaperPlot::Legend( pad, 0.18, 0.24, 0.95, 1, 4 );
            leg -> SetMargin( 0.22 );
            for ( unsigned int i = 0; i < radii.size(); ++i )
            {
                auto * g_sim = Cumulant( f_sim, Form( "h2_rc_rho_r%02d", radii[ i ] ), 3, 10 );
                PaperPlot::Band( g_sim, PlotUtils::Color( i ), 2, 0.20 );
            }
            for ( unsigned int i = 0; i < radii.size(); ++i )
            {
                auto * g = Cumulant( f, Form( "h2_rc_rho_r%02d", radii[ i ] ), 3, step );
                Print( "k4k3 " + k_keys[ s ] + Form( " R 0.%d", radii[ i ] ), g );
                PaperPlot::StyleData( g, i, 0.8 );
                g -> SetLineWidth( 1 );
                g -> Draw( "PZ SAME" );
                leg -> AddEntry( g, Form( "R = 0.%d", radii[ i ] ), "p" );
            }
            auto * g_key = new TGraphErrors();
            g_key -> SetLineColor( kGray + 2 );
            g_key -> SetLineStyle( 2 );
            g_key -> SetLineWidth( 3 );
            g_key -> SetFillColorAlpha( kGray + 2, 0.20 );
            leg -> AddEntry( g_key, "HIJING", "lf" );
            if ( s == 0 ) { leg -> Draw(); }
            PaperPlot::Label( pad, { k_systems[ s ], "Random cones" }, false, 0.94, 0.925, true );
        }
        PaperPlot::Save( panels, "plots/paper/paper_k4k3_" + tag + ".pdf" );
        return 0;
    }

    inline int SumEt( const std::string & in, const std::string & syst_file, const std::string & tag, const int radius )
    {
        auto panels = PaperPlot::MakePanels( "c_paper_sumet_fine", true );
        for ( int s = 0; s < 2; ++s )
        {
            auto * f = Open( in + "/hists_" + k_keys[ s ] + "_data.root" );
            auto * f_sim = Open( in + "/hists_" + k_sims[ s ] + ".root" );
            if ( !f || !f_sim ) { return 1; }
            const std::string name = Form( "h2_rc_rho_r%02d", radius );
            auto * g = PaperFine::Width( f, name, k_max );
            auto * h2_sim = dynamic_cast< TH2 * >( f_sim -> Get( ( "z60/" + name ).c_str() ) );
            auto * g_sim = new TGraphErrors();
            auto * g_ratio = new TGraphErrors();
            for ( int c = 0; c < k_max; ++c )
            {
                double e = 0;
                const double v = Rms( h2_sim, c, c + 1, e );
                e *= std::sqrt( 10. );   // cones of one event treated as fully correlated
                const double d = g -> GetPointY( c );
                g_sim -> AddPoint( c + 0.5, v );
                g_sim -> SetPointError( c, 0, e );
                g_ratio -> AddPoint( c + 0.5, v / d );
                g_ratio -> SetPointError( c, 0, e / d );
            }
            Print( "sumet ratio " + k_sims[ s ], g_ratio );
            const auto syst = PaperPlot::ReadSyst( syst_file, k_keys[ s ], radius );
            auto * pad = panels.main[ s ];
            PaperPlot::Frame( pad, 0, 0, k_max, s == 0 ? 8.4 : 2.3, ";Centrality [%];#sigma(#deltaE_{T}) [GeV]", 1 );
            auto * band = PaperFine::SystBand( g, syst );
            band -> SetFillColorAlpha( kGray + 1, 0.45 );
            band -> Draw( "E3 SAME" );
            PaperPlot::Band( g_sim, kAzure + 2 );
            PaperFine::Small( g, 0 );
            g -> Draw( "PX SAME" );
            if ( s == 1 )
            {
                auto * leg = PaperPlot::Legend( pad, 0.24, 0.27, 0.90, 2 );
                leg -> AddEntry( g, "Data", "p" );
                leg -> AddEntry( g_sim, "HIJING, weighted in #Sigma E_{T}", "lf" );
                leg -> Draw();
            }
            PaperPlot::Label( pad, { k_systems[ s ], Form( "Random cones, R = 0.%d", radius ) }, false, 0.93, 0.925, true );
            PaperPlot::Frame( panels.ratio[ s ], 0, 0.78, k_max, 1.22, ";Centrality [%];HIJING / data", 2 );
            auto * uband = PaperFine::SystBand( g, syst, true );
            uband -> SetFillColorAlpha( kGray + 1, 0.45 );
            uband -> Draw( "E3 SAME" );
            Level( 1 );
            PaperPlot::Band( g_ratio, kAzure + 2 );
        }
        PaperPlot::Save( panels, "plots/paper/paper_sumet_width_" + tag + ".pdf" );
        return 0;
    }

    inline int Probe( const std::string & in, const std::string & tag, const int radius, const int step )
    {
        const char * sets[ 2 ] = { "rho", "sub1" };
        const Color_t colors[ 2 ] = { kAzure + 2, kRed + 1 };
        auto panels = PaperPlot::MakePanels( "c_paper_probe_fine" );
        for ( int s = 0; s < 2; ++s )
        {
            auto * f = Open( in + "/probe_" + k_keys[ s ] + "_Jet20.root" );
            if ( !f ) { return 1; }
            auto * pad = panels.main[ s ];
            PaperPlot::Frame( pad, 0, 0.94, k_max, 1.72, ";Centrality [%];#sigma / #sigma( random cones )" );
            Level( 1 );
            for ( int m = 0; m < 2; ++m )
            {
                auto * h_p = dynamic_cast< TH2 * >( f -> Get( Form( "h2c_probe_%s_r%02d", sets[ m ], radius ) ) );
                auto * h_d = dynamic_cast< TH2 * >( f -> Get( Form( "h2c_ddata_%s_r%02d", sets[ m ], radius ) ) );
                auto * h_r = dynamic_cast< TH2 * >( f -> Get( Form( "h2c_rcref_%s_r%02d", sets[ m ], radius ) ) );
                if ( !h_p || !h_d || !h_r ) { return 1; }
                auto * g_jet = new TGraphErrors();
                auto * g_before = new TGraphErrors();
                auto * g_mean = new TGraphErrors();
                for ( int c = 0; c < k_max; c += step )
                {
                    double ep = 0;
                    double ed = 0;
                    double er = 0;
                    const double sp = Rms( h_p, c, c + step, ep );
                    const double sd = Rms( h_d, c, c + step, ed );
                    const double sr = Rms( h_r, c, c + step, er );
                    if ( sr <= 0 ) { continue; }
                    g_jet -> AddPoint( c + 0.5 * step, sp / sr );
                    g_jet -> SetPointError( g_jet -> GetN() - 1, 0, sp / sr * std::hypot( ep / sp, er / sr ) );
                    g_before -> AddPoint( c + 0.5 * step, sd / sr );
                    g_before -> SetPointError( g_before -> GetN() - 1, 0, sd / sr * std::hypot( ed / sd, er / sr ) );
                    auto * proj = h_p -> ProjectionY( "h_fine2_mean", c + 1, c + step );
                    g_mean -> AddPoint( c + 0.5 * step, proj -> GetMean() );
                    g_mean -> SetPointError( g_mean -> GetN() - 1, 0, proj -> GetMeanError() );
                    delete proj;
                }
                Print( "probe ratio " + k_keys[ s ] + " " + sets[ m ], g_jet );
                Print( "probe before " + k_keys[ s ] + " " + sets[ m ], g_before );
                Print( "probe mean " + k_keys[ s ] + " " + sets[ m ], g_mean );
                pad -> cd();
                PaperPlot::Band( g_before, colors[ m ], 3 );
                PaperPlot::Band( g_jet, colors[ m ], 1 );
            }
            auto entry = []( TLegend * leg, const std::string & label, const Color_t color, const Style_t style )
            {
                auto * g = new TGraph();
                g -> SetLineColor( color );
                g -> SetLineStyle( style );
                g -> SetLineWidth( 3 );
                leg -> AddEntry( g, label.c_str(), "l" );
            };
            pad -> cd();
            auto * leg = PaperPlot::Legend( pad, 0.21, s == 0 ? 0.70 : 0.80, s == 0 ? 0.60 : 0.80, 2 );
            entry( leg, s == 0 ? "#rho method" : "Embedded jets", s == 0 ? colors[ 0 ] : Color_t( kGray + 2 ), 1 );
            entry( leg, s == 0 ? "Iterative method" : "Same cones before embedding", s == 0 ? colors[ 1 ] : Color_t( kGray + 2 ), s == 0 ? 1 : 3 );
            leg -> Draw();
            if ( s == 0 ) { PaperPlot::Label( pad, { k_systems[ s ], Form( "PYTHIA 8 jets in data, R = 0.%d", radius ) }, false, 0.93, 0.925, true ); }
            else { PaperPlot::Text( pad, 0.93, 0.925, k_systems[ s ], 33 ); }
        }
        PaperPlot::Save( panels, "plots/paper/paper_probe_ratio_" + tag + ".pdf" );
        return 0;
    }
}

int plot_paper_fine_v2( const std::string & indir = "in",
                        const std::string & what = "decomp,v2,window,skew,k4k3,sumet,probe",
                        const std::string & tag = "p4",
                        const std::string & syst_file = "calib/paper/rc_syst_totals_v3.txt",
                        const int step_window = 1,
                        const int step_skew = 1,
                        const int step_skew_sim = 2,
                        const int step_k4k3 = 5,
                        const int step_probe = 1,
                        const int radius = 4 )
{
    using namespace PaperFine2;
    gSystem -> Exec( "mkdir -p plots/paper" );
    int bad = 0;
    std::stringstream ss( what );
    for ( std::string w; std::getline( ss, w, ',' ); )
    {
        int rc = 0;
        if ( w == "decomp" ) { rc = Decomp( indir, syst_file, tag, radius, "rho" ) + Decomp( indir, syst_file, tag, radius, "sub1" ); }
        else if ( w == "v2" ) { rc = V2( indir, tag ); }
        else if ( w == "window" ) { rc = WindowK( indir, tag, step_window ); }
        else if ( w == "skew" ) { rc = Skew( indir, tag, radius, step_skew, step_skew_sim ); }
        else if ( w == "k4k3" ) { rc = K4k3( indir, tag, step_k4k3 ); }
        else if ( w == "sumet" ) { rc = SumEt( indir, syst_file, tag, radius ); }
        else if ( w == "probe" ) { rc = Probe( indir, tag, radius, step_probe ); }
        else { rc = 1; }
        std::cout << "plot_paper_fine_v2 - " << w << ( rc ? " FAILED" : " OK" ) << std::endl;
        bad += rc;
    }
    return bad ? 1 : 0;
}

#endif  // _PLOT_PAPER_FINE_V2_C_
