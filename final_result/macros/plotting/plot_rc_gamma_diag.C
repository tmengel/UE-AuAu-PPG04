// plot_rc_gamma_diag.C -- why a single Gamma function fails for the random-cone delta E_T distribution
// ( 2026-12-29 ). Input: merged output of macros/analysis/PPG04Hists_v2.C ( data ).
// A Gamma function is the distribution of a sum of independent exponential-like sources of one scale theta.
// It fixes kappa_4 kappa_2 / kappa_3^2 = gamma_2 / gamma_1^2 = 1.5 for any number of sources, and this ratio
// does not depend on the number of independent sources of any other shape either ( all cumulants scale with
// N ), so it isolates the shape ingredients one by one:
//   1. Gamma                                   1.5
//   2. Gamma + Gaussian term s                 1.5 V / ( V - s^2 ), s from the variance decomposition
//                                              sigma^2 = s^2 + kappa <E_T^raw> ( plot_rc_var_mu.C )
//   3. shuffled-tower cones                    measured: independent towers with the real single-tower
//                                              distribution ( not exponential ) and the real subtraction
//   4. cones, 1 % centrality bins              measured: adds tower-tower correlation ( correlated sources )
//   5. cones, 10 % class pooled                measured: adds the change of the width inside the class
// Fits ( binned likelihood on counts, bins with at least 20 cones; chi2 from the same bins ), in the 10 %
// class and in one 1 % bin of it:
//   G    single Gamma                                           ( 3 shape parameters with the mean )
//   GS   Gamma x Gauss, s fixed from the variance decomposition ( same number of free parameters as G )
//   GF   Gamma x Gauss, s free                                  ( the empirical form of plot_rc_dist_v2.C )
//   G2   two Gamma functions x Gauss, s fixed: a soft and a hard independent component. Evaluated by
//        inverting the characteristic function
//        phi( t ) = exp( -s^2 t^2 / 2 ) prod_j ( 1 - i theta_j t )^( -p_j ) exp( -i t p_j theta_j ),
//        which the Gaussian factor cuts off at t = 8 / s.
// Nothing is tuned: s is an input, every other number is measured or fitted.
// Output: plots/rc/rc_gamma_diag_<tag>_r0X.pdf ( the ratio against centrality ), lines CUMR and GFIT.
#ifndef _PLOT_RC_GAMMA_DIAG_C_
#define _PLOT_RC_GAMMA_DIAG_C_

#include "plot_rc_dist_v2.C"

#include <TGraph.h>
#include <TLine.h>
#include <TMath.h>

#include <complex>

namespace GammaDiag
{
    struct Cum
    {
        double n { 0 };
        double k2 { 0 };
        double k3 { 0 };
        double k4 { 0 };
        double ratio() const { return k3 != 0 ? k4 * k2 / ( k3 * k3 ) : 0; }
    };

    // cumulants of the y distribution of h2 over x bins first ... last
    // pooled: moments about the mean of the whole range; else about the mean of each x bin, averaged
    inline Cum Cumulants( TH2 * h2, const int first, const int last, const bool pooled )
    {
        Cum c;
        const int ny = h2 -> GetNbinsY();
        auto moments = [ & ]( const int b1, const int b2, double & n, double & m2, double & m3, double & m4 )
        {
            double sw = 0;
            double sx = 0;
            for ( int bx = b1; bx <= b2; ++bx )
            {
                for ( int by = 1; by <= ny; ++by )
                {
                    const double w = h2 -> GetBinContent( bx, by );
                    sw += w;
                    sx += w * h2 -> GetYaxis() -> GetBinCenter( by );
                }
            }
            n = sw;
            m2 = m3 = m4 = 0;
            if ( sw <= 0 ) { return; }
            const double mean = sx / sw;
            for ( int bx = b1; bx <= b2; ++bx )
            {
                for ( int by = 1; by <= ny; ++by )
                {
                    const double w = h2 -> GetBinContent( bx, by );
                    if ( w == 0 ) { continue; }
                    const double d = h2 -> GetYaxis() -> GetBinCenter( by ) - mean;
                    m2 += w * d * d;
                    m3 += w * d * d * d;
                    m4 += w * d * d * d * d;
                }
            }
            m2 /= sw;
            m3 /= sw;
            m4 /= sw;
        };
        if ( pooled )
        {
            double m2, m3, m4;
            moments( first, last, c.n, m2, m3, m4 );
            c.k2 = m2;
            c.k3 = m3;
            c.k4 = m4 - 3 * m2 * m2;
            return c;
        }
        for ( int bx = first; bx <= last; ++bx )
        {
            double n, m2, m3, m4;
            moments( bx, bx, n, m2, m3, m4 );
            c.n += n;
            c.k2 += n * m2;
            c.k3 += n * m3;
            c.k4 += n * ( m4 - 3 * m2 * m2 );
        }
        if ( c.n > 0 )
        {
            c.k2 /= c.n;
            c.k3 /= c.n;
            c.k4 /= c.n;
        }
        return c;
    }

    // two Gamma functions folded with a Gaussian, zero mean + par 5
    // par: 0 norm, 1 p1, 2 theta1, 3 p2, 4 theta2, 5 mean, 6 s, 7 table low edge, 8 table high edge
    inline double TwoGamma( double * x, double * par )
    {
        static double last[ 9 ] = { -1, -1, -1, -1, -1, -1, -1, -1, -1 };
        static std::vector< double > table;
        const double lo = par[ 7 ];
        const double hi = par[ 8 ];
        const double step = 0.1;
        const int nx = static_cast< int >( ( hi - lo ) / step ) + 2;
        bool same = static_cast< int >( table.size() ) == nx;
        for ( int i = 1; i < 9 && same; ++i ) { same = ( last[ i ] == par[ i ] ); }
        if ( !same )
        {
            for ( int i = 0; i < 9; ++i ) { last[ i ] = par[ i ]; }
            table.assign( nx, 0.0 );
            const double s = par[ 6 ];
            const double t_max = 8.0 / s;
            const double dt = std::min( 0.01, 0.5 / ( hi - lo ) );
            const int nt = static_cast< int >( t_max / dt );
            std::vector< double > re( nt );
            std::vector< double > im( nt );
            for ( int k = 0; k < nt; ++k )
            {
                const double t = ( k + 0.5 ) * dt;
                double log_mod = -0.5 * s * s * t * t;
                double phase = 0;
                for ( int j = 0; j < 2; ++j )
                {
                    const double p = par[ 1 + 2 * j ];
                    const double th = par[ 2 + 2 * j ];
                    log_mod += -0.5 * p * std::log( 1 + th * th * t * t );
                    phase += p * std::atan( th * t ) - t * p * th;
                }
                re[ k ] = std::exp( log_mod ) * std::cos( phase );
                im[ k ] = std::exp( log_mod ) * std::sin( phase );
            }
            for ( int i = 0; i < nx; ++i )
            {
                const double u = lo + i * step - par[ 5 ];
                double sum = 0;
                for ( int k = 0; k < nt; ++k )
                {
                    const double t = ( k + 0.5 ) * dt;
                    sum += re[ k ] * std::cos( t * u ) + im[ k ] * std::sin( t * u );
                }
                table[ i ] = std::max( 0.0, sum * dt / TMath::Pi() );
            }
        }
        const double pos = ( x[ 0 ] - lo ) / step;
        const int i = static_cast< int >( pos );
        if ( i < 0 || i + 1 >= nx ) { return 0.0; }
        const double frac = pos - i;
        return par[ 0 ] * ( ( 1 - frac ) * table[ i ] + frac * table[ i + 1 ] );
    }

    inline double Chi2Counts( const TH1 * h, TF1 * f, const double lo, const double hi, int & nbins )
    {
        double chi2 = 0;
        nbins = 0;
        for ( int i = 1; i <= h -> GetNbinsX(); ++i )
        {
            const double x = h -> GetBinCenter( i );
            if ( x < lo || x > hi || h -> GetBinContent( i ) <= 0 ) { continue; }
            const double d = ( h -> GetBinContent( i ) - f -> Eval( x ) ) / h -> GetBinError( i );
            chi2 += d * d;
            ++nbins;
        }
        return chi2;
    }

    // the four fits of one distribution ( counts ); prints one GFIT line
    inline void Fits( TH1 * h, const double s_fix, const std::string & label, const bool two_gamma )
    {
        const double n = h -> Integral();
        if ( n < 1000 ) { return; }
        const double mean = h -> GetMean();
        const double sigma = h -> GetStdDev();
        double lo = mean;
        double hi = mean;
        for ( int j = 1; j <= h -> GetNbinsX(); ++j )
        {
            if ( h -> GetBinContent( j ) < 20 ) { continue; }
            lo = std::min( lo, h -> GetBinLowEdge( j ) );
            hi = std::max( hi, h -> GetBinLowEdge( j + 1 ) );
        }
        const double width = h -> GetBinWidth( 1 );
        int nb = 0;
        // G
        TF1 fit_g( "f_g", RcDist::GammaGauss, lo, hi, 5 );
        fit_g.SetParameters( n * width, 20, std::sqrt( 20. ) / sigma, mean, 0 );
        fit_g.FixParameter( 4, 0 );
        fit_g.SetParLimits( 1, 0.5, 5000 );
        h -> Fit( &fit_g, "RQNL" );
        const double chi2_g = Chi2Counts( h, &fit_g, lo, hi, nb );
        // GS
        const double s_use = std::min( s_fix, 0.98 * sigma );
        const double var_gamma = sigma * sigma - s_use * s_use;
        TF1 fit_s( "f_gs", RcDist::GammaGauss, lo, hi, 5 );
        fit_s.SetParameters( n * width, 20, std::sqrt( 20. / var_gamma ), mean, s_use );
        fit_s.FixParameter( 4, s_use );
        fit_s.SetParLimits( 1, 0.3, 5000 );
        h -> Fit( &fit_s, "RQNL" );
        const double chi2_s = Chi2Counts( h, &fit_s, lo, hi, nb );
        // GF
        TF1 fit_f( "f_gf", RcDist::GammaGauss, lo, hi, 5 );
        fit_f.SetParameters( n * width, 10, std::sqrt( 20. ) / sigma, mean, sigma / std::sqrt( 2. ) );
        fit_f.SetParLimits( 1, 0.3, 5000 );
        fit_f.SetParLimits( 4, 0.0, 2 * sigma );
        h -> Fit( &fit_f, "RQNL" );
        const double chi2_f = Chi2Counts( h, &fit_f, lo, hi, nb );
        const double p_f = fit_f.GetParameter( 1 );
        const double th_f = 1.0 / fit_f.GetParameter( 2 );
        const double s_f = fit_f.GetParameter( 4 );
        std::cout << Form( "GFIT %s  n %.0f  sigma %.3f  s_fix %.3f | G p %.1f theta %.3f chi2 %.0f / %d | GS p %.1f theta %.3f chi2 %.0f / %d"
                           " | GF p %.2f theta %.3f s %.3f chi2 %.0f / %d",
                           label.c_str(), n, sigma, s_use,
                           fit_g.GetParameter( 1 ), 1.0 / fit_g.GetParameter( 2 ), chi2_g, nb - 3,
                           fit_s.GetParameter( 1 ), 1.0 / fit_s.GetParameter( 2 ), chi2_s, nb - 3,
                           p_f, th_f, s_f, chi2_f, nb - 4 );
        if ( two_gamma )
        {
            // G2: start from GF, the soft component takes the Gaussian variance beyond s_fix
            const double th1 = 0.5;
            const double soft_var = std::max( 0.2 * sigma * sigma, s_f * s_f - s_use * s_use );
            TF1 fit_2( "f_g2", TwoGamma, lo, hi, 9 );
            fit_2.SetParameters( n * width, soft_var / ( th1 * th1 ), th1, p_f, th_f, mean, s_use, lo - 1.0, hi + 1.0 );
            fit_2.FixParameter( 6, s_use );
            fit_2.FixParameter( 7, lo - 1.0 );
            fit_2.FixParameter( 8, hi + 1.0 );
            fit_2.SetParLimits( 1, 0.1, 5000 );
            fit_2.SetParLimits( 2, 0.02, 20 );
            fit_2.SetParLimits( 3, 0.05, 5000 );
            fit_2.SetParLimits( 4, 0.02, 50 );
            h -> Fit( &fit_2, "RQNL" );
            const double chi2_2 = Chi2Counts( h, &fit_2, lo, hi, nb );
            const double p1 = fit_2.GetParameter( 1 );
            const double t1 = fit_2.GetParameter( 2 );
            const double p2 = fit_2.GetParameter( 3 );
            const double t2 = fit_2.GetParameter( 4 );
            std::cout << Form( " | G2 soft p %.2f theta %.3f  hard p %.2f theta %.3f  mean sum %.2f  chi2 %.0f / %d",
                               p1, t1, p2, t2, p1 * t1 + p2 * t2, chi2_2, nb - 5 );
        }
        std::cout << std::endl;
    }
}

int plot_rc_gamma_diag( const std::string & infile = "ppg04hists.root",
                        const std::string & tag = "auau_data",
                        const std::string & system = "Au+Au #sqrt{s_{NN}} = 200 GeV",
                        const std::string & set = "rho",
                        const int radius = 4,
                        const double s_fix = 0.884,
                        const bool do_fits = true,
                        const bool two_gamma = true,
                        const std::string & zclass = "z60" )
{
    PlotUtils::SetStyle();
    auto * f = TFile::Open( infile.c_str() );
    if ( !f || f -> IsZombie() )
    {
        std::cout << "plot_rc_gamma_diag - cannot open " << infile << std::endl;
        return 1;
    }
    const std::string r = Form( "r%02d", radius );
    auto * h2 = dynamic_cast< TH2 * >( f -> Get( ( zclass + "/h2_rc_" + set + "_" + r ).c_str() ) );
    auto * h2_shuf = dynamic_cast< TH2 * >( f -> Get( ( zclass + "/h2_rcshuf_" + set + "_" + r ).c_str() ) );
    if ( !h2 || !h2_shuf )
    {
        std::cout << "plot_rc_gamma_diag - missing histograms for " << set << " " << r << std::endl;
        return 1;
    }
    const std::string label = tag + " " + set + " " + r;

    auto * g_gamma_s = new TGraph();
    auto * g_shuf = new TGraph();
    auto * g_bin = new TGraph();
    auto * g_pool = new TGraph();
    for ( int c = 0; c < 80; c += 10 )
    {
        const auto cum_bin = GammaDiag::Cumulants( h2, c + 1, c + 10, false );
        const auto cum_pool = GammaDiag::Cumulants( h2, c + 1, c + 10, true );
        const auto cum_shuf = GammaDiag::Cumulants( h2_shuf, c + 1, c + 10, false );
        const double with_s = 1.5 * cum_bin.k2 / std::max( 1e-9, cum_bin.k2 - s_fix * s_fix );
        const double x = c + 5;
        g_gamma_s -> SetPoint( g_gamma_s -> GetN(), x, with_s );
        g_shuf -> SetPoint( g_shuf -> GetN(), x, cum_shuf.ratio() );
        g_bin -> SetPoint( g_bin -> GetN(), x, cum_bin.ratio() );
        g_pool -> SetPoint( g_pool -> GetN(), x, cum_pool.ratio() );
        std::cout << Form( "CUMR %s %d-%d%%  k2 %.4f k3 %.4f k4 %.4f | ratio: gamma 1.500  gamma+gauss %.3f  shuffled %.3f  cones 1%% %.3f"
                           "  cones pooled %.3f | k3/k2 %.3f ( shuffled %.3f )  k4/k3 %.3f ( shuffled %.3f )  gamma_1 %.3f ( shuffled %.3f )",
                           label.c_str(), c, c + 10, cum_bin.k2, cum_bin.k3, cum_bin.k4, with_s, cum_shuf.ratio(), cum_bin.ratio(),
                           cum_pool.ratio(), cum_bin.k3 / cum_bin.k2, cum_shuf.k3 / cum_shuf.k2, cum_bin.k4 / cum_bin.k3,
                           cum_shuf.k4 / cum_shuf.k3, cum_bin.k3 / std::pow( cum_bin.k2, 1.5 ),
                           cum_shuf.k3 / std::pow( cum_shuf.k2, 1.5 ) ) << std::endl;
    }

    auto * c_diag = new TCanvas( "c_rc_gamma_diag", "", 500, 500 );
    const double y_top = 2.3 * TMath::MaxElement( g_bin -> GetN(), g_bin -> GetY() );
    auto * frame = c_diag -> DrawFrame( 0, 0, 80, y_top );
    frame -> SetTitle( ";Centrality [%];#kappa_{4} #kappa_{2} / #kappa_{3}^{2}" );
    auto * line = new TLine( 0, 1.5, 80, 1.5 );
    line -> SetLineColor( kGray + 2 );
    line -> SetLineStyle( 7 );
    line -> SetLineWidth( 2 );
    line -> Draw();
    g_gamma_s -> SetLineColor( PlotUtils::Color( 1 ) );
    g_gamma_s -> SetLineWidth( 2 );
    g_gamma_s -> Draw( "L SAME" );
    g_shuf -> SetMarkerStyle( 24 );
    g_shuf -> SetMarkerColor( PlotUtils::Color( 2 ) );
    g_shuf -> SetLineColor( PlotUtils::Color( 2 ) );
    g_shuf -> Draw( "P SAME" );
    g_pool -> SetMarkerStyle( 25 );
    g_pool -> SetMarkerColor( PlotUtils::Color( 3 ) );
    g_pool -> SetLineColor( PlotUtils::Color( 3 ) );
    g_pool -> Draw( "P SAME" );
    g_bin -> SetMarkerStyle( 20 );
    g_bin -> SetMarkerColor( kBlack );
    g_bin -> Draw( "P SAME" );
    auto * leg = PlotUtils::MakeLegend( 0.19, 0.51, 0.93, 0.72, 0.032 );
    leg -> AddEntry( g_bin, "Random cones, 1 % centrality bins", "p" );
    leg -> AddEntry( g_pool, "Random cones, 10 % class pooled", "p" );
    leg -> AddEntry( g_shuf, "Shuffled towers", "p" );
    leg -> AddEntry( g_gamma_s, "#Gamma #otimes Gauss, s fixed", "l" );
    leg -> AddEntry( line, "#Gamma function", "l" );
    leg -> Draw();
    PlotUtils::DrawLabel( PlotUtils::kInternal, { system, Form( "Random cones R = 0.%d, %s", radius,
                          set == "rho" ? "#rho subtraction" : "iterative subtraction" ) } );
    c_diag -> RedrawAxis();
    gSystem -> Exec( "mkdir -p plots/rc" );
    PlotUtils::Save( c_diag, Form( "plots/rc/rc_gamma_diag_%s_%s_%s.pdf", tag.c_str(), set.c_str(), r.c_str() ) );

    if ( do_fits )
    {
        const std::vector< int > classes = { 0, 20, 40, 60 };
        const int rebin = 4;
        for ( const int c : classes )
        {
            auto * h_class = h2 -> ProjectionY( Form( "h_class_%d", c ), c + 1, c + 10 );
            h_class -> Rebin( rebin );
            h_class -> Sumw2();
            GammaDiag::Fits( h_class, s_fix, Form( "%s %d-%d%%", label.c_str(), c, c + 10 ), two_gamma );
            auto * h_bin = h2 -> ProjectionY( Form( "h_bin_%d", c ), c + 6, c + 6 );
            h_bin -> Rebin( rebin );
            h_bin -> Sumw2();
            GammaDiag::Fits( h_bin, s_fix, Form( "%s %d-%d%%", label.c_str(), c + 5, c + 6 ), two_gamma );
        }
    }
    return 0;
}

#endif  // _PLOT_RC_GAMMA_DIAG_C_
