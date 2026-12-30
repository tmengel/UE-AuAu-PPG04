// PPG04GammaCum.C
// Gamma (x) Gauss description of the random-cone delta E_T distribution with all parameters fixed by the measured
// cumulants ( no fit to the shape ), from the merged output of the histogram pass ( centrality-corrected files ).
// Input:  merged histogram file with z60/h2_rc_<set>_r0X ( centrality in 1 % bins against delta E_T ).
//         prefix selects the cone set: "rc" (default) or "rcshuf" (towers shuffled within the event).
// Output: ROOT file with, per radius and class, the measured distribution, four model histograms and graphs of
//         the parameters; printed lines GAM ( parameters ) and GAMCHI ( agreement ).
// Model: delta E_T = g - k theta + n, g ~ Gamma( k, theta ), n ~ Gauss( 0, sigma_G ). Cumulants:
//   kappa_2 = k theta^2 + sigma_G^2, kappa_3 = 2 k theta^3, kappa_4 = 6 k theta^4, so
//   theta = kappa_4 / ( 3 kappa_3 ), k = 27 kappa_3^4 / ( 2 kappa_4^3 ), sigma_G^2 = kappa_2 - 1.5 kappa_3^2 / kappa_4.
//   sigma_G^2 >= 0 is the same statement as kappa_4 kappa_2 / kappa_3^2 >= 1.5.
// Inside a class the mean and the variance change with centrality. The model of a class is the sum over its 1 %
// bins, each with its measured mean and variance and with k and sigma_G^2 scaled by the variance of the bin
// ( theta common ); this keeps kappa_2 of each bin and kappa_3, kappa_4 of the class. kappa_4 is the average of
// m_4 - 3 m_2^2 over the 1 % bins, as in plot_rc_cumulants.C.
// Models written: 0 constrained Gamma (x) Gauss, 1 Gauss ( kappa_2 ), 2 single Gamma ( kappa_2, kappa_3 ),
// 3 Gamma (x) Gauss with k, theta, sigma_G and a shift fitted to the shape ( chi^2, -4 to +6 sigma ).
// Uncertainties: delta method from the moments up to the eighth; sample size = number of events.
// chi^2 uses the bin errors of the histogram; the cones of one event are not independent, so chi^2 / ndf is a
// relative measure between the models, not a probability.
#ifndef _PPG04GAMMACUM_C_
#define _PPG04GAMMACUM_C_

#include <Math/Functor.h>
#include <Math/Minimizer.h>
#include <Math/Factory.h>
#include <Math/ProbFuncMathCore.h>
#include <TFile.h>
#include <TGraphErrors.h>
#include <TH1D.h>
#include <TH2.h>

#include <cmath>
#include <iostream>
#include <string>
#include <vector>

namespace GammaCum
{
    struct Class
    {
        double n { 0 };  // events
        std::vector< double > w;     // share of each 1 % bin
        std::vector< double > mean;  // mean of each 1 % bin
        std::vector< double > var;   // variance of each 1 % bin
        double m2 { 0 };
        double m3 { 0 };
        double k4 { 0 };
        double cov[ 3 ][ 3 ] { { 0, 0, 0 }, { 0, 0, 0 }, { 0, 0, 0 } };  // of m2, m3, m4
    };

    struct Par
    {
        double theta { 0 };
        double k { 0 };
        double var_g { 0 };
        double shift { 0 };
    };

    inline Class Moments( TH2 * h2, const int first, const int last, const double cones_per_event )
    {
        Class c;
        double sumw = 0;
        double sumw2 = 0;
        double mu[ 9 ] = { 1, 0, 0, 0, 0, 0, 0, 0, 0 };
        double m2_sq = 0;
        const int ny = h2 -> GetNbinsY();
        for ( int bx = first; bx <= last; ++bx )
        {
            double w_bin = 0;
            double mean = 0;
            for ( int by = 1; by <= ny; ++by )
            {
                const double w = h2 -> GetBinContent( bx, by );
                const double e = h2 -> GetBinError( bx, by );
                w_bin += w;
                sumw2 += e * e;
                mean += w * h2 -> GetYaxis() -> GetBinCenter( by );
            }
            if ( w_bin <= 0 ) { continue; }
            mean /= w_bin;
            double m2_bin = 0;
            for ( int by = 1; by <= ny; ++by )
            {
                const double w = h2 -> GetBinContent( bx, by );
                if ( w == 0 ) { continue; }
                const double d = h2 -> GetYaxis() -> GetBinCenter( by ) - mean;
                double p = d;
                for ( int j = 2; j <= 8; ++j )
                {
                    p *= d;
                    mu[ j ] += w * p;
                }
                m2_bin += w * d * d;
            }
            m2_sq += m2_bin * m2_bin / w_bin;
            sumw += w_bin;
            c.w.push_back( w_bin );
            c.mean.push_back( mean );
            c.var.push_back( m2_bin / w_bin );
        }
        if ( sumw <= 0 || sumw2 <= 0 ) { return c; }
        for ( auto & w : c.w ) { w /= sumw; }
        for ( int j = 2; j <= 8; ++j ) { mu[ j ] /= sumw; }
        m2_sq /= sumw;
        c.n = sumw * sumw / sumw2 / cones_per_event;
        c.m2 = mu[ 2 ];
        c.m3 = mu[ 3 ];
        c.k4 = mu[ 4 ] - 3 * m2_sq;
        for ( int j = 2; j <= 4; ++j )
        {
            for ( int k = 2; k <= 4; ++k )
            {
                c.cov[ j - 2 ][ k - 2 ] = ( mu[ j + k ] - mu[ j ] * mu[ k ] + j * k * mu[ 2 ] * mu[ j - 1 ] * mu[ k - 1 ] - j * mu[ j - 1 ] * mu[ k + 1 ] -
                                            k * mu[ j + 1 ] * mu[ k - 1 ] ) /
                                          c.n;
            }
        }
        return c;
    }

    // q = 0 theta, 1 k, 2 sigma_G^2, 3 k theta, 4 kappa_4 kappa_2 / kappa_3^2
    inline double Quantity( const int q, const double m2, const double m3, const double k4 )
    {
        if ( q == 0 ) { return k4 / ( 3. * m3 ); }
        if ( q == 1 ) { return 27. * std::pow( m3, 4 ) / ( 2. * std::pow( k4, 3 ) ); }
        if ( q == 2 ) { return m2 - 1.5 * m3 * m3 / k4; }
        if ( q == 3 ) { return 9. * std::pow( m3, 3 ) / ( 2. * k4 * k4 ); }
        return k4 * m2 / ( m3 * m3 );
    }

    inline double Error( const int q, const Class & c )
    {
        // gradient with respect to m2, m3, m4 ( k4 = m4 - 3 m2^2 )
        const double x[ 3 ] = { c.m2, c.m3, c.k4 };
        double grad[ 3 ];
        for ( int j = 0; j < 3; ++j )
        {
            const double h = 1e-4 * std::abs( x[ j ] ) + 1e-12;
            double up[ 3 ] = { x[ 0 ], x[ 1 ], x[ 2 ] };
            double dn[ 3 ] = { x[ 0 ], x[ 1 ], x[ 2 ] };
            up[ j ] += h;
            dn[ j ] -= h;
            grad[ j ] = ( Quantity( q, up[ 0 ], up[ 1 ], up[ 2 ] ) - Quantity( q, dn[ 0 ], dn[ 1 ], dn[ 2 ] ) ) / ( 2 * h );
        }
        grad[ 0 ] += -6. * c.m2 * grad[ 2 ];  // d k4 / d m2
        double var = 0;
        for ( int j = 0; j < 3; ++j )
        {
            for ( int k = 0; k < 3; ++k ) { var += grad[ j ] * grad[ k ] * c.cov[ j ][ k ]; }
        }
        return std::sqrt( std::max( 0., var ) );
    }

    // adds weight * ( Gamma( k, theta ) - k theta + mean ) (x) Gauss( var_g ) to the bin probabilities p
    inline void AddComponent( std::vector< double > & p, const double xmin, const double bw, const double weight, const double mean, const double k,
                              const double theta, const double var_g )
    {
        const int nb = p.size();
        const double sg = var_g > 0 ? std::sqrt( var_g ) : 0.;
        const double h = 0.5 * bw;
        const bool has_gamma = k > 0 && theta > 0;
        const int nj = has_gamma ? static_cast< int >( ( k * theta + 14. * std::sqrt( k ) * theta + 25. * theta ) / h ) + 1 : 1;
        double cdf_lo = 0;
        for ( int j = 0; j < nj; ++j )
        {
            double pg = 1;
            double center = mean;
            if ( has_gamma )
            {
                const double cdf_hi = ROOT::Math::gamma_cdf( ( j + 1 ) * h, k, theta );
                pg = cdf_hi - cdf_lo;
                cdf_lo = cdf_hi;
                center = ( j + 0.5 ) * h - k * theta + mean;
            }
            if ( pg < 1e-15 ) { continue; }
            if ( sg <= 0 )
            {
                const int i = static_cast< int >( std::floor( ( center - xmin ) / bw ) );
                if ( i >= 0 && i < nb ) { p[ i ] += weight * pg; }
                continue;
            }
            const int i_lo = std::max( 0, static_cast< int >( std::floor( ( center - 7. * sg - xmin ) / bw ) ) );
            const int i_hi = std::min( nb - 1, static_cast< int >( std::floor( ( center + 7. * sg - xmin ) / bw ) ) );
            double g_lo = ROOT::Math::normal_cdf( xmin + i_lo * bw - center, sg );
            for ( int i = i_lo; i <= i_hi; ++i )
            {
                const double g_hi = ROOT::Math::normal_cdf( xmin + ( i + 1 ) * bw - center, sg );
                p[ i ] += weight * pg * ( g_hi - g_lo );
                g_lo = g_hi;
            }
        }
    }

    // class model: sum over the 1 % bins, k and sigma_G^2 scaled with the variance of the bin
    inline std::vector< double > Model( const Class & c, const Par & par, const double xmin, const double bw, const int nb )
    {
        std::vector< double > p( nb, 0. );
        for ( size_t b = 0; b < c.w.size(); ++b )
        {
            const double scale = c.var[ b ] / c.m2;
            AddComponent( p, xmin, bw, c.w[ b ], c.mean[ b ] + par.shift, par.k * scale, par.theta, par.var_g * scale );
        }
        return p;
    }

    inline double Chi2( TH1D * h, const std::vector< double > & p, const double total, const double lo, const double hi, int & ndf )
    {
        double chi2 = 0;
        ndf = 0;
        for ( int i = 1; i <= h -> GetNbinsX(); ++i )
        {
            const double x = h -> GetBinCenter( i );
            if ( x < lo || x > hi ) { continue; }
            const double e = h -> GetBinError( i );
            const double d = h -> GetBinContent( i );
            if ( e <= 0 || d * d < 25. * e * e ) { continue; }  // at least 25 effective entries
            const double r = ( d - total * p[ i - 1 ] ) / e;
            chi2 += r * r;
            ++ndf;
        }
        return chi2;
    }

    inline double TailRatio( TH1D * h, const std::vector< double > & p, const double total, const double lo, const double hi )
    {
        double d = 0;
        double m = 0;
        for ( int i = 1; i <= h -> GetNbinsX(); ++i )
        {
            const double x = h -> GetBinCenter( i );
            if ( x < lo || x >= hi ) { continue; }
            d += h -> GetBinContent( i );
            m += total * p[ i - 1 ];
        }
        return m > 0 ? d / m : 0.;
    }
}  // namespace GammaCum

int PPG04GammaCum( const std::string & infile = "ppg04hists_data.root",
                   const std::string & outfile = "ppg04gammacum.root",
                   const std::string & tag = "auau_data",
                   const std::string & set = "rho",
                   const int cent_step = 10,
                   const int cent_max = 80,
                   const double cones_per_event = 10.,
                   const bool do_fit = true,
                   const std::string & prefix = "rc" )
{
    auto * f = TFile::Open( infile.c_str() );
    if ( !f || f -> IsZombie() )
    {
        std::cout << "PPG04GammaCum - cannot open " << infile << std::endl;
        return 1;
    }
    auto * dir = dynamic_cast< TDirectory * >( f -> Get( "z60" ) );
    if ( !dir )
    {
        std::cout << "PPG04GammaCum - no directory z60" << std::endl;
        return 1;
    }
    auto * fout = TFile::Open( outfile.c_str(), "RECREATE" );
    const char * model_name[ 4 ] = { "cum", "gauss", "gamma", "fit" };
    for ( const int radius : { 2, 4, 6 } )
    {
        const std::string rname = Form( "r%02d", radius );
        auto * h2 = dynamic_cast< TH2 * >( dir -> Get( Form( "h2_%s_%s_%s", prefix.c_str(), set.c_str(), rname.c_str() ) ) );
        auto * h2raw = dynamic_cast< TH2 * >( dir -> Get( Form( "h2_rc_raw_%s", rname.c_str() ) ) );
        if ( !h2 ) { continue; }
        TGraphErrors * g[ 6 ];
        const char * gname[ 6 ] = { "theta", "k", "sigg", "ktheta", "ratio", "rawmean" };
        for ( int q = 0; q < 6; ++q )
        {
            g[ q ] = new TGraphErrors();
            g[ q ] -> SetName( Form( "g_%s_%s", gname[ q ], rname.c_str() ) );
        }
        const double xmin = h2 -> GetYaxis() -> GetXmin();
        const double bw = h2 -> GetYaxis() -> GetBinWidth( 1 );
        const int nb = h2 -> GetNbinsY();
        for ( int c0 = 0; c0 < cent_max; c0 += cent_step )
        {
            const auto c = GammaCum::Moments( h2, c0 + 1, c0 + cent_step, cones_per_event );
            if ( c.n <= 0 || c.m3 <= 0 ) { continue; }
            const double sigma = std::sqrt( c.m2 );
            double val[ 5 ];
            double err[ 5 ];
            for ( int q = 0; q < 5; ++q )
            {
                val[ q ] = GammaCum::Quantity( q, c.m2, c.m3, c.k4 );
                err[ q ] = GammaCum::Error( q, c );
            }
            const double sig_g = val[ 2 ] > 0 ? std::sqrt( val[ 2 ] ) : -std::sqrt( -val[ 2 ] );
            const double sig_g_err = std::abs( sig_g ) > 0 ? 0.5 * err[ 2 ] / std::abs( sig_g ) : 0.;
            double raw_mean = 0;
            if ( h2raw )
            {
                auto * hr = h2raw -> ProjectionY( "hr_tmp", c0 + 1, c0 + cent_step );
                raw_mean = hr -> GetMean();
                delete hr;
            }
            const double xc = c0 + 0.5 * cent_step;
            const double gval[ 6 ] = { val[ 0 ], val[ 1 ], sig_g, val[ 3 ], val[ 4 ], raw_mean };
            const double gerr[ 6 ] = { err[ 0 ], err[ 1 ], sig_g_err, err[ 3 ], err[ 4 ], 0. };
            for ( int q = 0; q < 6; ++q )
            {
                const int i = g[ q ] -> GetN();
                g[ q ] -> SetPoint( i, xc, gval[ q ] );
                g[ q ] -> SetPointError( i, 0., gerr[ q ] );
            }
            std::cout << "GAM " << tag << " " << set << " " << rname << " " << c0 << "-" << c0 + cent_step << " events " << c.n << " sigma " << sigma
                      << " k2 " << c.m2 << " k3 " << c.m3 << " k4 " << c.k4 << " theta " << val[ 0 ] << " +- " << err[ 0 ] << " k " << val[ 1 ] << " +- "
                      << err[ 1 ] << " sigG " << sig_g << " +- " << sig_g_err << " ktheta " << val[ 3 ] << " +- " << err[ 3 ] << " k4k2/k3^2 " << val[ 4 ]
                      << " +- " << err[ 4 ] << " rawmean " << raw_mean << std::endl;

            // measured distribution of the class
            auto * hd = h2 -> ProjectionY( Form( "h_data_%s_c%d", rname.c_str(), c0 ), c0 + 1, c0 + cent_step, "e" );
            hd -> SetDirectory( fout );
            const double total = hd -> Integral();
            GammaCum::Par par[ 4 ];
            par[ 0 ].theta = val[ 0 ];
            par[ 0 ].k = val[ 1 ];
            par[ 0 ].var_g = std::max( 0., val[ 2 ] );
            if ( val[ 2 ] < 0 )
            {
                // no room for a Gaussian term: Gamma from kappa_2 and kappa_4 / kappa_3
                par[ 0 ].k = c.m2 / ( val[ 0 ] * val[ 0 ] );
            }
            par[ 1 ].var_g = c.m2;
            par[ 2 ].theta = 0.5 * c.m3 / c.m2;
            par[ 2 ].k = c.m2 / ( par[ 2 ].theta * par[ 2 ].theta );
            par[ 3 ] = par[ 0 ];
            if ( par[ 3 ].var_g <= 0 ) { par[ 3 ].var_g = 0.2 * c.m2; }
            const double fit_lo = -4. * sigma;
            const double fit_hi = 6. * sigma;
            if ( do_fit )
            {
                auto * min = ROOT::Math::Factory::CreateMinimizer( "Minuit2", "Migrad" );
                auto fcn = [ & ]( const double * x )
                {
                    GammaCum::Par t;
                    t.theta = x[ 0 ];
                    t.k = x[ 1 ];
                    t.var_g = x[ 2 ] * x[ 2 ];
                    t.shift = x[ 3 ];
                    int ndf = 0;
                    return GammaCum::Chi2( hd, GammaCum::Model( c, t, xmin, bw, nb ), total, fit_lo, fit_hi, ndf );
                };
                ROOT::Math::Functor functor( fcn, 4 );
                min -> SetFunction( functor );
                min -> SetLimitedVariable( 0, "theta", par[ 3 ].theta, 0.05 * par[ 3 ].theta, 0.02, 20. );
                min -> SetLimitedVariable( 1, "k", par[ 3 ].k, 0.05 * par[ 3 ].k, 0.01, 2000. );
                min -> SetLimitedVariable( 2, "sigg", std::sqrt( par[ 3 ].var_g ), 0.05 * sigma, 0., 3. * sigma );
                min -> SetVariable( 3, "shift", 0., 0.01 * sigma );
                min -> SetMaxFunctionCalls( 400 );
                min -> SetTolerance( 1. );
                min -> SetPrintLevel( 0 );
                min -> Minimize();
                const double * x = min -> X();
                par[ 3 ].theta = x[ 0 ];
                par[ 3 ].k = x[ 1 ];
                par[ 3 ].var_g = x[ 2 ] * x[ 2 ];
                par[ 3 ].shift = x[ 3 ];
                delete min;
            }
            for ( int m = 0; m < 4; ++m )
            {
                if ( m == 3 && !do_fit ) { continue; }
                const auto p = GammaCum::Model( c, par[ m ], xmin, bw, nb );
                auto * hm = new TH1D( Form( "h_%s_%s_c%d", model_name[ m ], rname.c_str(), c0 ), "", nb, xmin, xmin + nb * bw );
                for ( int i = 0; i < nb; ++i ) { hm -> SetBinContent( i + 1, total * p[ i ] ); }
                hm -> SetDirectory( fout );
                int ndf_core = 0;
                int ndf_all = 0;
                const double chi2_core = GammaCum::Chi2( hd, p, total, -2. * sigma, 2. * sigma, ndf_core );
                const double chi2_all = GammaCum::Chi2( hd, p, total, -1e9, 1e9, ndf_all );
                std::cout << "GAMCHI " << tag << " " << set << " " << rname << " " << c0 << "-" << c0 + cent_step << " " << model_name[ m ] << " theta "
                          << par[ m ].theta << " k " << par[ m ].k << " sigG " << std::sqrt( par[ m ].var_g ) << " shift " << par[ m ].shift
                          << " chi2core " << chi2_core << " / " << ndf_core << " chi2all " << chi2_all << " / " << ndf_all << " tail[-4,-3] "
                          << GammaCum::TailRatio( hd, p, total, -4. * sigma, -3. * sigma ) << " [3,4] "
                          << GammaCum::TailRatio( hd, p, total, 3. * sigma, 4. * sigma ) << " [4,5] "
                          << GammaCum::TailRatio( hd, p, total, 4. * sigma, 5. * sigma ) << " [5,7] "
                          << GammaCum::TailRatio( hd, p, total, 5. * sigma, 7. * sigma ) << std::endl;
            }
        }
        fout -> cd();
        for ( int q = 0; q < 6; ++q ) { g[ q ] -> Write(); }
    }
    fout -> Write();
    fout -> Close();
    std::cout << "Wrote " << outfile << std::endl;
    return 0;
}

#endif
