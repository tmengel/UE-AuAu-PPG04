#ifndef _PPG04SHOWERKAPPAFIT_C_
#define _PPG04SHOWERKAPPAFIT_C_

// PPG04ShowerKappaFit.C -- slope kappa of Var( delta ) against the mean raw cone energy, per level of
// PPG04ShowerKappa.C ( pt, dep, pos, tow ) and per R, 2026-12-29.
// Input:  merged output of PPG04ShowerKappa.C ( profiles against b ).
// Output: text rows
//   SKSCALE  layer scales c_L and the mean response they give
//   SKIND    independent-particle expectation <e^2>/<e> at particle level and sum c c <d d> / sum c <d> with deposits
//   SKFIT    per level and R: slope and intercept of Var( delta ) against <cone> over the b bins, ratio to level pt
// The layer scales are fixed from first moments only: c_L = f_L x sum e_T / sum tower light yield, with f_L the
// mean reconstructed layer E_T per truth sum E_T ( PPG04Response.C: 0.6875 / 0.0476 / 0.1433 ). Nothing is tuned
// to a variance. The fit is a straight line, least squares weighted with the number of cones per b bin, over the
// b bins with a mean particle-level cone energy below max_cone ( the data fit uses the low cone energies ).

#include <TFile.h>
#include <TH1D.h>
#include <TProfile.h>

#include <cmath>
#include <iostream>
#include <string>

int PPG04ShowerKappaFit( const std::string & infile = "shower.root",
                         const std::string & tag    = "auau",
                         double max_cone            = 1e9,
                         double f_em                = 0.6875,
                         double f_ih                = 0.0476,
                         double f_oh                = 0.1433 )
{
    auto * f = TFile::Open( infile.c_str() );
    if ( !f || f -> IsZombie() ) { return 1; }
    const int k_nl = 3;
    const char * const k_lvl[ 4 ] = { "pt", "dep", "pos", "tow" };
    const int k_radius[ 3 ] = { 2, 4, 6 };
    const double frac[ k_nl ] = { f_em, f_ih, f_oh };

    auto * h_se = dynamic_cast< TH1D * >( f -> Get( "h_se" ) );
    auto * h_se2 = dynamic_cast< TH1D * >( f -> Get( "h_se2" ) );
    auto * h_events = dynamic_cast< TH1D * >( f -> Get( "h_events" ) );
    if ( !h_se || !h_se2 || !h_events ) { return 1; }
    const double se = h_se -> Integral();
    double c[ k_nl ];
    double sd[ k_nl ];
    for ( int a = 0; a < k_nl; ++a )
    {
        auto * h_tow = dynamic_cast< TH1D * >( f -> Get( Form( "h_tow_%d", a ) ) );
        auto * h_sd = dynamic_cast< TH1D * >( f -> Get( Form( "h_sd_%d", a ) ) );
        auto * h_lost = dynamic_cast< TH1D * >( f -> Get( Form( "h_lost_%d", a ) ) );
        c[ a ] = frac[ a ] * se / h_tow -> Integral();
        sd[ a ] = h_sd -> Integral();
        std::cout << "SKSCALE " << tag << " layer " << a << " c " << c[ a ] << " primaries-in-acceptance deposit x c / sum e_T "
                  << c[ a ] * sd[ a ] / se << " of-no-primary fraction " << h_lost -> Integral() / h_tow -> Integral() << std::endl;
    }
    double num = 0;
    double den = 0;
    for ( int a = 0; a < k_nl; ++a )
    {
        den += c[ a ] * sd[ a ];
        for ( int d = a; d < k_nl; ++d )
        {
            auto * h = dynamic_cast< TH1D * >( f -> Get( Form( "h_sdd_%d%d", a, d ) ) );
            num += ( a == d ? 1. : 2. ) * c[ a ] * c[ d ] * h -> Integral();
        }
    }
    const double k_pt = h_se2 -> Integral() / se;
    std::cout << "SKIND " << tag << " events " << h_events -> Integral() << " particle <e^2>/<e> " << k_pt << " deposit sum cc<dd>/sum c<d> "
              << num / den << " ratio " << num / den / k_pt << " response of primaries in acceptance " << den / se << std::endl;

    for ( int r = 0; r < 3; ++r )
    {
        double slope_pt = 0;
        for ( int l = 0; l < 4; ++l )
        {
            const int nc = ( l == 0 ) ? 1 : k_nl;
            const double * w = c;
            const double one[ k_nl ] = { 1, 1, 1 };
            if ( l == 0 ) { w = one; }
            TProfile * p_raw[ k_nl ];
            TProfile * p_del[ k_nl ];
            TProfile * p_del2[ k_nl ][ k_nl ];
            for ( int a = 0; a < nc; ++a )
            {
                p_raw[ a ] = dynamic_cast< TProfile * >( f -> Get( Form( "p_raw_%s_r%02d_%d", k_lvl[ l ], k_radius[ r ], a ) ) );
                p_del[ a ] = dynamic_cast< TProfile * >( f -> Get( Form( "p_del_%s_r%02d_%d", k_lvl[ l ], k_radius[ r ], a ) ) );
                for ( int d = a; d < nc; ++d )
                {
                    p_del2[ a ][ d ] = dynamic_cast< TProfile * >( f -> Get( Form( "p_del_%s_r%02d_%d%d", k_lvl[ l ], k_radius[ r ], a, d ) ) );
                }
            }
            auto * p_ref = dynamic_cast< TProfile * >( f -> Get( Form( "p_raw_pt_r%02d_0", k_radius[ r ] ) ) );
            double s0 = 0, sx = 0, sy = 0, sxx = 0, sxy = 0;
            double x_min = 1e9, x_max = 0;
            for ( int ib = 1; ib <= p_ref -> GetNbinsX(); ++ib )
            {
                const double n = p_ref -> GetBinEntries( ib );
                if ( n < 2000 || p_ref -> GetBinContent( ib ) > max_cone ) { continue; }
                double mean = 0;
                double var = 0;
                for ( int a = 0; a < nc; ++a )
                {
                    mean += w[ a ] * p_raw[ a ] -> GetBinContent( ib );
                    for ( int d = a; d < nc; ++d )
                    {
                        var += ( a == d ? 1. : 2. ) * w[ a ] * w[ d ]
                               * ( p_del2[ a ][ d ] -> GetBinContent( ib ) - p_del[ a ] -> GetBinContent( ib ) * p_del[ d ] -> GetBinContent( ib ) );
                    }
                }
                s0 += n; sx += n * mean; sy += n * var; sxx += n * mean * mean; sxy += n * mean * var;
                x_min = std::min( x_min, mean );
                x_max = std::max( x_max, mean );
            }
            const double slope = ( s0 * sxy - sx * sy ) / ( s0 * sxx - sx * sx );
            const double icpt = ( sy - slope * sx ) / s0;
            if ( l == 0 ) { slope_pt = slope; }
            std::cout << "SKFIT " << tag << " r0" << k_radius[ r ] << " " << k_lvl[ l ] << " slope " << slope << " intercept " << icpt
                      << " range " << x_min << " - " << x_max << " ratio-to-pt " << slope / slope_pt << std::endl;
        }
    }
    return 0;
}

#endif
