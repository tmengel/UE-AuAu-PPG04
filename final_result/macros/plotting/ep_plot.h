// ep_plot.h
// Helpers of the event-plane figures ( plot_paper_ep_cone.C, plot_paper_ep_jet.C, plot_ep_*.C ). Inputs are the
// profiles of PPG04EPDep.C and PPG04ProbeEP.C on the 1 % centrality axis:
//   < x >, < x cos 2( phi - Psi_2 ) > with x = delta E_T, delta E_T^2, jet response, ...
// Convention: < x >( dphi ) = a0 + 2 a2 cos( 2 dphi ), a2 = < x cos 2 dphi > / Res. The resolution is that of the
// full sEPD plane ( S + N ), from the sub-event correlation < cos 2( Psi_S - Psi_N ) > and the chi relation
// ( RcSummary::FullResolution ). The correction is applied per bin of res_step percent and the corrected
// coefficients are averaged over the class with the number of entries: the resolution changes inside a class.
// In-plane ( dphi = 0 ) and out-of-plane ( dphi = pi/2 ) values are a0 +- 2 a2: harmonics above the second are
// not included.
#ifndef _EP_PLOT_H_
#define _EP_PLOT_H_

#include "paper_plot.h"
#include "plot_rc_summary.C"

namespace EpPlot
{
    struct Value
    {
        double v { 0 };
        double e { 0 };
    };

    // full-plane resolution per bin of res_step percent, on the 1 % axis
    inline std::vector< double > Resolution( TProfile * p_res, const int res_step )
    {
        std::vector< double > res( 100, 0. );
        for ( int lo = 0; lo < 100; lo += res_step )
        {
            double sum = 0;
            double n = 0;
            for ( int i = lo; i < lo + res_step && i < 100; ++i )
            {
                sum += p_res -> GetBinContent( i + 1 ) * p_res -> GetBinEntries( i + 1 );
                n += p_res -> GetBinEntries( i + 1 );
            }
            const double r = ( n > 0 ) ? RcSummary::FullResolution( sum / n ) : 0.;
            for ( int i = lo; i < lo + res_step && i < 100; ++i ) { res[ i ] = r; }
        }
        return res;
    }

    // entry-weighted average of the profile over [ lo, hi ) percent; with res: each bin divided by its resolution
    inline Value Average( TProfile * p, const int lo, const int hi, const std::vector< double > * res = nullptr )
    {
        double sum = 0;
        double err2 = 0;
        double n = 0;
        for ( int i = lo; i < hi; ++i )
        {
            const double w = p -> GetBinEntries( i + 1 );
            const double r = res ? ( *res )[ i ] : 1.;
            if ( w <= 0 || r <= 0 ) { continue; }
            sum += w * p -> GetBinContent( i + 1 ) / r;
            err2 += std::pow( w * p -> GetBinError( i + 1 ) / r, 2 );
            n += w;
        }
        Value out;
        if ( n > 0 )
        {
            out.v = sum / n;
            out.e = std::sqrt( err2 ) / n;
        }
        return out;
    }

    struct Modulation
    {
        Value mean_diff;     // in-plane minus out-of-plane mean
        Value sigma_ratio;   // in-plane over out-of-plane standard deviation
        Value mean;          // class mean
        Value sigma;         // class standard deviation
    };

    // from the four profiles < x >, < x^2 >, < x cos >, < x^2 cos > of one class
    inline Modulation Modulate( TProfile * p_m, TProfile * p_msq, TProfile * p_c, TProfile * p_csq, const int lo,
                                const int hi, const std::vector< double > & res )
    {
        const auto a0 = Average( p_m, lo, hi );
        const auto b0 = Average( p_msq, lo, hi );
        const auto a2 = Average( p_c, lo, hi, &res );
        const auto b2 = Average( p_csq, lo, hi, &res );
        Modulation out;
        out.mean = a0;
        out.sigma.v = std::sqrt( std::max( 0., b0.v - a0.v * a0.v ) );
        out.mean_diff.v = 4. * a2.v;
        out.mean_diff.e = 4. * a2.e;
        const double var_in = b0.v + 2. * b2.v - std::pow( a0.v + 2. * a2.v, 2 );
        const double var_out = b0.v - 2. * b2.v - std::pow( a0.v - 2. * a2.v, 2 );
        if ( var_in > 0 && var_out > 0 )
        {
            out.sigma_ratio.v = std::sqrt( var_in / var_out );
            // the second-moment coefficient dominates; it enters the two variances with opposite sign
            out.sigma_ratio.e = out.sigma_ratio.v * b2.e * ( 1. / var_in + 1. / var_out );
        }
        return out;
    }

    inline void Add( TGraphErrors * g, const double x, const Value & value )
    {
        const int i = g -> GetN();
        g -> SetPoint( i, x, value.v );
        g -> SetPointError( i, 0, value.e );
    }

    inline void Print( const std::string & what, TGraphErrors * g )
    {
        std::cout << "SUM " << what << ":";
        for ( int i = 0; i < g -> GetN(); ++i ) { std::cout << Form( " %.4f+-%.4f", g -> GetPointY( i ), g -> GetErrorY( i ) ); }
        std::cout << std::endl;
    }

    inline void Zero( const double x1, const double x2, const double y = 0. )
    {
        auto * line = new TLine( x1, y, x2, y );
        line -> SetLineStyle( 2 );
        line -> SetLineColor( kGray + 2 );
        line -> Draw();
    }

    struct Set
    {
        std::string set;
        std::string label;
        unsigned int style;
        double dx;
    };

    // same colors and markers as the method figure of the paper
    inline std::vector< Set > Sets()
    {
        return { { "rho", "#rho, with flow", 0, 0.9 },
                 { "rhonf", "#rho, no flow", 1, -0.9 },
                 { "sub1", "Iterative, no flow", 2, -2.7 },
                 { "sub1fl", "Iterative, with flow", 3, 2.7 } };
    }
}  // namespace EpPlot

#endif  // _EP_PLOT_H_
