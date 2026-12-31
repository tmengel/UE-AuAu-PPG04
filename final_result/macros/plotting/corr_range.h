// corr_range.h
// Tower correlator of a wide centrality class from the 1 % classes of PPG04Corr_v3: average of the covariances of
// the percentiles with the sum of the event weights, so the change of the mean inside the class does not enter.
// Include after plot_corr.C.
#ifndef _CORR_RANGE_H_
#define _CORR_RANGE_H_

namespace PlotCorr
{
    // percentiles first to last - 1
    inline Corr LoadRange( TFile * f, const std::string & set, const std::string & comp, const int first, const int last )
    {
        Corr r;
        auto * h_norm = dynamic_cast< TH2 * >( f -> Get( "h_norm" ) );
        if ( !h_norm ) { return r; }
        double sum = 0;
        for ( int k = first; k < last; ++k )
        {
            const Corr one = Load( f, set, comp, k );
            if ( !one.ok ) { return Corr(); }
            const double w = h_norm -> GetBinContent( k + 1, 1 );
            sum += w;
            r.mean_raw += w * one.mean_raw;
            for ( int de = 0; de < k_neta; ++de )
            {
                for ( int dp = 0; dp < k_nphi; ++dp )
                {
                    r.c[ de ][ dp ] += w * one.c[ de ][ dp ];
                    r.e[ de ][ dp ] += w * w * one.e[ de ][ dp ] * one.e[ de ][ dp ];
                }
            }
        }
        r.mean_raw /= sum;
        for ( int de = 0; de < k_neta; ++de )
        {
            for ( int dp = 0; dp < k_nphi; ++dp )
            {
                r.c[ de ][ dp ] /= sum;
                r.e[ de ][ dp ] = std::sqrt( r.e[ de ][ dp ] ) / sum;
            }
        }
        r.ok = true;
        return r;
    }
}

#endif  // _CORR_RANGE_H_
