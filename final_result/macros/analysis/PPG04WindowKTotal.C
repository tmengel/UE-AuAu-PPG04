// PPG04WindowKTotal.C
// Window exponent k with two definitions of the window width, measured and from the tower correlator:
//   within: root of the mean over events of the variance over the window positions of one event ( paper definition );
//           lowered by the finite number of windows in an event and, more, by masked towers
//   total:  within-event variance plus the variance of the event mean over the events of a percentile; for the pair
//           sum this is the sum of the covariances over the tower pairs of the window, without subtraction
// Equal-weight straight line in ( ln n m, ln sigma ) over the 17 window sizes, variances averaged over the
// percentiles of a class. Inputs: merged PPG04Hists and PPG04Corr_v3 files. Output: lines starting with WKT.
#ifndef _PPG04_WINDOW_K_TOTAL_C_
#define _PPG04_WINDOW_K_TOTAL_C_

#include "../plotting/plot_corr.C"
#include "../plotting/corr_range.h"

int PPG04WindowKTotal( const std::string & hists_file = "hists.root", const std::string & corr_file = "corr.root",
                       const std::string & tag = "auau_data", const std::string & set = "rho", const int width = 10 )
{
    auto * f = TFile::Open( hists_file.c_str() );
    auto * fc = TFile::Open( corr_file.c_str() );
    if ( !f || f -> IsZombie() || !fc || fc -> IsZombie() ) { return 1; }
    const std::vector< std::pair< int, int > > windows = {
        { 1, 1 }, { 2, 2 }, { 3, 3 }, { 3, 4 }, { 4, 4 }, { 5, 5 }, { 5, 6 }, { 6, 6 }, { 7, 7 }, { 7, 8 },
        { 8, 8 }, { 9, 9 }, { 9, 10 }, { 10, 10 }, { 11, 11 }, { 11, 12 }, { 12, 12 } };
    for ( int first = 0; first < 80; first += width )
    {
        const auto r = PlotCorr::LoadRange( fc, set, "tot", first, first + width );
        double sx = 0;
        double sxx = 0;
        double sy[ 4 ] = { 0, 0, 0, 0 };
        double sxy[ 4 ] = { 0, 0, 0, 0 };
        double last[ 4 ] = { 0, 0, 0, 0 };
        for ( const auto & w : windows )
        {
            auto * p = dynamic_cast< TProfile * >( f -> Get( Form( "z60/p_winsig_%s_%dx%d", set.c_str(), w.first, w.second ) ) );
            auto * m = dynamic_cast< TProfile * >( f -> Get( Form( "z60/p_winmean_%s_%dx%d", set.c_str(), w.first, w.second ) ) );
            if ( !p || !m || !r.ok ) { return 1; }
            double within = 0;
            double mean = 0;
            for ( int bin = first + 1; bin <= first + width; ++bin )
            {
                // option "S": the bin error is the spread over events
                within += ( std::pow( p -> GetBinContent( bin ), 2 ) + std::pow( p -> GetBinError( bin ), 2 ) ) / width;
                mean += std::pow( m -> GetBinError( bin ), 2 ) / width;
            }
            const double pair_a = PlotCorr::WindowVariance( r, w.first, w.second );
            const double pair_b = PlotCorr::WindowVariance( r, w.second, w.first );
            const double pair_ma = PlotCorr::WindowMeanVariance( r, w.first, w.second );
            const double pair_mb = PlotCorr::WindowMeanVariance( r, w.second, w.first );
            const double v[ 4 ] = { within, within + mean, 0.5 * ( pair_a + pair_b - pair_ma - pair_mb ), 0.5 * ( pair_a + pair_b ) };
            const double x = std::log( w.first * w.second );
            sx += x;
            sxx += x * x;
            for ( int i = 0; i < 4; ++i )
            {
                last[ i ] = std::sqrt( v[ i ] );
                sy[ i ] += std::log( last[ i ] );
                sxy[ i ] += x * std::log( last[ i ] );
            }
        }
        const double n = windows.size();
        std::cout << "WKT " << tag << " " << first << "-" << first + width;
        const std::string names[ 4 ] = { "within", "total", "pairs within", "pairs total" };
        for ( int i = 0; i < 4; ++i ) { std::cout << Form( " | %s k %.4f 12x12 %.3f", names[ i ].c_str(), ( n * sxy[ i ] - sx * sy[ i ] ) / ( n * sxx - sx * sx ), last[ i ] ); }
        std::cout << std::endl;
    }
    f -> Close();
    fc -> Close();
    return 0;
}

#endif  // _PPG04_WINDOW_K_TOTAL_C_
