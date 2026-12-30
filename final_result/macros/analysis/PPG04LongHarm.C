// PPG04LongHarm.C
// Harmonics 1 to 4 of the long-range ( |delta ieta| >= 12, |delta eta| > 1.1 ) tower E_T correlator and the
// variance they give to a cone of radius R, to answer how much of the long-range part of the cone variance is the
// third harmonic ( not subtracted by any method ).
// C( dphi ) / < E_T^raw >^2 = a_0 + 2 sum_n a_n cos( n dphi ), fit with n = 1..4; v_n{2} = sign( a_n ) sqrt( |a_n| ).
// Cone term of harmonic n: 2 a_n < E_T^raw >^2 ( sum over towers in the cone of cos( n phi_i ) )^2, towers on the
// 0.0917 x 0.0982 grid with the axis at a tower center. This assumes that a_n at |delta eta| > 1.1 holds at small
// delta eta ( no short-range part ), so it is the collective ( eta-independent ) part only.
// Input: merged PPG04Corr_v2 output. Output: text lines "LONGHARM ..." on stdout.
#ifndef _PPG04LONGHARM_C_
#define _PPG04LONGHARM_C_

#include "../plotting/plot_corr.C"

int PPG04LongHarm( const std::string & infile = "ppg04corr_auau_data.root",
                   const std::string & key    = "auau_data" )
{
    auto * f = TFile::Open( infile.c_str() );
    if ( !f || f -> IsZombie() )
    {
        std::cout << "PPG04LongHarm - cannot open " << infile << std::endl;
        return 1;
    }
    const double k_deta = 2.2 / 24.;
    const double radii[ 5 ] = { 0.2, 0.3, 0.4, 0.5, 0.6 };
    const std::vector< std::string > sets = { "rho", "rhonf", "sub1" };
    for ( const auto & set : sets )
    {
        for ( int k = 0; k < PlotCorr::k_nclass; ++k )
        {
            const PlotCorr::Corr r = PlotCorr::Load( f, set, "tot", k );
            if ( !r.ok || r.mean_raw <= 0 ) { continue; }
            auto * g_long = PlotCorr::LongRange( r, 12, 1. / ( r.mean_raw * r.mean_raw ) );
            TF1 fit( "fit_h", "[0] + 2 * [1] * cos( x ) + 2 * [2] * cos( 2 * x ) + 2 * [3] * cos( 3 * x ) + 2 * [4] * cos( 4 * x )", -3.2, 3.2 );
            g_long -> Fit( &fit, "Q0" );
            std::cout << "LONGHARM " << key << " " << set << " c" << k << " meanraw " << r.mean_raw
                      << " chi2/ndf " << fit.GetChisquare() << "/" << fit.GetNDF();
            for ( int n = 0; n <= 4; ++n )
            {
                std::cout << " a" << n << " " << fit.GetParameter( n ) << " +- " << fit.GetParError( n );
            }
            std::cout << std::endl;
            for ( const double radius : radii )
            {
                std::cout << "LONGHARM_CONE " << key << " " << set << " c" << k << " R " << radius;
                for ( int n = 1; n <= 4; ++n )
                {
                    double sum_cos = 0;
                    int ntow = 0;
                    for ( int ie = -8; ie <= 8; ++ie )
                    {
                        for ( int ip = -8; ip <= 8; ++ip )
                        {
                            const double de = ie * k_deta;
                            const double dp = ip * PlotCorr::k_dphi;
                            if ( de * de + dp * dp > radius * radius ) { continue; }
                            sum_cos += std::cos( n * dp );
                            ++ntow;
                        }
                    }
                    const double var = 2. * fit.GetParameter( n ) * r.mean_raw * r.mean_raw * sum_cos * sum_cos;
                    const double err = 2. * fit.GetParError( n ) * r.mean_raw * r.mean_raw * sum_cos * sum_cos;
                    if ( n == 1 ) { std::cout << " ntow " << ntow; }
                    std::cout << " var" << n << " " << var << " +- " << err;
                }
                std::cout << std::endl;
            }
            delete g_long;
        }
    }
    return 0;
}

#endif
