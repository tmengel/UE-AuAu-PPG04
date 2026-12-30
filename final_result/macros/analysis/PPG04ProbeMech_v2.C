// PPG04ProbeMech_v2.C  ( PPG04ProbeMech.C for the four sets of PPG04Probe_v3.C: jet exclusion on and off )
//
// Numbers for the mechanism of the anticorrelation between delta_data (the data-event cone at the truth-jet axis)
// and dUE (the change of the subtracted background caused by the embedded jet), from the merged output of
// PPG04Probe_v2.C. For every set, radius and centrality class: mean and RMS of both, correlation, and the slope
// b = cov( delta_data, dUE ) / var( delta_data ), all truth p_T and in truth p_T bins (from p_cov, h2_ddata, h2_due).
// A background estimate that contains a fraction f of the cone region in the data event and none of it once a jet
// is found there gives dUE = -f / ( 1 - f ) delta_data + ( jet leakage ): b does not depend on the size of the
// fluctuations (centrality) and is fixed by the geometry of the exclusion.
//
// Input:  merged probe_v003 file. Output: text rows "MECH ..." and "MECHPT ..." on stdout.
// Run:    root -l -b -q 'macros/analysis/PPG04ProbeMech_v2.C("probe.root","auau_Jet20")'

#ifndef _PPG04PROBEMECH_V2_C_
#define _PPG04PROBEMECH_V2_C_

#include <TFile.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TProfile.h>
#include <TString.h>

#include <cmath>
#include <iostream>
#include <string>

int PPG04ProbeMech_v2( const std::string & infile = "probe.root",
                    const std::string & label  = "auau_Jet20" )
{
    auto * f = TFile::Open( infile.c_str() );
    if ( !f || f -> IsZombie() )
    {
        std::cout << "PPG04ProbeMech_v2 - cannot open " << infile << std::endl;
        return 1;
    }
    const char * sets[ 4 ] { "rho", "rhooff", "sub1", "sub1off" };
    const int radii[ 5 ] { 2, 3, 4, 5, 6 };
    const double pt_edges[ 5 ] { 10, 15, 20, 30, 80 };
    for ( const auto * set : sets )
    {
        for ( const int r : radii )
        {
            for ( int c = 0; c < 4; c++ )
            {
                auto * h2 = dynamic_cast< TH2D * >( f -> Get( Form( "h2_cov_%s_r%02d_c%d", set, r, c ) ) );
                auto * h2d = dynamic_cast< TH2D * >( f -> Get( Form( "h2_ddata_%s_r%02d_c%d", set, r, c ) ) );
                auto * h2u = dynamic_cast< TH2D * >( f -> Get( Form( "h2_due_%s_r%02d_c%d", set, r, c ) ) );
                auto * pc = dynamic_cast< TProfile * >( f -> Get( Form( "p_cov_%s_r%02d_c%d", set, r, c ) ) );
                if ( !h2 || !h2d || !h2u || !pc ) { continue; }
                const double n = h2 -> GetEntries();
                const double sx = h2 -> GetRMS( 1 );
                const double sy = h2 -> GetRMS( 2 );
                const double cov = h2 -> GetCovariance();
                const double b = cov / ( sx * sx );
                const double rho = cov / ( sx * sy );
                const double eb = std::sqrt( ( 1 - rho * rho ) / n ) * sy / sx;
                std::cout << Form( "MECH %s %s R 0.%d c%d n %.0f ddata %.3f / %.3f dUE %.3f / %.3f corr %.3f slope %.4f +- %.4f resid_rms %.3f",
                                   label.c_str(), set, r, c, n, h2 -> GetMean( 1 ), sx, h2 -> GetMean( 2 ), sy, rho, b, eb,
                                   sy * std::sqrt( 1 - rho * rho ) ) << std::endl;
                for ( int ip = 0; ip < 4; ip++ )
                {
                    const int b1 = h2d -> GetXaxis() -> FindBin( pt_edges[ ip ] + 1e-3 );
                    const int b2 = h2d -> GetXaxis() -> FindBin( pt_edges[ ip + 1 ] - 1e-3 );
                    auto * hd = h2d -> ProjectionY( "hd_tmp", b1, b2 );
                    auto * hu = h2u -> ProjectionY( "hu_tmp", b1, b2 );
                    double sw = 0, sxy = 0;
                    for ( int ib = pc -> FindBin( pt_edges[ ip ] + 1e-3 ); ib <= pc -> FindBin( pt_edges[ ip + 1 ] - 1e-3 ); ib++ )
                    {
                        sw += pc -> GetBinEntries( ib );
                        sxy += pc -> GetBinEntries( ib ) * pc -> GetBinContent( ib );
                    }
                    if ( sw > 500 )
                    {
                        const double cv = sxy / sw - hd -> GetMean() * hu -> GetMean();
                        const double r2 = cv / ( hd -> GetRMS() * hu -> GetRMS() );
                        std::cout << Form( "MECHPT %s %s R 0.%d c%d pt %.0f-%.0f n %.0f dUE %.3f / %.3f corr %.3f slope %.4f +- %.4f",
                                           label.c_str(), set, r, c, pt_edges[ ip ], pt_edges[ ip + 1 ], sw, hu -> GetMean(), hu -> GetRMS(), r2,
                                           cv / ( hd -> GetRMS() * hd -> GetRMS() ),
                                           std::sqrt( ( 1 - r2 * r2 ) / sw ) * hu -> GetRMS() / hd -> GetRMS() ) << std::endl;
                    }
                    delete hd;
                    delete hu;
                }
            }
        }
    }
    return 0;
}

#endif
