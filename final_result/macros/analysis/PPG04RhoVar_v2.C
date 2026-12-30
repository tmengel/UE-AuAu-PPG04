// PPG04RhoVar_v2.C
//
// Purpose: effect of the rho-estimator parameters (number of hardest kT jets omitted, exclusion pT of the
//          second pass) on the random-cone width, the cone mean and the mean rho.
//          v2: all five radii (R = 0.2 - 0.6); the default configuration and the list of variations are
//          arguments (rhovar_v002: each exclusion pT with its own re-derived UE payload).
// Inputs:  <base>/<config>/ppg04hists_<species>_<run>_<chunk>.root for the configurations below, made by
//          condor/rhovar/tree_rhovar.sh (PPG04Hists_v2, 10 cones per event, same events and same cone positions
//          in every configuration). Only segments present in every configuration are used.
// Outputs: a text table on stdout and <outfile> with one TGraphErrors per configuration, radius and quantity.
//
// Class convention: the centrality axis of PPG04Hists_v2 is filled with cent_bin + 0.5 (cent_bin 1-100), so the
// class c of width 10 % (c = ( cent_bin - 1 ) / 10) is axis bins 10 c + 2 to 10 c + 11.
// Uncertainty: the configurations share the events, so the uncertainty of a ratio is taken from the spread of
// the per-segment ratios (standard deviation / sqrt( segments )), which contains only the unpaired part.

#ifndef _PPG04RHOVAR_V2_C_
#define _PPG04RHOVAR_V2_C_

#include <TDirectory.h>
#include <TFile.h>
#include <TGraphErrors.h>
#include <TH1D.h>
#include <TH2.h>
#include <TSystem.h>
#include <TSystemDirectory.h>

#include <cmath>
#include <iomanip>
#include <iostream>
#include <map>
#include <set>
#include <sstream>
#include <string>
#include <vector>

namespace RhoVar
{
    const int k_nclass { 8 };

    struct Stat
    {
        double mean { 0.0 };
        double rms { 0.0 };
        double n { 0.0 };
    };

    Stat class_stat( TH2 * h2, int c )
    {
        Stat s;
        auto * p = h2 -> ProjectionY( "p_tmp", 10 * c + 2, 10 * c + 11 );
        p -> GetXaxis() -> SetRange( 0, p -> GetNbinsX() + 1 );
        s.mean = p -> GetMean();
        s.rms = p -> GetRMS();
        s.n = p -> GetEntries();
        delete p;
        return s;
    }

    void mean_err( const std::vector< double > & v, double & m, double & e )
    {
        m = 0.0;
        e = 0.0;
        if ( v.empty() )
        {
            return;
        }
        for ( const auto & x : v )
        {
            m += x;
        }
        m /= v.size();
        for ( const auto & x : v )
        {
            e += ( x - m ) * ( x - m );
        }
        e = v.size() > 1 ? std::sqrt( e / ( v.size() - 1 ) / v.size() ) : 0.0;
    }
}

int PPG04RhoVar_v2( const std::string & base = "rhovar_v002/auau",
                    const std::string & outfile = "rhovar_auau.root",
                    const std::string & def = "omit2_excl7",
                    const std::string & var_list = "omit2_excl5,omit2_excl10" )
{
    std::vector< std::string > vars;
    {
        std::istringstream ss( var_list );
        std::string v;
        while ( std::getline( ss, v, ',' ) )
        {
            if ( !v.empty() )
            {
                vars.push_back( v );
            }
        }
    }
    const std::vector< std::string > hists = { "h2_rc_rho_r02", "h2_rc_rho_r03", "h2_rc_rho_r04", "h2_rc_rho_r05",
                                               "h2_rc_rho_r06", "h2_rho_em", "h2_rho_ih", "h2_rho_oh" };

    // segments present in every configuration
    std::map< std::string, int > count;
    std::vector< std::string > all = vars;
    all.push_back( def );
    for ( const auto & cfg : all )
    {
        TSystemDirectory dir( cfg.c_str(), ( base + "/" + cfg ).c_str() );
        auto * list = dir.GetListOfFiles();
        if ( !list )
        {
            std::cout << "PPG04RhoVar_v2 - no directory " << base << "/" << cfg << std::endl;
            return 1;
        }
        for ( auto * o : *list )
        {
            const std::string n = o -> GetName();
            if ( n.size() > 5 && n.substr( n.size() - 5 ) == ".root" )
            {
                count[ n ]++;
            }
        }
    }
    std::vector< std::string > segs;
    for ( const auto & kv : count )
    {
        if ( kv.second == static_cast< int >( all.size() ) )
        {
            segs.push_back( kv.first );
        }
    }
    std::cout << "PPG04RhoVar_v2 - " << base << ": " << segs.size() << " segments common to " << all.size() << " configurations" << std::endl;
    if ( segs.empty() )
    {
        return 1;
    }

    // sum[ cfg ][ hist ], per-segment statistics seg[ cfg ][ hist ][ class ][ segment ]
    std::map< std::string, std::map< std::string, TH2 * > > sum;
    std::map< std::string, std::map< std::string, std::vector< std::vector< RhoVar::Stat > > > > seg;
    for ( const auto & cfg : all )
    {
        for ( const auto & s : segs )
        {
            auto * f = TFile::Open( ( base + "/" + cfg + "/" + s ).c_str() );
            if ( !f || f -> IsZombie() )
            {
                std::cout << "PPG04RhoVar_v2 - cannot open " << cfg << "/" << s << std::endl;
                return 1;
            }
            for ( const auto & hn : hists )
            {
                auto * h2 = dynamic_cast< TH2 * >( f -> Get( ( "z60/" + hn ).c_str() ) );
                if ( !h2 )
                {
                    std::cout << "PPG04RhoVar_v2 - missing " << hn << " in " << cfg << "/" << s << std::endl;
                    return 1;
                }
                auto & vs = seg[ cfg ][ hn ];
                vs.resize( RhoVar::k_nclass );
                for ( int c = 0; c < RhoVar::k_nclass; ++c )
                {
                    vs[ c ].push_back( RhoVar::class_stat( h2, c ) );
                }
                if ( !sum[ cfg ].count( hn ) )
                {
                    sum[ cfg ][ hn ] = dynamic_cast< TH2 * >( h2 -> Clone( ( cfg + "_" + hn ).c_str() ) );
                    sum[ cfg ][ hn ] -> SetDirectory( nullptr );
                }
                else
                {
                    sum[ cfg ][ hn ] -> Add( h2 );
                }
            }
            f -> Close();
            delete f;
        }
    }

    auto * fout = TFile::Open( outfile.c_str(), "RECREATE" );
    std::cout << std::fixed;
    for ( const auto & hn : hists )
    {
        const bool cone = hn.find( "h2_rc_" ) == 0;
        std::cout << "\n" << hn << "  default: ";
        for ( int c = 0; c < RhoVar::k_nclass; ++c )
        {
            const auto d = RhoVar::class_stat( sum[ def ][ hn ], c );
            std::cout << std::setprecision( 4 ) << ( cone ? d.rms : d.mean ) << " ";
            if ( c == RhoVar::k_nclass - 1 )
            {
                std::cout << ( cone ? " (sigma, GeV)" : " (mean rho)" ) << "  entries 0-10 %: " << std::setprecision( 0 )
                          << RhoVar::class_stat( sum[ def ][ hn ], 0 ).n << std::endl;
            }
        }
        for ( const auto & cfg : vars )
        {
            auto * g_ratio = new TGraphErrors( RhoVar::k_nclass );
            auto * g_mean = new TGraphErrors( RhoVar::k_nclass );
            std::cout << "  " << std::setw( 22 ) << cfg << ( cone ? " sigma ratio: " : " mean ratio:  " );
            std::vector< double > dm( RhoVar::k_nclass ), dme( RhoVar::k_nclass );
            for ( int c = 0; c < RhoVar::k_nclass; ++c )
            {
                const auto d = RhoVar::class_stat( sum[ def ][ hn ], c );
                const auto v = RhoVar::class_stat( sum[ cfg ][ hn ], c );
                std::vector< double > r, m;
                for ( unsigned int i = 0; i < segs.size(); ++i )
                {
                    const auto & ds = seg[ def ][ hn ][ c ][ i ];
                    const auto & vs = seg[ cfg ][ hn ][ c ][ i ];
                    if ( ds.n < 100 )
                    {
                        continue;
                    }
                    r.push_back( cone ? vs.rms / ds.rms : vs.mean / ds.mean );
                    m.push_back( vs.mean - ds.mean );
                }
                double rm = 0.0, re = 0.0, mm = 0.0, me = 0.0;
                RhoVar::mean_err( r, rm, re );
                RhoVar::mean_err( m, mm, me );
                const double ratio = cone ? v.rms / d.rms : v.mean / d.mean;
                g_ratio -> SetPoint( c, 10.0 * c + 5.0, ratio );
                g_ratio -> SetPointError( c, 0.0, re );
                dm[ c ] = v.mean - d.mean;
                dme[ c ] = me;
                g_mean -> SetPoint( c, 10.0 * c + 5.0, dm[ c ] );
                g_mean -> SetPointError( c, 0.0, me );
                std::cout << std::setprecision( 4 ) << ratio << "+-" << re << " ";
            }
            std::cout << std::endl;
            if ( cone )
            {
                std::cout << "  " << std::setw( 22 ) << cfg << " mean diff:   ";
                for ( int c = 0; c < RhoVar::k_nclass; ++c )
                {
                    std::cout << std::setprecision( 4 ) << dm[ c ] << "+-" << dme[ c ] << " ";
                }
                std::cout << "(GeV)" << std::endl;
            }
            fout -> cd();
            g_ratio -> Write( ( "g_ratio_" + cfg + "_" + hn ).c_str() );
            g_mean -> Write( ( "g_meandiff_" + cfg + "_" + hn ).c_str() );
        }
    }
    fout -> Close();
    std::cout << "\nWrote " << outfile << std::endl;
    return 0;
}

#endif
