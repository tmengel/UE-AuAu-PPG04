// plot_zdep_v2.C
//
// Purpose: figures of the vertex dependence of the centrality classes, for the report to the centrality group.
// Inputs:  directory with the merged outputs of PPG04ZDep_v2.C (corrected class convention, cent_bin 1-100):
//            auau_data.root, auau_54911.root, auau_54912.root, auau_54913.root, auau_hijing.root, oo_data.root,
//            oo_hijing.root (a missing file is skipped with a message);
//          text file with the CentralityVertexScale payloads, lines "VS <run> <low z> <high z> <scale> <scale -5 ns>
//            <scale +5 ns>" (dumped from the CDB files of tag calo004).
// Outputs: PDF figures in <outdir>, numbers printed with the prefix "NUM".
//
// The share of a class in a z bin is N( class ) / N( 0-80 % ) in that bin divided by class width / 80, so that
// a calibration without vertex dependence gives the same value at every z. The charge edge of a class is the MBD
// charge above which the given fraction of the selected events lies; multiplied by the payload scale it should not
// depend on z. Widths are per class: sqrt( < d^2 > - < d >^2 ) of delta E_T over all cones of the class, with
// the error sigma / sqrt( 2 n ) (cones of one event are correlated, so this is a lower bound).

#ifndef _PLOT_ZDEP_V2_C_
#define _PLOT_ZDEP_V2_C_

#include "sphenix_plot.h"

#include <TFile.h>
#include <TGraphErrors.h>
#include <TH1D.h>
#include <TH3D.h>
#include <TProfile2D.h>

#include <cmath>
#include <fstream>
#include <map>
#include <sstream>

namespace ZDepPlot
{
    // shares are taken among the events of 0-80 %, where the minimum-bias selection is efficient
    const int k_cent_max = 80;

    struct Mom
    {
        double n { 0. };
        double s1 { 0. };
        double s2 { 0. };
        double mean() const { return n > 0. ? s1 / n : 0.; }
        double sigma() const { return n > 1. ? std::sqrt( std::max( 0., s2 / n - mean() * mean() ) ) : 0.; }
        double err() const { return n > 1. ? sigma() / std::sqrt( 2. * n ) : 0.; }
    };

    // moments of delta E_T (indices 0, 1, 2 of the third axis) in a range of x and y bins
    Mom GetMom( const TH3D * h, int x1, int x2, int y1, int y2 )
    {
        Mom m;
        for ( int ix = x1; ix <= x2; ++ix )
        {
            for ( int iy = y1; iy <= y2; ++iy )
            {
                m.n += h -> GetBinContent( ix, iy, 1 );
                m.s1 += h -> GetBinContent( ix, iy, 2 );
                m.s2 += h -> GetBinContent( ix, iy, 3 );
            }
        }
        return m;
    }

    // share of the classes c1..c2 (cent bins, 1-based) against z in bins of nz cm, bunch bins b1..b2, relative to flat
    TH1D * Share( const TH3D * h, int c1, int c2, int b1, int b2, const std::string & name, int nz = 5 )
    {
        const int nbz = h -> GetNbinsY() / nz;
        auto * out = new TH1D( name.c_str(), "", nbz, h -> GetYaxis() -> GetXmin(), h -> GetYaxis() -> GetXmax() );
        const double width = ( c2 - c1 + 1 ) / static_cast< double >( k_cent_max );
        for ( int iz = 0; iz < nbz; ++iz )
        {
            double num = 0.;
            double den = 0.;
            for ( int j = iz * nz + 1; j <= ( iz + 1 ) * nz; ++j )
            {
                for ( int ib = b1; ib <= b2; ++ib )
                {
                    for ( int ic = 1; ic <= k_cent_max; ++ic )
                    {
                        const double v = h -> GetBinContent( ic, j, ib );
                        den += v;
                        if ( ic >= c1 && ic <= c2 ) { num += v; }
                    }
                }
            }
            if ( den < 200. ) { continue; }
            const double p = num / den;
            const double err = std::sqrt( p * ( 1. - p ) / den ) / width;
            if ( err > 0.08 ) { continue; }
            out -> SetBinContent( iz + 1, p / width );
            out -> SetBinError( iz + 1, err );
        }
        return out;
    }

    // z-integrated share in a z range [z1, z2) (cm), relative to flat
    std::pair< double, double > ShareRange( const TH3D * h, int c1, int c2, int b1, int b2, double z1, double z2, bool absz = false )
    {
        double num = 0.;
        double den = 0.;
        for ( int j = 1; j <= h -> GetNbinsY(); ++j )
        {
            double z = h -> GetYaxis() -> GetBinCenter( j );
            if ( absz ) { z = std::fabs( z ); }
            if ( z < z1 || z >= z2 ) { continue; }
            for ( int ib = b1; ib <= b2; ++ib )
            {
                for ( int ic = 1; ic <= k_cent_max; ++ic )
                {
                    const double v = h -> GetBinContent( ic, j, ib );
                    den += v;
                    if ( ic >= c1 && ic <= c2 ) { num += v; }
                }
            }
        }
        if ( den <= 0. ) { return { 0., 0. }; }
        const double width = ( c2 - c1 + 1 ) / static_cast< double >( k_cent_max );
        const double p = num / den;
        return { p / width, std::sqrt( p * ( 1. - p ) / den ) / width };
    }

    // charge above which the fraction f of the events lies, z bins j1..j2, bunch bin ib; error from the bin density
    std::pair< double, double > Edge( const TH3D * h, int j1, int j2, int ib, double f )
    {
        const int nx = h -> GetNbinsX();
        std::vector< double > c( nx + 2, 0. );
        double tot = 0.;
        for ( int ix = 0; ix <= nx + 1; ++ix )
        {
            for ( int j = j1; j <= j2; ++j ) { c[ ix ] += h -> GetBinContent( ix, j, ib ); }
            tot += c[ ix ];
        }
        if ( tot < 1000. ) { return { 0., 0. }; }
        double above = c[ nx + 1 ];
        for ( int ix = nx; ix >= 1; --ix )
        {
            if ( above + c[ ix ] >= f * tot && c[ ix ] > 0. )
            {
                const double frac = ( f * tot - above ) / c[ ix ];
                const double q = h -> GetXaxis() -> GetBinUpEdge( ix ) - frac * h -> GetXaxis() -> GetBinWidth( ix );
                const double dens = c[ ix ] / h -> GetXaxis() -> GetBinWidth( ix );
                return { q, std::sqrt( f * ( 1. - f ) * tot ) / dens };
            }
            above += c[ ix ];
        }
        return { 0., 0. };
    }

    struct ScaleBin
    {
        double low { 0. };
        double high { 0. };
        double s[ 3 ] { 0., 0., 0. };
    };

    std::map< int, std::vector< ScaleBin > > ReadScales( const std::string & file )
    {
        std::map< int, std::vector< ScaleBin > > out;
        std::ifstream in( file );
        std::string line;
        while ( std::getline( in, line ) )
        {
            std::istringstream ss( line );
            std::string tag;
            int run = 0;
            ScaleBin b;
            std::string s0, s1, s2;
            if ( !( ss >> tag >> run >> b.low >> b.high >> s0 >> s1 >> s2 ) ) { continue; }
            b.s[ 0 ] = ( s0 == "nan" ) ? 0. : std::stod( s0 );
            b.s[ 1 ] = ( s1 == "nan" ) ? 0. : std::stod( s1 );
            b.s[ 2 ] = ( s2 == "nan" ) ? 0. : std::stod( s2 );
            out[ run ].push_back( b );
        }
        return out;
    }

    double ScaleAt( const std::vector< ScaleBin > & v, double z, int ib )
    {
        for ( const auto & b : v )
        {
            if ( z > b.low && z <= b.high ) { return b.s[ ib ]; }
        }
        return 0.;
    }

    TH1D * Frame( const std::string & name, const std::string & title, double x1, double x2, double y1, double y2 )
    {
        auto * f = new TH1D( name.c_str(), title.c_str(), 10, x1, x2 );
        f -> SetMinimum( y1 );
        f -> SetMaximum( y2 );
        f -> GetXaxis() -> SetNdivisions( 507 );
        f -> Draw( "AXIS" );
        return f;
    }

    void Style( TH1 * h, int i, bool open = false )
    {
        static const Style_t k_open[ 6 ] = { 24, 25, 27, 28, 26, 30 };
        h -> SetMarkerColor( PlotUtils::Color( i ) );
        h -> SetLineColor( PlotUtils::Color( i ) );
        h -> SetMarkerStyle( open ? k_open[ i % 6 ] : PlotUtils::Marker( i ) );
        h -> SetMarkerSize( ( PlotUtils::Marker( i ) == 33 && !open ) ? 1.5 : 1.0 );
        h -> SetLineWidth( 1 );
    }

    void Style( TGraph * g, int i, bool open = false )
    {
        static const Style_t k_open[ 6 ] = { 24, 25, 27, 28, 26, 30 };
        g -> SetMarkerColor( PlotUtils::Color( i ) );
        g -> SetLineColor( PlotUtils::Color( i ) );
        g -> SetMarkerStyle( open ? k_open[ i % 6 ] : PlotUtils::Marker( i ) );
        g -> SetMarkerSize( ( PlotUtils::Marker( i ) == 33 && !open ) ? 1.5 : 1.0 );
        g -> SetLineWidth( 1 );
    }

    TFile * Open( const std::string & name )
    {
        auto * f = TFile::Open( name.c_str(), "READ" );
        if ( !f || f -> IsZombie() )
        {
            std::cout << "plot_zdep_v2 - missing " << name << std::endl;
            return nullptr;
        }
        return f;
    }

    // mean of a profile (centrality, z) in cent bins c1..c2 and a z range, weighted with the entries
    std::pair< double, double > ProfMean( const TProfile2D * p, int c1, int c2, double z1, double z2, bool absz )
    {
        double sw = 0.;
        double swy = 0.;
        double se2 = 0.;
        for ( int iy = 1; iy <= p -> GetNbinsY(); ++iy )
        {
            double z = p -> GetYaxis() -> GetBinCenter( iy );
            if ( absz ) { z = std::fabs( z ); }
            if ( z < z1 || z >= z2 ) { continue; }
            for ( int ix = c1; ix <= c2; ++ix )
            {
                const int bin = p -> GetBin( ix, iy );
                const double w = p -> GetBinEntries( bin );
                if ( w <= 0. ) { continue; }
                sw += w;
                swy += w * p -> GetBinContent( bin );
                se2 += std::pow( w * p -> GetBinError( bin ), 2 );
            }
        }
        if ( sw <= 0. ) { return { 0., 0. }; }
        return { swy / sw, std::sqrt( se2 ) / sw };
    }
}  // namespace ZDepPlot

int plot_zdep_v2( const std::string & indir = "zdep_merged",
                  const std::string & scalefile = "slides/src/centrality_vertex_scale.txt",
                  const std::string & outdir = "plots/zdep" )
{
    using namespace ZDepPlot;
    PlotUtils::SetStyle();

    auto * f_aa = Open( indir + "/auau_data.root" );
    if ( !f_aa ) { return 1; }
    const int k_runs[ 3 ] = { 54911, 54912, 54913 };
    TFile * f_run[ 3 ];
    for ( int i = 0; i < 3; ++i ) { f_run[ i ] = Open( indir + Form( "/auau_%d.root", k_runs[ i ] ) ); }
    auto * f_aah = Open( indir + "/auau_hijing.root" );
    auto * f_oo = Open( indir + "/oo_data.root" );
    auto * f_ooh = Open( indir + "/oo_hijing.root" );
    const auto scales = ReadScales( scalefile );

    const std::string k_auau = "Au+Au #sqrt{s_{NN}} = 200 GeV";
    const std::string k_runs_label = "Runs 54911, 54912, 54913";
    const char * k_bunch[ 3 ] = { "Main bunch", "#minus5 ns bunch", "+5 ns bunch" };

    auto * h_cz = dynamic_cast< TH3D * >( f_aa -> Get( "h3_cent_z_b" ) );
    auto * h_qz = dynamic_cast< TH3D * >( f_aa -> Get( "h3_q_z_b" ) );
    if ( !h_cz || !h_qz ) { return 1; }

    // ---------------------------------------------------------------- 0: payload scales
    {
        auto * c = new TCanvas( "c_scale", "", 500, 500 );
        Frame( "fr_scale", ";z_{MBD} [cm];Vertex scale of the MBD charge", -60., 60., 0.4, 3.2 );
        auto * leg = PlotUtils::MakeLegend( 0.20, 0.60, 0.93, 0.69, 0.035 );
        leg -> SetNColumns( 2 );
        if ( scales.count( 54912 ) )
        {
            for ( int ib = 0; ib < 3; ++ib )
            {
                auto * h = new TH1D( Form( "h_scale_%d", ib ), "", 120, -60., 60. );
                for ( int j = 1; j <= 120; ++j ) { h -> SetBinContent( j, ScaleAt( scales.at( 54912 ), h -> GetBinCenter( j ), ib ) ); }
                h -> SetLineColor( PlotUtils::Color( ib ) );
                h -> SetLineWidth( 2 );
                h -> Draw( "HIST SAME" );
                leg -> AddEntry( h, k_bunch[ ib ], "l" );
            }
        }
        if ( scales.count( 82546 ) )
        {
            auto * h = new TH1D( "h_scale_oo", "", 120, -60., 60. );
            for ( int j = 1; j <= 120; ++j ) { h -> SetBinContent( j, ScaleAt( scales.at( 82546 ), h -> GetBinCenter( j ), 0 ) ); }
            h -> SetLineColor( kGray + 2 );
            h -> SetLineStyle( 2 );
            h -> SetLineWidth( 2 );
            h -> Draw( "HIST SAME" );
            leg -> AddEntry( h, "O+O run 82546", "l" );
        }
        leg -> Draw();
        PlotUtils::DrawLabel( PlotUtils::kInternal, { k_auau, "CentralityVertexScale, run 54912", "CDB tag calo004" } );
        gPad -> RedrawAxis();
        PlotUtils::Save( c, outdir + "/vertex_scale_payload.pdf" );
    }

    // ---------------------------------------------------------------- 1: class share against z
    {
        auto * c = new TCanvas( "c_share", "", 500, 500 );
        Frame( "fr_share", ";z_{MBD} [cm];Share among 0-80 % events / flat", -60., 60., 0.4, 2.8 );
        PlotUtils::DrawUnity( -60., 60. );
        auto * leg = PlotUtils::MakeLegend( 0.20, 0.59, 0.70, 0.68, 0.035 );
        leg -> SetNColumns( 2 );
        const int k_c1[ 4 ] = { 1, 1, 11, 41 };
        const int k_c2[ 4 ] = { 5, 10, 20, 50 };
        const char * k_name[ 4 ] = { "0-5 %", "0-10 %", "10-20 %", "40-50 %" };
        for ( int i = 0; i < 4; ++i )
        {
            auto * h = Share( h_cz, k_c1[ i ], k_c2[ i ], 1, 3, Form( "h_share_%d", i ) );
            Style( h, i );
            h -> Draw( "PE SAME" );
            leg -> AddEntry( h, k_name[ i ], "p" );
            for ( int j = 1; j <= h -> GetNbinsX(); ++j )
            {
                std::cout << "NUM share " << k_name[ i ] << " z " << h -> GetBinLowEdge( j ) << " " << h -> GetBinContent( j ) << " +- " << h -> GetBinError( j ) << std::endl;
            }
            const auto a = ShareRange( h_cz, k_c1[ i ], k_c2[ i ], 1, 3, 0., 10., true );
            const auto b = ShareRange( h_cz, k_c1[ i ], k_c2[ i ], 1, 3, 25., 40., true );
            const auto d = ShareRange( h_cz, k_c1[ i ], k_c2[ i ], 1, 3, 0., 60., true );
            const auto e = ShareRange( h_cz, k_c1[ i ], k_c2[ i ], 1, 3, -5., 5., false );
            std::cout << "NUM sharerange " << k_name[ i ] << " |z|<10 " << a.first << " +- " << a.second << " 25-40 " << b.first << " +- " << b.second
                      << " all " << d.first << " |z|<5 " << e.first << std::endl;
        }
        leg -> Draw();
        PlotUtils::DrawLabel( PlotUtils::kInternal, { k_auau, k_runs_label, "Main and #pm5 ns bunches" } );
        gPad -> RedrawAxis();
        PlotUtils::Save( c, outdir + "/class_share_vs_z_auau.pdf" );
    }

    // ---------------------------------------------------------------- 2: centrality distribution in z slices
    {
        auto * c = new TCanvas( "c_centdist", "", 500, 500 );
        Frame( "fr_centdist", ";Centrality [%];Share among 0-80 % events / flat", 0., 80., 0.4, 2.8 );
        PlotUtils::DrawUnity( 0., 80. );
        auto * leg = PlotUtils::MakeLegend( 0.20, 0.55, 0.93, 0.68, 0.033 );
        leg -> SetNColumns( 2 );
        const double k_z1[ 5 ] = { -10., -40., 25., -25., 10. };
        const double k_z2[ 5 ] = { 10., -25., 40., -10., 25. };
        const char * k_name[ 5 ] = { "|z| < 10 cm", "#minus40 < z < #minus25 cm", "25 < z < 40 cm", "#minus25 < z < #minus10 cm", "10 < z < 25 cm" };
        for ( int i = 0; i < 5; ++i )
        {
            auto * h = new TH1D( Form( "h_centdist_%d", i ), "", 20, 0., 100. );
            double tot = 0.;
            for ( int ic = 1; ic <= 100; ++ic )
            {
                double v = 0.;
                for ( int j = 1; j <= h_cz -> GetNbinsY(); ++j )
                {
                    const double z = h_cz -> GetYaxis() -> GetBinCenter( j );
                    if ( z < k_z1[ i ] || z >= k_z2[ i ] ) { continue; }
                    for ( int ib = 1; ib <= 3; ++ib ) { v += h_cz -> GetBinContent( ic, j, ib ); }
                }
                h -> AddBinContent( ( ic + 4 ) / 5, v );
                if ( ic <= k_cent_max ) { tot += v; }
            }
            for ( int j = 1; j <= 16; ++j )
            {
                const double v = h -> GetBinContent( j );
                h -> SetBinContent( j, v / tot / ( 5. / k_cent_max ) );
                h -> SetBinError( j, std::sqrt( v ) / tot / ( 5. / k_cent_max ) );
            }
            Style( h, i );
            h -> GetXaxis() -> SetRange( 1, 16 );
            h -> Draw( "PE SAME" );
            leg -> AddEntry( h, k_name[ i ], "p" );
        }
        leg -> Draw();
        PlotUtils::DrawLabel( PlotUtils::kInternal, { k_auau, k_runs_label, "Main and #pm5 ns bunches" } );
        gPad -> RedrawAxis();
        PlotUtils::Save( c, outdir + "/cent_dist_zslices_auau.pdf" );
    }

    // ---------------------------------------------------------------- 3: 0-10 % share by bunch class
    {
        auto * c = new TCanvas( "c_bunch", "", 500, 500 );
        Frame( "fr_bunch", ";z_{MBD} [cm];0-10 % share among 0-80 % / flat", -60., 60., 0.4, 2.8 );
        PlotUtils::DrawUnity( -60., 60. );
        auto * leg = PlotUtils::MakeLegend( 0.20, 0.54, 0.70, 0.68, 0.033 );
        double ntot = 0.;
        double nb[ 3 ] = { 0., 0., 0. };
        for ( int ib = 1; ib <= 3; ++ib )
        {
            nb[ ib - 1 ] = h_cz -> Integral( 1, 100, 1, 120, ib, ib );
            ntot += nb[ ib - 1 ];
        }
        for ( int ib = 0; ib < 3; ++ib )
        {
            auto * h = Share( h_cz, 1, 10, ib + 1, ib + 1, Form( "h_bunch_%d", ib ) );
            Style( h, ib );
            h -> Draw( "PE SAME" );
            leg -> AddEntry( h, Form( "%s (%.1f %%)", k_bunch[ ib ], 100. * nb[ ib ] / ntot ), "p" );
            const auto a = ShareRange( h_cz, 1, 10, ib + 1, ib + 1, 0., 10., true );
            const auto b = ShareRange( h_cz, 1, 10, ib + 1, ib + 1, 25., 40., true );
            const auto bn = ShareRange( h_cz, 1, 10, ib + 1, ib + 1, -40., -25., false );
            const auto bp = ShareRange( h_cz, 1, 10, ib + 1, ib + 1, 25., 40., false );
            std::cout << "NUM bunch " << ib << " events " << nb[ ib ] << " frac " << nb[ ib ] / ntot << " 0-10 share |z|<10 " << a.first << " +- " << a.second
                      << " 25-40 " << b.first << " +- " << b.second << " neg " << bn.first << " pos " << bp.first << std::endl;
        }
        leg -> Draw();
        PlotUtils::DrawLabel( PlotUtils::kInternal, { k_auau, k_runs_label, "Centrality 0-10 %" } );
        gPad -> RedrawAxis();
        PlotUtils::Save( c, outdir + "/share_0-10_by_bunch_auau.pdf" );
    }

    // ---------------------------------------------------------------- 4: 0-10 % share by run
    {
        auto * c = new TCanvas( "c_run", "", 500, 500 );
        Frame( "fr_run", ";z_{MBD} [cm];0-10 % share among 0-80 % / flat", -60., 60., 0.4, 2.8 );
        PlotUtils::DrawUnity( -60., 60. );
        auto * leg = PlotUtils::MakeLegend( 0.20, 0.59, 0.80, 0.68, 0.035 );
        leg -> SetNColumns( 2 );
        for ( int i = 0; i < 3; ++i )
        {
            if ( !f_run[ i ] ) { continue; }
            auto * hr = dynamic_cast< TH3D * >( f_run[ i ] -> Get( "h3_cent_z_b" ) );
            auto * h = Share( hr, 1, 10, 1, 1, Form( "h_run_%d", i ) );
            Style( h, i );
            h -> Draw( "PE SAME" );
            leg -> AddEntry( h, Form( "Run %d", k_runs[ i ] ), "p" );
            const auto a = ShareRange( hr, 1, 10, 1, 1, 0., 10., true );
            const auto b = ShareRange( hr, 1, 10, 1, 1, 25., 40., true );
            const auto a3 = ShareRange( hr, 1, 10, 1, 3, 0., 10., true );
            const auto b3 = ShareRange( hr, 1, 10, 1, 3, 25., 40., true );
            std::cout << "NUM run " << k_runs[ i ] << " events " << hr -> Integral( 1, 100, 1, 120, 1, 3 ) << " main: |z|<10 " << a.first << " +- " << a.second << " 25-40 " << b.first
                      << " +- " << b.second << " all bunches: " << a3.first << " " << b3.first << std::endl;
        }
        leg -> Draw();
        PlotUtils::DrawLabel( PlotUtils::kInternal, { k_auau, "Main bunch", "Centrality 0-10 %" } );
        gPad -> RedrawAxis();
        PlotUtils::Save( c, outdir + "/share_0-10_by_run_auau.pdf" );
    }

    // ---------------------------------------------------------------- 5: charge edge of the top 10 % against z, raw and scaled
    {
        auto * c = new TCanvas( "c_edge", "", 500, 500 );
        Frame( "fr_edge", ";z_{MBD} [cm];Top-10 % charge edge / value at 0-5 cm", -60., 60., 0.7, 1.7 );
        PlotUtils::DrawUnity( -60., 60. );
        auto * leg = PlotUtils::MakeLegend( 0.20, 0.56, 0.93, 0.73, 0.033 );
        const int irun = 1;
        if ( f_run[ irun ] && scales.count( k_runs[ irun ] ) )
        {
            auto * hq = dynamic_cast< TH3D * >( f_run[ irun ] -> Get( "h3_q_z_b" ) );
            const auto & sc = scales.at( k_runs[ irun ] );
            auto * g_raw = new TGraphErrors();
            TGraphErrors * g_sc[ 3 ];
            for ( int ib = 0; ib < 3; ++ib )
            {
                g_sc[ ib ] = new TGraphErrors();
                const auto ref = Edge( hq, 61, 65, ib + 1, 0.10 );
                for ( int iz = 0; iz < 24; ++iz )
                {
                    const double z = -60. + 5. * iz + 2.5;
                    const auto e = Edge( hq, iz * 5 + 1, iz * 5 + 5, ib + 1, 0.10 );
                    if ( e.first <= 0. || ref.first <= 0. ) { continue; }
                    const double s = ScaleAt( sc, z, ib );
                    const double r = e.first / ref.first;
                    const double er = e.second / ref.first;
                    if ( ib == 0 )
                    {
                        g_raw -> SetPoint( g_raw -> GetN(), z, r );
                        g_raw -> SetPointError( g_raw -> GetN() - 1, 0., er );
                    }
                    g_sc[ ib ] -> SetPoint( g_sc[ ib ] -> GetN(), z + 0.6 * ( ib - 1 ), r * s );
                    g_sc[ ib ] -> SetPointError( g_sc[ ib ] -> GetN() - 1, 0., er * s );
                    std::cout << "NUM edge bunch " << ib << " z " << z - 2.5 << " raw " << r << " scale " << s << " scaled " << r * s << " +- " << er * s << std::endl;
                }
            }
            Style( g_raw, 0, true );
            g_raw -> Draw( "P SAME" );
            leg -> AddEntry( g_raw, "Main bunch, measured charge", "p" );
            for ( int ib = 0; ib < 3; ++ib )
            {
                Style( g_sc[ ib ], ib );
                g_sc[ ib ] -> Draw( "P SAME" );
                leg -> AddEntry( g_sc[ ib ], Form( "%s, #times payload scale", k_bunch[ ib ] ), "p" );
            }
        }
        leg -> Draw();
        PlotUtils::DrawLabel( PlotUtils::kInternal, { k_auau, Form( "Run %d, PPG-14 event selection", k_runs[ irun ] ) } );
        gPad -> RedrawAxis();
        PlotUtils::Save( c, outdir + "/mbd_charge_edge_vs_z_auau.pdf" );
    }

    // ---------------------------------------------------------------- 6: calorimeter quantities per class, outside / inside
    {
        auto * c = new TCanvas( "c_calo", "", 500, 500 );
        Frame( "fr_calo", ";Centrality [%];Ratio to |z| < 10 cm", 0., 80., 0.80, 1.25 );
        PlotUtils::DrawUnity( 0., 80. );
        auto * leg = PlotUtils::MakeLegend( 0.36, 0.58, 0.93, 0.74, 0.033 );
        auto * p_et = dynamic_cast< TProfile2D * >( f_aa -> Get( "p2_etmov3_ba" ) );
        auto * h_m = dynamic_cast< TH3D * >( f_aa -> Get( "h3_mom_a_all_r04" ) );
        if ( p_et && h_m )
        {
            // z ranges: negative side 13..22 is -60..-10 (bins of 5 cm: 1..10), inside 11..14, positive 15..24
            const int k_y1[ 2 ] = { 1, 15 };
            const int k_y2[ 2 ] = { 10, 24 };
            const double k_zr1[ 2 ] = { -60., 10. };
            const double k_zr2[ 2 ] = { -10., 60. };
            const char * k_side[ 2 ] = { "#minus60 < z < #minus10 cm", "10 < z < 60 cm" };
            for ( int is = 0; is < 2; ++is )
            {
                auto * g_et = new TGraphErrors();
                auto * g_sg = new TGraphErrors();
                for ( int ic = 0; ic < 8; ++ic )
                {
                    const auto in = ProfMean( p_et, ic * 10 + 1, ic * 10 + 10, -10., 10., false );
                    const auto out = ProfMean( p_et, ic * 10 + 1, ic * 10 + 10, k_zr1[ is ], k_zr2[ is ], false );
                    const Mom m_in = GetMom( h_m, ic * 10 + 1, ic * 10 + 10, 11, 14 );
                    const Mom m_out = GetMom( h_m, ic * 10 + 1, ic * 10 + 10, k_y1[ is ], k_y2[ is ] );
                    if ( in.first <= 0. || m_in.sigma() <= 0. ) { continue; }
                    const double r_et = out.first / in.first;
                    const double e_et = r_et * std::hypot( out.second / out.first, in.second / in.first );
                    const double r_sg = m_out.sigma() / m_in.sigma();
                    const double e_sg = r_sg * std::hypot( m_out.err() / m_out.sigma(), m_in.err() / m_in.sigma() );
                    const double x = ic * 10. + 5.;
                    g_et -> SetPoint( ic, x - 1.5 + 1.0 * is, r_et );
                    g_et -> SetPointError( ic, 0., e_et );
                    g_sg -> SetPoint( ic, x + 0.5 + 1.0 * is, r_sg );
                    g_sg -> SetPointError( ic, 0., e_sg );
                    std::cout << "NUM calo side " << is << " class " << ic * 10 << " sumET in " << in.first << " out " << out.first << " ratio " << r_et << " +- " << e_et
                              << " sigma in " << m_in.sigma() << " out " << m_out.sigma() << " ratio " << r_sg << " +- " << e_sg << std::endl;
                }
                Style( g_et, is, true );
                Style( g_sg, is, false );
                g_et -> Draw( "P SAME" );
                g_sg -> Draw( "P SAME" );
                leg -> AddEntry( g_et, Form( "< #Sigma E_{T} >, %s", k_side[ is ] ), "p" );
                leg -> AddEntry( g_sg, Form( "#sigma( #delta E_{T} ), %s", k_side[ is ] ), "p" );
            }
        }
        leg -> Draw();
        PlotUtils::DrawLabel( PlotUtils::kInternal, { k_auau, "Random cones R = 0.4, #rho method with flow" }, 0.20, 0.88, 0.038 );
        gPad -> RedrawAxis();
        PlotUtils::Save( c, outdir + "/calo_outside_over_inside_auau.pdf" );
    }

    // ---------------------------------------------------------------- 7: width at fixed calorimeter sum E_T
    {
        auto * c = new TCanvas( "c_fixedet", "", 500, 700 );
        const auto pads = PlotUtils::MakeRatioPads( c );
        auto * h_m = dynamic_cast< TH3D * >( f_aa -> Get( "h3_momet_r04" ) );
        pads.first -> cd();
        pads.first -> SetTopMargin( 0.07 );
        auto * fr = Frame( "fr_fixedet", ";;#sigma( #delta E_{T} ) [GeV]", 0., 900., 0., 9.5 );
        fr -> GetXaxis() -> SetLabelSize( 0. );
        auto * leg = PlotUtils::MakeLegend( 0.45, 0.10, 0.90, 0.28, 0.05 );
        auto * g_in = new TGraphErrors();
        auto * g_out = new TGraphErrors();
        auto * g_r = new TGraphErrors();
        double sw = 0.;
        double swr = 0.;
        double chi2 = 0.;
        int npt = 0;
        if ( h_m )
        {
            // merge 5 bins of 10 GeV; inside |z| < 10 cm is y bins 11..14
            for ( int i = 0; i < 26; ++i )
            {
                const int x1 = i * 5 + 1;
                const int x2 = i * 5 + 5;
                Mom m_in = GetMom( h_m, x1, x2, 11, 14 );
                Mom m_out = GetMom( h_m, x1, x2, 1, 10 );
                const Mom m_pos = GetMom( h_m, x1, x2, 15, 24 );
                m_out.n += m_pos.n;
                m_out.s1 += m_pos.s1;
                m_out.s2 += m_pos.s2;
                if ( m_in.n < 2000. || m_out.n < 2000. ) { continue; }
                const double x = 50. * i + 25.;
                g_in -> SetPoint( g_in -> GetN(), x, m_in.sigma() );
                g_in -> SetPointError( g_in -> GetN() - 1, 0., m_in.err() );
                g_out -> SetPoint( g_out -> GetN(), x, m_out.sigma() );
                g_out -> SetPointError( g_out -> GetN() - 1, 0., m_out.err() );
                const double r = m_out.sigma() / m_in.sigma();
                const double er = r * std::hypot( m_out.err() / m_out.sigma(), m_in.err() / m_in.sigma() );
                g_r -> SetPoint( g_r -> GetN(), x, r );
                g_r -> SetPointError( g_r -> GetN() - 1, 0., er );
                sw += 1. / ( er * er );
                swr += r / ( er * er );
                ++npt;
                std::cout << "NUM fixedet " << x << " in " << m_in.sigma() << " out " << m_out.sigma() << " ratio " << r << " +- " << er << std::endl;
            }
            const double mean = swr / sw;
            for ( int i = 0; i < g_r -> GetN(); ++i ) { chi2 += std::pow( ( g_r -> GetY()[ i ] - mean ) / g_r -> GetEY()[ i ], 2 ); }
            std::cout << "NUM fixedet mean ratio " << mean << " +- " << 1. / std::sqrt( sw ) << " chi2 " << chi2 << " / " << npt - 1 << std::endl;
        }
        Style( g_in, 0 );
        Style( g_out, 1, true );
        g_in -> Draw( "P SAME" );
        g_out -> Draw( "P SAME" );
        leg -> AddEntry( g_in, "|z| < 10 cm", "p" );
        leg -> AddEntry( g_out, "10 < |z| < 60 cm", "p" );
        leg -> Draw();
        PlotUtils::DrawLabel( PlotUtils::kInternal, { k_auau, "Random cones R = 0.4", "#rho method with flow" }, 0.20, 0.88, 0.05, 0.065 );
        gPad -> RedrawAxis();
        pads.second -> cd();
        auto * fr2 = Frame( "fr_fixedet_r", ";#Sigma E_{T} ( |#eta| < 0.6 ) [GeV];Outside / inside", 0., 900., 0.94, 1.06 );
        PlotUtils::StyleRatioAxes( fr2, "Outside / inside", 0.94, 1.06 );
        fr2 -> GetXaxis() -> SetNdivisions( 507 );
        PlotUtils::DrawUnity( 0., 900. );
        Style( g_r, 0 );
        g_r -> Draw( "P SAME" );
        gPad -> RedrawAxis();
        PlotUtils::Save( c, outdir + "/width_fixed_sumet_auau.pdf" );
    }

    // ---------------------------------------------------------------- 8: 0-10 % share in the other samples
    {
        auto * c = new TCanvas( "c_samples", "", 500, 500 );
        Frame( "fr_samples", ";z_{MBD} [cm];0-10 % share among 0-80 % / flat", -60., 60., 0.4, 2.8 );
        PlotUtils::DrawUnity( -60., 60. );
        auto * leg = PlotUtils::MakeLegend( 0.20, 0.59, 0.80, 0.68, 0.035 );
        leg -> SetNColumns( 2 );
        TFile * k_f[ 4 ] = { f_aa, f_aah, f_oo, f_ooh };
        const char * k_name[ 4 ] = { "Au+Au data", "Au+Au HIJING", "O+O data", "O+O HIJING" };
        const bool k_open[ 4 ] = { false, true, false, true };
        const int k_col[ 4 ] = { 0, 0, 2, 2 };
        for ( int i = 0; i < 4; ++i )
        {
            if ( !k_f[ i ] ) { continue; }
            auto * hh = dynamic_cast< TH3D * >( k_f[ i ] -> Get( "h3_cent_z_b" ) );
            if ( !hh ) { continue; }
            auto * h = Share( hh, 1, 10, 1, 3, Form( "h_samples_%d", i ) );
            Style( h, k_col[ i ], k_open[ i ] );
            h -> Draw( "PE SAME" );
            leg -> AddEntry( h, k_name[ i ], "p" );
            for ( const int w : { 5, 10 } )
            {
                const auto a = ShareRange( hh, 1, w, 1, 3, 0., 10., true );
                const auto b = ShareRange( hh, 1, w, 1, 3, 25., 40., true );
                const auto d = ShareRange( hh, 1, w, 1, 3, 10., 60., true );
                std::cout << "NUM sample " << k_name[ i ] << " 0-" << w << " |z|<10 " << a.first << " +- " << a.second << " 25-40 " << b.first << " +- " << b.second
                          << " 10-60 " << d.first << " +- " << d.second << " events " << hh -> Integral( 1, 100, 1, 120, 1, 3 ) << std::endl;
            }
        }
        leg -> Draw();
        PlotUtils::DrawLabel( PlotUtils::kInternal, { "Au+Au and O+O #sqrt{s_{NN}} = 200 GeV", "Centrality 0-10 %", "Main and #pm5 ns bunches" } );
        gPad -> RedrawAxis();
        PlotUtils::Save( c, outdir + "/share_0-10_samples.pdf" );
    }

    return 0;
}

#endif  // _PLOT_ZDEP_V2_C_
