// PPG04EqualEnergy.C
// Cone width at equal mean cone energy: ratio O+O / Au+Au data, and HIJING / data for each system. The variance
// against the mean raw cone E_T ( one point per centrality percentile, PaperFine::VarMu ) is interpolated linearly
// in the denominator sample; energies outside the range of either sample are skipped. Also s, kappa and lambda of
// the fit sigma^2 = s^2 + kappa E + lambda E^2 below a maximum energy.
// Input: merged PPG04Hists files hists_{auau_data,oo_data,auau_hijing,oo_nopileup}.root in indir.
// Output: lines starting with EQE.
#ifndef _PPG04_EQUAL_ENERGY_C_
#define _PPG04_EQUAL_ENERGY_C_

#include "../plotting/plot_paper_fine.C"

int PPG04EqualEnergy( const std::string & indir = "." )
{
    const std::vector< std::string > keys = { "auau_data", "oo_data", "auau_hijing", "oo_nopileup" };
    std::vector< TFile * > files;
    for ( const auto & k : keys )
    {
        auto * f = TFile::Open( ( indir + "/hists_" + k + ".root" ).c_str() );
        if ( !f || f -> IsZombie() ) { return 1; }
        files.push_back( f );
    }
    const std::vector< std::pair< int, int > > pairs = { { 1, 0 }, { 2, 0 }, { 3, 1 } };
    const std::vector< double > energies = { 0.1, 0.25, 0.5, 1., 1.3, 2., 2.8, 4., 6., 10., 15., 20., 30., 40., 60., 80. };
    for ( const int radius : { 2, 4, 6 } )
    {
        std::vector< TGraphErrors * > g;
        for ( auto * f : files )
        {
            auto * graph = PaperFine::VarMu( f, "rho", radius, 90 );
            if ( !graph ) { return 1; }
            graph -> Sort();
            g.push_back( graph );
        }
        for ( const auto & p : pairs )
        {
            std::cout << "EQE R = 0." << radius << " " << keys[ p.first ] << " / " << keys[ p.second ] << ":";
            for ( const double e : energies )
            {
                bool inside = true;
                for ( const int i : { p.first, p.second } )
                {
                    inside = inside && e >= g[ i ] -> GetPointX( 0 ) && e <= g[ i ] -> GetPointX( g[ i ] -> GetN() - 1 );
                }
                if ( inside ) { std::cout << Form( " %.2f: %.3f", e, std::sqrt( g[ p.first ] -> Eval( e ) / g[ p.second ] -> Eval( e ) ) ); }
            }
            std::cout << std::endl;
        }
        for ( unsigned int i = 0; i < 4; ++i )
        {
            std::cout << Form( "EQE R = 0.%d %-12s range %.2f - %.2f GeV", radius, keys[ i ].c_str(), g[ i ] -> GetPointX( 0 ), g[ i ] -> GetPointX( g[ i ] -> GetN() - 1 ) );
            for ( int j = 0; j < g[ i ] -> GetN(); ++j ) { g[ i ] -> SetPointError( j, 0, 0.01 * g[ i ] -> GetPointY( j ) ); }
            for ( const double emax : { 6., 1000. } )
            {
                TF1 f( "f_eqe", emax < 100. ? "[0]*[0]+[1]*x" : "[0]*[0]+[1]*x+[2]*x*x", 0, emax );
                f.SetParameters( 1., 0.5, 0. );
                g[ i ] -> Fit( &f, "QNR" );
                std::cout << Form( " | s %.3f kappa %.3f", std::fabs( f.GetParameter( 0 ) ), f.GetParameter( 1 ) );
                if ( emax > 100. )
                {
                    const double x = g[ i ] -> GetPointX( g[ i ] -> GetN() - 1 );
                    std::cout << Form( " lambda %.5f, share at the largest energy %.3f", f.GetParameter( 2 ), f.GetParameter( 2 ) * x * x / f.Eval( x ) );
                }
            }
            std::cout << std::endl;
        }
    }
    for ( auto * f : files ) { f -> Close(); }
    return 0;
}

#endif  // _PPG04_EQUAL_ENERGY_C_
