// PPG04TruthKappaFit_v2.C: reads the output of PPG04TruthKappa_v2 ( category dec = pi0 and eta -> gamma gamma decayed; generator-level HIJING ) and prints, per particle
// category, the independent-source value sum e^2 / sum e and the slope of Var( delta ) against the mean cone energy.
// Input: kappa_<system>.root. Output: text ( CAT and KAPPA lines ).
#ifndef _PPG04_TRUTH_KAPPA_FIT_V2_C_
#define _PPG04_TRUTH_KAPPA_FIT_V2_C_
void PPG04TruthKappaFit_v2( const char * fn = "t.root", double bmax_fit = 20 )
{
    auto * f = TFile::Open( fn );
    auto * h_ev = (TH1 *) f -> Get( "h_events" );
    std::cout << "events " << h_ev -> Integral() << std::endl;
    for ( const char * cat : { "all", "ch", "ph", "dec" } )
    {
        auto * h_n = (TH1 *) f -> Get( Form( "h_n_%s", cat ) );
        auto * h_e = (TH1 *) f -> Get( Form( "h_e_%s", cat ) );
        auto * h_e2 = (TH1 *) f -> Get( Form( "h_e2_%s", cat ) );
        std::cout << "CAT " << cat << "  <e> = " << h_e -> Integral() / h_n -> Integral()
                  << "  kappa_indep = " << h_e2 -> Integral() / h_e -> Integral() << "  by b (4 fm steps):";
        for ( int b = 1; b <= 40; b += 8 )
        {
            const double e = h_e -> Integral( b, b + 7 );
            if ( e > 0 ) { std::cout << Form( "  %.3f", h_e2 -> Integral( b, b + 7 ) / e ); }
        }
        std::cout << std::endl;
        for ( int r : { 2, 4, 6 } )
        {
            auto * p_c = (TProfile *) f -> Get( Form( "p_cone_%s_r%02d", cat, r ) );
            auto * p_d = (TProfile *) f -> Get( Form( "p_delta_%s_r%02d", cat, r ) );
            auto * g = new TGraphErrors();
            for ( int b = 1; b <= p_c -> GetNbinsX(); ++b )
            {
                const double n = p_d -> GetBinEntries( b );
                if ( n < 200 || p_c -> GetBinCenter( b ) > bmax_fit ) { continue; }
                const double rms = p_d -> GetBinError( b );   // option S
                const int i = g -> GetN();
                g -> SetPoint( i, p_c -> GetBinContent( b ), rms * rms );
                g -> SetPointError( i, 0, rms * rms * std::sqrt( 2. / n ) );
            }
            TF1 line( "line", "[0]+[1]*x", 0, 1e4 );
            g -> Fit( &line, "Q0" );
            TF1 quad( "quad", "[0]+[1]*x+[2]*x*x", 0, 1e4 );
            g -> Fit( &quad, "Q0" );
            double x0, y0, x1, y1;
            g -> GetPoint( 0, x0, y0 );
            g -> GetPoint( g -> GetN() - 1, x1, y1 );
            std::cout << Form( "KAPPA %s r%02d  npts %d  slope %.3f +- %.3f  offset %.3f  chi2/ndf %.1f/%d | quad: lin %.3f curv %.4f | var/mean central %.3f (mu %.1f) peripheral %.3f (mu %.2f)",
                               cat, r, g -> GetN(), line.GetParameter( 1 ), line.GetParError( 1 ), line.GetParameter( 0 ), line.GetChisquare(), line.GetNDF(),
                               quad.GetParameter( 1 ), quad.GetParameter( 2 ), y0 / x0, x0, y1 / x1, x1 ) << std::endl;
        }
    }
}
#endif
