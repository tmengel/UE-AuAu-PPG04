// PPG04PartnerSumEt.C
//
// E'_T of the HIJING event of an O+O Jet-sample event taken from its min-bias partner event ( 2026-12-29 ).
// The Jet and the min-bias HIJING DSTs of one run 35 segment hold the same HIJING event ( same evtseq, same impact
// parameter ), and the min-bias tree is the reconstruction of that HIJING event alone: its reconstructed E'_T
// ( x_raw of the summary file ) is the quantity the PPG-14 weight needs, with no truth -> reco map in between.
// About 90 % of the Jet events have a partner in the min-bias tree; the rest ( the HIJING event alone fails the
// min-bias selection ) keep the mapped value of PPG04TruthRecoMap_v2.C.
//
// Inputs:  mfile    tree "M" of PPG04TruthRecoMap_v2.C ( apply mode ) for the Jet summary file
//          xfile    summary file of the Jet tree ( tree "X", PPG04SumEtFriend_v2.C ), same order as "M"
//          partner  summary file of the min-bias HIJING tree with the same index
// Output:  outfile  tree "M" with the same branches ( readable by PPG04Hists_v4.C and PPG04WeightInput_v2.C ):
//                   x_map = partner x_raw where a partner with the same evtseq and impact parameter exists
//                   ( cls_src = 2 ), else unchanged; x_mapped keeps the mapped value; h2_partner_map compares both.
// Run:     root -l -b -q 'macros/analysis/PPG04PartnerSumEt.C+("m.root","x.root","partner.root","out.root")'

#ifndef _PPG04PARTNERSUMET_C_
#define _PPG04PARTNERSUMET_C_

#include <TFile.h>
#include <TH2D.h>
#include <TTree.h>

#include <cmath>
#include <iostream>
#include <map>
#include <string>
#include <utility>

int PPG04PartnerSumEt( const std::string & mfile   = "m.root",
                       const std::string & xfile   = "x.root",
                       const std::string & partner = "partner.root",
                       const std::string & outfile = "m_partner.root" )
{
    auto * f_m = TFile::Open( mfile.c_str() );
    auto * f_x = TFile::Open( xfile.c_str() );
    auto * f_p = TFile::Open( partner.c_str() );
    if ( !f_m || f_m -> IsZombie() || !f_x || f_x -> IsZombie() || !f_p || f_p -> IsZombie() )
    {
        std::cout << "PPG04PartnerSumEt - cannot open an input" << std::endl;
        return 1;
    }
    auto * M = dynamic_cast< TTree * >( f_m -> Get( "M" ) );
    auto * X = dynamic_cast< TTree * >( f_x -> Get( "X" ) );
    auto * P = dynamic_cast< TTree * >( f_p -> Get( "X" ) );
    if ( !M || !X || !P || M -> GetEntries() != X -> GetEntries() )
    {
        std::cout << "PPG04PartnerSumEt - missing tree or different length of M and X" << std::endl;
        return 1;
    }

    int p_evtseq = 0;
    float p_x = 0;
    float p_b = 0;
    P -> SetBranchAddress( "evtseq", &p_evtseq );
    P -> SetBranchAddress( "x_raw", &p_x );
    P -> SetBranchAddress( "sim_b", &p_b );
    std::map< int, std::pair< float, float > > index;
    for ( Long64_t i = 0; i < P -> GetEntries(); ++i )
    {
        P -> GetEntry( i );
        if ( index.count( p_evtseq ) )
        {
            std::cout << "PPG04PartnerSumEt - repeated evtseq " << p_evtseq << " in the partner file" << std::endl;
            return 1;
        }
        index[ p_evtseq ] = { p_x, p_b };
    }

    int evtseq = 0;
    int segment = 0;
    int matched = 0;
    int cls = 0;
    int cls_src = 0;
    float x_map = 0;
    float x_mean = 0;
    float x_mapped = 0;
    M -> SetBranchAddress( "evtseq", &evtseq );
    M -> SetBranchAddress( "segment", &segment );
    M -> SetBranchAddress( "matched", &matched );
    M -> SetBranchAddress( "x_map", &x_map );
    M -> SetBranchAddress( "x_mean", &x_mean );
    M -> SetBranchAddress( "cls", &cls );
    M -> SetBranchAddress( "cls_src", &cls_src );
    int x_evtseq = 0;
    float x_b = 0;
    X -> SetBranchAddress( "evtseq", &x_evtseq );
    X -> SetBranchAddress( "sim_b", &x_b );

    auto * f_out = TFile::Open( outfile.c_str(), "RECREATE" );
    auto * O = new TTree( "M", "E'_T of the HIJING event: partner event, else map" );
    O -> Branch( "evtseq", &evtseq, "evtseq/I" );
    O -> Branch( "segment", &segment, "segment/I" );
    O -> Branch( "matched", &matched, "matched/I" );
    O -> Branch( "x_map", &x_map, "x_map/F" );
    O -> Branch( "x_mean", &x_mean, "x_mean/F" );
    O -> Branch( "cls", &cls, "cls/I" );
    O -> Branch( "cls_src", &cls_src, "cls_src/I" );
    O -> Branch( "x_mapped", &x_mapped, "x_mapped/F" );
    auto * h2 = new TH2D( "h2_partner_map", ";mapped #Sigma E'_{T} [GeV];partner #Sigma E'_{T} [GeV]", 150, 0, 300, 150, 0, 300 );

    Long64_t n_partner = 0;
    for ( Long64_t i = 0; i < M -> GetEntries(); ++i )
    {
        M -> GetEntry( i );
        X -> GetEntry( i );
        if ( x_evtseq != evtseq )
        {
            std::cout << "PPG04PartnerSumEt - M and X out of order at entry " << i << std::endl;
            return 1;
        }
        x_mapped = x_map;
        const auto it = index.find( evtseq );
        if ( it != index.end() && std::abs( it -> second.second - x_b ) < 1e-3 )
        {
            h2 -> Fill( x_mapped, it -> second.first );
            x_map = it -> second.first;
            cls_src = 2;
            ++n_partner;
        }
        O -> Fill();
    }
    f_out -> Write();
    std::cout << "PPG04PartnerSumEt - OK entries " << O -> GetEntries() << " partner " << n_partner << " corr " << h2 -> GetCorrelationFactor()
              << " mean partner / mapped " << h2 -> GetMean( 2 ) << " / " << h2 -> GetMean( 1 ) << " rms " << h2 -> GetRMS( 2 ) << " / " << h2 -> GetRMS( 1 ) << std::endl;
    f_out -> Close();
    return 0;
}

#endif
