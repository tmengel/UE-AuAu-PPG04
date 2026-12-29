// PPG04Stitch.C
// Leading truth-jet pT spectra of the simulation Jet samples for the cross-section stitching check.
// Input: the simulation trees of one sample ( <treedir>/<sample>/ppg04tree_sim*_<sample>_NNNNN.root, tree T ),
// read directly ( only the truth-jet pT branches are enabled, so no scratch copy ). Output: one file with
// h_lead_r03 and h_lead_r04 ( leading truth jet of the event, 1 GeV bins, unweighted counts ), h_all_r04 ( all
// truth jets ) and h_nevt ( events read, also those without a truth jet ). The cross-section weight sigma / N is
// applied in plot_stitch.C so that the cross sections can be changed without a new pass.
// R = 0.3 is kept next to R = 0.4 because the ppg14 thresholds ( 14 / 20 / 32 GeV ) are defined on R = 0.3.
#ifndef _PPG04_STITCH_C_
#define _PPG04_STITCH_C_

#include <TChain.h>
#include <TFile.h>
#include <TH1D.h>
#include <TSystem.h>

#include <iostream>
#include <string>
#include <vector>

int PPG04Stitch( const std::string & treedir = "",
                 const std::string & sample  = "Jet10",
                 const std::string & outfile = "stitch.root",
                 const int first_file        = 0,
                 const int n_files           = 20 )
{
    auto * chain = new TChain( "T" );
    int n_added = 0;
    for ( int i = first_file; i < first_file + n_files; ++i )
    {
        for ( const std::string & stem : { std::string( "ppg04tree_sim_" ), std::string( "ppg04tree_sim_oo_" ) } )
        {
            const std::string name = treedir + "/" + sample + "/" + stem + sample + Form( "_%05d.root", i );
            if ( !gSystem -> AccessPathName( name.c_str() ) )
            {
                chain -> Add( name.c_str() );
                ++n_added;
            }
        }
    }
    if ( n_added == 0 )
    {
        std::cout << "PPG04Stitch - no tree files for " << sample << " in " << treedir << std::endl;
        return 1;
    }

    std::vector< float > * r03_pt { nullptr };
    std::vector< float > * r04_pt { nullptr };
    chain -> SetBranchStatus( "*", 0 );
    // the Au+Au trees have no R = 0.3 truth jets: h_lead_r03 stays empty there
    const bool has_r03 = chain -> GetBranch( "jet_truth_r03_pt" ) != nullptr;
    if ( has_r03 )
    {
        chain -> SetBranchStatus( "jet_truth_r03_pt", 1 );
        chain -> SetBranchAddress( "jet_truth_r03_pt", &r03_pt );
    }
    chain -> SetBranchStatus( "jet_truth_r04_pt", 1 );
    chain -> SetBranchAddress( "jet_truth_r04_pt", &r04_pt );

    auto * fout = TFile::Open( outfile.c_str(), "RECREATE" );
    if ( !fout || fout -> IsZombie() )
    {
        std::cout << "PPG04Stitch - cannot write " << outfile << std::endl;
        return 1;
    }
    auto * h_lead_r03 = new TH1D( "h_lead_r03", ";leading truth jet p_{T} (R = 0.3) [GeV];Events / 1 GeV", 100, 0.0, 100.0 );
    auto * h_lead_r04 = new TH1D( "h_lead_r04", ";leading truth jet p_{T} (R = 0.4) [GeV];Events / 1 GeV", 100, 0.0, 100.0 );
    auto * h_all_r04  = new TH1D( "h_all_r04", ";truth jet p_{T} (R = 0.4) [GeV];Jets / 1 GeV", 100, 0.0, 100.0 );
    auto * h_nevt     = new TH1D( "h_nevt", ";;Events", 1, 0.0, 1.0 );

    const Long64_t n_entries = chain -> GetEntries();
    for ( Long64_t i = 0; i < n_entries; ++i )
    {
        chain -> GetEntry( i );
        h_nevt -> Fill( 0.5 );
        float lead3 = -1.0;
        if ( has_r03 )
        {
            for ( const auto & pt : *r03_pt ) { if ( pt > lead3 ) { lead3 = pt; } }
        }
        float lead4 = -1.0;
        for ( const auto & pt : *r04_pt )
        {
            h_all_r04 -> Fill( pt );
            if ( pt > lead4 ) { lead4 = pt; }
        }
        if ( lead3 > 0.0 ) { h_lead_r03 -> Fill( lead3 ); }
        if ( lead4 > 0.0 ) { h_lead_r04 -> Fill( lead4 ); }
    }
    fout -> Write();
    fout -> Close();
    std::cout << "PPG04Stitch - OK " << sample << " " << n_added << " files, " << n_entries << " events. Wrote " << outfile << std::endl;
    return 0;
}

#endif
