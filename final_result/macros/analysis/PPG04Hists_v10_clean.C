// CLEAN-CONE VERSION ( 2027-01-01 ): copy of PPG04Hists_v9_hotmask.C with one change: a random cone that contains a
// masked tower ( production mask or the PPG04_HOTMASK list ) is skipped, so h2_rc, h2_rcshuf, h2x_rc, h2x_rcshuf,
// the mult set and p_rc_ntow / p_rc_nfired hold full-area cones only ( h2_rcclean is then identical to h2_rc ).
// O+O default from 2027-01-01 ( Tanner ): zeroing the hot towers lowers the width through the lost area, full-area
// cones do not. h_rc_all counts all thrown cones, h_rc_masked the skipped ones. Windows and towers as in v9.
// HOTMASK VERSION ( 2026-12-31 ): copy of the macro named below with one change: the towers listed in the file named by
// the environment variable PPG04_HOTMASK ( lines "layer ieta iphi", calib/oo/hotmask_emcal_v1.txt ) are set to
// tower_good = 0 after every GetEntry, so cones, windows, tower profiles and correlators treat them exactly as the
// towers masked in the production ( skipped, no area correction ). The event activity E'_T ( sum-E_T axis, event
// weights ) keeps the production mask ( tower_good_all ), so the weight files stay valid. The UE estimates stored in
// the tree ( rho, iterative ) were computed with the hot towers included: not redone here. The macro stops if
// PPG04_HOTMASK is not set. The stored-cone count check reports mismatches by construction.
//
// PPG04Hists_v10_clean.C ( 2026-12-29 ): PPG04Hists_v7.C with the centrality axis corrected.
// Centrality fix: cent_bin of CentralityReco is 1-100 ( 1 = most central percentile ). v2-v7 treated it as
// 0-based, so every class was one percentile too peripheral. Here: valid range 1-100,
// all centrality axes filled at cent_bin - 0.5 ( bin cent_bin ). Outputs need no PPG04CentShift.C.
// Nothing else is changed.
// Event weights: the weight files in calib/ were derived from uncorrected histograms, so the weight of an event with
// cent_bin sits in x bin cent_bin + 1 there. weights_old_convention = true ( default ) reads that bin, which is the
// weight derived for the same events; cent_bin = 100 then reads the overflow ( weight 0: v2-v7 dropped these events
// as well ). With a weight file derived from corrected histograms pass false.
//
#ifndef _PPG04HISTS_V10_CLEAN_C_
#define _PPG04HISTS_V10_CLEAN_C_

// v7 ( 2026-12-29 ): as v3 ( not v4-v6 ); with scale_towers = true the tower E_T of every set is multiplied by the layer
// scale of the sum-E_T axis ( data-footing towers ), so cones, windows and tower profiles of the simulation are
// on the footing on which the event weight is defined. The stored-cone check h_rc_check_* is then meaningless.
// PPG04Hists_v10_clean.C -- v3 of the histogram pass ( 2026-12-23; v2 stays as the hists_v002 pass used it ).
// Change against v2: simulation event weights applied when filling, as in PPG-14. A simulated event stays in
// its own centrality class and every fill ( except h_events and h2_weight_cent ) carries
//   w = w_z( cent, z_vtx ) * w_x( cent, E'_T )      from the weight file of PPG04Weights.C ( h2_zweight, h2_xweight ),
// the data / simulation ratios of z_vtx and of E'_T inside the class. E'_T ( also the x axis of h_sumet,
// h2x_*, p_towx_*, p_winsigx_* ) is built from the HIJING-only towers ( set "hij" ) when the tree has them, so
// the embedded PYTHIA jet does not enter the event activity; otherwise from the raw towers. Sumw2 is on when
// a weight file is given. Without a weight file ( data, overlay ) every weight is 1.
// The text below is the v2 description; its item 3 ( text-file z weight ) is replaced by the above.
//
// v2 description: v2 of PPG04Hists.C ( 2026-12-22, the v1 macro stays as the hists_v001 pass used it ).
// Changes:
//   1. ncones ( default 10 ) random cones per event and radius, thrown here on the stored tower maps: cone 0
//      is the stored axis ( checked against the stored sums ), the others have phi uniform and eta uniform in
//      the stored valid range [ rc_eta_min, rc_eta_max ] of the event. Cones of one event are correlated:
//      the bin errors of the cone histograms are not sqrt( N ).
//   2. Sum-E_T axis for the PPG22-style comparison of simulation with data: x = sum_L scale_L * ( raw E_T of
//      the good towers of layer L ), the data-footing E'_T ( scales 1 for data ). h2_sumet_cent ( centrality,
//      x ); cones h2x_rc / h2x_rcshuf_<set>_r0X, towers p_towx_<set>_<layer|sum> and windows
//      p_winsigx_<set>_<n>x<m> against x instead of centrality. A simulation distribution for the data
//      centrality class c is then sum_x n_data,c( x ) / n_sim( x ) * h2x_sim( x, . ) at the plot stage, the
//      simulation's own centrality is not used ( as ppg14 rc_tail_compare_v1.C ).
//   3. Event weight w( z_vtx ) from a text file ( lines "z_low z_high weight", 1 cm bins from -60 cm ) for
//      simulation; all fills except h_events are weighted. No Sumw2: bin errors are those of unweighted fills.
//   h_config keeps the arguments ( summed by hadd: divide by the "jobs" bin ).
//
// One pass over PPG04Treev1 trees: every histogram of the random-cone and
// calorimeter-window analyses and of the block validation.
//
// Input:  one tree file, or a text file with one tree file per line (tree "T", geometry tree "geom").
// Output: one histogram file with directories z60 ( |z| < 60 cm, all tree events ) and z10 ( |z| < 10 cm ).
//         hadd the outputs of a block, then run the fit and plot macros on the sum.
//
// Centrality axis: cent_bin - 0.5 ( cent_bin = 1-100, 1 = most central percentile ), 100 bins. Events without centrality are counted
// in h_events and skipped. All energies are tower E_T = E / cosh( eta ), eta seen from the event vertex.
//
// Random cones ( one stored axis per event and radius, see PPG04Treev1.h ):
//   h2_rc_<set>_r0X      delta E_T = sum of the three layers in the cone; sets raw, rho, sub1, rhonf, sub1fl
//                        as stored in the tree, and "mult" = raw - sum_L rho_L * N_L ( rho_L per tower )
//   h2_rcshuf_<set>_r0X  the same cone with the tower positions randomized inside each layer: for N_L
//                        towers in the cone, N_L distinct good towers of that layer drawn at random
//                        ( each keeps its own E_T ). Statistical limit without spatial correlations.
//   h2_rc / h2_rcshuf use every valid cone: the sums run over the good towers only. Eight towers are
//   masked in Au+Au ( 1 EMCal, 2 IHCal, 5 OHCal ), so 60 % of the R = 0.4 cones contain one and dropping
//   them costs too much; h2_rcclean keeps only the cones without a masked tower as the cross-check.
//   h_rc_check_<set>     stored cone sum minus the sum recomputed here from the tower maps ( must be 0 )
//   p_rc_ntow / p_rc_nfired_r0X_<layer>  towers in the cone and towers with E != 0 ( profile, option S )
// Single towers ( inputs to the predicted sigma = sqrt( N ( sigma^2( E_T ) + <E_T>^2 ) ) ):
//   h2_tow_<set>_<layer|sum>, p_tow_<set>_<layer|sum> ( option S: exact mean and RMS ); "sum" is the
//   three layers of one ( ieta, iphi ) added, the natural constituent when layers are correlated.
// Calorimeter windows ( n x m towers in eta x phi of the three-layer sum, sliding in both directions,
//   periodic in phi; for n != m both orientations; windows with a masked tower dropped ):
//   h2_winsig_<set>_<n>x<m>   per-event standard deviation of the window E_T
//   p_winmean_<set>_<n>x<m>   per-event mean window E_T ( option S )
//   h2_windet_<set>_<n>x<m>   window E_T minus the event mean, every window ( only the sizes matched
//                             to R = 0.2 - 0.6; entries of one event are strongly correlated )
// Validation: vertex, centrality, MBD charge, bunch class, rho and calorimeter E_T per layer, v2 of the
//   rho background, jet spectra per set and radius ( |eta| < 1.1 - R ).
// Flow ( trees with sEPD event planes, events with ep_ok ): for n = 2, 3
//   p_epres_n<n>              cos n( Psi_S - Psi_N ): sub-event resolution of the sEPD planes
//   p_etcos_<set>_<layer>_n<n>  tower E_T cos n( phi - Psi_NS ), per good tower: the observed harmonic
//                             amplitude in GeV per tower; divided by p_towep_<set>_<layer> ( mean tower E_T
//                             of the same events ) it is the observed E_T-weighted v_n, before the
//                             resolution correction
//   p_etcos2_<set>_<layer>_n<n>  per-event mean of E_T cos n( phi - Psi_NS ) over the layer ( option S: its
//                             spread gives the event-by-event v_n fluctuation that enters sigma( delta E_T ) )

#include <TChain.h>
#include <TDirectory.h>
#include <TFile.h>
#include <TH1.h>
#include <TH2.h>
#include <TMath.h>
#include <TProfile.h>
#include <TRandom3.h>
#include <TString.h>
#include <TSystem.h>
#include <TTree.h>

#include <algorithm>
#include <cmath>
#include <cstring>
#include <sstream>
#include <fstream>
#include <functional>
#include <iostream>
#include <map>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

namespace PPG04V3
{
    constexpr int k_nlayers { 3 };
    constexpr int k_neta { 24 };
    constexpr int k_nphi { 64 };
    constexpr int k_nradii { 5 };
    constexpr int k_ncent { 100 };
    const float k_radii[ k_nradii ] = { 0.2, 0.3, 0.4, 0.5, 0.6 };
    const std::string k_layers[ k_nlayers ] = { "em", "ih", "oh" };
    const std::vector< std::string > k_all_sets = { "raw", "rho", "sub1", "rhonf", "sub1fl", "hij" };
    const std::vector< std::string > k_jet_labels = { "rho", "sub1", "rhonf", "sub1fl", "truth" };
    // window sizes ( eta x phi towers ); matched = same area as a cone of R = 0.2 ... 0.6
    const std::vector< std::pair< int, int > > k_windows = {
        { 1, 1 }, { 2, 2 }, { 3, 3 }, { 3, 4 }, { 4, 4 }, { 5, 5 }, { 5, 6 }, { 6, 6 }, { 7, 7 }, { 7, 8 },
        { 8, 8 }, { 9, 9 }, { 9, 10 }, { 10, 10 }, { 11, 11 }, { 11, 12 }, { 12, 12 } };
    const std::vector< std::pair< int, int > > k_matched = { { 3, 4 }, { 5, 6 }, { 7, 8 }, { 9, 10 }, { 11, 12 } };

    struct ZClass
    {
        std::string name {};
        float zmax { 60. };
        TDirectory * dir { nullptr };
        std::map< std::string, TH1 * > h {};
    };

    inline std::string radius_tag( const int iR )
    {
        return Form( "r%02d", static_cast< int >( std::lround( k_radii[ iR ] * 10 ) ) );
    }

    inline float dphi_wrap( const float a, const float b )
    {
        float d = a - b;
        while ( d > M_PI ) { d -= 2 * M_PI; }
        while ( d < -M_PI ) { d += 2 * M_PI; }
        return d;
    }

    // weighted fill of a TH2 or a TProfile through the base pointer
    inline void fill_xy( TH1 * hist, const double x, const double y, const double w )
    {
        if ( hist -> GetDimension() == 2 )
        {
            static_cast< TH2 * >( hist ) -> Fill( x, y, w );
        }
        else
        {
            static_cast< TProfile * >( hist ) -> Fill( x, y, w );
        }
    }
}  // namespace PPG04V3

int PPG04Hists_v10_clean( const std::string & infile       = "ppg04tree.root",
                   const std::string & outfile      = "ppg04hists.root",
                   const Long64_t max_events        = -1,
                   const std::string & weight_file  = "",
                   const std::string & sumet_scales = "1,1,1",
                   const int sumet_nbins            = 240,
                   const double sumet_max           = 2400.,
                   const int ncones                 = 10,
                   const std::string & jet_weight_file = "",
                   const bool scale_towers          = false,
                   const bool weights_old_convention = true )
{
    using namespace PPG04V3;

    // --- event weights ( PPG04Weights.C ) and sum-E_T footing
    TH2D * h2_zweight = nullptr;
    TH2D * h2_xweight = nullptr;
    if ( !weight_file.empty() )
    {
        auto * fw = TFile::Open( weight_file.c_str() );
        if ( !fw || fw -> IsZombie() )
        {
            std::cout << "PPG04Hists_v10_clean - cannot open " << weight_file << std::endl;
            return 1;
        }
        h2_zweight = dynamic_cast< TH2D * >( fw -> Get( "h2_zweight" ) );
        h2_xweight = dynamic_cast< TH2D * >( fw -> Get( "h2_xweight" ) );
        if ( !h2_zweight || !h2_xweight )
        {
            std::cout << "PPG04Hists_v10_clean - no h2_zweight / h2_xweight in " << weight_file << std::endl;
            return 1;
        }
        h2_zweight -> SetDirectory( nullptr );
        h2_xweight -> SetDirectory( nullptr );
        fw -> Close();
        // weighted fills: keep the sum of squared weights
        TH1::SetDefaultSumw2( true );
    }
    // Jet histograms: their data entries are jet events, not min-bias events, so the E'_T target differs.
    // h2_xweight of a second weight file ( PPG04Weights.C with target "jet" ) replaces w_x for the jet fills;
    // classes without a jet target ( weight 0 there ) keep the event weight.
    TH2D * h2_xweight_jet = nullptr;
    if ( h2_zweight && !jet_weight_file.empty() )
    {
        auto * fw = TFile::Open( jet_weight_file.c_str() );
        if ( !fw || fw -> IsZombie() )
        {
            std::cout << "PPG04Hists_v10_clean - cannot open " << jet_weight_file << std::endl;
            return 1;
        }
        h2_xweight_jet = dynamic_cast< TH2D * >( fw -> Get( "h2_xweight" ) );
        if ( !h2_xweight_jet )
        {
            std::cout << "PPG04Hists_v10_clean - no h2_xweight in " << jet_weight_file << std::endl;
            return 1;
        }
        h2_xweight_jet -> SetDirectory( nullptr );
        fw -> Close();
    }
    double scale[ k_nlayers ] = { 1, 1, 1 };
    {
        std::stringstream ss( sumet_scales );
        std::string item;
        int n = 0;
        while ( std::getline( ss, item, ',' ) && n < k_nlayers )
        {
            scale[ n++ ] = std::stod( item );
        }
        if ( n != k_nlayers || ncones < 1 || sumet_nbins < 1 )
        {
            std::cout << "PPG04Hists_v10_clean - bad arguments" << std::endl;
            return 1;
        }
    }

    // --- input
    std::vector< std::string > files;
    if ( infile.size() > 5 && infile.substr( infile.size() - 5 ) == ".root" )
    {
        files.push_back( infile );
    }
    else
    {
        std::ifstream list( infile );
        std::string line;
        while ( std::getline( list, line ) )
        {
            if ( !line.empty() ) { files.push_back( line ); }
        }
    }
    if ( files.empty() )
    {
        std::cout << "PPG04Hists_v10_clean - no input files in " << infile << std::endl;
        return 1;
    }
    auto * f0 = TFile::Open( files[ 0 ].c_str() );
    if ( !f0 || f0 -> IsZombie() )
    {
        std::cout << "PPG04Hists_v10_clean - cannot open " << files[ 0 ] << std::endl;
        return 1;
    }
    auto * geom = dynamic_cast< TTree * >( f0 -> Get( "geom" ) );
    if ( !geom || geom -> GetEntries() != k_nlayers * k_neta * k_nphi )
    {
        std::cout << "PPG04Hists_v10_clean - no usable geom tree in " << files[ 0 ] << std::endl;
        return 1;
    }
    static float geom_r[ k_nlayers ][ k_neta ][ k_nphi ];
    static float geom_z[ k_nlayers ][ k_neta ][ k_nphi ];
    static float geom_phi[ k_nlayers ][ k_neta ][ k_nphi ];
    {
        int layer = 0;
        int ieta = 0;
        int iphi = 0;
        float r = 0;
        float z = 0;
        float phi = 0;
        geom -> SetBranchAddress( "layer", &layer );
        geom -> SetBranchAddress( "ieta", &ieta );
        geom -> SetBranchAddress( "iphi", &iphi );
        geom -> SetBranchAddress( "r", &r );
        geom -> SetBranchAddress( "z", &z );
        geom -> SetBranchAddress( "phi", &phi );
        for ( Long64_t i = 0; i < geom -> GetEntries(); ++i )
        {
            geom -> GetEntry( i );
            geom_r[ layer ][ ieta ][ iphi ] = r;
            geom_z[ layer ][ ieta ][ iphi ] = z;
            geom_phi[ layer ][ ieta ][ iphi ] = phi;
        }
    }
    f0 -> Close();

    auto * T = new TChain( "T" );
    for ( const auto & name : files )
    {
        T -> Add( name.c_str() );
    }

    // --- branches
    std::vector< std::string > sets;
    for ( const auto & s : k_all_sets )
    {
        if ( T -> GetBranch( ( "tower_e_" + s ).c_str() ) ) { sets.push_back( s ); }
    }
    const int nsets = sets.size();
    if ( nsets == 0 || sets[ 0 ] != "raw" || !T -> GetBranch( "tower_good" ) )
    {
        std::cout << "PPG04Hists_v10_clean - tree without tower maps" << std::endl;
        return 1;
    }
    const bool have_bunch = T -> GetBranch( "bunch_class" );
    const bool have_v2 = T -> GetBranch( "bkg_rho_v2" );
    const bool have_ep = T -> GetBranch( "ep_ok" ) && T -> GetBranch( "ep_psi" );

    int run = 0;
    int evtseq = 0;
    int cent_bin = -99;
    int bunch_class = -99;
    float zvtx = -999;
    float mbd_q[ 2 ] = { 0, 0 };
    float rho[ k_nlayers ] = { 0, 0, 0 };
    float bkg_rho_v2 = 0;
    int ep_ok = 0;
    float ep_psi[ 3 ][ 2 ];
    float rc_phi = 0;
    float rc_eta[ k_nradii ];
    float rc_eta_min[ k_nradii ];
    float rc_eta_max[ k_nradii ];
    int rc_valid[ k_nradii ];
    int rc_ntow[ k_nradii ][ k_nlayers ];
    int rc_nbad[ k_nradii ][ k_nlayers ];
    static UChar_t tower_good[ k_nlayers ][ k_neta ][ k_nphi ];
    static UChar_t tower_good_all[ k_nlayers ][ k_neta ][ k_nphi ];
    std::vector< std::vector< int > > hotmask;
    {
        const char * hotmask_file = gSystem -> Getenv( "PPG04_HOTMASK" );
        if ( !hotmask_file )
        {
            std::cout << "hotmask - PPG04_HOTMASK not set" << std::endl;
            return 1;
        }
        std::ifstream hotmask_in( hotmask_file );
        std::string hotmask_line;
        while ( std::getline( hotmask_in, hotmask_line ) )
        {
            if ( hotmask_line.empty() || hotmask_line[ 0 ] == '#' ) { continue; }
            std::istringstream hotmask_ss( hotmask_line );
            int hl = -1, he = -1, hp = -1;
            if ( hotmask_ss >> hl >> he >> hp && hl >= 0 && hl < k_nlayers && he >= 0 && he < k_neta && hp >= 0 && hp < k_nphi ) { hotmask.push_back( { hl, he, hp } ); }
        }
        if ( hotmask.empty() )
        {
            std::cout << "hotmask - no towers in " << hotmask_file << std::endl;
            return 1;
        }
        std::cout << "hotmask - " << hotmask.size() << " towers from " << hotmask_file << std::endl;
    }
    static float tower_e[ 8 ][ k_nlayers ][ k_neta ][ k_nphi ];
    static float rc_sumet[ 8 ][ k_nradii ][ k_nlayers ];

    T -> SetBranchStatus( "*", 0 );
    auto enable = [ T ]( const std::string & name, void * address )
    {
        T -> SetBranchStatus( name.c_str(), 1 );
        T -> SetBranchAddress( name.c_str(), address );
    };
    enable( "run", &run );
    enable( "evtseq", &evtseq );
    enable( "cent_bin", &cent_bin );
    enable( "zvtx", &zvtx );
    enable( "mbd_q", mbd_q );
    for ( int L = 0; L < k_nlayers; ++L )
    {
        enable( "rho_" + k_layers[ L ], &rho[ L ] );
    }
    if ( have_bunch ) { enable( "bunch_class", &bunch_class ); }
    if ( have_v2 ) { enable( "bkg_rho_v2", &bkg_rho_v2 ); }
    if ( have_ep )
    {
        enable( "ep_ok", &ep_ok );
        enable( "ep_psi", ep_psi );
    }
    enable( "rc_phi", &rc_phi );
    enable( "rc_eta", rc_eta );
    enable( "rc_eta_min", rc_eta_min );
    enable( "rc_eta_max", rc_eta_max );
    enable( "rc_valid", rc_valid );
    enable( "rc_ntow", rc_ntow );
    enable( "rc_nbad", rc_nbad );
    enable( "tower_good", tower_good );
    for ( int s = 0; s < nsets; ++s )
    {
        enable( "tower_e_" + sets[ s ], tower_e[ s ] );
        enable( "rc_sumet_" + sets[ s ], rc_sumet[ s ] );
    }

    struct JetBranch
    {
        std::string name {};
        int iR { 0 };
        std::vector< float > * pt { nullptr };
        std::vector< float > * eta { nullptr };
    };
    std::vector< JetBranch > jets;
    jets.reserve( 64 );
    for ( const auto & label : k_jet_labels )
    {
        for ( int iR = 0; iR < k_nradii; ++iR )
        {
            const std::string name = "jet_" + label + "_" + radius_tag( iR );
            if ( T -> GetBranch( ( name + "_pt" ).c_str() ) )
            {
                jets.push_back( { name, iR, nullptr, nullptr } );
            }
        }
    }
    for ( auto & jet : jets )
    {
        enable( jet.name + "_pt", &jet.pt );
        enable( jet.name + "_eta", &jet.eta );
    }

    // --- histograms
    auto * fout = TFile::Open( ( outfile + ".tmp" ).c_str(), "RECREATE" );
    if ( !fout || fout -> IsZombie() )
    {
        std::cout << "PPG04Hists_v10_clean - cannot write " << outfile << std::endl;
        return 1;
    }
    std::vector< ZClass > zclasses( 2 );
    zclasses[ 0 ].name = "z60";
    zclasses[ 0 ].zmax = 60.;
    zclasses[ 1 ].name = "z10";
    zclasses[ 1 ].zmax = 10.;

    std::vector< std::string > cone_sets = sets;
    cone_sets.push_back( "mult" );
    std::vector< std::pair< int, int > > windows;  // both orientations
    for ( const auto & w : k_windows )
    {
        windows.push_back( w );
        if ( w.first != w.second ) { windows.push_back( { w.second, w.first } ); }
    }
    auto window_tag = []( const std::pair< int, int > & w )
    {
        return std::string( Form( "%dx%d", std::min( w.first, w.second ), std::max( w.first, w.second ) ) );
    };
    auto is_matched = []( const std::pair< int, int > & w )
    {
        const std::pair< int, int > sorted { std::min( w.first, w.second ), std::max( w.first, w.second ) };
        return std::find( k_matched.begin(), k_matched.end(), sorted ) != k_matched.end();
    };

    for ( auto & zc : zclasses )
    {
        zc.dir = fout -> mkdir( zc.name.c_str() );
        zc.dir -> cd();
        auto & h = zc.h;
        const char * cx = ";Centrality [%]";
        h[ "h_events" ] = new TH1D( "h_events", ";0 read, 1 with centrality, 2 in |z|;Events", 3, -0.5, 2.5 );
        h[ "h_zvtx" ] = new TH1D( "h_zvtx", ";z_{vtx} [cm];Events / 1 cm", 120, -60, 60 );
        h[ "h_cent" ] = new TH1D( "h_cent", Form( "%s;Events / 1 %%", cx ), k_ncent, 0, 100 );
        h[ "h_bunch_class" ] = new TH1D( "h_bunch_class", ";Bunch class;Events", 12, -2.5, 9.5 );
        h[ "h2_mbdq_cent" ] = new TH2F( "h2_mbdq_cent", Form( "%s;MBD charge N + S", cx ), k_ncent, 0, 100, 500, 0, 2500 );
        const char * sx = ";#Sigma E'_{T} [GeV]";
        h[ "h_config" ] = new TH1D( "h_config", ";;Value", 8, 0, 8 );
        {
            const char * labels[ 8 ] = { "jobs", "ncones", "scale_em", "scale_ih", "scale_oh", "sumet_nbins", "sumet_max", "weights" };
            const double values[ 8 ] = { 1., 1. * ncones, scale[ 0 ], scale[ 1 ], scale[ 2 ], 1. * sumet_nbins, sumet_max, weight_file.empty() ? 0. : 1. };
            for ( int i = 0; i < 8; ++i )
            {
                h[ "h_config" ] -> GetXaxis() -> SetBinLabel( i + 1, labels[ i ] );
                h[ "h_config" ] -> SetBinContent( i + 1, values[ i ] );
            }
        }
        h[ "h_sumet" ] = new TH1D( "h_sumet", Form( "%s;Events", sx ), sumet_nbins, 0, sumet_max );
        h[ "h2_sumet_cent" ] = new TH2F( "h2_sumet_cent", Form( "%s%s", cx, sx ), k_ncent, 0, 100, sumet_nbins, 0, sumet_max );
        h[ "h2_weight_cent" ] = new TH2F( "h2_weight_cent", Form( "%s;Event weight ( unweighted entries )", cx ), k_ncent, 0, 100, 400, 0, 20 );
        h[ "p_v2_cent" ] = new TProfile( "p_v2_cent", Form( "%s;v_{2} of the #rho background", cx ), k_ncent, 0, 100, "S" );
        for ( int L = 0; L < k_nlayers; ++L )
        {
            const std::string l = k_layers[ L ];
            h[ "h2_rho_" + l ] = new TH2F( ( "h2_rho_" + l ).c_str(), Form( "%s;#rho_{%s} [GeV / tower]", cx, l.c_str() ), k_ncent, 0, 100, 440, -0.1, 1.0 );
            h[ "h2_caloet_" + l ] = new TH2F( ( "h2_caloet_" + l ).c_str(), Form( "%s;#Sigma E_{T}^{%s} [GeV]", cx, l.c_str() ), k_ncent, 0, 100, 600, -50, 1150 );
        }
        for ( int iR = 0; iR < k_nradii; ++iR )
        {
            const std::string r = radius_tag( iR );
            for ( const auto & s : cone_sets )
            {
                const bool raw = ( s == "raw" || s == "hij" );
                for ( const std::string kind : { "rc", "rcshuf", "rcclean" } )
                {
                    const std::string name = "h2_" + kind + "_" + s + "_" + r;
                    h[ name ] = raw ? new TH2F( name.c_str(), Form( "%s;#Sigma E_{T}^{cone} [GeV]", cx ), k_ncent, 0, 100, 1400, -20, 330 )
                                    : new TH2F( name.c_str(), Form( "%s;#delta E_{T} [GeV]", cx ), k_ncent, 0, 100, 1500, -50, 100 );
                }
                for ( const std::string kind : { "rc", "rcshuf" } )
                {
                    const std::string name = "h2x_" + kind + "_" + s + "_" + r;
                    h[ name ] = raw ? new TH2F( name.c_str(), Form( "%s;#Sigma E_{T}^{cone} [GeV]", sx ), sumet_nbins, 0, sumet_max, 1400, -20, 330 )
                                    : new TH2F( name.c_str(), Form( "%s;#delta E_{T} [GeV]", sx ), sumet_nbins, 0, sumet_max, 1500, -50, 100 );
                }
            }
            for ( int L = 0; L < k_nlayers; ++L )
            {
                for ( const std::string kind : { "p_rc_ntow_", "p_rc_nfired_" } )
                {
                    const std::string name = kind + r + "_" + k_layers[ L ];
                    h[ name ] = new TProfile( name.c_str(), Form( "%s;Towers in cone", cx ), k_ncent, 0, 100, "S" );
                }
            }
            const std::string name = "p_rc_ntow_" + r + "_sum";
            h[ name ] = new TProfile( name.c_str(), Form( "%s;Tower positions in cone", cx ), k_ncent, 0, 100, "S" );
        }
        h[ "h_rc_masked" ] = new TH1D( "h_rc_masked", ";Radius index;Fraction of cones with a masked tower", k_nradii, -0.5, k_nradii - 0.5 );
        h[ "h_rc_all" ] = new TH1D( "h_rc_all", ";Radius index;Valid cones", k_nradii, -0.5, k_nradii - 0.5 );
        if ( have_ep )
        {
            for ( int n = 2; n <= 3; ++n )
            {
                const std::string name = Form( "p_epres_n%d", n );
                h[ name ] = new TProfile( name.c_str(), Form( "%s;cos %d( #Psi_{%d}^{S} - #Psi_{%d}^{N} )", cx, n, n, n ), k_ncent, 0, 100 );
                for ( const auto & s : sets )
                {
                    for ( int L = 0; L < k_nlayers; ++L )
                    {
                        const std::string tag = s + "_" + k_layers[ L ] + Form( "_n%d", n );
                        h[ "p_etcos_" + tag ] = new TProfile( ( "p_etcos_" + tag ).c_str(), Form( "%s;E_{T} cos %d( #phi - #Psi_{%d} ) [GeV]", cx, n, n ), k_ncent, 0, 100 );
                        h[ "p_etcos2_" + tag ] = new TProfile( ( "p_etcos2_" + tag ).c_str(), Form( "%s;Event mean of E_{T} cos %d( #phi - #Psi_{%d} ) [GeV]", cx, n, n ), k_ncent, 0, 100, "S" );
                    }
                }
            }
            for ( const auto & s : sets )
            {
                for ( int L = 0; L < k_nlayers; ++L )
                {
                    const std::string tag = s + "_" + k_layers[ L ];
                    h[ "p_towep_" + tag ] = new TProfile( ( "p_towep_" + tag ).c_str(), Form( "%s;Tower E_{T} [GeV]", cx ), k_ncent, 0, 100, "S" );
                }
            }
        }
        for ( const auto & s : sets )
        {
            h[ "h_rc_check_" + s ] = new TH1D( ( "h_rc_check_" + s ).c_str(), ";stored - recomputed #Sigma E_{T} [GeV];Cones", 200, -0.1, 0.1 );
            for ( const std::string l : { "em", "ih", "oh", "sum" } )
            {
                const std::string tag = s + "_" + l;
                h[ "h2_tow_" + tag ] = new TH2F( ( "h2_tow_" + tag ).c_str(), Form( "%s;Tower E_{T} [GeV]", cx ), k_ncent, 0, 100, 440, -2, 20 );
                h[ "p_tow_" + tag ] = new TProfile( ( "p_tow_" + tag ).c_str(), Form( "%s;Tower E_{T} [GeV]", cx ), k_ncent, 0, 100, "S" );
                h[ "p_towx_" + tag ] = new TProfile( ( "p_towx_" + tag ).c_str(), Form( "%s;Tower E_{T} [GeV]", sx ), sumet_nbins, 0, sumet_max, "S" );
            }
            for ( const auto & w : k_windows )
            {
                const std::string tag = s + "_" + window_tag( w );
                h[ "h2_winsig_" + tag ] = new TH2F( ( "h2_winsig_" + tag ).c_str(), Form( "%s;#sigma^{n#timesm} [GeV]", cx ), k_ncent, 0, 100, 2000, 0, 40 );
                h[ "p_winsig_" + tag ] = new TProfile( ( "p_winsig_" + tag ).c_str(), Form( "%s;#LT #sigma^{n#timesm} #GT [GeV]", cx ), k_ncent, 0, 100, "S" );
                h[ "p_winsigx_" + tag ] = new TProfile( ( "p_winsigx_" + tag ).c_str(), Form( "%s;#LT #sigma^{n#timesm} #GT [GeV]", sx ), sumet_nbins, 0, sumet_max, "S" );
                h[ "p_winmean_" + tag ] = new TProfile( ( "p_winmean_" + tag ).c_str(), Form( "%s;#LT E_{T}^{n#timesm} #GT [GeV]", cx ), k_ncent, 0, 100, "S" );
                if ( is_matched( w ) )
                {
                    h[ "h2_windet_" + tag ] = new TH2F( ( "h2_windet_" + tag ).c_str(), Form( "%s;E_{T}^{n#timesm} - #LT E_{T}^{n#timesm} #GT [GeV]", cx ), k_ncent, 0, 100, 1500, -50, 100 );
                }
            }
        }
        for ( const auto & jet : jets )
        {
            h[ "h2_" + jet.name ] = new TH2F( ( "h2_" + jet.name ).c_str(), Form( "%s;p_{T}^{jet} [GeV]", cx ), k_ncent, 0, 100, 120, 0, 120 );
        }
    }

    // --- event loop
    const Long64_t nentries = ( max_events > 0 ) ? std::min( max_events, T -> GetEntries() ) : T -> GetEntries();
    std::cout << "PPG04Hists_v10_clean - " << files.size() << " files, " << nentries << " entries, " << nsets << " tower sets, " << jets.size() << " jet branches, weights " << ( h2_zweight != nullptr ) << std::endl;

    TRandom3 rng( 1 );
    const unsigned int file_key = std::hash< std::string >{}( files[ 0 ].substr( files[ 0 ].find_last_of( '/' ) + 1 ) );
    static float eta[ k_nlayers ][ k_neta ][ k_nphi ];
    static float et[ 8 ][ k_nlayers ][ k_neta ][ k_nphi ];
    static double prefix[ k_neta + 1 ][ 2 * k_nphi + 1 ];
    static int prefix_bad[ k_neta + 1 ][ 2 * k_nphi + 1 ];
    std::vector< int > good_index[ k_nlayers ];
    std::vector< float > window_et;
    window_et.reserve( k_neta * k_nphi );
    Long64_t n_no_cent = 0;
    Long64_t n_count_mismatch = 0;
    Long64_t n_zero_weight = 0;
    int iset_x = 0;
    for ( int s = 0; s < nsets; ++s )
    {
        if ( sets[ s ] == "hij" ) { iset_x = s; }
    }

    for ( Long64_t entry = 0; entry < nentries; ++entry )
    {
        T -> GetEntry( entry );
        std::memcpy( tower_good_all, tower_good, sizeof( tower_good ) );
        for ( const auto & hot : hotmask ) { tower_good[ hot[ 0 ] ][ hot[ 1 ] ][ hot[ 2 ] ] = 0; }
        std::vector< ZClass * > active;
        for ( auto & zc : zclasses )
        {
            zc.h[ "h_events" ] -> Fill( 0 );
        }
        if ( cent_bin < 1 || cent_bin > k_ncent )
        {
            ++n_no_cent;
            continue;
        }
        for ( auto & zc : zclasses )
        {
            zc.h[ "h_events" ] -> Fill( 1 );
            if ( std::abs( zvtx ) < zc.zmax )
            {
                zc.h[ "h_events" ] -> Fill( 2 );
                active.push_back( &zc );
            }
        }
        if ( active.empty() )
        {
            continue;
        }
        const float cent = cent_bin - 0.5;
        // weight-file bin of this event: old-convention files ( PPG04Weights.C on uncorrected histograms ) hold
        // cent_bin in bin cent_bin + 1, corrected files in bin cent_bin
        const int wbin = weights_old_convention ? cent_bin + 1 : cent_bin;
        // event activity E'_T from the HIJING-only towers if stored, and the event weight
        double sumet = 0;
        for ( int L = 0; L < k_nlayers; ++L )
        {
            for ( int ieta = 0; ieta < k_neta; ++ieta )
            {
                for ( int iphi = 0; iphi < k_nphi; ++iphi )
                {
                    if ( tower_good_all[ L ][ ieta ][ iphi ] )
                    {
                        const double tower_eta = std::asinh( ( geom_z[ L ][ ieta ][ iphi ] - zvtx ) / geom_r[ L ][ ieta ][ iphi ] );
                        sumet += scale[ L ] * tower_e[ iset_x ][ L ][ ieta ][ iphi ] / std::cosh( tower_eta );
                    }
                }
            }
        }
        // overflow and negative sums go to the edge bins
        const double xs = std::min( sumet_max * ( 1. - 1e-9 ), std::max( 0., sumet ) );
        double w = 1.;
        if ( h2_zweight )
        {
            const int bx = std::min( h2_xweight -> GetNbinsY(), std::max( 1, h2_xweight -> GetYaxis() -> FindBin( sumet ) ) );
            const int bz = std::min( h2_zweight -> GetNbinsY(), std::max( 1, h2_zweight -> GetYaxis() -> FindBin( zvtx ) ) );
            w = h2_zweight -> GetBinContent( wbin, bz ) * h2_xweight -> GetBinContent( wbin, bx );
        }
        double w_jet = w;
        if ( h2_xweight_jet )
        {
            const int bx = std::min( h2_xweight_jet -> GetNbinsY(), std::max( 1, h2_xweight_jet -> GetYaxis() -> FindBin( sumet ) ) );
            const int bz = std::min( h2_zweight -> GetNbinsY(), std::max( 1, h2_zweight -> GetYaxis() -> FindBin( zvtx ) ) );
            const double wj = h2_zweight -> GetBinContent( wbin, bz ) * h2_xweight_jet -> GetBinContent( wbin, bx );
            if ( wj > 0 ) { w_jet = wj; }
        }
        for ( auto * zc : active ) { static_cast< TH2 * >( zc -> h[ "h2_weight_cent" ] ) -> Fill( cent, std::min( w, 19.99 ) ); }
        if ( w <= 0 )
        {
            ++n_zero_weight;
            continue;
        }
        auto fill1 = [ &active, w ]( const std::string & name, const double x )
        {
            for ( auto * zc : active ) { zc -> h[ name ] -> Fill( x, w ); }
        };
        auto fill2 = [ &active, w ]( const std::string & name, const double x, const double y )
        {
            for ( auto * zc : active ) { fill_xy( zc -> h[ name ], x, y, w ); }
        };
        // the per-tower fills go through cached pointers
        auto pointers = [ &active ]( const std::string & name )
        {
            std::vector< TH1 * > list;
            for ( auto * zc : active ) { list.push_back( zc -> h[ name ] ); }
            return list;
        };

        rng.SetSeed( ( static_cast< unsigned int >( run ) * 1000003U + static_cast< unsigned int >( evtseq ) + file_key ) ^ 0x5bd1e995U );

        fill1( "h_zvtx", zvtx );
        fill1( "h_cent", cent );
        fill2( "h2_mbdq_cent", cent, mbd_q[ 0 ] + mbd_q[ 1 ] );
        if ( have_bunch ) { fill1( "h_bunch_class", bunch_class ); }
        if ( have_v2 ) { fill2( "p_v2_cent", cent, bkg_rho_v2 ); }

        // tower eta from the vertex, E_T maps, good towers per layer
        for ( int L = 0; L < k_nlayers; ++L )
        {
            good_index[ L ].clear();
            double layer_et = 0;
            for ( int ieta = 0; ieta < k_neta; ++ieta )
            {
                for ( int iphi = 0; iphi < k_nphi; ++iphi )
                {
                    eta[ L ][ ieta ][ iphi ] = std::asinh( ( geom_z[ L ][ ieta ][ iphi ] - zvtx ) / geom_r[ L ][ ieta ][ iphi ] );
                    const float inv_cosh = 1.0 / std::cosh( eta[ L ][ ieta ][ iphi ] );
                    for ( int s = 0; s < nsets; ++s )
                    {
                        et[ s ][ L ][ ieta ][ iphi ] = ( scale_towers ? scale[ L ] : 1.0 ) * tower_e[ s ][ L ][ ieta ][ iphi ] * inv_cosh;
                    }
                    if ( tower_good[ L ][ ieta ][ iphi ] )
                    {
                        good_index[ L ].push_back( ieta * k_nphi + iphi );
                        layer_et += et[ 0 ][ L ][ ieta ][ iphi ];
                    }
                }
            }
            fill2( "h2_rho_" + k_layers[ L ], cent, rho[ L ] );
            fill2( "h2_caloet_" + k_layers[ L ], cent, layer_et );
        }
        // overflow and negative sums go to the edge bins
        fill1( "h_sumet", xs );
        fill2( "h2_sumet_cent", cent, xs );

        // single towers
        for ( int s = 0; s < nsets; ++s )
        {
            for ( int L = 0; L < k_nlayers; ++L )
            {
                const auto h2 = pointers( "h2_tow_" + sets[ s ] + "_" + k_layers[ L ] );
                const auto p = pointers( "p_tow_" + sets[ s ] + "_" + k_layers[ L ] );
                const auto px = pointers( "p_towx_" + sets[ s ] + "_" + k_layers[ L ] );
                for ( const int index : good_index[ L ] )
                {
                    const float value = et[ s ][ L ][ index / k_nphi ][ index % k_nphi ];
                    for ( auto * hist : h2 ) { fill_xy( hist, cent, value, w ); }
                    for ( auto * hist : p ) { fill_xy( hist, cent, value, w ); }
                    for ( auto * hist : px ) { fill_xy( hist, xs, value, w ); }
                }
            }
        }

        // flow relative to the sEPD N+S event planes
        if ( have_ep && ep_ok )
        {
            for ( int n = 2; n <= 3; ++n )
            {
                fill2( Form( "p_epres_n%d", n ), cent, std::cos( n * ( ep_psi[ 0 ][ n - 2 ] - ep_psi[ 1 ][ n - 2 ] ) ) );
            }
            for ( int L = 0; L < k_nlayers; ++L )
            {
                if ( good_index[ L ].empty() )
                {
                    continue;
                }
                for ( int s = 0; s < nsets; ++s )
                {
                    const std::string tag = sets[ s ] + "_" + k_layers[ L ];
                    const auto p_mean = pointers( "p_towep_" + tag );
                    for ( const int index : good_index[ L ] )
                    {
                        const float value = et[ s ][ L ][ index / k_nphi ][ index % k_nphi ];
                        for ( auto * hist : p_mean ) { fill_xy( hist, cent, value, w ); }
                    }
                    for ( int n = 2; n <= 3; ++n )
                    {
                        const auto p_tower = pointers( "p_etcos_" + tag + Form( "_n%d", n ) );
                        double sum = 0;
                        for ( const int index : good_index[ L ] )
                        {
                            const int ieta = index / k_nphi;
                            const int iphi = index % k_nphi;
                            const double value = et[ s ][ L ][ ieta ][ iphi ] * std::cos( n * ( geom_phi[ L ][ ieta ][ iphi ] - ep_psi[ 2 ][ n - 2 ] ) );
                            sum += value;
                            for ( auto * hist : p_tower ) { fill_xy( hist, cent, value, w ); }
                        }
                        fill2( "p_etcos2_" + tag + Form( "_n%d", n ), cent, sum / good_index[ L ].size() );
                    }
                }
            }
        }

        // random cones: cone 0 is the stored axis, the others are thrown here
        for ( int iR = 0; iR < k_nradii; ++iR )
        {
            if ( !rc_valid[ iR ] )
            {
                continue;
            }
            const std::string r = radius_tag( iR );
            const float radius = k_radii[ iR ];
            for ( int ic = 0; ic < ncones; ++ic )
            {
                const float c_phi = ( ic == 0 ) ? rc_phi : rng.Uniform( -M_PI, M_PI );
                const float c_eta = ( ic == 0 ) ? rc_eta[ iR ] : rc_eta_min[ iR ] + rng.Uniform() * ( rc_eta_max[ iR ] - rc_eta_min[ iR ] );
                fill1( "h_rc_all", iR );
                double cone_et[ 8 ][ k_nlayers ] = {};
                int nfired[ k_nlayers ] = { 0, 0, 0 };
                int ngood[ k_nlayers ] = { 0, 0, 0 };
                int nbad = 0;
                for ( int L = 0; L < k_nlayers; ++L )
                {
                    for ( int ieta = 0; ieta < k_neta; ++ieta )
                    {
                        const float deta = eta[ L ][ ieta ][ 0 ] - c_eta;
                        if ( std::abs( deta ) > radius + 0.05 )
                        {
                            continue;
                        }
                        for ( int iphi = 0; iphi < k_nphi; ++iphi )
                        {
                            const float de = eta[ L ][ ieta ][ iphi ] - c_eta;
                            const float dp = dphi_wrap( geom_phi[ L ][ ieta ][ iphi ], c_phi );
                            if ( std::abs( de ) > radius || de * de + dp * dp > radius * radius )
                            {
                                continue;
                            }
                            if ( !tower_good[ L ][ ieta ][ iphi ] )
                            {
                                ++nbad;
                                continue;
                            }
                            ++ngood[ L ];
                            if ( tower_e[ 0 ][ L ][ ieta ][ iphi ] != 0 ) { ++nfired[ L ]; }
                            for ( int s = 0; s < nsets; ++s )
                            {
                                cone_et[ s ][ L ] += et[ s ][ L ][ ieta ][ iphi ];
                            }
                        }
                    }
                }
                if ( ic == 0 )
                {
                    // the stored cone: sums and tower counts must be reproduced
                    for ( int s = 0; s < nsets; ++s )
                    {
                        for ( int L = 0; L < k_nlayers; ++L )
                        {
                            fill1( "h_rc_check_" + sets[ s ], rc_sumet[ s ][ iR ][ L ] - cone_et[ s ][ L ] );
                        }
                    }
                    for ( int L = 0; L < k_nlayers; ++L )
                    {
                        if ( ngood[ L ] != rc_ntow[ iR ][ L ] - rc_nbad[ iR ][ L ] ) { ++n_count_mismatch; }
                    }
                }
                if ( nbad > 0 )
                {
                    // full-area cones only: a cone with a masked or hot tower is not used at all
                    fill1( "h_rc_masked", iR );
                    continue;
                }
                for ( int L = 0; L < k_nlayers; ++L )
                {
                    fill2( "p_rc_ntow_" + r + "_" + k_layers[ L ], cent, ngood[ L ] );
                    fill2( "p_rc_nfired_" + r + "_" + k_layers[ L ], cent, nfired[ L ] );
                }
                fill2( "p_rc_ntow_" + r + "_sum", cent, ( ngood[ 0 ] + ngood[ 1 ] + ngood[ 2 ] ) / 3.0 );

                // shuffled cone: the same random tower choice for every set
                double shuffled[ 8 ] = {};
                for ( int L = 0; L < k_nlayers; ++L )
                {
                    auto & index = good_index[ L ];
                    const int navail = index.size();
                    for ( int i = 0; i < ngood[ L ] && i < navail; ++i )
                    {
                        const int j = i + static_cast< int >( rng.Integer( navail - i ) );
                        std::swap( index[ i ], index[ j ] );
                        for ( int s = 0; s < nsets; ++s )
                        {
                            shuffled[ s ] += et[ s ][ L ][ index[ i ] / k_nphi ][ index[ i ] % k_nphi ];
                        }
                    }
                }
                double rho_n = 0;
                for ( int L = 0; L < k_nlayers; ++L )
                {
                    rho_n += ( scale_towers ? scale[ L ] : 1.0 ) * rho[ L ] * ngood[ L ];
                }
                for ( int s = 0; s < nsets; ++s )
                {
                    const double sum = cone_et[ s ][ 0 ] + cone_et[ s ][ 1 ] + cone_et[ s ][ 2 ];
                    fill2( "h2_rc_" + sets[ s ] + "_" + r, cent, sum );
                    fill2( "h2_rcshuf_" + sets[ s ] + "_" + r, cent, shuffled[ s ] );
                    fill2( "h2x_rc_" + sets[ s ] + "_" + r, xs, sum );
                    fill2( "h2x_rcshuf_" + sets[ s ] + "_" + r, xs, shuffled[ s ] );
                    if ( nbad == 0 ) { fill2( "h2_rcclean_" + sets[ s ] + "_" + r, cent, sum ); }
                    if ( s == 0 )
                    {
                        fill2( "h2_rc_mult_" + r, cent, sum - rho_n );
                        fill2( "h2_rcshuf_mult_" + r, cent, shuffled[ s ] - rho_n );
                        fill2( "h2x_rc_mult_" + r, xs, sum - rho_n );
                        fill2( "h2x_rcshuf_mult_" + r, xs, shuffled[ s ] - rho_n );
                        if ( nbad == 0 ) { fill2( "h2_rcclean_mult_" + r, cent, sum - rho_n ); }
                    }
                }
            }
        }

        // calorimeter windows on the three-layer sum
        for ( int s = 0; s < nsets; ++s )
        {
            // prefix sums over ( ieta, iphi ) with phi unrolled twice for the periodic windows
            const auto h2_sum = pointers( "h2_tow_" + sets[ s ] + "_sum" );
            const auto p_sum = pointers( "p_tow_" + sets[ s ] + "_sum" );
            const auto px_sum = pointers( "p_towx_" + sets[ s ] + "_sum" );
            for ( int ieta = 0; ieta <= k_neta; ++ieta )
            {
                for ( int iphi = 0; iphi <= 2 * k_nphi; ++iphi )
                {
                    if ( ieta == 0 || iphi == 0 )
                    {
                        prefix[ ieta ][ iphi ] = 0;
                        prefix_bad[ ieta ][ iphi ] = 0;
                        continue;
                    }
                    const int e = ieta - 1;
                    const int p = ( iphi - 1 ) % k_nphi;
                    const bool good = tower_good[ 0 ][ e ][ p ] && tower_good[ 1 ][ e ][ p ] && tower_good[ 2 ][ e ][ p ];
                    const double value = et[ s ][ 0 ][ e ][ p ] + et[ s ][ 1 ][ e ][ p ] + et[ s ][ 2 ][ e ][ p ];
                    prefix[ ieta ][ iphi ] = value + prefix[ ieta - 1 ][ iphi ] + prefix[ ieta ][ iphi - 1 ] - prefix[ ieta - 1 ][ iphi - 1 ];
                    prefix_bad[ ieta ][ iphi ] = ( good ? 0 : 1 ) + prefix_bad[ ieta - 1 ][ iphi ] + prefix_bad[ ieta ][ iphi - 1 ] - prefix_bad[ ieta - 1 ][ iphi - 1 ];
                    if ( iphi <= k_nphi && good )
                    {
                        // single combined tower
                        for ( auto * hist : h2_sum ) { fill_xy( hist, cent, value, w ); }
                        for ( auto * hist : p_sum ) { fill_xy( hist, cent, value, w ); }
                        for ( auto * hist : px_sum ) { fill_xy( hist, xs, value, w ); }
                    }
                }
            }
            std::string last_tag;
            double sum1 = 0;
            double sum2 = 0;
            for ( unsigned int iw = 0; iw <= windows.size(); ++iw )
            {
                const std::string tag = ( iw < windows.size() ) ? window_tag( windows[ iw ] ) : "";
                if ( tag != last_tag && !last_tag.empty() )
                {
                    // both orientations of one size are complete
                    const int n = window_et.size();
                    if ( n > 1 )
                    {
                        const double mean = sum1 / n;
                        const double variance = std::max( 0.0, sum2 / n - mean * mean );
                        fill2( "h2_winsig_" + sets[ s ] + "_" + last_tag, cent, std::sqrt( variance ) );
                        fill2( "p_winsig_" + sets[ s ] + "_" + last_tag, cent, std::sqrt( variance ) );
                        fill2( "p_winsigx_" + sets[ s ] + "_" + last_tag, xs, std::sqrt( variance ) );
                        fill2( "p_winmean_" + sets[ s ] + "_" + last_tag, cent, mean );
                        if ( is_matched( windows[ iw - 1 ] ) )
                        {
                            const auto list = pointers( "h2_windet_" + sets[ s ] + "_" + last_tag );
                            for ( const float value : window_et )
                            {
                                for ( auto * hist : list ) { fill_xy( hist, cent, value - mean, w ); }
                            }
                        }
                    }
                    window_et.clear();
                    sum1 = 0;
                    sum2 = 0;
                }
                last_tag = tag;
                if ( iw == windows.size() )
                {
                    break;
                }
                const int n = windows[ iw ].first;
                const int m = windows[ iw ].second;
                for ( int e = 0; e + n <= k_neta; ++e )
                {
                    for ( int p = 0; p < k_nphi; ++p )
                    {
                        if ( prefix_bad[ e + n ][ p + m ] - prefix_bad[ e ][ p + m ] - prefix_bad[ e + n ][ p ] + prefix_bad[ e ][ p ] > 0 )
                        {
                            continue;
                        }
                        const double value = prefix[ e + n ][ p + m ] - prefix[ e ][ p + m ] - prefix[ e + n ][ p ] + prefix[ e ][ p ];
                        window_et.push_back( value );
                        sum1 += value;
                        sum2 += value * value;
                    }
                }
            }
        }

        // jets
        for ( const auto & jet : jets )
        {
            const auto list = pointers( "h2_" + jet.name );
            for ( unsigned int i = 0; i < jet.pt -> size(); ++i )
            {
                if ( std::abs( jet.eta -> at( i ) ) > 1.1 - k_radii[ jet.iR ] )
                {
                    continue;
                }
                for ( auto * hist : list ) { fill_xy( hist, cent, jet.pt -> at( i ), w_jet ); }
            }
        }
    }

    fout -> Write();
    fout -> Close();
    if ( std::rename( ( outfile + ".tmp" ).c_str(), outfile.c_str() ) != 0 )
    {
        std::cout << "PPG04Hists_v10_clean - cannot rename the output to " << outfile << std::endl;
        return 1;
    }
    if ( n_count_mismatch > 0 )
    {
        std::cout << "PPG04Hists_v10_clean - " << n_count_mismatch << " stored cones with a different tower count than recomputed" << std::endl;
        // hotmask version: expected ( the stored cones include the hot towers ), not an error
    }
    std::cout << "PPG04Hists_v10_clean - OK " << nentries << " entries read, " << n_no_cent << " without centrality, " << n_zero_weight << " with weight 0. Wrote " << outfile << std::endl;
    return 0;
}

#endif  // _PPG04HISTS_V10_CLEAN_C_
