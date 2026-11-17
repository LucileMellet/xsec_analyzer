// XSecAnalyzer includes
#include "XSecAnalyzer/Binning/BinScheme_BNBnue0pi.hh"

BinScheme_BNBnue0pi::BinScheme_BNBnue0pi() : BinSchemeBase( "BinScheme_BNBnue0pi" ) {}

void BinScheme_BNBnue0pi::DefineBlocks() {

  /////// Set some standard variables before managing the blocks

  // TTree name for the post-processed ntuples
  ntuple_ttree_name_ = "stv_tree";

  // Run numbers to use when plotting migration matrices
  runs_to_use_ = { 1 };

  // Prefix for the output bin and slice configuration text files
  out_config_prefix_ = "bnbnue0pi_";

  // Selection to use with this binning scheme
  selection_name_ = "NueCC0piBNB";

  // TDirectory file name to use when producing the univmake output histograms
  out_tdir_name_ = "BNBnue0pi_firsttrial";

  /////// Define the blocks of bins in both true and reco space

  // First block: cos_theta_mu in 1D
  std::vector< double > erec_elec_1D_edges = { 0.,0.4,0.65,0.9,1.5,4.5 };

  Block1D* b1t = new Block1D( "NueCC0piBNB_mc_electron_energy",
    "True E elec", "E_{e}^{true}", erec_elec_1D_edges,
    "NueCC0piBNB_MC_Signal", kSignalTrueBin );

  Block1D* b1r = new Block1D( "NueCC0piBNB_reco_electron_energy",
    "Reco E elec", "E_{e}^{reco}", erec_elec_1D_edges,
    "NueCC0piBNB_sel_nu_e_cc", kOrdinaryRecoBin );

  vect_block.emplace_back( b1t, b1r );


}
