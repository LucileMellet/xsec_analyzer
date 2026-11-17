#include <sstream>
// XSecAnalyzer includes
// XSecAnalyzer includes
#include <atomic>
#include <cmath>
#include <cstdlib>
#include <cstdint>
#include <map>
#include <set>
#include <stdexcept>
#include "TMath.h"

#include "XSecAnalyzer/Constants.hh"
#include "XSecAnalyzer/FiducialVolume.hh"
#include "XSecAnalyzer/Functions.hh"
#include "XSecAnalyzer/TreeUtils.hh"

#include "XSecAnalyzer/Selections/EventCategoriesNueCC0piBNB.hh"
#include "XSecAnalyzer/Selections/NumuCC0piNpBNB.hh"

NumuCC0piNpBNB::NumuCC0piNpBNB() : SelectionBase( "NumuCC0piNpBNB" ) {
  this->define_category_map();
  this->define_constants();

}

void NumuCC0piNpBNB::define_constants() { 
    // FV definitions as in the new PeLEE analysis
    // x_min, x_max, y_min, y_max, z_min, z_max
    this->define_true_FV( 10., 246.4, -101.5, 101.5, 10., 986.8 );
    this->define_reco_FV( 10., 246.4, -101.5, 101.5, 10., 986.8 );
}

void NumuCC0piNpBNB::compute_reco_observables( AnalysisEvent* Event ) {
    // Evaluate the reconstructed kinematic variables of interest for the xsec
    // measurement
  
    // Set the reco energy of the electron candidate if we found one
   // if ( !sel_pass_shower_identification_ ) return;

    // set reco energy, applying shower energy correction factor
    reco_electron_energy_ = Event->shr_energy_tot_cali_ / 0.83; //+ Event->trk_energy_tot_;
    reco_proton_energy_ = Event->reco_proton_energy_corr_; 
   // reco_opening_ep_angle_ = Event->tksh_angle; 
    reco_electron_angle_ = TMath::Cos(Event->shr_theta);
    reco_proton_angle_ = Event->trk_leadProt_theta;
    muon_energy_ = Event->muon_energy;
    cos_muon_theta_ = Event->cos_muon_theta;
    muon_Prot_Ang_ = Event->muon_Prot_Ang;
   // if ( Event->track_kinetic_energy_p_ != 0){
   /// reco_proton_energy_corr_ = Event->track_kinetic_energy_p_ + (0.000620/Event->track_kinetic_energy_p_) - 0.001792;}

 //const auto& pandora = Event->in( "nuselection/NeutrinoSelectionFilter" );
 // Initialising variables for Pandora fiducial volume coordinates


 
 // }
 // catch ( const std::exception& ) {}

  //proton_mask_reco = (trk_llr_pid_score_v < 0.) & (trk_score_v > 0.5)

  // Convert true proton total energy to kinetic energy by subtracting
  // the proton mass, matching what pandora_reco_track_energy and
  // wc_reco_track_energy store (both are KE, not total energy)

  }

void NumuCC0piNpBNB::compute_true_observables( AnalysisEvent* Event ) {
    // Evaluate the true kinematic variables of interest
       true_proton_angle_ =  Event->true_cos_proton_angle;
      true_proton_ke_ =  Event->true_proton_ke;
    // Check if there is a true final-state electron in this event
    bool has_true_electron = ( sig_isNuE_ && Event->mc_nu_ccnc_ == CHARGED_CURRENT );
  
    // If there isn't one, we don't need to do anything else
   // if ( !has_true_electron ) return;

    // set true electron energy
  //  mc_electron_energy_ = Event->mc_elec_e_;
   //   true_cos_opening_angle_ =  Event->true_cos_opening_angle;
      true_cos_mu_opening_angle_ =  Event->true_cos_mu_opening_angle;
      true_muon_e_ = Event->mc_muon_e_;
      true_muon_pz_ = Event->true_muon_pz;
  
}

int NumuCC0piNpBNB::categorize_event( AnalysisEvent* Event ) {
    // Identify the event category of the selected event
  
    // Real data has a bogus true neutrino PDG code that is not one of the
    // allowed values (±12, ±14, ±16)
    // is this EXT only? can change name
    int abs_mc_nu_pdg = std::abs( Event->mc_nu_pdg_ );
    Event->is_mc_ = ( abs_mc_nu_pdg == ELECTRON_NEUTRINO ||
      abs_mc_nu_pdg == MUON_NEUTRINO || abs_mc_nu_pdg == TAU_NEUTRINO );
    if ( !Event->is_mc_ ) {
      return kEXT;
    }
  
    // All events outside of the true fiducial volume should be categorized
    // as "out of fiducial volume"
    bool mcVertexInFV = point_inside_FV( this->true_FV(),
      Event->mc_nu_vx_, Event->mc_nu_vy_, Event->mc_nu_vz_ );
    if ( !mcVertexInFV ) {
      return kOOFV;
    }
  
    // neutral current
    if ( Event->mc_nu_ccnc_ == NEUTRAL_CURRENT ) {
        if(Event->mc_npi0_ > 0) return kNCPi0;
        else return kNCOther;
    }

    sig_mc_no_charged_pi_above_threshold_ = true;

    // CC muon (anti)neutrinos
    if ( std::abs(Event->mc_nu_pdg_) == MUON_NEUTRINO ) {
        if(Event->mc_npi0_ > 0) return kNuMuCCPi0;
        else if (Event->mc_npion_ ==0 && Event->true_proton_ke >= 0.040) return kNuMuCC0piNp;
        else if (Event->mc_npion_ ==0 && Event->true_proton_ke < 0.040) return kNuMuCC0pi0p;
        else return kNuMuCCOther;
    }
  
    // CC electron (anti)neutrinos
    if (std::abs(Event->mc_nu_pdg_) == ELECTRON_NEUTRINO) {
        // signal events
        if ( Event->mc_npion_ ==0 && Event->mc_npi0_ ==0 && Event->true_proton_ke >= 0.040) return kNuECC0piNp;
        else if (Event->mc_npion_ ==0 && Event->mc_npi0_ ==0 && Event->true_proton_ke < 0.040) return kNuECC0pi0p;
        // non-signal nues
        else return kNuECCOther;
    }
  
    // We shouldn't ever get here, but return "unknown" just in case
    std::cout << "Warning: Unknown event! Check the categorization logic." << std::endl;
    return kUnknown;
}
  
bool NumuCC0piNpBNB::define_signal( AnalysisEvent* Event ) {
  //std::cout<<"defining signal"<<std::endl;
    // Determine whether or not the input event matches the signal definition
    // for this selection. This determination should be done only with MC truth
    // information.
    float mc_px_0 = 0., mc_py_0 = 0., mc_pz_0 = 0.;
    float mcmu_px_0 = 0., mcmu_py_0 = 0., mcmu_pz_0 = 0.;

  bool has_truth_momentum = false;
  bool has_truth_momentum_mu = false;
//
//std::cout<<"nb daughter part "<< Event->mc_nu_daughter_pdg_->size()<<std::endl;

    if ( Event->mc_nu_daughter_pdg_ && Event->mc_nu_daughter_px_ && Event->mc_nu_daughter_py_ && Event->mc_nu_daughter_pz_
      && !Event->mc_nu_daughter_pdg_->empty() ) {

      // Find the highest-momentum proton
      float best_pmag2 = -1.;
      int best_idx = -1;
      float best_pmag2_mu = -1.;
      int best_idx_mu = -1;
//std::cout<<"nb daughter part "<< Event->mc_nu_daughter_pdg_->size()<<std::endl;
      for ( int i = 0; i < static_cast<int>( Event->mc_nu_daughter_pdg_->size() ); ++i ) {
        if ( Event->mc_nu_daughter_pdg_->at( i ) != 2212 &&   Event->mc_nu_daughter_pdg_->at( i ) != 13 && Event->mc_nu_daughter_pdg_->at( i ) != -13 ) continue;
        if ( i >= static_cast<int>( Event->mc_nu_daughter_px_->size() ) ) continue;

        float px = Event->mc_nu_daughter_px_->at( i );
        float py = Event->mc_nu_daughter_py_->at( i );
        float pz = Event->mc_nu_daughter_pz_->at( i );
        float pmag2 = px*px + py*py + pz*pz;

        if ( Event->mc_nu_daughter_pdg_->at( i ) == 2212 && pmag2 > best_pmag2 ) {
          best_pmag2 = pmag2;
          best_idx   = i;
        }
        if ( (Event->mc_nu_daughter_pdg_->at( i ) == 13 || Event->mc_nu_daughter_pdg_->at( i ) == -13) && pmag2 > best_pmag2_mu ) {
          best_pmag2_mu = pmag2;
          best_idx_mu   = i;
        }
      }

      if ( best_idx >= 0 ) {
        mc_px_0 = Event->mc_nu_daughter_px_->at( best_idx );
        mc_py_0 = Event->mc_nu_daughter_py_->at( best_idx );
        mc_pz_0 = Event->mc_nu_daughter_pz_->at( best_idx );
 // std::cout<<"mc_px_0 = "<<Event->mc_nu_daughter_px_->at( best_idx )<<std::endl;
 // std::cout<<"mc_pxy_0 = "<<Event->mc_nu_daughter_py_->at( best_idx )<<std::endl;
//  std::cout<<"mc_pz_0 = "<<Event->mc_nu_daughter_pz_->at( best_idx )<<std::endl;
        has_truth_momentum = true;
      }
      if ( best_idx_mu >= 0 ) {
        mcmu_px_0 = Event->mc_nu_daughter_px_->at( best_idx_mu );
        mcmu_py_0 = Event->mc_nu_daughter_py_->at( best_idx_mu );
        mcmu_pz_0 = Event->mc_nu_daughter_pz_->at( best_idx_mu );
 // std::cout<<"mc_px_0 = "<<Event->mc_nu_daughter_px_->at( best_idx )<<std::endl;
 // std::cout<<"mc_pxy_0 = "<<Event->mc_nu_daughter_py_->at( best_idx )<<std::endl;
//  std::cout<<"mc_pz_0 = "<<Event->mc_nu_daughter_pz_->at( best_idx )<<std::endl;
        has_truth_momentum_mu = true;
      }
    }
  Event->true_proton_ke = ( Event->mc_proton_e_ != static_cast<float>( BOGUS ) )
    ? Event->mc_proton_e_ - static_cast<float>( PROTON_MASS ) : 0.;
  if (Event->true_proton_ke <0){
Event->true_proton_ke = 0.;
  }
  

  if ( has_truth_momentum ) {
    float emag = std::sqrt( Event->mc_elec_px_*Event->mc_elec_px_ + Event->mc_elec_py_*Event->mc_elec_py_ + Event->mc_elec_pz_*Event->mc_elec_pz_ );
    float pmag = std::sqrt( mc_px_0*mc_px_0 + mc_py_0*mc_py_0 + mc_pz_0*mc_pz_0 );
    Event->true_cos_proton_angle =  mc_pz_0/pmag;
   // std::cout<<"in has thruth mom "<<std::endl;
    if ( emag > 0. && pmag > 0. ) {
//  std::cout<<"in emag and pmag >0"<<std::endl;
 // std::cout<<"Event->mc_elec_px_ = "<<Event->mc_elec_px_<<std::endl;
//  std::cout<<"Event->mc_elec_py_ = "<<Event->mc_elec_py_<<std::endl;
 // std::cout<<"Event->mc_elec_pz_ = "<<Event->mc_elec_pz_<<std::endl;

      float dot = Event->mc_elec_px_*mc_px_0 + Event->mc_elec_py_*mc_py_0 + Event->mc_elec_pz_*mc_pz_0;
      float cos_theta = dot / ( emag * pmag );
      if ( cos_theta > 1. ) {
        std::cout<<"Wait ! cos is bad, more than 1 "<<std::endl;
        }
      else if ( cos_theta < -1. ) {
        std::cout<<"Wait ! cos is bad, less than -1 "<<std::endl;
      }
    //  else {std::cout<<"cos is good, between -1 and 1"<<std::endl;}
      Event->true_cos_opening_angle = cos_theta;
  //    std::cout<<"Just comp: Event->true_cos_opening_angle = "<<Event->true_cos_opening_angle<<std::endl;

    }
  } 

    if ( has_truth_momentum_mu) {
    float mumag = std::sqrt( mcmu_px_0*mcmu_px_0+ mcmu_py_0*mcmu_py_0 + mcmu_pz_0*mcmu_pz_0 );
    Event->true_muon_pz = mcmu_pz_0/mumag;
    if(has_truth_momentum){
    float pmag = std::sqrt( mc_px_0*mc_px_0 + mc_py_0*mc_py_0 + mc_pz_0*mc_pz_0 );
   // std::cout<<"in has thruth mom "<<std::endl;
    if ( mumag > 0. && pmag > 0. ) {
//  std::cout<<"in emag and pmag >0"<<std::endl;
 /// std::cout<<"Event->mc_elec_px_ = "<<Event->mc_elec_px_<<std::endl;
//  std::cout<<"Event->mc_elec_py_ = "<<Event->mc_elec_py_<<std::endl;
 // std::cout<<"Event->mc_elec_pz_ = "<<Event->mc_elec_pz_<<std::endl;

      float dot = mcmu_px_0*mc_px_0 + mcmu_py_0*mc_py_0 + mcmu_pz_0*mc_pz_0;
      float cos_theta = dot / ( mumag * pmag );
      Event->true_cos_mu_opening_angle = cos_theta;
  //    std::cout<<"Just comp: Event->true_cos_opening_angle = "<<Event->true_cos_opening_angle<<std::endl;
    }
  }} 

    // Require signal events to be inside the true fiducial volume
    sig_inFV_ = point_inside_FV( this->true_FV(), Event->mc_nu_vx_,
      Event->mc_nu_vy_, Event->mc_nu_vz_ );
  
    // Require an incident electron (anti)neutrino above threshold
    sig_isNuE_ = ( std::abs(Event->mc_nu_pdg_) == ELECTRON_NEUTRINO );
    sig_isNuMU_ = ( std::abs(Event->mc_nu_pdg_) == MUON_NEUTRINO );

    // Require charged-current interaction
    sig_isCC_ = Event->mc_nu_ccnc_ == CHARGED_CURRENT;
  
    // Require a final-state electron above threshold

    if (Event->mc_nelec_ > 0) sig_has_fs_electron_ = true; // 30 MeV threshold
    if (Event->mc_muon_e_ > 0.13566) sig_has_fs_muon_ = true; // 30 MeV threshold

    sig_mc_no_fs_pi0_ = true;
    sig_mc_no_charged_pi_above_threshold_ = true;
    sig_above_trueOpAng_ = true;
    sig_above_trueOpAng_mu_ = true;
    sig_has_a_proton_above_threshold_ = false;
    sig_passed_phasespace0p_ = true;  
    sig_passed_phasespace0p_mu_ = true;

    for ( size_t p = 0u; p < Event->mc_nu_daughter_pdg_->size(); ++p ) {
        int pdg = Event->mc_nu_daughter_pdg_->at( p );
        float energy = Event->mc_nu_daughter_energy_->at( p );
            //Not used for selection purposes
        if ( pdg == PI_ZERO ) {
        sig_mc_no_fs_pi0_ = false;
        }
        //Not used for selection purposes
        else if ( std::abs(pdg) == PI_PLUS ) {
        float mom = real_sqrt( std::pow(energy, 2)
            - std::pow(PI_PLUS_MASS, 2) );
        if ( mom > CHARGED_PI_MOM_CUT ) {
            sig_mc_no_charged_pi_above_threshold_ = false;
      }
    }}
    if (Event->true_proton_ke > 0.050){ //50 MeV threshold for visible protons for now
    sig_has_a_proton_above_threshold_ = true;
   // std::cout<<"Event->true_cos_opening_angle = "<<Event->true_cos_opening_angle<<std::endl;
    if (Event->true_cos_opening_angle < -0.9){
      sig_above_trueOpAng_ = false;
    }
    if (Event->true_cos_mu_opening_angle < -0.9){
      sig_above_trueOpAng_mu_ = false;
    }  
  }
    if (Event->mc_elec_e_ < 0.5 || Event->mc_elec_pz_ <0.6 ){
      sig_passed_phasespace0p_ = false;
    }
    if (Event->mc_muon_e_ < 0.605 || Event->true_muon_pz <0.6 ){
      sig_passed_phasespace0p_mu_ = false;
    }

   // sig_is_signal_ = sig_inFV_ && sig_isNuE_ && sig_isCC_ && sig_has_fs_electron_ && sig_mc_no_charged_pi_above_threshold_ && sig_mc_no_fs_pi0_ && ((sig_has_a_proton_above_threshold_ && sig_above_trueOpAng_) || (!sig_has_a_proton_above_threshold_ && sig_passed_phasespace0p_));
   // sig_is_signal_ = sig_inFV_ && sig_isNuMU_ && sig_isCC_ && sig_has_fs_muon_ && sig_mc_no_charged_pi_above_threshold_ && sig_mc_no_fs_pi0_ && !sig_has_a_proton_above_threshold_ && sig_passed_phasespace0p_mu_;
    sig_is_signal_ = sig_inFV_ && sig_isNuMU_ && sig_isCC_ && sig_has_fs_muon_ && sig_mc_no_charged_pi_above_threshold_ && sig_mc_no_fs_pi0_ && sig_has_a_proton_above_threshold_ && sig_above_trueOpAng_mu_;
  //  std::cout<<"Done with define signal"<<std::endl;
    return sig_is_signal_;
}

bool NumuCC0piNpBNB::selection(AnalysisEvent* Event) {
//std::cout<<"Welcome to selection !"<<std::endl;
 // Initialising some other variables we need

  // reco_proton_energy_corr_ = BOGUS;
  float cos_prot_theta = BOGUS;
  float Thresh_protE_corr = 0.019; // for a 50 MeV threshold: 0.019 GeV = 19 MeV , for 40 : and for 35: problems, need another method !!! 
 // float trkpid_leadProt = BOGUS;
  float x1 = 9999.;
  float y1 = 9999.;
  float z1 = 9999.;
  float x2 = 9999.;
  float y2 = 9999.;
  float z2 = 9999.;


  bool has_reco_proton = false;
  bool has_reco_proton2 = false;
  bool has_reco_muon = false;
  //float true_cos_opening_angle = BOGUS;
  int shrid_good = Event->shr_id_ -1;
 // std::cout<<"Event->shr_id_:  "<<Event->shr_id_<<std::endl;
  if (Event->shr_id_ > 0){

   x1 = Event->track_startx_->at(shrid_good);
   y1 = Event->track_starty_->at(shrid_good);
   z1 = Event->track_startz_->at(shrid_good);
   x2 = Event->track_endx_->at(shrid_good);
   y2 = Event->track_endy_->at(shrid_good);
   z2 = Event->track_endz_->at(shrid_good);}
//std::cout<<"Done with getting things from shrid:  "<<std::endl;

  Event->shr_trk_len = sqrt(pow((x1-x2),2)+pow((y1-y2),2)+pow((z1-z2),2));
  float shr_tkfit_gap10_dedx_max = Event->shr_tkfit_gap10_dedx_Y_;
  if (Event->shr_tkfit_gap10_nhits_U_ > Event->shr_tkfit_gap10_nhits_Y_) {
    shr_tkfit_gap10_dedx_max = Event->shr_tkfit_gap10_dedx_U_;
  }
  if(Event->shr_tkfit_gap10_nhits_V_ > Event->shr_tkfit_gap10_nhits_Y_ && Event->shr_tkfit_gap10_nhits_V_ > Event->shr_tkfit_gap10_nhits_U_){
   shr_tkfit_gap10_dedx_max = Event->shr_tkfit_gap10_dedx_V_;
  }

 //std::cout<<"Event->shr_trk_len = "<<Event->shr_trk_len<<std::endl;

  //try {

    // mc_px/py/pz are vector branches — find the leading proton as the
    // highest-momentum proton (PDG 2212) in the final state particle list


    //reco similar thing
      // Find the highest-momentum proton
      float best_recoEprot = -1.;
      float best_recomumom = -1.;
      float sec_best_recoEprot = -1.;
      int sec_best_idx_reco = -1;
      int n_tracks_tot = 0;
      int n_protons_tot = 0;
      int n_muons_tot = 0;
      int n_showers_tot = 0;
     // int best_idx_reco = -1;
      int best_idx_reco = -1;
      int best_idx_reco_mu = -1;
    //  if(best_idx_reco >=0){ //test longest instead of most energetic
   //   best_recoEprot = Event->track_kinetic_energy_p_->at( Event->trk_id-1 );} //test longest instead of most energetic

    //  trak_len_at_best = BOGUS;
 //   std::cout<<"nb trk reco "<< Event->track_llr_pid_score_->size()<<std::endl;
  //  std::cout<<"len of  track_kinetic_energy_p_"<< Event->track_kinetic_energy_p_->size()<<std::endl;
//      std::cout<<"about to get leading protons and muons"<<std::endl;

  for ( int j = 0; j < static_cast<int>( Event->pfp_track_score_->size() ); ++j ) {
if (Event->pfp_track_score_->at(j) < 0.5){n_showers_tot+=1;}}

 for ( int i = 0; i < static_cast<int>( Event->track_llr_pid_score_->size() ); ++i ) {
if ( i >= static_cast<int>( Event->track_llr_pid_score_->size() ) ) continue;
     //      std::cout<<"nb trk reco inside for loop "<< Event->track_llr_pid_score_->size()<<std::endl;

  float trk_energy_proton_here = Event->track_kinetic_energy_p_->at( i );
//track mask ?
if (Event->pfp_track_score_->at(i) > 0.5){n_tracks_tot+=1;}
// proton mask ?
if (Event->pfp_track_score_->at(i) > 0.5 && Event->track_llr_pid_score_->at(i) < 0.2){

has_reco_proton = true;
n_protons_tot +=1;
if ( trk_energy_proton_here > best_recoEprot ) {
         sec_best_recoEprot = best_recoEprot;
         sec_best_idx_reco   = best_idx_reco;     
         best_recoEprot = trk_energy_proton_here;
         best_idx_reco   = i;
        }
if(n_protons_tot > 1 && trk_energy_proton_here < best_recoEprot && trk_energy_proton_here>sec_best_recoEprot){
         sec_best_recoEprot = trk_energy_proton_here;
         sec_best_idx_reco   = i;
}
      }
// muon mask ?
float diff_muon_mom = (Event->track_mcs_mom_mu_->at(i)- Event->track_range_mom_mu_->at(i))/(Event->track_range_mom_mu_->at(i));
if (Event->pfp_track_score_->at(i) > 0.8 && Event->track_llr_pid_score_->at(i) > 0.2 && Event->track_startx_->at(i)>10 && Event->track_startx_->at(i)<246.4 && Event->track_starty_->at(i)>-101.5 && Event->track_starty_->at(i)<101.5 && Event->track_startz_->at(i)>10 && Event->track_startz_->at(i)<986.8 && Event->track_endx_->at(i)>10 && Event->track_endx_->at(i)<246.4 && Event->track_endy_->at(i)>-101.5 && Event->track_endy_->at(i)<101.5 && Event->track_endz_->at(i)>10 && Event->track_endz_->at(i)<986.8 && Event->track_length_->at(i)>10 && Event->track_start_distance_->at(i)<4.0 && Event->pfp_generation_->at(i)==2 && diff_muon_mom >-0.5 && diff_muon_mom<0.5){
  n_muons_tot +=1;
  has_reco_muon = true;
 float trk_muon_mom_here = Event->track_range_mom_mu_->at(i);
if ( trk_muon_mom_here > best_recomumom ) {
          best_recomumom = trk_muon_mom_here;
          best_idx_reco_mu   = i;
        }
}
      }
if (best_idx_reco == best_idx_reco_mu && best_idx_reco!= -1){
  std::cout<<"Same track reco as muon and proton and nb tracks contained is "<<Event->n_tracks_contained_<<std::endl;
}
   //   std::cout<<"about to fill protons and muons var"<<std::endl;

Event->best_idx_reco = best_idx_reco;
Event->best_idx_reco_mu = best_idx_reco_mu;
Event->trkpid_leadProt = 9999.;
Event->reco_proton_energy_corr_ = 0.;
Event->muon_energy = 0;
Event->trk_len_at_best = 9999.;
Event->trk_leadProt_theta = 9999.;



if (best_recoEprot > 9998. || best_recoEprot< 0.){best_recoEprot = 0.;}
if (best_recomumom > 9998. || best_recomumom< 0.){best_recomumom = 0.;}
if (sec_best_recoEprot > 9998 || sec_best_recoEprot< 0){sec_best_recoEprot = 0.;}

Event->muon_mom = best_recomumom;
if (best_idx_reco>=0 && best_recoEprot >0.){
Event->reco_proton_energy_corr_ = best_recoEprot;
if(best_recoEprot > Thresh_protE_corr){
Event->reco_proton_energy_corr_ += (0.000620/best_recoEprot) - 0.001792;}
Event->trk_leadProt_theta = TMath::Cos(Event->track_theta_->at(best_idx_reco));
Event->trkpid_leadProt = Event->track_llr_pid_score_->at(best_idx_reco);
Event->trk_len_at_best = Event->track_length_->at(best_idx_reco);

}

if (best_idx_reco_mu>=0 && best_recomumom >0.){
Event->cos_muon_theta  = TMath::Cos(Event->track_theta_->at(best_idx_reco_mu));
Event->muon_energy = std::sqrt(std::pow(best_recomumom, 2)+std::pow(0.105,2));
}

if(best_idx_reco>=0 && best_recoEprot >0. && best_idx_reco_mu>=0 && best_recomumom >0.){
float dirx_p = Event->track_dirx_->at(best_idx_reco);
float diry_p = Event->track_diry_->at(best_idx_reco);
float dirz_p = Event->track_dirz_->at(best_idx_reco);
float dirx_mu = Event->track_dirx_->at(best_idx_reco_mu);
float diry_mu = Event->track_diry_->at(best_idx_reco_mu);
float dirz_mu = Event->track_dirz_->at(best_idx_reco_mu);
float numerator = dirx_p*dirx_mu + diry_p*diry_mu + dirz_p*dirz_mu  ;
float denominator  = std::sqrt(std::pow(dirx_p, 2) + std::pow(diry_p, 2) + std::pow(dirz_p, 2))*std::sqrt(std::pow(dirx_mu, 2) + std::pow(diry_mu, 2) + std::pow(dirz_mu, 2));
Event->muon_Prot_Ang = numerator / denominator;
}
if(Event->run_nb < 14116 ){
Event->crtveto = 0;
Event->crthitpe = 0.;
Event->_closestNuCosmicDist  = 10.;
}

/*
//recovery algo
bool is_trk1bad = false;
if ( n_protons_tot >1 && sec_best_recoEprot>0 && Event->n_tracks_contained_ > 2 && Event->track_start_distance_->at(best_idx_reco)> 30.){
  is_trk1bad = true;
} // what about the distance for track 2 should not we check it is OK too ?
if (is_trk1bad == true){
std::cout<<"track 1 was a bad track"<<std::endl;

Event->trkpid_leadProt= Event->track_llr_pid_score_->at(sec_best_idx_reco);
Event->trk_len_at_best = Event->track_length_->at(sec_best_idx_reco);
Event->reco_proton_energy_corr_ = sec_best_recoEprot;
if(sec_best_recoEprot > Thresh_protE_corr){
 // std::cout<<"about to divide for reco Eprot"<<std::endl;

Event->reco_proton_energy_corr_ += (0.000620/sec_best_recoEprot) - 0.001792;}
Event->trk_leadProt_theta = TMath::Cos(Event->track_theta_->at(sec_best_idx_reco));
Event->n_tracks_contained_ = Event->n_tracks_contained_-1;
if(sec_best_idx_reco>=0 && sec_best_recoEprot >0. && best_idx_reco_mu>=0 && best_recomumom >0.){
Event->muon_Prot_Ang = BOGUS;
float dirx_p = Event->track_dirx_->at(sec_best_idx_reco);
float diry_p = Event->track_diry_->at(sec_best_idx_reco);
float dirz_p = Event->track_dirz_->at(sec_best_idx_reco);
float dirx_mu = Event->track_dirx_->at(best_idx_reco_mu);
float diry_mu = Event->track_diry_->at(best_idx_reco_mu);
float dirz_mu = Event->track_dirz_->at(best_idx_reco_mu);
float numerator = dirx_p*dirx_mu + diry_p*diry_mu + dirz_p*dirz_mu  ;
float denominator  = std::sqrt(std::pow(dirx_p, 2) + std::pow(diry_p, 2) + std::pow(dirz_p, 2))*std::sqrt(std::pow(dirx_mu, 2) + std::pow(diry_mu, 2) + std::pow(dirz_mu, 2));
Event->muon_Prot_Ang = numerator / denominator;
}
}
*/







  //    std::cout<<"getting ready to start selecting"<<std::endl;

    // Apply the selection cuts on reco variables only to determine whether this
    // event is a candidate signal event or not.

// Branches required by UniverseMaker to correctly apply CV weights.
  // is_mc is read from the environment variable set by ProcessNTuples.
  const char* file_type_env = std::getenv( "XSEC_ANALYZER_FILE_TYPE" );
  std::string file_type_str = file_type_env ? file_type_env : "unknown";
  bool is_mc_flag = ( file_type_str != "onBNB" && file_type_str != "extBNB" );
  ;
    // reset variables
    sel_pass_preselection_ = false;
    sel_pass_cosmic_rejection_ = false;
    sel_pass_shower_identification_ = false;
    sel_pass_electron_identification_ = false;
    sel_nu_e_cc_ = false;
    sel_nu_mu_cc_ = false;

    // pre-selection
    // neutrino slice
     //     std::cout<<"let's do the selection"<<std::endl;

    if (Event->nslice_ != 1) return false;
    // vertex inside FV
    if (!point_inside_FV( this->reco_FV(), Event->nu_vx_, Event->nu_vy_, Event->nu_vz_ )) return false;
    // at least one shower
    // shower energy (to match signal definition)
    //if ( (Event->shr_energy_tot_cali_ ) < 0.07) return false;
   //if (Event->n_tracks_contained_ != 0) return false;
    if(is_mc_flag && (Event->_opfilter_pe_beam <=0 || Event->_opfilter_pe_veto >=20)) return false;
    if (Event->topological_score_ <= 0.06) return false;
    sel_pass_preselection_ = true;
    if (Event->n_tracks_contained_ <= 1) return false;
    sel_pass_cosmic_rejection_ = true;
    if (Event->muon_Prot_Ang <= -0.9 || Event->muon_Prot_Ang > 9998) return false;
    if (n_muons_tot != 1) return false;
    if (n_showers_tot != 0) return false;
    if (n_protons_tot <= 0) return false;
    if (Event->_closestNuCosmicDist <= 5) return false;
    if (Event->crtveto == 1 && Event->crthitpe >= 100 ) return false;
    if (Event->reco_proton_energy_corr_ <= 0.05) return false;
    
    // if gets to here, it has passed the selection
    sel_nu_mu_cc_ = true;
  
    return sel_nu_mu_cc_;
  }


  void NumuCC0piNpBNB::define_output_branches() {
    // Save any additional variables to the output TTree
    this->set_branch( &sig_isNuE_, "mc_is_nue" );
    this->set_branch( &sig_isNuMU_, "mc_is_numu" );
    this->set_branch( &sig_isCC_, "mc_is_CC" );
    this->set_branch( &sig_inFV_, "mc_vertex_in_FV" );
    this->set_branch( &sig_has_fs_electron_, "mc_has_fs_electron" );
    this->set_branch( &sig_has_fs_muon_, "mc_has_fs_muon" );
    this->set_branch( &sig_is_signal_, "mc_is_signal" );

    this->set_branch( &sel_pass_preselection_, "sel_pass_preselection");
    this->set_branch( &sel_pass_cosmic_rejection_, "sel_pass_cosmic_rejection");
    this->set_branch( &sel_pass_shower_identification_, "sel_pass_shower_identification");
    this->set_branch( &sel_nu_e_cc_, "sel_nu_e_cc");
    this->set_branch( &sel_nu_mu_cc_, "sel_nu_mu_cc");
    this->set_branch( &sig_has_a_proton_above_threshold_, "sig_has_a_proton_above_threshold");
    this->set_branch( &sig_passed_phasespace0p_, "sig_passed_phasespace0p");
    this->set_branch( &sig_passed_phasespace0p_mu_, "sig_passed_phasespace0p_mu");
    this->set_branch( &sig_above_trueOpAng_, "sig_above_trueOpAng");
    this->set_branch( &sig_above_trueOpAng_mu_, "sig_above_trueOpAng_mu");
    
   this->set_branch( &reco_electron_energy_, "reco_electron_energy" );
   this->set_branch( &reco_proton_energy_, "reco_proton_energy" );
   this->set_branch( &reco_opening_ep_angle_, "reco_opening_ep_angle" );
   this->set_branch( &reco_electron_angle_, "reco_electron_angle" );
   this->set_branch( &reco_proton_angle_, "reco_proton_angle" );

   //this->set_branch( &true_cos_opening_angle_, "opening_angle" );
   this->set_branch( &true_proton_angle_, "proton_pz" );
   this->set_branch( &true_proton_ke_, "proton_ke" );
   this->set_branch( &true_cos_mu_opening_angle_, "opening_angle_mu" );
   this->set_branch( &true_muon_e_, "true_muon_e" );
   this->set_branch( &true_muon_pz_, "true_muon_pz_" );

   this->set_branch( &muon_energy_, "muon_energy_" );
   this->set_branch( &cos_muon_theta_, "cos_muon_theta_" );
   this->set_branch( &muon_Prot_Ang_, "muon_Prot_Ang_" );
   
  //  this->set_branch( &true_cos_opening_angle, "opening_angle" );
  //  this->set_branch( &mc_electron_energy_, "mc_electron_energy" );
  //  this->set_branch( &trkpid_leadProt, "trkpid_leadProt" );
  //  this->set_branch( &best_idx_reco, "best_idx_reco" );
  //  this->set_branch( &trak_len_at_best, "trklen_at_best_idx_reco" );

    
  }
  
  void NumuCC0piNpBNB::define_category_map() {
    /// Use NuMI CC 1e event categories
    categ_map_ = NueCC0piBNB_MAP;
  }

  void NumuCC0piNpBNB::reset() {

    sig_isNuE_ = false;
    sig_isNuMU_ = false;
    sig_isCC_ = false;
    sig_inFV_ = false;
    sig_has_fs_electron_ = false;
    sig_has_fs_muon_ = false;
    sig_is_signal_ = false;
  
    sel_pass_preselection_ = false;
    sel_pass_cosmic_rejection_ = false;
    sel_pass_shower_identification_ = false;
    sel_pass_electron_identification_ = false;
    sel_nu_e_cc_ = false;
    sel_nu_mu_cc_ = false;
    sig_mc_no_charged_pi_above_threshold_ = true;
    sig_mc_no_fs_pi0_ = true;

    sig_passed_phasespace0p_mu_ = true;
    sig_has_a_proton_above_threshold_ = false;
    sig_above_trueOpAng_ = true;
    sig_above_trueOpAng_mu_ = true;

    reco_electron_energy_ = BOGUS;
    reco_electron_angle_ = BOGUS;
    reco_opening_ep_angle_ = BOGUS;
    reco_proton_energy_ = BOGUS;
    reco_proton_angle_ = BOGUS;
    mc_electron_energy_ = BOGUS;

   // true_cos_opening_angle_ = BOGUS;
    true_cos_mu_opening_angle_ = BOGUS;
    true_proton_angle_ = BOGUS;
    true_proton_ke_ = 0.;
    true_muon_e_ = BOGUS;
    true_muon_pz_ = BOGUS;

    muon_energy_ = BOGUS;
    cos_muon_theta_  = BOGUS;
    muon_Prot_Ang_  = BOGUS;

}