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
#include "XSecAnalyzer/Selections/NueCC0piBNB.hh"

NueCC0piBNB::NueCC0piBNB() : SelectionBase( "NueCC0piBNB" ) {
  this->define_category_map();
  this->define_constants();

}

void NueCC0piBNB::define_constants() { 
    // FV definitions as in the new PeLEE analysis
    // x_min, x_max, y_min, y_max, z_min, z_max
    this->define_true_FV( 10., 246.4, -101.5, 101.5, 10., 986.8 );
    this->define_reco_FV( 10., 246.4, -101.5, 101.5, 10., 986.8 );
}

void NueCC0piBNB::compute_reco_observables( AnalysisEvent* Event ) {
    // Evaluate the reconstructed kinematic variables of interest for the xsec
    // measurement
  
    // Set the reco energy of the electron candidate if we found one
   // if ( !sel_pass_shower_identification_ ) return;

    // set reco energy, applying shower energy correction factor
    reco_electron_energy_ = Event->shr_energy_tot_cali_ / 0.83; //+ Event->trk_energy_tot_;
    reco_proton_energy_ = Event->reco_proton_energy_corr_; 
    reco_opening_ep_angle_ = Event->tksh_angle; 
    reco_electron_angle_ = TMath::Cos(Event->shr_theta);
    reco_proton_angle_ = Event->trk_leadProt_theta;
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

void NueCC0piBNB::compute_true_observables( AnalysisEvent* Event ) {
    // Evaluate the true kinematic variables of interest
      true_proton_angle_ =  Event->true_cos_proton_angle;
      true_proton_ke_ =  Event->true_proton_ke;
    // Check if there is a true final-state electron in this event
    bool has_true_electron = ( sig_isNuE_ && Event->mc_nu_ccnc_ == CHARGED_CURRENT );
  
    // If there isn't one, we don't need to do anything else
  //  if ( !has_true_electron ) return;

    // set true electron energy
    mc_electron_energy_ = Event->mc_elec_e_;
    mc_elec_pz_ = Event->mc_elec_pz_;
    true_cos_opening_angle_ = Event->true_cos_opening_angle;


  
}

int NueCC0piBNB::categorize_event( AnalysisEvent* Event ) {
    // Identify the event category of the selected event
  
    // Real data has a bogus true neutrino PDG code that is not one of the
    // allowed values (±12, ±14, ±16)
    // is this EXT only? can change name
    int abs_mc_nu_pdg = std::abs( Event->mc_nu_pdg_ );
    Event->is_mc_ = ( abs_mc_nu_pdg == ELECTRON_NEUTRINO ||
      abs_mc_nu_pdg == MUON_NEUTRINO || abs_mc_nu_pdg == TAU_NEUTRINO );
 //  std::cout<<"not event->is_mc_ in nueCC sel "<<!Event->is_mc_<<std::endl;
   
      if ( !Event->is_mc_ ) {
    //  std::cout<<"not an mc event"<<std::endl;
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

bool NueCC0piBNB::define_signal( AnalysisEvent* Event ) {
  //std::cout<<"defining signal"<<std::endl;
    // Determine whether or not the input event matches the signal definition
    // for this selection. This determination should be done only with MC truth
    // information.
    float mc_px_0 = 0., mc_py_0 = 0., mc_pz_0 = 0.;

  bool has_truth_momentum = false;
//
//std::cout<<"nb daughter part "<< Event->mc_nu_daughter_pdg_->size()<<std::endl;

    if ( Event->mc_nu_daughter_pdg_ && Event->mc_nu_daughter_px_ && Event->mc_nu_daughter_py_ && Event->mc_nu_daughter_pz_
      && !Event->mc_nu_daughter_pdg_->empty() ) {

      // Find the highest-momentum proton
      float best_pmag2 = 0.;
      int best_idx = -1;
//std::cout<<"nb daughter part "<< Event->mc_nu_daughter_pdg_->size()<<std::endl;
      for ( int i = 0; i < static_cast<int>( Event->mc_nu_daughter_pdg_->size() ); ++i ) {
        if ( Event->mc_nu_daughter_pdg_->at( i ) != 2212 ) continue;
        if ( i >= static_cast<int>( Event->mc_nu_daughter_px_->size() ) ) continue;

        float px = Event->mc_nu_daughter_px_->at( i );
        float py = Event->mc_nu_daughter_py_->at( i );
        float pz = Event->mc_nu_daughter_pz_->at( i );
        float pmag2 = px*px + py*py + pz*pz;

        if ( pmag2 > best_pmag2 ) {
          best_pmag2 = pmag2;
          best_idx   = i;
        }
      }

      if ( best_idx >= 0 ) {
        mc_px_0 = Event->mc_nu_daughter_px_->at( best_idx );
        mc_py_0 = Event->mc_nu_daughter_py_->at( best_idx );
        mc_pz_0 = Event->mc_nu_daughter_pz_->at( best_idx );
 // std::cout<<"mc_px_0 = "<<Event->mc_nu_daughter_px_->at( best_idx )<<std::endl;
 /// std::cout<<"mc_pxy_0 = "<<Event->mc_nu_daughter_py_->at( best_idx )<<std::endl;
//  std::cout<<"mc_pz_0 = "<<Event->mc_nu_daughter_pz_->at( best_idx )<<std::endl;
        has_truth_momentum = true;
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
      Event->true_cos_opening_angle = cos_theta;
  //    std::cout<<"Just comp: Event->true_cos_opening_angle = "<<Event->true_cos_opening_angle<<std::endl;

    }
  } 
  /*
    Event->true_cos_proton_angle = ( Event->true_cos_proton_angle != static_cast<float>( BOGUS ) )
    ? Event->true_cos_proton_angle : 9999.;
    Event->true_cos_opening_angle = ( Event->true_cos_opening_angle != static_cast<float>( BOGUS ) )
    ? Event->true_cos_opening_angle : 9999.;
*/

    /// Require signal events to be inside the true fiducial volume
    sig_inFV_ = point_inside_FV( this->true_FV(), Event->mc_nu_vx_,
      Event->mc_nu_vy_, Event->mc_nu_vz_ );
  
    // Require an incident electron (anti)neutrino above threshold
    sig_isNuE_ = ( std::abs(Event->mc_nu_pdg_) == ELECTRON_NEUTRINO );

    // Require charged-current interaction
    sig_isCC_ = Event->mc_nu_ccnc_ == CHARGED_CURRENT;
  
    // Require a final-state electron above threshold
    if (Event->mc_nelec_ > 0) sig_has_fs_electron_ = true; // 30 MeV threshold

    sig_mc_no_fs_pi0_ = true;
    sig_mc_no_charged_pi_above_threshold_ = true;
    sig_above_trueOpAng_ = true;
    sig_has_a_proton_above_threshold_ = false;
    sig_passed_phasespace0p_ = true;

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
    }}
    if (Event->mc_elec_e_ < 0.5 || Event->mc_elec_pz_ <0.6 ){
      sig_passed_phasespace0p_ = false;
    }


   // sig_is_signal_ = sig_inFV_ && sig_isNuE_ && sig_isCC_ && sig_has_fs_electron_ && sig_mc_no_charged_pi_above_threshold_ && sig_mc_no_fs_pi0_ && ((sig_has_a_proton_above_threshold_ && sig_above_trueOpAng_) || (!sig_has_a_proton_above_threshold_ && sig_passed_phasespace0p_));
    sig_is_signal_ = sig_inFV_ && sig_isNuE_ && sig_isCC_ && sig_has_fs_electron_ && sig_mc_no_charged_pi_above_threshold_ && sig_mc_no_fs_pi0_ && sig_has_a_proton_above_threshold_ && sig_above_trueOpAng_;
  //  std::cout<<"Done with define signal"<<std::endl;
  //  std::cout<<"Define signal : Prot true ang and ke = "<<Event->true_cos_proton_angle<<"  "<<Event->true_proton_ke<<std::endl;

    return sig_is_signal_;
}

bool NueCC0piBNB::selection(AnalysisEvent* Event) {
//std::cout<<"Welcome to selection !"<<std::endl;
 // Initialising some other variables we need

  // reco_proton_energy_corr_ = BOGUS;
  float cos_prot_theta = BOGUS;
  float Thresh_protE_corr = 0.019; // for a 50 MeV threshold: 0.019 GeV = 19 MeV , for 40 : and for 35: problems, need another method !!! 

 // float trkpid_leadProt = BOGUS;
  float x1 = 9999;
  float y1 = 9999;
  float z1 = 9999;
  float x2 = 9999;
  float y2 = 9999;
  float z2 = 9999;


  bool has_reco_proton = false;
  bool has_reco_proton2 = false;
  int shrid_good = Event->shr_id_ -1;
  int shrid_good2 = Event->shr2_id_ -1;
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
  
 //std::cout<<"Event->shr_trk_len = "<<Event->shr_trk_len<<std::endl;

  //try {

    // mc_px/py/pz are vector branches — find the leading proton as the
    // highest-momentum proton (PDG 2212) in the final state particle list


    //reco similar thing
      // Find the highest-momentum proton
      float best_recoEprot = -1.;
      float sec_best_recoEprot = -1.;
      int best_idx_reco = -1;
    //  int best_idx_reco = Event->trk_id_-1; ////test longest instead of most energetic
      int sec_best_idx_reco = -1;
    //  if(best_idx_reco >=0){ //test longest instead of most energetic
    //  best_recoEprot = Event->track_kinetic_energy_p_->at( best_idx_reco );} //test longest instead of most energetic

    //  trak_len_at_best = BOGUS;
 //   std::cout<<"nb trk reco "<< Event->track_llr_pid_score_->size()<<std::endl;
  //  std::cout<<"len of  track_kinetic_energy_p_"<< Event->track_kinetic_energy_p_->size()<<std::endl;

 for ( int i = 0; i < static_cast<int>( Event->track_llr_pid_score_->size() ); ++i ) {
if ( i >= static_cast<int>( Event->track_llr_pid_score_->size() ) ) continue;
     //      std::cout<<"nb trk reco inside for loop "<< Event->track_llr_pid_score_->size()<<std::endl;

  float trk_energy_proton_here = Event->track_kinetic_energy_p_->at( i );
if (Event->pfp_track_score_->at(i) > 0.5 && Event->track_llr_pid_score_->at(i) < 0.2){
  if(has_reco_proton == true){
    has_reco_proton2 = true;
  }
has_reco_proton = true;
if ( trk_energy_proton_here > best_recoEprot ) {
         sec_best_recoEprot = best_recoEprot;
         sec_best_idx_reco   = best_idx_reco;        
         best_recoEprot = trk_energy_proton_here;
         best_idx_reco   = i;
        }  
if(has_reco_proton2==true && trk_energy_proton_here < best_recoEprot && trk_energy_proton_here>sec_best_recoEprot){
         sec_best_recoEprot = trk_energy_proton_here;
         sec_best_idx_reco   = i;
}
      }
      }

Event->best_idx_reco = best_idx_reco;
Event->trkpid_leadProt = 9999.;
Event->reco_proton_energy_corr_ = 0;
Event->trk_len_at_best = 9999.;

Event->trk_leadProt_theta = 9999.;

if (best_recoEprot > 9998 || best_recoEprot< 0){best_recoEprot = 0.;}
if (sec_best_recoEprot > 9998 || sec_best_recoEprot< 0){sec_best_recoEprot = 0.;}
if (best_idx_reco>=0 && best_recoEprot >0){

Event->reco_proton_energy_corr_ = best_recoEprot;
if(best_recoEprot > Thresh_protE_corr){
Event->reco_proton_energy_corr_ += (0.000620/best_recoEprot) - 0.001792;}
Event->trk_leadProt_theta = TMath::Cos(Event->track_theta_->at(best_idx_reco));
Event->trkpid_leadProt = Event->track_llr_pid_score_->at(best_idx_reco);
Event->trk_len_at_best = Event->track_length_->at(best_idx_reco);

}

//recovery algo
bool is_shower_split = false;
float shr12_cos_p1_dstart = -9999.;
float tk1sh2_distance = 9999. ;
float shr2_energy = 0.;
float shr12_start_dx = 0.;
float shr12_start_dy = 0.;
float shr12_start_dz = 0.;
int shr1subclus0 = 0;
int shr1subclus1 = 0;
int shr1subclus2 = 0;
int shr2subclus0 = 0;
int shr2subclus1 = 0;
int shr2subclus2 = 0;
float x1sh2 = 0.;
float y1sh2 = 0.;
float z1sh2 = 0.;
float x1tr = 0.;
float y1tr = 0.;
float z1tr = 0.;
float tk2sh1_distance = 9999.;
float tk2sh1_angle = -9999.;

if(shrid_good >= 0){
 shr1subclus0 = Event->pfp_subclusU_->at(shrid_good);
 shr1subclus1 = Event->pfp_subclusV_->at(shrid_good);
 shr1subclus2 = Event->pfp_subclusY_->at(shrid_good);
}
if(shrid_good2 >= 0){
 shr2_energy = Event->shower_energy_y_->at(shrid_good2);
 shr2subclus0 = Event->pfp_subclusU_->at(shrid_good2);
 shr2subclus1 = Event->pfp_subclusV_->at(shrid_good2);
 shr2subclus2 = Event->pfp_subclusY_->at(shrid_good2);
 x1sh2 = Event->shower_startx_->at(shrid_good2);
 y1sh2 = Event->shower_starty_->at(shrid_good2);
 z1sh2 = Event->shower_startz_->at(shrid_good2);
 shr12_start_dx = Event->shower_startx_->at(shrid_good2)-Event->shower_startx_->at(shrid_good);
 shr12_start_dy = Event->shower_starty_->at(shrid_good2)-Event->shower_starty_->at(shrid_good);
 shr12_start_dz = Event->shower_startz_->at(shrid_good2)-Event->shower_startz_->at(shrid_good);

}
if(best_idx_reco>=0){
 x1tr = Event->track_startx_raw_->at(best_idx_reco);
 y1tr = Event->track_starty_raw_->at(best_idx_reco);
 z1tr = Event->track_startz_raw_->at(best_idx_reco);}

if(Event->n_showers_contained > 1 && Event->n_tracks_contained_ > 0){
  tk1sh2_distance = std::sqrt(pow(x1sh2-x1tr,2)+pow(y1sh2-y1tr,2)+pow(z1sh2-z1tr,2));
}

if(sec_best_idx_reco >=0 && Event->n_showers_contained > 0){
  tk2sh1_distance = std::sqrt(pow(Event->shower_startx_->at(shrid_good)-Event->track_startx_raw_->at(sec_best_idx_reco),2)+pow(Event->shower_starty_->at(shrid_good)-Event->track_starty_raw_->at(sec_best_idx_reco),2)+pow(Event->shower_startz_->at(shrid_good)-Event->track_startz_raw_->at(sec_best_idx_reco),2));
  float num21 = Event->track_dirx_->at(sec_best_idx_reco)* Event->shr_px_lead_ +Event->track_diry_->at(sec_best_idx_reco)* Event->shr_py_lead_ +Event->track_dirz_->at(sec_best_idx_reco)* Event->shr_pz_lead_ ;
  float denom21 = std::sqrt(Event->track_dirx_->at(sec_best_idx_reco)*Event->track_dirx_->at(sec_best_idx_reco)+Event->track_diry_->at(sec_best_idx_reco)*Event->track_diry_->at(sec_best_idx_reco)+Event->track_dirz_->at(sec_best_idx_reco)*Event->track_dirz_->at(sec_best_idx_reco))*std::sqrt(Event->shr_px_lead_*Event->shr_px_lead_+Event->shr_py_lead_*Event->shr_py_lead_+Event->shr_pz_lead_*Event->shr_pz_lead_);
 // std::cout<<"about to divide for tk2sh1_angle"<<std::endl;

  tk2sh1_angle = num21/denom21;
}

if(Event->n_showers_contained >= 2 && shr2_energy>=0 && shr12_start_dx != 0){
  float nume = shr12_start_dx* Event->shr_px_lead_ +shr12_start_dy* Event->shr_py_lead_  +shr12_start_dz* Event->shr_pz_lead_ ;
  float denom = std::sqrt(shr12_start_dx*shr12_start_dx+shr12_start_dy*shr12_start_dy+shr12_start_dz*shr12_start_dz)*std::sqrt(Event->shr_px_lead_*Event->shr_px_lead_+Event->shr_py_lead_*Event->shr_py_lead_+Event->shr_pz_lead_*Event->shr_pz_lead_);
  shr12_cos_p1_dstart = nume/denom;
}
if (Event->n_tracks_contained_ >0 && Event->n_showers_contained >1 && shr12_cos_p1_dstart > 0.95 && tk1sh2_distance > 60. && Event->shr_score_< 0.1 && (shr1subclus0+shr1subclus1+shr1subclus2)>3){
  is_shower_split = true;
}

if (is_shower_split == true){
  if (Event->n_showers_contained>2){
    std::cout<<"shower split for a non-nue event"<<std::endl;
  }
  Event->n_showers_contained = 1;
  Event->subcluster = shr1subclus0 + shr1subclus1 + shr1subclus2 + shr2subclus0 + shr2subclus1 + shr2subclus2;
  if(Event->shr1shr2moliereavg_ > 0)
  {
    Event->shrmoliereavg_ = Event->shr1shr2moliereavg_;
  }
}

bool is_trk1bad = false;
if ( has_reco_proton2==true && sec_best_recoEprot>0 && Event->n_tracks_contained_ > 1 && is_shower_split == false && Event->track_start_distance_->at(best_idx_reco)> 30.){
  is_trk1bad = true;
} // what about the distance for track 2 should not we check it is OK too ?

if (is_trk1bad == true){
std::cout<<"track 1 was a bad track"<<std::endl;

Event->trkpid_leadProt= Event->track_llr_pid_score_->at(sec_best_idx_reco);

//std::cout<<"about to divide for hits, shr_hits_tot_ = "<<Event->shr_hits_tot_<<" trk_hits_tot_ = "<<Event->trk_hits_tot_<<" Event->pfp_hits_->at(best_idx_reco) = "<<Event->pfp_hits_->at(best_idx_reco)<<std::endl;
Event->trk_len_at_best = Event->track_length_->at(sec_best_idx_reco);
Event->reco_proton_energy_corr_ = sec_best_recoEprot;
if(sec_best_recoEprot > Thresh_protE_corr){
 // std::cout<<"about to divide for reco Eprot"<<std::endl;

Event->reco_proton_energy_corr_ += (0.000620/sec_best_recoEprot) - 0.001792;}
Event->trk_leadProt_theta = TMath::Cos(Event->track_theta_->at(sec_best_idx_reco));
Event->n_tracks_contained_ = Event->n_tracks_contained_-1;
if (Event->n_showers_contained > 0){
Event->hits_ratio_ = Event->shr_hits_tot_/(Event->shr_hits_tot_ + Event->trk_hits_tot_- Event->pfp_hits_->at(best_idx_reco));
Event->tksh_distance = tk2sh1_distance;
Event->tksh_angle = tk2sh1_angle;

}
}

//    # note: we should redefine also pt, p

//
  
if(Event->run_nb < 14116 ){
Event->crtveto = 0;
Event->crthitpe = 0.;
Event->_closestNuCosmicDist  = 10.;
}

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

    // pre-selection
    // neutrino slice
    if (Event->nslice_ != 1) return false;
    if (Event->selected_PELEE != 1) return false;
    // vertex inside FV
    //if (!point_inside_FV( this->reco_FV(), Event->nu_vx_, Event->nu_vy_, Event->nu_vz_ )) return false;
    // at least one shower
    // shower energy (to match signal definition)
    if ( (Event->shr_energy_tot_cali_ ) < 0.07) return false;
    //if (Event->num_showers_ < 1) return false;
    // contained fraction
    //if (Event->contained_fraction_ < 0.85) return false;
    if (Event->n_tracks_contained_ <= 0) return false;
    if(is_mc_flag && (Event->_opfilter_pe_beam <=0 || Event->_opfilter_pe_veto >=20)) return false;
    

    sel_pass_preselection_ = true;

    // cosmic rejection
    // topological score
   // if (Event->topological_score_ < 0.2) return false;
    // cosmic impact parameter
    if (Event->CosmicIPAll3D_ <= 10) return false;

    sel_pass_cosmic_rejection_ = true;

    // shower identification
    // valid shower ID
  //  if (Event->shr_id_ == 0) return false; // default value, not filled
   // if (Event->trkpid_leadProt == 9999) return false; // default value, not filled
   // if(Event->best_idx_reco <0) return false;
   // if (Event->trkpid_leadProt >= (0.015*Event->track_length_->at(Event->best_idx_reco)+0.02)) return false;
    //if (Event->trkpid_leadProt >= (0.02)) return false;
   if (Event->trkpid_leadProt >= (0.015*Event->trk_len_at_best+0.02)) return false;
    
   // shower pfp generation
    //if (Event->pfp_generation_->at(Event->shr_id_-1) != 2) return false;

    // shower score
   // if (Event->shr_score_ > 0.15) return false;
    // shower hits ratio
    if (Event->hits_ratio_ <= 0.5) return false;
   // if (Event->n_tracks_contained_ < 1) return false;
  
    sel_pass_shower_identification_ = true;

    // electron identification
    // moliere average angle
   if (Event->shrmoliereavg_ >= 9) return false;
    if (Event->subcluster <= 4) return false;
    float trkfit = Event->shr_tkfit_npointsvalid/Event->shr_tkfit_npoints;
    if (trkfit >= 0.65) return false;
    if (Event->tksh_distance >= 10) return false;
    if (Event->tksh_angle <= -0.9) return false;
    if (Event->shr_trk_len >= 300) return false;
   // std::cout<<"Event->reco_proton_energy_corr_ = "<<Event->reco_proton_energy_corr_ <<std::endl;
    if (Event->reco_proton_energy_corr_ <= 0.05) return false;
    if (Event->n_showers_contained != 1) return false;
    if (Event->pi0_score <= 0.5) return false;
   if (Event->nonpi0_score <= 0.5) return false;
   // shower distance and dE/dx
 /*   if (Event->num_tracks_ > 0) {
        // track present, 2D distance-dE/dx cut
        if (Event->shr_tkfit_gap10_dedx_Y_ >= 0 && Event->shr_tkfit_gap10_dedx_Y_ < 1.75) {
            if (Event->shr_distance_ > 3) return false;
        }
        else if (Event->shr_tkfit_gap10_dedx_Y_ >= 1.75 && Event->shr_tkfit_gap10_dedx_Y_ < 2.5) {
            if (Event->shr_distance_ > 12) return false;
        }
        else if (Event->shr_tkfit_gap10_dedx_Y_ >= 2.5 && Event->shr_tkfit_gap10_dedx_Y_ < 3.5) {
            if (Event->shr_distance_ > 3) return false;
        }
        else if (Event->shr_tkfit_gap10_dedx_Y_ >= 3.5 && Event->shr_tkfit_gap10_dedx_Y_ < 4.7) {
            return false;
        }
        else if (Event->shr_tkfit_gap10_dedx_Y_ >= 4.7) {
            if (Event->shr_distance_ > 3) return false;
        }
        else return false;
    }
    else {
        // no track, 1D dE/dx cut
        if (Event->shr_tkfit_gap10_dedx_Y_ < 1.7) return false;
        if (Event->shr_tkfit_gap10_dedx_Y_ > 2.7 && Event->shr_tkfit_gap10_dedx_Y_ < 5.5) return false;
    }
   */
    // if gets to here, it has passed the selection
    sel_nu_e_cc_ = true;

    if(sel_nu_e_cc_ == true && is_shower_split == true){
      std::cout<<"I am a recovered selected event !"<<std::endl;
      std::cout<<"my electron angle is : "<<TMath::Cos(Event->shr_theta)<<std::endl;
    }
  
    return sel_nu_e_cc_;
  }


  void NueCC0piBNB::define_output_branches() {
    // Save any additional variables to the output TTree
    this->set_branch( &sig_isNuE_, "mc_is_nue" );
    this->set_branch( &sig_isCC_, "mc_is_CC" );
    this->set_branch( &sig_inFV_, "mc_vertex_in_FV" );
    this->set_branch( &sig_has_fs_electron_, "mc_has_fs_electron" );
    this->set_branch( &sig_is_signal_, "mc_is_signal" );

    this->set_branch( &sel_pass_preselection_, "sel_pass_preselection");
    this->set_branch( &sel_pass_cosmic_rejection_, "sel_pass_cosmic_rejection");
    this->set_branch( &sel_pass_shower_identification_, "sel_pass_shower_identification");
    this->set_branch( &sel_nu_e_cc_, "sel_nu_e_cc");
    this->set_branch( &sig_has_a_proton_above_threshold_, "sig_has_a_proton_above_threshold");
    this->set_branch( &sig_passed_phasespace0p_, "sig_passed_phasespace0p");
    this->set_branch( &sig_above_trueOpAng_, "sig_above_trueOpAng");
    
   this->set_branch( &reco_electron_energy_, "reco_electron_energy" );
   this->set_branch( &reco_proton_energy_, "reco_proton_energy" );
   this->set_branch( &reco_opening_ep_angle_, "reco_opening_ep_angle" );
   this->set_branch( &reco_electron_angle_, "reco_electron_angle" );
   this->set_branch( &reco_proton_angle_, "reco_proton_angle" );

   this->set_branch( &true_cos_opening_angle_, "opening_angle");
   this->set_branch( &true_proton_angle_, "proton_pz" );
   this->set_branch( &true_proton_ke_, "proton_ke" );


    this->set_branch( &mc_electron_energy_, "mc_electron_energy" );
    this->set_branch( &mc_elec_pz_, "mc_elec_pz_" );

  }
  
  void NueCC0piBNB::define_category_map() {
    /// Use NuMI CC 1e event categories
    categ_map_ = NueCC0piBNB_MAP;
  }

  void NueCC0piBNB::reset() {

    sig_isNuE_ = false;
    sig_isCC_ = false;
    sig_inFV_ = false;
    sig_has_fs_electron_ = false;
    sig_is_signal_ = false;
  
    sel_pass_preselection_ = false;
    sel_pass_cosmic_rejection_ = false;
    sel_pass_shower_identification_ = false;
    sel_pass_electron_identification_ = false;
    sel_nu_e_cc_ = false;
    sig_mc_no_charged_pi_above_threshold_ = true;
    sig_mc_no_fs_pi0_ = true;

    sig_passed_phasespace0p_ = true;
    sig_has_a_proton_above_threshold_ = false;
    sig_above_trueOpAng_ = true;

    reco_electron_energy_ = BOGUS;
    reco_electron_angle_ = BOGUS;
    reco_opening_ep_angle_ = BOGUS;
    reco_proton_energy_ = BOGUS;
    reco_proton_angle_ = BOGUS;
    mc_electron_energy_ = BOGUS;
    mc_elec_pz_ = BOGUS;
   true_cos_opening_angle_ = BOGUS;
   true_proton_angle_ = BOGUS;
   true_proton_ke_ = 0.;
}