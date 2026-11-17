#pragma once

// XSecAnalyzer includes
#include "XSecAnalyzer/Selections/SelectionBase.hh"

class NumuCC0pi0pBNB : public SelectionBase {

    public:

    NumuCC0pi0pBNB();

    virtual int categorize_event( AnalysisEvent* event ) override final;
    virtual void compute_reco_observables( AnalysisEvent* event ) override final;
    virtual void compute_true_observables( AnalysisEvent* event ) override final;
    virtual void define_category_map() override final;
    virtual void define_constants() override final;
    virtual void define_output_branches() override final;
    virtual bool define_signal( AnalysisEvent* event ) override final;
    virtual void reset() override final;
    virtual bool selection( AnalysisEvent* event ) override final;

    private:

    bool sig_isNuE_;
    bool sig_isNuMU_;
    bool sig_isCC_;
    bool sig_inFV_;
    bool sig_has_fs_electron_;
    bool sig_has_fs_muon_;
    bool sig_is_signal_;
    bool sig_mc_no_fs_pi0_;
    bool sig_mc_no_charged_pi_above_threshold_;
    bool sig_above_trueOpAng_ ;
    bool sig_above_trueOpAng_mu_ ;
    bool sig_has_a_proton_above_threshold_ ;
    bool sig_passed_phasespace0p_ ;
    bool sig_passed_phasespace0p_mu_ ;
    bool sel_pass_preselection_;
    bool sel_pass_cosmic_rejection_;
    bool sel_pass_shower_identification_;
    bool sel_pass_electron_identification_;
    bool sel_nu_e_cc_;
    bool sel_nu_mu_cc_;

    // observables
    float reco_electron_energy_;
    float mc_electron_energy_;
    float true_elec_e;

    float reco_electron_angle_ ;
    float reco_opening_ep_angle_ ;
    float reco_proton_energy_ ;
    float reco_proton_angle_ ;

    float true_proton_angle_ ;
    float true_proton_ke_ ;

    float true_muon_e_ ;
    float true_muon_pz_ ;
    float true_cos_mu_opening_angle_ ;

    float muon_energy_  ;
    float cos_muon_theta_   ;
    float muon_Prot_Ang_  ;
};