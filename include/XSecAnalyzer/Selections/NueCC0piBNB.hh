#pragma once

// XSecAnalyzer includes
#include "XSecAnalyzer/Selections/SelectionBase.hh"

class NueCC0piBNB : public SelectionBase {

    public:

    NueCC0piBNB();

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
    bool sig_isCC_;
    bool sig_inFV_;
    bool sig_has_fs_electron_;
    bool sig_is_signal_;
    bool sig_mc_no_fs_pi0_;
    bool sig_mc_no_charged_pi_above_threshold_;
    bool sig_above_trueOpAng_ ;
    bool sig_has_a_proton_above_threshold_ ;
    bool sig_passed_phasespace0p_ ;
    bool sel_pass_preselection_;
    bool sel_pass_cosmic_rejection_;
    bool sel_pass_shower_identification_;
    bool sel_pass_electron_identification_;
    bool sel_nu_e_cc_;

    // observables
    float reco_electron_energy_;
    float mc_electron_energy_;
    float mc_elec_pz_;
    float true_elec_e;

    float reco_electron_angle_ ;
    float reco_opening_ep_angle_ ;
    float reco_proton_energy_ ;
    float reco_proton_angle_ ;
    float true_cos_opening_angle_ ;
    float true_proton_angle_ ;
    float true_proton_ke_ ;
};