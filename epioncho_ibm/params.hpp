#ifndef PARAMS_HPP
#define PARAMS_HPP

#include <string>
#include <vector>
#include <optional>
#include <stdexcept>
#include "enums.hpp"
#include <memory>
#include <cmath>

struct SequelaeParams {
    SequelaeType sequelae_type;
    SequelaeModelType sequelae_model_type;
    double base_probability;
    SequelaeProbTimeUnit prob_timescale;
    int min_age_test;
    int min_infection; 
    bool retest_tested_indivs;
    int countdown_days;
    bool status_end_countdown;
    bool use_raw_infection_for_test;

    SequelaeParams(
        SequelaeType sequelae_type, SequelaeModelType sequelae_model_type,
        double base_probability, SequelaeProbTimeUnit prob_timescale,
        int min_age_test, int min_infection, bool retest_tested_indivs,
        int countdown_days, bool status_end_countdown, bool use_raw_infection_for_test
    ) 
    : sequelae_type(sequelae_type),
      sequelae_model_type(sequelae_model_type),
      base_probability(base_probability),
      prob_timescale(prob_timescale),
      min_age_test(min_age_test),
      min_infection(min_infection),
      retest_tested_indivs(retest_tested_indivs),
      countdown_days(countdown_days),
      status_end_countdown(status_end_countdown),
      use_raw_infection_for_test(use_raw_infection_for_test)
    {}
};

struct TimestepProbSequelaeParams : SequelaeParams {
    double average_age;

    TimestepProbSequelaeParams(
        SequelaeType sequelae_type, SequelaeModelType sequelae_model_type,
        double base_probability, SequelaeProbTimeUnit prob_timescale,
        int min_age_test, int min_infection, bool retest_tested_indivs,
        int countdown_days, bool status_end_countdown, bool use_raw_infection_for_test,
        double average_age
    )
    : SequelaeParams(
        sequelae_type, sequelae_model_type,
        base_probability, prob_timescale,
        min_age_test, min_infection, retest_tested_indivs,
        countdown_days, status_end_countdown, use_raw_infection_for_test
      ),
      average_age(average_age)
    {}
};

struct ExponentialProbSequelaeParams : SequelaeParams {
    double prob_intercept;
    double prob_slope;

    ExponentialProbSequelaeParams(
        SequelaeType sequelae_type, SequelaeModelType sequelae_model_type,
        double base_probability, SequelaeProbTimeUnit prob_timescale,
        int min_age_test, int min_infection, bool retest_tested_indivs,
        int countdown_days, bool status_end_countdown, bool use_raw_infection_for_test,
        double prob_intercept, double prob_slope
    )
    : SequelaeParams(
        sequelae_type, sequelae_model_type,
        base_probability, prob_timescale,
        min_age_test, min_infection, retest_tested_indivs,
        countdown_days, status_end_countdown, use_raw_infection_for_test
      ),
      prob_intercept(prob_intercept),
      prob_slope(prob_slope)
    {}
};

struct PowerLawProbSequelaeParams : SequelaeParams {
    double prob_intercept;
    double prob_slope;

    PowerLawProbSequelaeParams(
        SequelaeType sequelae_type, SequelaeModelType sequelae_model_type,
        double base_probability, SequelaeProbTimeUnit prob_timescale,
        int min_age_test, int min_infection, bool retest_tested_indivs,
        int countdown_days, bool status_end_countdown, bool use_raw_infection_for_test,
        double prob_intercept, double prob_slope
    )
    : SequelaeParams(
        sequelae_type, sequelae_model_type,
        base_probability, prob_timescale,
        min_age_test, min_infection, retest_tested_indivs,
        countdown_days, status_end_countdown,
        use_raw_infection_for_test
      ),
      prob_intercept(prob_intercept),
      prob_slope(prob_slope)
    {}
};

struct OAESequelaeParams : PowerLawProbSequelaeParams {
    int max_age_test;
    

    OAESequelaeParams(
        SequelaeType sequelae_type, SequelaeModelType sequelae_model_type,
        double base_probability, SequelaeProbTimeUnit prob_timescale,
        int min_age_test, int min_infection, bool retest_tested_indivs,
        int countdown_days, bool status_end_countdown, bool use_raw_infection_for_test,
        double prob_intercept, double prob_slope, int max_age_test
    )
    : PowerLawProbSequelaeParams(
        sequelae_type, sequelae_model_type,
        base_probability, prob_timescale,
        min_age_test, min_infection, retest_tested_indivs,
        countdown_days, status_end_countdown, use_raw_infection_for_test,
        prob_intercept, prob_slope
      ),
      max_age_test(max_age_test)
    {}
};

struct InterventionParams {
    // Inclusive of start time, but not end time
    int start_time = 0;
    int end_time = 1;
    double interval_years = 1;
    bool pre_converted_timesteps = false;
    std::string intervention_name = "";
    InterventionType intervention_type;
    std::vector<double> application_times;

    InterventionParams(
        int start, int end, double interval_years,
        const std::string& name,
        InterventionType type
    ) 
    : start_time(start), end_time(end), interval_years(interval_years),
      intervention_name(name), intervention_type(type)
    {
        calculate_application_times();
    }

    InterventionParams(
        std::vector<double> application_times,
        bool pre_converted_timesteps,
        const std::string& name,
        InterventionType type
    ) 
    : pre_converted_timesteps(pre_converted_timesteps),
      intervention_name(name), intervention_type(type),
      application_times(application_times)
    {}

    void calculate_application_times() {
        application_times.clear();
        if (interval_years <= 0 || end_time < start_time) return;

        for (double t = start_time; t < end_time; t += interval_years) {
            application_times.push_back(t);
        }
    }
};

struct DrugParams {
    std::string drug_name = "IVM";
    double microfilaricidal_upsilon = 0.0096;
    double microfilaricidal_kappa = 1.25;
    double embryostatic_lambda_max = 32.4;
    double embryostatic_phi = 19.6;
    double permanent_infertility = 0.345;
    double allocation_proportion = 1;
};

struct TreatmentParams : public InterventionParams {
    std::vector<DrugParams> drug_params;
    int min_age_of_treatment = 5;
    double rho = 0.3;
    double total_population_coverage = 0.65;
    double proportion_never_treated = 0.0;
    bool use_infection = false;
    double infection_threshold = 0.0;

    TreatmentParams(
        int start, int end, double interval_years,
        std::string intervention_name = "IVM",
        std::vector<DrugParams> drug_params = {},
        int min_age = 5,
        double rho = 0.3,
        double proportion_never_treated = 0.0,
        double coverage = 0.65,
        bool use_infection = false,
        double infection_threshold = 0.0
    )
    : InterventionParams(start, end, interval_years, intervention_name, InterventionType::MDA),
      drug_params(drug_params),
      min_age_of_treatment(min_age),
      rho(rho),
      total_population_coverage(coverage),
      proportion_never_treated(proportion_never_treated),
      use_infection(use_infection),
      infection_threshold(infection_threshold)
    {}

    TreatmentParams(
        int start, int end, double interval_years,
        std::string intervention_name = "IVM",
        DrugParams drug_params = {},
        int min_age = 5,
        double rho = 0.3,
        double proportion_never_treated = 0.0,
        double coverage = 0.65,
        bool use_infection = false,
        double infection_threshold = 0.0
    )
    : InterventionParams(start, end, interval_years, intervention_name, InterventionType::MDA),
      drug_params(std::vector<DrugParams>{drug_params}),
      min_age_of_treatment(min_age),
      rho(rho),
      total_population_coverage(coverage),
      proportion_never_treated(proportion_never_treated),
      use_infection(use_infection),
      infection_threshold(infection_threshold)
    {}

    TreatmentParams(
        std::vector<double> application_times,
        bool pre_converted_timesteps,
        std::string intervention_name = "IVM",
        std::vector<DrugParams> drug_params = {},
        int min_age = 5,
        double rho = 0.3,
        double proportion_never_treated = 0.0,
        double coverage = 0.65,
        bool use_infection = false,
        double infection_threshold = 0.0
    )
    : InterventionParams(application_times, pre_converted_timesteps, intervention_name, InterventionType::MDA),
      drug_params(drug_params),
      min_age_of_treatment(min_age),
      rho(rho),
      total_population_coverage(coverage),
      proportion_never_treated(proportion_never_treated),
      use_infection(use_infection),
      infection_threshold(infection_threshold)
    {}

    TreatmentParams(
        std::vector<double> application_times,
        bool pre_converted_timesteps,
        std::string intervention_name = "IVM",
        DrugParams drug_params = {},
        int min_age = 5,
        double rho = 0.3,
        double proportion_never_treated = 0.0,
        double coverage = 0.65,
        bool use_infection = false,
        double infection_threshold = 0.0
    )
    : InterventionParams(application_times, pre_converted_timesteps, intervention_name, InterventionType::MDA),
      drug_params(std::vector<DrugParams>{drug_params}),
      min_age_of_treatment(min_age),
      rho(rho),
      total_population_coverage(coverage),
      proportion_never_treated(proportion_never_treated),
      use_infection(use_infection),
      infection_threshold(infection_threshold)
    {}
};

struct VectorControlParams: public InterventionParams {
    std::vector<double> efficacies;

    VectorControlParams(
        int start, int end, double interval_years,
        double efficacy, int bounce_back_intervals = 0,
        std::string intervention_name = ""
    )
    : InterventionParams(
        start, end + 1 + (bounce_back_intervals * interval_years), interval_years,
        intervention_name, InterventionType::VectorControl
      )
    {
        for (std::size_t t = 0; t < application_times.size(); ++t)
            efficacies.push_back(efficacy);
    }

    VectorControlParams(
        int start, int end, double interval_years,
        std::vector<double> efficacy, int bounce_back_intervals = 0,
        std::string intervention_name = ""
    )
    : InterventionParams(
        start, end + (bounce_back_intervals * interval_years), interval_years,
        intervention_name, InterventionType::VectorControl
      ),
      efficacies(efficacy)
    {
        if (efficacies.size() != application_times.size()) {
            if (efficacies.size() == 1) {
                for (std::size_t t = 0; t < application_times.size(); ++t)
                    efficacies.push_back(efficacies[0]);
            } else {
                throw std::invalid_argument(
                    "Efficacy size must match application_times size."
                );
            }
        }
    }

    VectorControlParams(
        std::vector<double> application_times,
        bool pre_converted_timesteps,
        std::vector<double> efficacy,
        std::string intervention_name = ""
    )
    : InterventionParams(
        application_times,
        pre_converted_timesteps,
        intervention_name, InterventionType::VectorControl
      ),
      efficacies(efficacy)
    {
        if (efficacies.size() != application_times.size()) {
            if (efficacies.size() == 1) {
                for (std::size_t t = 0; t < application_times.size(); ++t)
                    efficacies.push_back(efficacies[0]);
            } else {
                throw std::invalid_argument(
                    "Efficacy size must match application_times size."
                );
            }
        }
    }
};

struct WormParams {
    double y_w = 0.09953;
    double d_w = 6.00569;
    int initial_worms = 1;
    int worm_age_stages = 21;
    double q_w = 1.0; // year(s) spend in each worm compartmenmt
    int max_worm_age = 21;
    double fecundity_worms_F = 70.0;
    double fecundity_worms_G = 0.72;
    double omega = 0.59;
    double lambda_zero = 0.33;
    double sex_ratio = 0.5;
    double epsilon = 1.158305; // mf production per worm
    double l3_delay = 10.0 * 28;  // days, assuming 28 days per month
};

struct BlackflyParams {
    double delta_h_zero; // = 0.1864987;
    double delta_h_inf; // = 0.002772749;
    double blackfly_mort_per_fly_per_year = 26.0;
    double blackfly_mort_from_mf_per_fly_per_year = 0.39;
    double mu_L3 = 52.0;
    double a_H = 0.8;
    double l1_l2_per_larva_per_year = 201.6189;
    double l2_l3_per_larva_per_year = 207.7384;
    double delta_v0 = 0.0166;
    double c_v = 0.0205;
    double initial_L3 = 0.03;
    double initial_L2 = 0.03;
    double initial_L1 = 0.03;
    double human_blood_index = 0.63;
    double x1 = -1;
    double hbi_lb = 0.63;
    double gonotrophic_cycle_length = 1.0 / 104.0;
    double c_h; // = 0.004900419;
    double bite_rate_per_person_per_year = 1000.0;
    double l1_delay = 4.0;   // days
    bool manual_density_dependence_params = false;
    double k0 = 0.0054; // 95% CI = (0.0012, 0.0097)
    double k1 = 0.1459; // 95% CI = (0.0548, 0.237)
    bool use_density_dependence = true;
    
    void update_density_dependent_parameters(double k_E) {
        if (manual_density_dependence_params) {
            return;
        }
        if (!use_density_dependence) {
            c_h = 0; delta_h_inf = 0.003; delta_h_zero = 0.003;
            return;
        }
        if(k_E == 0.2) {
            c_h = 0.008; delta_h_inf = 0.003; delta_h_zero = 0.385;
        } else if (k_E == 0.3) {
            c_h = 0.005; delta_h_inf = 0.003; delta_h_zero =  0.186;
        } else if (k_E == 0.4) {
            c_h = 0.004; delta_h_inf = 0.002; delta_h_zero = 0.118;
        } else {
            throw std::invalid_argument(
                "k_E value must be 0.2, 0.3, or 0.4"
            );
        }
    }
};

struct MicrofilariaeParams {
    double mf_move_rate = 8.13333;
    int mf_age_stages = 21;
    double q_m = 0.125; // year(s) spend in each mf compartmenmt
    double max_mf_age = 2.5;
    double initial_mf = 0.0;
    double y_m = 1.089;
    double d_m = 1.428;
    double kmf_const = 15;
    bool use_kmf_const = true;
    double slope_kmf = 0.0478;
    double initial_kmf = 0.313;
};

struct ExposureParams {
    double Q = 1.2;
    double male_exposure_exponent = 0.007;
    double female_exposure_exponent = -0.023;
    bool use_onchosim_exposure = false;
    double onchosim_male_max_exp_age = 20;
    double onchosim_female_max_exp_age = 20;
    double onchosim_male_max_exp = 1;
    double onchosim_female_max_exp = 0.7;
};

struct HumanParams {
    int min_skinsnip_age = 5;
    int max_human_age = 80;
    int mean_human_age = 50;
    int skin_snip_weight = 2;
    int skin_snip_number = 2;
    double gender_ratio = 0.5;
    double prop_serorevert_fast = 0.5;
};

struct BaseParams {
    int seed = 0;
    int n_people = 1000;
    double k_E = 0.3;
    double delta_time_days = 1.0;
    double year_length_days = 366.0;
    double month_length_days = 28.0;
    ComplexModelType model_type = ComplexModelType::Single_Village_Vector;
    int num_villages = 1;
    std::vector<double> biting_rate_allocation = { 1.0 }; 
};

struct Params {
    BaseParams base;
    WormParams worms;
    BlackflyParams blackfly;
    MicrofilariaeParams mf;
    ExposureParams exposure;
    HumanParams human;
    std::vector<std::unique_ptr<SequelaeParams>> sequelae_params;

    Params() = default;

    Params(const Params& other)
    : base(other.base), blackfly(other.blackfly), worms(other.worms),
      mf(other.mf), exposure(other.exposure), human(other.human)
    {
        for (const auto& seq : other.sequelae_params) {
            sequelae_params.push_back(std::make_unique<SequelaeParams>(*seq));
        }
    }
    Params& operator=(const Params&) = default;

    Params(Params&&) = default;
    Params& operator=(Params&&) = default;
};

struct InputParams {
    Params params;
    std::vector<TreatmentParams> treatments;
    std::vector<VectorControlParams> vector_control;

    InputParams() = default;

    InputParams(
        Params params, 
        std::vector<TreatmentParams> treatments = {},
        std::vector<VectorControlParams> vector_control = {}
    )
    : params(std::move(params)),
      treatments(treatments),
      vector_control(vector_control)
    {
        this->params.blackfly.update_density_dependent_parameters(params.base.k_E);
    }
};

struct OutputInfo {
    std::vector<ModelOutputOption> outputs_to_track;
    std::vector<double> output_time_years;
    std::vector<double> pretty_time_years; // in case users want to label time t = 0 as 1900, etc.
    int num_villages;
    
    int start_age = 0;
    int end_age = 80;
    int year_label_start = 0;

    double anti_ov16_test_sens = 0.80;
    double anti_ov16_test_spec = 0.99;

    OutputInfo(
        double end_time_years, double start_time_years = 0,
        double interval_years = 1.0, int num_villages = 1,
        int start_age = 0, int end_age = 80,
        int year_label_start = 0,
        double anti_ov16_test_sens = 0.80, double anti_ov16_test_spec = 0.99,
        std::vector<ModelOutputOption> outputs_to_track = {ModelOutputOption::mf_prevalence, ModelOutputOption::adjusted_ov16_seroprevalence}
    )
    : outputs_to_track(outputs_to_track),
      num_villages(num_villages),
      start_age(start_age), end_age(end_age),
      year_label_start(year_label_start),
      anti_ov16_test_sens(anti_ov16_test_sens), 
      anti_ov16_test_spec(anti_ov16_test_spec)
    {
        for (double t = start_time_years; t < end_time_years; t += interval_years) {
            output_time_years.push_back(t);
            pretty_time_years.push_back(year_label_start + t);
        }
    }

    OutputInfo(
        std::vector<double> output_time_years,
        int num_villages = 1,
        int start_age = 0, int end_age = 80,
        int year_label_start = 0,
        double anti_ov16_test_sens = 0.80, double anti_ov16_test_spec = 0.99,
        std::vector<ModelOutputOption> outputs_to_track = {ModelOutputOption::mf_prevalence, ModelOutputOption::adjusted_ov16_seroprevalence}
    )
    : output_time_years(output_time_years),
      num_villages(num_villages),
      start_age(start_age), end_age(end_age),
      year_label_start(year_label_start),
      anti_ov16_test_sens(anti_ov16_test_sens), 
      anti_ov16_test_spec(anti_ov16_test_spec),
      outputs_to_track(outputs_to_track)
    {}
};

#endif
