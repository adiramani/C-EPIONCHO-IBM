#include "model_outputs.hpp"
#include <fstream>
#include <string>


ModelOutputs::ModelOutputs(const OutputInfo output_info, int model_iteration) 
    : output_info(output_info),
      model_iteration(model_iteration)
{
    n_storage_times = output_info.output_time_years.size();
    num_villages = output_info.num_villages;
    outputs.resize(output_info.output_time_years.size() * output_info.outputs_to_track.size() * output_info.num_villages);
}

bool ModelOutputs::should_update(int current_timestep, double timestep_years) {
    return round(output_info.output_time_years[output_index] / timestep_years) == current_timestep;
}

static double return_metric(StateSummary& s, ModelOutputOption metric) {
    switch(metric) {
        case ModelOutputOption::population_size: return s.total_individuals;
        case ModelOutputOption::mf_prevalence: return s.mean_mf_prevalence();
        case ModelOutputOption::true_ov16_seroprevalence: return s.mean_raw_ov16_seroprevalence();
        case ModelOutputOption::adjusted_ov16_seroprevalence: return s.mean_adjusted_ov16_seroprevalence();
        case ModelOutputOption::mf_intensity: return s.mean_skin_snip_mf_count();
        case ModelOutputOption::worm_load: return s.mean_worm_load();
        case ModelOutputOption::male_worm_load: return s.mean_male_worm_load();
        case ModelOutputOption::female_worm_load: return s.mean_female_worm_load();
        case ModelOutputOption::fertile_female_worm_load: return s.mean_fertile_female_worm_load();
        case ModelOutputOption::infertile_female_worm_load: return s.mean_infertile_female_worm_load();
        case ModelOutputOption::perm_sterile_female_worm_load: return s.mean_perm_sterile_female_worm_load();
        case ModelOutputOption::compliance_percent: return s.percent_never_treated();
        case ModelOutputOption::severe_itch_prevalence: return s.sequelae_prevalence(SequelaeType::SevereItch);
        case ModelOutputOption::rsd_prevalence: return s.sequelae_prevalence(SequelaeType::ReactiveSkinDisease);
        case ModelOutputOption::atrophy_prevalence: return s.sequelae_prevalence(SequelaeType::Atrophy);
        case ModelOutputOption::hanging_groin_prevalence: return s.sequelae_prevalence(SequelaeType::HangingGroin);
        case ModelOutputOption::depigmentation_prevalence: return s.sequelae_prevalence(SequelaeType::Depigmentation);
        case ModelOutputOption::blindness_prevalence: return s.sequelae_prevalence(SequelaeType::Blindness);
        case ModelOutputOption::visual_impairment_prevalence: return std::min(s.sequelae_prevalence(SequelaeType::Blindness) * 1.78, 1.0);
        case ModelOutputOption::oae_prevalence: return s.sequelae_prevalence(SequelaeType::OAE);
        case ModelOutputOption::l3_per_blackfly: return s.mean_l3_per_blackfly();
        case ModelOutputOption::l3_prevalence_blackflies: return s.mean_l3_prevalence_blackflies();
        default: return 0.0;
    }
}

void ModelOutputs::update(State& state) {
    for (auto& pop : state.people) {
        std::vector<int> inds = state.get_sub_population(pop.population_id, output_info.start_age, output_info.end_age);
        int num_sequelae = pop.sequelae.size();
        std::vector<SequelaeType> active_sequelae(num_sequelae);
        for (int i = 0; i < num_sequelae; ++i)
            active_sequelae[i] = pop.sequelae[i]->get_type();
        StateSummary summary = StateSummary(
            active_sequelae, output_info.anti_ov16_test_sens, output_info.anti_ov16_test_spec
        );
        state.update_state_summary(pop.population_id, inds, summary);
        size_t num_metrics = output_info.outputs_to_track.size();
        for(size_t i = 0; i < num_metrics; ++i) {
            ModelOutputOption curr_type = output_info.outputs_to_track[i];
            outputs[(i + pop.population_id * (int)num_metrics) * n_storage_times + output_index] = return_metric(summary, curr_type);
        }
    }
    output_index++;
}

void ModelOutputs::write(const std::string& path, bool update) const {
    std::ofstream f;

    if (update)
        f.open(path, std::ios::app);
    else {
        f.open(path);
        // Header
        f << "output_year,iteration,population_id,age_start,age_end";
        for (const auto& output_type : output_info.outputs_to_track) {
            f << "," << output_types_to_string(output_type);
        }
        f << "\n";
    }

    // Rows — one per output timepoint
    const size_t num_timepoints = output_info.output_time_years.size();
    const size_t num_metrics = output_info.outputs_to_track.size();
    for (std::size_t t = 0; t < num_timepoints; ++t) {
        for (int pop_id = 0; pop_id < num_villages; ++pop_id) {
            f << output_info.pretty_time_years[t];
            f << "," << model_iteration << ",";
            f << pop_id << "," << output_info.start_age << "," << output_info.end_age;
            for (std::size_t i = 0; i < num_metrics; ++i) {
                f << "," << outputs[((int)i + pop_id * (int)num_metrics) * (int)num_timepoints + t];
            }
            f << "\n";
        }
    }
}