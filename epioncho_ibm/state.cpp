#include "state.hpp"

State::State(Params params)
    : params(std::move(params)),
      timestep_years(
        params.base.delta_time_days
        / params.base.year_length_days
      ),
      people(params.base.num_villages, People(params.base.n_people))
{
    generator = std::mt19937(this->params.base.seed);

    int total_population_size = this->params.base.num_villages * this->params.base.n_people;
    std::vector<double> all_exposure_heterogeneity(total_population_size);
    for (int pop_id = 0; pop_id < (int)people.size(); ++pop_id) {
        people[pop_id].initialize_from_params(
            generator,
            pop_id,
            this->params.base.biting_rate_allocation[pop_id],
            timestep_years,
            this->params.base.delta_time_days,
            this->params.base.k_E,
            this->params.human,
            this->params.worms,
            this->params.mf,
            this->params.blackfly,
            this->params.sequelae_params
        );
        int pop_start_index = (pop_id * people[pop_id].population_size);
        for (int p = 0; p < people[pop_id].population_size; ++p) {
            all_exposure_heterogeneity[pop_start_index + p] = people[pop_id].exposure_heterogeneity[p];
        }
    }
    

    blackflies = std::make_shared<BlackflyPopulation>(
        BlackflyPopulation(
            total_population_size, 
            this->params.blackfly,
            all_exposure_heterogeneity,
            this->params.base.delta_time_days
        )
    );
    for (auto& pop : people) {
        pop._set_blackfly_pointer(blackflies);
    }
}

std::vector<int> State::get_sub_population(int population_id, int age_start, int age_end) {
    return people[population_id].get_sub_population(age_start, age_end);
}

double State::mf_intensity(int population_id, const std::vector<int>& filtered_individuals, int incubation_time_hours) {
    double total_intensity = 0.0;
    if (incubation_time_hours > 100) {
        total_intensity += 100;
    }
    for (auto& indiv : filtered_individuals) {
        total_intensity += people[population_id].microfilariae.get_skin_snip_load_person(
            generator, indiv, params.human.skin_snip_weight, params.human.skin_snip_number,
            people[population_id].fertile_female_worms.get_raw_load(indiv) + people[population_id].infertile_female_worms.get_raw_load(indiv)
        );
    }
    return total_intensity / filtered_individuals.size();
}

double State::mf_prevalence(int population_id, const std::vector<int>& filtered_individuals, int incubation_time_hours) {
    double total_prevalence = 0.0;
    if (incubation_time_hours > 100) {
        return 0.0;
    }
    for (auto& indiv : filtered_individuals) {
        total_prevalence += people[population_id].microfilariae.get_skin_snip_load_person(
            generator, indiv, params.human.skin_snip_weight, params.human.skin_snip_number,
            people[population_id].fertile_female_worms.get_raw_load(indiv) + people[population_id].infertile_female_worms.get_raw_load(indiv)
        ) > 0;
    }
    return total_prevalence / filtered_individuals.size();
}

void State::update_state_summary(int population_id, const std::vector<int>& filtered_individuals, StateSummary& summary) {
    auto& population = people[population_id];
    summary.total_individuals = filtered_individuals.size();
    for (auto& indiv : filtered_individuals) {
        summary.pop_male_worm_load += population.male_worms.get_raw_load(indiv);
        summary.pop_fertile_female_worm_load += population.fertile_female_worms.get_raw_load(indiv);
        summary.pop_infertile_female_worm_load += population.infertile_female_worms.get_raw_load(indiv);
        summary.pop_perm_sterile_female_worm_load += population.sterilized_female_worms.get_raw_load(indiv);

        summary.pop_raw_microfilarial_load += population.microfilariae.get_raw_load(indiv);

        summary.l3_per_blackfly = population.mean_l3_per_blackfly();
        summary.l3_prevalence_blackflies = population.mean_l3_prevalence_blackflies();

        double total_female_worms = population.fertile_female_worms.get_raw_load(indiv) + population.infertile_female_worms.get_raw_load(indiv);

        double skin_snip_mf_count = population.microfilariae.get_skin_snip_load_person(
            generator, indiv, params.human.skin_snip_weight, params.human.skin_snip_number,
            total_female_worms
        );
        double mf_load = population.microfilariae.get_raw_load(indiv);
        summary.pop_skin_snip_microfilarial_load += skin_snip_mf_count;
        summary.skin_snip_positives += skin_snip_mf_count > 0;

        summary.raw_ov16_seropositives += population.ov16_serostatus[indiv];
        summary.adjusted_ov16_seropositives += population.sample_serostatus_individual(indiv, summary.anti_ov16_test_sens, summary.anti_ov16_test_spec);

        for (size_t s = 0; s < population.sequelae.size(); ++s) {
            summary.sequelae_positives[s] += population.sequelae[s]->indiv_status(indiv);
        }
    }
}