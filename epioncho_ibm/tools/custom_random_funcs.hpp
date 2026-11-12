#ifndef CUSTOM_RANDOM_FUNCS_HPP
#define CUSTOM_RANDOM_FUNCS_HPP

#include <random>


static inline int small_binomial(std::mt19937& gen, int n, double p) {
    std::uniform_real_distribution<double> rand_gen(0.0, 1.0);
    int successes = 0;
    for (int i = 0; i < n; ++i)
        successes += (rand_gen(gen) < p);
    return successes;
}

static int sample_negative_binomial(std::mt19937& gen, double size, double mu) {
    // R's rnbinom(size=k, mu=μ) samples counts with mean μ and shape k
    // Using the gamma-Poisson mixture representation:
    // 1. Sample lambda from Gamma(shape=k, scale=μ/k)
    // 2. Sample count from Poisson(lambda)
    std::gamma_distribution<double> gamma_dist(size, mu / size);
    double lambda = gamma_dist(gen);
    std::poisson_distribution<int> poisson_dist(lambda);
    return poisson_dist(gen);
}


#endif