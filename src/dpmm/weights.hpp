#pragma once
#include "partition.hpp"
#include <vector>
#include <cmath>
#include <algorithm>

// Unnormalized Gibbs log-weights for p(z_n = k | z_{-n}, x): one per
// existing cluster, plus a new cluster at index K.
inline void gibbs_assignment_probs(const Partition& p, int n, std::vector<double>& log_weights,
                                    const KernelParams& params) {
    int K = p.nClusts();
    log_weights.assign(K + 1, 0.0);
    Eigen::VectorXd xn = params.data.row(n).transpose();

    for (int k = 0; k < K; ++k) {
        double sq = (p.c_mean.col(k) - xn).squaredNorm();
        log_weights[k] = p.log_norm_consts[k] - 0.5 * p.inv_tv[k] * sq;
    }
    log_weights[K] = params.log_new_base - 0.5 * params.inv_tv_new * xn.squaredNorm();
}

// Exponentiates log_weights in place (log-sum-exp stabilized) and draws a
// cluster index by inversion. Compares u against the running unnormalized
// sum rather than normalizing first -- one fewer pass over the vector.
inline int sample_categorical(std::vector<double>& log_weights, double u) {
    double lmax = *std::max_element(log_weights.begin(), log_weights.end());
    double sum = 0.0;
    for (double& w : log_weights) { w = std::exp(w - lmax); sum += w; }

    double target = u * sum, cum = 0.0;
    for (size_t k = 0; k < log_weights.size(); ++k) {
        cum += log_weights[k];
        if (target < cum) return (int)k;
    }
    return (int)log_weights.size() - 1;
}
