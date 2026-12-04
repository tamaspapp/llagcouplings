#pragma once
#include <RcppEigen.h>
#include <vector>
#include <cmath>
#include "kernel_parameters.hpp"

// Partition state, mirroring src/dpmm/partition.hpp's Partition but with
// scalar (not D-vector) posterior precision, since it doesn't vary by
// dimension in the isotropic case. N/D live in KernelParams, not here.
//   z[n]                : 0-indexed cluster label of point n
//   sums[,k], c_mean[,k]: D-vectors (vary by dimension)
//   inv_tv[k]           : scalar posterior precision 1/(c_sig_k + Sig1)
//   log_norm_consts[k]  : log(size_k) + 0.5*D*log(inv_tv_k / 2pi)
struct Partition {
    std::vector<int> z;
    std::vector<int> sizes;
    Eigen::MatrixXd sums, c_mean; // D x K
    std::vector<double> inv_tv, log_norm_consts;

    int nClusts() const { return (int)sizes.size(); }
};

// Recompute cluster k's cached posterior mean/precision/normalizer from its
// current size and sum.
inline void recompute_lnc(Partition& p, int k, const KernelParams& params) {
    double c_sig = 1.0 / (params.Prec0 + p.sizes[k] * params.Prec1);
    p.inv_tv[k] = 1.0 / (c_sig + params.Sig1);
    p.c_mean.col(k) = c_sig * params.Prec1 * p.sums.col(k);
    p.log_norm_consts[k] = std::log((double)p.sizes[k]) + 0.5 * params.D * std::log(p.inv_tv[k] / (2.0 * M_PI));
}

// Remove point n from its current cluster; if the cluster empties, shift
// every cluster above it down by one slot and relabel.
inline void pop_idx(Partition& p, int n, const KernelParams& params) {
    int c = p.z[n];
    p.sizes[c]--;
    p.sums.col(c) -= params.data.row(n).transpose();

    if (p.sizes[c] > 0) { recompute_lnc(p, c, params); return; }

    int K = p.nClusts();
    for (int i = c; i < K - 1; ++i) {
        p.sums.col(i)         = p.sums.col(i + 1);
        p.c_mean.col(i)       = p.c_mean.col(i + 1);
        p.inv_tv[i]           = p.inv_tv[i + 1];
        p.sizes[i]            = p.sizes[i + 1];
        p.log_norm_consts[i]  = p.log_norm_consts[i + 1];
    }
    for (int& zn : p.z) if (zn > c) zn--;
    p.sums.conservativeResize(Eigen::NoChange, K - 1);
    p.c_mean.conservativeResize(Eigen::NoChange, K - 1);
    p.inv_tv.pop_back();
    p.sizes.pop_back();
    p.log_norm_consts.pop_back();
}

// Assign point n to cluster k (k == nClusts() means a brand-new cluster).
inline void push_idx(Partition& p, int n, int k, const KernelParams& params) {
    if (k == p.nClusts()) {
        p.sums.conservativeResize(Eigen::NoChange, k + 1);   p.sums.col(k).setZero();
        p.c_mean.conservativeResize(Eigen::NoChange, k + 1); p.c_mean.col(k).setZero();
        p.inv_tv.push_back(0.0);
        p.sizes.push_back(0);
        p.log_norm_consts.push_back(0.0);
    }
    p.z[n] = k;
    p.sizes[k]++;
    p.sums.col(k) += params.data.row(n).transpose();
    recompute_lnc(p, k, params);
}

// Partition <-> R list, shared by the marginal and coupled kernels (each
// chain's state crosses the R/C++ boundary in this format).
inline Partition partition_from_state(const Rcpp::List& st) {
    Partition p;
    Rcpp::IntegerVector pos = st["position"];
    p.z.resize(pos.size());
    for (int n = 0; n < pos.size(); ++n) p.z[n] = pos[n] - 1; // Because R uses 1-indexing (1,2,...) for cluster labels
    p.sizes = Rcpp::as<std::vector<int>>(st["sizes"]);
    p.sums = Rcpp::as<Eigen::MatrixXd>(st["sums"]);
    p.c_mean = Rcpp::as<Eigen::MatrixXd>(st["c_mean"]);
    p.inv_tv = Rcpp::as<std::vector<double>>(st["inv_tv"]);
    p.log_norm_consts = Rcpp::as<std::vector<double>>(st["log_norm_consts"]);
    return p;
}

inline Rcpp::List state_from_partition(const Partition& p) {
    Rcpp::IntegerVector pos(p.z.size());
    for (size_t n = 0; n < p.z.size(); ++n) pos[n] = p.z[n] + 1;
    return Rcpp::List::create(Rcpp::Named("position") = pos, Rcpp::Named("sizes") = Rcpp::wrap(p.sizes),
                               Rcpp::Named("sums") = Rcpp::wrap(p.sums), Rcpp::Named("c_mean") = Rcpp::wrap(p.c_mean),
                               Rcpp::Named("inv_tv") = Rcpp::wrap(p.inv_tv),
                               Rcpp::Named("log_norm_consts") = Rcpp::wrap(p.log_norm_consts));
}
