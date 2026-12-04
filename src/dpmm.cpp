// [[Rcpp::depends(RcppEigen)]]
#include <RcppEigen.h>
#include <algorithm>
#include "dpmm/kernel_parameters.hpp"
#include "dpmm/partition.hpp"
#include "dpmm/weights.hpp"
#include "dpmm/coupling.hpp"
#include "dpmm/persistent_ot_solve.hpp"

using namespace Rcpp;

// [[Rcpp::export]]
List dpmm_make_kernel_params(const Eigen::Map<Eigen::MatrixXd>& data, double sd0_val, double sd1_val, double alpha) {
    int D = data.cols();
    double Prec0 = 1.0 / (sd0_val * sd0_val);
    double Prec1 = 1.0 / (sd1_val * sd1_val);
    double Sig1  = sd1_val * sd1_val;
    double inv_tv_new = 1.0 / (sd0_val * sd0_val + sd1_val * sd1_val);
    double log_new_base = std::log(alpha) + 0.5 * D * std::log(inv_tv_new / (2.0 * M_PI));

    return List::create(
        Named("data") = Rcpp::wrap(data), Named("N") = (int)data.rows(), Named("D") = D, Named("alpha") = alpha,
        Named("Prec0") = Prec0, Named("Prec1") = Prec1, Named("Sig1") = Sig1,
        Named("inv_tv_new") = inv_tv_new, Named("log_new_base") = log_new_base);
}

// ---------------------------
// Single-chain MCMC
// ---------------------------

// This is templated because Rcpp refuses to optimize otherwise
template <typename UnifFn>
void gibbs_sweep(Partition& p, UnifFn unif_fn, const KernelParams& params) {
    std::vector<double> log_weights;
    for (int n = 0; n < params.N; ++n) {
        pop_idx(p, n, params);
        gibbs_assignment_probs(p, n, log_weights, params);
        int newk = sample_categorical(log_weights, unif_fn());
        push_idx(p, n, newk, params);
    }
}

// [[Rcpp::export]]
List dpmm_single_kernel(List state, List params_list) {
    KernelParams params = kernel_params_from_list(params_list);
    Partition p = partition_from_state(state);
    gibbs_sweep(p, unif_rand, params);
    return state_from_partition(p);
}

// ---------------------------
// Coupled MCMC
// ---------------------------

inline void normalize_log_weights(std::vector<double>& lw) {
    double lmax = *std::max_element(lw.begin(), lw.end());
    double sum = 0.0;
    for (double& w : lw) { w = std::exp(w - lmax); sum += w; } // logsumexp
    for (double& w : lw) w /= sum;
}

// This is templated because Rcpp refuses to optimize otherwise
template <typename UnifFn>
void coupled_gibbs_step(int n, Partition& X, Partition& Y, IntersectionMatrix& imat,
                        std::vector<double>& wx, std::vector<double>& wy,
                        MatrixXdRowMajor& cost, MatrixXdRowMajor& G,
                        PersistentOtSolver& solver, UnifFn unif_fn, const KernelParams& params) {
    int Xc = X.z[n], Yc = Y.z[n];
    imat(Xc, Yc)--;

    // pop the curent datapoint that's being updated 
    int KX_before = X.nClusts(), KY_before = Y.nClusts();
    pop_idx(X, n, params);
    if (X.nClusts() < KX_before) imat.delete_row(Xc);
    pop_idx(Y, n, params);
    if (Y.nClusts() < KY_before) imat.delete_col(Yc);

    // compute normalized transition probabilities
    gibbs_assignment_probs(X, n, wx, params);
    gibbs_assignment_probs(Y, n, wy, params);
    normalize_log_weights(wx);
    normalize_log_weights(wy);

    // solve the OT problem
    build_cost_matrix(X, Y, imat, cost);
    int rows = X.nClusts() + 1, cols = Y.nClusts() + 1;
    G.conservativeResize(rows, cols);
    G.setZero();
    solver.solve(rows, cols, wx.data(), wy.data(), cost.data(), G.data());

    auto [newx, newy] = sample_from_coupling(G, unif_fn());

    if (newx == X.nClusts()) imat.append_row();
    if (newy == Y.nClusts()) imat.append_col();

    push_idx(X, n, newx, params);
    push_idx(Y, n, newy, params);
    imat(newx, newy)++;
}

// This is templated because Rcpp refuses to optimize otherwise
template <typename UnifFn>
void coupled_gibbs_sweep(Partition& X, Partition& Y, IntersectionMatrix& imat, UnifFn unif_fn, const KernelParams& params) {
    std::vector<double> wx, wy;
    MatrixXdRowMajor cost, G;
    PersistentOtSolver solver; // Set up OT solver once, and re-use its digraph structure across the entire sweep
    for (int n = 0; n < params.N; ++n) {
        coupled_gibbs_step(n, X, Y, imat, wx, wy, cost, G, solver, unif_fn, params);
    }
}

// [[Rcpp::export]]
List dpmm_coupled_kernel(List state1, List state2, List params_list) {
    KernelParams params = kernel_params_from_list(params_list);
    Partition X = partition_from_state(state1);
    Partition Y = partition_from_state(state2);
    IntersectionMatrix imat = build_intersection_matrix(X, Y);

    coupled_gibbs_sweep(X, Y, imat, unif_rand, params);

    bool identical = (partition_distance(X, Y, imat) == 0);
    if(identical) Y = X; // We make the representation of the partition exactly identical for the downstream R code
    return List::create(Named("state1") = state_from_partition(X),
                        Named("state2") = state_from_partition(Y),
                        Named("identical") = identical);
}

