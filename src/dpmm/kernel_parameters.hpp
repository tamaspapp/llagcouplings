#pragma once
#include <RcppEigen.h>

// Cheap passing of data from R to C++ (copies pointers only)
struct KernelParams {
    Eigen::Map<const Eigen::MatrixXd> data;
    int N, D;
    double alpha;
    double Prec0, Prec1, Sig1;
    double log_new_base, inv_tv_new;

    explicit KernelParams(const Rcpp::NumericMatrix& mat)
      : data(mat.begin(), mat.nrow(), mat.ncol()) {}
};

// Reconstructs the C++ struct from the R list on every kernel call
inline KernelParams kernel_params_from_list(const Rcpp::List& pr) {
    Rcpp::NumericMatrix mat = pr["data"];
    KernelParams params(mat);
    params.N = pr["N"];
    params.D = pr["D"];
    params.alpha = pr["alpha"];
    params.Prec0 = pr["Prec0"];
    params.Prec1 = pr["Prec1"];
    params.Sig1 = pr["Sig1"];
    params.inv_tv_new = pr["inv_tv_new"];
    params.log_new_base = pr["log_new_base"];
    return params;
}
