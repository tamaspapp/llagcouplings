#include <Rcpp.h>
// [[Rcpp::depends(BH)]]

#include "rng.h"

using namespace Rcpp;
using namespace std;

inline double square(const double &x){return x*x;}

inline std::tuple<double, double, bool> reflmax_coupling(const double &mean_x, const double &mean_y, const double &L){
    double xdot = RNG::rnorm(RNG::rng);
    double x = mean_x + L * xdot;
    
    double y;
    bool coalesced;
    if(mean_x == mean_y){ // Already coalesced.
       y = x; 
       coalesced = true;
    } else {
        double z = (mean_x - mean_y) / L;
        double u = RNG::runif(RNG::rng);
        coalesced = log(u) < -0.5 * square(xdot + z) + 0.5 * square(xdot);
        y = (coalesced) ? x : mean_y - L * xdot;
    }
    return make_tuple(x, y, coalesced);
}

//' @export
// [[Rcpp::export(rng=false)]]
Rcpp::List l_lag_ar1_reflmax_gauss_init(const double &mu0, const double &sig0, 
                                        const int &L, const int &M, 
                                        const double &rho,
                                        const std::string &init_type = "indep")
{
    double a = rho, b = sqrt(1.-rho*rho);

    double x = mu0 + sig0 * RNG::rnorm(RNG::rng), y;
    vector<double> xs, ys;
    xs.push_back(x);

    for(int i = 0; i < L; i++){
        x = a * x + b * RNG::rnorm(RNG::rng);
        xs.push_back(x);
    }
    
    if(init_type == "indep"){
      y = mu0 + sig0 * RNG::rnorm(RNG::rng);
    } else {
      if(init_type == "w2-optimal") {
        double muL = mu0 * pow(rho, L);
        double sigL = sqrt(1. + (pow(sig0, 2) - 1.) * pow(rho, 2*L));
        y = mu0 + sig0 * (x - muL)/sigL;
      } else {
        stop("Unknown init_type: %s", init_type);
      }
    }
    ys.push_back(y);

    bool coalesced = (x==y) ? true : false;
    int it = L;
    int tau = coalesced ? 0 : -1;
    while(!coalesced || it < M){
        it++;
        tie(x, y, coalesced) = reflmax_coupling(a * x, a * y, b);
        xs.push_back(x);
        if(!coalesced) ys.push_back(y);
        else if(tau < 0) tau = ys.size();
    }

    return List::create(
      Named("xs") = xs, 
      Named("ys") = ys, 
      Named("tau") = tau, 
      Named("L") = L, 
      Named("M") = M);
}

//'@export
// [[Rcpp::export(rng=false)]]
std::vector<double> ar1(const double &x0, const int &iter, const double &rho)
{
    double a = rho, b = sqrt(1.-rho*rho);

    double x = x0;
    vector<double> xs;
    xs.push_back(x);

    for(int i = 0; i < iter; i++){
        x = a * x + b * RNG::rnorm(RNG::rng);
        xs.push_back(x);
    }

    return xs;
}

