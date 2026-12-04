#define EIGEN_PERMANENTLY_DISABLE_STUPID_WARNINGS
#include <RcppEigen.h>
// [[Rcpp::depends(RcppEigen)]]

using Eigen::seq;
using Eigen::last;

//' Strided suffix sum: out[i] = x[i] + x[i+s] + x[i+2s] + ...
//' Computed in O(n) via a backward pass over each of the s "phases" {k, k+s, k+2s, ...} for k = 0,...,s-1
//' @export
 //[[Rcpp::export(rng=false)]]
Eigen::ArrayXd strided_suffix_sum(const Eigen::Map<Eigen::ArrayXd> &x, int stride)
{
   Eigen::ArrayXd out = Eigen::ArrayXd::Zero(x.size());
   for (int k = 0; k < stride; k++) {
     if(k >= x.size()) break;
     
     Eigen::ArrayXd revcusum_k = x(seq(k, last, stride)).reverse();
     std::partial_sum(revcusum_k.begin(), revcusum_k.end(), revcusum_k.begin());
     out(seq(k, last, stride)) = revcusum_k.reverse();
   }
   
   return out;
}
