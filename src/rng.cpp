#include "rng.h"

namespace RNG{
  pcg64 rng(12345);
  uniform_distribution runif(0., 1.);
  normal_distribution rnorm(0., 1.); 
}

//'@export
// [[Rcpp::export(rng = false)]]
void set_seed_cpp(const int &seed, const int &stream = 0)
{
  RNG::rng.seed(seed, stream);
}
