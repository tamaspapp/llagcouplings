#ifndef RNG_H
#define RNG_H

#include <Rcpp.h>
// [[Rcpp::depends(BH)]]
#include <cmath>
#include <vector>

#include <boost/random/normal_distribution.hpp>
#include <boost/random/uniform_real_distribution.hpp>

using uniform_distribution = boost::random::uniform_real_distribution<double>;
using normal_distribution = boost::random::normal_distribution<double>;

#include "rng/pcg_random.hpp"
#include "rng/pcg_extras.hpp"

namespace RNG
{
    extern pcg64 rng;
    extern uniform_distribution runif;
    extern normal_distribution rnorm;
} // namespace RNG

inline int sample_categorical(const std::vector<double>& probs, double u) {
    double cum = 0.0;
    for (int k = 0; k < (int)probs.size(); ++k) {
        cum += probs[k];
        if (u < cum) return k;
    }
    return (int)probs.size() - 1;
}

#endif /* RNG_H */
