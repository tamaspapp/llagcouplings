// Locally informed MH for Bayesian variable selection, "LIT-MH-2" of Zhou et al. (2022)
// (https://probability.ca/jeff/ftpdir/LitMH_pub.pdf), with a maximal-coupling version for unbiased MCMC.
//
// Target: gamma in {0,1}^p selects columns of X; y | gamma is Gaussian regression with beta_j ~ N(0, sigma^2 g) i.i.d.,
// sigma^2 integrated out under the prior 1/sigma^2 (centered data, no intercept), and gamma_j ~ Bernoulli(h).
//
// A move is a path of single-bit flips: add (prob .4), delete (.4) or swap = add then delete (.2).  Each flip is drawn
// with probability proportional to a clipped posterior ratio, exp(clip(log pi(neighbor) - log pi(current))), so good
// neighbors are favored.  The path is accepted or rejected as a whole.  The reverse path retraces it with each flip of the
// opposite kind (add <-> delete), which gives the MH ratio; a stage never undoes its neighboring flip.
// Coupling: same move type, maximally coupled flips at each stage, one common uniform for the accept steps.

// [[Rcpp::depends(RcppEigen)]]
#include <RcppEigen.h>
#include <algorithm>
using namespace Rcpp;
using Eigen::MatrixXd;
using Eigen::VectorXd;

namespace lit { // keeps these names out of the package's other translation units

// ---- Target and states -------------------------------------------------------------------------------------------------

struct Target {
  NumericMatrix gram_r;                   // keeps the R objects alive; the maps below view their memory
  NumericVector xy_r;
  Eigen::Map<const MatrixXd> gram;        // X'X
  Eigen::Map<const VectorXd> xy;          // X'y
  double yy, n, g, log_prior_odds;
  int p;

  explicit Target(const List& params)
      : gram_r(as<NumericMatrix>(params["gram"])), xy_r(as<NumericVector>(params["xy"])),
        gram(&gram_r[0], gram_r.nrow(), gram_r.ncol()), xy(&xy_r[0], xy_r.size()),
        yy(as<double>(params["yy"])), n(as<double>(params["n"])), g(as<double>(params["g"])),
        log_prior_odds(std::log(as<double>(params["h"]) / (1 - as<double>(params["h"])))), p(xy_r.size()) {}

  // Log posterior of a k-variable model from fit = b'(G + I/g)^-1 b and logdet = log det(G + I/g), G = X_S'X_S, b = X_S'y
  double score(int k, double fit, double logdet) const {
    return k * log_prior_odds - 0.5 * (k * std::log(g) + logdet) - 0.5 * n * std::log(yy - fit);
  }
};

struct State {
  std::vector<int> x;                     // gamma
  double logpdf;                          // log pi(gamma)
  VectorXd neighbors;                     // log pi after flipping each single bit
};

// Score gamma and all its single-flip neighbors from one Cholesky factorization of P = G + I/g, in O(k^3 + p k^2).
// Adding j changes (fit, logdet) by (r_j^2 / s_j, log s_j) with s_j the Schur complement of P and r_j the regression
// residual of (X'y)_j; deleting a changes them by (-beta_a^2 / (P^-1)_aa, log (P^-1)_aa).
static State evaluate(const Target& t, std::vector<int> x) {
  std::vector<int> sel;
  for (int j = 0; j < t.p; ++j) if (x[j]) sel.push_back(j);
  const int k = sel.size();
  const double ridge = 1 / t.g;

  VectorXd schur = t.gram.diagonal().array() + ridge;
  VectorXd residual = t.xy;
  MatrixXd inverse;
  VectorXd beta;
  double fit = 0, logdet = 0;
  if (k > 0) {
    MatrixXd cross(k, t.p), precision(k, k);
    VectorXd rhs(k);
    for (int a = 0; a < k; ++a) {
      cross.row(a) = t.gram.row(sel[a]);
      rhs[a] = t.xy[sel[a]];
    }
    for (int a = 0; a < k; ++a)
      for (int b = 0; b < k; ++b) precision(a, b) = cross(a, sel[b]);
    precision.diagonal().array() += ridge;
    Eigen::LLT<MatrixXd> chol(precision);
    inverse = chol.solve(MatrixXd::Identity(k, k));
    beta = inverse * rhs;
    fit = rhs.dot(beta);
    logdet = 2 * chol.matrixLLT().diagonal().array().log().sum();
    schur -= (cross.array() * (inverse * cross).array()).colwise().sum().matrix().transpose();
    residual -= cross.transpose() * beta;
  }

  State s{std::move(x), t.score(k, fit, logdet), VectorXd(t.p)};
  for (int j = 0; j < t.p; ++j)
    s.neighbors[j] = t.score(k + 1, fit + residual[j] * residual[j] / schur[j], logdet + std::log(schur[j]));
  for (int a = 0; a < k; ++a)
    s.neighbors[sel[a]] = t.score(k - 1, fit - beta[a] * beta[a] / inverse(a, a), logdet + std::log(inverse(a, a)));
  return s;
}

// ---- Flips -------------------------------------------------------------------------------------------------------------

// Distribution of the bit to flip: an addition or a deletion, never `excluded`.  The clip is [1/p^2, p^2] for additions
// and [1/p^2, p] for deletions.  All zero if there is no candidate.
static VectorXd flip_probabilities(const State& s, bool deletion, int excluded) {
  const int p = s.x.size();
  const double log_p = std::log((double)p);
  VectorXd q = VectorXd::Zero(p);
  for (int j = 0; j < p; ++j)
    if ((s.x[j] == 1) == deletion && j != excluded)
      q[j] = std::exp(std::min(std::max(s.neighbors[j] - s.logpdf, -2 * log_p), (deletion ? 1 : 2) * log_p));
  const double total = q.sum();
  return total > 0 ? VectorXd(q / total) : q;
}
static double log_q(const State& s, bool deletion, int excluded, int j) {
  return std::log(flip_probabilities(s, deletion, excluded)[j]);
}

// Index drawn proportionally to the weights q, or -1 if they are all zero
static int draw(const VectorXd& q) {
  const double total = q.sum();
  if (!(total > 0)) return -1;
  const double u = unif_rand() * total;
  double cumulative = 0;
  int last = -1;
  for (int j = 0; j < q.size(); ++j)
    if (q[j] > 0) { last = j; cumulative += q[j]; if (u < cumulative) break; }
  return last;
}

// Maximal coupling of two such draws (independent if either has no candidate)
static std::pair<int, int> couple(const VectorXd& q1, const VectorXd& q2) {
  if (q1.maxCoeff() <= 0 || q2.maxCoeff() <= 0) return {draw(q1), draw(q2)};
  const VectorXd common = q1.cwiseMin(q2);
  const double mass = common.sum();
  if (mass > 1 - 1e-12 || unif_rand() < mass) { const int j = draw(common); return {j, j}; }
  return {draw(q1 - common), draw(q2 - common)};
}

// ---- Moves -------------------------------------------------------------------------------------------------------------

static int draw_move() { const double u = unif_rand(); return u < .4 ? 0 : (u < .8 ? 1 : 2); }   // add, delete, swap
static std::vector<bool> deletions(int move) {                                                      // kind of each stage
  return move == 0 ? std::vector<bool>{false} : move == 1 ? std::vector<bool>{true} : std::vector<bool>{false, true};
}

// A move in progress: the models visited (states[0] is the current one), the flips between them and their log probability.
// A stage without candidates adds no flip, so the path stays short and is rejected.
struct Path {
  std::vector<State> states;
  std::vector<int> flips;
  double log_prob = 0;

  explicit Path(const State& start) { states.reserve(3); states.push_back(start); }   // a move has at most 2 flips; no reallocation
  int previous_flip() const { return flips.empty() ? -1 : flips.back(); }
  VectorXd probabilities(bool deletion, size_t stage) const {
    if (flips.size() < stage) return VectorXd::Zero(states[0].x.size());
    return flip_probabilities(states.back(), deletion, previous_flip());
  }
  void flip(const Target& t, int j, const VectorXd& q) {   // flip bit j, drawn from q (j = -1: no candidate)
    if (j < 0) return;
    std::vector<int> x = states.back().x;
    x[j] = 1 - x[j];
    flips.push_back(j);
    log_prob += std::log(q[j]);
    states.push_back(evaluate(t, std::move(x)));
  }

  // log MH acceptance probability.  The reverse of flip s starts from states[s+1], is of the opposite kind, and may not
  // undo the next flip.
  double log_acceptance(const std::vector<bool>& deletion) const {
    if (flips.size() < deletion.size()) return -INFINITY;
    double r = states.back().logpdf - states[0].logpdf - log_prob;
    for (size_t s = 0; s < flips.size(); ++s)
      r += log_q(states[s + 1], !deletion[s], s + 1 < flips.size() ? flips[s + 1] : -1, flips[s]);
    return std::min(0.0, r);
  }
};

} // namespace lit
using namespace lit;

// ---- R interface -------------------------------------------------------------------------------------------------------
// params = list(gram, xy, yy, n, g, h), see lit.make_params(); a state is list(position, logpdf, neighbors, accepted).

static State to_state(const List& state) {
  return {as<std::vector<int>>(state["position"]), as<double>(state["logpdf"]), as<VectorXd>(state["neighbors"])};
}
static List from_state(const State& s, bool accepted) {
  return List::create(_["position"] = wrap(s.x), _["logpdf"] = s.logpdf, _["neighbors"] = wrap(s.neighbors),
                      _["accepted"] = LogicalVector::create(accepted));
}

// [[Rcpp::export]]
List lit_state(const List& params, const std::vector<int>& position) {
  const Target t(params);
  if ((int)position.size() != t.p) stop("position has the wrong length");
  for (int x : position) if (x != 0 && x != 1) stop("position must contain only 0 and 1");
  List s = from_state(evaluate(t, position), false);
  s["accepted"] = LogicalVector::create(NA_LOGICAL);
  return s;
}

// [[Rcpp::export]]
List lit_single(const List& state, const List& params) {
  const Target t(params);
  const State current = to_state(state);
  const std::vector<bool> deletion = deletions(draw_move());
  Path path(current);
  for (size_t s = 0; s < deletion.size(); ++s) {
    const VectorXd q = path.probabilities(deletion[s], s);
    path.flip(t, draw(q), q);
  }
  const bool accepted = std::log(unif_rand()) < path.log_acceptance(deletion);
  return from_state(accepted ? path.states.back() : current, accepted);
}

// Same move type, coupled flips and a common uniform for the MH decisions
// [[Rcpp::export]]
List lit_coupled(const List& state1, const List& state2, const List& params) {
  const Target t(params);
  const State current1 = to_state(state1), current2 = to_state(state2);
  const std::vector<bool> deletion = deletions(draw_move());
  Path path1(current1), path2(current2);
  for (size_t s = 0; s < deletion.size(); ++s) {
    const VectorXd q1 = path1.probabilities(deletion[s], s), q2 = path2.probabilities(deletion[s], s);
    const std::pair<int, int> j = couple(q1, q2);
    path1.flip(t, j.first, q1);
    path2.flip(t, j.second, q2);
  }
  const double log_u = std::log(unif_rand());
  const bool accepted1 = log_u < path1.log_acceptance(deletion), accepted2 = log_u < path2.log_acceptance(deletion);
  const State& next1 = accepted1 ? path1.states.back() : current1;
  const State& next2 = accepted2 ? path2.states.back() : current2;
  return List::create(_["state1"] = from_state(next1, accepted1), _["state2"] = from_state(next2, accepted2),
                      _["identical"] = next1.x == next2.x);
}
