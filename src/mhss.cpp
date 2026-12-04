// Metropolis-Hastings with scalable subsampling (MH-SS) of Prado, Nemeth and Sherlock (arXiv:2407.19602), with a coupled version
// for unbiased MCMC.  Target: GLM posterior (logistic, or Poisson with mean log(1 + e^eta)), flat prior, linear predictor
// eta_i = x_i'theta.  Control variates r_i of order 1 or 2 around theta_hat; gamma = 0.
//
// A step proposes theta' ~ N(theta, kappa^2 V / d) and accepts in two stages with uniforms u1, u2:
//   1. (no data)  log u1 <= R, the summed control variate;
//   2. (subsample) log u2 <= sum over the kept draws of log(phi'_i / phi_i), where B ~ Pois(C M) indices are drawn with
//      probability c_i / C, draw b is kept with probability phi_i / (c_i M), and phi_i = c_i M + min(0, Delta_i),
//      phi'_i = phi_i - Delta_i, Delta_i = r_i - (l_i(theta') - l_i(theta)).
//      When C M >= n the exact likelihood ratio is used instead.
// Coupling: reflection-maximal proposals, common u1 and u2, and ONE subsample shared by both chains, drawn at the larger rate;
// chain k keeps draw b iff v_b <= phi_{k,i} / (c_i Mmax), which gives each chain exactly Pois(phi_{k,i}) counts.
//
// Everything is O(n d) memory: a per-datum Hessian is rank one, H_i = -w_i x_i x_i', so only n-vectors are stored.

// [[Rcpp::depends(RcppEigen)]]
#include <RcppEigen.h>
#include <algorithm>
using namespace Rcpp;
using Eigen::MatrixXd;
using Eigen::VectorXd;

namespace mhss { // keeps these names out of the package's other translation units

// ---- Target --------------------------------------------------------------------------------------------------------------

// Views of the R objects in `params` (see mhss.make_params); nothing is copied.  The params list must stay alive and hold
// doubles, which mhss.make_params guarantees.
static Eigen::Map<const VectorXd> vec(const List& p, const char* name) { NumericVector v = p[name]; return {v.begin(), v.size()}; }
static Eigen::Map<const MatrixXd> mat(const List& p, const char* name) { NumericMatrix m = p[name]; return {m.begin(), m.nrow(), m.ncol()}; }

struct Target {
  Eigen::Map<const MatrixXd> Xt;      // d x n design, so that a datum is a contiguous column
  Eigen::Map<const MatrixXd> hessian; // sum_i H_i at theta_hat (order 2 only)
  Eigen::Map<const MatrixXd> chol;    // upper factor of the proposal covariance: Sigma = chol' chol
  Eigen::Map<const VectorXd> y, resid, w, eta_hat, c, cum_w, grad, theta_hat; // cum_w = cumsum(c) / C; resid_i = l_i'(eta_hat_i), w_i = -l_i''(eta_hat_i)
  double C;                           // sum_i c_i
  int n, d, order;
  bool poisson, full;                 // likelihood; full = always use the exact likelihood in stage 2

  explicit Target(const List& p)
      : Xt(mat(p, "Xt")), hessian(mat(p, "hessian")), chol(mat(p, "chol")), y(vec(p, "y")), resid(vec(p, "resid")),
        w(vec(p, "w")), eta_hat(vec(p, "eta_hat")), c(vec(p, "c")), cum_w(vec(p, "cum_w")), grad(vec(p, "grad")),
        theta_hat(vec(p, "theta_hat")), C(as<double>(p["C"])), n(Xt.cols()), d(Xt.rows()), order(as<int>(p["order"])),
        poisson(as<bool>(p["poisson"])), full(as<bool>(p["full"])) {}

  double eta(int i, const VectorXd& theta) const { return Xt.col(i).dot(theta); }
};

static double softplus(double e) { return std::max(e, 0.0) + std::log1p(std::exp(-std::abs(e))); }

// Log-likelihood of datum i at linear predictor eta (terms free of theta dropped)
static double loglik(const Target& t, int i, double eta) {
  if (!t.poisson) return t.y[i] * eta - softplus(eta);
  const double lambda = softplus(eta);
  return t.y[i] * std::log(lambda) - lambda;
}

static double loglik_sum(const Target& t, const VectorXd& theta) {
  double sum = 0;
  for (int i = 0; i < t.n; ++i) sum += loglik(t, i, t.eta(i, theta));
  return sum;
}

// ---- Control variates and the bound ---------------------------------------------------------------------------------------

// R = sum_i r_i(theta, theta'): needs only the precomputed sums, O(d) for order 1 and O(d^2) for order 2
static double control_variate(const Target& t, const VectorXd& th, const VectorXd& tp) {
  double r = t.grad.dot(tp - th);
  if (t.order == 2) r += (tp - th).dot(t.hessian * ((th + tp) / 2 - t.theta_hat));
  return r;
}

// r_i(theta, theta') from the two linear predictors of datum i
static double control_variate_datum(const Target& t, int i, double eta_th, double eta_tp) {
  const double xs = eta_tp - eta_th;   // x_i'(theta' - theta)
  double r = t.resid[i] * xs;
  if (t.order == 2) r -= t.w[i] * xs * ((eta_th + eta_tp) / 2 - t.eta_hat[i]);
  return r;
}

// Delta_i = r_i - {l_i(theta') - l_i(theta)}
static double deviation(const Target& t, int i, const VectorXd& th, const VectorXd& tp) {
  const double eta_th = t.eta(i, th), eta_tp = t.eta(i, tp);
  return control_variate_datum(t, i, eta_th, eta_tp) - (loglik(t, i, eta_tp) - loglik(t, i, eta_th));
}

static double D2(double omega) {
  const double a = std::sqrt(2 + omega * omega / 4) - std::abs(omega) / 2;
  return std::pow(2 + std::abs(omega) * a, 1.5) / (a * std::pow(3.0, 1.5));
}

// M(theta, theta') with |l_i(theta') - l_i(theta) - r_i| <= c_i M (Corollary 2).  A vanishing norm kills its own term.
static double bound(const Target& t, const VectorXd& th, const VectorXd& tp) {
  const VectorXd s = tp - th, a = th - t.theta_hat, b = tp - t.theta_hat;
  const double ns = s.norm(), na = a.norm(), nb = b.norm();
  if (ns == 0) return 0;
  const double omega_a = na > 0 ? a.dot(s) / (na * ns) : 0;
  const double omega_b = nb > 0 ? b.dot(s) / (nb * ns) : 0;
  if (t.order == 2) return ns * (ns * ns / 6 + na * na * D2(omega_a) + nb * nb * D2(omega_b));
  return ns * std::max(na * (1 + std::abs(omega_a)) / 2, nb * (1 + std::abs(omega_b)) / 2);
}

// ---- Subsampling ------------------------------------------------------------------------------------------------------------

// Poisson process of candidate draws: index i with probability c_i / C, and a uniform v for thinning
struct Subsample {
  std::vector<int> index;
  std::vector<double> v;
  double bound = 0;                    // the M the rate was set with
};

static Subsample draw_subsample(const Target& t, double M) {
  Subsample s;
  s.bound = M;
  const int B = R::rpois(t.C * M);
  s.index.resize(B);
  s.v.resize(B);
  for (int b = 0; b < B; ++b) {
    s.index[b] = std::min<int>(std::upper_bound(t.cum_w.data(), t.cum_w.data() + t.n, unif_rand()) - t.cum_w.data(), t.n - 1);
  }
  for (int b = 0; b < B; ++b) s.v[b] = unif_rand();
  return s;
}

static bool uses_subsample(const Target& t, double M) { return !t.full && t.C * M < t.n; }

// log prod_i (phi'_i / phi_i)^{s_i} over the draws kept by this chain, whose own bound is M <= s.bound
static double log_ratio_subsample(const Target& t, const VectorXd& th, const VectorXd& tp, double M, const Subsample& s) {
  double log_ratio = 0;
  for (size_t b = 0; b < s.index.size(); ++b) {
    const int i = s.index[b];
    const double delta = deviation(t, i, th, tp);
    const double phi = std::max(t.c[i] * M + std::min(0.0, delta), 0.0);
    const double phi_prime = phi - delta;
    if (s.v[b] * t.c[i] * s.bound <= phi) log_ratio += std::log(std::max(phi_prime, 0.0)) - std::log(phi);
  }
  return log_ratio;
}

// Stage 2 with the exact likelihood, given that stage 1 contributed the control variate cv
static double log_ratio_full(const Target& t, const VectorXd& th, const VectorXd& tp, double cv) {
  return loglik_sum(t, tp) - loglik_sum(t, th) - cv;
}

// Two-stage accept decision for one chain with uniforms u1, u2.  `s` is only used if this chain subsamples.
static bool accepts(const Target& t, const VectorXd& th, const VectorXd& tp, double M, const Subsample& s, double u1, double u2) {
  const double cv = control_variate(t, th, tp);
  if (std::log(u1) > cv) return false;
  return std::log(u2) <= (uses_subsample(t, M) ? log_ratio_subsample(t, th, tp, M, s) : log_ratio_full(t, th, tp, cv));
}

// ---- Proposals --------------------------------------------------------------------------------------------------------------

static VectorXd normals(int d) {
  VectorXd z(d);
  for (int j = 0; j < d; ++j) z[j] = norm_rand();
  return z;
}

struct Proposals { VectorXd x, y; };

// Reflection-maximal coupling of N(m1, Sigma) and N(m2, Sigma)
static Proposals reflection_maximal(const Target& t, const VectorXd& m1, const VectorXd& m2) {
  const VectorXd xi = normals(t.d), x = m1 + t.chol.transpose() * xi;
  if (m1 == m2) return {x, x};
  const VectorXd z = t.chol.transpose().triangularView<Eigen::Lower>().solve(m1 - m2), e = z / z.norm();
  if (std::log(unif_rand()) < -0.5 * (xi + z).squaredNorm() + 0.5 * xi.squaredNorm()) return {x, x};
  return {x, m2 + t.chol.transpose() * (xi - 2 * xi.dot(e) * e)};
}

} // namespace mhss
using namespace mhss;

// ---- R interface ----------------------------------------------------------------------------------------------------------------
// params: see mhss.make_params().  A state is list(position, accepted).

static List from_state(const VectorXd& position, bool accepted) {
  return List::create(_["position"] = wrap(position), _["accepted"] = LogicalVector::create(accepted));
}

// [[Rcpp::export]]
List mhss_single(const List& state, const List& params) {
  const Target t(params);
  const VectorXd th = as<VectorXd>(state["position"]), tp = th + t.chol.transpose() * normals(t.d);
  const double M = bound(t, th, tp), u1 = unif_rand(), u2 = unif_rand();
  const Subsample s = uses_subsample(t, M) ? draw_subsample(t, M) : Subsample();
  const bool accepted = accepts(t, th, tp, M, s, u1, u2);
  return from_state(accepted ? tp : th, accepted);
}

// [[Rcpp::export]]
List mhss_coupled(const List& state1, const List& state2, const List& params) {
  const Target t(params);
  const VectorXd th1 = as<VectorXd>(state1["position"]), th2 = as<VectorXd>(state2["position"]);
  const Proposals p = reflection_maximal(t, th1, th2);
  const double M1 = bound(t, th1, p.x), M2 = bound(t, th2, p.y), u1 = unif_rand(), u2 = unif_rand();
  const double Mmax = std::max(uses_subsample(t, M1) ? M1 : 0, uses_subsample(t, M2) ? M2 : 0);
  const Subsample s = Mmax > 0 ? draw_subsample(t, Mmax) : Subsample();
  const bool accepted1 = accepts(t, th1, p.x, M1, s, u1, u2), accepted2 = accepts(t, th2, p.y, M2, s, u1, u2);
  const VectorXd &next1 = accepted1 ? p.x : th1, &next2 = accepted2 ? p.y : th2;
  return List::create(_["state1"] = from_state(next1, accepted1), _["state2"] = from_state(next2, accepted2),
                      _["identical"] = next1 == next2);
}
