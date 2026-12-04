# St_sequence(): S_B = sum_{t=B}^M (2 B_t - A_t) (methods paper, Algorithm 1).
# Computed from log rates, with prefactors folded into exponents (`logc`) to avoid over/underflow;
# eta1 = eta2 is handled by divided differences, so there is no l'Hospital switch.

# --- Geometric sums and divided differences (x = exp(lx)) ---
.mul0 <- function(k, l) ifelse(k == 0, 0, k * l)   # 0 * -Inf = 0

# sum_{j<n} x^j, x <= 1
.G1 <- function(lx, n) {
  out <- if (lx == 0) as.numeric(n) else expm1(n * lx) / expm1(lx)
  out[n <= 0] <- 0
  out
}

# exp(logc) sum_{j=A}^B x^j, any x
.Gs <- function(lx, A, B, logc = 0) {
  n <- B - A + 1
  out <- if (lx <= 0) exp(logc + .mul0(A, lx)) * .G1(lx, n) else exp(logc + B * lx) * .G1(-lx, n)
  out[n <= 0] <- 0
  out
}

# exp(logc) (a^n - b^n) / (a - b)
.dd <- function(la, lb, n, logc = 0) {
  lm <- max(la, lb)
  lz <- if (is.finite(lm)) min(la, lb) - lm else -Inf
  out <- exp(logc + .mul0(n - 1, lm)) * .G1(lz, n)
  out[n <= 0] <- 0
  out
}

# exp(logc) (H_N(a) - H_N(b)) / (a - b), H_N(x) = sum_{n<=N} x^n, a, b < 1
.ddH <- function(la, lb, N, logc = 0) {
  lq <- max(la, lb); lr <- min(la, lb)
  out <- exp(logc) * (.G1(lq, N + 1) - .dd(lq, lr, N + 1)) / -expm1(lr)
  out[N <= 0] <- 0
  out
}

# --- Model ---
.geom_tail_consts <- function(L, M, big_t, C_2, rho_1, rho_2) {
  lr1 <- log(rho_1); lr2 <- log(rho_2)
  le1 <- L * lr1; le2 <- 2 * L * lr2                 # log eta1, log eta2
  om1 <- -expm1(le1); om2 <- -expm1(le2)             # 1 - eta1, 1 - eta2
  list(M = M, L = L, big_t = big_t, rho_2 = rho_2, lr1 = lr1, lr2 = lr2, lrt = 2 * lr2 - lr1,   # lrt = log rho_tilde
       le1 = le1, le2 = le2, om2 = om2,
       K0 = C_2 * (2 - om1) / (om1 * om2), K1 = C_2 / om1, K2 = C_2 * rho_2^(2 * big_t) / (om1 * om2))
}

# exp(logc) qrG(x, y, D), x <= 1
.qrG <- function(lx, ly, D, p, logc = 0) {
  Q <- D %/% p$L; r <- D %% p$L
  .Gs(lx, 0, Q - 1) * .Gs(ly, 0, p$L - 1, logc) + exp(.mul0(Q, lx)) * .Gs(ly, 0, r, logc)
}

# B_t, t >= big_t
.Bt_ge <- function(t, p) {
  D <- p$M - t; Q <- D %/% p$L; r <- D %% p$L
  term1 <- .Gs(p$lr1, 0, p$L - 1) * .ddH(p$le1, p$le2, Q - 1, p$le1) + .Gs(p$lr1, 0, r) * .dd(p$le1, p$le2, Q, p$le1)
  term2 <- .qrG(p$le2, p$lr1, D, p) + .qrG(p$le2, p$lrt, D, p, p$le1)
  p$K1 * p$rho_2^(2 * t) * (term1 + term2 / p$om2)
}

# bar_B_t, t < big_t
.bar_Bt <- function(t, tstar, p) {
  D <- pmin(tstar - 1, p$M) - t
  q <- (D + 1) %/% p$L; r <- (D + 1) %% p$L
  eps <- (t - p$big_t) %% p$L; LmEps <- p$L - eps
  lc <- p$le1 + log(p$om2) - p$le2
  Sigma <- q * .Gs(p$lrt, LmEps, p$L - 1, lc) + .Gs(p$lrt, LmEps, r - 1, lc) * (r > LmEps)
  p$K2 * p$rho_2^(2 * eps) * (.qrG(0, p$lr1, D, p) + .qrG(0, p$lrt, D, p, p$le1) + Sigma)
}

# B_t, any t
.Bt <- function(t, p) {
  ts <- t_star(t, p$L, p$big_t)
  out <- numeric(length(t))
  inM <- ts <= p$M
  if (any(inM)) out[inM] <- .Bt_ge(ts[inM], p)
  lt <- t < p$big_t
  if (any(lt)) out[lt] <- out[lt] + .bar_Bt(t[lt], ts[lt], p)
  out
}

.At <- function(t, p) p$K0 * p$rho_2^(2 * t_star(t, p$L, p$big_t))

# --- Entry points ---
# S_B for B = k_start, ..., M.
St_sequence <- function(L, M, big_t, C_2, rho_1, rho_2, k_start = 0) {
  stopifnot(rho_1 > 0, rho_1 < 1, rho_2 > 0, rho_2 < 1, L >= 1L, k_start <= M, big_t >= 0)
  p <- .geom_tail_consts(L, M, big_t, C_2, rho_1, rho_2)
  ts <- k_start:M
  setNames(suffix_sum(2 * .Bt(ts, p) - .At(ts, p)), as.character(ts))
}

