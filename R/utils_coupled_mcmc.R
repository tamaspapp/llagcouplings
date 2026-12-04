# ----------
# Utility functions
# ----------

#' Selects coordinate `i` of a test function's output -- pass as `test_function` to the
#' extractor functions below to select a single coordinate of a vector-valued
#' `test_function` (the common case).
#' @export
select_coordinate <- function(i) function(x) if (is.matrix(x)) x[, i] else x

# ----------
#  Functions to unpack output of replicate coupled simulations
# ----------

# Meeting times, stored as a list of vectors
#'@export
get_taus <- function(umcmc_output) sapply(umcmc_output, function(x) x$tau)


# Lagged differences  Diff{t} = test_function(X{t+l})- test_function(Y{t}) for t = 0,1,...
# stored in list of vectors [[replicate]][time]
#
# `test_function` is applied to the stored (already-test-function'd, or raw) state as-is
# -- the common case of selecting one coordinate of a vector-valued state is
# `test_function = select_coordinate(i)`.
#'@export
get_Deltas_list <- function(umcmc_output, test_function = identity) {
  get_Deltas_rep_i <- function(output_rep_i){
      fxs <- test_function(output_rep_i$xs)
      fys <- test_function(output_rep_i$ys)
      L <- output_rep_i$L

      fxs[seq_along(fys) + L] - fys
  }

  lapply(umcmc_output, get_Deltas_rep_i)
}



# Debiasing terms DeltaF{t} = sum_{i\ge 0} Diff{t+i*L} for t = 0,1,...
# stored in list of vectors [[replicate]][time]
#'@export
get_DeltaFts_list <- function(Deltas_list, L)
  lapply(Deltas_list, function(Deltas) strided_suffix_sum(Deltas, L))


# Standard MCMC terms test_function(X{t}) for t=0,...,M
# stored in matrix [time, replicate]
#'@export
get_fxs <- function(umcmc_output, test_function = identity, M = NULL) {
  get_fxs_rep_i <- function(output_rep_i){
      if (is.null(M)) M <- output_rep_i$M
      test_function(output_rep_i$xs)[seq_len(M + 1)]
  }

  do.call(cbind, lapply(umcmc_output, get_fxs_rep_i))
}



# Single-term unbiased estimators F{t} = X{t} + DeltaF{t} for t = 0,...,M
# stored in matrix [time, replicate]
#'@export
get_Fts <- function(umcmc_output, test_function = identity, M = NULL) {
  get_Ft_rep_i <- function(output_rep_i) {
    L <- output_rep_i$L
    if (is.null(M)) M <- output_rep_i$M

    fxs   <- test_function(output_rep_i$xs)
    fys   <- test_function(output_rep_i$ys)

    Deltas <- fxs[seq_along(fys) + L] - fys
    DeltaFts   <- strided_suffix_sum(Deltas, L)

    n <- length(DeltaFts)
    if (n < M + 1) DeltaFts <- c(DeltaFts, rep(0, M + 1 - n)) # Append zeros to the debiasing term sequence as needed

    fxs[seq_len(M + 1)] + DeltaFts[seq_len(M + 1)]
  }

  do.call(cbind, lapply(umcmc_output, get_Ft_rep_i))
}


# Time-averaged unbiased estimators F{B:M} = mean_{t=B}^M F{t} for B = 0,...,M
# stored in matrix [time, replicate]
#
# If M==NULL, use the entire height of Fts.
#'@export
get_FBMs <- function(Fts, M=NULL) {
  if(is.null(M)) M <- nrow(Fts) - 1
  apply(Fts[0:M + 1, ], 2, suffix_mean)
}
