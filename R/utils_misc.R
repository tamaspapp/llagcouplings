# --------
# Random number generation
# --------

#' Seed states of R and C++ random generators at once
#'@export
set_seeds <- function(seed){
  set.seed(seed)
  set_seed_cpp(seed)
}

# --------
# Modular arithmetic
# --------

#' Accurate floor(x/L)
#' @export
floordiv <- function(x, L) x %/% L

#' Accurate ceiling(x/L)
#' @export
ceildiv <- function(x, L) (x + L-1) %/% L

# --------
# Accumulators
# --------

#' Faster, memory-efficient rev(cumsum(rev(x)))
#' @export
suffix_sum <- function(x) strided_suffix_sum(x, 1)

#' Faster, memory-efficient rev(cumsum(rev(x))) / length(x):1
#' @export
suffix_mean <- function(x) strided_suffix_sum(x, 1) / length(x):1

# --------
# Geometric sums
# --------



