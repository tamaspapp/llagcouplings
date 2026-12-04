# --------------------------------------
# Single-chain MCMC
# --------------------------------------

#'@export
sample_chain <- function(chain_length = 1, burnin = 0, rinit, single_kernel, test_function = identity) {
  tic <- Sys.time()
  
  iter <- chain_length + burnin - 1
  
  state <- rinit()
  d <- length(test_function(state$position))
  
  samples <- matrix(NA, chain_length, d)
  accepts <- rep(NA, iter)
  
  for (t in 0:iter) {
    if (t > 0) state <- single_kernel(state)
    if (t >= burnin) samples[t - burnin + 1, ] <- test_function(state$position)
    if (t > 0 && !is.null(state$accepted)) accepts[t] <- state$accepted
  }
  
  toc <- Sys.time()
  
  list(xs = samples, 
       accepts = accepts, 
       elapsed_sec = as.numeric(difftime(toc, tic, units = "secs")))
}