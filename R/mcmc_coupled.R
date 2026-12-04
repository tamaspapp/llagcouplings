# --------------------------------------
# Coupled MCMC
# --------------------------------------
# based on:
# https://github.com/pierrejacob/unbiasedmcmc
# https://github.com/pierrejacob/unbiasedpoisson


# This comparison function checks if meetings have occurred
default_cmp <- function(state1, state2) all(state1$position == state2$position)

# The output stores the final state of the X-chain (`final_x_state`, at time
# `final_x_time` = max(M, tau + L)) and the RNG state after sampling (`final_rng_state`,
# NULL if the RNG was never used), so a run can be continued exactly as if M had
# been larger from the start; see `inst/dpmm/restart_inference.R`.
# Coalescence is detected by `cmp`, so coupled kernels must make coalesced states bit-wise equal.
#'@export
sample_coupled_chains <- 
  function(L = 1, M = 1, rinit, single_kernel, coupled_kernel, test_function = identity, max_iterations = Inf, cmp = default_cmp) {
  tic <- Sys.time()
  
  state1 <- rinit()
  state2 <- rinit()
  
  samples1 <- vector("list")
  samples2 <- vector("list")
  samples1[[1]] <- test_function(state1$position)
  samples2[[1]] <- test_function(state2$position)
  
  time <- 0L
  for (time in seq_len(L)) {
    state1 <- single_kernel(state1)
    samples1[[time + 1]] <- test_function(state1$position)
  }
  
  meetingtime <- Inf
  if(cmp(state1, state2)) meetingtime <- time # Check we haven't already coalesced
  
  while ((time < max(meetingtime, M)) && (time < max_iterations)) {
    time <- time + 1
    if (is.finite(meetingtime)) {
      state1 <- single_kernel(state1)
      samples1[[time + 1]] <- test_function(state1$position)
    } else {
      res_coupled_kernel <- coupled_kernel(state1, state2)
      state1 <- res_coupled_kernel$state1
      state2 <- res_coupled_kernel$state2
      
      if(cmp(state1, state2)) meetingtime <- time
      
      samples1[[time + 1]] <- test_function(state1$position)
      samples2[[time - L + 1]] <- test_function(state2$position)
    }
  }
  
  toc <- Sys.time()
  elapsed_sec <- difftime(toc, tic, units="secs")
  
  return(list(xs = do.call(rbind, samples1),
              ys = do.call(rbind, samples2),
              tau = meetingtime - L,
              M = M,
              L = L,
              final_x_state = state1,
              final_x_time = time,
              final_rng_state = if (exists(".Random.seed", envir = globalenv())) get(".Random.seed", envir = globalenv()),
              elapsed_sec = as.numeric(elapsed_sec)))
}

# --------------------------------------
# Coupled MCMC: memory-lean versions
# --------------------------------------

#'@export
sample_meeting_time <- 
  function(L = 1, rinit, single_kernel, coupled_kernel,
           max_iterations = Inf, cmp = default_cmp) {
  state1 <- rinit()
  state2 <- rinit()
  
  time <- 0L
  for (time in seq_len(L)) {
    state1 <- single_kernel(state1)
  }
  
  if (cmp(state1, state2)) return(list(tau = 0)) # Check we haven't already coalesced
  
  meeting_time <- Inf
  while (time < max_iterations) {
    time <- time + 1
    res_coupled_kernel <- coupled_kernel(state1, state2)
    
    state1 <- res_coupled_kernel$state1
    state2 <- res_coupled_kernel$state2
    
    if(cmp(state1, state2)) { meeting_time <- time; break}
    
  }
  return(list(tau = meeting_time - L))
}


