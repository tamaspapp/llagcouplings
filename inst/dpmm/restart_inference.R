# ------------------------------------------------------------------------------
# Extend stored coupled-chain runs (output of `foreach(...) %dorng% sample_coupled_chains(...)`)
# so that every replicate stores the X-chain at least up to time M_new.
#
# Runs store the final X-chain state (`final_x_state`, at time `final_x_time`) and the
# RNG state after sampling (`final_rng_state`), so a replicate is continued with
# single-kernel steps, exactly as if M had been M_new from the start. Replicates
# that already reach M_new are left untouched. Needs a foreach backend.
# ------------------------------------------------------------------------------
extend_inference_runs <- function(res, M_new, single_kernel, test_function = identity) {
  todo <- which(sapply(res, function(r) nrow(r$xs) - 1L) < M_new)
  if (length(todo) == 0L) return(res)
  if (any(sapply(res[todo], function(r) is.null(r$final_x_state))))
    stop("extend_inference_runs: the runs do not store their final state; re-run them with the current sample_coupled_chains().")

  continue_run <- function(old) {
    assign(".Random.seed", old$final_rng_state, envir = globalenv())
    state <- old$final_x_state
    new_xs <- vector("list", M_new - old$final_x_time)
    for (i in seq_along(new_xs)) {
      state <- single_kernel(state)
      new_xs[[i]] <- test_function(state$position)
    }
    old$xs <- rbind(old$xs, do.call(rbind, new_xs))
    old$M <- M_new
    old$final_x_state <- state
    old$final_x_time <- M_new
    old$final_rng_state <- get(".Random.seed", envir = globalenv())
    old
  }

  res[todo] <- foreach(i = todo) %dopar% continue_run(res[[i]])
  res
}
