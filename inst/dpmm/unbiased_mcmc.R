rm(list = ls())
source("setup.R")

# About 18 minutes on 11 cores of a MacBook Pro

# ------------
# Setup
# ------------

seed_tuning <- 1
seed_inference <- 12345

# Parameters for tuning procedures
reps_tuning <- 100
iter_tuning <- 50
burnin_tuning <- 2
L0_tuning <- 1

eps_L <- 0.2
eps_T <- 0.2

# Parameters for inference runs
reps_inference <- 10000

init_types <- c("all_same", "crp")
methods <- c("ours", "AJ2026", "JOA2020")

dir.create("results", showWarnings = FALSE)
doParallel::registerDoParallel(cores = max(1L, parallel::detectCores() - 1L))

# ------------
# Tuning + inference runs for each configuration
# ------------

for (init_type in init_types) {
  for (method in methods) {
    
    # Initialization
    rinit <- function() dpmm.rinit(init_type, params)
    
    # Slug for the output files
    output_slug <- config_slugger(init_type)
    
    sample_tau <- function(L) sample_meeting_time(L, rinit, single_kernel, coupled_kernel)$tau
    umcmc <- function(M, L) sample_coupled_chains(L, M, rinit, single_kernel, coupled_kernel, test_function)
   
    sample_tau_reps <- function(reps) function(L) times(reps) %dorng% sample_tau(L)
    umcmc_reps <- function(M, L) foreach(r = 1:reps_inference) %dorng% umcmc(M, L)
    
    # ------------
    # Tuning run 
    # ------------
    set.seed(seed_tuning)
    
    if(method == "AJ2026" || method == "JOA2020") {
      iter <- 1
      reps <- reps_tuning*iter_tuning
    } else if(method == "ours") {
      iter <- iter_tuning
      reps <- reps_tuning
    } else stop("Tuning method not implemented")
    
    # JOA2020 and AJ2026 use the same L=1 tuning run; load the existing AJ2026 run
    if(method == "JOA2020") load(sprintf("results/tuning_%s_AJ2026.RData", init_type)) # tuning_res
    else tuning_res <- find_L_fixedpoint(eps_L/4, L0_tuning, iter, sample_tau_reps(reps))
    
    tuning_params <- postprocess_tuning(tuning_res, method, eps_L, eps_T, rel_cost_Pbar, burnin_tuning)
    tuning_res$tuning_params <- tuning_params
    
    save(tuning_res, file = sprintf("results/tuning_%s.RData", output_slug))
    # ------------
    
    # ------------
    # Inference run 
    # ------------
    set.seed(seed_inference)
    
    M <- tuning_params$M
    L <- tuning_params$L
    inference_res <- umcmc_reps(M, L)
    
    save(inference_res, file = sprintf("results/inference_%s.RData", output_slug))
    # ------------

    rm(tuning_res, inference_res); gc() # Don't carry around large objects in memory
  }
}

