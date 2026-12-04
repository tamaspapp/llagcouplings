#!/usr/bin/env bash
# End-to-end pipeline; run from inst/variable_selection/.
#   1. asymptotic-variance baseline                            ~1 min
#   2. tuning + inference per (init, method)                   ~10 min on 11 cores, mostly the prior initialization
#   3. relative inefficiency per configuration, then the summary table
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"

INITS="${INITS:-mode prior}"
METHODS="${METHODS:-AJ2026 JOA2020 ours}"

# for_each_config <script> [args...]: run the script once per (init, method)
for_each_config() {
  for init in $INITS; do for method in $METHODS; do
    Rscript "$@" --init=$init --method=$method
  done; done
}

# 1. Baseline
Rscript asymptotic_variance.R

# 2. Tuning + inference. AJ2026 and JOA2020 from the mode are cheap, so they get 10 times more inference replicates.
for init in $INITS; do for method in $METHODS; do
  n_inference=10000
  if [ "$init" = "mode" ] && { [ "$method" = "AJ2026" ] || [ "$method" = "JOA2020" ]; }; then n_inference=100000; fi
  Rscript unbiased_mcmc.R --init=$init --method=$method --n_inference=$n_inference
done; done

# 3. Analysis + table
for_each_config analysis.R --make_plots
Rscript cost_table.R
