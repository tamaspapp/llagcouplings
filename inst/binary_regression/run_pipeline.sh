#!/usr/bin/env bash
# End-to-end pipeline; run from inst/binary_regression/.
#   1. asymptotic-variance baseline per (dataset, algorithm)   ~1h on 11 cores
#   2. tuning + inference per (dataset, algorithm, init, method) ~2h on 11 cores
#   3. relative inefficiency per configuration, then the summary table  ~2min
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"

DATASETS="${DATASETS:-sonar}"
ALGORITHMS="${ALGORITHMS:-mala gibbs}"
INITS="${INITS:-laplace mode}"
METHODS="${METHODS:-AJ2026 JOA2020 ours}"
CORES="${CORES:-11}"

# for_each_config <script> [args...]: run the script once per (dataset, algorithm, init, method)
for_each_config() {
  for dataset in $DATASETS; do for algorithm in $ALGORITHMS; do
    for init in $INITS; do for method in $METHODS; do
      Rscript "$@" --dataset=$dataset --algorithm=$algorithm --init=$init --method=$method
    done; done
  done; done
}

# 1. Baseline (chain length, reps, tuning sizes: defaults in the R scripts)
for dataset in $DATASETS; do
  for algorithm in $ALGORITHMS; do
    Rscript asymptotic_variance.R --dataset=$dataset --algorithm=$algorithm --cores=$CORES
  done
done

# 2. Tuning + inference
for_each_config unbiased_mcmc.R --cores=$CORES

# 3. Analysis + table
for_each_config analysis.R --make_plots
Rscript cost_table.R
