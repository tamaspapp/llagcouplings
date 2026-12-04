#!/usr/bin/env bash
# End-to-end pipeline for the DPMM experiment.
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"

Rscript asymptotic_variance.R
Rscript unbiased_mcmc.R
Rscript analysis.R          # figures/dpmm_estimators.pdf
Rscript cost_table.R
Rscript tail_diagnostics.R  # figures/dpmm_tail_diagnostics.pdf
