# llagcouplings

Automatic tuning of unbiased Markov chain Monte Carlo (MCMC), and better estimates of its performance measures.

The repository also reproduces the experiments of:
- **Reliable tuning of unbiased Markov chain Monte Carlo** (Tamas Papp and Sam Power)
- **Efficiency bounds for the coalescing, lagged, unbiased Markov chain Monte Carlo estimator under contractivity** (Tamas Papp and Sam Power)

## Installation

```R
devtools::install_github("tamaspapp/llagcouplings")

# The experiment scripts also require:
install.packages(c("doParallel", "doRNG", "foreach", "optparse", "pbivnorm", "matrixStats",
                   "ggplot2", "ggsurvfit", "ggh4x", "patchwork", "scales", "latex2exp", "tidyverse"))
```

## Workflow, usage and tutorials

We advocate the following unbiased MCMC workflow:
1. Define the marginal kernel, the coupling kernel, and the initialization.
2. Tune the hyperparameters of unbiased MCMC (lag, integration time, burn-in) by repeatedly sampling coupled chains until coalescence.
3. Sample replicate unbiased MCMC estimators.
4. Optionally, select new tuning parameters post-hoc.

See [`vignettes/tutorial_tuning.Rmd`](vignettes/tutorial_tuning.Rmd) for a hands-on tutorial on implementing this workflow using the package.

The proposed performance measure estimators are exemplified in [`vignettes/tutorial_perfmon.Rmd`](vignettes/tutorial_perfmon.Rmd).

## Reproducing the figures of the companion papers

Install the package, then run every script from its own folder (paths are relative).
Output goes to `results/` and `figures/`.

| Output | How |
|---|---|
| `ar1_roles_of_parameters`, `ar1_selection_rules`, `ar1_fp_solver`, `ar1_truncation` | `Rscript ar1_illustrate_*.R` in `inst/ar1` |
| `dpmm_estimators`, `dpmm_tail_diagnostics` | `inst/dpmm/run_pipeline.sh` |
| `real_data_experiments_summary` | the pipelines `inst/binary_regression/run_pipeline.sh`, `inst/tall_data/run_all.R`, `inst/variable_selection/run_pipeline.sh`, `inst/dpmm/run_pipeline.sh`, then `Rscript summary_plot.R` in `inst` |
| Table of results | after the above pipelines, `Rscript appendix_table.R` in `inst` |
| Theory paper: `std_and_unbiased_mcmc`, `contractive_chains` | the two scripts in `inst/illustrate_theory` |

Data sources:
- French motor claims (`freMTPL2freq`): [OpenML dataset 41214](https://www.openml.org/d/41214), CC0. Downloaded to `inst/tall_data/data` on first use.
- `inst/variable_selection/data/protein.txt.gz`: the `protein` data (Clyde and Parmigiani, 1998), from the CRAN package BAS 2.0.2 (GPL).

Running on 11 cores, the experiments take hours and use 24GB peak memory. (Memory peaks in the asymptotic variance calculation for the binary regression experiments.)