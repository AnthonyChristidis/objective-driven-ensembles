# Objective-Driven Ensembles: Bridging the Gap Between Interpretable Sparsity and Algorithmic Prediction

This repository contains the `R` code necessary to reproduce the simulations, tables, and figures for the manuscript:

> **Objective-Driven Ensembles: Bridging the Gap Between Interpretable Sparsity and Algorithmic Prediction**  
> *Anthony Christidis, Stefan Van Aelst, and Ruben Zamar*

## Overview

The codebase is structured to validate the theoretical propositions of the Multi-Model Subset Selection (MSS) framework and benchmark its scalable algorithms against state-of-the-art machine learning methods. 

## Repository Structure

```text
objective-driven-ensembles/
├── R/                        
│   ├── 00_setup.R            # Installs, updates, and loads required packages
│   ├── 01_low_dim_oracle.R   # Simulates the Spurious Trap (Section 4: MSPE vs r)
│   ├── 02_bias_var_cov.R     # Decomposes Bias/Variance/Covariance (Section 4: Table 1)
│   ├── 03_high_dim_pareto.R  # Runs the high-dimensional ML benchmark (Section 6)
│   └── 04_make_figures.R     # Reads .rds results and generates ggplot2 PDFs
├── results/                  # Directory for saved .rds simulation outputs
└── figures/                  # Directory for finalized plots and tables
```

## Instructions for Reproducibility

1. Clone this repository to your local machine.
2. Set your `R` working directory to the root folder of the repository.
3. Run `R/00_setup.R` to ensure all required dependencies are installed and up to date.
4. Run the simulation scripts (`01`, `02`, `03`) sequentially. *(Note: Scripts utilize multicore parallelization via the `doParallel` package to speed up cross-validation and Monte Carlo replications).*
5. Run `R/04_make_figures.R` to generate the exact plots and LaTeX tables featured in the manuscript.

## Software Ecosystem

This methodology is fully supported by the following ecosystem of publicly available CRAN packages:

* **[splitSelect](https://cran.r-project.org/package=splitSelect)**: Exact Best Split Selection for Low-Dimensional Data
* **[SplitGLM](https://cran.r-project.org/package=SplitGLM)**: Split Regularized Generalized Linear Models (Multi-convex relaxations)
* **[PSGD](https://cran.r-project.org/package=PSGD)**: Projected Scaled Gradient Descent (Fast L0-constrained MSS)
* **[RMSS](https://cran.r-project.org/package=RMSS)**: Robust Multi-Model Subset Selection (Casewise contamination)
* **[srlars](https://cran.r-project.org/package=srlars)**: Split Robust Least Angle Regression (Cellwise contamination)
* **[simTargetCov](https://cran.r-project.org/package=simTargetCov)**: Data Transformation with Target Empirical Covariance (Used for controlled simulations)