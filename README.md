# Objective-Driven Ensembles: Bridging the Gap Between Interpretable Sparsity and Algorithmic Prediction

This repository contains the `R` codebase to fully reproduce the simulations, tables, and figures for the manuscript:

> **Objective-Driven Ensembles: Bridging the Gap Between Interpretable Sparsity and Algorithmic Prediction**  
> *Anthony Christidis, Stefan Van Aelst, and Ruben Zamar*

## Overview

The code provided here serves two purposes:
1. **Low-Dimensional Oracle (Section 4):** Validates the theoretical propositions of the Multi-Model Subset Selection (MSS) framework using an exact combinatorial search.
2. **High-Dimensional Benchmark (Section 6):** Evaluates scalable, objective-driven algorithms against state-of-the-art sparse methods and machine learning black-boxes under severe collinearity ($p \gg n$).

To guarantee 100% computational reproducibility, the setup script explicitly pins and installs the exact `R` package versions used during the development of this manuscript.

---

## Repository Structure

```text
objective-driven-ensembles/
├── R/                        
│   ├── 00_setup.R                 # Enforces exact package versions & loads dependencies
│   ├── 01_low_dim_oracle.R        # Runs exact MSS/BSS simulations (Section 4)
│   ├── 02_make_figures_low_dim.R  # Generates Figures 1a, 1b, and Table 1
│   ├── 03_high_dim_sim.R          # Runs high-dimensional ML benchmarks (Section 6)
│   └── 04_make_figures_high_dim.R # Generates Figure 2 (Pareto plot) and Table 2
├── results/                       # Saved raw .rds simulation outputs
├── figures/                       # Finalized .pdf plots and .tex tables
└── README.md
```

*(Note: The `sandbox/` directory used for local development testing is intentionally excluded from the reproducible workflow via `.gitignore`.)*

---

## Step-by-Step Reproduction Guide

### Phase 1: Environment Setup
1. Clone this repository to your local machine.
2. Set your `R` working directory to the root folder of the repository.
3. Source `R/00_setup.R`. 
   * *Note: This script uses the `remotes` package to explicitly download the exact package versions from the CRAN archives. This isolates the environment and ensures identical execution.*

### Phase 2: Low-Dimensional Oracle (Section 4)
1. Run `R/01_low_dim_oracle.R`. This exhaustively maps the combinatorial spaces across varying levels of empirical spurious correlation and saves the outputs to `results/`.
2. Run `R/02_make_figures_low_dim.R` to parse the simulated `.rds` data and generate **Figure 1a**, **Figure 1b**, and **Table 1**. These will be saved directly into the `figures/` directory.

### Phase 3: High-Dimensional Benchmark (Section 6)
1. Run `R/03_high_dim_sim.R`. This executes the Monte Carlo machine learning benchmarks. 
   * *Note: This script involves intensive cross-validation across 50 replications. Depending on your hardware, it may take considerable time to complete. Progress will be printed to the console.*
2. Run `R/04_make_figures_high_dim.R` to generate the Pareto frontier plot (**Figure 2**) and the exact LaTeX code for the performance metrics (**Table 2**). 

---

## Software Ecosystem

The objective-driven splitting methodology is fully supported by a suite of publicly available CRAN packages authored by the research team:

**Core Algorithms:**
* **[splitSelect](https://cran.r-project.org/package=splitSelect)**: Exact Best Split Selection for Low-Dimensional Data
* **[SplitReg](https://cran.r-project.org/package=SplitReg)**: Split Regularized Regression (Multi-convex relaxation)
* **[SplitGLM](https://cran.r-project.org/package=SplitGLM)**: Split Regularized Generalized Linear Models (Multi-convex relaxations)
* **[PSGD](https://cran.r-project.org/package=PSGD)**: Projected Scaled Gradient Descent (Fast L0-constrained MSS)

**Robust Extensions:**
* **[RMSS](https://cran.r-project.org/package=RMSS)**: Robust Multi-Model Subset Selection (Casewise contamination)
* **[srlars](https://cran.r-project.org/package=srlars)**: Split Robust Least Angle Regression (Cellwise contamination)

**Simulation Utilities:**
* **[simTargetCov](https://cran.r-project.org/package=simTargetCov)**: Data Transformation with Target Empirical Covariance (Used for controlled collinearity simulations)
```