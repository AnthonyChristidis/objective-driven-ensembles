# --------------------------------------------------------
# Objective-Driven Ensembles
# Script 00: Environment Setup and Package Management
# --------------------------------------------------------

# Set CRAN mirror non-interactively to avoid prompts during execution
options(repos = c(CRAN = "https://cloud.r-project.org"))

# Function to install missing packages OR update them if a newer version exists
install_or_update <- function(packages) {
  message("Fetching package info from CRAN. This may take a moment...")
  avail <- available.packages()
  inst <- installed.packages()
  
  for (pkg in packages) {
    if (!(pkg %in% rownames(inst))) {
      # Package is not installed at all
      message(sprintf("Installing missing package: %s", pkg))
      install.packages(pkg, dependencies = TRUE)
    } else {
      # Package is installed, check if an update is available on CRAN
      if (pkg %in% rownames(avail)) {
        inst_ver <- package_version(inst[pkg, "Version"])
        avail_ver <- package_version(avail[pkg, "Version"])
        
        if (inst_ver < avail_ver) {
          message(sprintf("Updating %s from version %s to %s", pkg, inst_ver, avail_ver))
          install.packages(pkg, dependencies = TRUE)
        } else {
          message(sprintf("Package %s is up-to-date (Version: %s).", pkg, inst_ver))
        }
      } else {
        message(sprintf("Package %s installed but not found on CRAN. Skipping update.", pkg))
      }
    }
  }
}

# Master list of all required packages for the entire repository
required_packages <- c(
  # Core Data Manipulation & Plotting
  "ggplot2", 
  "dplyr", 
  "tidyr", 
  "knitr",
  
  # Base Statistical / Parallel Tools
  "mvnfast",        # Fast multivariate normal generation
  "doParallel", 
  "foreach",
  
  # Sparse & Split Methods (The Core Ecosystem)
  "splitSelect",    # Exact MSS and Exact BSS
  "simTargetCov",   # Targeted empirical covariance generation
  "SplitGLM",       # SplitReg (Multi-convex relaxation)
  "PSGD",           # Fast MSS (L0 projected gradient)
  
  # Single-Model & Algorithmic Competitors
  "glmnet",         # Lasso / Elastic Net
  "L0Learn",        # Fast BSS
  "ranger",         # Random Forests
  "xgboost",        # Gradient Boosting
  "randomGLM"       # Random GLMs
)

# Execute the installation and update check
message("Checking environment dependencies...")
install_or_update(required_packages)

# Load all libraries
message("Loading libraries...")
invisible(lapply(required_packages, library, character.only = TRUE))

# Create necessary directories for outputs if they don't exist
if(!dir.exists("results")) dir.create("results")
if(!dir.exists("figures")) dir.create("figures")

message("=========================================================================")
message("Environment setup complete. All packages loaded and directories created.")
message("=========================================================================")