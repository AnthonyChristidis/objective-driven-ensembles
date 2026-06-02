# --------------------------------------------------------
# Objective-Driven Ensembles
# Script 00: Environment Setup and Package Management
# (Strict Version Pinning for 100% Reproducibility)
# --------------------------------------------------------

# Set CRAN mirror non-interactively
options(repos = c(CRAN = "https://cloud.r-project.org"))

# Ensure 'remotes' is installed to allow version-specific installations
if (!requireNamespace("remotes", quietly = TRUE)) {
  install.packages("remotes")
}

# Define the exact package versions used to generate the paper's results
pkg_versions <- c(
  # Core Data Manipulation & Plotting
  ggplot2      = "4.0.3",
  dplyr        = "1.2.1",
  tidyr        = "1.3.2",
  knitr        = "1.51",
  kableExtra   = "1.4.0",
  ggrepel      = "0.9.6",
  
  # Base Statistical / Parallel Tools
  mvnfast      = "0.2.8",
  doParallel   = "1.0.17",
  foreach      = "1.5.2",
  callr        = "3.7.6",
  
  # Sparse & Split Methods (The Core Ecosystem)
  splitSelect  = "1.0.3",
  simTargetCov = "1.0.1",
  SplitGLM     = "1.0.6",
  PSGD         = "1.0.6",
  
  # Single-Model & Algorithmic Competitors
  glmnet       = "4.1.10",
  L0Learn      = "2.1.0",
  ranger       = "0.18.0",
  xgboost      = "3.2.1.1",
  randomGLM    = "1.10-1"
)

# Function to enforce exact package versions
enforce_exact_versions <- function(pkg_list) {
  message("Verifying exact package versions for reproducibility...")
  
  for (pkg in names(pkg_list)) {
    target_ver <- pkg_list[[pkg]]
    
    # Check if package is installed at all
    is_installed <- requireNamespace(pkg, quietly = TRUE)
    
    if (is_installed) {
      current_ver <- as.character(packageVersion(pkg))
      
      # If version matches exactly, move to next package
      if (current_ver == target_ver) {
        message(sprintf("  [OK] %s (v%s) is already installed.", pkg, target_ver))
        next
      } else {
        message(sprintf("  [REPLACING] %s: changing v%s to required v%s...", 
                        pkg, current_ver, target_ver))
      }
    } else {
      message(sprintf("  [INSTALLING] %s (v%s) is missing. Downloading...", pkg, target_ver))
    }
    
    # Install the exact version from the CRAN archive
    # upgrade = "never" ensures we don't accidentally update dependencies and break the environment
    remotes::install_version(package = pkg, 
                             version = target_ver, 
                             upgrade = "never", 
                             quiet = TRUE)
  }
}

# Execute the version check
enforce_exact_versions(pkg_versions)

# Load all libraries
message("\nLoading libraries...")
invisible(lapply(names(pkg_versions), library, character.only = TRUE))

# Create necessary directories for outputs if they don't exist
if(!dir.exists("results")) dir.create("results")
if(!dir.exists("figures")) dir.create("figures")

message("=========================================================================")
message("Environment setup complete. All exact versions loaded and directories created.")
message("=========================================================================")