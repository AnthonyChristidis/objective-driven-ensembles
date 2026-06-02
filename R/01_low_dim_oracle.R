# ----------------------------------------------
# Objective-Driven Ensembles
# Script 01: Low-Dimensional Oracle Simulation 
# ----------------------------------------------

source("R/00_setup.R")

# _________________________
# 1. Simulation Parameters 
# _________________________

n_train <- 30
n_test  <- 5000
p       <- 8

beta_true <- c(1, 1, 2, 2, 3, 3, 0, 0)
SNR <- 1.0
M_reps <- 500 

r_grid <- seq(0.1, 0.9, by = 0.1)
rho_pop <- 0.1

ar1_matrix <- function(p, rho) outer(1:p, 1:p, function(i, j) rho^abs(i - j))
pop_cov <- ar1_matrix(p, rho_pop)
signal_var <- as.numeric(t(beta_true) %*% pop_cov %*% beta_true) 
sigma <- sqrt(signal_var / SNR)

# ___________________
# 2. Generate Splits
# ___________________

cat("Generating all possible subsets and splits...\n")
splits_bss <- generate_splits(p = p, G = 1, use.all = FALSE, verbose = FALSE)
splits_mss <- generate_splits(p = p, G = 2, use.all = FALSE, verbose = FALSE)

evaluate_splits <- function(X_tr, y_tr, X_te, splits_matrix, G) {
  n_splits <- nrow(splits_matrix)
  preds_all <- matrix(0, nrow = nrow(X_te), ncol = n_splits)
  for (i in 1:n_splits) {
    split_row <- splits_matrix[i, ]
    ens_pred <- rep(0, nrow(X_te))
    for (g in 1:G) {
      active_vars <- which(split_row == g)
      if (length(active_vars) > 0) {
        X_sub_tr <- cbind(1, X_tr[, active_vars, drop = FALSE])
        X_sub_te <- cbind(1, X_te[, active_vars, drop = FALSE])
        beta_hat <- solve(crossprod(X_sub_tr) + diag(1e-6, ncol(X_sub_tr)), crossprod(X_sub_tr, y_tr))
        ens_pred <- ens_pred + (X_sub_te %*% beta_hat)
      } else {
        ens_pred <- ens_pred + rep(mean(y_tr), nrow(X_te))
      }
    }
    preds_all[, i] <- ens_pred / G
  }
  return(preds_all)
}

# ________________________
# 3. Main Simulation Loop
# ________________________

set.seed(42)
train_seeds <- sample(1:1e6, M_reps)

X_test <- rmvn(n = n_test, mu = rep(0, p), sigma = pop_cov)
f_true <- as.numeric(X_test %*% beta_true)
y_test <- f_true + rnorm(n_test, 0, sigma)

results_grid <- list()

for (r in r_grid) {
  cat(sprintf("\nRunning simulation for spurious correlation r = %.2f...\n", r))
  target_cov <- ar1_matrix(p, r)
  
  mspe_bss_all <- matrix(0, nrow = M_reps, ncol = nrow(splits_bss))
  mspe_mss_all <- matrix(0, nrow = M_reps, ncol = nrow(splits_mss))
  
  pb <- txtProgressBar(min = 0, max = M_reps, style = 3)
  for (m in 1:M_reps) {
    set.seed(train_seeds[m])
    X_train <- simTargetCov(n = n_train, p = p, target = target_cov)
    y_train <- as.numeric(X_train %*% beta_true + rnorm(n_train, 0, sigma))
    
    preds_bss <- evaluate_splits(X_train, y_train, X_test, splits_bss, G = 1)
    mspe_bss_all[m, ] <- colMeans((y_test - preds_bss)^2) / sigma^2
    
    preds_mss <- evaluate_splits(X_train, y_train, X_test, splits_mss, G = 2)
    mspe_mss_all[m, ] <- colMeans((y_test - preds_mss)^2) / sigma^2
    
    setTxtProgressBar(pb, m)
  }
  close(pb)
  
  # Calculate Expected MSPEs for this r
  exp_mspe_bss <- colMeans(mspe_bss_all)
  exp_mspe_mss <- colMeans(mspe_mss_all)
  
  best_idx_bss <- which.min(exp_mspe_bss)
  best_idx_mss <- which.min(exp_mspe_mss)
  
  best_bss <- exp_mspe_bss[best_idx_bss]
  best_mss <- exp_mspe_mss[best_idx_mss]
  
  # Save grid point — full EPE distributions across all subsets/splits
  results_grid[[as.character(r)]] <- data.frame(
    r      = r,
    EPE    = c(exp_mspe_bss, exp_mspe_mss),
    Method = c(rep("BSS Subsets", length(exp_mspe_bss)),
               rep("MSS Splits",  length(exp_mspe_mss)))
  )
  
  # ___________________________________________
  # 4. Deep Dive if r == 0.9 (Density & B-V-C)
  # ___________________________________________

  if (r == 0.9) {
    cat("\nTriggering Deep Dive for r = 0.9: Computing Densities and B-V-C Table...\n")
    
    # Save Density Data
    density_data <- list(
      BSS_MSPEs = exp_mspe_bss,
      MSS_MSPEs = exp_mspe_mss
    )
    saveRDS(density_data, "results/figure_1b_densities.rds")
    
    # Compute Bias-Var-Cov for Optimal Models
    pred_bss_opt <- matrix(0, nrow = M_reps, ncol = n_test)
    pred_mss_m1  <- matrix(0, nrow = M_reps, ncol = n_test)
    pred_mss_m2  <- matrix(0, nrow = M_reps, ncol = n_test)
    
    opt_split_bss <- splits_bss[best_idx_bss, , drop = FALSE]
    opt_split_mss <- splits_mss[best_idx_mss, , drop = FALSE]
    
    for (m in 1:M_reps) {
      set.seed(train_seeds[m])
      X_train <- simTargetCov(n = n_train, p = p, target = target_cov)
      y_train <- as.numeric(X_train %*% beta_true + rnorm(n_train, 0, sigma))
      
      pred_bss_opt[m, ] <- evaluate_splits(X_train, y_train, X_test, opt_split_bss, G = 1)
      
      split_m1 <- split_m2 <- opt_split_mss
      
      # Mask Model 2 variables so only Model 1 variables (marked as '1') remain
      split_m1[split_m1 == 2] <- 0
      
      # Mask Model 1 variables, and convert Model 2 variables to '1' so G=1 can find them
      split_m2[split_m2 == 1] <- 0
      split_m2[split_m2 == 2] <- 1 
      
      pred_mss_m1[m, ] <- evaluate_splits(X_train, y_train, X_test, split_m1, G = 1)
      pred_mss_m2[m, ] <- evaluate_splits(X_train, y_train, X_test, split_m2, G = 1)
    }
    
    # Decomposition Function
    calc_decomp <- function(preds) {
      bias2 <- mean((colMeans(preds) - f_true)^2) / sigma^2
      variance <- mean(apply(preds, 2, var)) / sigma^2
      mspe <- bias2 + variance + 1.0
      return(c(Bias2 = bias2, Var = variance, MSPE = mspe))
    }
    
    dec_bss  <- calc_decomp(pred_bss_opt)
    pred_mss_ens <- (pred_mss_m1 + pred_mss_m2) / 2
    dec_ens  <- calc_decomp(pred_mss_ens)
    
    var_m1 <- mean(apply(pred_mss_m1, 2, var)) / sigma^2
    var_m2 <- mean(apply(pred_mss_m2, 2, var)) / sigma^2
    cov_12 <- mean(sapply(1:n_test, function(i) cov(pred_mss_m1[, i], pred_mss_m2[, i]))) / sigma^2
    
    table_bvc <- data.frame(
      Method = c("Best BSS", "Best MSS"),
      Bias2 = c(dec_bss["Bias2"], dec_ens["Bias2"]),
      Ind_Var = c(NA, mean(c(var_m1, var_m2))),
      Cov = c(NA, cov_12),
      Ens_Var = c(dec_bss["Var"], dec_ens["Var"]),
      MSPE = c(dec_bss["MSPE"], dec_ens["MSPE"])
    )
    saveRDS(table_bvc, "results/table_1_bvc.rds")
    print(table_bvc)
  }
}

# _____________________
# 5. Save Grid Results
# _____________________

final_grid <- do.call(rbind, results_grid)
saveRDS(final_grid, file = "results/figure_1a_grid.rds")
cat("\nSimulation complete. All low-dimensional results saved to 'results/'.\n")