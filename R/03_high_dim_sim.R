# --------------------------------------------------------
# Objective-Driven Ensembles
# Script 03: High-Dimensional Empirical Demonstration 
# --------------------------------------------------------

source("R/00_setup.R")

# _________________________
# 1. Simulation Parameters
# _________________________

p <- 500
n_train <- 50
n_test <- 5000
SNR <- 1
n_reps <- 50

# Block Structure Parameters
n_blocks <- 20              
block_size <- 25            
rho_block <- 0.9            
cov_type <- "AR1"  

# Sparsity Structure Parameters
n_active_blocks <- 4        
active_per_active_block <- 25 

# Generating the coefficient values
a <- 5*log(n_train)/sqrt(n_train)
neg.prob <- 0.2

# ___________________________________________
# 2. Pre-Generate All Data (Seed Protection)
# ___________________________________________

cat(sprintf("Pre-generating %d datasets to protect against internal seed resets...\n", n_reps))
set.seed(1000)

generate_ar1_block <- function(size, rho) outer(1:size, 1:size, function(i, j) rho^abs(i - j))
generate_exch_block <- function(size, rho) {
  mat <- matrix(rho, size, size)
  diag(mat) <- 1
  return(mat)
}

data_list <- list()
for (i in 1:n_reps) {
  
  # Step 1: Generate Covariance Matrix
  Sigma <- matrix(0, nrow = p, ncol = p)
  for (b in 1:n_blocks) {
    idx <- ((b - 1) * block_size + 1):(b * block_size)
    if (cov_type == "AR1") {
      Sigma[idx, idx] <- generate_ar1_block(block_size, rho_block)
    } else {
      Sigma[idx, idx] <- generate_exch_block(block_size, rho_block)
    }
  }
  
  # Step 2: Generate True Beta
  beta_true <- rep(0, p)
  active_blocks <- sample(1:n_blocks, n_active_blocks) 
  
  for (b in active_blocks) {
    block_start <- (b - 1) * block_size + 1
    
    if (cov_type == "AR1") {
      offset <- floor((block_size - active_per_active_block) / 2)
      active_idx <- (block_start + offset):(block_start + offset + active_per_active_block - 1)
    } else {
      block_idx <- block_start:(b * block_size)
      active_idx <- sample(block_idx, active_per_active_block)
    }
    
    nonzero.betas <- (-1)^(rbinom(active_per_active_block, 1, neg.prob))*(a + abs(rnorm(active_per_active_block)))
    beta_true[active_idx] <- nonzero.betas
  }
  
  # Step 3: Calculate Noise Level
  signal_var <- as.numeric(t(beta_true) %*% Sigma %*% beta_true)
  sigma.epsilon <- sqrt(signal_var / SNR) 
  
  # Step 4: Generate Training Data (using locked Sigma and beta_true)
  X_tr <- rmvn(n = n_train, mu = rep(0, p), sigma = Sigma)
  y_tr <- 1 + X_tr %*% beta_true + rnorm(n_train, 0, sigma.epsilon)
  
  # Step 5: Generate Test Data (using locked Sigma and beta_true)
  X_te <- rmvn(n = n_test, mu = rep(0, p), sigma = Sigma)
  y_te <- 1 + X_te %*% beta_true + rnorm(n_test, 0, sigma.epsilon)
  
  # Store cleanly
  data_list[[i]] <- list(
    X_tr = X_tr, y_tr = as.numeric(y_tr), 
    X_te = X_te, y_te = as.numeric(y_te), 
    sigma.epsilon = sigma.epsilon,
    beta_true = beta_true,
    true_active_idx = which(beta_true != 0)
  )
}

# ________________________
# 3. Main Simulation Loop 
# ________________________

cat(sprintf("\nStarting High-Dimensional Benchmarks (%d Reps)...\n", n_reps))
results_list <- list()

# Robust wrapper to catch internal C++ segfaults/errors and return NULL safely
safe_fit <- function(expr) {
  tryCatch({
    expr
  }, error = function(e) {
    message("    [!] Method Failed: ", e$message)
    return(NULL)
  })
}

for (i in 1:n_reps) {
  cat(sprintf("\n--- Replication %d of %d ---\n", i, n_reps))
  
  d <- data_list[[i]]
  X_tr <- d$X_tr; y_tr <- d$y_tr; sigma.epsilon <- d$sigma.epsilon
  X_te <- d$X_te; y_te <- d$y_te
  true_active_idx <- d$true_active_idx
  
  rep_res <- data.frame()
  
  record_res <- function(method, category, res, comp_time) {
    if (is.null(res)) {
      new_row <- data.frame(Rep = i, Method = method, Category = category, 
                            MSPE = NA, Active_Features = NA,
                            Precision = NA, Recall = NA, F1_Score = NA, Time_Secs = comp_time)
    } else {
      active_feats <- length(res$sel)
      if (active_feats == 0) {
        precision <- 0; recall <- 0; f1_score <- 0
      } else {
        tp <- length(intersect(res$sel, true_active_idx))
        precision <- tp / active_feats
        recall <- tp / length(true_active_idx)
        f1_score <- ifelse((precision + recall) > 0, 2 * (precision * recall) / (precision + recall), 0)
      }
      new_row <- data.frame(Rep = i, Method = method, Category = category, 
                            MSPE = res$mspe, Active_Features = active_feats,
                            Precision = precision, Recall = recall, F1_Score = f1_score,
                            Time_Secs = comp_time)
    }
    rbind(rep_res, new_row)
  }
  
  # --- Category 1: Single-Model Sparse Regularizers ---
  cat("  Fitting Lasso...\n")
  t0 <- Sys.time()
  res <- safe_fit({
    cv_lasso <- cv.glmnet(X_tr, y_tr, alpha = 1, nfolds = 5)
    beta_lasso <- as.numeric(coef(cv_lasso, s = "lambda.min"))[-1]
    mspe_lasso <- mean((y_te - as.numeric(predict(cv_lasso, newx = X_te, s = "lambda.min")))^2) / sigma.epsilon^2
    list(mspe = mspe_lasso, sel = which(beta_lasso != 0))
  })
  t1 <- Sys.time()
  rep_res <- record_res("Lasso", "Sparse", res, as.numeric(difftime(t1, t0, units = "secs")))
  
  cat("  Fitting Elastic Net...\n")
  t0 <- Sys.time()
  res <- safe_fit({
    cv_enet <- cv.glmnet(X_tr, y_tr, alpha = 3/4, nfolds = 5)
    beta_enet <- as.numeric(coef(cv_enet, s = "lambda.min"))[-1]
    mspe_enet <- mean((y_te - as.numeric(predict(cv_enet, newx = X_te, s = "lambda.min")))^2) / sigma.epsilon^2
    list(mspe = mspe_enet, sel = which(beta_enet != 0))
  })
  t1 <- Sys.time()
  rep_res <- record_res("Elastic Net", "Sparse", res, as.numeric(difftime(t1, t0, units = "secs")))
  
  cat("  Fitting Fast BSS (L0Learn)...\n")
  t0 <- Sys.time()
  res <- safe_fit({
    cv_l0 <- L0Learn.cvfit(X_tr, y_tr, penalty = "L0L2", nFolds = 5)
    opt_gamma_idx <- which.min(unlist(lapply(cv_l0$cvMeans, min)))
    opt_lambda_idx <- which.min(cv_l0$cvMeans[[opt_gamma_idx]])
    opt_lambda <- cv_l0$fit$lambda[[opt_gamma_idx]][opt_lambda_idx]
    opt_gamma <- cv_l0$fit$gamma[opt_gamma_idx]
    beta_l0 <- as.numeric(coef(cv_l0, lambda = opt_lambda, gamma = opt_gamma))[-1]
    mspe_l0 <- mean((y_te - as.numeric(predict(cv_l0, newx = X_te, lambda = opt_lambda, gamma = opt_gamma)))^2) / sigma.epsilon^2
    list(mspe = mspe_l0, sel = which(beta_l0 != 0))
  })
  t1 <- Sys.time()
  rep_res <- record_res("Fast BSS", "Sparse", res, as.numeric(difftime(t1, t0, units = "secs")))
  
  # --- Category 2: Objective-Driven Ensembles ---
  cat("  Fitting SplitReg (G=5)...\n")
  t0 <- Sys.time()
  res <- safe_fit({
    cv_splitreg <- cv.SplitGLM(X_tr, y_tr, G = 5, glm_type = "Linear", n_folds = 5, tolerance = 1e-2, n_threads = 1)
    beta_splitreg <- as.numeric(coef(cv_splitreg))[-1] 
    mspe_splitreg <- mean((y_te - as.numeric(predict(cv_splitreg, newx = X_te)))^2) / sigma.epsilon^2
    list(mspe = mspe_splitreg, sel = which(beta_splitreg != 0))
  })
  t1 <- Sys.time()
  rep_res <- record_res("SplitReg (G=5)", "Objective-Driven", res, as.numeric(difftime(t1, t0, units = "secs")))
  
  cat("  Fitting Fast MSS (PSGD)...\n")
  t0 <- Sys.time()
  res <- safe_fit({
    cv_psgd <- cv.PSGD(x = X_tr, y = y_tr, n_models = 5, model_type = "Linear", include_intercept = TRUE, 
                       split_grid = seq(1, 5, by=1), size_grid = c(15, 20, 25), 
                       max_iter = 20, cycling_iter = 0, n_folds = 5, n_threads = 5)
    beta_psgd <- as.numeric(coef(cv_psgd, group_index = 1:cv_psgd$n_models))[-1]
    mspe_psgd <- mean((y_te - as.numeric(predict(cv_psgd, newx = X_te, group_index = 1:cv_psgd$n_models)))^2) / sigma.epsilon^2
    list(mspe = mspe_psgd, sel = which(beta_psgd != 0))
  })
  t1 <- Sys.time()
  rep_res <- record_res("Fast MSS (G=5)", "Objective-Driven", res, as.numeric(difftime(t1, t0, units = "secs")))
  
  # --- Category 3: Algorithmic Black-Box Ensembles ---
  cat("  Fitting Random Forests (G=500)...\n")
  t0 <- Sys.time()
  res <- safe_fit({
    rf_500 <- ranger(x = data.frame(X_tr), y = y_tr, num.trees = 500, importance = "impurity")
    mspe_rf500 <- mean((y_te - predict(rf_500, data = data.frame(X_te))$predictions)^2) / sigma.epsilon^2
    list(mspe = mspe_rf500, sel = which(rf_500$variable.importance > 0))
  })
  t1 <- Sys.time()
  rep_res <- record_res("Random Forest (G=500)", "Black-Box", res, as.numeric(difftime(t1, t0, units = "secs")))
  
  cat("  Fitting Random Forests (G=5)...\n")
  t0 <- Sys.time()
  res <- safe_fit({
    rf_5 <- ranger(x = data.frame(X_tr), y = y_tr, num.trees = 5, importance = "impurity")
    mspe_rf5 <- mean((y_te - predict(rf_5, data = data.frame(X_te))$predictions)^2) / sigma.epsilon^2
    list(mspe = mspe_rf5, sel = which(rf_5$variable.importance > 0))
  })
  t1 <- Sys.time()
  rep_res <- record_res("Random Forest (G=5)", "Black-Box", res, as.numeric(difftime(t1, t0, units = "secs")))
  
  cat("  Fitting XGBoost...\n")
  t0 <- Sys.time()
  res <- safe_fit({
    xgb_mod <- xgboost(x = X_tr, y = y_tr, nrounds = 100, objective = "reg:squarederror", verbosity = 0)
    mspe_xgb <- mean((y_te - predict(xgb_mod, newdata = X_te))^2) / sigma.epsilon^2
    xgb_imp <- xgb.importance(model = xgb_mod)
    sel_xgb <- as.numeric(gsub("[^0-9]", "", xgb_imp$Feature)) 
    list(mspe = mspe_xgb, sel = sel_xgb)
  })
  t1 <- Sys.time()
  rep_res <- record_res("XGBoost", "Black-Box", res, as.numeric(difftime(t1, t0, units = "secs")))
  
  cat("  Fitting Random GLM (G=100)...\n")
  t0 <- Sys.time()
  res <- safe_fit({
    rglm_100 <- randomGLM(X_tr, y_tr, nBags = 100, keepModels = TRUE, nThreads = 1)
    mspe_rglm100 <- mean((y_te - as.numeric(predict(rglm_100, newdata = X_te)))^2) / sigma.epsilon^2
    sel_rglm100 <- unique(unlist(rglm_100$featuresInForwardRegression))
    list(mspe = mspe_rglm100, sel = sel_rglm100)
  })
  t1 <- Sys.time()
  rep_res <- record_res("Random GLM (G=100)", "Black-Box", res, as.numeric(difftime(t1, t0, units = "secs")))
  
  cat("  Fitting Random GLM (G=5)...\n")
  t0 <- Sys.time()
  res <- safe_fit({
    rglm_5 <- randomGLM(X_tr, y_tr, nBags = 5, keepModels = TRUE, nThreads = 1)
    mspe_rglm5 <- mean((y_te - as.numeric(predict(rglm_5, newdata = X_te)))^2) / sigma.epsilon^2
    sel_rglm5 <- unique(unlist(rglm_5$featuresInForwardRegression))
    list(mspe = mspe_rglm5, sel = sel_rglm5)
  })
  t1 <- Sys.time()
  rep_res <- record_res("Random GLM (G=5)", "Black-Box", res, as.numeric(difftime(t1, t0, units = "secs")))
  
  results_list[[i]] <- rep_res
}

# _______________________
# 5. Aggregate & Save 
# _______________________

final_results <- do.call(rbind, results_list)
saveRDS(final_results, file = "results/high_dim_raw.rds")

pareto_data <- final_results %>%
  group_by(Category, Method) %>%
  summarize(
    Success_Rate = sum(!is.na(MSPE)) / n(),
    Mean_Scaled_MSPE = mean(MSPE, na.rm = TRUE),
    Mean_F1_Score = mean(F1_Score, na.rm = TRUE),
    Mean_Active_Feats = mean(Active_Features, na.rm = TRUE),
    Mean_Recall = mean(Recall, na.rm = TRUE),
    Mean_Precision = mean(Precision, na.rm = TRUE),
    Mean_Time_Secs = mean(Time_Secs, na.rm = TRUE),
    .groups = 'drop'
  ) %>%
  arrange(Category, Mean_Scaled_MSPE)

saveRDS(pareto_data, file = "results/high_dim_pareto.rds")

cat("\n========================================================================\n")
cat("--- HIGH-DIMENSIONAL RESULTS (Averaged over", n_reps, "reps) ---\n")
cat("  * Note: Scaled MSPE = 1.000 is the theoretical minimum.\n\n")
print(as.data.frame(pareto_data %>% mutate_if(is.numeric, round, 3)), row.names = FALSE)
cat("========================================================================\n")