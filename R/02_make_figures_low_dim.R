# ---------------------------------------------------------
# Objective-Driven Ensembles
# Script 02: Generate Low-Dimensional Figures & Tables
# ---------------------------------------------------------

source("R/00_setup.R")

library(ggplot2)
library(dplyr)
library(tidyr)
library(knitr)

# Define consistent, professional color palette
color_mss  <- "#0072B2"  # Deep Blue
color_bss  <- "#D55E00"  # Vermillion (Red/Orange)

# Custom clean theme for publication
theme_pub <- function() {
  theme_bw(base_size = 14) +
    theme(
      panel.grid.major.x = element_blank(),
      panel.grid.minor.x = element_blank(),
      panel.grid.minor.y = element_blank(),
      legend.position = "bottom",
      legend.title = element_blank(),
      legend.background = element_rect(fill = "transparent"),
      legend.key.width = unit(2, "cm")
    )
}

# _________________________________________________
# 1. Figure 1a: MSPE vs. Spurious Correlation (r)
# _________________________________________________

cat("Generating Figure 1a (MSPE vs r)...\n")

if(file.exists("results/figure_1a_grid.rds")) {
  df_grid <- readRDS("results/figure_1a_grid.rds")
  
  df_grid_long <- df_grid %>%
    pivot_longer(cols = starts_with("Oracle"),
                 names_to = "Method", values_to = "MSPE") %>%
    mutate(Method = factor(Method, levels = c("Oracle_BSS", "Oracle_MSS"),
                           labels = c("Exact BSS (Oracle)", "Exact MSS (Oracle)")))
  
  fig1a <- ggplot(df_grid_long, aes(x = r, y = MSPE, color = Method, linetype = Method, shape = Method)) +
    geom_line(linewidth = 1.2) +
    geom_point(size = 3.5, stroke = 1.2, fill = "white") +
    scale_color_manual(values = c("Exact BSS (Oracle)" = color_bss, 
                                  "Exact MSS (Oracle)" = color_mss)) +
    scale_linetype_manual(values = c("Exact BSS (Oracle)" = "dashed", 
                                     "Exact MSS (Oracle)" = "solid")) +
    scale_shape_manual(values = c("Exact BSS (Oracle)" = 16, 
                                  "Exact MSS (Oracle)" = 21)) +
    labs(title = NULL,
         x = "Empirical Spurious Correlation (r)",
         y = expression(paste("Scaled Expected Prediction Error (EPE / ", sigma^2, ")"))) +
    theme_pub()
  
  # Save as standalone PDF
  ggsave("figures/Figure_1a_MSPE_vs_r.pdf", plot = fig1a, width = 7, height = 5.5)
  cat("Saved to 'figures/Figure_1a_MSPE_vs_r.pdf'\n")
  
} else {
  stop("File 'results/figure_1a_grid.rds' not found. Run the simulation script first.")
}

# _________________________________________________________
# 2. Figure 1b: Risk Landscape / Histogram (at r = 0.9)
# _________________________________________________________
  
cat("\nGenerating Figure 1b (Histogram at r=0.9)...\n")

if(file.exists("results/figure_1b_densities.rds")) {
  dens_data <- readRDS("results/figure_1b_densities.rds")
  
  df_density <- data.frame(
    MSPE = c(dens_data$BSS_MSPEs, dens_data$MSS_MSPEs),
    Method = factor(c(rep("BSS Subsets", length(dens_data$BSS_MSPEs)),
                      rep("MSS Splits", length(dens_data$MSS_MSPEs))),
                    levels = c("BSS Subsets", "MSS Splits"))
  )
  
  # Premium Overlapping Histogram with Solid Contours
  fig1b <- ggplot(df_density, aes(x = MSPE, fill = Method, color = Method)) +
    geom_histogram(aes(y = after_stat(density)), position = "identity", 
                    alpha = 0.5, bins = 40, linewidth = 0.4) +
    scale_fill_manual(values = c("BSS Subsets" = color_bss, "MSS Splits" = color_mss)) +
    # This maps the exact same colors to the borders of the bars, but fully opaque!
    scale_color_manual(values = c("BSS Subsets" = color_bss, "MSS Splits" = color_mss)) +
    coord_cartesian(xlim = c(1.0, quantile(df_density$MSPE, 0.95))) + 
    labs(title = NULL,
          x = expression(paste("Scaled Expected Prediction Error (EPE / ", sigma^2, ")")),
          y = "Relative Frequency") +
    theme_pub()
  
  # Save as standalone PDF
  ggsave("figures/Figure_1b_Risk_Landscape.pdf", plot = fig1b, width = 7, height = 5.5)
  cat("Saved to 'figures/Figure_1b_Risk_Landscape.pdf'\n")
  
} else {
  stop("File 'results/figure_1b_densities.rds' not found. Run the simulation script first.")
}

# ___________________________________________________
# 3. Table 1: Bias-Variance-Covariance Decomposition
# ___________________________________________________

cat("\nGenerating Table 1 (LaTeX format)...\n")

if(file.exists("results/table_1_bvc.rds")) {
  df_bvc <- readRDS("results/table_1_bvc.rds")
  
  # Format numeric columns to 3 decimal places
  df_bvc[, -1] <- lapply(df_bvc[, -1], function(x) {
    ifelse(is.na(x), "---", sprintf("%.3f", as.numeric(x)))
  })
  
  # Generate LaTeX code
  tex_table <- kable(df_bvc, format = "latex", booktabs = TRUE, align = c("l", "c", "c", "c", "c", "c"),
                     caption = "Bias-Variance-Covariance decomposition of the Expected Prediction Error at $r = 0.90$.",
                     label = "tab:bias_var",
                     col.names = c("Method", "Bias$^2$", "Indiv. Var", "Pairwise Cov", "Ensemble Var", "Total EPE"))
  
  writeLines(tex_table, "figures/Table_1_BVC.tex")
  cat("Table successfully saved to 'figures/Table_1_BVC.tex'\n")
  
} else {
  warning("File 'results/table_1_bvc.rds' not found.")
}

cat("\n======================================================\n")
cat("Success! All figures and tables have been generated.\n")
cat("======================================================\n")

# ___________________________________________________
# 4. Print Optimal Configurations at r = 0.90
# ___________________________________________________

cat("\n======================================================\n")
cat("--- OPTIMAL CONFIGURATIONS AT r = 0.90 ---\n")

if(file.exists("results/figure_1b_densities.rds")) {
  dens_data <- readRDS("results/figure_1b_densities.rds")
  
  # Regenerate the exact split matrices deterministically (p=8)
  # This avoids needing to pass them via the .rds file
  splits_bss <- splitSelect::generate_splits(p = 8, G = 1, use.all = FALSE, verbose = FALSE)
  splits_mss <- splitSelect::generate_splits(p = 8, G = 2, use.all = FALSE, verbose = FALSE)
  
  # 1. BSS Optimal
  cat(sprintf("\nBest BSS Subset (EPE = %.3f):\n", min(dens_data$BSS_MSPEs)))
  opt_bss_row <- splits_bss[which.min(dens_data$BSS_MSPEs), ]
  cat("  Variables: {", paste(which(opt_bss_row == 1), collapse = ", "), "}\n")
  
  # 2. Top 5 MSS Splits
  cat("\nTop 5 MSS Splits:\n")
  # Get indices of the 5 lowest MSPEs
  top5_idx <- order(dens_data$MSS_MSPEs)[1:5]
  
  for (i in 1:5) {
    idx <- top5_idx[i]
    split_row <- splits_mss[idx, ]
    
    cat(sprintf("\nRank %d (EPE = %.3f):\n", i, dens_data$MSS_MSPEs[idx]))
    cat("  Model 1 Variables: {", paste(which(split_row == 1), collapse = ", "), "}\n")
    cat("  Model 2 Variables: {", paste(which(split_row == 2), collapse = ", "), "}\n")
  }
  
  # 3. Overall Proportion
  prop_beat <- mean(dens_data$MSS_MSPEs < min(dens_data$BSS_MSPEs)) * 100
  cat(sprintf("\nProportion of ALL %d MSS splits beating the Best BSS subset: %.2f%%\n", 
              nrow(splits_mss), prop_beat))
  
} else {
  warning("File 'results/figure_1b_densities.rds' not found.")
}
cat("======================================================\n")