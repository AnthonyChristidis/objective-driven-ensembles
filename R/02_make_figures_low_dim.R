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
  
  # Compute median and IQR across all subsets/splits for each r and Method
  df_plot <- df_grid %>%
    group_by(r, Method) %>%
    summarize(
      p25    = quantile(EPE, 0.25),
      median = median(EPE),
      p75    = quantile(EPE, 0.75),
      .groups = "drop"
    ) %>%
    mutate(Method = factor(Method, levels = c("BSS Subsets", "MSS Splits")))
  
  fig1a <- ggplot(df_plot, aes(x = r, color = Method)) +
    geom_ribbon(aes(ymin = p25, ymax = p75, fill = Method), alpha = 0.15, color = NA) +
    geom_line(aes(y = median, linetype = Method), linewidth = 1.2) +
    geom_point(aes(y = median, shape = Method), size = 3.5, stroke = 1.2, fill = "white") +
    scale_color_manual(values = c("BSS Subsets" = color_bss, "MSS Splits" = color_mss)) +
    scale_fill_manual(values = c("BSS Subsets" = color_bss, "MSS Splits" = color_mss)) +
    scale_linetype_manual(values = c("BSS Subsets" = "dashed", "MSS Splits" = "solid")) +
    scale_shape_manual(values = c("BSS Subsets" = 16, "MSS Splits" = 21)) +
    scale_x_continuous(breaks = seq(0.1, 0.9, by = 0.1)) +
    labs(title = NULL,
         x = "Empirical Spurious Correlation (r)",
         y = expression(paste("Scaled Expected Prediction Error (EPE / ", sigma^2, ")"))) +
    theme_pub()
  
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
  
  # Oracle (minimum) EPE for each method — these numbers are cited in the paper
  min_bss <- min(dens_data$BSS_MSPEs)
  min_mss <- min(dens_data$MSS_MSPEs)
  x_upper <- quantile(df_density$MSPE, 0.95)
  
  fig1b <- ggplot(df_density, aes(x = MSPE, fill = Method, color = Method)) +
    geom_histogram(aes(y = after_stat(density)), position = "identity",
                   alpha = 0.45, bins = 40, linewidth = 0.3) +
    # Vertical lines at oracle EPE — directly tied to numbers cited in paper text
    geom_vline(xintercept = min_bss, color = color_bss, linetype = "dashed", linewidth = 0.85) +
    geom_vline(xintercept = min_mss, color = color_mss, linetype = "dashed", linewidth = 0.85) +
    # Staggered labels on vertical lines to avoid overlap
    annotate("text", x = min_bss, y = Inf, vjust = 2.0, hjust = -0.12,
             label = sprintf("Best BSS: %.3f", min_bss),
             color = color_bss, size = 3.2, fontface = "italic") +
    annotate("text", x = min_mss, y = Inf, vjust = 4.0, hjust = -0.12,
             label = sprintf("Best MSS: %.3f", min_mss),
             color = color_mss, size = 3.2, fontface = "italic") +
    scale_fill_manual(values = c("BSS Subsets" = color_bss, "MSS Splits" = color_mss)) +
    scale_color_manual(values = c("BSS Subsets" = color_bss, "MSS Splits" = color_mss)) +
    coord_cartesian(xlim = c(1.0, x_upper)) +
    labs(title = NULL,
         x = expression(paste("Scaled Expected Prediction Error (EPE / ", sigma^2, ")")),
         y = "Density") +
    theme_pub()
  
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
  
  df_bvc[, -1] <- lapply(df_bvc[, -1], function(x) {
    ifelse(is.na(x), "---", sprintf("%.3f", as.numeric(x)))
  })
  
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
  
  splits_bss <- splitSelect::generate_splits(p = 8, G = 1, use.all = FALSE, verbose = FALSE)
  splits_mss <- splitSelect::generate_splits(p = 8, G = 2, use.all = FALSE, verbose = FALSE)
  
  cat(sprintf("\nBest BSS Subset (EPE = %.3f):\n", min(dens_data$BSS_MSPEs)))
  opt_bss_row <- splits_bss[which.min(dens_data$BSS_MSPEs), ]
  cat("  Variables: {", paste(which(opt_bss_row == 1), collapse = ", "), "}\n")
  
  cat("\nTop 5 MSS Splits:\n")
  top5_idx <- order(dens_data$MSS_MSPEs)[1:5]
  
  for (i in 1:5) {
    idx <- top5_idx[i]
    split_row <- splits_mss[idx, ]
    cat(sprintf("\nRank %d (EPE = %.3f):\n", i, dens_data$MSS_MSPEs[idx]))
    cat("  Model 1 Variables: {", paste(which(split_row == 1), collapse = ", "), "}\n")
    cat("  Model 2 Variables: {", paste(which(split_row == 2), collapse = ", "), "}\n")
  }
  
  prop_beat <- mean(dens_data$MSS_MSPEs < min(dens_data$BSS_MSPEs)) * 100
  cat(sprintf("\nProportion of ALL %d MSS splits beating the Best BSS subset: %.2f%%\n", 
              nrow(splits_mss), prop_beat))
  
} else {
  warning("File 'results/figure_1b_densities.rds' not found.")
}
cat("======================================================\n")