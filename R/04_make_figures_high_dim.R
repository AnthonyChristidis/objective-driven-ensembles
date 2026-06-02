# -----------------------------------------
# Objective-Driven Ensembles
# Script 04: Generate Figures and Tables
# -----------------------------------------

source("R/00_setup.R")

# Install knitr if needed for LaTeX table generation
install_if_missing("knitr")
library(knitr)

# Define a consistent, professional color palette
cb_palette <- c("#E69F00", "#56B4E9", "#009E73", "#F0E442", "#0072B2", "#D55E00", "#CC79A7", "#999999")

# -------------------------------------------------------------------------
# Figure 1: Low-Dimensional Spurious Trap (MSPE vs r)
# -------------------------------------------------------------------------
if(file.exists("results/low_dim_mspe.rds")) {
  df_mspe <- readRDS("results/low_dim_mspe.rds")
  
  # Average over Monte Carlo replications
  df_mspe_summary <- df_mspe %>%
    pivot_longer(cols = c("Exact_BSS", "Exact_MSS_G2", "Exact_MSS_G3", "Elastic_Net"),
                 names_to = "Method", values_to = "MSPE") %>%
    group_by(r, Method) %>%
    summarize(Mean_MSPE = mean(MSPE), .groups = 'drop') %>%
    mutate(Method = recode(Method,
                           Exact_BSS = "Exact BSS",
                           Exact_MSS_G2 = "Exact MSS (G=2)",
                           Exact_MSS_G3 = "Exact MSS (G=3)",
                           Elastic_Net = "Elastic Net"))
  
  fig1 <- ggplot(df_mspe_summary, aes(x = as.numeric(r), y = Mean_MSPE, color = Method, linetype = Method)) +
    geom_line(linewidth = 1.2) +
    geom_point(size = 3) +
    scale_color_manual(values = c("Elastic Net" = cb_palette[1], "Exact BSS" = cb_palette[2], 
                                  "Exact MSS (G=2)" = cb_palette[3], "Exact MSS (G=3)" = cb_palette[4])) +
    labs(x = "Empirical Spurious Correlation (r)",
         y = "Expected Prediction Error (Test MSPE)",
         title = "Robustness to Spurious Sample Correlations") +
    theme_bw(base_size = 14) +
    theme(legend.position = "bottom", legend.title = element_blank())
  
  ggsave("figures/figure_1_mspe.pdf", plot = fig1, width = 8, height = 5)
  message("Figure 1 generated and saved.")
} else {
  warning("File 'results/low_dim_mspe.rds' not found. Run Script 01 first.")
}

# -------------------------------------------------------------------------
# Table 1: Bias-Variance-Covariance Decomposition
# -------------------------------------------------------------------------
if(file.exists("results/bias_var_cov.rds")) {
  df_bvc <- readRDS("results/bias_var_cov.rds")
  
  # Format numeric columns
  df_bvc[, -1] <- round(df_bvc[, -1], 3)
  
  # Generate LaTeX table code
  tex_table <- kable(df_bvc, format = "latex", booktabs = TRUE,
                     caption = "Bias-Variance-Covariance decomposition at $r = 0.5$.",
                     label = "tab:bias_var",
                     col.names = c("Method", "Bias$^2$", "Indiv. Var", "Pairwise Cov", "Ensemble Var", "MSPE"))
  
  writeLines(tex_table, "figures/table_1_bvc.tex")
  message("Table 1 LaTeX code generated and saved.")
} else {
  warning("File 'results/bias_var_cov.rds' not found. Run Script 02 first.")
}

# -------------------------------------------------------------------------
# Figure 2: High-Dimensional Pareto Frontier (Accuracy vs Interpretability)
# -------------------------------------------------------------------------
if(file.exists("results/high_dim_pareto.rds")) {
  df_pareto <- readRDS("results/high_dim_pareto.rds")
  
  fig2 <- ggplot(df_pareto, aes(x = Mean_Active, y = Mean_MSPE, color = Category, shape = Category)) +
    geom_point(size = 5, alpha = 0.8) +
    geom_text(aes(label = Method), vjust = -1, hjust = 0.5, size = 4, show.legend = FALSE) +
    scale_color_manual(values = c("Sparse" = cb_palette[6], 
                                  "Objective-Driven" = cb_palette[3], 
                                  "Black-Box" = cb_palette[5])) +
    scale_x_log10() + # Log scale often helps spread out 5 vs 1000 features
    labs(x = "Total Active Features (log scale)",
         y = "Expected Prediction Error (Test MSPE)",
         title = "The Pareto Frontier: Accuracy vs. Interpretability") +
    theme_bw(base_size = 14) +
    theme(legend.position = "bottom", legend.title = element_blank())
  
  ggsave("figures/figure_2_pareto.pdf", plot = fig2, width = 9, height = 6)
  message("Figure 2 generated and saved.")
} else {
  warning("File 'results/high_dim_pareto.rds' not found. Run Script 03 first.")
}

message("All available figures and tables generated successfully.")