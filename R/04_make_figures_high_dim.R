# ---------------------------------------------------------
# Objective-Driven Ensembles
# Script 04: Generate High-Dimensional Figures & Tables
# ---------------------------------------------------------

source("R/00_setup.R")

library(ggplot2)
library(dplyr)
library(ggrepel)
library(knitr)
library(kableExtra)

# Define consistent, professional color palette
color_mss  <- "#0072B2"  # Deep Blue (Objective-Driven)
color_bss  <- "#D55E00"  # Vermillion (Sparse)
color_bb   <- "#009E73"  # Green (Black-Box)

# Custom clean theme for publication
theme_pub <- function() {
  theme_bw(base_size = 14) +
    theme(
      panel.grid.minor = element_blank(),
      panel.grid.major = element_line(color = "grey85", linetype = "dashed"), # Faint dashed grid
      panel.border = element_rect(color = "black", linewidth = 1), # Thicker outer frame
      axis.title = element_text(face = "bold"), # Bold axis titles
      axis.text = element_text(color = "black"), # True black axis numbers
      legend.position = "bottom",
      legend.title = element_blank(),
      legend.background = element_rect(fill = "transparent"),
      legend.text = element_text(size = 13),
      legend.key.width = unit(1.5, "cm")
    )
}

# _____________
# 1. Load Data
# _____________

# Assuming you saved your results from Script 03
if(file.exists("results/high_dim_sim.rds")) {
  df_raw <- readRDS("results/high_dim_sim.rds")
} else {
  stop("File 'results/high_dim_sim.rds' not found. Run Script 03 first.")
}

# Filter out the "Avg Submodel" rows for the main Figure and Table
df_main <- df_raw |>
  filter(!grepl("Avg Submodel", Method)) |>
  # Reorder factor levels for logical table grouping
  mutate(Category = factor(Category, levels = c("Sparse", "Objective-Driven", "Black-Box")))

# _________________________________________________
# 2. Figure 2: Pareto Frontier (F1 vs MSPE)
# _________________________________________________

cat("Generating High-Dimensional Pareto Scatter Plot...\n")

fig2 <- ggplot(df_main, aes(x = Mean_F1_Score, y = Mean_Scaled_MSPE, 
                            color = Category, shape = Category)) +
  # Add points (slightly larger with thicker strokes)
  geom_point(size = 4.5, stroke = 1.2) +
  
  # Add labels: Dark grey text, bold, with faint leader lines connecting to points
  geom_text_repel(aes(label = Method), 
                  color = "grey15",          # Professional dark text instead of colored
                  size = 4.5, 
                  fontface = "bold", 
                  point.padding = 0.6,       # Distance from point
                  box.padding = 0.6,         # Distance between labels
                  segment.color = "grey60",  # Faint leader lines
                  segment.size = 0.4,
                  min.segment.length = 0,    # Always draw the line if it moves
                  show.legend = FALSE,
                  seed = 42) +               # Fixed seed so labels don't jump around between runs
  
  # Aesthetics
  scale_color_manual(values = c("Sparse" = color_bss, 
                                "Objective-Driven" = color_mss, 
                                "Black-Box" = color_bb)) +
  scale_shape_manual(values = c("Sparse" = 16, 
                                "Objective-Driven" = 15, 
                                "Black-Box" = 17)) +
  
  # Add breathing room to the edges so labels don't get cut off
  scale_x_continuous(expand = expansion(mult = 0.15)) +
  scale_y_continuous(expand = expansion(mult = 0.10)) +
  
  # Note: Lower Y is better, Higher X is better. Bottom-Right is the optimal quadrant.
  labs(x = "F1 Score (Support Recovery)",
       y = expression(paste("Scaled Expected Prediction Error (EPE / ", sigma^2, ")"))) +
  theme_pub()

# Save as standalone PDF
ggsave("figures/Figure_2_HighDim_Pareto.pdf", plot = fig2, width = 8, height = 6)
cat("Saved to 'figures/Figure_2_HighDim_Pareto.pdf'\n")

# _____________________________________
# 3. Table 2: High-Dimensional Results
# _____________________________________

cat("\nGenerating High-Dimensional LaTeX Table...\n")

# Format numeric columns to 3 decimal places (except Active Feats which gets 1)
df_table <- df_main |>
  arrange(Category, Mean_Scaled_MSPE) |>
  dplyr::select(Category, Method, Mean_Scaled_MSPE, Mean_F1_Score, 
                Mean_Active_Feats, Mean_Recall, Mean_Precision) |>
  mutate(
    Mean_Scaled_MSPE = sprintf("%.3f", Mean_Scaled_MSPE),
    Mean_F1_Score = sprintf("%.3f", Mean_F1_Score),
    Mean_Active_Feats = sprintf("%.1f", Mean_Active_Feats),
    Mean_Recall = sprintf("%.3f", Mean_Recall),
    Mean_Precision = sprintf("%.3f", Mean_Precision)
  )

# Generate basic LaTeX code
tex_table <- kable(df_table[, -1], format = "latex", booktabs = TRUE, align = c("l", "c", "c", "c", "c", "c"),
                   caption = "High-dimensional simulation results averaged over 50 replications ($n=50, p=500$). Objective-driven ensembles achieve prediction risk on par with massive black-boxes while dominating support recovery (F1 Score).",
                   label = "tab:high_dim_results",
                   col.names = c("Method", "Scaled MSPE", "F1 Score", "Active Feats", "Recall", "Precision")) |>
  pack_rows("Single Sparse Models", 1, 3) |>
  pack_rows("Objective-Driven Ensembles", 4, 5) |>
  pack_rows("Black-Box Ensembles", 6, 10)

writeLines(tex_table, "figures/Table_2_HighDim.tex")
cat("Table successfully saved to 'figures/Table_2_HighDim.tex'\n")

# __________________________________________
# 4. Print Submodel Insights for Paper Text
# __________________________________________

cat("\n======================================================\n")
cat("--- INSIGHTS FOR SECTION 6.4 (SUBMODELS) ---\n")

df_sub <- df_raw |> filter(grepl("Fast", Method) | grepl("SplitReg", Method) | Method == "Elastic Net")

fast_mss <- df_raw |> filter(Method == "Fast MSS Avg Submodel")
fast_bss <- df_raw |> filter(Method == "Fast BSS")
split_avg <- df_raw |> filter(Method == "SplitReg Avg Submodel")
enet <- df_raw |> filter(Method == "Elastic Net")

cat(sprintf("Fast MSS Avg Submodel -> Precision: %.3f, Recall: %.3f\n", fast_mss$Mean_Precision, fast_mss$Mean_Recall))
cat(sprintf("Fast BSS Single Model -> Precision: %.3f, Recall: %.3f\n", fast_bss$Mean_Precision, fast_bss$Mean_Recall))
cat("\n")
cat(sprintf("SplitReg Avg Submodel -> MSPE: %.3f\n", split_avg$Mean_Scaled_MSPE))
cat(sprintf("Elastic Net           -> MSPE: %.3f\n", enet$Mean_Scaled_MSPE))
cat("======================================================\n")