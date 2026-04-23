##############################################################
# MOFA2 Multi-Omics Integration: Transcriptomics + Microbiome
# Author : Islam Atef Hamed
# Date   : April 2025
# Goal   : Identify shared latent factors between RNA-seq
#          and microbiome data using MOFA2
##############################################################

# ── 1. Install & Load Libraries ──────────────────────────────
if (!requireNamespace("BiocManager", quietly = TRUE))
  install.packages("BiocManager")

required_pkgs <- c("MOFA2", "data.table", "pheatmap", "ggplot2", "tidyverse")

for (pkg in required_pkgs) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    if (pkg == "MOFA2") BiocManager::install(pkg) else install.packages(pkg)
  }
  library(pkg, character.only = TRUE)
}

# ── 2. Define Paths ──────────────────────────────────────────
# Update these paths to match your local setup
data_dir   <- "data/"          # folder containing CSV files
model_path <- "output/model.hdf5"
output_dir <- "output/plots/"

dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

# ── 3. Load Data ─────────────────────────────────────────────
cat("Loading data...\n")

RNA_df  <- read.csv(file.path(data_dir, "mRNA_data_dummy.csv"),
                    header = TRUE, row.names = 1, check.names = FALSE)

Micro_df <- read.csv(file.path(data_dir, "microbiome_data_dummy.csv"),
                     header = TRUE, row.names = 1, check.names = FALSE)

Meta_df  <- read.csv(file.path(data_dir, "meta_data_dummy.csv"),
                     header = TRUE, row.names = 1, check.names = FALSE)

# ── 4. Clean & Align Samples ─────────────────────────────────
cat("Cleaning and aligning samples...\n")

safe_to_matrix <- function(df) {
  mat <- suppressWarnings(data.matrix(df))
  mat[!is.finite(mat)] <- 0
  rownames(mat) <- make.names(rownames(df), unique = TRUE)
  colnames(mat) <- make.names(colnames(df), unique = TRUE)
  return(mat)
}

RNA_mat  <- safe_to_matrix(RNA_df)
Micro_mat <- safe_to_matrix(Micro_df)

# Keep only samples present in all three datasets
common_samples <- Reduce(intersect, list(
  colnames(RNA_mat),
  colnames(Micro_mat),
  rownames(Meta_df)
))

RNA_mat   <- RNA_mat[,  common_samples, drop = FALSE]
Micro_mat <- Micro_mat[, common_samples, drop = FALSE]
Meta_df   <- Meta_df[common_samples, , drop = FALSE]
Meta_df$sample <- rownames(Meta_df)

cat(sprintf("Data ready: %d genes x %d samples\n",
            nrow(RNA_mat), length(common_samples)))

# ── 5. Create MOFA Object ─────────────────────────────────────
cat("Creating MOFA object...\n")

data_list <- list(
  Transcriptomics = RNA_mat,
  Microbiome      = Micro_mat
)

mofa_obj <- create_mofa(data_list)
samples_metadata(mofa_obj) <- Meta_df

plot_data_overview(mofa_obj)

# ── 6. Configure & Train Model ───────────────────────────────
cat("Configuring model...\n")

data_opts  <- get_default_data_options(mofa_obj)
model_opts <- get_default_model_options(mofa_obj)
train_opts <- get_default_training_options(mofa_obj)

# Number of latent factors to learn
model_opts$num_factors <- 10

mofa_obj <- prepare_mofa(
  object           = mofa_obj,
  data_options     = data_opts,
  model_options    = model_opts,
  training_options = train_opts
)

cat("Training model — this may take a few minutes...\n")

mofa_obj <- run_mofa(
  object      = mofa_obj,
  outfile     = model_path,
  use_basilisk = FALSE   # set TRUE if mofapy2 installed via conda
)

cat("Training complete. Model saved to:", model_path, "\n")

# To reload a saved model without retraining:
# mofa_obj <- load_model(model_path)

# ── 7. Visualisation ─────────────────────────────────────────
cat("Generating plots...\n")

# 7a. Factor scatter plot (Factor 1 vs Factor 2)
p1 <- plot_factor(mofa_obj,
                  factor   = 1:2,
                  color_by = "infection")   # change column name if needed
ggsave(file.path(output_dir, "01_factor_scatter.png"),
       p1, width = 8, height = 5, dpi = 300)

# 7b. Variance explained per factor per view
p2 <- plot_variance_explained(mofa_obj,
                               x       = "view",
                               y       = "factor",
                               factors = 1:5)
ggsave(file.path(output_dir, "02_variance_explained.png"),
       p2, width = 9, height = 5, dpi = 300)

# 7c. Top features driving Factor 1 — Transcriptomics
p3 <- plot_data_heatmap(mofa_obj,
                         view         = "Transcriptomics",
                         factor       = 1,
                         features     = 30,
                         cluster_rows = TRUE,
                         cluster_cols = TRUE,
                         show_rownames = FALSE)
ggsave(file.path(output_dir, "03_heatmap_RNA.png"),
       p3, width = 10, height = 8, dpi = 300)

# 7d. Top features driving Factor 1 — Microbiome
p4 <- plot_data_heatmap(mofa_obj,
                         view         = "Microbiome",
                         factor       = 1,
                         features     = 20,
                         cluster_rows = TRUE,
                         cluster_cols = TRUE,
                         show_rownames = FALSE)
ggsave(file.path(output_dir, "04_heatmap_microbiome.png"),
       p4, width = 10, height = 7, dpi = 300)

# ── 8. Save R Object ─────────────────────────────────────────
saveRDS(mofa_obj, file = file.path(output_dir, "mofa_object.rds"))

cat("\nDone!\n")
cat("Plots saved to :", output_dir, "\n")
cat("Model saved to :", model_path, "\n")
cat("Factors trained:", mofa_obj@dimensions$K, "\n")
