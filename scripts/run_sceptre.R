#!/usr/bin/env Rscript
# SCEPTRE on 500k K562 cells (largest feasible with R's int32 limit)
# Reads h5 directly, subsamples, builds sparse matrices within int32 range

suppressPackageStartupMessages({
  library(sceptre)
  library(Matrix)
  library(hdf5r)
})

cat("=== SCEPTRE 500k Cell Analysis ===\n")
cat(paste("Time:", Sys.time(), "\n"))

h5_path <- "/scratch/sahlab/shandley/10X_flex_v2/flex_v2_analysis/data/10x_flex_crispr_k562/count_filtered_feature_bc_matrix.h5"
feat_ref_path <- "/scratch/sahlab/shandley/10X_flex_v2/flex_v2_analysis/data/10x_flex_crispr_k562/count_feature_reference.csv"
out_dir <- "/scratch/sahlab/shandley/10X_flex_v2/flex_v2_analysis/results/sceptre_full"

N_CELLS <- 500000L
SEED <- 42L

# --- Read h5 metadata ---
cat("\n[1/7] Reading h5 metadata...\n")
h5 <- H5File$new(h5_path, mode = "r")
grp <- h5[["matrix"]]

barcodes_all <- grp[["barcodes"]]$read()
feature_names <- grp[["features/name"]]$read()
feature_types <- grp[["features/feature_type"]]$read()
indptr_all <- grp[["indptr"]]$read()

n_features <- length(feature_names)
n_cells_total <- length(barcodes_all)
gex_idx <- which(feature_types == "Gene Expression")
crispr_idx <- which(feature_types == "CRISPR Guide Capture")

cat(paste("  Total:", n_cells_total, "cells |", n_features, "features\n"))

# Subsample
set.seed(SEED)
sel <- sort(sample.int(n_cells_total, N_CELLS))
barcodes <- barcodes_all[sel]
cat(paste("  Subsampled:", N_CELLS, "cells\n"))

# --- Build matrices for subsampled cells ---
cat("\n[2/7] Building sparse matrices for 500k cells...\n")
t0 <- proc.time()

gex_remap <- integer(n_features)
gex_remap[gex_idx] <- seq_along(gex_idx)
crispr_remap <- integer(n_features)
crispr_remap[crispr_idx] <- seq_along(crispr_idx)

data_ds <- grp[["data"]]
indices_ds <- grp[["indices"]]

gex_rows <- list()
gex_cols <- list()
gex_vals <- list()
crispr_rows <- list()
crispr_cols <- list()
crispr_vals <- list()

# Process in batches of selected cells
batch_size <- 10000L
n_batches <- ceiling(N_CELLS / batch_size)

for (b in seq_len(n_batches)) {
  batch_start <- (b - 1L) * batch_size + 1L
  batch_end <- min(b * batch_size, N_CELLS)
  batch_cells <- sel[batch_start:batch_end]
  
  for (k in seq_along(batch_cells)) {
    cell_idx <- batch_cells[k]
    new_col <- batch_start + k - 1L
    
    ptr_start <- indptr_all[cell_idx] + 1L
    ptr_end <- indptr_all[cell_idx + 1L]
    
    if (ptr_end < ptr_start) next
    
    feat <- as.integer(indices_ds[ptr_start:ptr_end]) + 1L
    vals <- data_ds[ptr_start:ptr_end]
    
    g_mask <- gex_remap[feat] > 0L
    if (any(g_mask)) {
      gex_rows[[length(gex_rows) + 1L]] <- gex_remap[feat[g_mask]]
      gex_cols[[length(gex_cols) + 1L]] <- rep(new_col, sum(g_mask))
      gex_vals[[length(gex_vals) + 1L]] <- as.double(vals[g_mask])
    }
    
    c_mask <- crispr_remap[feat] > 0L
    if (any(c_mask)) {
      crispr_rows[[length(crispr_rows) + 1L]] <- crispr_remap[feat[c_mask]]
      crispr_cols[[length(crispr_cols) + 1L]] <- rep(new_col, sum(c_mask))
      crispr_vals[[length(crispr_vals) + 1L]] <- as.double(vals[c_mask])
    }
  }
  
  if (b %% 10 == 0 || b == n_batches) {
    cat(paste("  Batch", b, "/", n_batches, "\n"))
  }
}
h5$close_all()

cat("  Assembling GEX...\n")
gex_mat <- sparseMatrix(
  i = unlist(gex_rows), j = unlist(gex_cols), x = unlist(gex_vals),
  dims = c(length(gex_idx), N_CELLS),
  dimnames = list(feature_names[gex_idx], barcodes)
)
rm(gex_rows, gex_cols, gex_vals); gc()

cat("  Assembling CRISPR...\n")
crispr_mat <- sparseMatrix(
  i = unlist(crispr_rows), j = unlist(crispr_cols), x = unlist(crispr_vals),
  dims = c(length(crispr_idx), N_CELLS),
  dimnames = list(feature_names[crispr_idx], barcodes)
)
rm(crispr_rows, crispr_cols, crispr_vals); gc()

build_time <- round((proc.time() - t0)[3], 1)
cat(paste("  GEX:", nrow(gex_mat), "x", ncol(gex_mat), "| nnz:", length(gex_mat@x), "\n"))
cat(paste("  CRISPR:", nrow(crispr_mat), "x", ncol(crispr_mat), "| nnz:", length(crispr_mat@x), "\n"))
cat(paste("  Build time:", build_time, "s\n"))

# --- gRNA mapping ---
cat("\n[3/7] gRNA-target mapping...\n")
feat_ref <- read.csv(feat_ref_path)
cr <- feat_ref[feat_ref$feature_type == "CRISPR Guide Capture", ]
grna_df <- data.frame(
  grna_id = cr$name,
  grna_target = ifelse(cr$target_gene_name == "Non-Targeting", "non-targeting", cr$target_gene_name),
  stringsAsFactors = FALSE
)
grna_df <- grna_df[!grna_df$grna_target %in% c("Ignore", "unknown"), ]
cat(paste("  Targeting:", sum(grna_df$grna_target != "non-targeting"),
          "| NT:", sum(grna_df$grna_target == "non-targeting"), "\n"))

# --- Import ---
cat("\n[4/7] Importing into SCEPTRE...\n")
t0 <- proc.time()
sceptre_object <- import_data(
  response_matrix = gex_mat, grna_matrix = crispr_mat,
  grna_target_data_frame = grna_df, moi = "high",
  response_names = rownames(gex_mat)
)
cat(paste("  Time:", round((proc.time() - t0)[3], 1), "s\n"))
rm(gex_mat, crispr_mat); gc()

# --- Parameters ---
cat("\n[5/7] Setting parameters...\n")
targ <- grna_df[grna_df$grna_target != "non-targeting", ]
in_resp <- unique(targ$grna_target[targ$grna_target %in% feature_names[gex_idx]])
disc_pairs <- data.frame(grna_target = in_resp, response_id = in_resp, stringsAsFactors = FALSE)
cat(paste("  Discovery pairs:", nrow(disc_pairs), "\n"))
sceptre_object <- set_analysis_parameters(
  sceptre_object, discovery_pairs = disc_pairs,
  side = "both", resampling_mechanism = "permutations"
)

# --- Assign gRNAs ---
cat("\n[6/7] Assigning gRNAs...\n")
t0 <- proc.time()
sceptre_object <- assign_grnas(sceptre_object, method = "thresholding", threshold = 3)
cat(paste("  Time:", round((proc.time() - t0)[3], 1), "s\n"))

# --- Calibration ---
cat("\n[7a] Calibration...\n")
t0 <- proc.time()
sceptre_object <- run_calibration_check(sceptre_object, n_calibration_pairs = 1000)
cat(paste("  Time:", round((proc.time() - t0)[3], 1), "s\n"))
cal <- get_result(sceptre_object, analysis = "run_calibration_check")
write.csv(cal, file.path(out_dir, "calibration_results.csv"), row.names = FALSE)
cat(paste("  Pairs:", nrow(cal), "| Sig:", sum(cal$p_value < 0.05, na.rm=TRUE), "\n"))

# --- Discovery ---
cat("\n[7b] Discovery...\n")
t0 <- proc.time()
sceptre_object <- run_discovery_analysis(sceptre_object)
cat(paste("  Time:", round((proc.time() - t0)[3], 1), "s\n"))
disc <- get_result(sceptre_object, analysis = "run_discovery_analysis")
write.csv(disc, file.path(out_dir, "discovery_results.csv"), row.names = FALSE)

n_sig <- sum(disc$p_value < 0.05, na.rm=TRUE)
n_bonf <- sum(disc$p_value < 0.05/nrow(disc), na.rm=TRUE)

cat(paste("\n=== Results (500k cells) ===\n"))
cat(paste("Pairs:", nrow(disc), "| Sig:", n_sig, "| Bonferroni:", n_bonf, "\n"))
cat("\nTop 30:\n")
print(head(disc[order(disc$p_value), c("grna_target", "response_id", "p_value", "log_2_fold_change")], 30))

saveRDS(sceptre_object, file.path(out_dir, "sceptre_object.rds"))
cat(paste("\nDone:", Sys.time(), "\n"))
