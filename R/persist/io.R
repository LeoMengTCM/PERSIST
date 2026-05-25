# R/persist/io.R — Loaders for Maynard 2020 / Kim 2020 / LINCS L1000
#
# Bypass Seurat v3↔v5 validators by accessing slots directly. We never call
# UpdateSeuratObject (it fails on Maynard's old object). Everything goes through
# slot() to get the raw count/normalized matrices + meta.data, then we build
# minimal data.frames / sparse matrices for downstream analysis.

suppressPackageStartupMessages({
  library(SeuratObject)   # for slot() generics and dgCMatrix S4
  library(Matrix)
  library(scFOCAL)
})

# --- Maynard 2020 NI04 (tumor cells only) ------------------------------------

load_maynard_tumor <- function(
  path = ".pipeline/data/external/maynard2020/objects/NI04_tumor_seurat_object.RData"
) {
  if (!file.exists(path)) stop("Maynard NI04 not found: ", path)
  env <- new.env(); load(path, envir = env)
  obj_name <- ls(env)[1]
  obj <- get(obj_name, envir = env)

  rna <- slot(obj, "assays")$RNA
  counts <- slot(rna, "counts")          # 26485 x 3754, dgCMatrix
  data_norm <- slot(rna, "data")         # log-TPM (Smart-seq2 normalization)
  md <- slot(obj, "meta.data")

  list(
    counts = counts,
    data = data_norm,
    meta = md,
    source = "Maynard 2020 NI04 tumor cells",
    n_cells = ncol(counts),
    n_genes = nrow(counts)
  )
}

# --- Maynard 2020 IM06 (all cells incl. TME) ---------------------------------

load_maynard_all <- function(
  path = ".pipeline/data/external/maynard2020/objects/IM06_ALL_cells_Immune_AND_nonImmune_annotations-004.RData"
) {
  if (!file.exists(path)) stop("Maynard IM06 not found: ", path)
  env <- new.env(); load(path, envir = env)
  obj_name <- ls(env)[1]
  obj <- get(obj_name, envir = env)

  rna <- slot(obj, "assays")$RNA
  counts <- slot(rna, "counts")          # 26485 x 23261
  data_norm <- slot(rna, "data")
  md <- slot(obj, "meta.data")

  list(
    counts = counts,
    data = data_norm,
    meta = md,
    source = "Maynard 2020 IM06 all cells (23,261)",
    n_cells = ncol(counts),
    n_genes = nrow(counts)
  )
}

# --- Kim 2020 (10x Chromium) -------------------------------------------------

load_kim2020 <- function(
  matrix_path = ".pipeline/data/external/kim2020-GSE131907/GSE131907_Lung_Cancer_raw_UMI_matrix.rds",
  matrix_path_gz = ".pipeline/data/external/kim2020-GSE131907/GSE131907_Lung_Cancer_raw_UMI_matrix.rds.gz",
  annot_path  = ".pipeline/data/external/kim2020-GSE131907/GSE131907_Lung_Cancer_cell_annotation.txt.gz"
) {
  # NCBI ships this RDS as DOUBLE-gzipped (.rds.gz is gzip(rds_with_internal_gzip)).
  # We use the decompressed-once file if present (24 GB), else decompress now.
  if (!file.exists(matrix_path)) {
    if (!file.exists(matrix_path_gz)) stop("Kim 2020 UMI matrix not found.")
    message("Decompressing Kim 2020 UMI matrix (.rds.gz → .rds, ~24 GB)...")
    system(sprintf("gunzip -c %s > %s", shQuote(matrix_path_gz), shQuote(matrix_path)))
  }
  counts <- readRDS(matrix_path)
  annot <- read.delim(gzfile(annot_path), stringsAsFactors = FALSE)
  # match cell order
  cells <- intersect(colnames(counts), annot$Index)
  counts <- counts[, cells]
  annot <- annot[match(cells, annot$Index), ]
  rownames(annot) <- cells

  # log-normalize (10x is raw UMI)
  lib_size <- Matrix::colSums(counts)
  data_norm <- log1p(t(t(counts) / lib_size * 1e4))   # log-CP10K

  list(
    counts = counts,
    data = data_norm,
    meta = annot,
    source = "Kim 2020 GSE131907",
    n_cells = ncol(counts),
    n_genes = nrow(counts)
  )
}

# --- LINCS L1000 TCS (from scFOCAL bundle) -----------------------------------

load_lincs_tcs <- function() {
  # LINCS.ResponseSigs is 1679 compounds x 961 genes (first column = compound name)
  df <- LINCS.ResponseSigs
  compound_ids <- df$Genes                # the first column is misnamed: it's compounds
  gene_cols <- setdiff(colnames(df), "Genes")
  tcs <- as.matrix(df[, gene_cols])
  storage.mode(tcs) <- "integer"
  rownames(tcs) <- compound_ids
  colnames(tcs) <- gene_cols
  list(
    tcs = tcs,                            # 1679 x 961 integer matrix
    compounds = L1000_compounds,          # canonical compound list (length 1679)
    genes = L1000_genes,                  # canonical 961 landmark genes
    n_compounds = nrow(tcs),
    n_genes = ncol(tcs)
  )
}

# --- helper: intersect expression with L1000 landmark genes ------------------

intersect_to_l1000 <- function(expr_mat, l1000_genes) {
  # expr_mat: genes × cells
  hit <- intersect(rownames(expr_mat), l1000_genes)
  miss <- setdiff(l1000_genes, hit)
  message(sprintf("L1000 gene overlap: %d / %d landmark genes (missing %d)",
                  length(hit), length(l1000_genes), length(miss)))
  # build an expression matrix aligned to l1000_genes order; fill missing with NA
  out <- matrix(NA_real_,
                nrow = length(l1000_genes),
                ncol = ncol(expr_mat),
                dimnames = list(l1000_genes, colnames(expr_mat)))
  out[hit, ] <- as.matrix(expr_mat[hit, , drop = FALSE])
  list(expr = out, hit_genes = hit, missing_genes = miss)
}
