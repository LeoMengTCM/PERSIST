# R/persist/core.R — Stage A of PERSIST
#
# Pipeline:
#   1. compute pseudo-bulk disease signatures per cell state (vs ref reference)
#   2. compute single-cell × compound Spearman connectivity
#   3. compute state × compound reversal (discordance) score
#   4. patient-level weighted first-line ranking
#
# Equations correspond to Methods sections 2.2 (Stage A).

suppressPackageStartupMessages({
  library(Matrix)
})

# --- A.1 Disease signatures per state ----------------------------------------

#' Compute pseudo-bulk disease signature per cell state.
#'
#' @param expr        gene × cell matrix, normalized (log-CP10K or log-TPM)
#' @param state       per-cell state label (factor or character, length ncol(expr))
#' @param ref_cells   logical vector or indices of TME / non-malignant reference cells
#' @return list(D = state × gene matrix, ref_mean = numeric vector)
compute_disease_signatures <- function(expr, state, ref_cells) {
  stopifnot(ncol(expr) == length(state))
  if (is.logical(ref_cells)) ref_cells <- which(ref_cells)
  if (length(ref_cells) < 10)
    warning("Very few reference cells: ", length(ref_cells))

  ref_mean <- Matrix::rowMeans(expr[, ref_cells, drop = FALSE], na.rm = TRUE)

  uniq_states <- sort(unique(as.character(state[!state %in% c("ref", NA)])))
  D <- matrix(NA_real_, nrow = length(uniq_states), ncol = nrow(expr),
              dimnames = list(uniq_states, rownames(expr)))
  for (k in uniq_states) {
    cells_k <- which(state == k)
    if (length(cells_k) < 5) next
    state_mean <- Matrix::rowMeans(expr[, cells_k, drop = FALSE], na.rm = TRUE)
    D[k, ] <- state_mean - ref_mean
  }
  list(D = D, ref_mean = ref_mean,
       state_sizes = table(state, useNA = "ifany"))
}

# --- A.2 Single-cell × compound connectivity ---------------------------------

#' Spearman correlation between every cell and every compound TCS.
#'
#' Memory-efficient implementation: we rank each cell's expression once, rank
#' each TCS row once, then compute Pearson on the ranks (= Spearman).
#'
#' @param expr_l1000  gene × cell, restricted to L1000 landmarks (961 genes)
#' @param tcs         compound × gene (1679 × 961, rownames = compound)
#' @param chunk       compounds per chunk (memory control); default 200
#' @return cell × compound numeric matrix of Spearman ρ
compute_connectivity <- function(expr_l1000, tcs, chunk = 200) {
  # restrict to genes present in both
  common <- intersect(rownames(expr_l1000), colnames(tcs))
  if (length(common) < 100)
    stop("Too few overlapping L1000 genes: ", length(common))
  E <- expr_l1000[common, , drop = FALSE]              # |G_hit| x N
  T_mat <- t(tcs[, common, drop = FALSE])              # |G_hit| x |P|, transpose so rows = genes

  # rank within columns (cells / compounds)
  rank_cols <- function(M) apply(M, 2, function(v) {
    if (all(is.na(v))) rep(NA_real_, length(v))
    else rank(v, ties.method = "average", na.last = "keep")
  })

  Er <- rank_cols(E)           # genes x cells (ranks)
  Tr <- rank_cols(T_mat)       # genes x compounds (ranks)

  # Pearson on ranks
  # center each column
  center <- function(M) {
    mu <- colMeans(M, na.rm = TRUE)
    sweep(M, 2, mu, "-")
  }
  Ec <- center(Er)
  Tc <- center(Tr)
  # sd per column
  sdv <- function(M) apply(M, 2, function(v) {
    n <- sum(!is.na(v))
    if (n < 2) NA_real_ else sqrt(sum(v^2, na.rm = TRUE) / (n - 1))
  })
  E_sd <- sdv(Ec)
  T_sd <- sdv(Tc)

  N <- ncol(Ec); P <- ncol(Tc)
  out <- matrix(NA_real_, nrow = N, ncol = P,
                dimnames = list(colnames(expr_l1000), rownames(tcs)))
  # chunked matmul
  for (j in seq(1, P, by = chunk)) {
    je <- min(j + chunk - 1, P)
    Tk <- Tc[, j:je, drop = FALSE]
    Tk_sd <- T_sd[j:je]
    # cov = (Ec^T %*% Tk) / (n-1)
    n_valid <- nrow(Ec) - 1  # assume few NA after intersect
    crossprod_chunk <- t(Ec) %*% Tk / n_valid
    # correlation = cov / (sd_e * sd_t)
    denom <- outer(E_sd, Tk_sd)
    out[, j:je] <- crossprod_chunk / denom
  }
  out  # N cells × P compounds
}

# --- A.3 State × compound reversal score -------------------------------------

#' Stage-A reversal: negative Spearman between disease signature and TCS.
#'
#' @param D  state × gene matrix (output of compute_disease_signatures)
#' @param tcs compound × gene matrix
#' @return state × compound matrix of reversal scores (high = good reversal)
compute_state_reversal <- function(D, tcs) {
  common <- intersect(colnames(D), colnames(tcs))
  D_mat <- D[, common, drop = FALSE]
  T_mat <- tcs[, common, drop = FALSE]

  # rank each row
  rank_rows <- function(M) t(apply(M, 1, rank, ties.method = "average", na.last = "keep"))
  Dr <- rank_rows(D_mat)
  Tr <- rank_rows(T_mat)

  # center and scale
  Dc <- Dr - rowMeans(Dr, na.rm = TRUE)
  Tc <- Tr - rowMeans(Tr, na.rm = TRUE)

  n <- ncol(Dc)
  D_sd <- apply(Dc, 1, function(v) sqrt(sum(v^2, na.rm = TRUE) / (n - 1)))
  T_sd <- apply(Tc, 1, function(v) sqrt(sum(v^2, na.rm = TRUE) / (n - 1)))

  # correlation = (Dc %*% t(Tc)) / ((n-1) * D_sd %o% T_sd)
  cov_mat <- Dc %*% t(Tc) / (n - 1)
  denom <- outer(D_sd, T_sd)
  rho <- cov_mat / denom
  -rho   # reversal = negative correlation
}

# --- A.4 Patient-level first-line ranking ------------------------------------

#' Aggregate state × compound reversal into patient-level ranking by state weights.
rank_first_line <- function(state_reversal, state_weights) {
  # drop states with all-NA reversal (e.g. clusters with too few cells in compute_disease_signatures)
  valid <- which(apply(state_reversal, 1, function(v) !all(is.na(v))))
  if (length(valid) == 0) stop("state_reversal is all NA")
  state_reversal <- state_reversal[valid, , drop = FALSE]
  w <- state_weights[rownames(state_reversal)]
  if (any(is.na(w))) {
    warning("state_weights missing for: ",
            paste(rownames(state_reversal)[is.na(w)], collapse=","),
            " — dropping")
    keep <- !is.na(w)
    state_reversal <- state_reversal[keep, , drop = FALSE]
    w <- w[keep]
  }
  w <- w / sum(w)
  drop(w %*% state_reversal)   # length P
}
