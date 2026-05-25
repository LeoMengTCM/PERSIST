# R/persist/residual.R — Stage B (in silico perturbation) + Stage C (residual reversal)
#
# Equations correspond to Methods sections 2.3-2.4 (Stages B and C).

# --- B.1 Sensitivity cutoff (global across p1 candidates) --------------------

#' Determine sensitivity (= cell is "killed" by drug p1) using a connectivity cutoff.
#'
#' Low connectivity to a compound's TCS means the compound's transcriptional
#' response is OPPOSITE to the cell's current state → cell is predicted sensitive.
#'
#' Cutoff semantics (PRIMARY: pass `cutoff` from score_combinations):
#'   A single threshold is computed once over the joint distribution of
#'   connectivities across ALL candidate p1 compounds, then reused for every p1.
#'   Different p1 columns have different conn distributions, so different p1
#'   leave residuals of DIFFERENT size and DIFFERENT state composition. This
#'   replaces the earlier per-state quantile which forced every p1 to leave
#'   ~(1-tau_q) of cells with identical composition (Stage B bug, T1.1).
#'
#' Fallback (cutoff = NULL): per-p1 within-vector quantile — still produces a
#'   fixed (1-tau_q) residual size for that p1 but at least responds to that
#'   p1's own distribution. Kept for unit-testing only.
#'
#' @param conn_p1  numeric vector length N: connectivity of each cell to p1
#' @param state    per-cell state label (kept for API stability; unused here)
#' @param tau_q    quantile used only when cutoff = NULL
#' @param cutoff   precomputed scalar threshold (preferred path)
#' @return logical length N: TRUE = sensitive (killed)
mark_sensitive <- function(conn_p1, state, tau_q = 0.25, cutoff = NULL) {
  stopifnot(length(conn_p1) == length(state))
  if (is.null(cutoff)) {
    cutoff <- quantile(conn_p1, probs = tau_q, na.rm = TRUE)
  }
  conn_p1 <= cutoff
}

# --- B.2/3 Residual cell set --------------------------------------------------

#' Compute residual cell indices, state composition, and size guards.
compute_residual <- function(sens, state, n_min = 200) {
  res_idx <- which(!sens)
  if (length(res_idx) < n_min) {
    return(list(skip = TRUE, n_res = length(res_idx),
                reason = sprintf("Cres has %d < n_min=%d cells",
                                 length(res_idx), n_min)))
  }
  res_state <- state[res_idx]
  comp <- prop.table(table(res_state))
  list(skip = FALSE,
       res_idx = res_idx,
       n_res = length(res_idx),
       state_composition = comp)
}

# --- C.1 Residual disease signature -------------------------------------------

compute_residual_signature <- function(expr, res_idx, ref_mean) {
  res_mean <- Matrix::rowMeans(expr[, res_idx, drop = FALSE], na.rm = TRUE)
  res_mean - ref_mean
}

# --- C.2 Second-drug reversal --------------------------------------------------

#' Spearman-based reversal of every candidate p2 against the residual signature.
score_residual_reversal <- function(D_res, tcs) {
  common <- intersect(names(D_res), colnames(tcs))
  d <- D_res[common]
  T_mat <- tcs[, common, drop = FALSE]

  d_rank <- rank(d, ties.method = "average", na.last = "keep")
  T_rank <- t(apply(T_mat, 1, rank, ties.method = "average", na.last = "keep"))

  d_center <- d_rank - mean(d_rank, na.rm = TRUE)
  T_center <- T_rank - rowMeans(T_rank, na.rm = TRUE)

  n <- length(d_center)
  d_sd <- sqrt(sum(d_center^2, na.rm = TRUE) / (n - 1))
  T_sd <- apply(T_center, 1, function(v) sqrt(sum(v^2, na.rm = TRUE) / (n - 1)))

  cov_v <- as.numeric(T_center %*% d_center / (n - 1))
  rho <- cov_v / (d_sd * T_sd)
  setNames(-rho, rownames(tcs))   # high = good residual reversal
}

# --- C.3 Mechanism redundancy filter -----------------------------------------

#' Cosine similarity between two TCS vectors (compounds).
tcs_cosine <- function(tcs, p1, p2) {
  v1 <- tcs[p1, ]; v2 <- tcs[p2, ]
  sum(v1 * v2) / (sqrt(sum(v1 * v1)) * sqrt(sum(v2 * v2)) + 1e-12)
}

# --- C.5 Top-K combinations ---------------------------------------------------

#' Score and rank combinations (p1, p2).
#'
#' @param expr_l1000  gene × cell L1000-aligned expression
#' @param conn        cell × compound connectivity (output of compute_connectivity)
#' @param state       per-cell state vector
#' @param ref_mean    reference mean vector over L1000 genes
#' @param tcs         compound × gene TCS matrix
#' @param p1_list     character vector of first-line candidate compounds
#' @param r_patient   named numeric: first-line patient-level reversal score per compound
#' @param alpha,beta,gamma  score weights
#' @param tau_q,n_min,theta_redund hyperparameters
score_combinations <- function(expr_l1000, conn, state, ref_mean, tcs,
                               p1_list, r_patient,
                               alpha = 1, beta = 1, gamma = 0.5,
                               tau_q = 0.25, n_min = 200, theta_redund = 0.30) {
  # Global sensitivity cutoff over the joint conn distribution of all p1
  # candidates we will actually score. Computing it once and reusing across
  # p1 is what gives DIFFERENT p1 DIFFERENT residual size / composition
  # (fixes the per-state quantile bug, T1.1).
  p1_in_conn <- intersect(p1_list, colnames(conn))
  if (length(p1_in_conn) == 0)
    stop("None of p1_list found in conn columns")
  conn_pool <- as.numeric(conn[, p1_in_conn, drop = FALSE])
  global_cutoff <- quantile(conn_pool, probs = tau_q, na.rm = TRUE)
  message(sprintf("  [score_combinations] global sensitivity cutoff (tau_q=%.2f over %d p1 candidates): %.4f",
                  tau_q, length(p1_in_conn), global_cutoff))

  combos <- list()
  empty_row <- function(p1, p2 = NA_character_, score = NA_real_, status = "ok",
                       r_patient_p1 = NA_real_, r_residual_p2 = NA_real_,
                       redundancy = NA_real_, n_residual = NA_integer_,
                       residual_top_state = NA_character_) {
    data.frame(
      p1 = p1, p2 = p2,
      r_patient_p1 = r_patient_p1,
      r_residual_p2 = r_residual_p2,
      redundancy = redundancy,
      n_residual = n_residual,
      residual_top_state = residual_top_state,
      score = score,
      status = status,
      stringsAsFactors = FALSE
    )
  }
  for (p1 in p1_list) {
    if (!(p1 %in% colnames(conn))) next
    sens <- mark_sensitive(conn[, p1], state, tau_q = tau_q,
                           cutoff = global_cutoff)
    res <- compute_residual(sens, state, n_min = n_min)
    if (isTRUE(res$skip)) {
      combos[[length(combos) + 1]] <- empty_row(p1, status = res$reason)
      next
    }
    D_res <- compute_residual_signature(expr_l1000, res$res_idx, ref_mean)
    R_res <- score_residual_reversal(D_res, tcs)

    for (p2 in rownames(tcs)) {
      if (p2 == p1) next
      red <- tcs_cosine(tcs, p1, p2)
      if (red >= theta_redund) next
      score <- alpha * r_patient[p1] + beta * R_res[p2] - gamma * red
      combos[[length(combos) + 1]] <- empty_row(
        p1 = p1, p2 = p2,
        r_patient_p1 = unname(r_patient[p1]),
        r_residual_p2 = unname(R_res[p2]),
        redundancy = red,
        n_residual = res$n_res,
        residual_top_state = names(sort(res$state_composition, decreasing = TRUE))[1],
        score = score,
        status = "ok"
      )
    }
  }
  df <- do.call(rbind, combos)
  df <- df[order(-df$score, na.last = TRUE), ]
  rownames(df) <- NULL
  df
}
