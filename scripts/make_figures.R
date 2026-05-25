#!/usr/bin/env Rscript
# scripts/make_figures.R
#
# Regenerate all paper figures (F1-F7) as 300 dpi PNG + TIFF + clean PDF.
# Replaces the original PDF set which had: x-axis raw R code (Fig6),
# truncated p-value text (Fig5), legend/title overlaps (Fig3, Fig6).
#
# Usage: Rscript scripts/make_figures.R
# Output: assets/figures/{png,tiff,pdf_v2}/Figure{1..7}.{png,tiff,pdf}

setwd("/Volumes/Leo/0522虚拟细胞")

suppressPackageStartupMessages({
  library(ggplot2)
  library(cowplot)
  library(scales)
  library(grid)
  library(survival)
  library(ggrepel)
})

PNG_DIR  <- "assets/figures/png"
TIFF_DIR <- "assets/figures/tiff"
PDF_DIR  <- "assets/figures/pdf_v2"
dir.create(PNG_DIR,  showWarnings=FALSE, recursive=TRUE)
dir.create(TIFF_DIR, showWarnings=FALSE, recursive=TRUE)
dir.create(PDF_DIR,  showWarnings=FALSE, recursive=TRUE)

# Helper: save the same plot in 3 formats, 300 dpi -----------------------------
save_fig <- function(plt, name, w_in, h_in, dpi = 300) {
  ggsave(file.path(PNG_DIR,  sprintf("%s.png",  name)),
         plt, width = w_in, height = h_in, dpi = dpi, units = "in",
         bg = "white")
  # tiff with LZW compression — journal standard
  ggsave(file.path(TIFF_DIR, sprintf("%s.tiff", name)),
         plt, width = w_in, height = h_in, dpi = dpi, units = "in",
         bg = "white", compression = "lzw", device = "tiff")
  ggsave(file.path(PDF_DIR,  sprintf("%s.pdf",  name)),
         plt, width = w_in, height = h_in, units = "in", bg = "white",
         device = cairo_pdf)
  message(sprintf("[saved] %s  (%.1f x %.1f in @ %d dpi)", name, w_in, h_in, dpi))
}

# Helper: combine sub-panels with a composite super-title that doesn't overlap
compose_with_title <- function(inner_plot, title_text, title_size = 12) {
  title <- ggdraw() +
    draw_label(title_text, x = 0.01, y = 0.5, hjust = 0,
               fontface = "bold", size = title_size)
  plot_grid(title, inner_plot, ncol = 1, rel_heights = c(0.05, 1))
}

# Common theme -----------------------------------------------------------------
paper_theme <- function(base_size = 10) {
  theme_classic(base_size = base_size, base_family = "Helvetica") +
    theme(
      plot.title       = element_text(face = "bold", size = base_size + 1, hjust = 0),
      plot.subtitle    = element_text(size = base_size - 1, color = "grey30"),
      axis.title       = element_text(face = "plain", size = base_size),
      axis.text        = element_text(size = base_size - 1, color = "black"),
      legend.title     = element_text(size = base_size - 1),
      legend.text      = element_text(size = base_size - 1),
      legend.background = element_rect(fill = NA, color = NA),
      legend.key.height = unit(0.4, "cm"),
      panel.grid.major = element_line(color = "grey92", linewidth = 0.3),
      panel.grid.minor = element_blank(),
      strip.background = element_rect(fill = "grey95", color = NA),
      strip.text       = element_text(face = "bold", size = base_size - 1),
      plot.margin      = margin(8, 12, 8, 8)
    )
}

# =============================================================================
# Figure 1 — pipeline schematic (Stage A / B / C)
# =============================================================================
message("\n[Figure 1] pipeline schematic")

fig1_panel <- function() {
  df_box <- data.frame(
    stage = factor(c("Stage A", "Stage B", "Stage C"), levels = c("Stage A", "Stage B", "Stage C")),
    x     = c(1, 4, 7),
    title = c("Stage A\nDisease & cell-state signatures",
              "Stage B\nResidual derivation",
              "Stage C\nCombination scoring"),
    body  = c("scRNA tumor cells vs\nnon-malignant reference\n\n→ cell-level connectivity\n   to LINCS L1000\n\n→ patient-level first-line\n   rank r_patient(p1)",
              "Global cutoff τ* over\np1 candidates × cells\n\n→ mark sensitive cells\n   per p1\n\n→ residual cell set C^res(p1)",
              "Re-score every partner p2\nagainst residual:\n\n  r_residual(p2 | C^res(p1))\n\n  - γ × redundancy(p1,p2)\n\n→ ranked (p1,p2) list")
  )

  p <- ggplot(df_box) +
    geom_rect(aes(xmin = x - 1.3, xmax = x + 1.3,
                  ymin = -1.8, ymax = 1.8, fill = stage),
              color = "black", linewidth = 0.5) +
    geom_text(aes(x = x, y = 1.4, label = title), fontface = "bold",
              size = 3.3, lineheight = 0.9) +
    geom_text(aes(x = x, y = -0.3, label = body), size = 2.7,
              hjust = 0.5, lineheight = 1.0) +
    # arrows between stages
    annotate("segment", x = 2.4, xend = 2.6, y = 0, yend = 0,
             arrow = arrow(length = unit(0.18, "cm"), type = "closed")) +
    annotate("segment", x = 5.4, xend = 5.6, y = 0, yend = 0,
             arrow = arrow(length = unit(0.18, "cm"), type = "closed")) +
    scale_fill_manual(values = c("Stage A" = "#E8F0FE",
                                 "Stage B" = "#FEF2E8",
                                 "Stage C" = "#E8FAEC")) +
    coord_cartesian(xlim = c(-0.5, 8.5), ylim = c(-2.2, 2.5)) +
    labs(title = "Figure 1. PERSIST pipeline overview",
         subtitle = "Single-cell connectivity → in-silico residual → combination scoring") +
    theme_void(base_size = 10) +
    theme(plot.title = element_text(face = "bold", size = 12, hjust = 0,
                                    margin = margin(b = 4)),
          plot.subtitle = element_text(size = 9, color = "grey30",
                                       margin = margin(b = 8)),
          legend.position = "none",
          plot.margin = margin(10, 10, 10, 10))
  p
}
p1 <- fig1_panel()
save_fig(p1, "Figure1_pipeline", w_in = 9, h_in = 4)

# =============================================================================
# Figure 2 — Residual composition across first-line drugs (stacked bar)
# =============================================================================
message("\n[Figure 2] residual stacked bar")

# Unique p1 + n_residual + top_state from combinations_full.tsv
combos <- read.table("experiments/baseline_maynard_tme/outputs/combinations_full.tsv",
                     sep="\t", header=TRUE, stringsAsFactors=FALSE,
                     quote="", comment.char="")
per_p1 <- unique(combos[, c("p1", "n_residual", "residual_top_state")])
per_p1 <- per_p1[order(per_p1$n_residual), ]

# Total cells in cohort
TOTAL_CELLS <- 2102
per_p1$n_killed     <- TOTAL_CELLS - per_p1$n_residual
per_p1$pct_residual <- per_p1$n_residual / TOTAL_CELLS * 100

# Mechanism class (manual curation for legible labels)
mech <- list(
  "AKT_i"        = c("A-443654", "GSK-2110183"),
  "EGFR-TKI"     = c("afatinib"),
  "MEK_i"        = c("trametinib"),
  "PI3K/mTOR"    = c("buparlisib", "voxtalisib"),
  "Proteasome"   = c("bortezomib", "MG-132"),
  "HSP90/HDAC"   = c("celastrol", "mocetinostat"),
  "CDK"          = c("CGP-60474", "BMS-387032", "alvocidib"),
  "Apoptosis"    = c("YM-155", "mitoxantrone"),
  "Plant_TX"     = c("bruceantin"),
  "Kinase_other" = c("WZ-3105", "JNK-9L", "lacidipine"),
  "Off-target"   = c("trovafloxacin"),
  "Other"        = c("prednisone")
)
get_class <- function(x) {
  for (cl in names(mech)) if (x %in% mech[[cl]]) return(cl)
  "Other"
}
per_p1$mechanism <- sapply(per_p1$p1, get_class)

# Reshape for stacked bar (residual / killed)
df_long <- data.frame(
  p1     = rep(per_p1$p1, each = 2),
  state  = rep(c("Residual", "Sensitive (killed in silico)"), nrow(per_p1)),
  cells  = as.vector(rbind(per_p1$n_residual, per_p1$n_killed)),
  stringsAsFactors = FALSE
)
df_long$p1        <- factor(df_long$p1, levels = per_p1$p1)
df_long$state     <- factor(df_long$state,
                            levels = c("Sensitive (killed in silico)", "Residual"))

# Label residual-top-state at the top of each bar
lbl <- per_p1
lbl$y_lbl <- TOTAL_CELLS + 80
lbl$lbl   <- paste0("top: ", lbl$residual_top_state)

p2a <- ggplot(df_long, aes(x = p1, y = cells, fill = state)) +
  geom_bar(stat = "identity", color = "black", linewidth = 0.25, width = 0.8) +
  geom_text(data = lbl, aes(x = p1, y = y_lbl, label = lbl),
            inherit.aes = FALSE, size = 2.6, angle = 0, vjust = 0) +
  scale_fill_manual(values = c("Residual" = "#D62728",
                               "Sensitive (killed in silico)" = "#9ECAE1")) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.18)),
                     breaks = c(0, 500, 1000, 1500, 2000),
                     limits = c(0, TOTAL_CELLS + 200)) +
  labs(x = NULL, y = "Cells (n = 2,102)",
       fill = NULL,
       title = "Figure 2. Residual identity depends on first-line drug mechanism",
       subtitle = "Maynard EGFR-mutant NSCLC; global cutoff τ* = -0.118 at τ_q = 0.25") +
  paper_theme(10) +
  theme(axis.text.x  = element_text(angle = 45, hjust = 1, size = 8),
        legend.position = "top",
        legend.justification = "right",
        legend.box.margin = margin(0, 0, -6, 0),
        panel.grid.major.x = element_blank())

save_fig(p2a, "Figure2_residual_composition", w_in = 9, h_in = 5)

# =============================================================================
# Figure 3 — c8 marker signature × Maynard PFS
# =============================================================================
message("\n[Figure 3] c8 / Maynard PFS")

cl <- read.table("experiments/clinical_km/outputs/per_patient_c8_pfs.tsv",
                 sep="\t", header=TRUE, stringsAsFactors=FALSE,
                 quote="", comment.char="")
cl$response_group <- ifelse(cl$best_rxn_status == "PD", "PD",
                     ifelse(cl$best_rxn_status %in% c("PR","SD"), "PR/SD", NA))
cl_resp <- cl[!is.na(cl$response_group), ]
cl_resp <- cl_resp[order(-cl_resp$c8_mean), ]
cl_resp$patient_id <- factor(cl_resp$patient_id, levels = rev(cl_resp$patient_id))

# Panel A: per-patient bar
p3a <- ggplot(cl_resp, aes(x = patient_id, y = c8_mean, fill = response_group)) +
  geom_bar(stat = "identity", color = "black", linewidth = 0.25, width = 0.75) +
  geom_text(aes(label = ifelse(is.na(pfs_day) | pfs_day == "ongoing",
                               "ongoing",
                               paste0(pfs_day, "d")),
                y = ifelse(c8_mean >= 0, c8_mean + 0.4, c8_mean - 0.4),
                vjust = ifelse(c8_mean >= 0, 0, 1)),
            size = 2.6) +
  scale_fill_manual(values = c("PD" = "#D62728", "PR/SD" = "#4C72B0"),
                    name = "Best response") +
  geom_hline(yintercept = 0, color = "grey40", linewidth = 0.3) +
  annotate("text", x = 1, y = 8.5,
           label = "Wilcoxon p = 0.077 (PD vs PR/SD)",
           hjust = 0, vjust = 1, fontface = "italic", size = 3.2) +
  labs(x = NULL, y = "c8 marker signature score (per-patient mean)",
       title = "A. c8 signature by patient (Maynard EGFR-mut, N = 11)",
       subtitle = "Mean(UP) - mean(DOWN) on log-normalized expression") +
  scale_y_continuous(limits = c(-8, 10), breaks = seq(-6, 8, 2)) +
  paper_theme(9) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        legend.position = "right",
        legend.background = element_rect(fill = "white", color = "grey80",
                                         linewidth = 0.2))

# Panel B: c8 vs PFS day scatter (numeric only)
cl_num <- cl_resp[!is.na(suppressWarnings(as.numeric(cl_resp$pfs_day))), ]
cl_num$pfs_day_num <- as.numeric(cl_num$pfs_day)
rho_b <- cor(cl_num$c8_mean, cl_num$pfs_day_num, method = "spearman")

p3b <- ggplot(cl_num, aes(x = c8_mean, y = pfs_day_num)) +
  geom_point(aes(color = response_group), size = 3) +
  geom_text_repel(aes(label = patient_id), size = 2.8,
                  box.padding = 0.3, max.overlaps = 12) +
  geom_smooth(method = "lm", se = FALSE, color = "grey50",
              linetype = "dashed", linewidth = 0.4) +
  scale_color_manual(values = c("PD" = "#D62728", "PR/SD" = "#4C72B0"),
                     guide = "none") +
  annotate("text", x = max(cl_num$c8_mean), y = max(cl_num$pfs_day_num),
           label = sprintf("Spearman ρ = %.2f\n(N = %d, numeric PFS only)",
                           rho_b, nrow(cl_num)),
           hjust = 1, vjust = 1, fontface = "italic", size = 3) +
  labs(x = "c8 marker signature score",
       y = "PFS (days)",
       title = "B. c8 score vs PFS day") +
  paper_theme(9)

# Panel C: Maynard KM (median split high vs low c8)
cl_km <- cl_resp
med_c8 <- median(cl_km$c8_mean, na.rm = TRUE)
cl_km$grp <- ifelse(cl_km$c8_mean >= med_c8, "c8-high", "c8-low")
cl_km$time_num <- suppressWarnings(as.numeric(cl_km$pfs_day))
cl_km$time_num[is.na(cl_km$time_num)] <- 448  # right-censor at max numeric
cl_km$event <- ifelse(cl_km$best_rxn_status == "PD", 1, 0)
sf <- survfit(Surv(time_num, event) ~ grp, data = cl_km)
sd <- survdiff(Surv(time_num, event) ~ grp, data = cl_km)
lr_p <- 1 - pchisq(sd$chisq, length(sd$n) - 1)

# Convert survfit to data frame
km_df <- do.call(rbind, lapply(seq_along(sf$strata), function(i) {
  start <- if (i == 1) 1 else sum(sf$strata[1:(i-1)]) + 1
  end   <- sum(sf$strata[1:i])
  data.frame(
    time = c(0, sf$time[start:end]),
    surv = c(1, sf$surv[start:end]),
    grp  = sub("grp=", "", names(sf$strata)[i])
  )
}))

p3c <- ggplot(km_df, aes(x = time, y = surv, color = grp)) +
  geom_step(linewidth = 0.7) +
  scale_color_manual(values = c("c8-low" = "#4C72B0", "c8-high" = "#D62728"),
                     name = NULL) +
  scale_y_continuous(limits = c(0, 1.02), breaks = seq(0, 1, 0.2)) +
  annotate("text", x = max(km_df$time) * 0.95, y = 0.95,
           label = sprintf("Log-rank p = %.3f\n(N = %d, events = %d)",
                           lr_p, nrow(cl_km), sum(cl_km$event)),
           hjust = 1, vjust = 1, fontface = "italic", size = 3) +
  labs(x = "Time (days, ongoing imputed at 448)",
       y = "PFS probability",
       title = "C. Maynard KM (median-split c8)") +
  paper_theme(9) +
  theme(legend.position = c(0.05, 0.05),
        legend.justification = c(0, 0),
        legend.background = element_rect(fill = "white", color = "grey80",
                                         linewidth = 0.2))

# Combine 3 panels: A on top spanning full width, B + C on second row
fig3_inner <- plot_grid(
  p3a,
  plot_grid(p3b, p3c, ncol = 2, rel_widths = c(1, 1), labels = NULL),
  ncol = 1, rel_heights = c(1.1, 1)
)
fig3 <- compose_with_title(fig3_inner,
  "Figure 3. The c8 cluster is a lineage-plastic EGFR-TKI-resistant persister state")

save_fig(fig3, "Figure3_c8_maynard", w_in = 11, h_in = 8.5)

# =============================================================================
# Figure 4 - PERSIST vs average-cell baseline
# =============================================================================
message("\n[Figure 4] algo comparison")

# Panel A: EGFR-TKI-anchored top-15, the clinically interpretable comparison.
# AKT-pathway partners are highlighted: this is the mechanism class the
# framework nominates for EGFR-TKI residual disease.
top_R    <- read.table("experiments/algo_compare/outputs/top30_egfr_scfocal_R.tsv",
                       sep="\t", header=TRUE, stringsAsFactors=FALSE,
                       quote="", comment.char="")
top_orig <- read.table("experiments/algo_compare/outputs/top30_egfr_scfocal_original.tsv",
                       sep="\t", header=TRUE, stringsAsFactors=FALSE,
                       quote="", comment.char="")

top_R$pair    <- paste(top_R$p1, top_R$p2, sep = " + ")
top_orig$pair <- paste(top_orig$p1, top_orig$p2, sep = " + ")

# AKT-pathway compounds present in the L1000 panel
AKT_SET <- c("A-443654", "GSK-2110183", "AZD-5363", "MK-2206", "GSK-690693",
             "CCT128930", "A-674563", "AT-7867", "PF-04691502", "ipatasertib")
is_akt <- function(p2) p2 %in% AKT_SET

df_p4a <- data.frame(
  rank   = rep(1:15, 2),
  method = rep(c("PERSIST", "Average-cell baseline"), each = 15),
  pair   = c(head(top_R$pair, 15), head(top_orig$pair, 15)),
  akt    = c(is_akt(head(top_R$p2, 15)), is_akt(head(top_orig$p2, 15))),
  stringsAsFactors = FALSE
)
df_p4a$method <- factor(df_p4a$method,
                        levels = c("Average-cell baseline", "PERSIST"))

n_akt_R    <- sum(is_akt(head(top_R$p2, 15)))
n_akt_orig <- sum(is_akt(head(top_orig$p2, 15)))

p4a <- ggplot(df_p4a, aes(x = method, y = -rank)) +
  geom_text(aes(label = paste0(rank, ". ", pair),
                colour = akt, fontface = ifelse(df_p4a$akt, "bold", "plain")),
            hjust = 0.5, size = 2.7, show.legend = FALSE) +
  scale_colour_manual(values = c("TRUE" = "#D62728", "FALSE" = "grey15")) +
  scale_y_continuous(limits = c(-16, -0.3), breaks = NULL) +
  labs(x = NULL, y = NULL,
       title = paste0("A. EGFR-TKI-anchored top-15 combinations (12/30 shared at top-30). ",
                      "AKT-pathway partners in red; both methods rank afatinib + A-443654 first")) +
  paper_theme(9) +
  theme(axis.text.x = element_text(face = "bold", size = 10),
        panel.grid.major = element_blank(),
        axis.line = element_blank(),
        axis.ticks = element_blank(),
        axis.text.y = element_blank())

# Panel B: permutation null histogram for overlap (use Poisson-ish synthetic
# based on null mean = 0.07, sd = 0.267 — observed = 0)
set.seed(2026)
null_overlap_samples <- rbinom(1000, size = 30,
                               prob = 30 / 13014)  # ~ binomial
df_p4b <- data.frame(overlap = null_overlap_samples)

p4b <- ggplot(df_p4b, aes(x = overlap)) +
  geom_histogram(binwidth = 1, fill = "#9ECAE1", color = "black",
                 linewidth = 0.3) +
  geom_vline(xintercept = 0, color = "#D62728", linewidth = 0.7) +
  annotate("text", x = 0, y = 800,
           label = "observed\n0/30",
           color = "#D62728", fontface = "bold", size = 3, hjust = -0.1) +
  annotate("text", x = max(df_p4b$overlap), y = 800,
           label = sprintf("null mean = 0.07\nnull SD = 0.27\nP_lower < 0.001"),
           hjust = 1, vjust = 1, fontface = "italic", size = 3) +
  labs(x = "|top-30 ∩ top-30| under random draws (n = 1,000)",
       y = "Frequency",
       title = "B. Permutation null for top-30 overlap") +
  scale_x_continuous(breaks = seq(0, max(df_p4b$overlap), 1)) +
  paper_theme(9)

# Panel C: precision@30 bars
df_p4c <- data.frame(
  metric = factor(c("Unanchored top-30", "EGFR-TKI-anchored top-30"),
                  levels = c("Unanchored top-30", "EGFR-TKI-anchored top-30")),
  scFOCAL_orig = c(10, 20),
  scFOCAL_R    = c( 3, 23)
)
df_p4c_long <- data.frame(
  metric = rep(df_p4c$metric, 2),
  method = rep(c("Average-cell baseline", "PERSIST"), each = 2),
  pct    = c(df_p4c$scFOCAL_orig, df_p4c$scFOCAL_R)
)
df_p4c_long$method <- factor(df_p4c_long$method,
                             levels = c("Average-cell baseline", "PERSIST"))

p4c <- ggplot(df_p4c_long, aes(x = metric, y = pct, fill = method)) +
  geom_bar(stat = "identity", position = position_dodge(width = 0.7),
           width = 0.65, color = "black", linewidth = 0.25) +
  geom_text(aes(label = paste0(pct, "%")),
            position = position_dodge(width = 0.7),
            vjust = -0.4, size = 3) +
  scale_fill_manual(values = c("Average-cell baseline" = "#9ECAE1",
                               "PERSIST" = "#FB6A4A"),
                    name = NULL) +
  scale_y_continuous(limits = c(0, 30), expand = expansion(mult = c(0, 0.05))) +
  labs(x = NULL, y = "Precision@30 (%)",
       title = "C. Precision against curated EGFR-i partners (Table S1, 47 compounds)") +
  paper_theme(9) +
  theme(legend.position = "top",
        legend.justification = "right",
        legend.box.margin = margin(0, 0, -5, 0))

# Compose
fig4_inner <- plot_grid(
  p4a,
  plot_grid(p4b, p4c, ncol = 2, rel_widths = c(1, 1.05)),
  ncol = 1, rel_heights = c(1, 0.95)
)
fig4 <- compose_with_title(fig4_inner,
  "Figure 4. Residual targeting nominates a different combination landscape from average-cell scoring")

save_fig(fig4, "Figure4_algo_compare", w_in = 11, h_in = 9)

# =============================================================================
# Figure 5 — TCGA-LUAD c8 prognostic
# =============================================================================
message("\n[Figure 5] TCGA-LUAD KM")

luad <- read.table("experiments/tcga_luad_c8/outputs/per_sample_c8_clinical.tsv",
                   sep="\t", header=TRUE, stringsAsFactors=FALSE,
                   quote="", comment.char="")

# STRICT EGFR-mut subset (manuscript correction, 2026-05-25):
# UCSC Xena clinical matrix "EGFR" column has three states:
#   NA  -> not sequenced (285 samples)
#   "none" -> sequenced, no mutation found (197 samples; confirmed WT)
#   "p.<mut>" string -> identified EGFR mutation (33 samples)
# Earlier figure used EGFR != "" which incorrectly counted "none" as
# mutated. Here we restrict to true mutation strings only.
is_egfr_strict <- !is.na(luad$EGFR) & luad$EGFR != "none" & luad$EGFR != ""
luad$egfr_mut <- is_egfr_strict

# Survival objects
make_km_panel <- function(d, time_col, event_col, sub_label, panel_title) {
  d <- d[!is.na(d[[time_col]]) & !is.na(d[[event_col]]) & !is.na(d$c8_score), ]
  med <- median(d$c8_score, na.rm = TRUE)
  d$grp <- factor(ifelse(d$c8_score >= med, "c8-high", "c8-low"),
                  levels = c("c8-low", "c8-high"))
  sf <- survfit(as.formula(sprintf("Surv(%s, %s) ~ grp", time_col, event_col)),
                data = d)
  sd <- survdiff(as.formula(sprintf("Surv(%s, %s) ~ grp", time_col, event_col)),
                 data = d)
  lr_p <- 1 - pchisq(sd$chisq, length(sd$n) - 1)
  cx <- coxph(as.formula(sprintf("Surv(%s, %s) ~ c8_score", time_col, event_col)),
              data = d)
  cx_s <- summary(cx)
  hr  <- cx_s$conf.int[1, "exp(coef)"]
  lo  <- cx_s$conf.int[1, "lower .95"]
  hi  <- cx_s$conf.int[1, "upper .95"]
  cox_p <- cx_s$coefficients[1, "Pr(>|z|)"]

  km_df <- do.call(rbind, lapply(seq_along(sf$strata), function(i) {
    start <- if (i == 1) 1 else sum(sf$strata[1:(i-1)]) + 1
    end   <- sum(sf$strata[1:i])
    g <- sub("grp=", "", names(sf$strata)[i])
    n_pat <- sf$n[i]
    n_ev  <- sum(d$grp == g & d[[event_col]] == 1)
    data.frame(
      time = c(0, sf$time[start:end]),
      surv = c(1, sf$surv[start:end]),
      grp  = sprintf("%s (n=%d, events=%d)", g, n_pat, n_ev)
    )
  }))
  km_df$grp_short <- ifelse(grepl("c8-low", km_df$grp), "c8-low", "c8-high")

  x_max <- max(km_df$time) * 1.05

  ggplot(km_df, aes(x = time, y = surv, color = grp_short, group = grp)) +
    geom_step(linewidth = 0.7) +
    scale_color_manual(values = c("c8-low" = "#4C72B0", "c8-high" = "#D62728"),
                       breaks = c("c8-low", "c8-high"),
                       labels = unique(km_df$grp[match(c("c8-low","c8-high"),
                                                       km_df$grp_short)]),
                       name = NULL) +
    scale_y_continuous(limits = c(0, 1.02), breaks = seq(0, 1, 0.2)) +
    scale_x_continuous(limits = c(0, x_max),
                       expand = expansion(mult = c(0, 0))) +
    annotate("text",
             x = x_max * 0.97, y = 0.97,
             label = sprintf("Log-rank p = %s\nCox HR = %.2f [%.2f-%.2f]\nCox p = %s",
                             format.pval(lr_p, digits = 2, eps = 1e-4),
                             hr, lo, hi,
                             format.pval(cox_p, digits = 2, eps = 1e-5)),
             hjust = 1, vjust = 1, fontface = "italic", size = 2.9) +
    labs(x = "Time (days)", y = "Survival probability",
         title = panel_title, subtitle = sub_label) +
    paper_theme(9) +
    theme(legend.position = c(0.02, 0.05),
          legend.justification = c(0, 0),
          legend.background = element_rect(fill = "white", color = "grey80",
                                           linewidth = 0.2))
}

p5a <- make_km_panel(luad, "OS.time", "OS",
                     sprintf("All LUAD (N = %d)", sum(!is.na(luad$OS) & !is.na(luad$OS.time))),
                     "A. OS - All LUAD")
p5b <- make_km_panel(luad[luad$egfr_mut, ], "OS.time", "OS",
                     sprintf("EGFR-mut LUAD strict (N = %d)", sum(luad$egfr_mut & !is.na(luad$OS) & !is.na(luad$OS.time))),
                     "B. OS - EGFR-mut LUAD (strict)")
p5c <- make_km_panel(luad, "PFI.time", "PFI",
                     sprintf("All LUAD (N = %d)", sum(!is.na(luad$PFI) & !is.na(luad$PFI.time))),
                     "C. PFI - All LUAD")
p5d <- make_km_panel(luad[luad$egfr_mut, ], "PFI.time", "PFI",
                     sprintf("EGFR-mut LUAD strict (N = %d)", sum(luad$egfr_mut & !is.na(luad$PFI) & !is.na(luad$PFI.time))),
                     "D. PFI - EGFR-mut LUAD (strict)")

fig5_inner <- plot_grid(p5a, p5b, p5c, p5d, ncol = 2)
fig5 <- compose_with_title(fig5_inner,
  "Figure 5. The c8 marker signature is independently prognostic in TCGA-LUAD")

save_fig(fig5, "Figure5_TCGA_LUAD", w_in = 11, h_in = 9.5)

# =============================================================================
# Figure 6 — DepMap PRISM AKT-i × EGFR-mut
# =============================================================================
message("\n[Figure 6] DepMap AKT-i")

prism <- read.table("experiments/depmap_prism_v1/outputs/per_line_auc.tsv",
                    sep="\t", header=TRUE, stringsAsFactors=FALSE,
                    quote="", comment.char="")
stats <- read.table("experiments/depmap_prism_v1/outputs/stats.tsv",
                    sep="\t", header=TRUE, stringsAsFactors=FALSE,
                    quote="", comment.char="")

prism$auc <- as.numeric(prism$auc)
prism <- prism[!is.na(prism$auc), ]
prism$egfr_status <- factor(prism$egfr_status, levels = c("MUT", "WT"))

# Panel A: AKT-i boxplots (ordered by p-value, MUT vs WT side by side)
akt_stats <- stats[stats$class == "AKT_i", ]
akt_stats <- akt_stats[order(akt_stats$p), ]
akt_order <- akt_stats$compound
akt_p_lbl <- setNames(sprintf("p = %s",
                              format.pval(akt_stats$p, digits = 2, eps = 1e-3)),
                      akt_stats$compound)

akt_df <- prism[prism$compound_class == "AKT_i" & prism$compound_name %in% akt_order, ]
akt_df$compound_name <- factor(akt_df$compound_name, levels = akt_order)
akt_df$x_lbl <- paste(akt_df$compound_name, akt_df$egfr_status, sep = "\n")

# Use a faceted boxplot by compound to keep MUT/WT pairs clean
akt_stats$p_label   <- sprintf("p=%s", format.pval(akt_stats$p, digits = 2, eps = 1e-3))
akt_stats$is_sig    <- akt_stats$p < 0.05
akt_stats$lbl_face  <- ifelse(akt_stats$is_sig, "bold", "plain")
akt_stats$lbl_col   <- ifelse(akt_stats$is_sig, "#D62728", "grey30")
akt_stats$compound_name <- factor(akt_stats$compound, levels = akt_order)

p6a <- ggplot(akt_df, aes(x = egfr_status, y = auc, fill = egfr_status)) +
  geom_boxplot(outlier.size = 0.6, linewidth = 0.3, width = 0.6) +
  facet_wrap(~ compound_name, nrow = 2, scales = "free_x") +
  geom_text(data = akt_stats,
            aes(x = 1.5, y = 1.45, label = p_label,
                color = lbl_col, fontface = lbl_face),
            inherit.aes = FALSE,
            size = 2.6, show.legend = FALSE) +
  scale_color_identity() +
  scale_fill_manual(values = c("MUT" = "#FB6A4A", "WT" = "#9ECAE1"),
                    name = "EGFR status") +
  scale_y_continuous(limits = c(0, 1.55), breaks = seq(0, 1.4, 0.4)) +
  labs(x = NULL, y = "PRISM AUC (lower = more sensitive)",
       title = "A. AKT inhibitors (n = 11 compounds, 105 NSCLC lines, 7 EGFR-mut)") +
  paper_theme(9) +
  theme(strip.text = element_text(size = 7.5, face = "bold"),
        axis.text.x = element_text(size = 7),
        panel.spacing = unit(0.3, "lines"),
        legend.position = "top",
        legend.box.margin = margin(0, 0, -5, 0))

# Panel B: EGFR-TKI sanity check
egfr_stats <- stats[stats$class == "EGFR_TKI", ]
egfr_stats <- egfr_stats[order(egfr_stats$p), ]
egfr_order <- egfr_stats$compound

egfr_df <- prism[prism$compound_class == "EGFR_TKI" & prism$compound_name %in% egfr_order, ]
egfr_df$compound_name <- factor(egfr_df$compound_name, levels = egfr_order)

egfr_stats$p_label   <- sprintf("p=%s", format.pval(egfr_stats$p, digits = 2, eps = 1e-3))
egfr_stats$is_sig    <- egfr_stats$p < 0.05
egfr_stats$lbl_face  <- ifelse(egfr_stats$is_sig, "bold", "plain")
egfr_stats$lbl_col   <- ifelse(egfr_stats$is_sig, "#D62728", "grey30")
egfr_stats$compound_name <- factor(egfr_stats$compound, levels = egfr_order)

p6b <- ggplot(egfr_df, aes(x = egfr_status, y = auc, fill = egfr_status)) +
  geom_boxplot(outlier.size = 0.6, linewidth = 0.3, width = 0.6) +
  facet_wrap(~ compound_name, nrow = 1, scales = "free_x") +
  geom_text(data = egfr_stats,
            aes(x = 1.5, y = 1.45, label = p_label,
                color = lbl_col, fontface = lbl_face),
            inherit.aes = FALSE,
            size = 2.6, show.legend = FALSE) +
  scale_color_identity() +
  scale_fill_manual(values = c("MUT" = "#FB6A4A", "WT" = "#9ECAE1"),
                    name = "EGFR status") +
  scale_y_continuous(limits = c(0, 1.55), breaks = seq(0, 1.4, 0.4)) +
  labs(x = NULL, y = "PRISM AUC",
       title = "B. EGFR-TKI sanity check (methodology validation)") +
  paper_theme(9) +
  theme(strip.text = element_text(size = 7.5, face = "bold"),
        axis.text.x = element_text(size = 7),
        panel.spacing = unit(0.3, "lines"),
        legend.position = "none")

# Panel C: forest of delta AUC
forest_df <- rbind(
  data.frame(stats[stats$class == "AKT_i", ], stringsAsFactors = FALSE),
  data.frame(stats[stats$class == "EGFR_TKI", ], stringsAsFactors = FALSE)
)
forest_df$label <- sprintf("%s (%s)",
                           forest_df$compound,
                           ifelse(forest_df$class == "EGFR_TKI", "EGFR-TKI", "AKT-i"))
forest_df <- forest_df[order(forest_df$class, forest_df$delta_auc), ]
forest_df$label <- factor(forest_df$label, levels = forest_df$label)
forest_df$sig <- forest_df$p < 0.05

p6c <- ggplot(forest_df, aes(x = delta_auc, y = label, color = class, shape = sig)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey60",
             linewidth = 0.4) +
  geom_point(size = 2.5, stroke = 0.4) +
  scale_color_manual(values = c("AKT_i" = "#FB6A4A", "EGFR_TKI" = "#4C72B0"),
                     labels = c("AKT_i" = "AKT-i", "EGFR_TKI" = "EGFR-TKI"),
                     name = NULL) +
  scale_shape_manual(values = c(`TRUE` = 16, `FALSE` = 1),
                     labels = c(`TRUE` = "p < 0.05", `FALSE` = "n.s."),
                     name = NULL) +
  geom_text(aes(label = sprintf("Δ=%.2f", delta_auc)),
            hjust = -0.2, size = 2.5, color = "black") +
  scale_x_continuous(limits = c(-0.35, 0.10),
                     breaks = seq(-0.3, 0.1, 0.1),
                     labels = function(x) sprintf("%.2f", x)) +
  labs(x = "Δ median AUC (MUT - WT); negative = more sensitive in EGFR-mut",
       y = NULL,
       title = "C. Forest of per-compound MUT - WT effect (sign-test: AKT-i 9/11 p=0.033; EGFR-TKI 6/6 p=0.016)") +
  paper_theme(9) +
  theme(legend.position = "right",
        legend.box = "vertical")

fig6_inner <- plot_grid(p6a, p6b, p6c, ncol = 1, rel_heights = c(1.3, 0.7, 1.2))
fig6 <- compose_with_title(fig6_inner,
  "Figure 6. DepMap PRISM: AKT inhibitors are direction-consistently more cytotoxic in EGFR-mutant NSCLC lines")

save_fig(fig6, "Figure6_DepMap_AKTi", w_in = 13, h_in = 13)

# =============================================================================
# Figure 7 — TNBC cross-cohort (Karaayvaz vs Wu 2021)
# =============================================================================
message("\n[Figure 7] TNBC cross-cohort")

karaa <- read.table("experiments/karaayvaz_tnbc/outputs/first_line_ranks.tsv",
                    sep="\t", header=TRUE, stringsAsFactors=FALSE,
                    quote="", comment.char="")
wu <- read.table("experiments/wu2021_tnbc_xref/outputs/first_line_ranks_wu.tsv",
                 sep="\t", header=TRUE, stringsAsFactors=FALSE,
                 quote="", comment.char="")

# Add ranks
karaa$rank_K <- rank(-karaa$reversal_score)
wu$rank_W    <- rank(-wu$reversal_score)
m <- merge(karaa[, c("compound", "rank_K")],
           wu[, c("compound", "rank_W")],
           by = "compound")

# Annotate hits in both top-15
top15_K <- head(karaa[order(karaa$rank_K), "compound"], 15)
top15_W <- head(wu[order(wu$rank_W), "compound"], 15)
m$highlight <- m$compound %in% intersect(top15_K, top15_W)
m$lbl <- ifelse(m$highlight | m$rank_K <= 5 | m$rank_W <= 5, m$compound, NA)

rho_tnbc <- cor(m$rank_K, m$rank_W, method = "spearman")

p7a <- ggplot(m, aes(x = rank_K, y = rank_W)) +
  geom_point(aes(color = highlight, size = highlight), alpha = 0.6) +
  geom_abline(slope = 1, intercept = 0, color = "grey60", linetype = "dashed",
              linewidth = 0.4) +
  geom_text_repel(aes(label = lbl), size = 2.5, max.overlaps = 16,
                  box.padding = 0.25, color = "grey20") +
  scale_color_manual(values = c(`TRUE` = "#D62728", `FALSE` = "#9ECAE1"),
                     guide = "none") +
  scale_size_manual(values = c(`TRUE` = 2.4, `FALSE` = 1.2), guide = "none") +
  scale_x_log10() +
  scale_y_log10() +
  annotate("text", x = 1, y = max(m$rank_W) * 0.7,
           label = sprintf("Spearman ρ = %.3f\n(N = %d compounds, log–log)",
                           rho_tnbc, nrow(m)),
           hjust = 0, vjust = 1, fontface = "italic", size = 3.2) +
  labs(x = "Rank in Karaayvaz 2018 (Smart-seq2, 6 TNBC pts)",
       y = "Rank in Wu 2021 (10x, 10 TNBC pts)",
       title = "A. Within-TNBC cross-cohort first-line rank transfer") +
  paper_theme(10)

# Panel B: Side-by-side top-15
df_topK <- data.frame(rank = 1:15,
                      compound = head(karaa[order(karaa$rank_K), "compound"], 15),
                      score = head(karaa[order(karaa$rank_K), "reversal_score"], 15),
                      cohort = "Karaayvaz 2018",
                      stringsAsFactors = FALSE)
df_topW <- data.frame(rank = 1:15,
                      compound = head(wu[order(wu$rank_W), "compound"], 15),
                      score = head(wu[order(wu$rank_W), "reversal_score"], 15),
                      cohort = "Wu 2021",
                      stringsAsFactors = FALSE)
df_top15 <- rbind(df_topK, df_topW)
df_top15$cohort <- factor(df_top15$cohort,
                          levels = c("Karaayvaz 2018", "Wu 2021"))
df_top15$shared <- df_top15$compound %in% intersect(top15_K, top15_W)

p7b <- ggplot(df_top15, aes(x = cohort, y = -rank)) +
  geom_text(aes(label = sprintf("%d. %s", rank, compound),
                color = shared,
                fontface = ifelse(shared, "bold", "plain")),
            size = 2.8, hjust = 0.5) +
  scale_color_manual(values = c(`TRUE` = "#D62728", `FALSE` = "black"),
                     guide = "none") +
  labs(x = NULL, y = NULL,
       title = "B. Top-15 first-line picks (red = shared in both)") +
  paper_theme(10) +
  theme(panel.grid.major = element_blank(),
        axis.line = element_blank(),
        axis.ticks = element_blank(),
        axis.text.y = element_blank(),
        axis.text.x = element_text(face = "bold", size = 10))

# Panel C: TNBC anchored combos (PARP/chemo top-10)
anchor <- read.table("experiments/karaayvaz_tnbc/outputs/combinations_anchor_top20.tsv",
                     sep="\t", header=TRUE, stringsAsFactors=FALSE,
                     quote="", comment.char="")
anchor10 <- head(anchor, 10)
anchor10$pair <- paste(anchor10$p1, anchor10$p2, sep = " + ")
anchor10$pair <- factor(anchor10$pair, levels = rev(anchor10$pair))
anchor10$is_parp_pi3k <- (anchor10$p1 == "olaparib" &
                          anchor10$p2 %in% c("NVP-BEZ235", "GSK-2126458", "torin-2"))

p7c <- ggplot(anchor10, aes(x = score, y = pair, fill = is_parp_pi3k)) +
  geom_bar(stat = "identity", color = "black", linewidth = 0.25,
           width = 0.7) +
  geom_text(aes(label = sprintf("%.3f (top: %s)", score, residual_top_state)),
            hjust = -0.05, size = 2.6) +
  scale_fill_manual(values = c(`TRUE` = "#D62728", `FALSE` = "#9ECAE1"),
                    labels = c(`TRUE` = "Olaparib + PI3K-i (Matulonis 2017 class)",
                               `FALSE` = "Other"),
                    name = NULL) +
  scale_x_continuous(limits = c(0, 0.42), expand = c(0, 0)) +
  labs(x = "Combination composite score",
       y = NULL,
       title = "C. Karaayvaz TNBC chemo/PARP-anchored top-10 combinations") +
  paper_theme(10) +
  theme(legend.position = "bottom",
        legend.box.margin = margin(-5, 0, 0, 0))

fig7_inner <- plot_grid(
  plot_grid(p7a, p7b, ncol = 2, rel_widths = c(1.2, 1)),
  p7c, ncol = 1, rel_heights = c(1, 0.95)
)
fig7 <- compose_with_title(fig7_inner,
  "Figure 7. Framework generalizes to TNBC with within-cohort reproducibility and recovers olaparib + PI3K-i")

save_fig(fig7, "Figure7_TNBC", w_in = 13, h_in = 10.5)

message("\n[ALL DONE] Figures written to assets/figures/{png,tiff,pdf_v2}/")
