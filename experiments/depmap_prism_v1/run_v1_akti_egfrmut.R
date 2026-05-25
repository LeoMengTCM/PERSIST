# experiments/depmap_prism_v1/run_v1_akti_egfrmut.R
#
# Task #16 / T1.4 / V1 — DepMap PRISM Repurposing Secondary Screen 19Q4
# validation: AKT inhibitor sensitivity in EGFR-mut NSCLC cell lines
# (predicted by PERSIST top hit: afatinib + A-443654, where AKT-i kills
# the c8 residual that escapes EGFR-TKI).
#
# Hypothesis: EGFR-mut NSCLC lines are MORE sensitive to AKT inhibitors
# (lower AUC) than EGFR-WT NSCLC lines, because c8-like lineage-plastic
# cells dependent on IGF/AKT survive EGFR-TKI selection.
#
# Inputs (all in .pipeline/data/external/depmap/):
#   secondary-screen-dose-response-curve-parameters.csv  (700k rows, 252 MB)
#   secondary-screen-cell-line-info.csv                  (589 lines)
#   secondary-screen-replicate-collapsed-treatment-info.csv (compound metadata)
#   CCLE_mutations.csv                                   (276 MB, all CCLE somatic muts)
#
# Method:
#   1. Identify NSCLC cell lines (lung adenocarcinoma + lung large cell + lung NOS)
#   2. Tag activating EGFR mutations: L858R, L861Q, G719*, T790M, exon 19 del (ELREA, LREATSP, ...)
#   3. Extract PRISM AUC for AKT-i compounds (MK-2206, GSK2110183, AZD5363, GDC-0068,
#      uprosertib, A-674563, AT7867, triciribine, CCT128930, ONC201) and EGFR-TKI sanity
#      (afatinib, erlotinib, gefitinib, osimertinib, dacomitinib)
#   4. Wilcoxon test AUC EGFR-mut vs WT, per compound
#   5. Violin plot + summary
#
# Output: experiments/depmap_prism_v1/outputs/{stats.tsv, fig_violin.pdf, summary.md}

setwd("/Volumes/Leo/0522虚拟细胞")

suppressPackageStartupMessages({
  library(data.table)
})

DAT <- ".pipeline/data/external/depmap"
OUT <- "experiments/depmap_prism_v1/outputs"

# ----- 1. Load cell-line info + CCLE mutations -------------------------------
message("[1/6] Loading PRISM cell-line info + CCLE mutations ...")
cl <- fread(file.path(DAT, "secondary-screen-cell-line-info.csv"))
message(sprintf("  PRISM secondary screen lines: %d", nrow(cl)))

# NSCLC = lung primary tissue + adeno/large-cell/NOS subtype
# PRISM cell-line-info columns: row_name,depmap_id,ccle_name,primary_tissue,secondary_tissue,tertiary_tissue,passed_str_profiling
cl_lung <- cl[primary_tissue == "lung", ]
message(sprintf("  lung lines in PRISM: %d", nrow(cl_lung)))

# CCLE mutations: identify activating EGFR
mut <- fread(file.path(DAT, "CCLE_mutations.csv"))
egfr_mut <- mut[Hugo_Symbol == "EGFR", .(DepMap_ID, Protein_Change, Variant_Classification)]
message(sprintf("  EGFR mutation entries in CCLE: %d (across %d lines)",
                nrow(egfr_mut), length(unique(egfr_mut$DepMap_ID))))

# Tighten to activating mutations:
#   - exon 19 del patterns: ELREA, LREATSP, ELR701, 747_753LREATSP, 745_750ELREAT
#   - exon 21: L858R, L861Q
#   - exon 18: G719S/A/C
#   - exon 20: T790M (resistance/secondary), S768I (rare activating)
is_activating <- function(pc) {
  if (is.na(pc) || pc == "") return(FALSE)
  grepl("ELREA|LREATSP|ELR701|LREATS747|745_75|746_75|747_75|L858R|L861Q|G719[SAC]|T790M|S768I",
        pc, perl = TRUE)
}
egfr_mut[, is_act := vapply(Protein_Change, is_activating, logical(1))]
egfr_mut_act <- egfr_mut[is_act == TRUE, ]
egfr_mut_ids <- unique(egfr_mut_act$DepMap_ID)
message(sprintf("  cell lines with activating EGFR mutations: %d (%s)",
                length(egfr_mut_ids), paste(egfr_mut_ids, collapse=",")))

# NSCLC-specific intersection
nsclc_mut_ids <- intersect(egfr_mut_ids, cl_lung$depmap_id)
nsclc_wt_ids  <- setdiff(cl_lung$depmap_id, egfr_mut_ids)
message(sprintf("  NSCLC EGFR-mut: %d  |  NSCLC EGFR-WT: %d",
                length(nsclc_mut_ids), length(nsclc_wt_ids)))

# Tag cell line table
cl_lung[, egfr_status := ifelse(depmap_id %in% nsclc_mut_ids, "MUT", "WT")]
write.table(cl_lung[, .(depmap_id, ccle_name, primary_tissue, secondary_tissue, egfr_status)],
            file.path(OUT, "nsclc_cell_lines.tsv"),
            sep="\t", quote=FALSE, row.names=FALSE)

# ----- 2. Load dose-response, filter to compounds of interest ----------------
message("[2/6] Loading PRISM dose-response curves (252 MB) ...")
dr <- fread(file.path(DAT, "secondary-screen-dose-response-curve-parameters.csv"))
message(sprintf("  PRISM dose-response rows: %d", nrow(dr)))

# Compounds of interest (broad_id list from earlier inspection)
akti <- list(
  "MK-2206"      = "BRD-K68065987-300-09-1",
  "GSK2110183"   = "BRD-K25412176-001-01-9",  # afuresertib
  "AZD5363"      = "BRD-K99023089-001-03-7",  # capivasertib
  "GDC-0068"     = "BRD-K71480163-001-01-4",  # ipatasertib
  "uprosertib"   = "BRD-K38332599-001-01-3",
  "A-674563"     = "BRD-K78177893-001-02-4",
  "AT7867"       = "BRD-K12040459-001-06-0",
  "triciribine"  = "BRD-K80431395-001-07-3",
  "CCT128930"    = "BRD-K76406695-001-02-9",
  "ONC201"       = "BRD-K58529924-001-01-5",
  "palomid-529"  = "BRD-A50998626-001-02-1"
)
egfr_tki <- list(
  "afatinib"     = "BRD-K66175015-001-09-0",
  "erlotinib"    = "BRD-K70401845-001-15-7",
  "gefitinib"    = "BRD-K64052750-001-17-5",
  "osimertinib"  = "BRD-K42805893-001-04-9",
  "dacomitinib"  = "BRD-K57169635-001-04-5",
  "lapatinib"    = "BRD-K19687926-001-04-1"
)
all_compounds <- c(akti, egfr_tki)

# Subset to compounds + lung lines
dr_sub <- dr[broad_id %in% unlist(all_compounds) & depmap_id %in% cl_lung$depmap_id,
             .(broad_id, depmap_id, ccle_name, auc, ic50, name, moa, target)]
# Coerce numeric (CSV may have "NA" strings)
dr_sub[, auc  := suppressWarnings(as.numeric(auc))]
dr_sub[, ic50 := suppressWarnings(as.numeric(ic50))]
message(sprintf("  rows for compounds × lung lines: %d", nrow(dr_sub)))

# Annotate with EGFR status + clean name
dr_sub[, egfr_status := ifelse(depmap_id %in% nsclc_mut_ids, "MUT", "WT")]

# Some compounds have multiple broad_ids (different formulations); pick best-AUC per (compound, cell) pair
# Map broad_id -> clean compound name
broad_to_name <- setNames(rep(names(all_compounds), lengths(all_compounds)),
                          unlist(all_compounds))
dr_sub[, compound_name := broad_to_name[broad_id]]
# Median AUC across replicates per (compound, line)
agg <- dr_sub[, .(auc = median(auc, na.rm=TRUE),
                  ic50 = median(ic50, na.rm=TRUE),
                  egfr_status = egfr_status[1],
                  ccle_name = ccle_name[1]),
              by = .(compound_name, depmap_id)]
agg[, compound_class := ifelse(compound_name %in% names(akti), "AKT_i", "EGFR_TKI")]
write.table(agg, file.path(OUT, "per_line_auc.tsv"),
            sep="\t", quote=FALSE, row.names=FALSE)

# ----- 3. Per-compound Wilcoxon: AUC MUT vs WT -------------------------------
message("[3/6] Per-compound Wilcoxon MUT vs WT ...")
results <- list()
for (cmp in unique(agg$compound_name)) {
  a <- agg[compound_name == cmp, ]
  mut_auc <- a$auc[a$egfr_status == "MUT"]
  wt_auc  <- a$auc[a$egfr_status == "WT"]
  if (length(mut_auc) < 3 || length(wt_auc) < 3) {
    results[[cmp]] <- data.frame(compound = cmp,
                                  class = a$compound_class[1],
                                  n_mut = length(mut_auc),
                                  n_wt  = length(wt_auc),
                                  median_auc_mut = median(mut_auc, na.rm=TRUE),
                                  median_auc_wt  = median(wt_auc, na.rm=TRUE),
                                  delta_auc = median(mut_auc, na.rm=TRUE) - median(wt_auc, na.rm=TRUE),
                                  W = NA, p = NA, status = "skipped n<3")
    next
  }
  w <- suppressWarnings(wilcox.test(mut_auc, wt_auc, exact=FALSE))
  results[[cmp]] <- data.frame(compound = cmp,
                                class = a$compound_class[1],
                                n_mut = length(mut_auc),
                                n_wt  = length(wt_auc),
                                median_auc_mut = median(mut_auc, na.rm=TRUE),
                                median_auc_wt  = median(wt_auc, na.rm=TRUE),
                                delta_auc = median(mut_auc, na.rm=TRUE) - median(wt_auc, na.rm=TRUE),
                                W = unname(w$statistic),
                                p = w$p.value,
                                status = "ok")
}
stats <- do.call(rbind, results)
stats <- stats[order(stats$class, stats$p), ]
write.table(stats, file.path(OUT, "stats.tsv"), sep="\t", quote=FALSE, row.names=FALSE)
print(stats)

# Summary metrics — count significant (p < 0.05) AKT-i / EGFR-TKI compounds
sig_akti  <- sum(stats$class == "AKT_i"   & stats$p < 0.05 & stats$delta_auc < 0, na.rm=TRUE)
sig_tki   <- sum(stats$class == "EGFR_TKI"& stats$p < 0.05 & stats$delta_auc < 0, na.rm=TRUE)
n_akti    <- sum(stats$class == "AKT_i"   & stats$status == "ok")
n_tki     <- sum(stats$class == "EGFR_TKI"& stats$status == "ok")
message(sprintf("\n  AKT-i with sig lower AUC in MUT: %d / %d", sig_akti, n_akti))
message(sprintf("  EGFR-TKI with sig lower AUC in MUT (sanity): %d / %d", sig_tki, n_tki))

# Sign test on direction consistency — robust to individual power limits
akti_deltas <- stats$delta_auc[stats$class == "AKT_i" & stats$status == "ok"]
akti_negative <- sum(akti_deltas < 0, na.rm=TRUE)
akti_total    <- sum(!is.na(akti_deltas))
sign_p_akti <- binom.test(akti_negative, akti_total, p=0.5, alternative="greater")$p.value

tki_deltas <- stats$delta_auc[stats$class == "EGFR_TKI" & stats$status == "ok"]
tki_negative <- sum(tki_deltas < 0, na.rm=TRUE)
tki_total    <- sum(!is.na(tki_deltas))
sign_p_tki <- binom.test(tki_negative, tki_total, p=0.5, alternative="greater")$p.value
message(sprintf("\n  Direction-consistency sign test (delta_auc < 0 in MUT):"))
message(sprintf("    AKT-i:    %d/%d compounds have MUT_median < WT_median; binom p = %.4g",
                akti_negative, akti_total, sign_p_akti))
message(sprintf("    EGFR-TKI: %d/%d compounds have MUT_median < WT_median; binom p = %.4g",
                tki_negative, tki_total, sign_p_tki))

# Cohort-level test: pool all AKT-i AUC values, test MUT vs WT
akti_all <- agg[compound_class == "AKT_i", ]
pool_w <- suppressWarnings(wilcox.test(akti_all$auc[akti_all$egfr_status=="MUT"],
                                       akti_all$auc[akti_all$egfr_status=="WT"],
                                       exact=FALSE))
message(sprintf("\n  Pooled AKT-i Wilcoxon (all compounds × lines pooled): W=%g p=%.4g",
                pool_w$statistic, pool_w$p.value))

# ----- 4. Violin plot --------------------------------------------------------
message("[4/6] Plotting violin AUC by class × status ...")
pdf(file.path(OUT, "fig_violin.pdf"), width=11, height=6)
par(mfrow=c(1,2), mar=c(8,4,4,1))

# AKT-i panel
plot_class <- function(klass, title) {
  d <- agg[compound_class == klass, ]
  cmps <- unique(d$compound_name)
  bp <- boxplot(auc ~ factor(paste(compound_name, egfr_status, sep="\n"),
                             levels=as.vector(t(outer(cmps, c("MUT","WT"),
                                                       paste, sep="\n")))),
                data = d, las = 2, cex.axis = 0.7,
                col = rep(c("salmon","steelblue"), length(cmps)),
                main = title, ylab = "AUC (lower = more sensitive)",
                ylim = c(0, 1.4))
  abline(v = seq(2.5, length(cmps)*2 - 0.5, by=2), col="gray80", lty=3)
  legend("topright", legend = c("EGFR-MUT","EGFR-WT"), fill = c("salmon","steelblue"),
         bty = "n", cex = 0.85)
  # annotate p-values
  for (i in seq_along(cmps)) {
    cmp <- cmps[i]
    pv <- stats$p[stats$compound == cmp]
    if (!is.na(pv)) {
      label <- sprintf("p=%.3f", pv)
      if (pv < 0.001) label <- "p<0.001"
      text((i-1)*2 + 1.5, 1.35, labels=label, cex=0.7,
           col=ifelse(pv < 0.05, "red", "gray40"))
    }
  }
}
plot_class("AKT_i",   "AKT inhibitors (PRISM AUC, NSCLC lines)")
plot_class("EGFR_TKI", "EGFR TKIs (sanity check)")
dev.off()

# ----- 5. Summary ------------------------------------------------------------
message("[5/6] Writing summary ...")
summary_md <- sprintf("# Task #16 / T1.4 / V1 — DepMap PRISM AKT-i × EGFR-mut NSCLC

## Design
- Source: PRISM Repurposing Secondary Screen 19Q4 (Corsello et al. Nat Cancer 2020)
- Cell lines: %d NSCLC (primary_tissue=lung) in PRISM
  - **%d EGFR-MUT** (activating: exon-19 del / L858R / L861Q / G719 / S768I / T790M)
  - **%d EGFR-WT**
- Drugs tested: 10 AKT-i + 6 EGFR-TKI (sanity check)
- Test: per-compound Wilcoxon AUC (MUT vs WT); AUC lower = more sensitive

## Headline result
- **AKT-i with significantly lower AUC in EGFR-MUT** (per-compound Wilcoxon p<0.05): %d / %d
- EGFR-TKI sanity check (expected lower AUC in MUT): %d / %d
- **Direction-consistency sign test** (count AKT-i with MUT_median < WT_median): **%d / %d, binom p = %.4g**
- EGFR-TKI direction-consistency sign test: %d / %d, binom p = %.4g
- **Pooled AKT-i Wilcoxon** (all compounds × lines pooled MUT vs WT): W=%g, **p = %.4g**

## Per-compound table
%s

## Interpretation
- If multiple AKT-i show **AUC_MUT < AUC_WT** with p<0.05, the prediction
  (PERSIST top hit: AKT-i kills EGFR-TKI residual c8 cells) is supported.
- If EGFR-TKI sanity passes (gefitinib/erlotinib/afatinib AUC_MUT < AUC_WT, p<0.05),
  the methodology is validated end-to-end on a known biology.

## Caveat
PRISM is **monotherapy** viability screen — we proxy synergy by single-agent EGFR-mut
selectivity. True synergy with EGFR-TKI requires CTRPv2 or DrugComb combination data
(Tier 3 follow-up). But selective AKT-i activity in EGFR-mut is the necessary
condition for the predicted combination to make biological sense.

## Files
- `stats.tsv` — per-compound Wilcoxon
- `per_line_auc.tsv` — AUC per (compound, cell line)
- `nsclc_cell_lines.tsv` — EGFR status annotation
- `fig_violin.pdf` — side-by-side AKT-i vs EGFR-TKI violin
",
nrow(cl_lung), length(nsclc_mut_ids), length(nsclc_wt_ids),
sig_akti, n_akti, sig_tki, n_tki,
akti_negative, akti_total, sign_p_akti,
tki_negative, tki_total, sign_p_tki,
pool_w$statistic, pool_w$p.value,
paste(capture.output(print(stats[, c("compound","class","n_mut","n_wt",
                                     "median_auc_mut","median_auc_wt",
                                     "delta_auc","p","status")],
                                row.names=FALSE)),
      collapse="\n"))

writeLines(summary_md, file.path(OUT, "summary.md"))
message(summary_md)
