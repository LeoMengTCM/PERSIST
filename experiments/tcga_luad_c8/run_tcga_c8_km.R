# experiments/tcga_luad_c8/run_tcga_c8_km.R
#
# Task #17 / T2.3 (promoted to Tier 1.5) — TCGA-LUAD bulk c8 signature × OS/PFI KM.
#
# Why this is the fix for #15's power problem:
#   - Maynard scRNA cohort has only 11 patients with valid response (#15)
#   - TCGA-LUAD has N≈500 with OS + PFI — definitive KM cohort
#   - We score the c8 marker signature on bulk RSEM expression (log2(TPM+1))
#     and test KM at the cohort level, AND restricted to EGFR-mut subset
#
# Inputs:
#   .pipeline/data/external/tcga_luad/HiSeqV2.gz         — 20,530 × 576 RSEM
#   .pipeline/data/external/tcga_luad/LUAD_survival.txt  — 641 × OS/DSS/DFI/PFI
#   .pipeline/data/external/tcga_luad/LUAD_clinicalMatrix — incl EGFR mutation

setwd("/Volumes/Leo/0522虚拟细胞")

suppressPackageStartupMessages({
  library(survival)
})

OUT <- "experiments/tcga_luad_c8/outputs"
DAT <- ".pipeline/data/external/tcga_luad"
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

# ----- 1. Load TCGA-LUAD -----------------------------------------------------
message("[1/6] Loading TCGA-LUAD expression + survival + clinical ...")
expr_full <- read.table(gzfile(file.path(DAT, "HiSeqV2.gz")),
                        sep="\t", header=TRUE, row.names=1, check.names=FALSE,
                        stringsAsFactors=FALSE)
expr <- as.matrix(expr_full)
mode(expr) <- "numeric"
message(sprintf("  expr: %d genes x %d samples", nrow(expr), ncol(expr)))

surv <- read.table(file.path(DAT, "LUAD_survival.txt"),
                   sep="\t", header=TRUE, stringsAsFactors=FALSE,
                   na.strings=c("", "NA"))
message(sprintf("  survival: %d rows", nrow(surv)))

clin <- read.table(file.path(DAT, "LUAD_clinicalMatrix"),
                   sep="\t", header=TRUE, stringsAsFactors=FALSE,
                   na.strings=c("", "NA"), quote="", comment.char="",
                   fill=TRUE)
message(sprintf("  clinical: %d rows x %d cols", nrow(clin), ncol(clin)))

# ----- 2. c8 signature score per sample --------------------------------------
message("[2/6] Computing c8 signature score per sample ...")
c8_up <- intersect(c("LCN2","S100P","MUC20","MSLN","VGLL1","IGFBP3","PFKP","BPGM"),
                   rownames(expr))
c8_dn <- intersect(c("NKX2-1","SFTPB","NAPSA","FOS","EGR1"),
                   rownames(expr))
message(sprintf("  UP genes in TCGA: %d (%s)", length(c8_up), paste(c8_up,collapse=",")))
message(sprintf("  DOWN genes in TCGA: %d (%s)", length(c8_dn), paste(c8_dn,collapse=",")))

# z-score each gene across samples to put UP/DOWN on equal scale
expr_z <- t(apply(expr[c(c8_up, c8_dn), ], 1, scale))
colnames(expr_z) <- colnames(expr)
expr_z_up <- expr_z[c8_up, , drop=FALSE]
expr_z_dn <- expr_z[c8_dn, , drop=FALSE]
c8_score <- colMeans(expr_z_up, na.rm=TRUE) - colMeans(expr_z_dn, na.rm=TRUE)
names(c8_score) <- colnames(expr)
message(sprintf("  c8 score range: [%.2f, %.2f]; mean=%.2f sd=%.2f",
                min(c8_score), max(c8_score), mean(c8_score), sd(c8_score)))

# ----- 3. Merge with survival + clinical -------------------------------------
message("[3/6] Merging with clinical/survival ...")
df <- data.frame(sample = names(c8_score),
                 c8_score = c8_score,
                 stringsAsFactors = FALSE)
df <- merge(df, surv, by.x="sample", by.y="sample", all.x=TRUE)
# EGFR mutation status from clinicalMatrix (sample-level via sampleID)
# clinicalMatrix typically keyed by sampleID column (first column or "sampleID")
key_col <- if ("sampleID" %in% colnames(clin)) "sampleID" else colnames(clin)[1]
message(sprintf("  clinicalMatrix key column: %s", key_col))
clin_sub <- clin[, c(key_col, "EGFR","egfr_mutation_result","pathologic_stage",
                     "tobacco_smoking_history","gender","age_at_initial_pathologic_diagnosis",
                     "histological_type"), drop=FALSE]
colnames(clin_sub)[1] <- "sample"
df <- merge(df, clin_sub, by="sample", all.x=TRUE)

# Sample type filter: tumor primary (TCGA sample suffix -01 = primary tumor)
df$sample_type <- substr(df$sample, 14, 15)
df_tumor <- df[df$sample_type == "01", ]
message(sprintf("  primary tumor samples with c8 score: %d (out of %d)",
                nrow(df_tumor), nrow(df)))

# Valid OS + PFI counts
df_tumor$OS.time <- as.numeric(df_tumor$OS.time)
df_tumor$OS <- as.integer(df_tumor$OS)
df_tumor$PFI.time <- as.numeric(df_tumor$PFI.time)
df_tumor$PFI <- as.integer(df_tumor$PFI)
n_os <- sum(!is.na(df_tumor$OS.time) & !is.na(df_tumor$OS))
n_pfi <- sum(!is.na(df_tumor$PFI.time) & !is.na(df_tumor$PFI))
n_os_event <- sum(df_tumor$OS == 1, na.rm=TRUE)
n_pfi_event <- sum(df_tumor$PFI == 1, na.rm=TRUE)
message(sprintf("  valid OS: %d (events=%d)  valid PFI: %d (events=%d)",
                n_os, n_os_event, n_pfi, n_pfi_event))

write.table(df_tumor, file.path(OUT, "per_sample_c8_clinical.tsv"),
            sep="\t", quote=FALSE, row.names=FALSE)

# ----- 4. KM analyses --------------------------------------------------------
message("[4/6] Kaplan-Meier analyses ...")

run_km <- function(d, time_col, event_col, label) {
  d <- d[!is.na(d[[time_col]]) & !is.na(d[[event_col]]), ]
  if (nrow(d) < 20) return(list(skip=TRUE, n=nrow(d)))
  d$high_c8 <- d$c8_score > median(d$c8_score, na.rm=TRUE)
  sf <- survfit(Surv(d[[time_col]], d[[event_col]]) ~ high_c8, data=d)
  sd <- survdiff(Surv(d[[time_col]], d[[event_col]]) ~ high_c8, data=d)
  p <- 1 - pchisq(sd$chisq, df=length(sd$n)-1)
  cox <- coxph(Surv(d[[time_col]], d[[event_col]]) ~ c8_score, data=d)
  cox_sum <- summary(cox)
  list(skip=FALSE, n=nrow(d), n_event=sum(d[[event_col]]==1),
       sf=sf, sd=sd, p=p,
       hr = cox_sum$coefficients["c8_score","exp(coef)"],
       hr_p = cox_sum$coefficients["c8_score","Pr(>|z|)"],
       hr_lo = cox_sum$conf.int["c8_score","lower .95"],
       hr_hi = cox_sum$conf.int["c8_score","upper .95"],
       d_used = d, label=label)
}

km_os_all  <- run_km(df_tumor, "OS.time",  "OS",  "All LUAD — OS")
km_pfi_all <- run_km(df_tumor, "PFI.time", "PFI", "All LUAD — PFI")

# EGFR-mut subset
df_egfr <- df_tumor[!is.na(df_tumor$egfr_mutation_result) &
                    df_tumor$egfr_mutation_result %in% c("YES","Yes","yes","Positive","positive"), ]
if (nrow(df_egfr) < 10) {
  message(sprintf("  egfr_mutation_result yes-subset only %d; trying EGFR column ...",
                  nrow(df_egfr)))
  df_egfr <- df_tumor[!is.na(df_tumor$EGFR) & df_tumor$EGFR != "", ]
}
message(sprintf("  EGFR-mut subset: %d samples", nrow(df_egfr)))
km_os_egfr  <- if (nrow(df_egfr) >= 20) {
                 run_km(df_egfr, "OS.time", "OS", "EGFR-mut LUAD — OS")
               } else {
                 list(skip=TRUE, n=nrow(df_egfr))
               }
km_pfi_egfr <- if (nrow(df_egfr) >= 20) {
                 run_km(df_egfr, "PFI.time", "PFI", "EGFR-mut LUAD — PFI")
               } else {
                 list(skip=TRUE, n=nrow(df_egfr))
               }

report <- function(km) {
  if (km$skip) return(sprintf("  [SKIP] n=%d (<20)", km$n))
  sprintf("  %s: n=%d (events=%d) | KM log-rank p=%.4g | Cox HR(c8_score continuous)=%.3f [%.2f-%.2f] p=%.4g",
          km$label, km$n, km$n_event, km$p, km$hr, km$hr_lo, km$hr_hi, km$hr_p)
}
message(report(km_os_all))
message(report(km_pfi_all))
message(report(km_os_egfr))
message(report(km_pfi_egfr))

# ----- 5. Figures ------------------------------------------------------------
message("[5/6] Plotting KM figures ...")

plot_km <- function(km, fn, x_unit="days") {
  if (km$skip) return(NULL)
  pdf(fn, width=7, height=5)
  d <- km$d_used
  plot(km$sf, col=c("steelblue","red"), lwd=2,
       xlab=sprintf("Time (%s)", x_unit),
       ylab="Survival probability",
       main=sprintf("%s (n=%d, events=%d)", km$label, km$n, km$n_event),
       mark.time=TRUE)
  legend("bottomleft",
         legend=c(sprintf("c8-low (n=%d)", sum(!d$high_c8)),
                  sprintf("c8-high (n=%d)", sum(d$high_c8))),
         col=c("steelblue","red"), lwd=2, bty="n", cex=0.9)
  text(par("usr")[2]*0.55, 0.95,
       labels=sprintf("Log-rank p=%.4g\nCox HR=%.2f [%.2f-%.2f] p=%.4g",
                      km$p, km$hr, km$hr_lo, km$hr_hi, km$hr_p),
       pos=4, cex=0.9, font=2)
  dev.off()
}

plot_km(km_os_all,  file.path(OUT, "fig_km_os_all.pdf"))
plot_km(km_pfi_all, file.path(OUT, "fig_km_pfi_all.pdf"))
plot_km(km_os_egfr, file.path(OUT, "fig_km_os_egfr.pdf"))
plot_km(km_pfi_egfr,file.path(OUT, "fig_km_pfi_egfr.pdf"))

# Cohort-level c8 score histogram with median
pdf(file.path(OUT, "fig_c8_distribution.pdf"), width=6, height=4)
hist(df_tumor$c8_score, breaks=40, col="gray80",
     xlab="c8 marker signature score (TCGA-LUAD)",
     main=sprintf("c8 score distribution (n=%d primary tumors)", nrow(df_tumor)))
abline(v=median(df_tumor$c8_score), lty=2, col="red", lwd=2)
text(median(df_tumor$c8_score), par("usr")[4]*0.9,
     labels=sprintf("median=%.2f", median(df_tumor$c8_score)),
     pos=4, cex=0.85, col="red")
dev.off()

# ----- 6. Summary -----------------------------------------------------------
message("[6/6] Writing summary ...")
fmt_km <- function(km) {
  if (km$skip) return(sprintf("SKIPPED (n=%d < 20)", km$n))
  sprintf("- N=%d (events=%d); KM log-rank **p=%.4g**; Cox HR(c8 continuous)=%.2f [%.2f-%.2f] p=%.4g",
          km$n, km$n_event, km$p, km$hr, km$hr_lo, km$hr_hi, km$hr_p)
}

summary_md <- sprintf("# Task #17 / T2.3 — TCGA-LUAD bulk c8 signature × OS / PFI

## Design
- c8 marker signature: same as Maynard #15 (UP = %s; DOWN = %s)
- TCGA-LUAD HiSeqV2 RSEM log2(TPM+1) bulk RNA-seq, %d primary tumor samples
- Per-sample c8 score = mean(z(UP)) - mean(z(DOWN))  (z = sample-wise standardized)
- Two tests per cohort split (all LUAD vs EGFR-mut subset):
  - **KM log-rank**: median split high/low c8
  - **Cox**: c8 score as continuous predictor (cohort HR)

## Cohort
- All primary LUAD: %d samples
- EGFR-mut subset (egfr_mutation_result=YES, or EGFR column nonempty): %d samples

## Results

### OS — All LUAD
%s

### PFI — All LUAD
%s

### OS — EGFR-mut LUAD
%s

### PFI — EGFR-mut LUAD
%s

## Interpretation
- This is the **definitive c8 figure** for the paper. N≈500 vs Maynard N=11.
- If KM p<0.05 in all-LUAD OR EGFR-mut subset: c8 signature has independent prognostic value.
- Cox HR > 1 with p<0.05: each unit increase in c8 score increases hazard, supporting the 'lineage-plastic / persister-like' interpretation.

## Caveat
TCGA-LUAD is mostly treatment-naive (surgery -> adjuvant; not EGFR-TKI-treated). c8 score may
still predict OS as a general aggressive-phenotype marker -- but the 'EGFR-TKI residual' claim
is best supported by Maynard scRNA + DepMap mechanistic data (Task #16).

## Files
- `per_sample_c8_clinical.tsv` — sample-level c8 + survival + EGFR
- `fig_c8_distribution.pdf`
- `fig_km_{os,pfi}_{all,egfr}.pdf`
",
paste(c8_up, collapse=","), paste(c8_dn, collapse=","),
nrow(df_tumor), nrow(df_tumor), nrow(df_egfr),
fmt_km(km_os_all), fmt_km(km_pfi_all),
fmt_km(km_os_egfr), fmt_km(km_pfi_egfr))

writeLines(summary_md, file.path(OUT, "summary.md"))
message("\n", summary_md)
