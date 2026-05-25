# experiments/tcga_brca_c8/run.R
#
# Task #19 / T2.5 — Second-cancer generalization Stage A.
# Test c8 marker signature (defined on Maynard EGFR-mut NSCLC) in TCGA-BRCA:
#   - All BRCA (~1100 primary tumors)
#   - TNBC subset (ER-, PR-, HER2-) ~150-200 samples
# Median-split KM on OS / PFI + Cox HR (c8 continuous).
#
# Rationale: if c8 signature is prognostic in BRCA / TNBC, the lineage-plastic
# persister state generalizes beyond EGFR-mut NSCLC — supporting Nat Commun
# framing as "framework with cross-cancer signature applicability."

setwd("/Volumes/Leo/0522虚拟细胞")
suppressPackageStartupMessages({
  library(survival)
})

OUT <- "experiments/tcga_brca_c8/outputs"
DAT <- ".pipeline/data/external/tcga_brca"
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

# ----- 1. Load TCGA-BRCA ----------------------------------------------------
message("[1/6] Loading TCGA-BRCA expression + survival + clinical ...")
expr <- as.matrix(read.table(gzfile(file.path(DAT, "HiSeqV2.gz")),
                              sep="\t", header=TRUE, row.names=1, check.names=FALSE,
                              stringsAsFactors=FALSE))
mode(expr) <- "numeric"
message(sprintf("  expr: %d genes x %d samples", nrow(expr), ncol(expr)))

surv <- read.table(file.path(DAT, "BRCA_survival.txt"),
                   sep="\t", header=TRUE, stringsAsFactors=FALSE,
                   na.strings=c("", "NA"))
clin <- read.table(file.path(DAT, "BRCA_clinicalMatrix"),
                   sep="\t", header=TRUE, stringsAsFactors=FALSE,
                   na.strings=c("", "NA"), quote="", comment.char="", fill=TRUE)
message(sprintf("  survival: %d rows | clinical: %d cols", nrow(surv), ncol(clin)))

# ----- 2. c8 signature score per sample -------------------------------------
message("[2/6] Computing c8 signature score per sample ...")
c8_up <- intersect(c("LCN2","S100P","MUC20","MSLN","VGLL1","IGFBP3","PFKP","BPGM"),
                   rownames(expr))
c8_dn <- intersect(c("NKX2-1","SFTPB","NAPSA","FOS","EGR1"),
                   rownames(expr))
message(sprintf("  UP genes: %d (%s)", length(c8_up), paste(c8_up,collapse=",")))
message(sprintf("  DOWN genes: %d (%s)", length(c8_dn), paste(c8_dn,collapse=",")))

expr_z <- t(apply(expr[c(c8_up, c8_dn), ], 1, scale))
colnames(expr_z) <- colnames(expr)
c8_score <- colMeans(expr_z[c8_up, , drop=FALSE], na.rm=TRUE) -
            colMeans(expr_z[c8_dn, , drop=FALSE], na.rm=TRUE)
names(c8_score) <- colnames(expr)

# ----- 3. Merge clinical + receptor classification --------------------------
message("[3/6] Merging clinical + classifying TNBC subset ...")
df <- data.frame(sample=names(c8_score), c8_score=c8_score, stringsAsFactors=FALSE)
df <- merge(df, surv, by="sample", all.x=TRUE)

key_col <- if ("sampleID" %in% colnames(clin)) "sampleID" else colnames(clin)[1]
# Pull receptor status — common names in TCGA-BRCA Xena
receptor_cols <- intersect(c("ER_Status_nature2012","PR_Status_nature2012",
                              "HER2_Final_Status_nature2012",
                              "PAM50Call_RNAseq",
                              "breast_carcinoma_estrogen_receptor_status",
                              "breast_carcinoma_progesterone_receptor_status",
                              "lab_proc_her2_neu_immunohistochemistry_receptor_status"),
                            colnames(clin))
message(sprintf("  receptor columns found: %s", paste(receptor_cols, collapse=", ")))
clin_sub <- clin[, c(key_col, receptor_cols, "pathologic_stage",
                     "age_at_initial_pathologic_diagnosis", "gender"), drop=FALSE]
colnames(clin_sub)[1] <- "sample"
df <- merge(df, clin_sub, by="sample", all.x=TRUE)

# Filter primary tumors
df$sample_type <- substr(df$sample, 14, 15)
df_tumor <- df[df$sample_type == "01", ]
df_tumor$OS.time <- as.numeric(df_tumor$OS.time)
df_tumor$OS <- as.integer(df_tumor$OS)
df_tumor$PFI.time <- as.numeric(df_tumor$PFI.time)
df_tumor$PFI <- as.integer(df_tumor$PFI)
message(sprintf("  primary tumors: %d", nrow(df_tumor)))

# TNBC classification — prefer nature2012 columns which are normalized
classify_tnbc <- function(d) {
  er <- if ("ER_Status_nature2012" %in% colnames(d)) d$ER_Status_nature2012
        else d[["breast_carcinoma_estrogen_receptor_status"]]
  pr <- if ("PR_Status_nature2012" %in% colnames(d)) d$PR_Status_nature2012
        else d[["breast_carcinoma_progesterone_receptor_status"]]
  her2 <- if ("HER2_Final_Status_nature2012" %in% colnames(d)) d$HER2_Final_Status_nature2012
          else d[["lab_proc_her2_neu_immunohistochemistry_receptor_status"]]
  is_neg <- function(v) tolower(v) == "negative"
  tnbc <- is_neg(er) & is_neg(pr) & is_neg(her2)
  tnbc[is.na(tnbc)] <- FALSE
  tnbc
}
df_tumor$is_tnbc <- classify_tnbc(df_tumor)
message(sprintf("  TNBC (ER-/PR-/HER2-): %d / %d", sum(df_tumor$is_tnbc), nrow(df_tumor)))

# Save merged
write.table(df_tumor, file.path(OUT, "per_sample_c8_clinical.tsv"),
            sep="\t", quote=FALSE, row.names=FALSE)

# ----- 4. KM analyses --------------------------------------------------------
message("[4/6] KM analyses ...")
run_km <- function(d, time_col, event_col, label) {
  d <- d[!is.na(d[[time_col]]) & !is.na(d[[event_col]]), ]
  if (nrow(d) < 20) return(list(skip=TRUE, n=nrow(d)))
  d$high_c8 <- d$c8_score > median(d$c8_score, na.rm=TRUE)
  sf <- survfit(Surv(d[[time_col]], d[[event_col]]) ~ high_c8, data=d)
  sd <- survdiff(Surv(d[[time_col]], d[[event_col]]) ~ high_c8, data=d)
  p <- 1 - pchisq(sd$chisq, df=length(sd$n)-1)
  cox <- coxph(Surv(d[[time_col]], d[[event_col]]) ~ c8_score, data=d)
  cs <- summary(cox)
  list(skip=FALSE, n=nrow(d), n_event=sum(d[[event_col]]==1),
       sf=sf, sd=sd, p=p,
       hr=cs$coefficients["c8_score","exp(coef)"],
       hr_p=cs$coefficients["c8_score","Pr(>|z|)"],
       hr_lo=cs$conf.int["c8_score","lower .95"],
       hr_hi=cs$conf.int["c8_score","upper .95"],
       d_used=d, label=label)
}

km_os_all  <- run_km(df_tumor,                "OS.time",  "OS",  "All BRCA — OS")
km_pfi_all <- run_km(df_tumor,                "PFI.time", "PFI", "All BRCA — PFI")
km_os_tnbc <- run_km(df_tumor[df_tumor$is_tnbc, ], "OS.time", "OS", "TNBC — OS")
km_pfi_tnbc<- run_km(df_tumor[df_tumor$is_tnbc, ], "PFI.time","PFI","TNBC — PFI")

report <- function(km) {
  if (km$skip) return(sprintf("  [SKIP n=%d]", km$n))
  sprintf("  %s: n=%d events=%d | KM p=%.4g | Cox HR=%.2f [%.2f-%.2f] p=%.4g",
          km$label, km$n, km$n_event, km$p, km$hr, km$hr_lo, km$hr_hi, km$hr_p)
}
message(report(km_os_all))
message(report(km_pfi_all))
message(report(km_os_tnbc))
message(report(km_pfi_tnbc))

# ----- 5. Figures ------------------------------------------------------------
message("[5/6] Plotting KM figures ...")
plot_km <- function(km, fn) {
  if (km$skip) return(NULL)
  pdf(fn, width=7, height=5)
  d <- km$d_used
  plot(km$sf, col=c("steelblue","red"), lwd=2,
       xlab="Time (days)", ylab="Survival probability",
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
plot_km(km_os_tnbc, file.path(OUT, "fig_km_os_tnbc.pdf"))
plot_km(km_pfi_tnbc,file.path(OUT, "fig_km_pfi_tnbc.pdf"))

# ----- 6. Summary ------------------------------------------------------------
message("[6/6] Writing summary ...")
fmt_km <- function(km) {
  if (km$skip) return(sprintf("SKIPPED (n=%d < 20)", km$n))
  sprintf("- N=%d events=%d; KM log-rank **p=%.4g**; Cox HR(c8 continuous)=%.2f [%.2f-%.2f] p=%.4g",
          km$n, km$n_event, km$p, km$hr, km$hr_lo, km$hr_hi, km$hr_p)
}

summary_md <- sprintf("# Task #19 / T2.5 — TCGA-BRCA TNBC c8 signature × OS / PFI

## Design
- Same c8 marker signature defined on Maynard EGFR-mut NSCLC (UP=%s; DOWN=%s)
- TCGA-BRCA HiSeqV2 RSEM log2(TPM+1) bulk RNA-seq, %d primary tumors
- TNBC subset (ER-/PR-/HER2-): %d samples
- KM median split + Cox c8 continuous on OS and PFI

## Results

### All BRCA
- OS: %s
- PFI: %s

### TNBC subset
- OS: %s
- PFI: %s

## Interpretation
- If KM p<0.05 + HR>1 in TNBC: c8 lineage-plastic signature is prognostic across
  EGFR-NSCLC + TNBC, supporting a cross-cancer biology claim.
- This is the **fastest generalization figure** for a Nat Commun upgrade.

## Files
- per_sample_c8_clinical.tsv
- fig_km_{os,pfi}_{all,tnbc}.pdf
",
paste(c8_up, collapse=","), paste(c8_dn, collapse=","),
nrow(df_tumor), sum(df_tumor$is_tnbc),
fmt_km(km_os_all), fmt_km(km_pfi_all),
fmt_km(km_os_tnbc), fmt_km(km_pfi_tnbc))

writeLines(summary_md, file.path(OUT, "summary.md"))
message("\n", summary_md)
