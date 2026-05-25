# Task #21 / T2.7 — Wu 2021 TNBC × Karaayvaz 2018 TNBC cross-cohort transfer

## Setup
- Wu 2021 EMBO J GSE176078: 10x Chromium 3' v3, 26 BC samples, this analysis uses
  10 TNBC patients, 10,836 Cancer Epithelial + ~5,000 non-malignant reference
- Karaayvaz 2018 (from run_012, T2.6): Smart-seq2, 6 TNBC patients, 743 epi + 413 ref
- Both within-TNBC; different platforms → tests platform + cohort robustness within
  the same cancer subtype (analogous to Maynard ↔ Lambrechts within NSCLC)

## Stage A — first-line top 15 (Wu 2021 TNBC)
     compound reversal_score
  GSK-2126458      0.2676577
     GDC-0980      0.2508146
  PF-04691502      0.2449391
   NVP-BEZ235      0.2404265
   WYE-125132      0.2230798
      torin-2      0.2218848
      torin-1      0.2206569
    taselisib      0.2174155
     GDC-0941      0.2107955
       PI-103      0.2097816
 mocetinostat      0.2048764
     ZSTK-474      0.2039884
     AP-26113      0.2031756
      PKI-179      0.2000381
      TAK-733      0.1971775

## Cross-cohort first-line ranking transfer
- Spearman ρ all compounds (Karaayvaz vs Wu 2021): **0.690**
- Spearman ρ Karaayvaz top-50: **0.182**
- Threshold (same-cancer cross-cohort): ρ ≥ 0.5
- Status: all=PASS, top-50=MISS (< 0.5)

## Interpretation
- ρ_all >= 0.5: framework within-TNBC transferable across platforms
- ρ_top50 >= 0.5: top picks reproducible

If both pass: within-TNBC transfer demonstrated → Nat Commun reviewer gap #1 closed.
If only ρ_all passes: framework averages out across cohorts but specific top picks
  may differ → honest finding, paper claim limited to global ranking transfer.

## Files
- disease_signatures.tsv, first_line_ranks_wu.tsv

