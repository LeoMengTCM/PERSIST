# Task #20 / T2.6 — Karaayvaz 2018 TNBC scRNA pipeline run

## Cohort
- 6 TNBC patients (PT039, PT058, PT081, PT084, PT089, PT126), 1,189 cells, Smart-seq2
- Marker-based cell-type call:
  - epithelial (test, putative tumor): 743 cells
  - immune + stromal + endothelial (reference): 413 cells
- K-means k=8 clustering on PCA[1:15] of top-2000-variable genes among epi cells

## Stage A — first-line (top 15)
         compound reversal_score
      GSK-2126458      0.1811298
       epirubicin      0.1790135
       NVP-BEZ235      0.1781200
      doxorubicin      0.1777960
          torin-2      0.1745648
         STA-5326      0.1730615
     daunorubicin      0.1595538
     mocetinostat      0.1567409
       WYE-125132      0.1557066
     pitavastatin      0.1475534
      floxuridine      0.1463547
 ingenol-mebutate      0.1456290
         GDC-0980      0.1455689
       entinostat      0.1450330
          TAS-103      0.1449319

## Cross-cancer first-line rank stability
- Spearman ρ all compounds (TNBC vs NSCLC): **0.364**
- Spearman ρ top-50: **0.368**

(Pre-registered S4 threshold ρ ≥ 0.5 — **does not meet** pre-registered S4 threshold on top-50)

## Stage B+C — TNBC-anchored top 10 (chemo / PARP first-line)
          p1                     p2     score n_residual residual_top_state
   docetaxel               STA-5326 0.3228881        711                 c6
 doxorubicin               STA-5326 0.3126347        498                 c6
 gemcitabine               AZD-8055 0.3114435        685                 c6
 doxorubicin fluticasone-propionate 0.3058367        498                 c6
 gemcitabine               zolpidem 0.3055522        685                 c6
 doxorubicin                HMN-214 0.3028726        498                 c6
    olaparib             NVP-BEZ235 0.3013896        714                 c6
    olaparib            GSK-2126458 0.2975350        714                 c6
 doxorubicin           pimavanserin 0.2949011        498                 c6
 gemcitabine             WYE-125132 0.2948421        685                 c6

## Cross-cancer top-30 combination overlap
- |top-30 NSCLC ∩ top-30 TNBC| = 0 / 30

## Interpretation
- If cross-cancer Stage A ρ_top50 > 0.5: PERSIST replicates across two cancers,
  framework generalizable.
- If TNBC top-30 combinations include TNBC-specific picks (e.g., olaparib-related
  for BRCA-mut, paclitaxel-anchored bypass): mechanism-aware framework recovers
  TNBC-relevant biology distinct from EGFR-NSCLC.

## Files
- disease_signatures.tsv / state_reversal.tsv / first_line_ranks.tsv
- combinations_full.tsv / combinations_anchor_top20.tsv
- connectivity_matrix.rds

