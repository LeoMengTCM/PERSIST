# Task #16 / T1.4 / V1 — DepMap PRISM AKT-i × EGFR-mut NSCLC

## Design
- Source: PRISM Repurposing Secondary Screen 19Q4 (Corsello et al. Nat Cancer 2020)
- Cell lines: 105 NSCLC (primary_tissue=lung) in PRISM
  - **7 EGFR-MUT** (activating: exon-19 del / L858R / L861Q / G719 / S768I / T790M)
  - **95 EGFR-WT**
- Drugs tested: 10 AKT-i + 6 EGFR-TKI (sanity check)
- Test: per-compound Wilcoxon AUC (MUT vs WT); AUC lower = more sensitive

## Headline result
- **AKT-i with significantly lower AUC in EGFR-MUT** (per-compound Wilcoxon p<0.05): 1 / 11
- EGFR-TKI sanity check (expected lower AUC in MUT): 4 / 6
- **Direction-consistency sign test** (count AKT-i with MUT_median < WT_median): **9 / 11, binom p = 0.03271**
- EGFR-TKI direction-consistency sign test: 6 / 6, binom p = 0.01562
- **Pooled AKT-i Wilcoxon** (all compounds × lines pooled MUT vs WT): W=27046, **p = 0.05158**

## Per-compound table
    compound    class n_mut n_wt median_auc_mut median_auc_wt    delta_auc
   CCT128930    AKT_i     5   83      0.8913188     0.9825377 -0.091218912
      ONC201    AKT_i     7   88      0.8648656     0.9096773 -0.044811712
 palomid-529    AKT_i     5   75      0.9890993     1.1324564 -0.143357085
  GSK2110183    AKT_i     7   88      0.8957797     0.9386882 -0.042908465
    GDC-0068    AKT_i     7   87      0.9343892     1.0056687 -0.071279488
     MK-2206    AKT_i     7   88      0.8849797     0.8691322  0.015847523
    A-674563    AKT_i     6   81      0.7646634     0.7838526 -0.019189202
     AZD5363    AKT_i     7   83      0.8859067     0.9298513 -0.043944560
 triciribine    AKT_i     7   85      0.7981982     0.8467960 -0.048597814
      AT7867    AKT_i     4   66      1.1713059     1.1854067 -0.014100812
  uprosertib    AKT_i     7   88      0.8367688     0.8307629  0.006005869
 dacomitinib EGFR_TKI     7   88      0.6229107     0.8812315 -0.258320796
    afatinib EGFR_TKI     5   73      0.7067640     0.8534819 -0.146717841
   gefitinib EGFR_TKI     4   71      0.6541135     0.9290935 -0.274979998
 osimertinib EGFR_TKI     7   87      0.7976365     0.9256138 -0.127977357
   erlotinib EGFR_TKI     7   82      0.9203306     0.9914589 -0.071128293
   lapatinib EGFR_TKI     7   81      0.9607845     0.9707589 -0.009974461
            p status
 0.0041575916     ok
 0.0518401081     ok
 0.1467910920     ok
 0.2287022314     ok
 0.4539178056     ok
 0.6952507148     ok
 0.7062559621     ok
 0.7176729427     ok
 0.7237670153     ok
 0.7710695949     ok
 0.7811820854     ok
 0.0004702306     ok
 0.0051931338     ok
 0.0112531370     ok
 0.0149357991     ok
 0.0551100326     ok
 0.8730626405     ok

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

