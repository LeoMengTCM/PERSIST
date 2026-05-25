# Cross-cohort validation — Lambrechts 2018 (S4)

## Cohort
- Reference: 1924 non-malignant lung epithelial (Alveolar + Epi from Lambrechts)
- Test: 7447 tumor cells (treatment-naive LUAD + LUSC)
- L1000 overlap (Ensembl→HGNC mapped): 958 / 961 landmark genes

## S4 acceptance — Spearman ρ Maynard ↔ Lambrechts first-line ranks
| Scope | Compounds | Spearman ρ |
|---|---|---|
| All compounds | 1679 | **0.514** |
| Maynard top-50 | 50 | **0.422** |
| Maynard top-100 | 100 | **0.414** |

Threshold S4: ρ ≥ 0.5 on top-50 → ❌ FAIL

## EGFR TKI ranks in Lambrechts
- trametinib: rank 3 in Lambrechts
- cobimetinib: rank 13 in Lambrechts
- erlotinib: rank 216 in Lambrechts
- afatinib: rank 324 in Lambrechts
- gefitinib: rank 375 in Lambrechts

Outputs: `experiments/cross_cohort_lambrechts/outputs/`
