# Task #18 — Leave-TH185-Out Stage A Sensitivity

## Setup
Reviewer Round-2 concern: c8 cluster is 99.3% from patient TH185 (951/958 c8 cells).
This re-runs Stage A + Stage B/C on the Maynard EGFR-mut cohort with TH185
**excluded**. If the framework's top predictions hold in the remaining 15 patients
× 1,144 cells, the conclusion is single-patient-robust.

## Cohort

- EGFR-mut tumor cells dropped: 958 (TH185)
- EGFR-mut tumor cells kept: 1144 (across 15 patients)
- Reference cells (non-malignant lung epi) kept: 1359 (unchanged)
- Connectivity matrix reused from full cohort (row-subset), saving 20 min

## Stage A — First-line ranking stability

- **Spearman ρ all compounds (full vs lo-TH185)**: 0.711
- **Spearman ρ top-50 (full vs lo-TH185)**: 0.601

### EGFR TKI ranks (full → lo-TH185)
   compound rank_full rank_lo185
 trametinib       176         15
   afatinib       247        320

## Stage B + C — Top EGFR-TKI-anchored combination

- afatinib + A-443654 (the published EGFR-TKI + IGF-AKT-bypass pair):
  - lo-TH185 score: 0.1748
  - lo-TH185 overall rank: 2025
  - lo-TH185 EGFR-anchored rank: NA

If still in top 5 EGFR-anchored, the prediction is single-patient-robust.

## Top 5 EGFR-anchored (lo-TH185)
          p1           p2     score n_residual residual_top_state
  trametinib withaferin-a 0.2331014       1118                 c5
  trametinib     QL-XI-92 0.2201426       1118                 c5
  trametinib      estriol 0.2125366       1118                 c5
 cobimetinib      MK-5108 0.2116989       1121                 c5
    afatinib      WZ-3105 0.2109050       1143                 c5

## Interpretation
- Top-50 Spearman ρ 0.601 indicates pipeline ranking is moderately robust to TH185 removal.
- afatinib + A-443654 EGFR-anchored rank NA after removal → the combination
  prediction is potentially primarily a function of TH185's expression profile.

## Files
- `first_line_ranks_lo185.tsv`
- `combinations_full_lo185.tsv`
- `combinations_egfr_top_lo185.tsv`

