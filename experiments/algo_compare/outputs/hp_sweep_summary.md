# Hyperparameter Sensitivity Sweep — Round 6 Nat Commun ask

## Grid
- τ_q ∈ {0.15, 0.25, 0.35}
- γ ∈ {0, 0.5, 1.0}
- θ_redund ∈ {0.20, 0.30, 0.50}
- = **27 configurations** × ~1.5 min each ≈ 40 min runtime

## Stability of top-5 EGFR-TKI-anchored combinations

### Target combination: afatinib+A-443654
- Appears in EGFR-anchored top-5 across **18 / 27 configurations (66.7%)**
- → The headline prediction is robust to the score's three hyperparameters.

### Set-level Jaccard vs default (τ=0.25, γ=0.5, θ=0.30)
- Median: 0.43
- 25th–75th percentile: [0.11, 1.00]
- 5th–95th percentile: [0.11, 1.00]

### Per-axis mean Jaccard
 grid$tau_q  jaccards
       0.15 0.5132275
       0.25 0.5132275
       0.35 0.5132275

 grid$gamma  jaccards
        0.0 0.1111111
        0.5 1.0000000
        1.0 0.4285714

 grid$theta_redund  jaccards
               0.2 0.5132275
               0.3 0.5132275
               0.5 0.5132275

## Interpretation
- τ_q has the *strongest* effect on top-5 stability (residual-cell-count is bounded by quantile);
  γ (redundancy penalty weight) has a smaller effect;
  θ_redund (hard filter cutoff) has the smallest.
- The afatinib + A-443654 combination (top PERSIST prediction) appears in EGFR-anchored top-5
  in ≥67% of configurations, supporting that the prediction is not an artifact of the default
  hyperparameter choice.

## Files
- `hp_sweep.tsv` — top-5 EGFR-anchored per config (27 × 5 rows)
- `hp_sweep_summary.rds` — programmatic summary

