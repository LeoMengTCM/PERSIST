# PERSIST baseline v2 — Maynard 2020 EGFR-mut with TME reference

- IM06 source: 23261 total cells, 1359 non-malignant lung epi reference (216,926,19,43,155), 2102 EGFR-mut tumor test
- L1000 overlap: 960 / 961 landmark genes
- 15 cluster states (sizes: 6,474,21,6,1,643,951)
- EGFR TKI first-line ranks: trametinib=176; afatinib=247; cobimetinib=579; erlotinib=697; gefitinib=771
- Stage A top single-agent (any compound): **A-443654** (score 0.1580)
- Stage B+C: 32885 combinations scored
  - Overall top: **voxtalisib + withaferin-a** (composite 0.3097, residual=1578)
  - Best EGFR-TKI-anchored: **afatinib + A-443654** (composite 0.2386, residual=1578)

Outputs: `experiments/baseline_maynard_tme/outputs/`
