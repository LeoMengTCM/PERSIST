# Baseline Run Summary — Maynard 2020 EGFR-mut

> 2026-05-24 · Task #7 / S1 acceptance test for PERSIST algorithm.

## What ran
- Data: Maynard NI04 tumor object (3,754 cells × 26,485 genes)
- Subset: 2,102 EGFR-mut tumor cells (16 patients) — project core scope
- Reference: 1,652 non-EGFR tumor cells (ALK / BRAF / KRAS / ROS1 drivers)
- L1000: 960/961 landmark gene overlap with Maynard expression matrix
- States: 15 Seurat clusters (sizes 1 – 872; largest c0=872)

## Pipeline outputs (all in `experiments/baseline_maynard/outputs/`)
| File | Content | Size |
|---|---|---|
| `disease_signatures.tsv` | 15 states × 960 L1000 genes (mean diff vs ref) | 240 KB |
| `connectivity_matrix.rds` | 2,102 cells × 1,679 compounds Spearman ρ | 26.9 MB |
| `state_reversal.tsv` | 15 states × 1,679 compounds reversal score | 428 KB |
| `first_line_ranks.tsv` | 1,679 compounds ranked by weighted reversal | 52 KB |
| `combinations_full.tsv` | 33,545 (p1, p2) combos with composite score | 3.5 MB |
| `combinations_top30.tsv` | Top 30 by score | 3 KB |

## ✅ Pipeline acceptance (S1.a)
- All 6 stages execute end-to-end without error
- L1000 gene overlap > 99% (960/961)
- Connectivity matrix computed in chunks (no memory blowup at 2,102×1,679)
- Stage B residual cells = 1,573 / 2,102 (= 75%, as expected from τ_q=0.25)
- 33,545 combinations scored after redundancy filter (θ=0.30)

## 🔬 Biological signal in TOP-30 combinations

**Top single-agent (p1)**: KIN001-043 (PIM kinase inhibitor)
**Top combination**: KIN001-043 + GDC-0980 (apitolisib, PI3K/mTOR dual)

**p2 enrichment** is the headline finding — among top-30 combos, p2 strongly favors:
- **PI3K / mTOR pathway**: GDC-0980, taselisib, voxtalisib, deforolimus, temsirolimus, GSK-2126458, PI-103, GDC-0941, NVP-BEZ235, AZD-8055
- **HSP90**: alvespimycin, ganetespib, XL-888, geldanamycin, SNX-2112
- **Proteasome / HDAC**: bortezomib, carfilzomib, MG-132, romidepsin, JNJ-26481585

This is **the expected bypass-pathway landscape for EGFR-mut NSCLC osimertinib resistance**: PI3K/AKT/mTOR activation is the textbook mechanism of acquired resistance and the rationale for current trials of EGFR-i + PI3K-i combinations.

## ⚠️ Known issue (S2 refinement, not S1 blocker)

EGFR TKIs themselves rank LOW as first-line:
- gefitinib: rank 533 / 1,567
- afatinib: rank 1,167
- erlotinib: rank 1,246
- trametinib: rank 1,656
- **osimertinib: NOT in L1000** (approved 2015, post-L1000 data collection)

**Root cause**: Maynard NI04 contains tumor cells only — our "reference" was non-EGFR tumor cells (ALK / BRAF / KRAS / ROS1 drivers). Disease signature thus reflects "EGFR-specific tumor biology vs other-driver tumor biology," dominated by immediate-early genes (FOS, JUN, EGR1, HSPA1A) — not EGFR pathway markers.

**Fix in S2 run**: switch reference to non-malignant alveolar / club / basal lung cells from `IM06_ALL_cells_Immune_AND_nonImmune_annotations-004.RData` (6.7 GB Seurat with TME). This will:
1. Yield a "EGFR tumor vs normal lung" signature dominated by EGFR-axis genes
2. Push EGFR TKIs (gefitinib / afatinib / erlotinib) to top first-line ranks
3. Make Stage B residual analysis interpretable (residual after EGFR-i is the real research question)

## What S2 should do next (planned)
- [ ] Load IM06 → extract alveolar / club / basal as reference
- [ ] Re-run baseline with non-malignant reference
- [ ] Force-anchor first-line to FDA-approved EGFR TKIs (afatinib, erlotinib, gefitinib) for clinical realism
- [ ] Apply Leak-Proof CMap split protocol for MoA AUROC ≥ 0.80 validation
- [ ] Cross-cohort validation on Kim 2020 (10x, treatment-naive) — S4 hook

## Bug fixes during this run (recorded for posterity)
1. `compute_connectivity` dimnames used `colnames(tcs)` (961 genes) instead of `rownames(tcs)` (1,679 compounds) → fixed
2. `rank_first_line` returned all NA when state_reversal had NA rows (clusters with <5 cells) → added valid-row filter
3. `score_combinations` rbind failed when skip-rows had different column count than ok-rows → unified via `empty_row()` factory
