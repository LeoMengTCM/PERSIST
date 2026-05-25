# Reproduction Guide

Step-by-step instructions to reproduce all results in the PERSIST manuscript from raw public data.

> **Hardware**: tested on a 16-core M-series Mac with 32 GB RAM. Maynard Stage A connectivity peaks ~12 GB; Kim 2020 (10x, 200k cells) peaks ~50 GB and needs ≥64 GB. All other steps fit in 16 GB.
>
> **Wall-clock estimate**: full pipeline from raw data to all figures ~2–4 hours, dominated by Maynard Stage A connectivity (~45 min) and Kim 2020 load (~30 min).

---

## 0. Environment

```bash
# R 4.3.2+
Rscript install_deps.R

# scFOCAL upstream package must also be installed manually
# (provides LINCS L1000 bundle: LINCS.ResponseSigs, L1000_compounds, L1000_genes)
# See https://www.nature.com/articles/...  (Suter et al. 2026) for installation.
```

Create the local data directory tree (matches `R/persist/io.R` defaults):

```bash
mkdir -p data/external/{maynard2020/objects,kim2020-GSE131907,lambrechts2018,karaayvaz2018,wu2021,tcga_luad,tcga_brca,depmap_prism}
```

The repo is configured to read from `.pipeline/data/external/...` (the path the project was developed in). Either:
- create a symlink: `ln -s "$(pwd)/data" .pipeline/data`, **or**
- edit the `path =` defaults in `R/persist/io.R`.

---

## 1. Data downloads

| # | Cohort | Source | File | Size |
|---|---|---|---|---|
| 1 | Maynard 2020 NSCLC | [Synapse syn21041850](https://www.synapse.org/#!Synapse:syn21041850) (NI04 + IM06 RData objects) | `NI04_tumor_seurat_object.RData`, `IM06_ALL_cells_*-004.RData` | ~7 GB |
| 2 | Lambrechts 2018 NSCLC | [ArrayExpress E-MTAB-6149](https://www.ebi.ac.uk/biostudies/arrayexpress/studies/E-MTAB-6149) | per-patient count matrices | ~3 GB |
| 3 | Kim 2020 NSCLC | [GEO GSE131907](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE131907) | `GSE131907_Lung_Cancer_raw_UMI_matrix.rds.gz`, `..._cell_annotation.txt.gz` | ~5 GB compressed |
| 4 | Karaayvaz 2018 TNBC | [GEO GSE118389](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE118389) | `GSE118389_norm_data.txt.gz` | ~250 MB |
| 5 | Wu 2021 TNBC | [GEO GSE176078](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE176078) | 10x sparse mtx + metadata | ~2 GB |
| 6 | TCGA-LUAD | [UCSC Xena](https://xenabrowser.net/datapages/?cohort=TCGA%20Lung%20Adenocarcinoma) | `TCGA-LUAD.htseq_fpkm-uq.tsv`, `TCGA-LUAD.GDC_phenotype.tsv`, `TCGA-LUAD.survival.tsv` | ~500 MB |
| 7 | TCGA-BRCA | [UCSC Xena](https://xenabrowser.net/datapages/?cohort=TCGA%20Breast%20Cancer) | analogous TSVs | ~600 MB |
| 8 | DepMap PRISM 19Q4 | [depmap.org](https://depmap.org/portal/download/) | `primary-screen-replicate-collapsed-logfold-change.csv`, `primary-screen-replicate-collapsed-treatment-info.csv`, `sample_info.csv`, `OmicsSomaticMutations.csv` | ~150 MB |
| 9 | LINCS L1000 | bundled with the **scFOCAL** R package | — (loaded via `load_lincs_tcs()`) | n/a |

For each cohort, follow the original platform's terms-of-use. We do not redistribute any of these datasets.

---

## 2. Pipeline execution

Each step can be run independently once its inputs are in place. Outputs go to `experiments/<exp_name>/outputs/`.

### 2.1 Baseline — Maynard EGFR-mutant NSCLC (canonical run)

```r
setwd("experiments/baseline_maynard_tme")
source("run_baseline_v2.R")     # full Stage A+B+C, ~45 min
# Then for any subsequent re-runs of Stage B/C only:
source("rerun_stageBC.R")       # ~2 min, reuses cached connectivity_matrix.rds
```

**Outputs** (used in Figures 1–3 of the manuscript):
- `combinations_full.tsv` — all 13,014 first-line × partner combination scores
- `top30.tsv` — top-30 ranked combinations
- `egfr_tki_top20.tsv` — top-20 combinations anchored on EGFR-TKI first-line
- `connectivity_matrix.rds` — cached (~13 MB; regenerable)
- `residual_summary.tsv` — per–first-line residual fractions and dominant cluster
- `first_line_ranking.tsv` — patient-weighted Stage A rankings

### 2.2 Algorithm comparison — scFOCAL vs PERSIST

```r
setwd("experiments/algo_compare")
source("run_persist_vs_baseline.R")   # 0/30 overlap analysis
source("run_permutation_null.R")      # 1000-iter null on 13,014-pair intersection
source("run_hp_sweep.R")               # sensitivity to top-K and τ-percentile choices
```

**Outputs** (Manuscript §3.4):
- `overlap_top30.tsv` — set intersection
- `permutation_null.tsv` — null distribution and observed-vs-null percentile
- `hp_sweep_summary.tsv` — Spearman ρ between rankings under different hyperparameter settings

### 2.3 Robustness — leave-TH185-out

```r
setwd("experiments/leave_th185_out")
source("run.R")          # ~30 min
```

**Outputs** (§3.5): Stage A ranking ρ before/after dropping patient TH185; per-combination effect on top-30.

### 2.4 Cross-cohort transfer

```r
setwd("experiments/cross_cohort_lambrechts")
source("run.R")          # Lambrechts NSCLC vs Maynard
setwd("../cross_cohort_kim2020")
source("run_v3.R")        # Kim 2020 NSCLC vs Maynard (this is the memory-heavy one)
```

**Outputs** (§3.6): cross-cohort Spearman ρ on first-line rankings.

### 2.5 TCGA-LUAD survival of c8 signature

```r
setwd("experiments/tcga_luad_c8")
source("run_tcga_c8_km.R")
```

**Outputs** (Figure 4, §3.7):
- `fig_km_os_all.pdf`, `fig_km_os_egfr.pdf` — KM curves
- `summary.md` — Cox HR + log-rank p-values
- `per_sample_c8_clinical.tsv` — per-sample c8 score + clinical metadata

### 2.6 TCGA-BRCA c8 (orthogonal context)

```r
setwd("experiments/tcga_brca_c8")
source("run.R")
```

### 2.7 DepMap PRISM AKT-i selectivity

```r
setwd("experiments/depmap_prism_v1")
source("run_v1_akti_egfrmut.R")
```

**Outputs** (§3.7, Figure 5): AKT inhibitor class-level sign test, 9/11 concordant, one-tailed p = 0.033.

### 2.8 TNBC application

```r
setwd("experiments/karaayvaz_tnbc")
source("run.R")
setwd("../wu2021_tnbc_xref")
source("run.R")
```

**Outputs** (§3.8): cross-cohort Spearman ρ = 0.71; olaparib + PI3K-i appears in top-10 PARP-anchored combinations in both cohorts.

### 2.9 Final figures

```r
setwd("/path/to/repo/root")
source("scripts/make_figures.R")    # writes assets/figures/Fig{1..7}.{pdf,png}
```

---

## 3. Expected outputs vs manuscript

| Manuscript element | Producing script | Expected output |
|---|---|---|
| Figure 1 (Pipeline schema) | hand-drawn / `make_figures.R` | `assets/figures/Fig1_pipeline.{pdf,png}` |
| Figure 2 (Residual cluster identity) | `baseline_maynard_tme/rerun_stageBC.R` + `make_figures.R` | `Fig2_residual_clusters.pdf` |
| Figure 3 (scFOCAL vs PERSIST overlap + null) | `algo_compare/run_*.R` | `Fig3_overlap_null.pdf` |
| Figure 4 (TCGA-LUAD c8 survival) | `tcga_luad_c8/run_tcga_c8_km.R` | `Fig4_tcga_c8_survival.pdf` |
| Figure 5 (DepMap AKT-i) | `depmap_prism_v1/run_v1_akti_egfrmut.R` | `Fig5_depmap_akti.pdf` |
| Figure 6 (TNBC cross-cohort) | `karaayvaz_tnbc/run.R` + `wu2021_tnbc_xref/run.R` | `Fig6_tnbc_xcohort.pdf` |
| Figure 7 (Top combinations summary) | `make_figures.R` | `Fig7_top_combos.pdf` |
| Table 1 (Top-30 EGFR-mut NSCLC combos) | `baseline_maynard_tme/...` | `top30.tsv` |
| Table 2 (Class-level DepMap AKT-i) | `depmap_prism_v1/...` | `akti_egfrmut_signtest.tsv` |

---

## 4. Troubleshooting

- **Maynard Seurat object fails to load with v5**: `R/persist/io.R` bypasses `UpdateSeuratObject` and uses `slot()` directly. If this still fails, ensure `SeuratObject >= 4.1` and `Seurat >= 4.0`.
- **Kim 2020 RDS download is double-gzipped**: handled by `load_kim2020()`, which uses `gunzip -c` to produce the inner RDS. Needs ~24 GB free disk for the intermediate file.
- **`scFOCAL` package not found**: the LINCS L1000 bundle is a dataset shipped inside the upstream scFOCAL R package (Suter *et al.* 2026). You must install scFOCAL before running anything in `experiments/`.
- **OOM during Kim 2020 transfer**: this cohort has ~200k cells; we used a server with 128 GB. If you have less, sub-sample to EGFR-mut tumor cells before scoring (see `run_v3.R` for the sub-sampling pattern).

---

## 5. Citation

See `README.md` for the citation block. Please also cite the upstream **scFOCAL** (Suter *et al.* *Nat. Commun.* 2026) and **LINCS L1000** (Subramanian *et al.* *Cell* 2017).
