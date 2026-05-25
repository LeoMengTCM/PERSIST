# Task #17 / T2.3 — TCGA-LUAD bulk c8 signature × OS / PFI

## Design
- c8 marker signature: same as Maynard #15 (UP = LCN2,S100P,MUC20,MSLN,VGLL1,IGFBP3,PFKP,BPGM; DOWN = NKX2-1,SFTPB,NAPSA,FOS,EGR1)
- TCGA-LUAD HiSeqV2 RSEM log2(TPM+1) bulk RNA-seq, 515 primary tumor samples
- Per-sample c8 score = mean(z(UP)) - mean(z(DOWN))  (z = sample-wise standardized)
- Two tests per cohort split (all LUAD vs EGFR-mut subset):
  - **KM log-rank**: median split high/low c8
  - **Cox**: c8 score as continuous predictor (cohort HR)

## Cohort
- All primary LUAD: 515 samples
- EGFR-mut subset (egfr_mutation_result=YES, or EGFR column nonempty): 230 samples

## Results

### OS — All LUAD
- N=506 (events=183); KM log-rank **p=0.000187**; Cox HR(c8 continuous)=1.39 [1.21-1.61] p=6.139e-06

### PFI — All LUAD
- N=506 (events=206); KM log-rank **p=0.01608**; Cox HR(c8 continuous)=1.31 [1.14-1.51] p=0.0001672

### OS — EGFR-mut LUAD
- N=221 (events=91); KM log-rank **p=0.0003285**; Cox HR(c8 continuous)=1.53 [1.24-1.88] p=8.277e-05

### PFI — EGFR-mut LUAD
- N=221 (events=100); KM log-rank **p=0.01487**; Cox HR(c8 continuous)=1.29 [1.04-1.62] p=0.02318

## Interpretation
- This is the **definitive c8 figure** for the paper. N≈500 vs Maynard N=11.
- If KM p<0.05 in all-LUAD OR EGFR-mut subset: c8 signature has independent prognostic value.
- Cox HR > 1 with p<0.05: each unit increase in c8 score increases hazard, supporting the 'lineage-plastic / persister-like' interpretation.

## Caveat
TCGA-LUAD is mostly treatment-naive (surgery -> adjuvant; not EGFR-TKI-treated). c8 score may
still predict OS as a general aggressive-phenotype marker -- but the 'EGFR-TKI residual' claim
is best supported by Maynard scRNA + DepMap mechanistic data (Task #16).

## Files
- `per_sample_c8_clinical.tsv` — sample-level c8 + survival + EGFR
- `fig_c8_distribution.pdf`
- `fig_km_{os,pfi}_{all,egfr}.pdf`

