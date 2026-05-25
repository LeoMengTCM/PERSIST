# Task #19 / T2.5 — TCGA-BRCA TNBC c8 signature × OS / PFI

## Design
- Same c8 marker signature defined on Maynard EGFR-mut NSCLC (UP=LCN2,S100P,MUC20,MSLN,VGLL1,IGFBP3,PFKP,BPGM; DOWN=NKX2-1,SFTPB,NAPSA,FOS,EGR1)
- TCGA-BRCA HiSeqV2 RSEM log2(TPM+1) bulk RNA-seq, 1097 primary tumors
- TNBC subset (ER-/PR-/HER2-): 123 samples
- KM median split + Cox c8 continuous on OS and PFI

## Results

### All BRCA
- OS: - N=1094 events=151; KM log-rank **p=0.01152**; Cox HR(c8 continuous)=1.19 [0.96-1.47] p=0.1062
- PFI: - N=1094 events=145; KM log-rank **p=0.01026**; Cox HR(c8 continuous)=1.25 [1.00-1.55] p=0.05153

### TNBC subset
- OS: - N=123 events=19; KM log-rank **p=0.06562**; Cox HR(c8 continuous)=0.89 [0.52-1.52] p=0.6694
- PFI: - N=123 events=23; KM log-rank **p=0.03445**; Cox HR(c8 continuous)=0.80 [0.49-1.29] p=0.3577

## Interpretation
- If KM p<0.05 + HR>1 in TNBC: c8 lineage-plastic signature is prognostic across
  EGFR-NSCLC + TNBC, supporting a cross-cancer biology claim.
- This is the **fastest generalization figure** for a Nat Commun upgrade.

## Files
- per_sample_c8_clinical.tsv
- fig_km_{os,pfi}_{all,tnbc}.pdf

