# Task #14 / T1.2 — scFOCAL-original vs PERSIST

## Setup
Same Maynard EGFR-mut cohort, same L1000, same 20 p1 candidates (5 forced EGFR TKIs + 15 algo-top).
- scFOCAL-original: score(p1,p2) = mean over cells of -ρ(cell, (T_p1+T_p2)/2)
- PERSIST: score(p1,p2) = α·R(patient,p1) + β·R_res(p1,p2) - γ·redund(p1,p2)

## Curated EGFR-i partner positive set in L1000 (n=47)
trametinib, selumetinib, cobimetinib, AZD-8330, binimetinib, A-443654, GSK-2110183, MK-2206, AZD-5363, buparlisib, voxtalisib, PI-103, GDC-0941, alpelisib, GSK-2126458, ZSTK-474, GDC-0980, OSI-027, torin-1, torin-2, AZD-8055, temsirolimus, NVP-AEW541, linsitinib, geldanamycin, withaferin-a, NVP-AUY922, BIIB-021, SNX-2112, paclitaxel, docetaxel, gemcitabine, etoposide, doxorubicin, irinotecan, lapatinib, neratinib, canertinib, PHA-665752, SU-11274, crizotinib, JNJ-38877605, saracatinib, palbociclib, dinaciclib, AT-7519, CGP-60474

## Results

| Metric | scFOCAL-original | PERSIST |
|---|---|---|
| Precision@30 overall (curated partners as p2) | 3/30 (10%) | 1/30 (3%) |
| Precision@30 EGFR-TKI-anchored | 6/30 (20%) | 7/30 (23%) |
| Top-30 with EGFR TKI as p1 | 0% | 0% |
| Top-30 overlap (combos in common) | 0 / 30 | (same) |
| Top-30 EGFR-anchored overlap | 12 / 30 | (same) |
| Cohen's kappa overall top-30 | -1.000 | (paired) |
| Cohen's kappa EGFR-TKI-anchored | -0.600 | (paired) |

## Top-5 scFOCAL-original (overall)
1. trovafloxacin + A-443654 (score 0.1883)
2. A-443654 + trovafloxacin (score 0.1883)
3. A-443654 + sarsagenin (score 0.1873)
4. A-443654 + zolpidem (score 0.1863)
5. A-443654 + GW-843682X (score 0.1851)

## Top-5 PERSIST (overall)
1. A-443654 + thiothixene (score 0.3659, n_res=378, top_state=c5)
2. A-443654 + ketorolac (score 0.3645, n_res=378, top_state=c5)
3. A-443654 + toremifene (score 0.3588, n_res=378, top_state=c5)
4. A-443654 + aliskiren (score 0.3508, n_res=378, top_state=c5)
5. A-443654 + alizapride (score 0.3502, n_res=378, top_state=c5)

## Top-5 scFOCAL-original (EGFR-TKI anchored)
1. afatinib + A-443654 (score 0.1736)
2. trametinib + A-443654 (score 0.1226)
3. afatinib + trovafloxacin (score 0.1043)
4. afatinib + alvocidib (score 0.0969)
5. afatinib + JNK-9L (score 0.0923)

## Top-5 PERSIST (EGFR-TKI anchored)
1. afatinib + A-443654 (score 0.2442, n_res=2102, top_state=c8)
2. trametinib + withaferin-a (score 0.2255, n_res=2081, top_state=c8)
3. trametinib + celastrol (score 0.2242, n_res=2081, top_state=c8)
4. afatinib + WZ-3105 (score 0.2224, n_res=2102, top_state=c8)
5. trametinib + trovafloxacin (score 0.1954, n_res=2081, top_state=c8)

## Interpretation
- **Low Cohen's kappa = methods make different predictions** (good — PERSIST is NOT a thin wrapper over scFOCAL).
- **Precision@30 comparison** tells the paper-defense story: if PERSIST > scFOCAL-original, residual-driven adds clinical relevance. If similar, both work.
- Top-30 with EGFR-TKI as p1: indicates whether each method spontaneously promotes clinical first-line drugs.

## Files
- `metrics.tsv` — quantitative comparison
- `top30_scfocal_{original,R}.tsv` — overall top-30 from each method
- `top30_egfr_scfocal_{original,R}.tsv` — EGFR-TKI-anchored top-30
- `scfocal_original_combos.tsv` — full original scorer output (sorted)
- `curated_partners.tsv` — positive set + L1000 availability

