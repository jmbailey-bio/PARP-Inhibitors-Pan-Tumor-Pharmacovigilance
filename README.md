# Comparative Pharmacovigilance and FDA Label Alignment of PARP Inhibitors Across Solid Tumors

Not yet passed internal AI review.

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24937843.svg)](https://doi.org/10.5281/zenodo.24937843)

**Author:** Jacob M. Bailey, Independent Researcher (ORCID: [0009-0000-6433-5772](https://orcid.org/0009-0000-6433-5772))  
**DOI:** [10.5281/zenodo.24937843](https://doi.org/10.5281/zenodo.24937843)  
**Repository:** [https://github.com/jmbailey-bio/PARP-Inhibitors-Pan-Tumor-Pharmacovigilance](https://github.com/jmbailey-bio/PARP-Inhibitors-Pan-Tumor-Pharmacovigilance)  
**License:** MIT

An open-science, four-pillar pharmacovigilance and regulatory alignment study comparing all four FDA-approved PARP inhibitors (olaparib, niraparib, rucaparib, and talazoparib) across ovarian, breast, prostate, and pancreatic cancers using exclusively unlimited, live public biomedical APIs (ClinicalTrials.gov API v2, Open Targets Platform GraphQL v4, and NIH DailyMed SPL XML v2 — zero OpenFDA API dependencies).

## Key Empirical Findings

1. **Pillar 1 — Active-Indication Phase 3 ClinicalTrials.gov Registry Synthesis (16 Posted RCTs, *N* = 9,591; + 2 Unposted Anchors):** Across 12 placebo- or matched ARPI-backbone trials (*N* = 8,097, including AMPLITUDE `NCT04497844`), PARP inhibition elevated serious anemia (Yusuf–Peto OR 5.23, 95% CI 4.09–6.69; MH OR 16.79; DL OR 10.32), thrombocytopenia (Peto OR 4.90, 3.45–6.95; MH OR 31.15; niraparib 8.54% vs olaparib 0.26%), neutropenia/marrow failure (Peto OR 4.45, 2.80–7.07; reversing to OR 0.42 against active chemo/NHA trials, *Q*<sub>between</sub> *p* = 9.8 × 10<sup>−9</sup>), VTE/PE/DVT (Peto OR 2.67, 1.63–4.36; strictly-venous sensitivity OR 2.48, 1.49–4.13), and MDS/AML (Peto OR 2.79, 1.42–5.48). Serious pneumonitis/ILD showed a non-significant directional trend (Peto OR 2.36, 0.93–5.97, *q*<sub>BH</sub> = 0.101; excl. ARDS OR 2.28).
2. **Pillar 2 — Open Targets Official FDA FAERS LLR Surveillance & Entity-Resolution Audit (268 Significant Rows Across 11 Entities):** Live synonym provenance auditing identified an upstream ChEMBL/AACT collision attaching `BICALUTAMIDE`/`casodex`/`ici176,334-1` to parent talazoparib (`CHEMBL3137320`), injecting 18/21 bicalutamide (`CHEMBL409`) FAERS signals—12 with exact 100.0% case-count identity (ILD *n* = 142, Alzheimer's dementia *n* = 100, hepatic function abnormal *n* = 68, torsade de pointes *n* = 44, ECG QT prolonged *n* = 47, gynecomastia *n* = 37) and six overlapping by 89%–99%. Querying the salt-coded talazoparib tosylate subset (`CHEMBL3137318`, *N* = 356 report mentions, `criticalValue = 5.95`) avoids bicalutamide artifacts and concentrates 74.2% of LLR mass in myelosuppressive/cardiac organ toxicity (zero renal/creatinine toxicity after separating three nonspecific laboratory terms).
3. **Pillar 3 — Regimen/Setting Risk Escalation & 12-Locus Target-Safety Matrix:** Relative VTE and MDS/AML odds ratios remained ~2.5–2.9 across settings, whereas unadjusted trial-duration SAE incidence escalated 5.3-fold for VTE in prostate PARP+ARPI combinations (2.50% vs 0.47% monotherapy, descriptive Fisher *p* = 7.0 × 10<sup>−9</sup>; strictly-venous 6.3-fold; descriptive NNH ≈ 62) and 6.3-fold for MDS/AML in platinum-pretreated ovarian maintenance (1.28% vs 0.20% non-ovarian, descriptive Fisher *p* = 1.0 × 10<sup>−5</sup>). Live Open Targets genomics linked *PARP2* knockout erythropoietic failure, *SLC6A2*/*SLC6A3*/*SLC6A4* monoamine off-target liabilities (niraparib), ortholog-filtered *SLC47A1* (11 *Slc47a1* phenotypes including elevated creatinine/BUN) vs *SLC47A2* (2 *Slc47a2* phenotypes), and *ABCB1* P-gp efflux (where enzalutamide inhibits P-gp in vivo, increasing talazoparib exposure ~2-fold and requiring 0.5 mg QD in TALAPRO-2/TALAPRO-3).
4. **Pillar 4 — Live 2025–2026 NIH DailyMed FDA SPL XML Label Audit (7 Originator Labels):** Identified five regulatory asymmetries and monitoring gaps: pneumonitis/ILD W&P restricted to LYNPARZA despite fatal IPF (TALZENNA), fatal ARDS (RUBRACA), non-infectious pneumonitis (ZEJULA), and postmarketing alveolitis (AKEEGA) in Section 6; VTE W&P restricted to LYNPARZA while TALZENNA and AKEEGA confine VTE to Section 6; hepatotoxicity AR-only on RUBRACA despite leading transaminase FAERS signals; 0 of 4 MATE-inhibiting PARP labels (LYNPARZA, ZEJULA, RUBRACA, AKEEGA — all of which accurately disclose MATE1/2 inhibition in Section 12.3) including a Section 5/6 cystatin C or measured GFR monitoring caveat; and dual-layer QTc divergence (RUBRACA +14.9 ms in Sec 12.2; AKEEGA Sec 5.3 and ZYTIGA Sec 5.1 hypokalemia QT/TdP warnings alongside negative/non-TQT Sec 12.2 evaluations).

## Repository Inventory

| File | Role |
| :--- | :--- |
| `PARP_Inhibitors_Pan_Tumor_Pharmacovigilance_Preprint.md` | Full academic manuscript (Markdown) |
| `PARP_Inhibitors_Pan_Tumor_Pharmacovigilance_Preprint.pdf` | Typeset academic preprint PDF compiled via Headless Chrome |
| `ctgov_parp_safety_analysis.py` | Pillar 1 live ClinicalTrials.gov API v2 extractor & meta-analysis engine |
| `ctgov_parp_trial_metadata.csv` | Audited registry metadata for 16 posted Phase 3 RCTs + 2 unposted anchors |
| `ctgov_parp_sae_events.csv` | Trial-level SAE counts, [LB–UB] bounds, sensitivity baskets, and matched MedDRA PTs |
| `ctgov_parp_meta_summary.csv` | Stratified Yusuf–Peto (UB & LB), Mantel–Haenszel, and DerSimonian–Laird pools |
| `opentargets_parp_faers_analysis.py` | Pillar 2 Open Targets v4 FDA FAERS LLR pagination & synonym-contamination audit |
| `opentargets_parp_faers_llr.csv` | All 268 significant FAERS LLR rows across 11 drug entities |
| `opentargets_parp_domain_summary.csv` | Drug × clinical-domain LLR excess ratio and indication-confounding summary |
| `parp_mechanistic_and_setting_forensics.py` | Pillar 3 RCT setting/regimen interaction tests & 12-locus Open Targets target safety |
| `parp_setting_interactions.csv` | Relative Cochran *Q*<sub>between</sub> and descriptive absolute Fisher rate-contrast tests |
| `parp_target_safety_matrix.csv` | Live Open Targets LOEUF, human safety liabilities, and ortholog-filtered mouse phenotypes |
| `dailymed_label_audit_parp.py` | Pillar 4 live NIH DailyMed HL7 SPL XML parser across 7 originator labels |
| `dailymed_label_audit_parp.csv` | Section-scoped regulatory alignment matrix (effective 2025–2026) |
| `make_figures.py` | 100% CSV-driven 300-DPI figure generator (`figures/fig1–fig4`) |
| `build_pdf.py` & `preprint_pdf_css.py` | Typeset PDF compiler with typography guards and PyMuPDF page-fill audit |
| `CITATION.cff` | Standard software and dataset citation metadata |

## Reproducing the Full Pipeline

All scripts run standalone with zero private dependencies via `uv` (or any Python 3.11+ environment with `scipy`, `pandas`, `numpy`, `matplotlib`, `markdown`, and `pymupdf`):

```bash
uv run --with scipy --with pandas --with numpy python ctgov_parp_safety_analysis.py
uv run --with pandas --with numpy python opentargets_parp_faers_analysis.py
uv run --with scipy --with pandas --with numpy python parp_mechanistic_and_setting_forensics.py
uv run --with pandas python dailymed_label_audit_parp.py
uv run --with matplotlib --with pandas --with numpy python make_figures.py
uv run --with markdown --with pymupdf python build_pdf.py
```

*Scope Note: This repository is strictly for academic pharmacovigilance research and computational reproducibility and does not provide clinical or prescribing advice.*
