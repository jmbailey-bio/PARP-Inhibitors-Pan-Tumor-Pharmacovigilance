#!/usr/bin/env python3
"""Pillar 1: Live ClinicalTrials.gov API v2 Phase 3 PARP Inhibitor Safety Synthesis.

Synthesizes posted adverseEventsModule data across all 16 active-FDA-indication Phase 3
randomized controlled trials of FDA-approved PARP inhibitors (olaparib, niraparib, rucaparib,
talazoparib) across four solid-tumor indications (ovarian, breast, prostate, pancreatic):

  - Olaparib (k = 7 across 4 tumor types):
      Ovarian:    SOLO-1 (NCT01844986), SOLO-2 (NCT01874353)
      Breast:     OlympiA (NCT02032823), OlympiAD (NCT02000622, active chemo)
      Prostate:   PROfound (NCT02987543, active NHA), PROpel (NCT03732820, +Abiraterone)
      Pancreatic: POLO (NCT02184195)
  - Niraparib (k = 4 across 2 tumor types):
      Ovarian:    PRIMA (NCT02655016), NOVA (NCT01847274)
      Prostate:   MAGNITUDE (NCT03748641, +Abiraterone mCRPC),
                  AMPLITUDE (NCT04497844, +Abiraterone mCSPC, updated Nov 4, 2026)
  - Rucaparib (k = 3 across 2 tumor types):
      Ovarian:    ARIEL3 (NCT01968213), ATHENA-MONO (NCT03522246)
      Prostate:   TRITON3 (NCT02975934, active NHA/docetaxel)
  - Talazoparib (k = 2 across 2 tumor types):
      Breast:     EMBRACA (NCT01945775, active chemo)
      Prostate:   TALAPRO-2 (NCT03395197, +Enzalutamide)

Also programmatically audits two non-posted registry anchors:
  - PAOLA-1 (NCT02477644, olaparib + bevacizumab, hasResults=False)
  - TALAPRO-3 (NCT04821622, talazoparib + enzalutamide in mCSPC, PMID:43139050, hasResults=False)

Excluded outside active-FDA-indication scope: withdrawn later-line ovarian treatment trials
(SOLO3 NCT02282020, ARIEL4 NCT02855944) and unposted regional China trials (PRIME NCT03709316,
NORA NCT03705156).

Methodological safeguards:
  1. Verified arm-level eventGroup mapping protecting against reversed order (PRIMA EG001=Niraparib,
     EG000=Placebo; AMPLITUDE EG001=Niraparib+Abiraterone, EG000=Placebo+Abiraterone),
     immunotherapy arms (ATHENA-MONO excludes Nivolumab arms EG000/EG002/EG004),
     open-label/crossover/PK substudies (NOVA excludes EG004-EG010; MAGNITUDE excludes Cohort 3
     FDC EG004; TRITON3 excludes crossover EG002), and overlapping nested DDR-deficient cohorts
     (TALAPRO-2 uses non-overlapping Part 2 Cohort 1 All-comer EG002 vs EG003, excluding Part 1
     EG000/EG001 and overlapping combined DDR-deficient Cohort 1+2 EG004/EG005).
  2. Mutually exclusive randomized sub-cohorts (SOLO-1 & SOLO-2 Global+China; NOVA gBRCA+non-gBRCA;
     MAGNITUDE Cohort 1+Cohort 2) are combined cleanly at the group level so subject-level [LB-UB]
     bounds are exact without double-counting.
  3. Within-group MedDRA Preferred Term deduplication by max(numAffected) for identical lowercase
     PT rows (protecting against NOVA's duplicate 'Acute kidney injury' row and TALAPRO-2's
     duplicate 'Cholecystitis' row) and strict exclusion of SOC-rollup rows.
  4. Comparator-stratified primary pooling (placebo_or_arpi_backbone k=12 separated from
     active_chemo_or_nha k=4) plus within-molecule, regimen-type (PARP+ARPI vs Monotherapy),
     tumor-type, full-posted-followup mortality, strictly-venous VTE, and non-ARDS ILD sensitivity
     meta-analyses via Yusuf-Peto (UB & LB), Mantel-Haenszel (Robins-Breslow-Greenland variance),
     and DerSimonian-Laird random-effects models with Benjamini-Hochberg FDR and Cochran Q_between.
"""

from __future__ import annotations

import hashlib
import json
import math
import os
import time
import urllib.error
import urllib.request
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from scipy import stats

try:
    import bio_api_cache as _BIO_API_CACHE  # type: ignore
except ImportError:
    _BIO_API_CACHE = None

ROOT = Path(__file__).resolve().parent
LOCAL_CACHE_DIR = ROOT / ".cache" / "ctgov"
USER_AGENT = "jmbailey-bio-open-science/1.0"
RETRIEVED_DATE_UTC = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")

TRIAL_SPECS: list[dict[str, Any]] = [
    {
        "trial_name": "SOLO-1",
        "nct_id": "NCT01844986",
        "drug": "Olaparib",
        "tumor_type": "ovarian",
        "comparator_type": "placebo_or_arpi_backbone",
        "regimen_type": "parp_monotherapy",
        "comparator_detail": "Placebo",
        "blinding": "Double-Blind",
        "allocation_ratio": "2:1",
        "design_role": "posted_phase3_rct",
        "exp_group_ids": ["EG000", "EG002"],
        "ctrl_group_ids": ["EG001", "EG003"],
        "excluded_group_ids": [],
        "mortality_scope": "full_posted_followup",
        "period_note": "Mutually exclusive Global (EG000/EG001: 260 vs 130 SAE) + China (EG002/EG003: 44 vs 20 SAE) randomized cohorts combined cleanly; AEs through 30d post-last dose",
    },
    {
        "trial_name": "SOLO-2",
        "nct_id": "NCT01874353",
        "drug": "Olaparib",
        "tumor_type": "ovarian",
        "comparator_type": "placebo_or_arpi_backbone",
        "regimen_type": "parp_monotherapy",
        "comparator_detail": "Placebo",
        "blinding": "Double-Blind",
        "allocation_ratio": "2:1",
        "design_role": "posted_phase3_rct",
        "exp_group_ids": ["EG000", "EG002"],
        "ctrl_group_ids": ["EG001", "EG003"],
        "excluded_group_ids": [],
        "mortality_scope": "full_posted_followup",
        "period_note": "Mutually exclusive Global (EG000/EG001: 195 vs 99 SAE) + China (EG002/EG003: 22 vs 10 SAE) randomized cohorts combined cleanly; AEs through 30d post-last dose",
    },
    {
        "trial_name": "OlympiA",
        "nct_id": "NCT02032823",
        "drug": "Olaparib",
        "tumor_type": "breast",
        "comparator_type": "placebo_or_arpi_backbone",
        "regimen_type": "parp_monotherapy",
        "comparator_detail": "Placebo (Adjuvant eBC)",
        "blinding": "Double-Blind",
        "allocation_ratio": "1:1",
        "design_role": "posted_phase3_rct",
        "exp_group_ids": ["EG000"],
        "ctrl_group_ids": ["EG001"],
        "excluded_group_ids": [],
        "mortality_scope": "full_posted_followup",
        "period_note": "Adjuvant gBRCAm HER2- eBC (1 yr olaparib vs placebo); follow-up through 05 Jun 2024 (~10.2 yr)",
    },
    {
        "trial_name": "OlympiAD",
        "nct_id": "NCT02000622",
        "drug": "Olaparib",
        "tumor_type": "breast",
        "comparator_type": "active_chemo_or_nha",
        "regimen_type": "parp_monotherapy",
        "comparator_detail": "Chemotherapy (Capecitabine/Eribulin/Vinorelbine)",
        "blinding": "Open-Label",
        "allocation_ratio": "2:1",
        "design_role": "posted_phase3_rct",
        "exp_group_ids": ["EG000"],
        "ctrl_group_ids": ["EG001"],
        "excluded_group_ids": [],
        "mortality_scope": "full_posted_followup",
        "period_note": "Active cytotoxic chemotherapy comparator in gBRCAm HER2- mBC; separated from placebo/backbone primary pool",
    },
    {
        "trial_name": "PROfound",
        "nct_id": "NCT02987543",
        "drug": "Olaparib",
        "tumor_type": "prostate",
        "comparator_type": "active_chemo_or_nha",
        "regimen_type": "parp_monotherapy",
        "comparator_detail": "Investigator Choice NHA (Enzalutamide or Abiraterone)",
        "blinding": "Open-Label",
        "allocation_ratio": "2:1",
        "design_role": "posted_phase3_rct",
        "exp_group_ids": ["EG000"],
        "ctrl_group_ids": ["EG001"],
        "excluded_group_ids": [],
        "mortality_scope": "full_posted_followup",
        "period_note": "Cohort A+B HRR-altered mCRPC vs active NHA comparator (median exposure 7.5 vs 3.9 mo); separated from placebo/backbone primary pool",
    },
    {
        "trial_name": "PROpel",
        "nct_id": "NCT03732820",
        "drug": "Olaparib",
        "tumor_type": "prostate",
        "comparator_type": "placebo_or_arpi_backbone",
        "regimen_type": "parp_plus_arpi",
        "comparator_detail": "Placebo + Abiraterone 1000 mg QD",
        "blinding": "Double-Blind",
        "allocation_ratio": "1:1",
        "design_role": "posted_phase3_rct",
        "exp_group_ids": ["EG000"],
        "ctrl_group_ids": ["EG001"],
        "excluded_group_ids": [],
        "mortality_scope": "full_posted_followup",
        "period_note": "First-line mCRPC Olaparib + Abiraterone vs Placebo + Abiraterone; AEs through 30d post-discontinuation",
    },
    {
        "trial_name": "POLO",
        "nct_id": "NCT02184195",
        "drug": "Olaparib",
        "tumor_type": "pancreatic",
        "comparator_type": "placebo_or_arpi_backbone",
        "regimen_type": "parp_monotherapy",
        "comparator_detail": "Placebo (Maintenance mPDAC)",
        "blinding": "Double-Blind",
        "allocation_ratio": "3:2",
        "design_role": "posted_phase3_rct",
        "exp_group_ids": ["EG000"],
        "ctrl_group_ids": ["EG001"],
        "excluded_group_ids": [],
        "mortality_scope": "full_posted_followup",
        "period_note": "gBRCAm metastatic pancreatic adenocarcinoma maintenance after platinum induction; up to 4 yr follow-up",
    },
    {
        "trial_name": "PRIMA",
        "nct_id": "NCT02655016",
        "drug": "Niraparib",
        "tumor_type": "ovarian",
        "comparator_type": "placebo_or_arpi_backbone",
        "regimen_type": "parp_monotherapy",
        "comparator_detail": "Placebo (1L Ovarian Maintenance)",
        "blinding": "Double-Blind",
        "allocation_ratio": "2:1",
        "design_role": "posted_phase3_rct",
        "exp_group_ids": ["EG001"],
        "ctrl_group_ids": ["EG000"],
        "excluded_group_ids": [],
        "mortality_scope": "on_treatment_and_followup_34m",
        "period_note": "Reversed CT.gov eventGroup order verified (EG001=Niraparib N=484, EG000=Placebo N=244); primary analysis up to Month 34",
    },
    {
        "trial_name": "NOVA",
        "nct_id": "NCT01847274",
        "drug": "Niraparib",
        "tumor_type": "ovarian",
        "comparator_type": "placebo_or_arpi_backbone",
        "regimen_type": "parp_monotherapy",
        "comparator_detail": "Placebo (Recurrent Ovarian Maintenance)",
        "blinding": "Double-Blind",
        "allocation_ratio": "2:1",
        "design_role": "posted_phase3_rct",
        "exp_group_ids": ["EG000", "EG002"],
        "ctrl_group_ids": ["EG001", "EG003"],
        "excluded_group_ids": ["EG004", "EG005", "EG006", "EG007", "EG008", "EG009", "EG010"],
        "mortality_scope": "full_posted_followup",
        "period_note": "Mutually exclusive gBRCA (EG000/EG001) + Non-gBRCA (EG002/EG003) randomized cohorts combined cleanly; food-effect (EG004/EG005), QTc substudy (EG006), and PSU (EG007-EG010) excluded; duplicate AKI row deduplicated",
    },
    {
        "trial_name": "MAGNITUDE",
        "nct_id": "NCT03748641",
        "drug": "Niraparib",
        "tumor_type": "prostate",
        "comparator_type": "placebo_or_arpi_backbone",
        "regimen_type": "parp_plus_arpi",
        "comparator_detail": "Placebo + Abiraterone + Prednisone",
        "blinding": "Double-Blind",
        "allocation_ratio": "1:1",
        "design_role": "posted_phase3_rct",
        "exp_group_ids": ["EG000", "EG002"],
        "ctrl_group_ids": ["EG001", "EG003"],
        "excluded_group_ids": ["EG004"],
        "mortality_scope": "full_posted_followup",
        "period_note": "Randomized Cohort 1 HRR+ (EG000/EG001: 212 vs 211) + Cohort 2 HRR- (EG002/EG003: 123 vs 123) combined cleanly; open-label Cohort 3 FDC (EG004) excluded",
    },
    {
        "trial_name": "AMPLITUDE",
        "nct_id": "NCT04497844",
        "drug": "Niraparib",
        "tumor_type": "prostate",
        "comparator_type": "placebo_or_arpi_backbone",
        "regimen_type": "parp_plus_arpi",
        "comparator_detail": "Placebo + Abiraterone + Prednisone (mCSPC)",
        "blinding": "Double-Blind",
        "allocation_ratio": "1:1",
        "design_role": "posted_phase3_rct",
        "exp_group_ids": ["EG001"],
        "ctrl_group_ids": ["EG000"],
        "excluded_group_ids": [],
        "mortality_scope": "full_posted_followup",
        "period_note": "Reversed CT.gov eventGroup order verified (EG001=Niraparib+Abiraterone+Prednisone FDC N=347 SAE/348 deaths vs EG000=Placebo+Abiraterone+Prednisone N=348); HRR-mutated mCSPC up to ~49 mo (results posted Jan 2026, updated Nov 4, 2026)",
    },
    {
        "trial_name": "ARIEL3",
        "nct_id": "NCT01968213",
        "drug": "Rucaparib",
        "tumor_type": "ovarian",
        "comparator_type": "placebo_or_arpi_backbone",
        "regimen_type": "parp_monotherapy",
        "comparator_detail": "Placebo (Recurrent Ovarian Maintenance)",
        "blinding": "Double-Blind",
        "allocation_ratio": "2:1",
        "design_role": "posted_phase3_rct",
        "exp_group_ids": ["EG000"],
        "ctrl_group_ids": ["EG001"],
        "excluded_group_ids": [],
        "mortality_scope": "on_treatment_28d",
        "period_note": "Recurrent platinum-sensitive ovarian maintenance; AEs and on-treatment deaths through 28d post-last dose (~8.2 yr)",
    },
    {
        "trial_name": "ATHENA-MONO",
        "nct_id": "NCT03522246",
        "drug": "Rucaparib",
        "tumor_type": "ovarian",
        "comparator_type": "placebo_or_arpi_backbone",
        "regimen_type": "parp_monotherapy",
        "comparator_detail": "Placebo + Placebo (1L Ovarian Maintenance)",
        "blinding": "Double-Blind",
        "allocation_ratio": "4:1",
        "design_role": "posted_phase3_rct",
        "exp_group_ids": ["EG001"],
        "ctrl_group_ids": ["EG003"],
        "excluded_group_ids": ["EG000", "EG002", "EG004"],
        "mortality_scope": "on_treatment_and_followup_5y",
        "period_note": "Arm B Rucaparib+Placebo (EG001, N=448) vs Arm D Placebo+Placebo (EG003, N=111) only; Nivolumab arms A/C (EG000/EG002) and Japanese open-label cohort (EG004) excluded",
    },
    {
        "trial_name": "TRITON3",
        "nct_id": "NCT02975934",
        "drug": "Rucaparib",
        "tumor_type": "prostate",
        "comparator_type": "active_chemo_or_nha",
        "regimen_type": "parp_monotherapy",
        "comparator_detail": "Physician Choice (Abiraterone/Enzalutamide/Docetaxel)",
        "blinding": "Open-Label",
        "allocation_ratio": "2:1",
        "design_role": "posted_phase3_rct",
        "exp_group_ids": ["EG000"],
        "ctrl_group_ids": ["EG001"],
        "excluded_group_ids": ["EG002"],
        "mortality_scope": "on_treatment_28d",
        "period_note": "Treatment Phase Rucaparib (EG000) vs active NHA/docetaxel comparator (EG001); Crossover phase (EG002) excluded; separated from placebo/backbone primary pool",
    },
    {
        "trial_name": "EMBRACA",
        "nct_id": "NCT01945775",
        "drug": "Talazoparib",
        "tumor_type": "breast",
        "comparator_type": "active_chemo_or_nha",
        "regimen_type": "parp_monotherapy",
        "comparator_detail": "Physician Choice Chemotherapy",
        "blinding": "Open-Label",
        "allocation_ratio": "2:1",
        "design_role": "posted_phase3_rct",
        "exp_group_ids": ["EG000"],
        "ctrl_group_ids": ["EG001"],
        "excluded_group_ids": [],
        "mortality_scope": "full_posted_followup",
        "period_note": "Active chemotherapy comparator in gBRCAm HER2- mBC; separated from placebo/backbone primary pool",
    },
    {
        "trial_name": "TALAPRO-2",
        "nct_id": "NCT03395197",
        "drug": "Talazoparib",
        "tumor_type": "prostate",
        "comparator_type": "placebo_or_arpi_backbone",
        "regimen_type": "parp_plus_arpi",
        "comparator_detail": "Placebo + Enzalutamide 160 mg QD",
        "blinding": "Double-Blind",
        "allocation_ratio": "1:1",
        "design_role": "posted_phase3_rct",
        "exp_group_ids": ["EG002"],
        "ctrl_group_ids": ["EG003"],
        "excluded_group_ids": ["EG000", "EG001", "EG004", "EG005"],
        "mortality_scope": "full_posted_followup",
        "period_note": "Non-overlapping Part 2 Cohort 1 All-comer (EG002 N=398 vs EG003 N=401) only; Part 1 dose-finding (EG000/EG001) and overlapping combined DDR-deficient Cohort 1+2 (EG004 N=198 vs EG005 N=199) excluded to prevent double-counting",
    },
    {
        "trial_name": "PAOLA-1",
        "nct_id": "NCT02477644",
        "drug": "Olaparib",
        "tumor_type": "ovarian",
        "comparator_type": "unposted_anchor",
        "regimen_type": "parp_plus_bevacizumab",
        "comparator_detail": "Placebo + Bevacizumab",
        "blinding": "Double-Blind",
        "allocation_ratio": "2:1",
        "design_role": "unposted_anchor",
        "exp_group_ids": [],
        "ctrl_group_ids": [],
        "excluded_group_ids": [],
        "mortality_scope": "not_posted",
        "period_note": "No ClinicalTrials.gov results posted (hasResults=False); literature anchor PMID:31851799",
    },
    {
        "trial_name": "TALAPRO-3",
        "nct_id": "NCT04821622",
        "drug": "Talazoparib",
        "tumor_type": "prostate",
        "comparator_type": "unposted_anchor",
        "regimen_type": "parp_plus_arpi",
        "comparator_detail": "Placebo + Enzalutamide (HRR-altered mCSPC)",
        "blinding": "Double-Blind",
        "allocation_ratio": "1:1",
        "design_role": "unposted_anchor",
        "exp_group_ids": [],
        "ctrl_group_ids": [],
        "excluded_group_ids": [],
        "mortality_scope": "not_posted",
        "period_note": "No ClinicalTrials.gov results posted (hasResults=False); late-2026 PRO anchor PMID:43139050 (Lancet Oncol, Dec 2026)",
    },
]

# Strictly lowercase MedDRA Preferred Terms (never SOC rollups)
SAE_BASKETS: dict[str, set[str]] = {
    "mds_aml_secondary_leukemia_sae": {
        "myelodysplastic syndrome",
        "acute myeloid leukaemia",
        "acute myeloid leukemia",
        "therapy-related acute myeloid leukaemia",
        "therapy-related acute myeloid leukemia",
        "chronic myelomonocytic leukaemia",
        "chronic myelomonocytic leukemia",
        "acute erythroid leukaemia",
        "acute promyelocytic leukaemia",
        "acute leukaemia",
        "acute leukemia",
        "leukaemia",
        "leukemia",
    },
    "anemia_sae": {
        "anaemia",
        "anemia",
        "haemoglobin decreased",
        "hemoglobin decreased",
        "normocytic anaemia",
        "microcytic anaemia",
        "red blood cell count decreased",
    },
    "thrombocytopenia_sae": {
        "thrombocytopenia",
        "platelet count decreased",
        "immune thrombocytopenia",
    },
    "neutropenia_febrile_sae": {
        "neutropenia",
        "febrile neutropenia",
        "neutrophil count decreased",
        "pancytopenia",
        "agranulocytosis",
        "bone marrow failure",
        "neutropenic sepsis",
        "neutropenic colitis",
        "febrile bone marrow aplasia",
        "leukopenia",
    },
    "pneumonitis_ild_sae": {
        "pneumonitis",
        "interstitial lung disease",
        "pulmonary fibrosis",
        "organising pneumonia",
        "organizing pneumonia",
        "acute respiratory distress syndrome",
        "alveolitis",
        "hypersensitivity pneumonitis",
    },
    "hypertension_pres_cardiovascular_sae": {
        "hypertension",
        "essential hypertension",
        "hypertensive crisis",
        "hypertensive emergency",
        "posterior reversible encephalopathy syndrome",
        "reversible posterior leukoencephalopathy syndrome",
        "blood pressure increased",
    },
    "vte_pe_dvt_sae": {
        "pulmonary embolism",
        "deep vein thrombosis",
        "venous thrombosis",
        "venous thrombosis limb",
        "thrombosis",
        "embolism",
        "portal vein thrombosis",
        "subclavian vein thrombosis",
        "jugular vein thrombosis",
        "pelvic venous thrombosis",
        "renal vein thrombosis",
        "post procedural pulmonary embolism",
        "cerebral venous sinus thrombosis",
    },
    "hepatobiliary_dili_sae": {
        "alanine aminotransferase increased",
        "aspartate aminotransferase increased",
        "drug-induced liver injury",
        "hepatotoxicity",
        "hepatitis",
        "hepatitis acute",
        "hepatic failure",
        "hyperbilirubinaemia",
        "blood bilirubin increased",
        "transaminases increased",
        "hypertransaminasaemia",
        "hepatic enzyme increased",
        "hepatic function abnormal",
        "liver function test increased",
        "liver injury",
        "liver disorder",
        "cholestasis",
        "jaundice",
        "venoocclusive liver disease",
    },
    "renal_aki_creatinine_sae": {
        "acute kidney injury",
        "renal failure",
        "renal impairment",
        "blood creatinine increased",
        "renal injury",
        "tubulointerstitial nephritis",
    },
    "qt_ventricular_arrhythmia_sae": {
        "electrocardiogram qt prolonged",
        "torsade de pointes",
        "ventricular arrhythmia",
        "ventricular tachycardia",
        "ventricular fibrillation",
    },
}

SENSITIVITY_BASKETS: dict[str, set[str]] = {
    "vte_strictly_venous_sae": {
        "pulmonary embolism",
        "deep vein thrombosis",
        "venous thrombosis",
        "venous thrombosis limb",
        "portal vein thrombosis",
        "subclavian vein thrombosis",
        "jugular vein thrombosis",
        "pelvic venous thrombosis",
        "renal vein thrombosis",
        "post procedural pulmonary embolism",
        "cerebral venous sinus thrombosis",
    },
    "pneumonitis_ild_excl_ards_sae": {
        "pneumonitis",
        "interstitial lung disease",
        "pulmonary fibrosis",
        "organising pneumonia",
        "organizing pneumonia",
        "alveolitis",
        "hypersensitivity pneumonitis",
    },
}

PRIMARY_ENDPOINTS: list[str] = [
    "any_sae",
    "any_other_ae",
    "all_cause_mortality",
    "mds_aml_secondary_leukemia_sae",
    "anemia_sae",
    "thrombocytopenia_sae",
    "neutropenia_febrile_sae",
    "pneumonitis_ild_sae",
    "hypertension_pres_cardiovascular_sae",
    "vte_pe_dvt_sae",
    "hepatobiliary_dili_sae",
    "renal_aki_creatinine_sae",
    "qt_ventricular_arrhythmia_sae",
]

ENDPOINT_LABELS: dict[str, str] = {
    "any_sae": "Any Serious Adverse Event (Unique Subjects)",
    "any_other_ae": "Any Non-Serious Adverse Event (Unique Subjects)",
    "all_cause_mortality": "All-Cause Mortality (Posted Registry Window)",
    "mds_aml_secondary_leukemia_sae": "MDS / AML / Secondary Myeloid Leukemia (SAE)",
    "anemia_sae": "Anemia / Hemoglobin Decreased (SAE)",
    "thrombocytopenia_sae": "Thrombocytopenia / Platelet Decreased (SAE)",
    "neutropenia_febrile_sae": "Neutropenia / Febrile Neutropenia / Marrow Failure (SAE)",
    "pneumonitis_ild_sae": "Pneumonitis / Interstitial Lung Disease (SAE)",
    "hypertension_pres_cardiovascular_sae": "Hypertension / Hypertensive Crisis / PRES (SAE)",
    "vte_pe_dvt_sae": "Venous Thromboembolism / PE / DVT (SAE)",
    "hepatobiliary_dili_sae": "Hepatobiliary / Transaminase / DILI (SAE)",
    "renal_aki_creatinine_sae": "Acute Kidney Injury / Renal Failure / Creatinine (SAE)",
    "qt_ventricular_arrhythmia_sae": "QT Prolongation / Ventricular Arrhythmia (SAE)",
    "vte_strictly_venous_sae": "Strictly Venous VTE Sensitivity (Excl. Unspecified Embolism)",
    "pneumonitis_ild_excl_ards_sae": "Pneumonitis / ILD Sensitivity (Excl. ARDS)",
}


def fetch_ctgov_study(nct_id: str) -> dict[str, Any]:
    """Fetch ClinicalTrials.gov API v2 JSON with optional shared cache and standalone fallback."""
    url = f"https://clinicaltrials.gov/api/v2/studies/{nct_id}"
    if _BIO_API_CACHE is not None:
        try:
            return _BIO_API_CACHE.fetch_json(url, service="clinicaltrials")
        except Exception:
            pass

    LOCAL_CACHE_DIR.mkdir(parents=True, exist_ok=True)
    cache_key = hashlib.sha256(url.encode("utf-8")).hexdigest()[:16]
    cache_path = LOCAL_CACHE_DIR / f"{nct_id}_{cache_key}.json"
    if cache_path.exists():
        return json.loads(cache_path.read_text(encoding="utf-8"))

    last_err: Exception | None = None
    for attempt in range(4):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT, "Accept": "application/json"})
            with urllib.request.urlopen(req, timeout=30) as resp:
                data = json.loads(resp.read().decode("utf-8"))
            cache_path.write_text(json.dumps(data), encoding="utf-8")
            time.sleep(0.25)
            return data
        except Exception as exc:
            last_err = exc
            time.sleep(0.8 * (attempt + 1))
    raise RuntimeError(f"Failed to fetch ClinicalTrials.gov study {nct_id}: {last_err}")


def yusuf_peto_pool(rows: list[tuple[int, int, int, int]]) -> dict[str, Any]:
    """Yusuf-Peto fixed-effect odds ratio meta-analysis (exact hypergeometric O-E and V).

    rows: list of (e1, n1, e0, n0)
    """
    oe_list: list[float] = []
    v_list: list[float] = []
    k_inf = 0
    for e1, n1, e0, n0 in rows:
        n_tot = n1 + n0
        e_tot = e1 + e0
        if n_tot <= 1 or e_tot == 0 or e_tot == n_tot:
            continue
        exp_e1 = e_tot * (n1 / n_tot)
        var = (n1 * n0 * e_tot * (n_tot - e_tot)) / (n_tot * n_tot * (n_tot - 1))
        if var <= 0:
            continue
        oe_list.append(e1 - exp_e1)
        v_list.append(var)
        k_inf += 1

    if k_inf == 0 or sum(v_list) <= 0:
        return {
            "k_informative": 0,
            "or": np.nan,
            "ci_lo": np.nan,
            "ci_hi": np.nan,
            "log_or": np.nan,
            "se_log_or": np.nan,
            "z": np.nan,
            "p": np.nan,
            "q": np.nan,
            "i2": np.nan,
        }

    sum_oe = float(sum(oe_list))
    sum_v = float(sum(v_list))
    log_or = sum_oe / sum_v
    se = math.sqrt(1.0 / sum_v)
    z = log_or / se
    p_val = float(2.0 * stats.norm.sf(abs(z)))
    ci_lo = math.exp(log_or - 1.959963984540054 * se)
    ci_hi = math.exp(log_or + 1.959963984540054 * se)

    if k_inf >= 2:
        q_stat = sum((oe - log_or * v) ** 2 / v for oe, v in zip(oe_list, v_list))
        df = k_inf - 1
        i2 = max(0.0, (q_stat - df) / q_stat * 100.0) if q_stat > 0 else 0.0
    else:
        q_stat = 0.0
        i2 = 0.0

    return {
        "k_informative": k_inf,
        "or": math.exp(log_or),
        "ci_lo": ci_lo,
        "ci_hi": ci_hi,
        "log_or": log_or,
        "se_log_or": se,
        "z": z,
        "p": p_val,
        "q": q_stat,
        "i2": i2,
    }


def mantel_haenszel_pool(rows: list[tuple[int, int, int, int]]) -> dict[str, Any]:
    """Mantel-Haenszel pooled OR with Robins-Breslow-Greenland variance (no continuity correction)."""
    r_sum = 0.0
    s_sum = 0.0
    pr_sum = 0.0
    ps_qr_sum = 0.0
    qs_sum = 0.0
    k_inf = 0
    for e1, n1, e0, n0 in rows:
        a, b, c, d = float(e1), float(n1 - e1), float(e0), float(n0 - e0)
        t = a + b + c + d
        if t <= 0 or (a + c) == 0 or (b + d) == 0:
            continue
        k_inf += 1
        r_i = (a * d) / t
        s_i = (b * c) / t
        p_i = (a + d) / t
        q_i = (b + c) / t
        r_sum += r_i
        s_sum += s_i
        pr_sum += p_i * r_i
        ps_qr_sum += p_i * s_i + q_i * r_i
        qs_sum += q_i * s_i

    if k_inf == 0 or r_sum <= 0 or s_sum <= 0:
        return {"k_informative": k_inf, "or": np.nan, "ci_lo": np.nan, "ci_hi": np.nan, "p": np.nan}

    or_mh = r_sum / s_sum
    var_ln = (
        pr_sum / (2.0 * r_sum * r_sum)
        + ps_qr_sum / (2.0 * r_sum * s_sum)
        + qs_sum / (2.0 * s_sum * s_sum)
    )
    if var_ln <= 0:
        return {"k_informative": k_inf, "or": or_mh, "ci_lo": np.nan, "ci_hi": np.nan, "p": np.nan}
    se = math.sqrt(var_ln)
    ln_or = math.log(or_mh)
    z = ln_or / se
    p_val = float(2.0 * stats.norm.sf(abs(z)))
    return {
        "k_informative": k_inf,
        "or": or_mh,
        "ci_lo": math.exp(ln_or - 1.959963984540054 * se),
        "ci_hi": math.exp(ln_or + 1.959963984540054 * se),
        "p": p_val,
    }


def dersimonian_laird_pool(rows: list[tuple[int, int, int, int]]) -> dict[str, Any]:
    """DerSimonian-Laird random-effects log-OR meta-analysis (0.5 CC on single-zero trials; drop double-zero)."""
    yi_list: list[float] = []
    vi_list: list[float] = []
    for e1, n1, e0, n0 in rows:
        a, b, c, d = float(e1), float(n1 - e1), float(e0), float(n0 - e0)
        if (a == 0 and c == 0) or (b == 0 and d == 0):
            continue
        if a == 0 or b == 0 or c == 0 or d == 0:
            a += 0.5
            b += 0.5
            c += 0.5
            d += 0.5
        yi = math.log((a * d) / (b * c))
        vi = 1.0 / a + 1.0 / b + 1.0 / c + 1.0 / d
        yi_list.append(yi)
        vi_list.append(vi)

    k = len(yi_list)
    if k == 0:
        return {"k_informative": 0, "or": np.nan, "ci_lo": np.nan, "ci_hi": np.nan, "p": np.nan, "tau2": np.nan}
    wi = [1.0 / v for v in vi_list]
    sum_w = sum(wi)
    mu_fe = sum(w * y for w, y in zip(wi, yi_list)) / sum_w
    q = sum(w * (y - mu_fe) ** 2 for w, y in zip(wi, yi_list))
    c_denom = sum_w - sum(w * w for w in wi) / sum_w
    tau2 = max(0.0, (q - (k - 1)) / c_denom) if (k > 1 and c_denom > 0) else 0.0
    wi_re = [1.0 / (v + tau2) for v in vi_list]
    sum_w_re = sum(wi_re)
    mu_re = sum(w * y for w, y in zip(wi_re, yi_list)) / sum_w_re
    se_re = math.sqrt(1.0 / sum_w_re)
    z = mu_re / se_re
    p_val = float(2.0 * stats.norm.sf(abs(z)))
    return {
        "k_informative": k,
        "or": math.exp(mu_re),
        "ci_lo": math.exp(mu_re - 1.959963984540054 * se_re),
        "ci_hi": math.exp(mu_re + 1.959963984540054 * se_re),
        "p": p_val,
        "tau2": tau2,
    }


def bh_fdr(pvals: list[float]) -> list[float]:
    """Benjamini-Hochberg FDR adjustment preserving NaNs."""
    arr = np.asarray(pvals, dtype=float)
    out = np.full_like(arr, np.nan)
    valid_idx = np.where(~np.isnan(arr))[0]
    m = len(valid_idx)
    if m == 0:
        return out.tolist()
    sub = arr[valid_idx]
    order = np.argsort(sub)
    ranked = sub[order]
    adj = np.empty(m, dtype=float)
    prev = 1.0
    for i in range(m - 1, -1, -1):
        val = min(prev, ranked[i] * m / (i + 1))
        adj[i] = min(1.0, max(0.0, val))
        prev = adj[i]
    inv = np.empty(m, dtype=float)
    inv[order] = adj
    out[valid_idx] = inv
    return out.tolist()


def cochran_q_between(subgroup_results: list[dict[str, Any]]) -> tuple[float, int, float]:
    """Inverse-variance Cochran Q_between across k>=2 subgroups with finite log_or and se_log_or."""
    valid = [
        (r["log_or"], r["se_log_or"])
        for r in subgroup_results
        if not np.isnan(r["log_or"]) and not np.isnan(r["se_log_or"]) and r["se_log_or"] > 0
    ]
    if len(valid) < 2:
        return (np.nan, 0, np.nan)
    weights = [1.0 / (se * se) for _, se in valid]
    sum_w = sum(weights)
    mu = sum(w * lo for w, (lo, _) in zip(weights, valid)) / sum_w
    q_b = sum(w * (lo - mu) ** 2 for w, (lo, _) in zip(weights, valid))
    df = len(valid) - 1
    p_b = float(stats.chi2.sf(q_b, df))
    return (q_b, df, p_b)


def extract_trial_data(spec: dict[str, Any]) -> tuple[dict[str, Any], list[dict[str, Any]]]:
    """Extract metadata row and endpoint event rows for one trial spec."""
    study = fetch_ctgov_study(spec["nct_id"])
    has_results = bool(study.get("hasResults", False))
    ps = study.get("protocolSection", {})
    status_mod = ps.get("statusModule", {})
    design_mod = ps.get("designModule", {})
    id_mod = ps.get("identificationModule", {})

    if spec["design_role"] == "unposted_anchor" or not has_results:
        meta = {
            "trial_name": spec["trial_name"],
            "nct_id": spec["nct_id"],
            "drug": spec["drug"],
            "tumor_type": spec["tumor_type"],
            "comparator_type": spec["comparator_type"],
            "regimen_type": spec["regimen_type"],
            "comparator_detail": spec["comparator_detail"],
            "blinding": spec["blinding"],
            "allocation_ratio": spec["allocation_ratio"],
            "design_role": spec["design_role"],
            "has_results": has_results,
            "overall_status": status_mod.get("overallStatus", ""),
            "enrollment_count": (design_mod.get("enrollmentInfo") or {}).get("count", np.nan),
            "last_update_post_date": (status_mod.get("lastUpdatePostDateStruct") or {}).get("date", ""),
            "exp_group_ids": ";".join(spec["exp_group_ids"]),
            "ctrl_group_ids": ";".join(spec["ctrl_group_ids"]),
            "excluded_group_ids": ";".join(spec["excluded_group_ids"]),
            "exp_sae_n": 0,
            "ctrl_sae_n": 0,
            "total_sae_n": 0,
            "exp_death_n": 0,
            "ctrl_death_n": 0,
            "exp_any_sae": 0,
            "ctrl_any_sae": 0,
            "exp_deaths": 0,
            "ctrl_deaths": 0,
            "mortality_scope": spec["mortality_scope"],
            "frequency_threshold": "",
            "meddra_vocabularies": "",
            "serious_event_rows_raw": 0,
            "duplicate_pt_rows_deduped": 0,
            "radiation_pneumonitis_exp": 0,
            "radiation_pneumonitis_ctrl": 0,
            "period_note": spec["period_note"],
            "official_title": (id_mod.get("officialTitle") or "")[:220],
            "retrieved_date_utc": RETRIEVED_DATE_UTC,
        }
        return meta, []

    ae = study.get("resultsSection", {}).get("adverseEventsModule", {})
    groups_by_id = {g["id"]: g for g in ae.get("eventGroups", [])}
    exp_ids = spec["exp_group_ids"]
    ctrl_ids = spec["ctrl_group_ids"]

    for gid in exp_ids + ctrl_ids:
        if gid not in groups_by_id:
            raise RuntimeError(f"{spec['trial_name']} ({spec['nct_id']}): group {gid} not found in eventGroups")

    exp_sae_n = sum(int(groups_by_id[g].get("seriousNumAtRisk") or 0) for g in exp_ids)
    ctrl_sae_n = sum(int(groups_by_id[g].get("seriousNumAtRisk") or 0) for g in ctrl_ids)
    exp_oth_n = sum(int(groups_by_id[g].get("otherNumAtRisk") or 0) for g in exp_ids)
    ctrl_oth_n = sum(int(groups_by_id[g].get("otherNumAtRisk") or 0) for g in ctrl_ids)
    exp_dth_n = sum(int(groups_by_id[g].get("deathsNumAtRisk") or 0) for g in exp_ids)
    ctrl_dth_n = sum(int(groups_by_id[g].get("deathsNumAtRisk") or 0) for g in ctrl_ids)

    exp_any_sae = sum(int(groups_by_id[g].get("seriousNumAffected") or 0) for g in exp_ids)
    ctrl_any_sae = sum(int(groups_by_id[g].get("seriousNumAffected") or 0) for g in ctrl_ids)
    exp_any_oth = sum(int(groups_by_id[g].get("otherNumAffected") or 0) for g in exp_ids)
    ctrl_any_oth = sum(int(groups_by_id[g].get("otherNumAffected") or 0) for g in ctrl_ids)
    exp_deaths = sum(int(groups_by_id[g].get("deathsNumAffected") or 0) for g in exp_ids)
    ctrl_deaths = sum(int(groups_by_id[g].get("deathsNumAffected") or 0) for g in ctrl_ids)

    # Deduplicate seriousEvents rows by lowercase PT per groupId (max(numAffected)) and drop SOC rollups
    sev_raw = ae.get("seriousEvents", [])
    vocabs = sorted(set((e.get("sourceVocabulary") or "").strip() for e in sev_raw if e.get("sourceVocabulary")))
    pt_group_counts: dict[str, dict[str, int]] = {}
    dup_count = 0
    for e in sev_raw:
        term_raw = (e.get("term") or "").strip()
        soc_raw = (e.get("organSystem") or "").strip()
        tl = term_raw.lower()
        if not tl or tl == soc_raw.lower() or tl.startswith("total "):
            continue
        if tl in pt_group_counts:
            dup_count += 1
        gmap = pt_group_counts.setdefault(tl, {})
        for st in e.get("stats", []):
            gid = st.get("groupId", "")
            aff = int(st.get("numAffected") or 0)
            gmap[gid] = max(gmap.get(gid, 0), aff)

    # Audit radiation pneumonitis separately for transparent sensitivity reporting
    rad_pneum_exp = sum(pt_group_counts.get("radiation pneumonitis", {}).get(g, 0) for g in exp_ids)
    rad_pneum_ctrl = sum(pt_group_counts.get("radiation pneumonitis", {}).get(g, 0) for g in ctrl_ids)

    meta = {
        "trial_name": spec["trial_name"],
        "nct_id": spec["nct_id"],
        "drug": spec["drug"],
        "tumor_type": spec["tumor_type"],
        "comparator_type": spec["comparator_type"],
        "regimen_type": spec["regimen_type"],
        "comparator_detail": spec["comparator_detail"],
        "blinding": spec["blinding"],
        "allocation_ratio": spec["allocation_ratio"],
        "design_role": spec["design_role"],
        "has_results": has_results,
        "overall_status": status_mod.get("overallStatus", ""),
        "enrollment_count": (design_mod.get("enrollmentInfo") or {}).get("count", np.nan),
        "last_update_post_date": (status_mod.get("lastUpdatePostDateStruct") or {}).get("date", ""),
        "exp_group_ids": ";".join(exp_ids),
        "ctrl_group_ids": ";".join(ctrl_ids),
        "excluded_group_ids": ";".join(spec["excluded_group_ids"]),
        "exp_sae_n": exp_sae_n,
        "ctrl_sae_n": ctrl_sae_n,
        "total_sae_n": exp_sae_n + ctrl_sae_n,
        "exp_death_n": exp_dth_n,
        "ctrl_death_n": ctrl_dth_n,
        "exp_any_sae": exp_any_sae,
        "ctrl_any_sae": ctrl_any_sae,
        "exp_deaths": exp_deaths,
        "ctrl_deaths": ctrl_deaths,
        "mortality_scope": spec["mortality_scope"],
        "frequency_threshold": str(ae.get("frequencyThreshold", "")),
        "meddra_vocabularies": ";".join(vocabs),
        "serious_event_rows_raw": len(sev_raw),
        "duplicate_pt_rows_deduped": dup_count,
        "radiation_pneumonitis_exp": rad_pneum_exp,
        "radiation_pneumonitis_ctrl": rad_pneum_ctrl,
        "period_note": spec["period_note"],
        "official_title": (id_mod.get("officialTitle") or "")[:220],
        "retrieved_date_utc": RETRIEVED_DATE_UTC,
    }

    event_rows: list[dict[str, Any]] = []

    def add_row(
        endpoint: str,
        exp_lb: int,
        exp_ub: int,
        exp_n: int,
        ctrl_lb: int,
        ctrl_ub: int,
        ctrl_n: int,
        matched_pts: list[str],
    ) -> None:
        peto_ub = yusuf_peto_pool([(exp_ub, exp_n, ctrl_ub, ctrl_n)])
        event_rows.append(
            {
                "trial_name": spec["trial_name"],
                "nct_id": spec["nct_id"],
                "drug": spec["drug"],
                "tumor_type": spec["tumor_type"],
                "comparator_type": spec["comparator_type"],
                "regimen_type": spec["regimen_type"],
                "endpoint": endpoint,
                "endpoint_label": ENDPOINT_LABELS[endpoint],
                "exp_events_lb": exp_lb,
                "exp_events_ub": exp_ub,
                "exp_n": exp_n,
                "exp_rate_ub_pct": round(100.0 * exp_ub / exp_n, 3) if exp_n > 0 else np.nan,
                "ctrl_events_lb": ctrl_lb,
                "ctrl_events_ub": ctrl_ub,
                "ctrl_n": ctrl_n,
                "ctrl_rate_ub_pct": round(100.0 * ctrl_ub / ctrl_n, 3) if ctrl_n > 0 else np.nan,
                "trial_peto_or_ub": round(peto_ub["or"], 4) if not np.isnan(peto_ub["or"]) else np.nan,
                "trial_peto_ci_lo_ub": round(peto_ub["ci_lo"], 4) if not np.isnan(peto_ub["ci_lo"]) else np.nan,
                "trial_peto_ci_hi_ub": round(peto_ub["ci_hi"], 4) if not np.isnan(peto_ub["ci_hi"]) else np.nan,
                "trial_peto_p_ub": peto_ub["p"],
                "matched_pts": "; ".join(sorted(matched_pts)),
                "mortality_scope": spec["mortality_scope"],
                "retrieved_date_utc": RETRIEVED_DATE_UTC,
            }
        )

    # Trial-level exact unique-subject endpoints
    add_row("any_sae", exp_any_sae, exp_any_sae, exp_sae_n, ctrl_any_sae, ctrl_any_sae, ctrl_sae_n, ["[unique_subject_sae]"])
    add_row("any_other_ae", exp_any_oth, exp_any_oth, exp_oth_n, ctrl_any_oth, ctrl_any_oth, ctrl_oth_n, ["[unique_subject_other_ae]"])
    add_row("all_cause_mortality", exp_deaths, exp_deaths, exp_dth_n, ctrl_deaths, ctrl_deaths, ctrl_dth_n, ["[unique_subject_deaths]"])

    # Analysis-defined PT-level clinical SAE baskets + sensitivity baskets with mutually-exclusive group-level [LB-UB] bounds
    for basket, pt_set in {**SAE_BASKETS, **SENSITIVITY_BASKETS}.items():
        matched = [pt for pt in pt_set if pt in pt_group_counts]

        def arm_bounds(gids: list[str]) -> tuple[int, int]:
            tot_lb = 0
            tot_ub = 0
            for gid in gids:
                n_g = int(groups_by_id[gid].get("seriousNumAtRisk") or 0)
                vals = [pt_group_counts[pt].get(gid, 0) for pt in matched]
                g_lb = max(vals) if vals else 0
                g_ub = min(n_g, sum(vals)) if vals else 0
                tot_lb += g_lb
                tot_ub += g_ub
            return tot_lb, tot_ub

        e_lb, e_ub = arm_bounds(exp_ids)
        c_lb, c_ub = arm_bounds(ctrl_ids)
        # Keep only PTs with >=1 event across included arms in matched_pts string
        active_pts = [
            pt for pt in matched
            if sum(pt_group_counts[pt].get(g, 0) for g in exp_ids + ctrl_ids) > 0
        ]
        add_row(basket, e_lb, e_ub, exp_sae_n, c_lb, c_ub, ctrl_sae_n, active_pts)

    return meta, event_rows


def build_meta_summary(ev_df: pd.DataFrame) -> pd.DataFrame:
    """Compute stratified Yusuf-Peto (UB & LB), Mantel-Haenszel, and DerSimonian-Laird pools + interactions."""
    prim_df = ev_df[ev_df["comparator_type"] == "placebo_or_arpi_backbone"]
    strata_defs: list[tuple[str, str, pd.DataFrame]] = [
        ("overall_placebo_or_arpi_backbone", "All PARP vs Placebo/ARPI Backbone (Primary Pool, k=12)", prim_df),
        ("overall_active_chemo_or_nha", "All PARP vs Active Chemo/NHA (Sensitivity Pool, k=4)", ev_df[ev_df["comparator_type"] == "active_chemo_or_nha"]),
        ("overall_all_16_rcts", "All 16 Active-Indication Phase 3 PARP RCTs (Unstratified)", ev_df),
        ("drug_Olaparib_placebo_backbone", "Olaparib vs Placebo/ARPI Backbone (k=5)", prim_df[prim_df["drug"] == "Olaparib"]),
        ("drug_Niraparib_placebo_backbone", "Niraparib vs Placebo/ARPI Backbone (k=4)", prim_df[prim_df["drug"] == "Niraparib"]),
        ("drug_Rucaparib_placebo_backbone", "Rucaparib vs Placebo/ARPI Backbone (k=2)", prim_df[prim_df["drug"] == "Rucaparib"]),
        ("drug_Talazoparib_placebo_backbone", "Talazoparib vs Placebo/ARPI Backbone (k=1)", prim_df[prim_df["drug"] == "Talazoparib"]),
        ("drug_Olaparib_all", "Olaparib (All 7 RCTs)", ev_df[ev_df["drug"] == "Olaparib"]),
        ("drug_Niraparib_all", "Niraparib (All 4 RCTs)", ev_df[ev_df["drug"] == "Niraparib"]),
        ("drug_Rucaparib_all", "Rucaparib (All 3 RCTs)", ev_df[ev_df["drug"] == "Rucaparib"]),
        ("drug_Talazoparib_all", "Talazoparib (All 2 RCTs)", ev_df[ev_df["drug"] == "Talazoparib"]),
        ("regimen_parp_plus_arpi", "PARP + ARPI Prostate Combination (PROpel/MAGNITUDE/AMPLITUDE/TALAPRO-2, k=4)", ev_df[ev_df["regimen_type"] == "parp_plus_arpi"]),
        ("regimen_parp_monotherapy_placebo", "PARP Monotherapy vs Placebo (k=8)", prim_df[prim_df["regimen_type"] == "parp_monotherapy"]),
        ("tumor_ovarian_placebo", "Ovarian Maintenance vs Placebo (k=6)", prim_df[prim_df["tumor_type"] == "ovarian"]),
        ("tumor_non_ovarian_placebo", "Non-Ovarian vs Placebo/ARPI Backbone (k=6)", prim_df[prim_df["tumor_type"] != "ovarian"]),
        ("tumor_ovarian_all", "Ovarian Cancer (6 RCTs)", ev_df[ev_df["tumor_type"] == "ovarian"]),
        ("tumor_breast_all", "Breast Cancer (3 RCTs: OlympiA/OlympiAD/EMBRACA)", ev_df[ev_df["tumor_type"] == "breast"]),
        ("tumor_prostate_all", "Prostate Cancer (6 RCTs)", ev_df[ev_df["tumor_type"] == "prostate"]),
        ("tumor_pancreatic_placebo", "Pancreatic Cancer (POLO)", ev_df[ev_df["tumor_type"] == "pancreatic"]),
        (
            "sensitivity_primary_excl_rucaparib_ontx_mortality",
            "Mortality Sensitivity: Primary Pool Excl. ARIEL3 & ATHENA-MONO (k=10)",
            prim_df[~prim_df["trial_name"].isin(["ARIEL3", "ATHENA-MONO", "TRITON3"])],
        ),
        (
            "sensitivity_primary_strict_full_followup",
            "Mortality Sensitivity: Primary Pool Strictly Full Posted Follow-Up (Excl. ARIEL3/ATHENA-MONO/PRIMA, k=9)",
            prim_df[prim_df["mortality_scope"] == "full_posted_followup"],
        ),
        (
            "sensitivity_all_strict_full_followup",
            "Mortality Sensitivity: All Posted RCTs Strictly Full Posted Follow-Up (k=12)",
            ev_df[ev_df["mortality_scope"] == "full_posted_followup"],
        ),
    ]

    summary_rows: list[dict[str, Any]] = []
    # Keep Peto UB objects indexed by (stratum_id, endpoint) for Cochran Q_between
    peto_lookup: dict[tuple[str, str], dict[str, Any]] = {}

    for stratum_id, stratum_label, sub_df in strata_defs:
        for ep in ENDPOINT_LABELS.keys():
            ep_df = sub_df[sub_df["endpoint"] == ep]
            k_trials = len(ep_df)
            ub_tuples = [
                (int(r.exp_events_ub), int(r.exp_n), int(r.ctrl_events_ub), int(r.ctrl_n))
                for r in ep_df.itertuples(index=False)
            ]
            lb_tuples = [
                (int(r.exp_events_lb), int(r.exp_n), int(r.ctrl_events_lb), int(r.ctrl_n))
                for r in ep_df.itertuples(index=False)
            ]
            peto_ub = yusuf_peto_pool(ub_tuples)
            peto_lb = yusuf_peto_pool(lb_tuples)
            mh_ub = mantel_haenszel_pool(ub_tuples)
            dl_ub = dersimonian_laird_pool(ub_tuples)
            peto_lookup[(stratum_id, ep)] = peto_ub

            exp_ev_ub = int(ep_df["exp_events_ub"].sum())
            exp_ev_lb = int(ep_df["exp_events_lb"].sum())
            exp_n = int(ep_df["exp_n"].sum())
            ctrl_ev_ub = int(ep_df["ctrl_events_ub"].sum())
            ctrl_ev_lb = int(ep_df["ctrl_events_lb"].sum())
            ctrl_n = int(ep_df["ctrl_n"].sum())

            summary_rows.append(
                {
                    "stratum_id": stratum_id,
                    "stratum_label": stratum_label,
                    "endpoint": ep,
                    "endpoint_label": ENDPOINT_LABELS[ep],
                    "k_trials": k_trials,
                    "k_informative_peto": peto_ub["k_informative"],
                    "exp_events_lb": exp_ev_lb,
                    "exp_events_ub": exp_ev_ub,
                    "exp_n": exp_n,
                    "exp_rate_ub_pct": round(100.0 * exp_ev_ub / exp_n, 3) if exp_n > 0 else np.nan,
                    "ctrl_events_lb": ctrl_ev_lb,
                    "ctrl_events_ub": ctrl_ev_ub,
                    "ctrl_n": ctrl_n,
                    "ctrl_rate_ub_pct": round(100.0 * ctrl_ev_ub / ctrl_n, 3) if ctrl_n > 0 else np.nan,
                    "peto_or_ub": round(peto_ub["or"], 4) if not np.isnan(peto_ub["or"]) else np.nan,
                    "peto_ci_lo_ub": round(peto_ub["ci_lo"], 4) if not np.isnan(peto_ub["ci_lo"]) else np.nan,
                    "peto_ci_hi_ub": round(peto_ub["ci_hi"], 4) if not np.isnan(peto_ub["ci_hi"]) else np.nan,
                    "peto_p_ub": peto_ub["p"],
                    "peto_q_bh_ub": np.nan,
                    "peto_i2_ub": round(peto_ub["i2"], 2) if not np.isnan(peto_ub["i2"]) else np.nan,
                    "peto_or_lb": round(peto_lb["or"], 4) if not np.isnan(peto_lb["or"]) else np.nan,
                    "peto_ci_lo_lb": round(peto_lb["ci_lo"], 4) if not np.isnan(peto_lb["ci_lo"]) else np.nan,
                    "peto_ci_hi_lb": round(peto_lb["ci_hi"], 4) if not np.isnan(peto_lb["ci_hi"]) else np.nan,
                    "peto_p_lb": peto_lb["p"],
                    "mh_or_ub": round(mh_ub["or"], 4) if not np.isnan(mh_ub["or"]) else np.nan,
                    "mh_ci_lo_ub": round(mh_ub["ci_lo"], 4) if not np.isnan(mh_ub["ci_lo"]) else np.nan,
                    "mh_ci_hi_ub": round(mh_ub["ci_hi"], 4) if not np.isnan(mh_ub["ci_hi"]) else np.nan,
                    "mh_p_ub": mh_ub["p"],
                    "dl_or_ub": round(dl_ub["or"], 4) if not np.isnan(dl_ub["or"]) else np.nan,
                    "dl_ci_lo_ub": round(dl_ub["ci_lo"], 4) if not np.isnan(dl_ub["ci_lo"]) else np.nan,
                    "dl_ci_hi_ub": round(dl_ub["ci_hi"], 4) if not np.isnan(dl_ub["ci_hi"]) else np.nan,
                    "dl_p_ub": dl_ub["p"],
                    "q_between_drugs_placebo": np.nan,
                    "p_between_drugs_placebo": np.nan,
                    "q_between_arpi_vs_mono": np.nan,
                    "p_between_arpi_vs_mono": np.nan,
                    "q_between_ovarian_vs_nonovarian": np.nan,
                    "p_between_ovarian_vs_nonovarian": np.nan,
                    "q_between_placebo_vs_active": np.nan,
                    "p_between_placebo_vs_active": np.nan,
                    "retrieved_date_utc": RETRIEVED_DATE_UTC,
                }
            )

    df = pd.DataFrame(summary_rows)

    # Apply BH-FDR within each stratum strictly across the 13 primary endpoints (excluding 2 sensitivity baskets)
    for sid in df["stratum_id"].unique():
        mask = (df["stratum_id"] == sid) & (df["endpoint"].isin(PRIMARY_ENDPOINTS))
        df.loc[mask, "peto_q_bh_ub"] = bh_fdr(df.loc[mask, "peto_p_ub"].tolist())

    # Populate Cochran Q_between interaction statistics on the primary overall_placebo_or_arpi_backbone rows
    for ep in ENDPOINT_LABELS.keys():
        q_drug, _, p_drug = cochran_q_between(
            [
                peto_lookup[(s, ep)]
                for s in [
                    "drug_Olaparib_placebo_backbone",
                    "drug_Niraparib_placebo_backbone",
                    "drug_Rucaparib_placebo_backbone",
                    "drug_Talazoparib_placebo_backbone",
                ]
            ]
        )
        q_arpi, _, p_arpi = cochran_q_between(
            [
                peto_lookup[("regimen_parp_plus_arpi", ep)],
                peto_lookup[("regimen_parp_monotherapy_placebo", ep)],
            ]
        )
        q_ov, _, p_ov = cochran_q_between(
            [
                peto_lookup[("tumor_ovarian_placebo", ep)],
                peto_lookup[("tumor_non_ovarian_placebo", ep)],
            ]
        )
        q_cmp, _, p_cmp = cochran_q_between(
            [
                peto_lookup[("overall_placebo_or_arpi_backbone", ep)],
                peto_lookup[("overall_active_chemo_or_nha", ep)],
            ]
        )
        m_prim = (df["stratum_id"] == "overall_placebo_or_arpi_backbone") & (df["endpoint"] == ep)
        df.loc[m_prim, "q_between_drugs_placebo"] = round(q_drug, 4) if not np.isnan(q_drug) else np.nan
        df.loc[m_prim, "p_between_drugs_placebo"] = p_drug
        df.loc[m_prim, "q_between_arpi_vs_mono"] = round(q_arpi, 4) if not np.isnan(q_arpi) else np.nan
        df.loc[m_prim, "p_between_arpi_vs_mono"] = p_arpi
        df.loc[m_prim, "q_between_ovarian_vs_nonovarian"] = round(q_ov, 4) if not np.isnan(q_ov) else np.nan
        df.loc[m_prim, "p_between_ovarian_vs_nonovarian"] = p_ov
        df.loc[m_prim, "q_between_placebo_vs_active"] = round(q_cmp, 4) if not np.isnan(q_cmp) else np.nan
        df.loc[m_prim, "p_between_placebo_vs_active"] = p_cmp

    return df


def main() -> None:
    meta_rows: list[dict[str, Any]] = []
    all_event_rows: list[dict[str, Any]] = []

    for spec in TRIAL_SPECS:
        meta, evs = extract_trial_data(spec)
        meta_rows.append(meta)
        all_event_rows.extend(evs)

    meta_df = pd.DataFrame(meta_rows)
    ev_df = pd.DataFrame(all_event_rows)
    summary_df = build_meta_summary(ev_df)

    meta_path = ROOT / "ctgov_parp_trial_metadata.csv"
    ev_path = ROOT / "ctgov_parp_sae_events.csv"
    sum_path = ROOT / "ctgov_parp_meta_summary.csv"

    meta_df.to_csv(meta_path, index=False)
    ev_df.to_csv(ev_path, index=False)
    summary_df.to_csv(sum_path, index=False)

    posted = meta_df[meta_df["design_role"] == "posted_phase3_rct"]
    prim = posted[posted["comparator_type"] == "placebo_or_arpi_backbone"]
    act = posted[posted["comparator_type"] == "active_chemo_or_nha"]
    print(f"[PILLAR 1 COMPLETE] {len(posted)} posted Phase 3 PARP RCTs + {len(meta_df) - len(posted)} unposted anchors audited")
    print(f"  Total SAE-at-risk N across {len(posted)} posted RCTs: {int(posted['total_sae_n'].sum()):,} (PARP {int(posted['exp_sae_n'].sum()):,} vs Ctrl {int(posted['ctrl_sae_n'].sum()):,})")
    print(f"  Primary placebo/ARPI-backbone pool (k={len(prim)}): N={int(prim['total_sae_n'].sum()):,} (PARP {int(prim['exp_sae_n'].sum()):,} vs Ctrl {int(prim['ctrl_sae_n'].sum()):,})")
    print(f"  Active chemo/NHA sensitivity pool (k={len(act)}): N={int(act['total_sae_n'].sum()):,} (PARP {int(act['exp_sae_n'].sum()):,} vs Ctrl {int(act['ctrl_sae_n'].sum()):,})")
    print("  Mortality scope counts across posted RCTs:", posted["mortality_scope"].value_counts().to_dict())
    print("\n--- Primary Placebo/ARPI-Backbone Pool Summary ---")
    p_sub = summary_df[summary_df["stratum_id"] == "overall_placebo_or_arpi_backbone"]
    for r in p_sub.itertuples(index=False):
        print(
            f"  {r.endpoint:38s} | PARP {r.exp_events_lb}-{r.exp_events_ub}/{r.exp_n} ({r.exp_rate_ub_pct:5.2f}%) "
            f"vs Ctrl {r.ctrl_events_lb}-{r.ctrl_events_ub}/{r.ctrl_n} ({r.ctrl_rate_ub_pct:5.2f}%) | "
            f"Peto OR={r.peto_or_ub} ({r.peto_ci_lo_ub}-{r.peto_ci_hi_ub}) p={r.peto_p_ub:.3g} qBH={r.peto_q_bh_ub:.3g} "
            f"| MH={r.mh_or_ub} DL={r.dl_or_ub} | p_drug={r.p_between_drugs_placebo:.3g} | p_ARPI={r.p_between_arpi_vs_mono:.3g}"
        )
    print("\n--- Mortality Full-Posted-Followup Sensitivities ---")
    for sid in ("sensitivity_primary_excl_rucaparib_ontx_mortality", "sensitivity_primary_strict_full_followup", "sensitivity_all_strict_full_followup"):
        r = summary_df[(summary_df["stratum_id"] == sid) & (summary_df["endpoint"] == "all_cause_mortality")].iloc[0]
        print(
            f"  {sid:50s} (k={r.k_trials:2d}) | PARP {r.exp_events_ub}/{r.exp_n} ({r.exp_rate_ub_pct:.2f}%) vs "
            f"Ctrl {r.ctrl_events_ub}/{r.ctrl_n} ({r.ctrl_rate_ub_pct:.2f}%) | Peto OR={r.peto_or_ub} ({r.peto_ci_lo_ub}-{r.peto_ci_hi_ub}) p={r.peto_p_ub:.4g}"
        )


if __name__ == "__main__":
    main()
