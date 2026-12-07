#!/usr/bin/env python3
"""Pillar 3: Clinical-Setting Interaction Analysis & Live Open Targets Target-Safety Matrix.

Integrates two fully reproducible, zero-OpenFDA analytical modules:

  Module A (parp_setting_interactions.csv):
    Reads Pillar 1 tracked ClinicalTrials.gov CSVs (ctgov_parp_meta_summary.csv) and quantifies
    both relative (Cochran Q_between across Yusuf-Peto log-ORs) and absolute (unadjusted excess
    risk difference [ARD] and descriptive two-sided Fisher's test on PARP-arm incidence) across:
      1. Regimen: PARP + ARPI prostate combination (PROpel/MAGNITUDE/AMPLITUDE/TALAPRO-2, k=4)
                  vs PARP monotherapy vs placebo (k=8)
      2. Tumor / Prior-Platinum Setting: Platinum-pretreated ovarian maintenance (k=6)
                  vs Non-ovarian placebo/ARPI-backbone trials (k=6)
      3. Comparator Design: Placebo/ARPI-backbone (k=12) vs Active Chemo/NHA (k=4)

  Module B (parp_target_safety_matrix.csv):
    Live-queries Open Targets Platform GraphQL v4 for 12 mechanistic on-target, off-target,
    renal-transporter, and drug-disposition loci:
      - DNA repair / PARP trapping: PARP1, PARP2, PARP3
      - Monoamine reuptake off-targets: SLC6A2 (NET), SLC6A3 (DAT), SLC6A4 (SERT)
      - Renal creatinine secretion transporters: SLC47A1 (MATE1), SLC47A2 (MATE2-K), SLC22A2 (OCT2)
      - Hepatic metabolism / efflux DDI axes: CYP3A4, ABCB1 (P-gp), ABCG2 (BCRP)
    Extracts live gnomAD LOEUF constraint, human curated safetyLiabilities, IMPC/MGI
    mousePhenotypes (disambiguating paralogous Slc47a1 vs Slc47a2 mouse models via targetInModel),
    and small-molecule tractability, dynamically linking empirical Pillar 1 & Pillar 2 metrics.
"""

from __future__ import annotations

import hashlib
import json
import math
import time
import urllib.error
import urllib.request
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from scipy import stats

ROOT = Path(__file__).resolve().parent
LOCAL_CACHE_DIR = ROOT / ".cache" / "opentargets"
OT_GRAPHQL_URL = "https://api.platform.opentargets.org/api/v4/graphql"
USER_AGENT = "jmbailey-bio-open-science/1.0"
RETRIEVED_DATE_UTC = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")

TARGET_SPECS: list[dict[str, str]] = [
    {
        "symbol": "PARP1",
        "ensembl_id": "ENSG00000143799",
        "pharmacologic_role": "Primary On-Target (DNA SSB Repair & Trapping)",
        "affected_drugs": "Olaparib; Niraparib; Rucaparib; Talazoparib (all 4)",
        "clinical_phenotype_link": "Synthetic lethality in HRD tumors; DNA-trapping cytotoxicity; MDS/AML clonal selection",
    },
    {
        "symbol": "PARP2",
        "ensembl_id": "ENSG00000129484",
        "pharmacologic_role": "Primary On-Target (Erythropoiesis & PARP2 Trapping)",
        "affected_drugs": "Talazoparib (strongest trapping) > Niraparib > Olaparib ~ Rucaparib",
        "clinical_phenotype_link": "Class-wide severe anemia SAE (Peto OR {anem_peto_or:.2f}, MH OR {anem_mh_or:.2f}; peaking at {t2_anem_pct:.2f}% in TALAPRO-2); Parp2-KO erythroid failure",
    },
    {
        "symbol": "PARP3",
        "ensembl_id": "ENSG00000041880",
        "pharmacologic_role": "Secondary PARP Isoform",
        "affected_drugs": "Olaparib; Rucaparib (Open Targets MoA annotated)",
        "clinical_phenotype_link": "Non-homologous end-joining accessory isoform; minimal standalone hematologic toxicity",
    },
    {
        "symbol": "SLC6A2",
        "ensembl_id": "ENSG00000103546",
        "pharmacologic_role": "Off-Target Monoamine Transporter (NET)",
        "affected_drugs": "Niraparib (inhibits DAT, NET, and SERT per Zejula Sec 12.2)",
        "clinical_phenotype_link": "Sympathomimetic hypertension, hypertensive crisis, tachycardia, insomnia, PRES",
    },
    {
        "symbol": "SLC6A3",
        "ensembl_id": "ENSG00000142319",
        "pharmacologic_role": "Off-Target Monoamine Transporter (DAT)",
        "affected_drugs": "Niraparib (inhibits DAT, NET, and SERT per Zejula Sec 12.2)",
        "clinical_phenotype_link": "Central dopaminergic/sympathomimetic activation, insomnia, hypertension, PRES",
    },
    {
        "symbol": "SLC6A4",
        "ensembl_id": "ENSG00000108576",
        "pharmacologic_role": "Off-Target Monoamine Transporter (SERT)",
        "affected_drugs": "Niraparib (inhibits DAT, NET, and SERT per Zejula Sec 12.2)",
        "clinical_phenotype_link": "Serotonergic/CNS and autonomic cardiovascular adverse effects (insomnia, pulse/BP elevation)",
    },
    {
        "symbol": "SLC47A1",
        "ensembl_id": "ENSG00000142494",
        "pharmacologic_role": "Renal Proximal Tubule Creatinine Efflux (MATE1)",
        "affected_drugs": "Rucaparib (strongest) > Olaparib ~ Niraparib; Talazoparib neutral",
        "clinical_phenotype_link": "Tubular creatinine secretion blockade mimicking AKI; Rucaparib FAERS creatinine LLR={ruc_creat_llr:.1f} & RCT renal Peto OR {ruc_ren_or:.2f}",
        "mouse_ortholog_filter": "Slc47a1",
    },
    {
        "symbol": "SLC47A2",
        "ensembl_id": "ENSG00000180638",
        "pharmacologic_role": "Renal Proximal Tubule Creatinine Efflux (MATE2-K)",
        "affected_drugs": "Rucaparib > Olaparib ~ Niraparib; Talazoparib neutral",
        "clinical_phenotype_link": "Co-mediates reversible tubular creatinine secretion blockade without true GFR loss (Slc47a2 KO: 2 specific mouse phenotypes; creatinine/BUN map to Slc47a1)",
        "mouse_ortholog_filter": "Slc47a2",
    },
    {
        "symbol": "SLC22A2",
        "ensembl_id": "ENSG00000112499",
        "pharmacologic_role": "Renal Basolateral Organic Cation Uptake (OCT2)",
        "affected_drugs": "Rucaparib; Olaparib (in vitro OCT2 inhibition); Niraparib & Talazoparib neutral",
        "clinical_phenotype_link": "Basolateral creatinine/metformin uptake inhibition; amplifies Rucaparib creatinine signal",
    },
    {
        "symbol": "CYP3A4",
        "ensembl_id": "ENSG00000160868",
        "pharmacologic_role": "Primary Hepatic Oxidative Metabolism Axis",
        "affected_drugs": "Olaparib (primary substrate; strong/moderate CYP3A4 inhibitor/inducer DDI); Rucaparib (inhibited)",
        "clinical_phenotype_link": "Strong CYP3A4 inhibitors require Lynparza dose reduction; enzalutamide induces CYP3A4 (not paired with olaparib)",
    },
    {
        "symbol": "ABCB1",
        "ensembl_id": "ENSG00000085563",
        "pharmacologic_role": "Intestinal/BBB Efflux Transporter (P-gp / MDR1)",
        "affected_drugs": "Talazoparib (major substrate; P-gp inhibitors require Talzenna dose cut); Olaparib; Rucaparib",
        "clinical_phenotype_link": "Strong P-gp inhibitor (itraconazole) increases talazoparib AUC ~56% (other P-gp inhibitors ~45%); enzalutamide inhibits P-gp in vivo (increasing talazoparib exposure ~2-fold and digoxin AUC 33%), requiring 0.5 mg QD talazoparib in TALAPRO-2/TALAPRO-3",
    },
    {
        "symbol": "ABCG2",
        "ensembl_id": "ENSG00000118777",
        "pharmacologic_role": "Efflux Transporter (BCRP)",
        "affected_drugs": "Talazoparib (substrate); Rucaparib (inhibitor); Niraparib (substrate)",
        "clinical_phenotype_link": "Modulates oral bioavailability and CNS/tissue distribution; BCRP inhibitor DDI labeled on Talzenna",
    },
]

TARGET_QUERY = """
query($id: String!) {
  target(ensemblId: $id) {
    id
    approvedSymbol
    approvedName
    geneticConstraint { constraintType score oe oeLower oeUpper }
    safetyLiabilities {
      event
      eventId
      datasource
      literature
      effects { direction dosing }
      biosamples { tissueLabel cellLabel }
    }
    mousePhenotypes {
      modelPhenotypeId
      modelPhenotypeLabel
      targetInModel
      modelPhenotypeClasses { label }
    }
    tractability { label modality value }
  }
}
"""

FOCAL_ENDPOINTS = [
    "any_sae",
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

SENSITIVITY_ENDPOINTS = [
    "vte_strictly_venous_sae",
    "pneumonitis_ild_excl_ards_sae",
]


def ot_graphql(query: str, variables: dict[str, Any]) -> dict[str, Any]:
    LOCAL_CACHE_DIR.mkdir(parents=True, exist_ok=True)
    key_raw = json.dumps({"q": query.strip(), "v": variables}, sort_keys=True)
    cache_path = LOCAL_CACHE_DIR / f"ot_tgt_{hashlib.sha256(key_raw.encode('utf-8')).hexdigest()[:20]}.json"
    if cache_path.exists():
        return json.loads(cache_path.read_text(encoding="utf-8"))

    payload = json.dumps({"query": query, "variables": variables}).encode("utf-8")
    last_err: Exception | None = None
    for attempt in range(4):
        try:
            req = urllib.request.Request(
                OT_GRAPHQL_URL,
                data=payload,
                headers={"Content-Type": "application/json", "Accept": "application/json", "User-Agent": USER_AGENT},
            )
            with urllib.request.urlopen(req, timeout=30) as resp:
                body = json.loads(resp.read().decode("utf-8"))
            if body.get("errors"):
                raise RuntimeError(f"Open Targets GraphQL error: {body['errors']}")
            data = body["data"]
            cache_path.write_text(json.dumps(data), encoding="utf-8")
            time.sleep(0.12)
            return data
        except Exception as exc:
            last_err = exc
            time.sleep(0.8 * (attempt + 1))
    raise RuntimeError(f"Open Targets target query failed: {last_err}")


def bh_fdr(pvals: list[float]) -> list[float]:
    arr = np.asarray(pvals, dtype=float)
    out = np.full_like(arr, np.nan)
    idx = np.where(~np.isnan(arr))[0]
    m = len(idx)
    if m == 0:
        return out.tolist()
    sub = arr[idx]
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
    out[idx] = inv
    return out.tolist()


def fisher_rate_p(e1: int, n1: int, e2: int, n2: int) -> float:
    if n1 <= 0 or n2 <= 0:
        return np.nan
    table = [[e1, max(0, n1 - e1)], [e2, max(0, n2 - e2)]]
    _, p = stats.fisher_exact(table, alternative="two-sided")
    return float(p)


def build_setting_interactions() -> pd.DataFrame:
    meta_sum = pd.read_csv(ROOT / "ctgov_parp_meta_summary.csv")
    idx_map = {(r.stratum_id, r.endpoint): r for r in meta_sum.itertuples(index=False)}

    contrasts = [
        (
            "regimen_arpi_vs_monotherapy",
            "PARP + ARPI Prostate Combo vs PARP Monotherapy (Placebo/Backbone)",
            "regimen_parp_plus_arpi",
            "regimen_parp_monotherapy_placebo",
            "q_between_arpi_vs_mono",
            "p_between_arpi_vs_mono",
        ),
        (
            "tumor_ovarian_vs_nonovarian",
            "Platinum-Pretreated Ovarian vs Non-Ovarian (Placebo/Backbone)",
            "tumor_ovarian_placebo",
            "tumor_non_ovarian_placebo",
            "q_between_ovarian_vs_nonovarian",
            "p_between_ovarian_vs_nonovarian",
        ),
        (
            "comparator_placebo_vs_active",
            "Placebo/ARPI-Backbone vs Active Chemo/NHA",
            "overall_placebo_or_arpi_backbone",
            "overall_active_chemo_or_nha",
            "q_between_placebo_vs_active",
            "p_between_placebo_vs_active",
        ),
    ]

    rows: list[dict[str, Any]] = []
    for cid, clabel, s_a, s_b, q_col, p_col in contrasts:
        for ep in FOCAL_ENDPOINTS + SENSITIVITY_ENDPOINTS:
            ra = idx_map[(s_a, ep)]
            rb = idx_map[(s_b, ep)]
            r_prim = idx_map[("overall_placebo_or_arpi_backbone", ep)]

            ard_a = round(float(ra.exp_rate_ub_pct) - float(ra.ctrl_rate_ub_pct), 3)
            ard_b = round(float(rb.exp_rate_ub_pct) - float(rb.ctrl_rate_ub_pct), 3)
            p_abs_exp = fisher_rate_p(int(ra.exp_events_ub), int(ra.exp_n), int(rb.exp_events_ub), int(rb.exp_n))
            rate_ratio_exp = (
                round(float(ra.exp_rate_ub_pct) / float(rb.exp_rate_ub_pct), 3)
                if float(rb.exp_rate_ub_pct) > 0
                else np.nan
            )

            rows.append(
                {
                    "contrast_id": cid,
                    "contrast_label": f"{clabel} (k={int(ra.k_trials)} vs k={int(rb.k_trials)})",
                    "endpoint": ep,
                    "endpoint_label": ra.endpoint_label,
                    "group_a_stratum": s_a,
                    "group_a_k": int(ra.k_trials),
                    "group_a_exp_ub": int(ra.exp_events_ub),
                    "group_a_exp_n": int(ra.exp_n),
                    "group_a_exp_rate_pct": round(float(ra.exp_rate_ub_pct), 3),
                    "group_a_ctrl_ub": int(ra.ctrl_events_ub),
                    "group_a_ctrl_n": int(ra.ctrl_n),
                    "group_a_ctrl_rate_pct": round(float(ra.ctrl_rate_ub_pct), 3),
                    "group_a_ard_pct": ard_a,
                    "group_a_peto_or": ra.peto_or_ub,
                    "group_a_peto_ci_lo": ra.peto_ci_lo_ub,
                    "group_a_peto_ci_hi": ra.peto_ci_hi_ub,
                    "group_a_peto_p": ra.peto_p_ub,
                    "group_b_stratum": s_b,
                    "group_b_k": int(rb.k_trials),
                    "group_b_exp_ub": int(rb.exp_events_ub),
                    "group_b_exp_n": int(rb.exp_n),
                    "group_b_exp_rate_pct": round(float(rb.exp_rate_ub_pct), 3),
                    "group_b_ctrl_ub": int(rb.ctrl_events_ub),
                    "group_b_ctrl_n": int(rb.ctrl_n),
                    "group_b_ctrl_rate_pct": round(float(rb.ctrl_rate_ub_pct), 3),
                    "group_b_ard_pct": ard_b,
                    "group_b_peto_or": rb.peto_or_ub,
                    "group_b_peto_ci_lo": rb.peto_ci_lo_ub,
                    "group_b_peto_ci_hi": rb.peto_ci_hi_ub,
                    "group_b_peto_p": rb.peto_p_ub,
                    "cochran_q_between": getattr(r_prim, q_col),
                    "cochran_p_between": getattr(r_prim, p_col),
                    "cochran_q_bh_between": np.nan,
                    "exp_rate_ratio_a_vs_b": rate_ratio_exp,
                    "exp_abs_rate_fisher_p": p_abs_exp,
                    "exp_abs_rate_q_bh": np.nan,
                    "retrieved_date_utc": RETRIEVED_DATE_UTC,
                }
            )

    out_df = pd.DataFrame(rows)
    for cid in out_df["contrast_id"].unique():
        m = (out_df["contrast_id"] == cid) & (out_df["endpoint"].isin(FOCAL_ENDPOINTS))
        out_df.loc[m, "cochran_q_bh_between"] = bh_fdr(out_df.loc[m, "cochran_p_between"].tolist())
        out_df.loc[m, "exp_abs_rate_q_bh"] = bh_fdr(out_df.loc[m, "exp_abs_rate_fisher_p"].tolist())
    return out_df


def build_target_safety_matrix() -> pd.DataFrame:
    # Dynamically load empirical metrics from refreshed Pillar 1 & Pillar 2 CSVs (zero hardcoded numbers)
    meta_sum = pd.read_csv(ROOT / "ctgov_parp_meta_summary.csv")
    ev_df = pd.read_csv(ROOT / "ctgov_parp_sae_events.csv")
    llr_df = pd.read_csv(ROOT / "opentargets_parp_faers_llr.csv")

    r_anem = meta_sum[(meta_sum["stratum_id"] == "overall_placebo_or_arpi_backbone") & (meta_sum["endpoint"] == "anemia_sae")].iloc[0]
    r_t2_anem = ev_df[(ev_df["trial_name"] == "TALAPRO-2") & (ev_df["endpoint"] == "anemia_sae")].iloc[0]
    r_ruc_ren = meta_sum[(meta_sum["stratum_id"] == "drug_Rucaparib_placebo_backbone") & (meta_sum["endpoint"] == "renal_aki_creatinine_sae")].iloc[0]
    r_ruc_cr = llr_df[(llr_df["chembl_id"] == "CHEMBL1173055") & (llr_df["meddra_pt"].str.lower() == "blood creatinine increased")].iloc[0]
    dyn_metrics = {
        "anem_peto_or": float(r_anem["peto_or_ub"]),
        "anem_mh_or": float(r_anem["mh_or_ub"]),
        "t2_anem_pct": float(r_t2_anem["exp_rate_ub_pct"]),
        "ruc_creat_llr": float(r_ruc_cr["log_lr"]),
        "ruc_ren_or": float(r_ruc_ren["peto_or_ub"]),
    }

    rows: list[dict[str, Any]] = []
    relevant_kw = (
        "erythro", "anem", "hema", "blood", "platelet", "marrow", "leuk",
        "hypertens", "heart", "cardiac", "noradren", "adren", "tachy",
        "renal", "kidney", "creatin", "urea", "lung", "pulm", "hepat", "liver", "alanine", "bone",
    )

    for spec in TARGET_SPECS:
        t = ot_graphql(TARGET_QUERY, {"id": spec["ensembl_id"]})["target"]
        if not t:
            raise RuntimeError(f"Open Targets target {spec['ensembl_id']} ({spec['symbol']}) not found")

        gcs = t.get("geneticConstraint") or []
        lof = [c for c in gcs if c.get("constraintType") == "lof"]
        loeuf = round(float(lof[0]["oeUpper"]), 3) if (lof and lof[0].get("oeUpper") is not None) else np.nan
        lof_oe = round(float(lof[0]["oe"]), 3) if (lof and lof[0].get("oe") is not None) else np.nan

        sls = t.get("safetyLiabilities") or []
        sl_sources = sorted(set((s.get("datasource") or "") for s in sls if s.get("datasource")))
        sl_events = sorted(set((s.get("event") or "") for s in sls if s.get("event")))
        sl_cv_renal = [
            e for e in sl_events
            if any(k in e.lower() for k in ("hypertens", "heart", "cardiac", "tachy", "arrhythm", "nephro", "renal", "hepat", "convuls", "blood pressure", "vaso"))
        ]

        mps_raw = t.get("mousePhenotypes") or []
        orth_filter = spec.get("mouse_ortholog_filter")
        if orth_filter:
            mps = [p for p in mps_raw if (p.get("targetInModel") or "").lower() == orth_filter.lower()]
            paralog_note = f"Ortholog-filtered to {orth_filter} ({len(mps)} of {len(mps_raw)} shared Slc47a1/Slc47a2 Open Targets pool)"
        else:
            mps = mps_raw
            paralog_note = ""

        mp_labels = sorted(set((p.get("modelPhenotypeLabel") or "") for p in mps if p.get("modelPhenotypeLabel")))
        mp_relevant = [lbl for lbl in mp_labels if any(k in lbl.lower() for k in relevant_kw)]
        mp_classes: dict[str, int] = {}
        for p in mps:
            for c in (p.get("modelPhenotypeClasses") or []):
                lbl = c.get("label") or ""
                if lbl:
                    mp_classes[lbl] = mp_classes.get(lbl, 0) + 1
        top_mp_classes = "; ".join(f"{k} ({v})" for k, v in sorted(mp_classes.items(), key=lambda x: -x[1])[:3])

        tracts = t.get("tractability") or []
        sm_approved = any(tr.get("modality") == "SM" and tr.get("label") == "Approved Drug" and tr.get("value") for tr in tracts)
        sm_pocket = any(tr.get("modality") == "SM" and tr.get("label") in ("High-Quality Ligand", "High-Quality Pocket", "Druggable Family") and tr.get("value") for tr in tracts)

        rows.append(
            {
                "gene_symbol": t["approvedSymbol"],
                "ensembl_id": t["id"],
                "approved_name": t["approvedName"],
                "pharmacologic_role": spec["pharmacologic_role"],
                "affected_drugs": spec["affected_drugs"],
                "gnomad_lof_oe": lof_oe,
                "gnomad_loeuf": loeuf,
                "n_human_safety_liabilities": len(sls),
                "n_unique_liability_events": len(sl_events),
                "safety_liability_sources": "; ".join(sl_sources),
                "key_human_safety_events": "; ".join((sl_cv_renal if sl_cv_renal else sl_events)[:6]),
                "n_mouse_phenotypes": len(mps),
                "n_mouse_phenotypes_raw_ot": len(mps_raw),
                "mouse_paralog_pool_note": paralog_note,
                "top_mouse_phenotype_classes": top_mp_classes,
                "relevant_mouse_knockout_phenotypes": "; ".join(mp_relevant[:6]),
                "sm_approved_drug": sm_approved,
                "sm_druggable_pocket": sm_pocket,
                "clinical_phenotype_link": spec["clinical_phenotype_link"].format(**dyn_metrics),
                "retrieved_date_utc": RETRIEVED_DATE_UTC,
            }
        )

    return pd.DataFrame(rows)


def main() -> None:
    inter_df = build_setting_interactions()
    tgt_df = build_target_safety_matrix()

    inter_path = ROOT / "parp_setting_interactions.csv"
    tgt_path = ROOT / "parp_target_safety_matrix.csv"
    inter_df.to_csv(inter_path, index=False)
    tgt_df.to_csv(tgt_path, index=False)

    print(f"[PILLAR 3 COMPLETE] {len(inter_df)} setting-interaction contrasts + {len(tgt_df)} Open Targets mechanistic loci")
    print("\n--- Key Setting & Regimen Interactions (Relative Q_between + Absolute Incidence Contrast) ---")
    for r in inter_df.itertuples(index=False):
        if (not np.isnan(r.cochran_p_between) and r.cochran_p_between < 0.05) or (not np.isnan(r.exp_abs_rate_fisher_p) and r.exp_abs_rate_fisher_p < 0.01):
            print(
                f"  {r.contrast_id:30s} | {r.endpoint:32s} | "
                f"A: {r.group_a_exp_rate_pct:5.2f}% (ARD {r.group_a_ard_pct:+5.2f}pp, OR {r.group_a_peto_or}) vs "
                f"B: {r.group_b_exp_rate_pct:5.2f}% (ARD {r.group_b_ard_pct:+5.2f}pp, OR {r.group_b_peto_or}) | "
                f"p_Q={r.cochran_p_between:.3g} | p_abs={r.exp_abs_rate_fisher_p:.3g}"
            )

    print("\n--- Open Targets Mechanistic Target-Safety Matrix ---")
    for r in tgt_df.itertuples(index=False):
        print(
            f"  {r.gene_symbol:8s} | LOEUF={r.gnomad_loeuf} | HumLiab={r.n_human_safety_liabilities:2d} | "
            f"MouseMP={r.n_mouse_phenotypes:2d} | KeyMP={r.relevant_mouse_knockout_phenotypes[:90]}"
        )


if __name__ == "__main__":
    main()
