#!/usr/bin/env python3
"""Pillar 2: Open Targets Official FDA FAERS Log-Likelihood Ratio (LLR) Surveillance & Entity-Resolution Audit.

Queries the live, unlimited Open Targets Platform GraphQL API v4 (zero OpenFDA API calls)
across all four FDA-approved PARP inhibitors and six oncology reference comparators:

  Primary Uncontaminated PARP Inhibitor Cohorts:
    - Olaparib (CHEMBL521686)
    - Niraparib (CHEMBL1094636)
    - Rucaparib (CHEMBL1173055)
    - Talazoparib Tosylate [Talzenna approved salt] (CHEMBL3137318)

  Entity-Resolution Audit Pair:
    - Talazoparib [Parent] (CHEMBL3137320) -- audited for live ChEMBL/AACT synonym
      contamination injecting BICALUTAMIDE / casodex / ici176,334-1 FAERS reports
    - Bicalutamide (CHEMBL409) -- contamination donor comparator

  Oncology Indication & Backbone Comparators:
    - Enzalutamide (CHEMBL1082407) -- prostate ARPI backbone
    - Abiraterone (CHEMBL254328) -- prostate ARPI backbone
    - Carboplatin (CHEMBL1351) -- platinum cytotoxic comparator
    - Paclitaxel (CHEMBL428647) -- taxane cytotoxic comparator
    - Bevacizumab (CHEMBL1201583) -- ovarian anti-angiogenic comparator

For each entity:
  1. Exhaustively paginates all significant Open Targets FDA FAERS LLR adverseEvents rows.
  2. Normalizes signal intensity by each drug's Monte Carlo significance threshold:
     llr_excess_ratio = logLR / criticalValue.
  3. Systematically classifies every preferred term into disease-progression/tumor-marker
     confounding, actionable organ-system toxicity domains (with non-specific decreased-creatinine /
     urinary-lab findings separated from Renal / Urinary / Creatinine toxicity), constitutional/GI,
     or process/rare signals.
  4. Audits upstream synonym/tradeName provenance and quantifies term-by-term case-count
     overlap between CHEMBL3137320 (Talazoparib parent) and CHEMBL409 (Bicalutamide).
"""

from __future__ import annotations

import hashlib
import json
import time
import urllib.error
import urllib.request
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

try:
    import bio_api_cache as _BIO_API_CACHE  # type: ignore
except ImportError:
    _BIO_API_CACHE = None

ROOT = Path(__file__).resolve().parent
LOCAL_CACHE_DIR = ROOT / ".cache" / "opentargets"
OT_GRAPHQL_URL = "https://api.platform.opentargets.org/api/v4/graphql"
USER_AGENT = "jmbailey-bio-open-science/1.0"
RETRIEVED_DATE_UTC = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")

DRUG_SPECS: list[dict[str, str]] = [
    {"drug_label": "Olaparib", "chembl_id": "CHEMBL521686", "cohort_role": "parp_primary", "drug_class": "PARP Inhibitor"},
    {"drug_label": "Niraparib", "chembl_id": "CHEMBL1094636", "cohort_role": "parp_primary", "drug_class": "PARP Inhibitor"},
    {"drug_label": "Rucaparib", "chembl_id": "CHEMBL1173055", "cohort_role": "parp_primary", "drug_class": "PARP Inhibitor"},
    {"drug_label": "Talazoparib (Tosylate)", "chembl_id": "CHEMBL3137318", "cohort_role": "parp_primary", "drug_class": "PARP Inhibitor"},
    {"drug_label": "Talazoparib (Parent*)", "chembl_id": "CHEMBL3137320", "cohort_role": "contamination_audit", "drug_class": "PARP Parent (Audit)"},
    {"drug_label": "Bicalutamide", "chembl_id": "CHEMBL409", "cohort_role": "comparator_prostate", "drug_class": "Antiandrogen Comparator"},
    {"drug_label": "Enzalutamide", "chembl_id": "CHEMBL1082407", "cohort_role": "comparator_prostate", "drug_class": "ARPI Comparator"},
    {"drug_label": "Abiraterone", "chembl_id": "CHEMBL254328", "cohort_role": "comparator_prostate", "drug_class": "ARPI Comparator"},
    {"drug_label": "Carboplatin", "chembl_id": "CHEMBL1351", "cohort_role": "comparator_chemo", "drug_class": "Platinum Comparator"},
    {"drug_label": "Paclitaxel", "chembl_id": "CHEMBL428647", "cohort_role": "comparator_chemo", "drug_class": "Taxane Comparator"},
    {"drug_label": "Bevacizumab", "chembl_id": "CHEMBL1201583", "cohort_role": "comparator_vegf", "drug_class": "Anti-VEGF Comparator"},
]

DRUG_META_QUERY = """
query($id: String!) {
  drug(chemblId: $id) {
    id
    name
    maximumClinicalStage
    tradeNames { label source }
    synonyms { label source }
    drugWarnings { warningType description toxicityClass country year }
    mechanismsOfAction {
      rows {
        mechanismOfAction
        actionType
        targets { id approvedSymbol }
      }
    }
  }
}
"""

DRUG_FAERS_PAGE_QUERY = """
query($id: String!, $idx: Int!, $size: Int!) {
  drug(chemblId: $id) {
    id
    name
    adverseEvents(page: {index: $idx, size: $size}) {
      count
      criticalValue
      rows {
        name
        count
        logLR
        meddraCode
      }
    }
  }
}
"""


def ot_graphql(query: str, variables: dict[str, Any]) -> dict[str, Any]:
    """Execute Open Targets v4 GraphQL query with disk cache and strict error handling."""
    LOCAL_CACHE_DIR.mkdir(parents=True, exist_ok=True)
    key_raw = json.dumps({"q": query.strip(), "v": variables}, sort_keys=True)
    cache_path = LOCAL_CACHE_DIR / f"ot_{hashlib.sha256(key_raw.encode('utf-8')).hexdigest()[:20]}.json"
    if cache_path.exists():
        return json.loads(cache_path.read_text(encoding="utf-8"))

    payload = json.dumps({"query": query, "variables": variables}).encode("utf-8")
    last_err: Exception | None = None
    for attempt in range(4):
        try:
            req = urllib.request.Request(
                OT_GRAPHQL_URL,
                data=payload,
                headers={
                    "Content-Type": "application/json",
                    "Accept": "application/json",
                    "User-Agent": USER_AGENT,
                },
            )
            with urllib.request.urlopen(req, timeout=30) as resp:
                body = json.loads(resp.read().decode("utf-8"))
            if body.get("errors"):
                err_msg = json.dumps(body["errors"])
                if "NOT_FOUND" in err_msg.upper():
                    return {"drug": None, "_status": "NOT_FOUND"}
                raise RuntimeError(f"Open Targets GraphQL error: {err_msg}")
            data = body.get("data")
            if data is None:
                raise RuntimeError("Open Targets GraphQL returned null data payload")
            cache_path.write_text(json.dumps(data), encoding="utf-8")
            time.sleep(0.12)
            return data
        except urllib.error.HTTPError as exc:
            err_text = exc.read().decode("utf-8", errors="replace")
            if exc.code == 404 or "NOT_FOUND" in err_text.upper():
                return {"drug": None, "_status": "NOT_FOUND"}
            last_err = RuntimeError(f"Open Targets HTTP {exc.code}: {err_text[:300]}")
            if exc.code in (429, 500, 502, 503, 504):
                time.sleep(0.8 * (attempt + 1))
                continue
            raise last_err
        except Exception as exc:
            last_err = exc
            time.sleep(0.8 * (attempt + 1))
    raise RuntimeError(f"Open Targets GraphQL query failed after retries: {last_err}")


def classify_pt(pt_raw: str) -> tuple[str, str]:
    """Deterministically classify an Open Targets FDA FAERS MedDRA PT into (signal_category, clinical_domain)."""
    pt = pt_raw.strip().lower()

    progression_exact = {
        "malignant neoplasm progression",
        "disease progression",
        "neoplasm progression",
        "recurrent cancer",
        "ovarian cancer",
        "ovarian cancer recurrent",
        "ovarian cancer metastatic",
        "prostate cancer",
        "prostate cancer recurrent",
        "prostate cancer metastatic",
        "hormone-refractory prostate cancer",
        "breast cancer male",
        "carbohydrate antigen 125 increased",
        "carbohydrate antigen 15-3 increased",
        "prostatic specific antigen increased",
        "tumour marker increased",
        "tumor marker increased",
        "ascites",
        "intestinal obstruction",
        "small intestinal obstruction",
        "ileus",
        "eastern cooperative oncology group performance status",
        "eastern cooperative oncology group performance status worsened",
        "performance status decreased",
        "condition aggravated",
        "therapy partial responder",
        "anti-androgen withdrawal syndrome",
    }
    if pt in progression_exact or pt.startswith("metastases to "):
        return ("indication_or_progression_confounding", "Disease Progression / Tumor Marker")

    if pt in {"myelodysplastic syndrome", "acute myeloid leukaemia", "acute myeloid leukemia"}:
        return ("organ_toxicity", "MDS / AML")

    if pt in {"anaemia", "anemia", "haemoglobin decreased", "hemoglobin decreased", "red blood cell count decreased", "haematocrit decreased"}:
        return ("organ_toxicity", "Anemia / Erythropoiesis")

    if pt in {"thrombocytopenia", "platelet count decreased", "petechiae"}:
        return ("organ_toxicity", "Thrombocytopenia / Platelets")

    if pt in {
        "neutropenia",
        "febrile neutropenia",
        "neutrophil count decreased",
        "pancytopenia",
        "myelosuppression",
        "bone marrow failure",
        "haematotoxicity",
        "white blood cell count decreased",
        "leukopenia",
        "neutropenic sepsis",
        "blood count abnormal",
        "cytopenia",
    }:
        return ("organ_toxicity", "Neutropenia / Marrow Suppression")

    if pt in {"interstitial lung disease", "pneumonitis"}:
        return ("organ_toxicity", "ILD / Pneumonitis")

    if pt in {"hypertension", "blood pressure increased", "heart rate increased", "insomnia"}:
        return ("organ_toxicity", "Hypertension / Sympathomimetic CV")

    if pt in {
        "torsade de pointes",
        "electrocardiogram qt prolonged",
        "ventricular arrhythmia",
        "cardiac failure",
        "cerebral infarction",
    }:
        return ("organ_toxicity", "QT / Arrhythmia / Cardiac")

    if pt in {
        "hepatic function abnormal",
        "liver function test increased",
        "hepatic enzyme increased",
        "alanine aminotransferase increased",
        "aspartate aminotransferase increased",
        "drug-induced liver injury",
        "hepatotoxicity",
    }:
        return ("organ_toxicity", "Hepatotoxicity / Transaminases")

    if pt in {
        "blood creatinine increased",
        "renal impairment",
        "renal function test abnormal",
        "proteinuria",
        "acute kidney injury",
        "haematuria",
    }:
        return ("organ_toxicity", "Renal / Urinary / Creatinine")

    if pt in {
        "blood creatinine decreased",
        "lactate dehydrogenase urine increased",
        "urine uric acid decreased",
    }:
        return ("nonspecific_lab", "Nonspecific Lab Finding")

    if pt in {
        "photosensitivity reaction",
        "sunburn",
        "pruritus",
        "dry skin",
        "palmar-plantar erythrodysaesthesia syndrome",
        "flushing",
    }:
        return ("organ_toxicity", "Dermatologic / Photosensitivity")

    if pt in {
        "neuropathy peripheral",
        "peripheral sensory neuropathy",
        "gastrointestinal perforation",
        "intestinal perforation",
        "endophthalmitis",
        "epistaxis",
        "hypokalaemia",
        "blood magnesium decreased",
    }:
        return ("organ_toxicity", "Other Organ / Comparator Toxicity")

    if pt in {
        "fatigue",
        "asthenia",
        "nausea",
        "vomiting",
        "retching",
        "constipation",
        "diarrhoea",
        "decreased appetite",
        "hypophagia",
        "early satiety",
        "dysgeusia",
        "taste disorder",
        "abdominal pain",
        "abdominal pain upper",
        "abdominal discomfort",
        "abdominal distension",
        "dyspepsia",
        "flatulence",
        "dry mouth",
        "dehydration",
        "malaise",
        "weight decreased",
        "dizziness",
        "headache",
        "mucosal inflammation",
        "stomatitis",
        "dysphagia",
        "back pain",
        "emotional distress",
        "feeling abnormal",
    }:
        return ("constitutional_gi_symptomatic", "GI / Dysgeusia / Constitutional")

    if pt in {"hot flush", "gynaecomastia", "dementia alzheimer's type"}:
        return ("adt_or_comorbidity_confounding", "ADT Endocrine / Elderly Comorbidity")

    if pt in {
        "drug name confusion",
        "product dose omission issue",
        "drug intolerance",
        "drug interaction",
        "drug hypersensitivity",
        "injection site pain",
        "hospitalisation",
        "laboratory test abnormal",
        "suspected transmission of an infectious agent via product",
    }:
        return ("process_or_nonspecific", "Process / Nonspecific / Hypersensitivity")

    return ("other_rare", "Other Rare Signal")


def fetch_all_faers_rows(chembl_id: str) -> tuple[float, int, list[dict[str, Any]]]:
    """Paginate through all Open Targets FDA FAERS adverseEvents rows."""
    page_size = 100
    idx = 0
    rows: list[dict[str, Any]] = []
    crit = np.nan
    total_count = 0

    while True:
        data = ot_graphql(DRUG_FAERS_PAGE_QUERY, {"id": chembl_id, "idx": idx, "size": page_size})
        drug = data.get("drug")
        if drug is None:
            # Explicit NOT_FOUND handling -> 0 rows
            return (np.nan, 0, [])
        ae = drug.get("adverseEvents") or {}
        if idx == 0:
            total_count = int(ae.get("count") or 0)
            crit = float(ae.get("criticalValue") or np.nan)
        batch = ae.get("rows") or []
        if not batch:
            break
        rows.extend(batch)
        if len(rows) >= total_count or len(batch) < page_size:
            break
        idx += 1
    return (crit, total_count, rows)


def main() -> None:
    all_rows: list[dict[str, Any]] = []
    meta_audit: dict[str, dict[str, Any]] = {}

    for spec in DRUG_SPECS:
        cid = spec["chembl_id"]
        meta_data = ot_graphql(DRUG_META_QUERY, {"id": cid})
        drug_meta = meta_data.get("drug")
        if drug_meta is None:
            raise RuntimeError(f"Expected Open Targets drug entity {cid} ({spec['drug_label']}) not found")

        syns = drug_meta.get("synonyms") or []
        trades = drug_meta.get("tradeNames") or []
        warns = drug_meta.get("drugWarnings") or []
        moas = (drug_meta.get("mechanismsOfAction") or {}).get("rows") or []

        # Flag explicit cross-drug synonym contamination (BICALUTAMIDE/casodex on non-bicalutamide entity CHEMBL3137320)
        syn_labels_lower = {s["label"].strip().lower() for s in syns}
        has_bicalutamide_contamination = (cid != "CHEMBL409") and bool(
            syn_labels_lower & {"bicalutamide", "casodex", "ici176,334-1"}
        )

        crit, total_cnt, ae_rows = fetch_all_faers_rows(cid)
        meta_audit[cid] = {
            "drug_label": spec["drug_label"],
            "ot_name": drug_meta["name"],
            "cohort_role": spec["cohort_role"],
            "drug_class": spec["drug_class"],
            "critical_value": crit,
            "total_sig_terms": total_cnt,
            "n_warnings": len(warns),
            "warning_types": "; ".join(sorted(set(f"{w.get('warningType')}:{w.get('toxicityClass')}" for w in warns))),
            "moa_summary": "; ".join(
                f"{m.get('mechanismOfAction')} ({','.join(t['approvedSymbol'] for t in (m.get('targets') or []))})"
                for m in moas
            ),
            "synonym_count": len(syns),
            "bicalutamide_synonym_contamination": has_bicalutamide_contamination,
            "contaminating_synonyms": "; ".join(
                f"{s['label']} [{s['source']}]"
                for s in syns
                if has_bicalutamide_contamination
                and s["label"].strip().lower()
                in {"bicalutamide", "casodex", "ici176,334-1", "anti-androgen", "antiandrogen", "oral antiandrogen"}
            ),
        }

        for rank_i, r in enumerate(ae_rows, start=1):
            cat, dom = classify_pt(r["name"])
            llr = float(r["logLR"])
            ratio = llr / crit if (crit and not np.isnan(crit) and crit > 0) else np.nan
            all_rows.append(
                {
                    "drug_label": spec["drug_label"],
                    "chembl_id": cid,
                    "ot_drug_name": drug_meta["name"],
                    "cohort_role": spec["cohort_role"],
                    "drug_class": spec["drug_class"],
                    "rank_within_drug": rank_i,
                    "meddra_pt": r["name"],
                    "meddra_code": r.get("meddraCode") or "",
                    "report_count": int(r["count"]),
                    "log_lr": round(llr, 4),
                    "critical_value": round(crit, 4) if not np.isnan(crit) else np.nan,
                    "llr_excess_ratio": round(ratio, 4) if not np.isnan(ratio) else np.nan,
                    "signal_category": cat,
                    "clinical_domain": dom,
                    "bicalutamide_synonym_contamination": has_bicalutamide_contamination,
                    "retrieved_date_utc": RETRIEVED_DATE_UTC,
                }
            )

    llr_df = pd.DataFrame(all_rows)

    # Cross-check exact term/count overlap between CHEMBL3137320 (Talazoparib Parent*) and CHEMBL409 (Bicalutamide)
    bic_map = (
        llr_df[llr_df["chembl_id"] == "CHEMBL409"]
        .set_index("meddra_pt")[["report_count", "log_lr"]]
        .to_dict("index")
    )
    llr_df["bicalutamide_matched_count"] = llr_df["meddra_pt"].map(
        lambda pt: bic_map[pt]["report_count"] if pt in bic_map else 0
    )
    llr_df["bicalutamide_overlap_pct"] = np.where(
        (llr_df["chembl_id"] == "CHEMBL3137320") & (llr_df["report_count"] > 0),
        np.round(100.0 * np.minimum(llr_df["report_count"], llr_df["bicalutamide_matched_count"]) / llr_df["report_count"], 1),
        np.nan,
    )

    # Build drug x clinical_domain summary table + drug-level confounding summary
    dom_rows: list[dict[str, Any]] = []
    for spec in DRUG_SPECS:
        cid = spec["chembl_id"]
        sub = llr_df[llr_df["chembl_id"] == cid]
        total_rows = len(sub)
        total_llr = float(sub["log_lr"].sum())
        prog_sub = sub[sub["signal_category"].isin(["indication_or_progression_confounding", "adt_or_comorbidity_confounding"])]
        tox_sub = sub[sub["signal_category"] == "organ_toxicity"]
        meta = meta_audit[cid]

        # Overall drug summary row
        dom_rows.append(
            {
                "drug_label": spec["drug_label"],
                "chembl_id": cid,
                "cohort_role": spec["cohort_role"],
                "drug_class": spec["drug_class"],
                "clinical_domain": "ALL_SIGNIFICANT_TERMS",
                "signal_category": "summary",
                "n_terms": total_rows,
                "sum_report_counts": int(sub["report_count"].sum()),
                "max_log_lr": round(float(sub["log_lr"].max()), 3) if total_rows else 0.0,
                "sum_log_lr": round(total_llr, 3),
                "max_llr_excess_ratio": round(float(sub["llr_excess_ratio"].max()), 3) if total_rows else 0.0,
                "critical_value": round(float(meta["critical_value"]), 3),
                "pct_terms_indication_or_adt_confounded": round(100.0 * len(prog_sub) / total_rows, 1) if total_rows else 0.0,
                "pct_llr_indication_or_adt_confounded": round(100.0 * float(prog_sub["log_lr"].sum()) / total_llr, 1) if total_llr > 0 else 0.0,
                "n_organ_toxicity_terms": len(tox_sub),
                "pct_llr_organ_toxicity": round(100.0 * float(tox_sub["log_lr"].sum()) / total_llr, 1) if total_llr > 0 else 0.0,
                "bicalutamide_synonym_contamination": meta["bicalutamide_synonym_contamination"],
                "contaminating_synonyms": meta["contaminating_synonyms"],
                "top_terms": "; ".join(f"{r.meddra_pt} (n={r.report_count}, {r.llr_excess_ratio:.1f}x)" for r in sub.head(3).itertuples(index=False)),
                "retrieved_date_utc": RETRIEVED_DATE_UTC,
            }
        )

        # Per-domain rows
        for (dom, cat), grp in sub.groupby(["clinical_domain", "signal_category"], sort=True):
            dom_rows.append(
                {
                    "drug_label": spec["drug_label"],
                    "chembl_id": cid,
                    "cohort_role": spec["cohort_role"],
                    "drug_class": spec["drug_class"],
                    "clinical_domain": dom,
                    "signal_category": cat,
                    "n_terms": len(grp),
                    "sum_report_counts": int(grp["report_count"].sum()),
                    "max_log_lr": round(float(grp["log_lr"].max()), 3),
                    "sum_log_lr": round(float(grp["log_lr"].sum()), 3),
                    "max_llr_excess_ratio": round(float(grp["llr_excess_ratio"].max()), 3),
                    "critical_value": round(float(meta["critical_value"]), 3),
                    "pct_terms_indication_or_adt_confounded": np.nan,
                    "pct_llr_indication_or_adt_confounded": np.nan,
                    "n_organ_toxicity_terms": len(grp) if cat == "organ_toxicity" else 0,
                    "pct_llr_organ_toxicity": round(100.0 * float(grp["log_lr"].sum()) / total_llr, 1) if total_llr > 0 else 0.0,
                    "bicalutamide_synonym_contamination": meta["bicalutamide_synonym_contamination"],
                    "contaminating_synonyms": meta["contaminating_synonyms"],
                    "top_terms": "; ".join(
                        f"{r.meddra_pt} (n={r.report_count}, LLR={r.log_lr:.1f}, {r.llr_excess_ratio:.1f}x)"
                        for r in grp.sort_values("log_lr", ascending=False).head(4).itertuples(index=False)
                    ),
                    "retrieved_date_utc": RETRIEVED_DATE_UTC,
                }
            )

    dom_df = pd.DataFrame(dom_rows)

    llr_path = ROOT / "opentargets_parp_faers_llr.csv"
    dom_path = ROOT / "opentargets_parp_domain_summary.csv"
    llr_df.to_csv(llr_path, index=False)
    dom_df.to_csv(dom_path, index=False)

    print(f"[PILLAR 2 COMPLETE] {len(llr_df)} significant Open Targets FDA FAERS LLR rows across {len(DRUG_SPECS)} entities")
    print("\n--- Drug-Level Confounding & Contamination Audit ---")
    sum_only = dom_df[dom_df["clinical_domain"] == "ALL_SIGNIFICANT_TERMS"]
    for r in sum_only.itertuples(index=False):
        print(
            f"  {r.drug_label:24s} ({r.chembl_id:13s}) | n={r.n_terms:2d} (crit={r.critical_value:6.2f}) | "
            f"Conf={r.pct_terms_indication_or_adt_confounded:5.1f}% terms / {r.pct_llr_indication_or_adt_confounded:5.1f}% LLR | "
            f"OrgTox={r.n_organ_toxicity_terms:2d} terms ({r.pct_llr_organ_toxicity:5.1f}% LLR) | "
            f"Contam={r.bicalutamide_synonym_contamination}"
        )

    tal_p = llr_df[llr_df["chembl_id"] == "CHEMBL3137320"]
    matched_bic = tal_p[tal_p["bicalutamide_matched_count"] > 0]
    exact_100 = tal_p[tal_p["bicalutamide_overlap_pct"] == 100.0]
    print(f"\n--- Entity-Resolution Contamination Audit: CHEMBL3137320 vs CHEMBL409 (Bicalutamide) ---")
    print(f"  CHEMBL3137320 significant terms: {len(tal_p)} | Matched to CHEMBL409: {len(matched_bic)} | Exact 100% count identity: {len(exact_100)}")
    for r in matched_bic.itertuples(index=False):
        print(f"    {r.meddra_pt:38s} | TalParent n={r.report_count:3d} vs Bic n={r.bicalutamide_matched_count:3d} ({r.bicalutamide_overlap_pct:5.1f}%) | LLR={r.log_lr:6.2f}")


if __name__ == "__main__":
    main()
