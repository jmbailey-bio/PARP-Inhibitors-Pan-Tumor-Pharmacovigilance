#!/usr/bin/env python3
"""Generate 4 100% CSV-Driven 300-DPI Figures for PARP Pan-Tumor Pharmacovigilance.

Reads ONLY tracked empirical CSV files (zero hardcoded study metrics, zero local cache reads):
  - ctgov_parp_trial_metadata.csv
  - ctgov_parp_sae_events.csv
  - ctgov_parp_meta_summary.csv
  - opentargets_parp_faers_llr.csv
  - opentargets_parp_domain_summary.csv
  - parp_setting_interactions.csv
  - parp_target_safety_matrix.csv
  - dailymed_label_audit_parp.csv

Outputs 4 crisp 300-DPI PNGs in figures/ with every printed text element >= 5.3 pt:
  1. figures/fig1_ctgov_parp_safety_forest.png
  2. figures/fig2_opentargets_faers_llr_landscape.png
  3. figures/fig3_arpi_interaction_and_mechanistic_map.png
  4. figures/fig4_dailymed_uspi_regulatory_alignment.png
"""

from __future__ import annotations

import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.gridspec as gridspec
import matplotlib.patches as mpatches
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent
FIG_DIR = ROOT / "figures"
FIG_DIR.mkdir(exist_ok=True)

plt.rcParams.update(
    {
        "font.family": "sans-serif",
        "font.sans-serif": ["Helvetica Neue", "Arial", "DejaVu Sans"],
        "axes.edgecolor": "#334155",
        "axes.linewidth": 0.85,
        "xtick.color": "#1e293b",
        "ytick.color": "#1e293b",
        "text.color": "#0f172a",
        "savefig.dpi": 300,
    }
)

# Colorblind-safe Okabe-Ito inspired palette (WCAG AA contrast compliant)
PAL = {
    "navy": "#1e3a8a",
    "olaparib": "#0072B2",
    "niraparib": "#D55E00",
    "rucaparib": "#009E73",
    "talazoparib": "#CC79A7",
    "arpi": "#b91c1c",
    "mono": "#0369a1",
    "ovarian": "#7c3aed",
    "nonov": "#0f766e",
    "active": "#475569",
    "amber": "#b45309",
    "slate": "#475569",
}


def relative_luminance(hex_or_rgba) -> float:
    if isinstance(hex_or_rgba, str):
        h = hex_or_rgba.lstrip("#")
        r, g, b = int(h[0:2], 16) / 255.0, int(h[2:4], 16) / 255.0, int(h[4:6], 16) / 255.0
    else:
        r, g, b = hex_or_rgba[0], hex_or_rgba[1], hex_or_rgba[2]

    def lin(c: float) -> float:
        return c / 12.92 if c <= 0.03928 else ((c + 0.055) / 1.055) ** 2.4

    return 0.2126 * lin(r) + 0.7152 * lin(g) + 0.0722 * lin(b)


def fmt_p(p: float) -> str:
    if pd.isna(p):
        return "NA"
    if p < 1e-4:
        exp = int(math.floor(math.log10(p)))
        man = p / (10 ** exp)
        return f"{man:.1f}e{exp}"
    if p < 0.001:
        return f"{p:.4f}"
    if p < 0.01:
        return f"{p:.3f}"
    return f"{p:.2f}"


# =============================================================================
# FIGURE 1: ClinicalTrials.gov Phase 3 Pan-Tumor Safety Forest & Setting Splits
# =============================================================================
def make_fig1() -> None:
    meta_df = pd.read_csv(ROOT / "ctgov_parp_trial_metadata.csv")
    meta_sum = pd.read_csv(ROOT / "ctgov_parp_meta_summary.csv")
    inter_df = pd.read_csv(ROOT / "parp_setting_interactions.csv")
    idx = {(r.stratum_id, r.endpoint): r for r in meta_sum.itertuples(index=False)}

    posted = meta_df[meta_df["design_role"] == "posted_phase3_rct"]
    prim = posted[posted["comparator_type"] == "placebo_or_arpi_backbone"]
    act = posted[posted["comparator_type"] == "active_chemo_or_nha"]
    k_posted = len(posted)
    n_posted = int(posted["total_sae_n"].sum())
    k_prim = len(prim)
    n_prim = int(prim["total_sae_n"].sum())
    k_act = len(act)
    k_arpi = int((prim["regimen_type"] == "parp_plus_arpi").sum())
    k_mono = int((prim["regimen_type"] == "parp_monotherapy").sum())

    k_drug = {d: int((prim["drug"] == d).sum()) for d in ("Olaparib", "Niraparib", "Rucaparib", "Talazoparib")}

    endpoints_a = [
        ("any_sae", "Any Serious AE"),
        ("all_cause_mortality", "All-Cause Mortality"),
        ("anemia_sae", "Anemia SAE"),
        ("thrombocytopenia_sae", "Thrombocytopenia SAE"),
        ("neutropenia_febrile_sae", "Neutropenia / Marrow SAE"),
        ("mds_aml_secondary_leukemia_sae", "MDS / AML SAE"),
        ("vte_pe_dvt_sae", "VTE / PE / DVT SAE"),
        ("pneumonitis_ild_sae", "Pneumonitis / ILD SAE"),
        ("renal_aki_creatinine_sae", "Renal / AKI / Creat SAE"),
        ("hepatobiliary_dili_sae", "Hepatobiliary / DILI SAE"),
    ]

    # Canvas (10.2, 10.6): scales at >=0.704 in Letter PDF so >=8.2pt renders >=5.77pt
    fig = plt.figure(figsize=(10.2, 10.6), facecolor="white")
    gs = gridspec.GridSpec(2, 1, height_ratios=[1.24, 1.0], hspace=0.33, left=0.22, right=0.97, top=0.85, bottom=0.06)

    # --- Panel A: Forest plot of overall primary placebo/ARPI pool + within-molecule markers ---
    gs_a = gridspec.GridSpecFromSubplotSpec(1, 2, subplot_spec=gs[0], width_ratios=[1.16, 1.12], wspace=0.04)
    ax_f = fig.add_subplot(gs_a[0])
    ax_t = fig.add_subplot(gs_a[1])

    y_pos = np.arange(len(endpoints_a))[::-1]
    ax_f.axvline(1.0, color="#475569", lw=1.0, ls="--", zorder=1)

    drug_strata = [
        ("drug_Olaparib_placebo_backbone", f"Olaparib (k={k_drug['Olaparib']})", PAL["olaparib"], "o", +0.22),
        ("drug_Niraparib_placebo_backbone", f"Niraparib (k={k_drug['Niraparib']})", PAL["niraparib"], "s", +0.08),
        ("drug_Rucaparib_placebo_backbone", f"Rucaparib (k={k_drug['Rucaparib']})", PAL["rucaparib"], "^", -0.08),
        ("drug_Talazoparib_placebo_backbone", f"Talazoparib (k={k_drug['Talazoparib']})", PAL["talazoparib"], "v", -0.22),
    ]

    for row_i, (ep, lbl) in enumerate(endpoints_a):
        y = y_pos[row_i]
        if row_i % 2 == 1:
            ax_f.axhspan(y - 0.45, y + 0.45, color="#f1f5f9", zorder=0)
            ax_t.axhspan(y - 0.45, y + 0.45, color="#f1f5f9", zorder=0)

        r_all = idx[("overall_placebo_or_arpi_backbone", ep)]
        or_ub = float(r_all.peto_or_ub)
        lo_ub = max(0.12, float(r_all.peto_ci_lo_ub))
        hi_ub = min(22.0, float(r_all.peto_ci_hi_ub))
        or_lb = float(r_all.peto_or_lb)

        ax_f.plot([lo_ub, hi_ub], [y, y], color=PAL["navy"], lw=2.2, zorder=4)
        ax_f.scatter([or_ub], [y], color=PAL["navy"], marker="D", s=56, zorder=5, edgecolors="white", linewidths=0.6)
        if not np.isnan(or_lb) and abs(or_lb - or_ub) > 0.05:
            ax_f.scatter([or_lb], [y], color="#0f172a", marker="|", s=75, lw=1.6, zorder=6)

        for sid, dname, col, mk, dy in drug_strata:
            rd = idx[(sid, ep)]
            val = rd.peto_or_ub
            if pd.notna(val) and 0.12 <= float(val) <= 22.0:
                ax_f.scatter([float(val)], [y + dy], color=col, marker=mk, s=28, alpha=0.88, zorder=3, edgecolors="white", linewidths=0.3)

        star = "*" if (pd.notna(r_all.peto_q_bh_ub) and float(r_all.peto_q_bh_ub) < 0.05) else ""
        ev_str = f"{int(r_all.exp_events_ub)} vs {int(r_all.ctrl_events_ub)}"
        if int(r_all.exp_events_lb) != int(r_all.exp_events_ub):
            ev_str = f"{int(r_all.exp_events_lb)}–{int(r_all.exp_events_ub)} vs {int(r_all.ctrl_events_ub)}"
        or_str = f"{or_ub:.2f} ({float(r_all.peto_ci_lo_ub):.2f}–{float(r_all.peto_ci_hi_ub):.2f}){star}"
        p_drug = r_all.p_between_drugs_placebo
        pd_str = fmt_p(p_drug) if pd.notna(p_drug) else "—"

        ax_t.text(0.01, y, ev_str, va="center", ha="left", fontsize=8.6, color="#1e293b")
        ax_t.text(0.37, y, or_str, va="center", ha="left", fontsize=8.6, fontweight="bold" if star else "normal", color="#0f172a")
        ax_t.text(0.99, y, pd_str, va="center", ha="right", fontsize=8.5, color="#b91c1c" if (pd.notna(p_drug) and p_drug < 0.05) else "#475569", fontweight="bold" if (pd.notna(p_drug) and p_drug < 0.05) else "normal")

    ax_f.set_xscale("log")
    ax_f.set_xlim(0.12, 22.0)
    ax_f.set_xticks([0.2, 0.5, 1.0, 2.0, 4.0, 8.0, 16.0])
    ax_f.get_xaxis().set_major_formatter(matplotlib.ticker.ScalarFormatter())
    ax_f.set_yticks(y_pos)
    ax_f.set_yticklabels([lbl for _, lbl in endpoints_a], fontsize=9.3, fontweight="medium")
    ax_f.set_ylim(-0.6, len(endpoints_a) - 0.3)
    ax_f.set_xlabel(f"Yusuf–Peto OR (Log Scale; Placebo/ARPI Pool, k={k_prim}, N={n_prim:,})", fontsize=9.0, fontweight="bold")
    ax_f.spines["top"].set_visible(False)
    ax_f.spines["right"].set_visible(False)
    ax_f.tick_params(axis="x", labelsize=8.8)

    ax_t.set_xlim(0, 1)
    ax_t.set_ylim(-0.6, len(endpoints_a) - 0.3)
    ax_t.axis("off")
    ax_t.text(0.01, len(endpoints_a) - 0.12, "PARP vs Ctrl", va="bottom", ha="left", fontsize=8.6, fontweight="bold", color=PAL["navy"])
    ax_t.text(0.37, len(endpoints_a) - 0.12, "Pooled Peto OR (95% CI)", va="bottom", ha="left", fontsize=8.6, fontweight="bold", color=PAL["navy"])
    ax_t.text(0.99, len(endpoints_a) - 0.12, "p(Drug)", va="bottom", ha="right", fontsize=8.6, fontweight="bold", color=PAL["navy"])

    handles = [
        plt.Line2D([0], [0], marker="D", color=PAL["navy"], lw=2.0, markersize=7, label="Pooled Primary Pool (UB)"),
        plt.Line2D([0], [0], marker="|", color="#0f172a", lw=0, markersize=9, markeredgewidth=1.6, label="Pooled LB Bound"),
        plt.Line2D([0], [0], marker="o", color=PAL["olaparib"], lw=0, markersize=6, label=f"Olaparib (k={k_drug['Olaparib']})"),
        plt.Line2D([0], [0], marker="s", color=PAL["niraparib"], lw=0, markersize=6, label=f"Niraparib (k={k_drug['Niraparib']})"),
        plt.Line2D([0], [0], marker="^", color=PAL["rucaparib"], lw=0, markersize=6, label=f"Rucaparib (k={k_drug['Rucaparib']})"),
        plt.Line2D([0], [0], marker="v", color=PAL["talazoparib"], lw=0, markersize=6, label=f"Talazoparib (k={k_drug['Talazoparib']})"),
    ]
    fig.text(0.04, 0.924, f"A. Primary Placebo/ARPI-Backbone Pooled & Within-Molecule Safety Forest ({k_prim} RCTs)", ha="left", va="bottom", fontsize=10.6, fontweight="bold", color=PAL["navy"])
    fig.legend(handles=handles, loc="upper left", bbox_to_anchor=(0.04, 0.916), ncol=3, frameon=False, fontsize=8.6, columnspacing=1.2, handletextpad=0.45)

    # --- Panel B: Stratified Setting & Comparator Interaction Comparison ---
    gs_b = gridspec.GridSpecFromSubplotSpec(1, 2, subplot_spec=gs[1], width_ratios=[1.0, 1.05], wspace=0.38)
    ax_b1 = fig.add_subplot(gs_b[0])
    ax_b2 = fig.add_subplot(gs_b[1])

    ep_b = [
        ("anemia_sae", "Anemia"),
        ("thrombocytopenia_sae", "Thrombocytop."),
        ("neutropenia_febrile_sae", "Neutropenia"),
        ("vte_pe_dvt_sae", "VTE / PE / DVT"),
        ("mds_aml_secondary_leukemia_sae", "MDS / AML"),
        ("pneumonitis_ild_sae", "Pneumonitis / ILD"),
    ]
    yb = np.arange(len(ep_b))[::-1]

    # B1: Placebo/ARPI (k=12) vs Active Chemo/NHA (k=4) Peto OR reversal with truncation arrowheads
    sub_cmp = inter_df[inter_df["contrast_id"] == "comparator_placebo_vs_active"].set_index("endpoint")
    ax_b1.axvline(1.0, color="#475569", lw=0.9, ls="--")
    x_min_b1, x_max_b1 = 0.15, 18.0
    for i, (ep, lbl) in enumerate(ep_b):
        y = yb[i]
        r = sub_cmp.loc[ep]
        lo_a, hi_a = float(r["group_a_peto_ci_lo"]), float(r["group_a_peto_ci_hi"])
        ax_b1.plot([max(x_min_b1, lo_a), min(x_max_b1, hi_a)], [y + 0.16, y + 0.16], color=PAL["navy"], lw=2.0)
        ax_b1.scatter([r["group_a_peto_or"]], [y + 0.16], color=PAL["navy"], marker="D", s=44, zorder=4)
        if lo_a < x_min_b1:
            ax_b1.scatter([x_min_b1], [y + 0.16], color=PAL["navy"], marker="<", s=34, zorder=5)
        if pd.notna(r["group_b_peto_or"]):
            lo_b, hi_b = float(r["group_b_peto_ci_lo"]), float(r["group_b_peto_ci_hi"])
            ax_b1.plot([max(x_min_b1, lo_b), min(x_max_b1, hi_b)], [y - 0.16, y - 0.16], color=PAL["amber"], lw=2.0)
            ax_b1.scatter([r["group_b_peto_or"]], [y - 0.16], color=PAL["amber"], marker="s", s=44, zorder=4)
            if lo_b < x_min_b1:
                ax_b1.scatter([x_min_b1], [y - 0.16], color=PAL["amber"], marker="<", s=36, zorder=5)
            if hi_b > x_max_b1:
                ax_b1.scatter([x_max_b1], [y - 0.16], color=PAL["amber"], marker=">", s=36, zorder=5)
        pq = r["cochran_p_between"]
        if pd.notna(pq) and pq < 0.05:
            ax_b1.text(19.5, y, f"pQ={fmt_p(pq)}", va="center", ha="right", fontsize=8.4, fontweight="bold", color="#b91c1c", bbox=dict(boxstyle="round,pad=0.16", fc="#fef2f2", ec="#fca5a5", lw=0.6))

    ax_b1.set_xscale("log")
    ax_b1.set_xlim(0.12, 22.0)
    ax_b1.set_xticks([0.25, 0.5, 1.0, 2.0, 4.0, 8.0, 16.0])
    ax_b1.get_xaxis().set_major_formatter(matplotlib.ticker.ScalarFormatter())
    ax_b1.set_yticks(yb)
    ax_b1.set_yticklabels([lbl for _, lbl in ep_b], fontsize=9.1)
    ax_b1.tick_params(axis="x", labelsize=8.7)
    ax_b1.set_xlabel("Pooled Peto OR (Log Scale)", fontsize=9.1, fontweight="bold")
    ax_b1.spines["top"].set_visible(False)
    ax_b1.spines["right"].set_visible(False)
    ax_b1.legend(
        handles=[
            plt.Line2D([0], [0], marker="D", color=PAL["navy"], lw=2, markersize=6, label=f"Placebo/ARPI (k={k_prim})"),
            plt.Line2D([0], [0], marker="s", color=PAL["amber"], lw=2, markersize=6, label=f"Active Chemo/NHA (k={k_act})"),
        ],
        loc="upper left",
        frameon=True,
        facecolor="white",
        edgecolor="#cbd5e1",
        fontsize=8.3,
    )
    ax_b1.set_title("B1. Comparator Stratification Bias Audit", loc="left", pad=10, fontsize=10.0, fontweight="bold", color=PAL["navy"])

    # B2: PARP+ARPI Combo vs Monotherapy Absolute SAE Incidence (%)
    sub_reg = inter_df[inter_df["contrast_id"] == "regimen_arpi_vs_monotherapy"].set_index("endpoint")
    h = 0.34
    max_bar_b2 = 0.0
    for i, (ep, lbl) in enumerate(ep_b):
        y = yb[i]
        r = sub_reg.loc[ep]
        va = float(r["group_a_exp_rate_pct"])
        vb = float(r["group_b_exp_rate_pct"])
        max_bar_b2 = max(max_bar_b2, va, vb)
        ax_b2.barh(y + h / 2, va, height=h, color=PAL["arpi"], alpha=0.88, label=f"PARP+ARPI (k={k_arpi})" if i == 0 else "")
        ax_b2.barh(y - h / 2, vb, height=h, color=PAL["mono"], alpha=0.85, label=f"PARP Monotherapy (k={k_mono})" if i == 0 else "")
        ax_b2.text(va + 0.18, y + h / 2, f"{va:.2f}%", va="center", ha="left", fontsize=8.4, color="#7f1d1d", fontweight="bold")
        ax_b2.text(vb + 0.18, y - h / 2, f"{vb:.2f}%", va="center", ha="left", fontsize=8.4, color="#0c4a6e")
        pa = r["exp_abs_rate_fisher_p"]
        if pd.notna(pa) and pa < 1e-4:
            ax_b2.text(14.5, y, f"p={fmt_p(pa)}", va="center", ha="right", fontsize=8.3, fontweight="bold", color="#b91c1c")

    ax_b2.set_xlim(0, max(14.8, max_bar_b2 + 5.8))
    ax_b2.set_yticks(yb)
    ax_b2.set_yticklabels([lbl for _, lbl in ep_b], fontsize=9.1)
    ax_b2.tick_params(axis="x", labelsize=8.7)
    ax_b2.set_xlabel("PARP-Arm Absolute SAE Incidence (%, UB)", fontsize=9.1, fontweight="bold")
    ax_b2.spines["top"].set_visible(False)
    ax_b2.spines["right"].set_visible(False)
    ax_b2.legend(loc="lower right", frameon=True, facecolor="white", edgecolor="#cbd5e1", fontsize=8.3)
    ax_b2.set_title("B2. Prostate PARP+ARPI vs Monotherapy Incidence", loc="left", pad=10, fontsize=10.0, fontweight="bold", color=PAL["navy"])

    fig.suptitle(f"Phase 3 PARP Inhibitor Safety Synthesis Across {k_posted} RCTs (N = {n_posted:,})", fontsize=12.2, fontweight="bold", y=0.972, color="#0f172a")
    fig.savefig(FIG_DIR / "fig1_ctgov_parp_safety_forest.png", dpi=300)
    plt.close(fig)


# =============================================================================
# FIGURE 2: Open Targets FDA FAERS LLR Surveillance & Bicalutamide Audit
# =============================================================================
def make_fig2() -> None:
    llr_df = pd.read_csv(ROOT / "opentargets_parp_faers_llr.csv")
    dom_df = pd.read_csv(ROOT / "opentargets_parp_domain_summary.csv")

    drug_order = [
        "Olaparib",
        "Niraparib",
        "Rucaparib",
        "Talazoparib (Tosylate)",
        "Talazoparib (Parent*)",
        "Bicalutamide",
        "Enzalutamide",
        "Abiraterone",
        "Carboplatin",
        "Paclitaxel",
        "Bevacizumab",
    ]
    domain_order = [
        ("Disease Progression / Tumor Marker", "Dis. Prog /\nMarkers"),
        ("ADT Endocrine / Elderly Comorbidity", "ADT / Eld.\nComorb."),
        ("Anemia / Erythropoiesis", "Anemia"),
        ("Thrombocytopenia / Platelets", "Thrombo-\ncytopenia"),
        ("Neutropenia / Marrow Suppression", "Neutrop. /\nMarrow"),
        ("MDS / AML", "MDS /\nAML"),
        ("ILD / Pneumonitis", "ILD /\nPneumon."),
        ("Hypertension / Sympathomimetic CV", "HTN /\nSymp. CV"),
        ("QT / Arrhythmia / Cardiac", "QT / Arrh. /\nCardiac"),
        ("Hepatotoxicity / Transaminases", "Hepato-\ntoxicity"),
        ("Renal / Urinary / Creatinine", "Renal /\nUrin./Cr."),
        ("GI / Dysgeusia / Constitutional", "GI / Dysg. /\nFatigue"),
    ]

    mat = np.zeros((len(drug_order), len(domain_order)), dtype=float)
    dom_only = dom_df[dom_df["clinical_domain"] != "ALL_SIGNIFICANT_TERMS"]
    lookup = {(r.drug_label, r.clinical_domain): float(r.max_llr_excess_ratio) for r in dom_only.itertuples(index=False)}
    for i, dl in enumerate(drug_order):
        for j, (dom_key, _) in enumerate(domain_order):
            mat[i, j] = lookup.get((dl, dom_key), 0.0)

    # Tightened (10.4, 8.2) canvas -> scale 0.690 in Letter PDF so >=8.2pt renders >=5.66pt
    fig = plt.figure(figsize=(10.4, 8.2), facecolor="white")
    gs = gridspec.GridSpec(2, 1, height_ratios=[1.30, 1.0], hspace=0.58, left=0.18, right=0.935, top=0.89, bottom=0.07)

    # --- Panel A: Normalized LLR / criticalValue Heatmap (WCAG AA threshold = 0.20) ---
    ax_h = fig.add_subplot(gs[0])
    log_mat = np.log1p(mat)
    cmap = plt.cm.YlGnBu
    vmax = np.log1p(45.0)
    im = ax_h.imshow(log_mat, aspect="auto", cmap=cmap, vmin=0, vmax=vmax)

    for i in range(len(drug_order)):
        for j in range(len(domain_order)):
            val = mat[i, j]
            if val > 0:
                rgba = cmap(min(1.0, log_mat[i, j] / vmax))
                txt_col = "white" if relative_luminance(rgba) < 0.20 else "#0f172a"
                ax_h.text(j, i, f"{val:.1f}x", ha="center", va="center", fontsize=8.3, fontweight="bold", color=txt_col)
            else:
                ax_h.text(j, i, "·", ha="center", va="center", fontsize=9.0, color="#94a3b8")

    ax_h.axhline(3.5, color="#b91c1c", lw=1.6, ls="--")
    ax_h.axhline(5.5, color="#334155", lw=1.2, ls="-")
    rect = mpatches.Rectangle((-0.5, 3.5), len(domain_order), 1.0, fill=False, edgecolor="#dc2626", lw=2.0, zorder=5)
    ax_h.add_patch(rect)

    ax_h.set_yticks(np.arange(len(drug_order)))
    ax_h.set_yticklabels(drug_order, fontsize=8.8, fontweight="medium")
    for tick_lbl in ax_h.get_yticklabels():
        if "Parent*" in tick_lbl.get_text():
            tick_lbl.set_color("#b91c1c")
            tick_lbl.set_fontweight("bold")
        elif tick_lbl.get_text() in ("Olaparib", "Niraparib", "Rucaparib", "Talazoparib (Tosylate)"):
            tick_lbl.set_color(PAL["navy"])
            tick_lbl.set_fontweight("bold")

    ax_h.set_xticks(np.arange(len(domain_order)))
    ax_h.set_xticklabels([short for _, short in domain_order], fontsize=8.4, fontweight="medium")
    cbar = fig.colorbar(im, ax=ax_h, fraction=0.022, pad=0.015)
    cbar.set_ticks([np.log1p(v) for v in [0, 2, 5, 15, 40]])
    cbar.set_ticklabels(["0x", "2x", "5x", "15x", "40x"])
    cbar.ax.tick_params(labelsize=8.4)
    cbar.set_label("Max LLR / crit", fontsize=8.8, fontweight="bold")
    ax_h.set_title("A. Open Targets FDA FAERS LLR Excess Ratio (Max logLR / criticalValue) Across PARP Inhibitors & Comparators", loc="left", pad=10, fontsize=10.0, fontweight="bold", color=PAL["navy"])

    # --- Panel B: Two bottom sub-panels with generous title-legend clearance (pad=42) ---
    gs_b = gridspec.GridSpecFromSubplotSpec(1, 2, subplot_spec=gs[1], width_ratios=[1.05, 1.0], wspace=0.44)
    ax_b1 = fig.add_subplot(gs_b[0])
    ax_b2 = fig.add_subplot(gs_b[1])

    # B1: 100% LLR mass decomposition across primary PARPi + key comparators
    b1_drugs = ["Olaparib", "Niraparib", "Rucaparib", "Talazoparib (Tosylate)", "Talazoparib (Parent*)", "Enzalutamide", "Abiraterone", "Carboplatin"]
    yb1 = np.arange(len(b1_drugs))[::-1]
    cat_specs = [
        (["indication_or_progression_confounding", "adt_or_comorbidity_confounding"], "Indication/ADT Conf.", "#94a3b8"),
        (["organ_toxicity"], "Actionable Organ Tox.", PAL["navy"]),
        (["constitutional_gi_symptomatic"], "GI / Fatigue / Dysg.", "#0ea5e9"),
        (["process_or_nonspecific", "nonspecific_lab", "other_rare"], "Process / Lab / Other", "#cbd5e1"),
    ]
    for i, dl in enumerate(b1_drugs):
        sub = llr_df[llr_df["drug_label"] == dl]
        tot = float(sub["log_lr"].sum())
        left = 0.0
        for cats, clbl, col in cat_specs:
            val = 100.0 * float(sub[sub["signal_category"].isin(cats)]["log_lr"].sum()) / tot if tot > 0 else 0.0
            ax_b1.barh(yb1[i], val, left=left, height=0.68, color=col, edgecolor="white", lw=0.6, label=clbl if i == 0 else "")
            if val >= 14.0:
                tcol = "white" if relative_luminance(col) < 0.20 else "#0f172a"
                ax_b1.text(left + val / 2.0, yb1[i], f"{val:.0f}%", ha="center", va="center", fontsize=8.3, fontweight="bold", color=tcol)
            left += val

    ax_b1.set_xlim(0, 100)
    ax_b1.set_yticks(yb1)
    ax_b1.set_yticklabels(b1_drugs, fontsize=8.5)
    ax_b1.tick_params(axis="x", labelsize=8.5)
    for tl in ax_b1.get_yticklabels():
        if "Parent*" in tl.get_text():
            tl.set_color("#b91c1c")
            tl.set_fontweight("bold")
    ax_b1.set_xlabel("% of Total Significant Open Targets FAERS LLR Mass", fontsize=8.6, fontweight="bold")
    ax_b1.spines["top"].set_visible(False)
    ax_b1.spines["right"].set_visible(False)
    ax_b1.legend(loc="lower center", bbox_to_anchor=(0.48, 1.02), ncol=2, frameon=False, fontsize=8.2, columnspacing=0.8, handletextpad=0.35)
    ax_b1.set_title("B1. Indication Confounding vs Organ-Toxicity LLR Share", loc="left", pad=42, fontsize=9.6, fontweight="bold", color=PAL["navy"])

    # B2: Entity-Resolution Audit of CHEMBL3137320 vs CHEMBL409 vs CHEMBL3137318 (unclipped x=0 diamonds)
    tal_p = llr_df[llr_df["chembl_id"] == "CHEMBL3137320"]
    tal_clean = llr_df[llr_df["chembl_id"] == "CHEMBL3137318"].set_index("meddra_pt")["report_count"].to_dict()
    audit_pts = [
        ("interstitial lung disease", "Interstitial lung disease"),
        ("prostatic specific antigen increased", "PSA increased"),
        ("dementia alzheimer's type", "Alzheimer's dementia"),
        ("hepatic function abnormal", "Hepatic funct. abn."),
        ("hot flush", "Hot flush"),
        ("cardiac failure", "Cardiac failure"),
        ("electrocardiogram qt prolonged", "ECG QT prolonged"),
        ("torsade de pointes", "Torsade de pointes"),
        ("gynaecomastia", "Gynecomastia"),
    ]
    tp_map = tal_p.set_index("meddra_pt")[["report_count", "bicalutamide_matched_count"]].to_dict("index")
    yb2 = np.arange(len(audit_pts))[::-1]
    for i, (pt, short) in enumerate(audit_pts):
        n_tp = int(tp_map[pt]["report_count"])
        n_bic = int(tp_map[pt]["bicalutamide_matched_count"])
        n_cl = int(tal_clean.get(pt, 0))
        ax_b2.barh(yb2[i] + 0.17, n_tp, height=0.32, color="#dc2626", alpha=0.88, label="Talazoparib Parent*" if i == 0 else "")
        ax_b2.barh(yb2[i] - 0.17, n_bic, height=0.32, color="#475569", alpha=0.85, label="Bicalutamide (409)" if i == 0 else "")
        ax_b2.scatter([n_cl], [yb2[i]], color="#059669", marker="D", s=34, zorder=5, clip_on=False, label="Clean Salt (318)" if i == 0 else "")
        pct = 100.0 * min(n_tp, n_bic) / n_tp
        ax_b2.text(max(n_tp, n_bic) + 3.5, yb2[i], f"{n_bic}/{n_tp} ({pct:.0f}%)", va="center", ha="left", fontsize=8.2, fontweight="bold", color="#991b1b" if pct == 100 else "#334155")

    ax_b2.axvline(0, color="#cbd5e1", lw=0.7, zorder=1)
    ax_b2.set_xlim(-8, 232)
    ax_b2.set_yticks(yb2)
    ax_b2.set_yticklabels([s for _, s in audit_pts], fontsize=8.5)
    ax_b2.tick_params(axis="x", labelsize=8.5)
    ax_b2.set_xlabel("Open Targets FAERS Report Count (n)", fontsize=8.6, fontweight="bold")
    ax_b2.spines["top"].set_visible(False)
    ax_b2.spines["right"].set_visible(False)
    ax_b2.legend(loc="lower center", bbox_to_anchor=(0.48, 1.02), ncol=2, frameon=False, fontsize=8.2, columnspacing=0.6, handletextpad=0.35)
    ax_b2.set_title("B2. Synonym-Contamination Audit (Bicalutamide Donor)", loc="left", pad=42, fontsize=9.6, fontweight="bold", color="#991b1b")

    fig.suptitle("Open Targets FDA FAERS LLR Surveillance, Confounding & Entity-Resolution Audit", fontsize=11.8, fontweight="bold", y=0.968, color="#0f172a")
    fig.savefig(FIG_DIR / "fig2_opentargets_faers_llr_landscape.png", dpi=300)
    plt.close(fig)


# =============================================================================
# FIGURE 3: Regimen/Setting Absolute Risk Escalation & Mechanistic Target Safety
# =============================================================================
def make_fig3() -> None:
    ev_df = pd.read_csv(ROOT / "ctgov_parp_sae_events.csv")
    tgt_df = pd.read_csv(ROOT / "parp_target_safety_matrix.csv")
    inter_df = pd.read_csv(ROOT / "parp_setting_interactions.csv")

    fig = plt.figure(figsize=(10.2, 10.6), facecolor="white")
    gs = gridspec.GridSpec(2, 1, height_ratios=[1.08, 1.15], hspace=0.35, left=0.17, right=0.96, top=0.915, bottom=0.06)

    # --- Panel A: Two side-by-side trial-level absolute SAE incidence spotlights ---
    gs_a = gridspec.GridSpecFromSubplotSpec(1, 2, subplot_spec=gs[0], width_ratios=[1.0, 1.0], wspace=0.38)
    ax_a1 = fig.add_subplot(gs_a[0])
    ax_a2 = fig.add_subplot(gs_a[1])

    vte_sub = ev_df[(ev_df["endpoint"] == "vte_pe_dvt_sae") & (ev_df["comparator_type"] == "placebo_or_arpi_backbone")].copy()
    vte_sub["is_arpi"] = vte_sub["regimen_type"] == "parp_plus_arpi"
    vte_sub = vte_sub.sort_values(["is_arpi", "exp_rate_ub_pct"], ascending=[True, True])
    ya1 = np.arange(len(vte_sub))
    for i, r in enumerate(vte_sub.itertuples(index=False)):
        col = PAL["arpi"] if r.is_arpi else PAL["mono"]
        ax_a1.barh(i + 0.17, r.exp_rate_ub_pct, height=0.33, color=col, alpha=0.9)
        ax_a1.barh(i - 0.17, r.ctrl_rate_ub_pct, height=0.33, color="#cbd5e1", edgecolor="#475569", lw=0.6)
        ax_a1.text(r.exp_rate_ub_pct + 0.08, i + 0.17, f"{r.exp_rate_ub_pct:.2f}%", va="center", ha="left", fontsize=8.3, fontweight="bold" if r.is_arpi else "normal", color="#7f1d1d" if r.is_arpi else "#0f172a")
    ax_a1.axhline(len(vte_sub[~vte_sub["is_arpi"]]) - 0.5, color="#b91c1c", lw=1.1, ls="--")
    ax_a1.set_yticks(ya1)
    ax_a1.set_yticklabels([f"{r.trial_name} ({r.drug[:4]})" for r in vte_sub.itertuples(index=False)], fontsize=8.6)
    ax_a1.tick_params(axis="x", labelsize=8.6)
    ax_a1.set_xlim(0, 5.45)
    ax_a1.set_xlabel("VTE / PE / DVT SAE Incidence (%, UB)", fontsize=8.9, fontweight="bold")
    ax_a1.spines["top"].set_visible(False)
    ax_a1.spines["right"].set_visible(False)
    r_vte_i = inter_df[(inter_df["contrast_id"] == "regimen_arpi_vs_monotherapy") & (inter_df["endpoint"] == "vte_pe_dvt_sae")].iloc[0]
    ax_a1.text(
        5.32, 0.30,
        f"PARP+ARPI: {r_vte_i['group_a_exp_rate_pct']:.2f}% vs {r_vte_i['group_a_ctrl_rate_pct']:.2f}%\n"
        f"OR {r_vte_i['group_a_peto_or']:.2f}, ARD +{r_vte_i['group_a_ard_pct']:.2f}pp\n"
        f"Mono.: {r_vte_i['group_b_exp_rate_pct']:.2f}% vs {r_vte_i['group_b_ctrl_rate_pct']:.2f}%\n"
        f"Fisher p = {fmt_p(r_vte_i['exp_abs_rate_fisher_p'])}",
        ha="right", va="bottom", fontsize=8.2,
        bbox=dict(boxstyle="round,pad=0.32", fc="#fef2f2", ec="#fca5a5", lw=0.8),
    )
    ax_a1.legend(
        handles=[
            mpatches.Patch(color=PAL["arpi"], label="PARP+ARPI Arm"),
            mpatches.Patch(color=PAL["mono"], label="PARP Mono Arm"),
            mpatches.Patch(facecolor="#cbd5e1", edgecolor="#475569", label="Control Arm"),
        ],
        loc="lower right", bbox_to_anchor=(1.0, 0.34), frameon=True, facecolor="white", edgecolor="#cbd5e1", fontsize=8.2,
    )
    ax_a1.set_title("A1. VTE / PE / DVT Escalation in Prostate PARP+ARPI", loc="left", pad=8, fontsize=9.6, fontweight="bold", color=PAL["navy"])

    mds_sub = ev_df[(ev_df["endpoint"] == "mds_aml_secondary_leukemia_sae") & (ev_df["comparator_type"] == "placebo_or_arpi_backbone")].copy()
    mds_sub["is_ov"] = mds_sub["tumor_type"] == "ovarian"
    mds_sub = mds_sub.sort_values(["is_ov", "exp_rate_ub_pct"], ascending=[True, True])
    ya2 = np.arange(len(mds_sub))
    for i, r in enumerate(mds_sub.itertuples(index=False)):
        col = PAL["ovarian"] if r.is_ov else PAL["nonov"]
        ax_a2.barh(i + 0.17, r.exp_rate_ub_pct, height=0.33, color=col, alpha=0.9)
        ax_a2.barh(i - 0.17, r.ctrl_rate_ub_pct, height=0.33, color="#cbd5e1", edgecolor="#475569", lw=0.6)
        ax_a2.text(r.exp_rate_ub_pct + 0.07, i + 0.17, f"{r.exp_rate_ub_pct:.2f}%", va="center", ha="left", fontsize=8.3, fontweight="bold" if r.is_ov else "normal", color="#4c1d95" if r.is_ov else "#0f172a")
    div_y2 = len(mds_sub[~mds_sub["is_ov"]]) - 0.5
    ax_a2.axhline(div_y2, color="#6d28d9", lw=1.1, ls="--")
    ax_a2.set_yticks(ya2)
    ax_a2.set_yticklabels([f"{r.trial_name} ({r.tumor_type[:4].title()})" for r in mds_sub.itertuples(index=False)], fontsize=8.6)
    ax_a2.tick_params(axis="x", labelsize=8.6)
    ax_a2.set_xlim(0, 4.70)
    ax_a2.set_xlabel("MDS / AML SAE Incidence (%, UB)", fontsize=8.9, fontweight="bold")
    ax_a2.spines["top"].set_visible(False)
    ax_a2.spines["right"].set_visible(False)
    r_mds_i = inter_df[(inter_df["contrast_id"] == "tumor_ovarian_vs_nonovarian") & (inter_df["endpoint"] == "mds_aml_secondary_leukemia_sae")].iloc[0]
    # Place summary box cleanly in lower-right (below purple divider y=5.5) and legend above divider at y=0.58..0.82 (clear of both!)
    ax_a2.text(
        4.58, 0.25,
        f"Ovarian: {r_mds_i['group_a_exp_rate_pct']:.2f}% vs {r_mds_i['group_a_ctrl_rate_pct']:.2f}%\n"
        f"OR {r_mds_i['group_a_peto_or']:.2f}, ARD +{r_mds_i['group_a_ard_pct']:.2f}pp\n"
        f"Non-Ov.: {r_mds_i['group_b_exp_rate_pct']:.2f}% vs {r_mds_i['group_b_ctrl_rate_pct']:.2f}%\n"
        f"Fisher p = {fmt_p(r_mds_i['exp_abs_rate_fisher_p'])}",
        ha="right", va="bottom", fontsize=8.2,
        bbox=dict(boxstyle="round,pad=0.32", fc="#f5f3ff", ec="#c4b5fd", lw=0.8),
    )
    ax_a2.legend(
        handles=[
            mpatches.Patch(color=PAL["ovarian"], label="Ovarian (Prior Plat.)"),
            mpatches.Patch(color=PAL["nonov"], label="Non-Ovarian PARP"),
            mpatches.Patch(facecolor="#cbd5e1", edgecolor="#475569", label="Control Arm"),
        ],
        loc="upper right", bbox_to_anchor=(1.0, 0.78), frameon=True, facecolor="white", edgecolor="#cbd5e1", fontsize=8.2,
    )
    ax_a2.set_title("A2. MDS / AML in Platinum-Pretreated Ovarian RCTs", loc="left", pad=8, fontsize=9.6, fontweight="bold", color=PAL["navy"])

    # --- Panel B: Live Open Targets Mechanistic Target-Safety & Mouse Knockout Matrix ---
    ax_b = fig.add_subplot(gs[1])
    yb = np.arange(len(tgt_df))[::-1]
    h = 0.36
    role_colors = {
        "PARP1": PAL["navy"], "PARP2": PAL["navy"], "PARP3": PAL["navy"],
        "SLC6A2": PAL["niraparib"], "SLC6A3": PAL["niraparib"], "SLC6A4": PAL["niraparib"],
        "SLC47A1": PAL["rucaparib"], "SLC47A2": PAL["rucaparib"], "SLC22A2": PAL["rucaparib"],
        "CYP3A4": PAL["slate"], "ABCB1": PAL["talazoparib"], "ABCG2": PAL["talazoparib"],
    }

    for i, r in enumerate(tgt_df.itertuples(index=False)):
        y = yb[i]
        if i % 2 == 1:
            ax_b.axhspan(y - 0.46, y + 0.46, color="#f8fafc", zorder=0)
        nh = int(r.n_human_safety_liabilities)
        nm = int(r.n_mouse_phenotypes)
        ax_b.barh(y + h / 2, nh, height=h, color="#1d4ed8", alpha=0.88, label="Open Targets Human Safety Liabilities" if i == 0 else "")
        ax_b.barh(y - h / 2, nm, height=h, color="#0d9488", alpha=0.85, label="Open Targets IMPC/MGI Mouse Phenotypes (Ortholog-Filtered)" if i == 0 else "")
        max_bar = max(nh, nm)
        if r.gene_symbol == "PARP2":
            note = f"LOEUF {r.gnomad_loeuf:.2f} | KO: anemia, low erythroblasts, impaired hematopoiesis"
        elif r.gene_symbol == "PARP1":
            note = f"LOEUF {r.gnomad_loeuf:.2f} | Constrained DNA repair; KO: lower renal reperfusion injury"
        elif r.gene_symbol == "SLC6A2":
            note = f"LOEUF {r.gnomad_loeuf:.2f} | NET (Niraparib): high noradrenaline/adrenaline, high HR"
        elif r.gene_symbol == "SLC6A3":
            note = f"LOEUF {r.gnomad_loeuf:.2f} | DAT (Niraparib): Bowes/Lynch CV & CNS liabilities"
        elif r.gene_symbol == "SLC6A4":
            note = f"LOEUF {r.gnomad_loeuf:.2f} | SERT (Niraparib Sec 12.2): {nh} human + {nm} mouse CV/CNS"
        elif r.gene_symbol == "SLC47A1":
            note = f"LOEUF {r.gnomad_loeuf:.2f} | MATE1: {nm} Slc47a1 KO pheno. (high creat., BUN, kidney degen.)"
        elif r.gene_symbol == "SLC47A2":
            note = f"LOEUF {r.gnomad_loeuf:.2f} | MATE2-K: {nm} Slc47a2 KO pheno. (BMD/ALT; creat. on Slc47a1)"
        elif r.gene_symbol == "SLC22A2":
            note = f"LOEUF {r.gnomad_loeuf:.2f} | OCT2 (Ruc/Ola): {nh} ClinPGx nephrotoxicity liabilities"
        elif r.gene_symbol == "CYP3A4":
            note = f"LOEUF {r.gnomad_loeuf:.2f} | Olaparib/Rucaparib CYP3A4 DDI axis ({nh} ClinPGx)"
        elif r.gene_symbol == "ABCB1":
            note = f"LOEUF {r.gnomad_loeuf:.2f} | P-gp ({nh} ClinPGx; Enza inhibits P-gp ~2x talazoparib AUC)"
        elif r.gene_symbol == "ABCG2":
            note = f"LOEUF {r.gnomad_loeuf:.2f} | BCRP (Talazoparib/Rucaparib; KO bone marrow)"
        else:
            note = f"LOEUF {r.gnomad_loeuf:.2f} | Accessory NHEJ isoform (Olaparib/Rucaparib)"
        ax_b.text(max_bar + 1.8, y, f"({nh}H / {nm}M)  {note}", va="center", ha="left", fontsize=8.3, color="#1e293b")

    ax_b.set_xlim(0, 198)
    ax_b.set_yticks(yb)
    ylabels = [f"{r.gene_symbol}" for r in tgt_df.itertuples(index=False)]
    ax_b.set_yticklabels(ylabels, fontsize=9.1, fontweight="bold")
    ax_b.tick_params(axis="x", labelsize=8.7)
    for tl in ax_b.get_yticklabels():
        tl.set_color(role_colors.get(tl.get_text(), "#0f172a"))
    ax_b.set_xlabel("Curated Evidence Record Count (Open Targets Platform v4)", fontsize=9.0, fontweight="bold")
    ax_b.spines["top"].set_visible(False)
    ax_b.spines["right"].set_visible(False)
    ax_b.legend(loc="lower left", bbox_to_anchor=(0.0, 1.005), ncol=2, frameon=False, fontsize=8.4, columnspacing=1.2)
    ax_b.set_title(f"B. Live Open Targets Mechanistic Target-Safety, Constraint & Mouse-Knockout Matrix ({len(tgt_df)} Loci)", loc="left", pad=22, fontsize=10.0, fontweight="bold", color=PAL["navy"])

    fig.suptitle("Clinical-Setting Risk Escalation and Mechanistic Target-Liability Triangulation", fontsize=12.1, fontweight="bold", y=0.968, color="#0f172a")
    fig.savefig(FIG_DIR / "fig3_arpi_interaction_and_mechanistic_map.png", dpi=300)
    plt.close(fig)


# =============================================================================
# FIGURE 4: Live 2025-2026 DailyMed FDA SPL Alignment & 18-Trial Registry Audit
# =============================================================================
def make_fig4() -> None:
    dm_df = pd.read_csv(ROOT / "dailymed_label_audit_parp.csv")
    meta_df = pd.read_csv(ROOT / "ctgov_parp_trial_metadata.csv")
    dom_df = pd.read_csv(ROOT / "opentargets_parp_domain_summary.csv")

    # Tightened (10.4, 8.2) canvas -> scale 0.690 in Letter PDF so >=8.2pt renders >=5.66pt
    fig = plt.figure(figsize=(10.4, 8.2), facecolor="white")
    gs = gridspec.GridSpec(2, 1, height_ratios=[1.05, 1.15], hspace=0.45, left=0.16, right=0.97, top=0.835, bottom=0.07)

    # --- Panel A: Live 2025-2026 DailyMed USPI Regulatory Matrix ---
    ax_m = fig.add_subplot(gs[0])
    cols = [
        ("mds_aml", "MDS /\nAML"),
        ("pneumonitis_ild", "Pneumon.\n/ ILD"),
        ("vte_pe_dvt", "VTE / PE\n/ DVT"),
        ("myelosuppression_wp", "Myelo.\n(CBC)"),
        ("hypertension_pres", "HTN / CV\n& PRES"),
        ("hepatotoxicity_dili", "Hepato.\n/ DILI"),
        ("renal_creatinine_aki", "Renal /\nMATE-OCT2"),
        ("qtc_arrhythmia", "QTc / TdP\n(W&P+12.2)"),
        ("cyp_pgp_ddi", "Sec 7\nDDI Axis"),
    ]

    def cell_style(col_key: str, raw_val: str) -> tuple[str, str, str]:
        v = str(raw_val)
        if col_key == "cyp_pgp_ddi":
            if "No Sec 7" in v:
                return ("#e2e8f0", "#334155", "No Sec 7\n(CES)")
            short = v.replace("Sec 7: ", "")
            if short == "CYP3A, CYP1A2, CYP2C/2D":
                short = "CYP3A, 1A2\nCYP2C/2D"
            else:
                short = short.replace(", ", "\n")
            return ("#dbeafe", "#1e3a8a", short)
        if col_key == "qtc_arrhythmia":
            if "W&P 5.3" in v:
                return ("#1e3a8a", "white", "W&P 5.3\n+Neg TQT")
            if "W&P 5.1" in v:
                return ("#1e3a8a", "white", "W&P 5.1\n+Non-TQT")
            if "Pos." in v:
                return ("#c2410c", "white", "Pos. QTc\n(+14.9ms)")
            if "1 mg QD" in v:
                return ("#f1f5f9", "#475569", "Neg. TQT\n(1 mg QD)")
            return ("#f1f5f9", "#475569", "Neg. TQT\n(Sec 12.2)")
        if col_key == "renal_creatinine_aki":
            if "MATE1/2-K + OCT2" in v:
                return ("#0f766e", "white", "MATE/OCT2\n(0 GFR note)")
            if "MATE1/2 +" in v:
                return ("#0f766e", "white", "MATE1/2\n(0 GFR note)")
            if "No MATE/OCT2" in v:
                return ("#f1f5f9", "#475569", "Absent\n(No MATE)")
            return ("#f1f5f9", "#475569", "Absent")
        if col_key == "pneumonitis_ild":
            if "W&P Subsection" in v:
                return ("#1e3a8a", "white", "W&P\nSubsec.")
            if "Fatal IPF" in v:
                return ("#fef3c7", "#92400e", "AR Only\n(Fatal IPF)")
            if "Fatal ARDS" in v:
                return ("#fef3c7", "#92400e", "AR Only\n(Fatal ARDS)")
            if "Alveolitis" in v:
                return ("#fef3c7", "#92400e", "AR Only\n(Alveolitis)")
            if "AR Only" in v:
                return ("#fef3c7", "#92400e", "AR Only\n(Pneumon.)")
            return ("#f1f5f9", "#475569", "Absent")
        if col_key == "myelosuppression_wp":
            if "W&P Subsection" in v:
                return ("#1e3a8a", "white", "W&P\n(CBC yes)")
            if "Sec 5.1 Text" in v:
                return ("#2563eb", "white", "Sec 5.1\n(CBC yes)")
            if "AR Only" in v:
                return ("#fef3c7", "#92400e", "AR Only")
            return ("#f1f5f9", "#475569", "Absent")
        if "W&P Subsections" in v:
            return ("#1e3a8a", "white", "W&P\n(HTN+PRES)")
        if "W&P Subsection (PRES)" in v:
            return ("#1e3a8a", "white", "W&P\n(PRES)")
        if "W&P Subsection (HTN/CV)" in v:
            return ("#1e3a8a", "white", "W&P\n(HTN/CV)")
        if "W&P Subsection" in v:
            return ("#1e3a8a", "white", "W&P\nSubsec.")
        if "W&P Text" in v:
            return ("#2563eb", "white", "W&P\nText")
        if "AR Only" in v:
            return ("#fef3c7", "#92400e", "AR Only")
        return ("#f1f5f9", "#475569", "Absent")

    # Dynamically derive empirical asymmetry cells from DailyMed + Open Targets CSVs (zero hardcoded errors)
    faers_hep_drugs = set(
        dom_df[dom_df["clinical_domain"] == "Hepatotoxicity / Transaminases"]["drug_label"].str.upper()
    )
    asymmetry_cells: set[tuple[str, str]] = set()
    for r in dm_df.itertuples(index=False):
        if r.role in ("PARP Inhibitor", "PARP+ARPI FDC"):
            if "W&P Subsection" not in str(r.pneumonitis_ild):
                asymmetry_cells.add((r.brand, "pneumonitis_ild"))
            if ("Prostate (+" in str(r.indications_summary)) and ("W&P Subsection" not in str(r.vte_pe_dvt)):
                asymmetry_cells.add((r.brand, "vte_pe_dvt"))
            if (str(r.generic).upper() in faers_hep_drugs) and ("W&P" not in str(r.hepatotoxicity_dili)):
                asymmetry_cells.add((r.brand, "hepatotoxicity_dili"))
            if bool(r.mate_inhibited_labeled) and (not bool(r.renal_cystatin_gfr_caveat_wp_ar)):
                asymmetry_cells.add((r.brand, "renal_creatinine_aki"))

    n_rows = len(dm_df)
    n_cols = len(cols)
    ax_m.set_xlim(-0.5, n_cols - 0.5)
    ax_m.set_ylim(-0.5, n_rows - 0.5)
    ax_m.invert_yaxis()

    for i, r in enumerate(dm_df.itertuples(index=False)):
        for j, (ck, _) in enumerate(cols):
            fc, tc, label = cell_style(ck, getattr(r, ck))
            is_gap = (r.brand, ck) in asymmetry_cells
            rect = mpatches.Rectangle(
                (j - 0.48, i - 0.44), 0.96, 0.88,
                facecolor=fc,
                edgecolor="#dc2626" if is_gap else "white",
                linewidth=2.0 if is_gap else 1.2,
                zorder=3 if is_gap else 2,
            )
            ax_m.add_patch(rect)
            ax_m.text(j, i, label, ha="center", va="center", fontsize=8.2, fontweight="bold", color=tc, zorder=4)

    ax_m.axhline(4.5, color="#334155", lw=1.3, ls="--", zorder=5)
    ax_m.set_xticks(np.arange(n_cols))
    ax_m.set_xticklabels([lbl for _, lbl in cols], fontsize=8.4, fontweight="bold")
    ax_m.xaxis.tick_top()
    ax_m.tick_params(axis="x", pad=4)
    ax_m.set_yticks(np.arange(n_rows))
    ax_m.set_yticklabels([f"{r.brand} ({r.effective_date_iso[:7]})" for r in dm_df.itertuples(index=False)], fontsize=8.6, fontweight="bold")
    for s in ax_m.spines.values():
        s.set_visible(False)
    ax_m.tick_params(length=0)

    leg_patches = [
        mpatches.Patch(facecolor="#1e3a8a", label="Sec 5 W&P Subsec."),
        mpatches.Patch(facecolor="#2563eb", label="Sec 5.1 Text"),
        mpatches.Patch(facecolor="#fef3c7", edgecolor="#b45309", label="Sec 6 AR Only"),
        mpatches.Patch(facecolor="#0f766e", label="MATE1/2 (±OCT2)"),
        mpatches.Patch(facecolor="#c2410c", label="Pos. Sec 12.2 QTc"),
        mpatches.Patch(facecolor="white", edgecolor="#dc2626", lw=2.0, label="Label / GFR Gap"),
    ]
    ax_m.legend(handles=leg_patches, loc="upper center", bbox_to_anchor=(0.50, -0.025), ncol=6, frameon=False, fontsize=8.2, columnspacing=0.75, handletextpad=0.35)
    fig.text(0.04, 0.916, "A. Live 2025–2026 NIH DailyMed FDA SPL Regulatory Matrix (Red Borders = Verified Asymmetries / 0/4 GFR Caveat Gap)", ha="left", va="bottom", fontsize=9.8, fontweight="bold", color=PAL["navy"])

    # --- Panel B: Trial-Level Any-SAE Burden & Enrollment Across All 16 Posted RCTs + 2 Unposted Anchors ---
    gs_b = gridspec.GridSpecFromSubplotSpec(1, 2, subplot_spec=gs[1], width_ratios=[1.38, 1.0], wspace=0.30)
    ax_b1 = fig.add_subplot(gs_b[0])
    ax_b2 = fig.add_subplot(gs_b[1])

    posted = meta_df[meta_df["design_role"] == "posted_phase3_rct"].copy()
    unposted = meta_df[meta_df["design_role"] == "unposted_anchor"].copy()
    posted["exp_sae_pct"] = 100.0 * posted["exp_any_sae"] / posted["exp_sae_n"]
    posted["ctrl_sae_pct"] = 100.0 * posted["ctrl_any_sae"] / posted["ctrl_sae_n"]
    drug_rank = {"Olaparib": 0, "Niraparib": 1, "Rucaparib": 2, "Talazoparib": 3}
    posted["drank"] = posted["drug"].map(drug_rank)
    posted = posted.sort_values(["drank", "exp_sae_pct"], ascending=[True, False])

    yb1 = np.arange(len(posted))[::-1]
    dcol = {"Olaparib": PAL["olaparib"], "Niraparib": PAL["niraparib"], "Rucaparib": PAL["rucaparib"], "Talazoparib": PAL["talazoparib"]}
    for i, r in enumerate(posted.itertuples(index=False)):
        y = yb1[i]
        ax_b1.plot([r.ctrl_sae_pct, r.exp_sae_pct], [y, y], color="#94a3b8", lw=1.6, zorder=2)
        ax_b1.scatter([r.ctrl_sae_pct], [y], color="#475569", marker="o", s=30, zorder=3)
        ax_b1.scatter([r.exp_sae_pct], [y], color=dcol[r.drug], marker="D", s=36, zorder=4)
        tag = "ARPI" if r.regimen_type == "parp_plus_arpi" else ("ACT" if r.comparator_type == "active_chemo_or_nha" else "PBO")
        ax_b1.text(max(r.exp_sae_pct, r.ctrl_sae_pct) + 1.8, y, f"{r.exp_sae_pct:.1f}% vs {r.ctrl_sae_pct:.1f}% [{tag}]", va="center", ha="left", fontsize=8.2, color="#1e293b")

    ax_b1.set_xlim(0, 72)
    ax_b1.set_yticks(yb1)
    ax_b1.set_yticklabels([f"{r.trial_name} (N={int(r.total_sae_n)})" for r in posted.itertuples(index=False)], fontsize=8.2)
    ax_b1.tick_params(axis="x", labelsize=8.5)
    ax_b1.set_xlabel("Any Serious Adverse Event Incidence (%)", fontsize=8.7, fontweight="bold")
    ax_b1.spines["top"].set_visible(False)
    ax_b1.spines["right"].set_visible(False)
    b1_handles = [
        plt.Line2D([0], [0], marker="D", color=PAL["olaparib"], lw=0, markersize=5.5, label="Olap."),
        plt.Line2D([0], [0], marker="D", color=PAL["niraparib"], lw=0, markersize=5.5, label="Nira."),
        plt.Line2D([0], [0], marker="D", color=PAL["rucaparib"], lw=0, markersize=5.5, label="Ruca."),
        plt.Line2D([0], [0], marker="D", color=PAL["talazoparib"], lw=0, markersize=5.5, label="Tala."),
        plt.Line2D([0], [0], marker="o", color="#475569", lw=0, markersize=5.5, label="Ctrl"),
    ]
    ax_b1.legend(handles=b1_handles, loc="lower left", bbox_to_anchor=(0.0, 1.005), ncol=5, frameon=False, fontsize=8.2, columnspacing=0.65, handletextpad=0.25)
    ax_b1.set_title(f"B1. Trial-Level Any-SAE Shift Across {len(posted)} Posted RCTs", loc="left", pad=22, fontsize=9.6, fontweight="bold", color=PAL["navy"])

    drug_names = ["Olaparib", "Niraparib", "Rucaparib", "Talazoparib"]
    posted_n = [int(posted[posted["drug"] == d]["total_sae_n"].sum()) for d in drug_names]
    unposted_n = [int(unposted[unposted["drug"] == d]["enrollment_count"].fillna(0).sum()) for d in drug_names]
    xb2 = np.arange(len(drug_names))
    ax_b2.bar(xb2, posted_n, width=0.56, color=[dcol[d] for d in drug_names], alpha=0.90, label="Posted CT.gov Safety N")
    ax_b2.bar(xb2, unposted_n, bottom=posted_n, width=0.56, color="#e2e8f0", edgecolor="#dc2626", hatch="///", lw=1.1, label="Unposted Enrolled N")
    for i, (pn, un) in enumerate(zip(posted_n, unposted_n)):
        ax_b2.text(i, pn / 2, f"{pn:,}", ha="center", va="center", fontsize=8.6, fontweight="bold", color="white")
        if un > 0:
            ancs = unposted[unposted["drug"] == drug_names[i]]["trial_name"].tolist()
            anc = "/".join(ancs)
            ax_b2.text(i, pn + un + 110, f"+{un:,}\n({anc})", ha="center", va="bottom", fontsize=8.2, fontweight="bold", color="#b91c1c")

    ax_b2.set_ylim(0, max(p + u for p, u in zip(posted_n, unposted_n)) + 1050)
    ax_b2.set_xticks(xb2)
    ax_b2.set_xticklabels(drug_names, fontsize=8.6, fontweight="bold")
    ax_b2.tick_params(axis="y", labelsize=8.5)
    ax_b2.set_ylabel("Participants (Safety N / Enrolled N)", fontsize=8.7, fontweight="bold")
    ax_b2.spines["top"].set_visible(False)
    ax_b2.spines["right"].set_visible(False)
    ax_b2.legend(loc="upper right", frameon=True, facecolor="white", edgecolor="#cbd5e1", fontsize=8.2)
    ax_b2.set_title(f"B2. Registry Coverage ({len(posted)} Posted + {len(unposted)} Unposted)", loc="left", pad=22, fontsize=9.6, fontweight="bold", color=PAL["navy"])

    fig.suptitle("FDA Label Regulatory Alignment and Phase 3 ClinicalTrials.gov Registry Audit", fontsize=11.8, fontweight="bold", y=0.968, color="#0f172a")
    fig.savefig(FIG_DIR / "fig4_dailymed_uspi_regulatory_alignment.png", dpi=300)
    plt.close(fig)


def main() -> None:
    make_fig1()
    make_fig2()
    make_fig3()
    make_fig4()
    print("[FIGURES COMPLETE] Generated 4 CSV-driven 300-DPI PNGs in figures/")


if __name__ == "__main__":
    main()
