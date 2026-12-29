#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Read-only feasibility descriptive audit (Item 1):
1. Compare Aβ+ vs Aβ− hippocampal subfield volumes (dual-axis: longitudinal head/body/tail
   and cytoarchitectonic modules) in baseline CN >=70 yr (and all-age CN) across ADNI, MCSA, HABS-HD.
   - NO normative modeling (no GAMLSS/HBR).
   - NO primary/secondary outcome lock-in.
   - Evaluates raw, eTIV-residualized (Jacobs 2020), and Age+Sex+eTIV+Scanner OLS-adjusted effect sizes,
     plus reference-distribution shift (All-CN vs Aβ− CN empirical 2.5th/5th percentiles & mean in >=70 yr).
   - Runs sensitivity across Aβ thresholds (official, CL<20, CL<25, strict CL<12 vs >=25) and windows (±12m, ±24m).
2. Complete read-only audit of HABS-HD high-resolution coronal T2 ASHS (`HHR`) dataset:
   - Sheet counts, QC exclusion categories, overlap with FreeSurfer 7 T1 scans.
   - T1 FS7 vs T2 ASHS concordance (raw & partial controlling eTIV + Slices_seg + Scanner_MRI).
   - Side-by-side >=70 yr CN Aβ+ vs Aβ− descriptive check in HABS-HD HHR.
3. Check whether clinicalreads_17Dec2026.csv contains WMH/Fazekas variables for SAP planning.

Outputs:
- <ANALYSIS_DIR>/feasibility_abeta_cn70plus_stats.csv
- <ANALYSIS_DIR>/feasibility_ref_shift_cn70plus.csv
- <ANALYSIS_DIR>/feasibility_hhr_t1_t2_overlap.csv
"""

from __future__ import annotations

import math
import os
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

BASE = Path(os.environ.get("HIPPDUALAXIS_DATA_DIR", "."))
OUT_DIR = BASE / "analysis"


def bh_fdr(pvals: np.ndarray) -> np.ndarray:
    p = np.asarray(pvals, dtype=float)
    q = np.full_like(p, np.nan)
    ok = np.isfinite(p)
    if not np.any(ok):
        return q
    pv = p[ok]
    n = len(pv)
    order = np.argsort(pv)
    ranked = pv[order]
    adj = ranked * n / (np.arange(1, n + 1))
    adj = np.minimum.accumulate(adj[::-1])[::-1]
    adj = np.clip(adj, 0.0, 1.0)
    out = np.empty(n, dtype=float)
    out[order] = adj
    q[ok] = out
    return q


def cohens_d_hedges_g(x_pos: np.ndarray, x_neg: np.ndarray) -> tuple[float, float, float, float]:
    """Difference = pos - neg (so atrophy in Aβ+ gives negative d)."""
    x1 = x_pos[np.isfinite(x_pos)]
    x0 = x_neg[np.isfinite(x_neg)]
    n1, n0 = len(x1), len(x0)
    if n1 < 3 or n0 < 3:
        return np.nan, np.nan, np.nan, np.nan
    m1, m0 = float(np.mean(x1)), float(np.mean(x0))
    v1, v0 = float(np.var(x1, ddof=1)), float(np.var(x0, ddof=1))
    sp = math.sqrt(((n1 - 1) * v1 + (n0 - 1) * v0) / (n1 + n0 - 2))
    if sp == 0:
        return np.nan, np.nan, np.nan, np.nan
    d = (m1 - m0) / sp
    j = 1.0 - 3.0 / (4.0 * (n1 + n0 - 2) - 1.0)
    g = d * j
    se_g = math.sqrt((n1 + n0) / (n1 * n0) + (g ** 2) / (2.0 * (n1 + n0)))
    _, pval = stats.ttest_ind(x1, x0, equal_var=False)
    return d, g, se_g, float(pval)


def ols_adjusted_effect(
    df: pd.DataFrame,
    y_col: str,
    group_col: str,
    cov_num: list[str],
    cov_cat: list[str],
) -> tuple[float, float, float, float, float]:
    """
    Fit OLS: y ~ group + cov_num + dummies(cov_cat).
    Returns: (beta_mm3, pct_diff_vs_neg_mean, adj_d [beta / residual_SD], se_adj_d, p_value).
    Negative beta means Aβ+ < Aβ-.
    """
    cols = [y_col, group_col] + cov_num + cov_cat
    sub = df[cols].copy()
    sub = sub.dropna(subset=[y_col, group_col] + cov_num)
    for c in cov_cat:
        sub[c] = sub[c].astype(str).fillna("Missing")
    if len(sub) < 15 or sub[group_col].nunique() < 2:
        return np.nan, np.nan, np.nan, np.nan, np.nan

    y = sub[y_col].to_numpy(dtype=float)
    X_parts = [pd.Series(1.0, index=sub.index, name="const"), sub[group_col].astype(float)]
    for c in cov_num:
        s = sub[c].astype(float)
        X_parts.append((s - s.mean()) / (s.std() if s.std() > 0 else 1.0))
    for c in cov_cat:
        if sub[c].nunique() > 1:
            # Drop levels with < 5 scans into "Other_small" to avoid singular design
            vc = sub[c].value_counts()
            s_cat = sub[c].where(sub[c].isin(vc[vc >= 5].index), "Other_small")
            if s_cat.nunique() > 1:
                dum = pd.get_dummies(s_cat, prefix=c, drop_first=True, dtype=float)
                X_parts.append(dum)
    X_df = pd.concat(X_parts, axis=1)
    X = X_df.to_numpy(dtype=float)
    n, p = X.shape
    if n <= p + 2:
        return np.nan, np.nan, np.nan, np.nan, np.nan

    # OLS via lstsq + pinv covariance for stability
    coef, _, rank, _ = np.linalg.lstsq(X, y, rcond=None)
    resid = y - X @ coef
    dof = n - rank
    if dof <= 1:
        return np.nan, np.nan, np.nan, np.nan, np.nan
    s2 = float(np.sum(resid ** 2) / dof)
    cov_b = s2 * np.linalg.pinv(X.T @ X)
    beta = float(coef[1])
    se_beta = math.sqrt(max(float(cov_b[1, 1]), 1e-18))
    t_val = beta / se_beta
    pval = float(2.0 * stats.t.sf(abs(t_val), df=dof))
    sd_res = math.sqrt(s2)
    adj_d = beta / sd_res if sd_res > 0 else np.nan
    se_adj_d = se_beta / sd_res if sd_res > 0 else np.nan
    mean_neg = float(sub.loc[sub[group_col] == 0, y_col].mean())
    pct_diff = (beta / mean_neg * 100.0) if mean_neg > 0 else np.nan
    return beta, pct_diff, adj_d, se_adj_d, pval


def inv_var_meta(effects: list[float], ses: list[float]) -> tuple[float, float, float, float]:
    """DerSimonian-Laird random-effects (falls back to fixed if tau2=0) meta-analysis."""
    pairs = [(e, s) for e, s in zip(effects, ses) if np.isfinite(e) and np.isfinite(s) and s > 0]
    if len(pairs) < 2:
        return np.nan, np.nan, np.nan, np.nan
    y = np.array([a for a, _ in pairs])
    v = np.array([b ** 2 for _, b in pairs])
    w = 1.0 / v
    mu_fe = float(np.sum(w * y) / np.sum(w))
    Q = float(np.sum(w * (y - mu_fe) ** 2))
    df = len(y) - 1
    C = float(np.sum(w) - np.sum(w ** 2) / np.sum(w))
    tau2 = max(0.0, (Q - df) / C) if C > 0 else 0.0
    I2 = max(0.0, (Q - df) / Q * 100.0) if Q > 0 else 0.0
    w_re = 1.0 / (v + tau2)
    mu_re = float(np.sum(w_re * y) / np.sum(w_re))
    se_re = math.sqrt(1.0 / float(np.sum(w_re)))
    z = mu_re / se_re
    p = float(2.0 * stats.norm.sf(abs(z)))
    return mu_re, se_re, p, I2


def add_dual_axis_modules(df: pd.DataFrame) -> tuple[pd.DataFrame, list[str]]:
    """Compute bilateral mean dual-axis hippocampal modules from FreeSurfer 7 columns."""
    out = df.copy()
    def bi(lh_cols, rh_cols):
        lv = sum(out[c] for c in lh_cols)
        rv = sum(out[c] for c in rh_cols)
        return 0.5 * (lv + rv)

    modules = {
        "Whole_hippocampus": (["lh_Whole_hippocampus_mm3"], ["rh_Whole_hippocampus_mm3"]),
        "Whole_head": (["lh_Whole_hippocampal_head_mm3"], ["rh_Whole_hippocampal_head_mm3"]),
        "Whole_body": (["lh_Whole_hippocampal_body_mm3"], ["rh_Whole_hippocampal_body_mm3"]),
        "Hippocampal_tail": (["lh_Hippocampal_tail_mm3"], ["rh_Hippocampal_tail_mm3"]),
        "CA1_Sub_head": (["lh_CA1-head_mm3", "lh_subiculum-head_mm3"], ["rh_CA1-head_mm3", "rh_subiculum-head_mm3"]),
        "CA1_Sub_body": (["lh_CA1-body_mm3", "lh_subiculum-body_mm3"], ["rh_CA1-body_mm3", "rh_subiculum-body_mm3"]),
        "CA1_Sub_total": (
            ["lh_CA1-head_mm3", "lh_CA1-body_mm3", "lh_subiculum-head_mm3", "lh_subiculum-body_mm3"],
            ["rh_CA1-head_mm3", "rh_CA1-body_mm3", "rh_subiculum-head_mm3", "rh_subiculum-body_mm3"],
        ),
        "CA1_total": (["lh_CA1-head_mm3", "lh_CA1-body_mm3"], ["rh_CA1-head_mm3", "rh_CA1-body_mm3"]),
        "Subiculum_total": (["lh_subiculum-head_mm3", "lh_subiculum-body_mm3"], ["rh_subiculum-head_mm3", "rh_subiculum-body_mm3"]),
        "Presubiculum_head": (["lh_presubiculum-head_mm3"], ["rh_presubiculum-head_mm3"]),
        "Presubiculum_body": (["lh_presubiculum-body_mm3"], ["rh_presubiculum-body_mm3"]),
        "Presubiculum_total": (["lh_presubiculum-head_mm3", "lh_presubiculum-body_mm3"], ["rh_presubiculum-head_mm3", "rh_presubiculum-body_mm3"]),
        "CA4_DG_head": (["lh_CA4-head_mm3", "lh_GC-ML-DG-head_mm3"], ["rh_CA4-head_mm3", "rh_GC-ML-DG-head_mm3"]),
        "CA4_DG_body": (["lh_CA4-body_mm3", "lh_GC-ML-DG-body_mm3"], ["rh_CA4-body_mm3", "rh_GC-ML-DG-body_mm3"]),
        "CA4_DG_total": (
            ["lh_CA4-head_mm3", "lh_CA4-body_mm3", "lh_GC-ML-DG-head_mm3", "lh_GC-ML-DG-body_mm3"],
            ["rh_CA4-head_mm3", "rh_CA4-body_mm3", "rh_GC-ML-DG-head_mm3", "rh_GC-ML-DG-body_mm3"],
        ),
        "CA23DG_FS7_matchHHR": (
            ["lh_CA3-head_mm3", "lh_CA3-body_mm3", "lh_CA4-head_mm3", "lh_CA4-body_mm3", "lh_GC-ML-DG-head_mm3", "lh_GC-ML-DG-body_mm3"],
            ["rh_CA3-head_mm3", "rh_CA3-body_mm3", "rh_CA4-head_mm3", "rh_CA4-body_mm3", "rh_GC-ML-DG-head_mm3", "rh_GC-ML-DG-body_mm3"],
        ),
        "CA3_CA4_control": (
            ["lh_CA3-head_mm3", "lh_CA3-body_mm3", "lh_CA4-head_mm3", "lh_CA4-body_mm3"],
            ["rh_CA3-head_mm3", "rh_CA3-body_mm3", "rh_CA4-head_mm3", "rh_CA4-body_mm3"],
        ),
        "Molecular_layer_total": (
            ["lh_molecular_layer_HP-head_mm3", "lh_molecular_layer_HP-body_mm3"],
            ["rh_molecular_layer_HP-head_mm3", "rh_molecular_layer_HP-body_mm3"],
        ),
        "Parasubiculum_unrel": (["lh_parasubiculum_mm3"], ["rh_parasubiculum_mm3"]),
    }
    names = []
    for k, (lc, rc) in modules.items():
        out[k] = bi(lc, rc)
        names.append(k)
    # Also add ratio: CA1_Sub_head / Hippocampal_tail (dimensionless anterior disproportion index)
    out["Ratio_CA1SubHead_to_Tail"] = out["CA1_Sub_head"] / out["Hippocampal_tail"]
    names.append("Ratio_CA1SubHead_to_Tail")
    return out, names


def load_sex_tables() -> dict[str, pd.DataFrame]:
    # ADNI: PTGENDER (1=Male, 2=Female)
    ptdem = pd.read_csv(BASE / "ADNI_demo/PTDEMOG_18Dec2026.csv", usecols=["PTID", "PTGENDER"], low_memory=False)
    ptdem = ptdem.dropna(subset=["PTGENDER"]).drop_duplicates("PTID")
    ptdem["participant_id"] = "sub-ADNI" + ptdem["PTID"].str.replace("_", "", regex=False)
    ptdem["female"] = (pd.to_numeric(ptdem["PTGENDER"], errors="coerce") == 2).astype(float)

    # MCSA: Male (0=No -> female=1, 1=Yes -> female=0)
    mcsa = pd.read_csv(BASE / "MCSA_demo/MCSA_Data_18Dec2026.csv", usecols=["MCSA_ID", "Male"], low_memory=False)
    mcsa = mcsa.dropna(subset=["Male"]).drop_duplicates("MCSA_ID")
    mcsa["participant_id"] = "sub-" + mcsa["MCSA_ID"].str.replace("_", "", regex=False)
    mcsa["female"] = (pd.to_numeric(mcsa["Male"], errors="coerce") == 0).astype(float)

    # HABS-HD: ID_GENDER (check coding! 0/1 or 1/2)
    hdem = pd.read_csv(BASE / "HABS-HD_demo/interviewdemographics_17Dec2026.csv", usecols=["MED_ID", "ID_GENDER"], low_memory=False)
    hdem.replace([-8888, -9999, -9999.0, -8888.0], np.nan, inplace=True)
    hdem = hdem.dropna(subset=["ID_GENDER"]).drop_duplicates("MED_ID")
    print("HABS-HD ID_GENDER value counts:", hdem["ID_GENDER"].value_counts().to_dict())
    hdem["participant_id"] = "sub-HABS" + hdem["MED_ID"].astype(int).astype(str)
    # Use ID_GENDER directly as numeric binary sex covariate (0 vs 1)
    hdem["female"] = pd.to_numeric(hdem["ID_GENDER"], errors="coerce")

    return {
        "ADNI": ptdem[["participant_id", "female"]],
        "MCSA": mcsa[["participant_id", "female"]],
        "HABS-HD": hdem[["participant_id", "female"]],
    }


def run_feasibility_abeta():
    print("=" * 85)
    print("PART A: FEASIBILITY DESCRIPTIVE AUDIT — Aβ+ vs Aβ− IN CN >=70 YR (AND ALL-AGE CN)")
    print("=" * 85)

    sl = pd.read_csv(OUT_DIR / "abeta_scanner_audit_scanlevel.csv", low_memory=False)
    sex_map = load_sex_tables()

    vol_files = {
        "ADNI": BASE / "ADNI_hippocampal_subfield_volumes_all.csv",
        "MCSA": BASE / "MCSA_hippocampal_subfield_volumes.csv",
        "HABS-HD": BASE / "HABS-HD_hippocampal_subfield_volumes.csv",
    }

    cohorts_bl = {}
    module_names = None
    for coh, vp in vol_files.items():
        vdf = pd.read_csv(vp)
        vdf, module_names = add_dual_axis_modules(vdf)
        sub_sl = sl[sl["cohort"] == coh].copy()
        m = sub_sl.merge(vdf[["participant_id", "visit", "eTIV_mm3"] + module_names], on=["participant_id", "visit"], how="inner")
        m = m.merge(sex_map[coh], on="participant_id", how="left")
        # Baseline scan per subject (earliest mri_date, tie-break visit)
        m["mri_date_sort"] = m["mri_date"].fillna("9999-99-99")
        # For HABS-HD sort by VISIT_ID order first
        if coh == "HABS-HD":
            v_ord = {"ses-Baseline": 1, "ses-Month24followup": 2, "ses-Month48followup": 3, "ses-Month72followup": 4}
            m["v_ord"] = m["visit"].map(v_ord).fillna(99)
            bl = m.sort_values(["participant_id", "v_ord", "mri_date_sort"]).drop_duplicates("participant_id", keep="first").copy()
        else:
            bl = m.sort_values(["participant_id", "mri_date_sort", "visit"]).drop_duplicates("participant_id", keep="first").copy()
        # Scanner categorical label for OLS adjustment
        if coh == "ADNI":
            bl["scanner_cat"] = bl["scanner_manufacturer"].fillna("Missing").astype(str)
        elif coh == "MCSA":
            bl["scanner_cat"] = bl["scanner_manufacturer"].fillna("Missing").astype(str)
        else:
            bl["scanner_cat"] = bl["scanner_model"].fillna("Missing").astype(str)
        cohorts_bl[coh] = bl
        print(
            f"Loaded {coh}: baseline n={len(bl)}, female_missing={int(bl['female'].isna().sum())}, "
            f"baseline CN n={int((bl['is_cn']==True).sum())}, baseline CN >=70 n={int(((bl['is_cn']==True)&(bl['age_at_mri']>=70)).sum())}"
        )

    # Define scenarios (Primary + Sensitivities)
    scenarios = [
        ("Primary_Official_12m_CN70plus", "age>=70", 366.0, "official"),
        ("AllAge_Official_12m_CN", "all_age", 366.0, "official"),
        ("Sens_CL20_12m_CN70plus", "age>=70", 366.0, "cl20"),
        ("Sens_Official_24m_CN70plus", "age>=70", 731.0, "official"),
        ("Sens_CL25_12m_CN70plus", "age>=70", 366.0, "cl25"),
        ("Sens_StrictCL12vs25_12m_CN70plus", "age>=70", 366.0, "strict12_25"),
    ]

    all_rows = []
    ref_shift_rows = []

    for sc_name, age_mode, max_days, ab_rule in scenarios:
        # Collect per-cohort stats for meta-analysis
        meta_buf = {r: {"g": [], "se_g": [], "adj_d": [], "se_adj_d": []} for r in module_names}

        for coh in ["ADNI", "MCSA", "HABS-HD"]:
            bl = cohorts_bl[coh].copy()
            # Filter CN + age + window
            mask = (bl["is_cn"] == True) & (bl["abeta_abs_gap_days"] <= max_days)
            if age_mode == "age>=70":
                mask = mask & (bl["age_at_mri"] >= 70.0)
            sub = bl[mask].copy()

            if ab_rule == "official":
                sub = sub[sub["abeta_status"].isin([0, 1])].copy()
                sub["ab_pos"] = sub["abeta_status"].astype(int)
            elif ab_rule == "cl20":
                sub = sub[sub["abeta_centiloid"].notna()].copy()
                sub["ab_pos"] = (sub["abeta_centiloid"] >= 20.0).astype(int)
            elif ab_rule == "cl25":
                sub = sub[sub["abeta_centiloid"].notna()].copy()
                sub["ab_pos"] = (sub["abeta_centiloid"] >= 25.0).astype(int)
            elif ab_rule == "strict12_25":
                sub = sub[sub["abeta_centiloid"].notna() & ((sub["abeta_centiloid"] < 12.0) | (sub["abeta_centiloid"] >= 25.0))].copy()
                sub["ab_pos"] = (sub["abeta_centiloid"] >= 25.0).astype(int)

            n_neg = int((sub["ab_pos"] == 0).sum())
            n_pos = int((sub["ab_pos"] == 1).sum())
            pos_rate = n_pos / (n_neg + n_pos) * 100.0 if (n_neg + n_pos) > 0 else np.nan
            age_neg = float(sub.loc[sub["ab_pos"] == 0, "age_at_mri"].mean())
            age_pos = float(sub.loc[sub["ab_pos"] == 1, "age_at_mri"].mean())

            # Empirical reference shift check (Primary & CL20 in >=70 yr): All-CN (clinical HC) vs Aβ- CN
            if sc_name in ("Primary_Official_12m_CN70plus", "Sens_CL20_12m_CN70plus", "Sens_Official_24m_CN70plus"):
                for roi in ["Whole_hippocampus", "Whole_head", "Whole_body", "Hippocampal_tail", "CA1_Sub_head", "CA1_Sub_total", "Presubiculum_head", "CA4_DG_total"]:
                    # Residualize by eTIV (Jacobs 2020) on Aβ- CN
                    neg_df = sub[sub["ab_pos"] == 0]
                    slp, _ = np.polyfit(neg_df["eTIV_mm3"], neg_df[roi], 1)
                    etiv_bar = float(neg_df["eTIV_mm3"].mean())
                    v_all = sub[roi] - slp * (sub["eTIV_mm3"] - etiv_bar)
                    v_neg = neg_df[roi] - slp * (neg_df["eTIV_mm3"] - etiv_bar)
                    v_pos = sub.loc[sub["ab_pos"] == 1, roi] - slp * (sub.loc[sub["ab_pos"] == 1, "eTIV_mm3"] - etiv_bar)
                    p25_neg = float(np.percentile(v_neg, 2.5))
                    p50_neg = float(np.percentile(v_neg, 5.0))
                    p25_all = float(np.percentile(v_all, 2.5))
                    p50_all = float(np.percentile(v_all, 5.0))
                    # How many Aβ+ fall below Aβ- 5th percentile vs clinical All-CN 5th percentile?
                    det5_pure = float((v_pos < p50_neg).mean() * 100.0)
                    det5_clin = float((v_pos < p50_all).mean() * 100.0)
                    det25_pure = float((v_pos < p25_neg).mean() * 100.0)
                    det25_clin = float((v_pos < p25_all).mean() * 100.0)
                    ref_shift_rows.append({
                        "scenario": sc_name, "cohort": coh, "roi": roi,
                        "n_all_cn": len(sub), "n_aneg": n_neg, "n_apos": n_pos, "apos_pct": round(pos_rate, 1),
                        "mean_aneg_etiv_adj": round(float(v_neg.mean()), 1),
                        "mean_allcn_etiv_adj": round(float(v_all.mean()), 1),
                        "mean_shift_mm3": round(float(v_all.mean() - v_neg.mean()), 1),
                        "p5_aneg": round(p50_neg, 1), "p5_allcn": round(p50_all, 1),
                        "p5_shift_mm3": round(p50_all - p50_neg, 1),
                        "p2_5_aneg": round(p25_neg, 1), "p2_5_allcn": round(p25_all, 1),
                        "p2_5_shift_mm3": round(p25_all - p25_neg, 1),
                        "apos_below_p5_pure_pct": round(det5_pure, 1),
                        "apos_below_p5_clin_pct": round(det5_clin, 1),
                        "apos_below_p2_5_pure_pct": round(det25_pure, 1),
                        "apos_below_p2_5_clin_pct": round(det25_clin, 1),
                    })

            # Per-ROI stats
            coh_rows = []
            for roi in module_names:
                x_pos = sub.loc[sub["ab_pos"] == 1, roi].to_numpy(dtype=float)
                x_neg = sub.loc[sub["ab_pos"] == 0, roi].to_numpy(dtype=float)
                d_raw, g_raw, se_g_raw, p_raw = cohens_d_hedges_g(x_pos, x_neg)

                # eTIV-residualized (Jacobs 2020, slope fitted in Aβ- CN)
                if roi == "Ratio_CA1SubHead_to_Tail":
                    d_etiv, g_etiv, se_g_etiv, p_etiv = d_raw, g_raw, se_g_raw, p_raw
                    cov_num = ["age_at_mri", "female"]
                else:
                    neg_sub = sub[sub["ab_pos"] == 0].dropna(subset=["eTIV_mm3", roi])
                    slp, _ = np.polyfit(neg_sub["eTIV_mm3"], neg_sub[roi], 1)
                    etiv_m = float(neg_sub["eTIV_mm3"].mean())
                    y_res = sub[roi] - slp * (sub["eTIV_mm3"] - etiv_m)
                    d_etiv, g_etiv, se_g_etiv, p_etiv = cohens_d_hedges_g(
                        y_res[sub["ab_pos"] == 1].to_numpy(dtype=float),
                        y_res[sub["ab_pos"] == 0].to_numpy(dtype=float),
                    )
                    cov_num = ["age_at_mri", "female", "eTIV_mm3"]

                beta_mm3, pct_diff, adj_d, se_adj_d, p_adj = ols_adjusted_effect(
                    sub, roi, "ab_pos", cov_num=cov_num, cov_cat=["scanner_cat"]
                )
                meta_buf[roi]["g"].append(g_etiv)
                meta_buf[roi]["se_g"].append(se_g_etiv)
                meta_buf[roi]["adj_d"].append(adj_d)
                meta_buf[roi]["se_adj_d"].append(se_adj_d)

                coh_rows.append({
                    "scenario": sc_name, "cohort": coh, "roi": roi,
                    "n_aneg": n_neg, "n_apos": n_pos, "apos_pct": round(pos_rate, 1),
                    "age_aneg_mean": round(age_neg, 2), "age_apos_mean": round(age_pos, 2),
                    "raw_mean_aneg": round(float(np.nanmean(x_neg)), 2),
                    "raw_sd_aneg": round(float(np.nanstd(x_neg, ddof=1)), 2),
                    "raw_mean_apos": round(float(np.nanmean(x_pos)), 2),
                    "raw_sd_apos": round(float(np.nanstd(x_pos, ddof=1)), 2),
                    "d_raw": round(d_raw, 4), "p_raw": p_raw,
                    "d_etiv_res": round(d_etiv, 4), "g_etiv_res": round(g_etiv, 4), "p_etiv_res": p_etiv,
                    "ols_beta_mm3": round(beta_mm3, 2),
                    "ols_pct_diff": round(pct_diff, 2),
                    "ols_adj_d": round(adj_d, 4),
                    "ols_se_adj_d": round(se_adj_d, 4),
                    "ols_p": p_adj,
                })

            # BH-FDR across the ROIs within each (scenario, cohort)
            q_vals = bh_fdr([r["ols_p"] for r in coh_rows])
            for r, q in zip(coh_rows, q_vals):
                r["ols_fdr_q"] = q
            all_rows.extend(coh_rows)

        # 3-cohort random-effects meta-analysis
        meta_rows = []
        for roi in module_names:
            m_g, se_mg, p_mg, i2_g = inv_var_meta(meta_buf[roi]["g"], meta_buf[roi]["se_g"])
            m_ad, se_mad, p_mad, i2_ad = inv_var_meta(meta_buf[roi]["adj_d"], meta_buf[roi]["se_adj_d"])
            meta_rows.append({
                "scenario": sc_name, "cohort": "META_3COHORT", "roi": roi,
                "n_aneg": sum(r["n_aneg"] for r in all_rows if r["scenario"] == sc_name and r["roi"] == roi),
                "n_apos": sum(r["n_apos"] for r in all_rows if r["scenario"] == sc_name and r["roi"] == roi),
                "apos_pct": np.nan,
                "age_aneg_mean": np.nan, "age_apos_mean": np.nan,
                "raw_mean_aneg": np.nan, "raw_sd_aneg": np.nan,
                "raw_mean_apos": np.nan, "raw_sd_apos": np.nan,
                "d_raw": np.nan, "p_raw": np.nan,
                "d_etiv_res": np.nan,
                "g_etiv_res": round(m_g, 4) if np.isfinite(m_g) else np.nan,
                "p_etiv_res": p_mg,
                "ols_beta_mm3": np.nan, "ols_pct_diff": np.nan,
                "ols_adj_d": round(m_ad, 4) if np.isfinite(m_ad) else np.nan,
                "ols_se_adj_d": round(se_mad, 4) if np.isfinite(se_mad) else np.nan,
                "ols_p": p_mad,
                "meta_I2_pct": round(i2_ad, 1) if np.isfinite(i2_ad) else np.nan,
            })
        q_m = bh_fdr([r["ols_p"] for r in meta_rows])
        for r, q in zip(meta_rows, q_m):
            r["ols_fdr_q"] = q
        all_rows.extend(meta_rows)

    stats_df = pd.DataFrame(all_rows)
    shift_df = pd.DataFrame(ref_shift_rows)

    stats_out = OUT_DIR / "feasibility_abeta_cn70plus_stats.csv"
    shift_out = OUT_DIR / "feasibility_ref_shift_cn70plus.csv"
    stats_df.to_csv(stats_out, index=False, encoding="utf-8-sig")
    shift_df.to_csv(shift_out, index=False, encoding="utf-8-sig")

    # Print crisp highlights for primary scenario
    print("\n--- PRIMARY SCENARIO: Baseline CN >=70 yr (Official Aβ status, ±12m) ---")
    p1 = stats_df[stats_df["scenario"] == "Primary_Official_12m_CN70plus"]
    key_rois = [
        "Whole_hippocampus", "Whole_head", "Whole_body", "Hippocampal_tail",
        "CA1_Sub_head", "CA1_Sub_body", "CA1_Sub_total", "CA1_total", "Subiculum_total",
        "Presubiculum_head", "Presubiculum_body", "Presubiculum_total",
        "CA4_DG_head", "CA4_DG_body", "CA4_DG_total", "CA23DG_FS7_matchHHR",
        "CA3_CA4_control", "Molecular_layer_total", "Parasubiculum_unrel", "Ratio_CA1SubHead_to_Tail"
    ]
    for coh in ["ADNI", "MCSA", "HABS-HD", "META_3COHORT"]:
        sub = p1[(p1["cohort"] == coh) & (p1["roi"].isin(key_rois))]
        n0 = int(sub["n_aneg"].iloc[0])
        n1 = int(sub["n_apos"].iloc[0])
        print(f"\n[{coh}] Aβ-={n0}, Aβ+={n1} (age Aβ-={sub['age_aneg_mean'].iloc[0]}, Aβ+={sub['age_apos_mean'].iloc[0]})")
        for _, r in sub.iterrows():
            print(
                f"  {r['roi']:24s} | d_etiv={r['g_etiv_res']:+.3f} | adj_d={r['ols_adj_d']:+.3f} "
                f"(pct={r['ols_pct_diff']:+.2f}%, p={r['ols_p']:.4g}, q={r['ols_fdr_q']:.4g})"
            )

    print("\n--- META_3COHORT ACROSS ALL 6 SCENARIOS (Selected Dual-Axis ROIs) ---")
    for sc in [s[0] for s in scenarios]:
        sub = stats_df[(stats_df["scenario"] == sc) & (stats_df["cohort"] == "META_3COHORT") & (stats_df["roi"].isin(["Whole_hippocampus", "Whole_head", "Whole_body", "Hippocampal_tail", "CA1_Sub_head", "Presubiculum_head", "CA4_DG_total"]))]
        n0, n1 = int(sub["n_aneg"].iloc[0]), int(sub["n_apos"].iloc[0])
        parts = [f"{r['roi']}={r['ols_adj_d']:+.3f}(p={r['ols_p']:.3g})" for _, r in sub.iterrows()]
        print(f"  {sc:34s} [Aβ-={n0:4d}, Aβ+={n1:3d}]: " + " | ".join(parts))

    print("\n--- REFERENCE SHIFT IN >=70 YR CN (All-CN vs Aβ- CN, eTIV-residualized) ---")
    sh_p = shift_df[(shift_df["scenario"] == "Primary_Official_12m_CN70plus") & (shift_df["roi"].isin(["Whole_hippocampus", "Whole_head", "CA1_Sub_head", "Hippocampal_tail"]))]
    print(sh_p[["cohort", "roi", "apos_pct", "mean_shift_mm3", "p5_shift_mm3", "p2_5_shift_mm3", "apos_below_p5_pure_pct", "apos_below_p5_clin_pct"]].to_string(index=False))

    return cohorts_bl


def run_hhr_audit(habshd_bl: pd.DataFrame):
    print("\n" + "=" * 85)
    print("PART B: HABS-HD HHR (HIGH-RES CORONAL T2 ASHS) READ-ONLY AUDIT & T1-FS7 CONCORDANCE")
    print("=" * 85)
    hd_dir = BASE / "HABS-HD_demo"
    hhr_xl = pd.ExcelFile(hd_dir / "HABS_HD_RP_8_HHR_data_BraskieLab_20260501.xlsx")

    inc_frames, exc_frames, pend_frames = [], [], []
    sheet_summary = []
    for s in hhr_xl.sheet_names:
        d = pd.read_excel(hhr_xl, sheet_name=s)
        kind = "Inclusion" if "Inclusion" in s else ("Exclusion" if "Exclusion" in s else "Pending")
        n_id = pd.to_numeric(d["Med_ID"], errors="coerce").dropna().nunique() if "Med_ID" in d.columns else 0
        sheet_summary.append({"sheet": s, "kind": kind, "rows": len(d), "unique_Med_ID": int(n_id)})
        d["_sheet"] = s
        if kind == "Inclusion":
            inc_frames.append(d)
        elif kind == "Exclusion":
            exc_frames.append(d)
        else:
            pend_frames.append(d)

    inc = pd.concat(inc_frames, ignore_index=True)
    exc = pd.concat(exc_frames, ignore_index=True)
    inc["MED_ID"] = pd.to_numeric(inc["Med_ID"], errors="coerce").astype("Int64")
    inc["tp_norm"] = inc["Time_point_MRI"].astype(str).str.strip().str.lower()
    print("HHR Sheet Summary:")
    for r in sheet_summary:
        print(f"  {r['sheet']:25s} | {r['kind']:10s} | rows={r['rows']:4d} | unique_Med_ID={r['unique_Med_ID']:4d}")
    print(f"HHR Total Inclusion: {len(inc)} rows / {inc['MED_ID'].nunique()} unique Med_ID")
    print(f"HHR Total Exclusion: {len(exc)} rows | Pending: {sum(len(x) for x in pend_frames)} rows")
    if "Exclusion Category" in exc.columns:
        print("HHR Exclusion Category top values:", exc["Exclusion Category"].value_counts(dropna=False).head(15).to_dict())
    print("HHR Inclusion Scanner_MRI:", inc["Scanner_MRI"].value_counts(dropna=False).to_dict())
    print("HHR Inclusion Time_point_MRI:", inc["tp_norm"].value_counts(dropna=False).to_dict())
    print("HHR Slices_seg_L summary:", inc["Slices_seg_L"].describe().to_dict())
    print("HHR Missing values in volume cols:", inc[["CA1_L_volume", "CA1_R_volume", "SUB_L_volume", "SUB_R_volume", "CA23DG_L_volume", "CA23DG_R_volume", "Slices_seg_L", "Slices_seg_R"]].isna().sum().to_dict())

    # Overlap with HABS-HD FreeSurfer 7 T1 subfield CSV
    fs7 = pd.read_csv(BASE / "HABS-HD_hippocampal_subfield_volumes.csv")
    fs7["MED_ID"] = fs7["participant_id"].str.replace("sub-HABS", "", regex=False).astype(int)
    vmap = {"ses-Baseline": "scan1", "ses-Month24followup": "scan2", "ses-Month48followup": "scan3", "ses-Month72followup": "scan4"}
    fs7["tp_norm"] = fs7["visit"].map(vmap)

    # Derived FS7 equivalents for BOTH exact body-only match (per BraskieLab HHR Protocol pp.3-6)
    # and naive Head+Body match
    fs7["FS7_CA1_body_L"] = fs7["lh_CA1-body_mm3"]
    fs7["FS7_CA1_body_R"] = fs7["rh_CA1-body_mm3"]
    fs7["FS7_SUB_body_L"] = fs7["lh_subiculum-body_mm3"]
    fs7["FS7_SUB_body_R"] = fs7["rh_subiculum-body_mm3"]
    fs7["FS7_CA23DG_body_L"] = fs7["lh_CA3-body_mm3"] + fs7["lh_CA4-body_mm3"] + fs7["lh_GC-ML-DG-body_mm3"]
    fs7["FS7_CA23DG_body_R"] = fs7["rh_CA3-body_mm3"] + fs7["rh_CA4-body_mm3"] + fs7["rh_GC-ML-DG-body_mm3"]
    fs7["FS7_CA1_body_bi"] = 0.5 * (fs7["FS7_CA1_body_L"] + fs7["FS7_CA1_body_R"])
    fs7["FS7_SUB_body_bi"] = 0.5 * (fs7["FS7_SUB_body_L"] + fs7["FS7_SUB_body_R"])
    fs7["FS7_CA23DG_body_bi"] = 0.5 * (fs7["FS7_CA23DG_body_L"] + fs7["FS7_CA23DG_body_R"])
    fs7["FS7_CA1SUB_body_bi"] = 0.5 * (fs7["FS7_CA1_body_L"] + fs7["FS7_CA1_body_R"] + fs7["FS7_SUB_body_L"] + fs7["FS7_SUB_body_R"])

    fs7["FS7_CA1_L"] = fs7["lh_CA1-head_mm3"] + fs7["lh_CA1-body_mm3"]
    fs7["FS7_CA1_R"] = fs7["rh_CA1-head_mm3"] + fs7["rh_CA1-body_mm3"]
    fs7["FS7_SUB_L"] = fs7["lh_subiculum-head_mm3"] + fs7["lh_subiculum-body_mm3"]
    fs7["FS7_SUB_R"] = fs7["rh_subiculum-head_mm3"] + fs7["rh_subiculum-body_mm3"]
    fs7["FS7_CA23DG_L"] = (
        fs7["lh_CA3-head_mm3"] + fs7["lh_CA3-body_mm3"] +
        fs7["lh_CA4-head_mm3"] + fs7["lh_CA4-body_mm3"] +
        fs7["lh_GC-ML-DG-head_mm3"] + fs7["lh_GC-ML-DG-body_mm3"]
    )
    fs7["FS7_CA23DG_R"] = (
        fs7["rh_CA3-head_mm3"] + fs7["rh_CA3-body_mm3"] +
        fs7["rh_CA4-head_mm3"] + fs7["rh_CA4-body_mm3"] +
        fs7["rh_GC-ML-DG-head_mm3"] + fs7["rh_GC-ML-DG-body_mm3"]
    )
    fs7["FS7_CA1SUB_bi"] = 0.5 * (fs7["FS7_CA1_L"] + fs7["FS7_CA1_R"] + fs7["FS7_SUB_L"] + fs7["FS7_SUB_R"])
    fs7["FS7_CA1_bi"] = 0.5 * (fs7["FS7_CA1_L"] + fs7["FS7_CA1_R"])
    fs7["FS7_SUB_bi"] = 0.5 * (fs7["FS7_SUB_L"] + fs7["FS7_SUB_R"])
    fs7["FS7_CA23DG_bi"] = 0.5 * (fs7["FS7_CA23DG_L"] + fs7["FS7_CA23DG_R"])

    inc_dedup = inc.drop_duplicates(["MED_ID", "tp_norm"]).copy()
    inc_dedup["HHR_CA1_bi"] = 0.5 * (inc_dedup["CA1_L_volume"] + inc_dedup["CA1_R_volume"])
    inc_dedup["HHR_SUB_bi"] = 0.5 * (inc_dedup["SUB_L_volume"] + inc_dedup["SUB_R_volume"])
    inc_dedup["HHR_CA23DG_bi"] = 0.5 * (inc_dedup["CA23DG_L_volume"] + inc_dedup["CA23DG_R_volume"])
    inc_dedup["HHR_CA1SUB_bi"] = 0.5 * (inc_dedup["CA1_L_volume"] + inc_dedup["CA1_R_volume"] + inc_dedup["SUB_L_volume"] + inc_dedup["SUB_R_volume"])
    inc_dedup["Slices_seg_mean"] = 0.5 * (inc_dedup["Slices_seg_L"] + inc_dedup["Slices_seg_R"])

    ov = fs7.merge(inc_dedup, on=["MED_ID", "tp_norm"], how="inner")
    n_ov_scans = len(ov)
    n_ov_subj = int(ov["MED_ID"].nunique())
    n_ov_bl = int((ov["tp_norm"] == "scan1").sum())
    n_ov_long = int((ov.groupby("MED_ID")["tp_norm"].nunique() >= 2).sum())
    print(f"\nOverlap with HABS-HD T1 FS7 (7,452 scans / 4,915 subj):")
    print(f"  Matched scans: {n_ov_scans}/{len(fs7)} ({n_ov_scans/len(fs7)*100:.1f}%)")
    print(f"  Matched unique subjects: {n_ov_subj}/{fs7['MED_ID'].nunique()} ({n_ov_subj/fs7['MED_ID'].nunique()*100:.1f}%)")
    print(f"  Baseline (scan1) matched: {n_ov_bl} | Longitudinal (>=2 matched scans): {n_ov_long}")

    # T1-FS7 vs T2-ASHS concordance on baseline scan1 (independent subjects)
    # Include BOTH anatomically matched FS7 BODY-only (HHR Protocol segments body only) AND FS7 Head+Body
    ov_bl = ov[ov["tp_norm"] == "scan1"].copy()
    pairs = [
        ("BODY_CA1_L", "FS7_CA1_body_L", "CA1_L_volume", "Slices_seg_L"),
        ("BODY_CA1_R", "FS7_CA1_body_R", "CA1_R_volume", "Slices_seg_R"),
        ("BODY_CA1_bilateral", "FS7_CA1_body_bi", "HHR_CA1_bi", "Slices_seg_mean"),
        ("BODY_Subiculum_L", "FS7_SUB_body_L", "SUB_L_volume", "Slices_seg_L"),
        ("BODY_Subiculum_R", "FS7_SUB_body_R", "SUB_R_volume", "Slices_seg_R"),
        ("BODY_Subiculum_bilateral", "FS7_SUB_body_bi", "HHR_SUB_bi", "Slices_seg_mean"),
        ("BODY_CA23DG_L", "FS7_CA23DG_body_L", "CA23DG_L_volume", "Slices_seg_L"),
        ("BODY_CA23DG_R", "FS7_CA23DG_body_R", "CA23DG_R_volume", "Slices_seg_R"),
        ("BODY_CA23DG_bilateral", "FS7_CA23DG_body_bi", "HHR_CA23DG_bi", "Slices_seg_mean"),
        ("BODY_CA1_Sub_bilateral", "FS7_CA1SUB_body_bi", "HHR_CA1SUB_bi", "Slices_seg_mean"),
        ("HEADBODY_CA1_bilateral", "FS7_CA1_bi", "HHR_CA1_bi", "Slices_seg_mean"),
        ("HEADBODY_Subiculum_bilateral", "FS7_SUB_bi", "HHR_SUB_bi", "Slices_seg_mean"),
        ("HEADBODY_CA23DG_bilateral", "FS7_CA23DG_bi", "HHR_CA23DG_bi", "Slices_seg_mean"),
        ("HEADBODY_CA1_Sub_bilateral", "FS7_CA1SUB_bi", "HHR_CA1SUB_bi", "Slices_seg_mean"),
    ]
    conc_rows = []
    print("\nBaseline (scan1) T1-FS7 vs T2-ASHS Concordance:")
    for label, c1, c2, sl_col in pairs:
        sub = ov_bl[[c1, c2, "eTIV_mm3", sl_col, "Scanner_MRI"]].dropna().copy()
        r_p, p_p = stats.pearsonr(sub[c1], sub[c2])
        r_s, p_s = stats.spearmanr(sub[c1], sub[c2])
        # Partial correlation controlling eTIV_mm3 + Slices_seg + Scanner_MRI
        X = pd.concat([
            pd.Series(1.0, index=sub.index),
            (sub["eTIV_mm3"] - sub["eTIV_mm3"].mean()) / sub["eTIV_mm3"].std(),
            (sub[sl_col] - sub[sl_col].mean()) / (sub[sl_col].std() if sub[sl_col].std() > 0 else 1.0),
            pd.get_dummies(sub["Scanner_MRI"].astype(str), drop_first=True, dtype=float),
        ], axis=1).to_numpy(dtype=float)
        res1 = sub[c1].to_numpy(float) - X @ np.linalg.lstsq(X, sub[c1].to_numpy(float), rcond=None)[0]
        res2 = sub[c2].to_numpy(float) - X @ np.linalg.lstsq(X, sub[c2].to_numpy(float), rcond=None)[0]
        r_part, p_part = stats.pearsonr(res1, res2)
        conc_rows.append({
            "pair": label, "n_scan1": len(sub),
            "fs7_mean_mm3": round(float(sub[c1].mean()), 1), "hhr_mean_mm3": round(float(sub[c2].mean()), 1),
            "pearson_r": round(float(r_p), 4), "spearman_rho": round(float(r_s), 4),
            "partial_r_etiv_slices_scanner": round(float(r_part), 4),
            "total_matched_scans": n_ov_scans, "total_matched_subj": n_ov_subj,
        })
        print(f"  {label:20s} (n={len(sub):4d}): r={r_p:.3f}, rho={r_s:.3f}, partial_r={r_part:.3f} | FS7={sub[c1].mean():.0f} vs HHR={sub[c2].mean():.0f} mm3")

    # Side-by-side HHR Aβ+ vs Aβ− descriptive check in HABS-HD baseline CN >=70 yr (and All-Age CN)
    hbl = habshd_bl.copy()
    hbl["MED_ID"] = hbl["participant_id"].str.replace("sub-HABS", "", regex=False).astype(int)
    hbl["tp_norm"] = hbl["visit"].map(vmap)
    hbl = hbl.merge(
        fs7[["MED_ID", "tp_norm", "FS7_CA1_body_bi", "FS7_SUB_body_bi", "FS7_CA23DG_body_bi", "FS7_CA1SUB_body_bi"]],
        on=["MED_ID", "tp_norm"], how="left",
    )
    hbl_hhr = hbl.merge(
        inc_dedup[["MED_ID", "tp_norm", "HHR_CA1_bi", "HHR_SUB_bi", "HHR_CA23DG_bi", "HHR_CA1SUB_bi", "Slices_seg_mean"]],
        on=["MED_ID", "tp_norm"], how="inner",
    )
    hhr_ab_rows = []
    for lbl, age_cut in [("CN_70plus", 70.0), ("CN_AllAge", 0.0)]:
        cn_sub = hbl_hhr[(hbl_hhr["is_cn"] == True) & (hbl_hhr["age_at_mri"] >= age_cut) & (hbl_hhr["abeta_abs_gap_days"] <= 366.0) & (hbl_hhr["abeta_status"].isin([0, 1]))].copy()
        cn_sub["ab_pos"] = cn_sub["abeta_status"].astype(int)
        print(f"\nHABS-HD HHR (T2 ASHS BODY) vs same-subject T1-FS7 ({lbl}, official ±12m): Aβ-={int((cn_sub['ab_pos']==0).sum())}, Aβ+={int((cn_sub['ab_pos']==1).sum())}")
        for region, hhr_col, fs7_body_col, fs7_tot_col in [
            ("CA1", "HHR_CA1_bi", "FS7_CA1_body_bi", "CA1_total"),
            ("Subiculum", "HHR_SUB_bi", "FS7_SUB_body_bi", "Subiculum_total"),
            ("CA23DG", "HHR_CA23DG_bi", "FS7_CA23DG_body_bi", "CA23DG_FS7_matchHHR"),
            ("CA1+Sub", "HHR_CA1SUB_bi", "FS7_CA1SUB_body_bi", "CA1_Sub_total"),
        ]:
            # Restrict to exact non-missing HHR subjects for fair apple-to-apple comparison
            valid = cn_sub.dropna(subset=[hhr_col, fs7_body_col, fs7_tot_col, "Slices_seg_mean"]).copy()
            n0_v = int((valid["ab_pos"] == 0).sum())
            n1_v = int((valid["ab_pos"] == 1).sum())
            _, pct_h, ad_h, _, p_h = ols_adjusted_effect(valid, hhr_col, "ab_pos", ["age_at_mri", "female", "eTIV_mm3", "Slices_seg_mean"], ["scanner_cat"])
            _, pct_b, ad_b, _, p_b = ols_adjusted_effect(valid, fs7_body_col, "ab_pos", ["age_at_mri", "female", "eTIV_mm3"], ["scanner_cat"])
            _, pct_t, ad_t, _, p_t = ols_adjusted_effect(valid, fs7_tot_col, "ab_pos", ["age_at_mri", "female", "eTIV_mm3"], ["scanner_cat"])
            print(
                f"  {region:10s} (n={n0_v}/{n1_v}) | T2-HHR adj_d={ad_h:+.3f} ({pct_h:+.2f}%, p={p_h:.4g}) "
                f"| T1-Body adj_d={ad_b:+.3f} ({pct_b:+.2f}%, p={p_b:.4g}) "
                f"| T1-Head+Body adj_d={ad_t:+.3f} ({pct_t:+.2f}%, p={p_t:.4g})"
            )
            hhr_ab_rows.append({
                "subset": lbl, "region": region, "n_aneg": n0_v, "n_apos": n1_v,
                "hhr_adj_d": round(ad_h, 4), "hhr_pct_diff": round(pct_h, 2), "hhr_p": p_h,
                "fs7_body_adj_d": round(ad_b, 4), "fs7_body_pct_diff": round(pct_b, 2), "fs7_body_p": p_b,
                "fs7_headbody_adj_d": round(ad_t, 4), "fs7_headbody_pct_diff": round(pct_t, 2), "fs7_headbody_p": p_t,
            })

    # Inspect HABS-HD codebook for ID_GENDER & KING_MRI_SCALE + vascular/WMH variable availability
    print("\n--- HABS-HD Codebook / Vascular & WMH Variable Verification ---")
    cb = pd.read_csv(hd_dir / "habs_hd_codebook_17Dec2026.csv", low_memory=False)
    for kw in ["ID_GENDER", "KING_MRI_SCALE", "CDX_SCC", "CDX_CVD", "CDX_HYPERTENSION", "CDX_DIABETES"]:
        m_cb = cb[cb.astype(str).apply(lambda col: col.str.contains(kw, case=False, na=False)).any(axis=1)]
        if len(m_cb) > 0:
            print(f"  Codebook match [{kw}]:", m_cb.head(4).to_dict(orient="records"))
    # Also check exact VARDSCR of KING_MRI_SCALE in habs_hd_data_dictionary_17Dec2026.csv
    hdd = pd.read_csv(hd_dir / "habs_hd_data_dictionary_17Dec2026.csv", low_memory=False)
    km = hdd[hdd["VARNAME"].astype(str).str.upper() == "KING_MRI_SCALE"]
    print("  HABS-HD dict [KING_MRI_SCALE]:", km[["DS_NAME", "VARNAME", "VARDSCR"]].to_dict(orient="records"))
    cr = pd.read_csv(hd_dir / "clinicalreads_17Dec2026.csv", low_memory=False)
    cr.replace([-9999, -8888, "-9999", "-8888"], np.nan, inplace=True)
    print("  clinicalreads KING_MRI_SCALE value counts (all rows):", cr["KING_MRI_SCALE"].value_counts(dropna=False).to_dict())
    print("  clinicalreads CLINICALREAD_TAU_POSITIVITY value counts:", cr["CLINICALREAD_TAU_POSITIVITY"].value_counts(dropna=False).to_dict())

    # Check ADNI UCSFFSX7 for WM hypointensities (T1 WMH proxy) & HABS-HD WBV for WMH
    fs7_adni_cols = pd.read_csv(BASE / "ADNI_demo/UCSFFSX7_18Dec2026_1.csv", nrows=1).columns.tolist()
    print("  ADNI UCSFFSX7 ST77/ST78/WMH-like check (ST10CV/ST128SV/ST77SV):", [c for c in fs7_adni_cols if c in ("ST10CV", "ST77SV", "ST78SV", "ST79SV", "ST128SV", "ST127SV")])
    dd_adni = pd.read_csv(BASE / "ADNI_demo/DATADIC_18Dec2026.csv", low_memory=False)
    wmh_dd = dd_adni[(dd_adni["TBLNAME"] == "UCSFFSX7") & (dd_adni["TEXT"].astype(str).str.contains("hypointens", case=False, na=False))]
    print("  ADNI UCSFFSX7 hypointensity dict entries:", wmh_dd[["FLDNAME", "TEXT"]].head(6).to_dict(orient="records"))
    wbv_xl = pd.ExcelFile(hd_dir / "HABS_HD_RP_8_Whole_Brain_Volume_Data_BraskieLab_20260501.xlsx")
    wbv_s1 = pd.read_excel(wbv_xl, sheet_name=wbv_xl.sheet_names[0], nrows=2)
    print("  HABS-HD WBV columns:", list(wbv_s1.columns))

    pd.DataFrame(conc_rows).to_csv(OUT_DIR / "feasibility_hhr_t1_t2_overlap.csv", index=False, encoding="utf-8-sig")
    pd.DataFrame(hhr_ab_rows).to_csv(OUT_DIR / "feasibility_hhr_abeta_cn70plus.csv", index=False, encoding="utf-8-sig")
    print(f"\nSaved: {OUT_DIR / 'feasibility_hhr_t1_t2_overlap.csv'} and {OUT_DIR / 'feasibility_hhr_abeta_cn70plus.csv'}")


def run_at_descriptive_check(cohorts_bl: dict[str, pd.DataFrame]):
    """
    PART C: Read-only descriptive A/T stratification in baseline CN (All-Age and >=70 yr)
    in ADNI (UCBERKELEY_TAU_6MM; Yushkevich 2024 published ADNI3 cutoff CTX_ENTORHINAL_SUVR >= 1.239)
    and HABS-HD (PI2620; official dictionary cutoff Tennant_MsTL_taucutpoint_SUVR >= 1.26).
    Purpose: verify whether modest Aβ+ vs Aβ− difference in CN >=70 yr reflects predominance of
    Stage A (A+T−, zero atrophy / reserve) vs Stage B+ (A+T+, true atrophy).
    """
    print("\n" + "=" * 85)
    print("PART C: READ-ONLY DESCRIPTIVE A/T STRATIFICATION CHECK (ADNI & HABS-HD BASELINE CN)")
    print("=" * 85)
    rows = []
    check_rois = [
        "Whole_hippocampus", "Whole_head", "Whole_body", "Hippocampal_tail",
        "CA1_Sub_head", "CA1_Sub_body", "Presubiculum_head", "CA4_DG_body", "Ratio_CA1SubHead_to_Tail"
    ]

    # 1. ADNI tau-PET (±12m)
    tau_adni = pd.read_csv(BASE / "ADNI_demo/UCBERKELEY_TAU_6MM_18Dec2026.csv", low_memory=False)
    tau_adni["participant_id"] = "sub-ADNI" + tau_adni["PTID"].astype(str).str.replace("_", "", regex=False)
    tau_adni["tau_dt"] = pd.to_datetime(tau_adni["SCANDATE"], errors="coerce")
    tau_adni = tau_adni[tau_adni["CTX_ENTORHINAL_SUVR"].notna() & tau_adni["tau_dt"].notna()].copy()

    adni_bl = cohorts_bl["ADNI"].copy()
    adni_bl["mri_dt"] = pd.to_datetime(adni_bl["mri_date"], errors="coerce")
    adni_tau_match = []
    for pid, grp in tau_adni.groupby("participant_id"):
        sub_b = adni_bl[adni_bl["participant_id"] == pid]
        if len(sub_b) == 0:
            continue
        mdt = sub_b["mri_dt"].iloc[0]
        if pd.isna(mdt):
            continue
        gaps = (grp["tau_dt"] - mdt).abs().dt.days
        idx = gaps.idxmin()
        adni_tau_match.append({
            "participant_id": pid,
            "tau_gap_days": float(gaps.loc[idx]),
            "tau_erc": float(grp.loc[idx, "CTX_ENTORHINAL_SUVR"]),
            "tau_meta": float(grp.loc[idx, "META_TEMPORAL_SUVR"]),
            "tau_cp": float(grp.loc[idx, "CHOROID_PLEXUS_SUVR"]),
            "tau_pos": int(grp.loc[idx, "CTX_ENTORHINAL_SUVR"] >= 1.239),
        })
    adni_m = adni_bl.merge(pd.DataFrame(adni_tau_match), on="participant_id", how="inner")

    # 2. HABS-HD PI2620 tau-PET (±12m)
    hd_dir = BASE / "HABS-HD_demo"
    pi_xl = pd.ExcelFile(hd_dir / "HABS_HD_RP_8_PI2620_PET_Data_BraskieLab_20260501.xlsx")
    pi_frames = []
    for s in pi_xl.sheet_names:
        if "Inclusion" in s:
            df_s = pd.read_excel(pi_xl, sheet_name=s)
            df_s.columns = [str(c).strip() for c in df_s.columns]
            pi_frames.append(df_s)
    pi_inc = pd.concat(pi_frames, ignore_index=True)
    pi_inc["MED_ID"] = pd.to_numeric(pi_inc["Med_ID"], errors="coerce").astype("Int64")
    pi_inc["participant_id"] = "sub-HABS" + pi_inc["MED_ID"].astype(str)
    pi_inc["mri_match_norm"] = pi_inc["MRI_match"].astype(str).str.strip().str.lower()
    # Map visit to mri_match_norm
    v2m = {"ses-Baseline": "baseline", "ses-Month24followup": "month 24", "ses-Month48followup": "month 48", "ses-Month72followup": "month 72"}
    hd_bl = cohorts_bl["HABS-HD"].copy()
    hd_bl["mri_match_norm"] = hd_bl["visit"].map(v2m)
    pi_inc["abs_mo"] = pd.to_numeric(pi_inc["Month_between_MRI_PET"], errors="coerce").abs()
    tau_col = "Tennant_MsTL_taucutpoint_weighted_SUVR"
    pi_inc[tau_col] = pd.to_numeric(pi_inc[tau_col], errors="coerce")
    pi_inc["Medial_Temporal_PI2620_SUVR"] = pd.to_numeric(pi_inc["Medial_Temporal_PI2620_SUVR"], errors="coerce")
    pi_valid = pi_inc[pi_inc[tau_col].notna() & pi_inc["abs_mo"].notna()].copy()
    pi_valid = pi_valid.sort_values("abs_mo").drop_duplicates(["participant_id", "mri_match_norm"], keep="first")
    pi_valid["tau_gap_days"] = pi_valid["abs_mo"] * 30.4375
    pi_valid["tau_erc"] = pi_valid[tau_col]
    pi_valid["tau_meta"] = pi_valid["Medial_Temporal_PI2620_SUVR"]
    pi_valid["tau_pos"] = (pi_valid[tau_col] >= 1.26).astype(int)
    hd_m = hd_bl.merge(
        pi_valid[["participant_id", "mri_match_norm", "tau_gap_days", "tau_erc", "tau_meta", "tau_pos"]],
        on=["participant_id", "mri_match_norm"], how="inner",
    )

    for coh, dfm, cut_note in [
        ("ADNI", adni_m[adni_m["tau_gap_days"] <= 366.0], "CTX_ENTORHINAL_SUVR>=1.239 (Yushkevich2024)"),
        ("HABS-HD", hd_m[hd_m["tau_gap_days"] <= 366.0], "Tennant_MsTL_taucutpoint_SUVR>=1.26 (OfficialDict)"),
    ]:
        for age_lbl, age_min in [("CN_70plus", 70.0), ("CN_AllAge", 0.0)]:
            sub = dfm[(dfm["is_cn"] == True) & (dfm["age_at_mri"] >= age_min) & (dfm["abeta_abs_gap_days"] <= 366.0) & (dfm["abeta_status"].isin([0, 1]))].copy()
            sub["ab_pos"] = sub["abeta_status"].astype(int)
            sub["AT_group"] = np.where(
                (sub["ab_pos"] == 0) & (sub["tau_pos"] == 0), "A-T-",
                np.where((sub["ab_pos"] == 1) & (sub["tau_pos"] == 0), "A+T-",
                         np.where((sub["ab_pos"] == 1) & (sub["tau_pos"] == 1), "A+T+", "A-T+"))
            )
            vc = sub["AT_group"].value_counts().to_dict()
            print(f"\n[{coh} | {age_lbl} | {cut_note}] Counts: {vc}")
            for grp_cmp in ["A+T-", "A+T+", "A-T+"]:
                g_df = sub[sub["AT_group"].isin(["A-T-", grp_cmp])].copy()
                n_ref = int((g_df["AT_group"] == "A-T-").sum())
                n_tgt = int((g_df["AT_group"] == grp_cmp).sum())
                if n_tgt < 5:
                    continue
                g_df["is_tgt"] = (g_df["AT_group"] == grp_cmp).astype(int)
                parts = []
                for roi in check_rois:
                    covs = ["age_at_mri", "female"] if roi == "Ratio_CA1SubHead_to_Tail" else ["age_at_mri", "female", "eTIV_mm3"]
                    _, pct, ad, se_ad, pv = ols_adjusted_effect(g_df, roi, "is_tgt", covs, ["scanner_cat"])
                    rows.append({
                        "cohort": coh, "subset": age_lbl, "tau_cutoff": cut_note,
                        "comparison": f"{grp_cmp}_vs_A-T-", "n_ref": n_ref, "n_tgt": n_tgt,
                        "roi": roi, "ols_adj_d": round(ad, 4) if np.isfinite(ad) else np.nan,
                        "ols_pct_diff": round(pct, 2) if np.isfinite(pct) else np.nan,
                        "ols_p": pv,
                    })
                    if roi in ("Whole_hippocampus", "Whole_head", "Whole_body", "Hippocampal_tail", "CA1_Sub_head", "CA1_Sub_body"):
                        parts.append(f"{roi}={ad:+.2f}(p={pv:.3g})")
                print(f"  {grp_cmp:4s} (n={n_tgt:3d}) vs A-T- (n={n_ref:3d}): " + " | ".join(parts))

    pd.DataFrame(rows).to_csv(OUT_DIR / "feasibility_at_stratified_cn.csv", index=False, encoding="utf-8-sig")
    print(f"\nSaved: {OUT_DIR / 'feasibility_at_stratified_cn.csv'}")


def main():
    cohorts_bl = run_feasibility_abeta()
    run_hhr_audit(cohorts_bl["HABS-HD"])
    run_at_descriptive_check(cohorts_bl)


if __name__ == "__main__":
    main()
