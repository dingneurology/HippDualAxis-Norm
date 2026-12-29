#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Step 04: Build Harmonized 4-Cohort Analytic Dataset (SAP v1.0 Frozen)
Three-Cohort Harmonization: ADNI, MCSA, HABS-HD (8,497 unique subjects / 13,353 MRI scans)

Strict read-only access to all original files in <DATA_DIR>/.
All outputs written exclusively to <ANALYSIS_DIR>/data_harmonized/:
  1. harmonized_mri_scanlevel.csv         (13,353 MRI scans with dual-axis modules, Aβ, tau, plasma, vascular, HHR, scanner, QC)
  2. harmonized_baseline_subject.csv      (8,497 baseline subjects + longitudinal clinical conversion survival endpoints)
  3. harmonized_longitudinal_cognition.csv (longitudinal clinical & cognitive visits for Aim 4 LMM slopes)
  4. harmonized_dataset_audit.csv         (completeness, QC, and endpoint summary table)
"""

from __future__ import annotations

import os
from pathlib import Path
import numpy as np
import pandas as pd

BASE = Path(os.environ.get("HIPPDUALAXIS_DATA_DIR", "."))
ANALYSIS = BASE / "analysis"
OUT_DIR = ANALYSIS / "data_harmonized"
OUT_DIR.mkdir(parents=True, exist_ok=True)


def clean_habshd_missing(df: pd.DataFrame) -> pd.DataFrame:
    return df.replace([-9999, -8888, -9999.0, -8888.0, "-9999", "-8888", "-9999.0", "-8888.0"], np.nan)


def month_to_num(val) -> float:
    if pd.isna(val):
        return np.nan
    s = str(val).strip()
    if s.isdigit():
        m = int(s)
        return float(m) if 1 <= m <= 12 else np.nan
    m_map = {
        "jan": 1, "feb": 2, "mar": 3, "apr": 4, "may": 5, "jun": 6,
        "jul": 7, "aug": 8, "sep": 9, "oct": 10, "nov": 11, "dec": 12,
    }
    return float(m_map.get(s[:3].lower(), np.nan))


def ym_to_date(yr, mo) -> pd.Timestamp:
    if pd.isna(yr) or pd.isna(mo):
        return pd.NaT
    try:
        y = int(float(yr))
        m = int(float(mo))
        if 1900 <= y <= 2200 and 1 <= m <= 12:
            return pd.Timestamp(year=y, month=m, day=15)
    except Exception:
        pass
    return pd.NaT


def compute_dual_axis_volumes(df: pd.DataFrame) -> pd.DataFrame:
    out = df[["participant_id", "visit", "eTIV_mm3"]].copy()

    def add_mod(name: str, lh_cols: list[str], rh_cols: list[str], include_lr: bool = True):
        lv = sum(df[c].astype(float) for c in lh_cols)
        rv = sum(df[c].astype(float) for c in rh_cols)
        out[name] = 0.5 * (lv + rv)
        if include_lr:
            out[f"{name}_L"] = lv
            out[f"{name}_R"] = rv
            out[f"{name}_asym"] = (lv - rv) / (lv + rv)

    # 1. Core longitudinal axis (4)
    add_mod("Whole_hippocampus", ["lh_Whole_hippocampus_mm3"], ["rh_Whole_hippocampus_mm3"])
    add_mod("Whole_head", ["lh_Whole_hippocampal_head_mm3"], ["rh_Whole_hippocampal_head_mm3"])
    add_mod("Whole_body", ["lh_Whole_hippocampal_body_mm3"], ["rh_Whole_hippocampal_body_mm3"])
    add_mod("Hippocampal_tail", ["lh_Hippocampal_tail_mm3"], ["rh_Hippocampal_tail_mm3"])

    # 2. Core cytoarchitectonic x longitudinal composite modules (6)
    add_mod("CA1_Sub_head", ["lh_CA1-head_mm3", "lh_subiculum-head_mm3"], ["rh_CA1-head_mm3", "rh_subiculum-head_mm3"])
    add_mod("CA1_Sub_body", ["lh_CA1-body_mm3", "lh_subiculum-body_mm3"], ["rh_CA1-body_mm3", "rh_subiculum-body_mm3"])
    add_mod("Presubiculum_head", ["lh_presubiculum-head_mm3"], ["rh_presubiculum-head_mm3"])
    add_mod("Presubiculum_body", ["lh_presubiculum-body_mm3"], ["rh_presubiculum-body_mm3"])
    add_mod("CA4_DG_head", ["lh_CA4-head_mm3", "lh_GC-ML-DG-head_mm3"], ["rh_CA4-head_mm3", "rh_GC-ML-DG-head_mm3"])
    add_mod("CA4_DG_body", ["lh_CA4-body_mm3", "lh_GC-ML-DG-body_mm3"], ["rh_CA4-body_mm3", "rh_GC-ML-DG-body_mm3"])

    # 3. Auxiliary / sensitivity / HHR-mapping / negative-control modules
    add_mod(
        "CA1_Sub_total",
        ["lh_CA1-head_mm3", "lh_CA1-body_mm3", "lh_subiculum-head_mm3", "lh_subiculum-body_mm3"],
        ["rh_CA1-head_mm3", "rh_CA1-body_mm3", "rh_subiculum-head_mm3", "rh_subiculum-body_mm3"],
        include_lr=False,
    )
    add_mod("CA1_total", ["lh_CA1-head_mm3", "lh_CA1-body_mm3"], ["rh_CA1-head_mm3", "rh_CA1-body_mm3"], include_lr=False)
    add_mod("Subiculum_total", ["lh_subiculum-head_mm3", "lh_subiculum-body_mm3"], ["rh_subiculum-head_mm3", "rh_subiculum-body_mm3"], include_lr=False)
    add_mod("CA1_body", ["lh_CA1-body_mm3"], ["rh_CA1-body_mm3"], include_lr=False)
    add_mod("Subiculum_body", ["lh_subiculum-body_mm3"], ["rh_subiculum-body_mm3"], include_lr=False)
    add_mod("Presubiculum_total", ["lh_presubiculum-head_mm3", "lh_presubiculum-body_mm3"], ["rh_presubiculum-head_mm3", "rh_presubiculum-body_mm3"], include_lr=False)
    add_mod(
        "CA4_DG_total",
        ["lh_CA4-head_mm3", "lh_CA4-body_mm3", "lh_GC-ML-DG-head_mm3", "lh_GC-ML-DG-body_mm3"],
        ["rh_CA4-head_mm3", "rh_CA4-body_mm3", "rh_GC-ML-DG-head_mm3", "rh_GC-ML-DG-body_mm3"],
        include_lr=False,
    )
    add_mod(
        "CA23DG_body",
        ["lh_CA3-body_mm3", "lh_CA4-body_mm3", "lh_GC-ML-DG-body_mm3"],
        ["rh_CA3-body_mm3", "rh_CA4-body_mm3", "rh_GC-ML-DG-body_mm3"],
        include_lr=False,
    )
    add_mod(
        "CA23DG_total",
        ["lh_CA3-head_mm3", "lh_CA3-body_mm3", "lh_CA4-head_mm3", "lh_CA4-body_mm3", "lh_GC-ML-DG-head_mm3", "lh_GC-ML-DG-body_mm3"],
        ["rh_CA3-head_mm3", "rh_CA3-body_mm3", "rh_CA4-head_mm3", "rh_CA4-body_mm3", "rh_GC-ML-DG-head_mm3", "rh_GC-ML-DG-body_mm3"],
        include_lr=False,
    )
    add_mod(
        "CA3_CA4_total",
        ["lh_CA3-head_mm3", "lh_CA3-body_mm3", "lh_CA4-head_mm3", "lh_CA4-body_mm3"],
        ["rh_CA3-head_mm3", "rh_CA3-body_mm3", "rh_CA4-head_mm3", "rh_CA4-body_mm3"],
        include_lr=False,
    )
    add_mod(
        "Molecular_layer_total",
        ["lh_molecular_layer_HP-head_mm3", "lh_molecular_layer_HP-body_mm3"],
        ["rh_molecular_layer_HP-head_mm3", "rh_molecular_layer_HP-body_mm3"],
        include_lr=False,
    )
    add_mod("Parasubiculum_unrel", ["lh_parasubiculum_mm3"], ["rh_parasubiculum_mm3"], include_lr=False)
    out["Ratio_CA1SubHead_to_Tail"] = out["CA1_Sub_head"] / out["Hippocampal_tail"]

    # QC sum-conservation check
    head_body_tail_err = np.max(np.abs((out["Whole_head"] + out["Whole_body"] + out["Hippocampal_tail"]) - out["Whole_hippocampus"]))
    assert head_body_tail_err < 1e-2, f"Sum error too large: {head_body_tail_err}"
    return out


def nearest_date_match(
    scans: pd.DataFrame,
    other: pd.DataFrame,
    id_col: str,
    scan_dt_col: str,
    other_dt_col: str,
    value_cols: list[str],
    prefix: str,
    max_days: float | None = None,
) -> pd.DataFrame:
    """Match each scan to the nearest row in `other` by absolute day difference."""
    res_cols = [f"{prefix}_gap_days"] + [f"{prefix}_{c}" for c in value_cols]
    out_idx = scans.index
    res = pd.DataFrame(index=out_idx, columns=res_cols, dtype=object)

    oth = other.dropna(subset=[id_col, other_dt_col]).copy()
    oth_groups = {k: g for k, g in oth.groupby(id_col)}

    for idx, row in scans[[id_col, scan_dt_col]].iterrows():
        pid = row[id_col]
        sdt = row[scan_dt_col]
        if pd.isna(sdt) or pid not in oth_groups:
            continue
        g = oth_groups[pid]
        diffs = (g[other_dt_col] - sdt).abs().dt.days
        min_i = diffs.idxmin()
        gap = float(diffs.loc[min_i])
        if max_days is not None and gap > max_days:
            continue
        res.at[idx, f"{prefix}_gap_days"] = gap
        for c in value_cols:
            res.at[idx, f"{prefix}_{c}"] = g.loc[min_i, c]
    return res


def compute_survival_from_visits(
    bl_df: pd.DataFrame,
    visits_df: pd.DataFrame,
    id_col: str = "participant_id",
) -> pd.DataFrame:
    """
    Compute longitudinal clinical conversion endpoints relative to baseline MRI date:
    - For baseline CN: time to first MCI or Dementia after baseline MRI (years), else censored at last CN visit.
    - For baseline MCI: time to first Dementia after baseline MRI (years), else censored at last non-Dementia visit.
    Also counts longitudinal clinical visits & follow-up span.
    """
    out = pd.DataFrame(index=bl_df.index)
    out["n_dx_visits"] = 0
    out["dx_followup_years"] = np.nan
    out["conv_cn_to_impaired_event"] = np.nan
    out["conv_cn_to_impaired_years"] = np.nan
    out["conv_mci_to_dem_event"] = np.nan
    out["conv_mci_to_dem_years"] = np.nan

    v_clean = visits_df.dropna(subset=[id_col, "visit_dt", "dx_3cat"]).sort_values([id_col, "visit_dt"]).copy()
    v_groups = {k: g for k, g in v_clean.groupby(id_col)}

    for idx, row in bl_df[[id_col, "mri_dt", "dx_3cat"]].iterrows():
        pid = row[id_col]
        bdt = row["mri_dt"]
        bdx = row["dx_3cat"]
        if pd.isna(bdt) or pid not in v_groups:
            continue
        g = v_groups[pid].copy()
        g["t_yr"] = (g["visit_dt"] - bdt).dt.days / 365.25
        # Keep visits at or after baseline MRI (allow -0.25 yr tolerance for baseline clinical exam slightly before MRI)
        g_post = g[g["t_yr"] >= -0.25].copy()
        if len(g_post) == 0:
            continue
        out.at[idx, "n_dx_visits"] = int(len(g_post))
        max_t = float(g_post["t_yr"].max())
        out.at[idx, "dx_followup_years"] = max(0.0, max_t)

        # Require at least one follow-up visit strictly > 0.25 yr after baseline MRI for time-to-event analysis
        g_fu = g[g["t_yr"] > 0.25].copy()
        if len(g_fu) == 0:
            continue

        if bdx == "CN":
            conv = g_fu[g_fu["dx_3cat"].isin(["MCI", "Dementia"])]
            if len(conv) > 0:
                out.at[idx, "conv_cn_to_impaired_event"] = 1
                out.at[idx, "conv_cn_to_impaired_years"] = float(conv["t_yr"].iloc[0])
            else:
                out.at[idx, "conv_cn_to_impaired_event"] = 0
                out.at[idx, "conv_cn_to_impaired_years"] = float(g_fu["t_yr"].iloc[-1])
        elif bdx == "MCI":
            conv = g_fu[g_fu["dx_3cat"] == "Dementia"]
            if len(conv) > 0:
                out.at[idx, "conv_mci_to_dem_event"] = 1
                out.at[idx, "conv_mci_to_dem_years"] = float(conv["t_yr"].iloc[0])
            else:
                out.at[idx, "conv_mci_to_dem_event"] = 0
                out.at[idx, "conv_mci_to_dem_years"] = float(g_fu["t_yr"].iloc[-1])
    return out


def build_adni(sl_adni: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    print("\n--- Building ADNI ---")
    vdf = pd.read_csv(BASE / "ADNI_hippocampal_subfield_volumes_all.csv")
    vols = compute_dual_axis_volumes(vdf)
    df = sl_adni.merge(vols, on=["participant_id", "visit"], how="inner")
    df["mri_dt"] = pd.to_datetime(df["mri_date"], errors="coerce")

    # Demographics (PTDEMOG)
    pt = pd.read_csv(BASE / "ADNI_demo/PTDEMOG_18Dec2026.csv", low_memory=False)
    pt["participant_id"] = "sub-ADNI" + pt["PTID"].astype(str).str.replace("_", "", regex=False)
    pt["PTGENDER"] = pd.to_numeric(pt["PTGENDER"], errors="coerce")
    pt["PTEDUCAT"] = pd.to_numeric(pt["PTEDUCAT"], errors="coerce").replace(-4, np.nan)
    pt_sub = pt.sort_values("VISDATE").groupby("participant_id", as_index=False).agg({
        "PTGENDER": "first", "PTEDUCAT": "first", "PTRACCAT": "first", "PTETHCAT": "first"
    })
    pt_sub["female"] = np.where(pt_sub["PTGENDER"] == 2, 1.0, np.where(pt_sub["PTGENDER"] == 1, 0.0, np.nan))
    pt_sub["education_years"] = pt_sub["PTEDUCAT"]
    # Standardize race/ethnicity: PTRACCAT (5=White, 4=Black, 2=Asian, etc.), PTETHCAT (1=Hisp/Latino)
    def map_adni_eth(r):
        eth = str(r["PTETHCAT"])
        rac = str(r["PTRACCAT"])
        if eth == "1" or eth == "1.0":
            return "Hispanic"
        if rac in ("5", "5.0"):
            return "White"
        if rac in ("4", "4.0"):
            return "Black"
        if rac in ("2", "2.0"):
            return "Asian"
        return "Other"
    pt_sub["eth_group"] = pt_sub.apply(map_adni_eth, axis=1)
    df = df.merge(pt_sub[["participant_id", "female", "education_years", "eth_group"]], on="participant_id", how="left")

    # APOE (APOERES + ADNIMERGE fallback)
    ap = pd.read_csv(BASE / "ADNI_demo/APOERES_18Dec2026.csv", low_memory=False)
    ap["participant_id"] = "sub-ADNI" + ap["PTID"].astype(str).str.replace("_", "", regex=False)
    ap = ap.dropna(subset=["GENOTYPE"]).drop_duplicates("participant_id")
    ap["apoe4_count"] = ap["GENOTYPE"].astype(str).apply(lambda s: s.count("4") if "/" in s else np.nan)
    am = pd.read_csv(BASE / "ADNI_demo/ADNIMERGE_18Dec2026.csv", usecols=["PTID", "EXAMDATE", "APOE4", "mPACCdigit", "MMSE", "CDRSB", "DX"], low_memory=False)
    am["participant_id"] = "sub-ADNI" + am["PTID"].astype(str).str.replace("_", "", regex=False)
    am["am_dt"] = pd.to_datetime(am["EXAMDATE"], errors="coerce")
    am_ap = am.dropna(subset=["APOE4"]).drop_duplicates("participant_id")[["participant_id", "APOE4"]].rename(columns={"APOE4": "apoe4_am"})
    df = df.merge(ap[["participant_id", "apoe4_count"]], on="participant_id", how="left")
    df = df.merge(am_ap, on="participant_id", how="left")
    df["apoe4_count"] = df["apoe4_count"].fillna(pd.to_numeric(df["apoe4_am"], errors="coerce"))
    df["apoe4_carrier"] = np.where(df["apoe4_count"].notna(), (df["apoe4_count"] >= 1).astype(float), np.nan)
    df.drop(columns=["apoe4_am"], inplace=True)

    # Diagnosis (DXSUM), MMSE, CDR
    dx = pd.read_csv(BASE / "ADNI_demo/DXSUM_18Dec2026.csv", usecols=["PTID", "EXAMDATE", "DIAGNOSIS"], low_memory=False)
    dx["participant_id"] = "sub-ADNI" + dx["PTID"].astype(str).str.replace("_", "", regex=False)
    dx["visit_dt"] = pd.to_datetime(dx["EXAMDATE"], errors="coerce")
    dx["DIAGNOSIS"] = pd.to_numeric(dx["DIAGNOSIS"], errors="coerce")
    dx["dx_3cat"] = dx["DIAGNOSIS"].map({1: "CN", 2: "MCI", 3: "Dementia"})
    m_dx = nearest_date_match(df, dx, "participant_id", "mri_dt", "visit_dt", ["dx_3cat"], "dxm", max_days=366.0)
    df["dx_3cat"] = m_dx["dxm_dx_3cat"]
    df["is_cn"] = df["dx_3cat"] == "CN"

    cdr = pd.read_csv(BASE / "ADNI_demo/CDR_18Dec2026.csv", usecols=["PTID", "VISDATE", "CDGLOBAL", "CDRSB"], low_memory=False)
    cdr["participant_id"] = "sub-ADNI" + cdr["PTID"].astype(str).str.replace("_", "", regex=False)
    cdr["cdr_dt"] = pd.to_datetime(cdr["VISDATE"], errors="coerce")
    for c in ["CDGLOBAL", "CDRSB"]:
        cdr[c] = pd.to_numeric(cdr[c], errors="coerce").replace(-1, np.nan).replace(-4, np.nan)
    m_cdr = nearest_date_match(df, cdr, "participant_id", "mri_dt", "cdr_dt", ["CDGLOBAL", "CDRSB"], "cdr", max_days=366.0)
    df["cdr_global"] = pd.to_numeric(m_cdr["cdr_CDGLOBAL"], errors="coerce")
    df["cdr_sb"] = pd.to_numeric(m_cdr["cdr_CDRSB"], errors="coerce")

    mm = pd.read_csv(BASE / "ADNI_demo/MMSE_18Dec2026.csv", usecols=["PTID", "VISDATE", "MMSCORE"], low_memory=False)
    mm["participant_id"] = "sub-ADNI" + mm["PTID"].astype(str).str.replace("_", "", regex=False)
    mm["mm_dt"] = pd.to_datetime(mm["VISDATE"], errors="coerce")
    mm["MMSCORE"] = pd.to_numeric(mm["MMSCORE"], errors="coerce").replace(-1, np.nan).replace(-4, np.nan)
    m_mm = nearest_date_match(df, mm, "participant_id", "mri_dt", "mm_dt", ["MMSCORE"], "mm", max_days=366.0)
    df["mmse"] = pd.to_numeric(m_mm["mm_MMSCORE"], errors="coerce")

    # Cognition (ADSP_PHC_COGN + ADNIMERGE mPACCdigit)
    phc = pd.read_csv(BASE / "ADNI_demo/ADSP_PHC_COGN_18Dec2026.csv", usecols=["PTID", "EXAMDATE", "PHC_MEM", "PHC_EXF", "PHC_LAN", "PHC_VSP"], low_memory=False)
    phc["participant_id"] = "sub-ADNI" + phc["PTID"].astype(str).str.replace("_", "", regex=False)
    phc["cogn_dt"] = pd.to_datetime(phc["EXAMDATE"], errors="coerce")
    for c in ["PHC_MEM", "PHC_EXF", "PHC_LAN", "PHC_VSP"]:
        phc[c] = pd.to_numeric(phc[c], errors="coerce")
    phc["phc_global"] = phc[["PHC_MEM", "PHC_EXF", "PHC_LAN", "PHC_VSP"]].mean(axis=1)
    m_phc = nearest_date_match(df, phc, "participant_id", "mri_dt", "cogn_dt", ["PHC_MEM", "phc_global"], "cog", max_days=366.0)
    df["cogn_memory"] = pd.to_numeric(m_phc["cog_PHC_MEM"], errors="coerce")
    df["cogn_global"] = pd.to_numeric(m_phc["cog_phc_global"], errors="coerce")

    # Tau-PET (UCBERKELEY_TAU_6MM)
    tau = pd.read_csv(
        BASE / "ADNI_demo/UCBERKELEY_TAU_6MM_18Dec2026.csv",
        usecols=["PTID", "SCANDATE", "TRACER", "qc_flag", "CTX_ENTORHINAL_SUVR", "META_TEMPORAL_SUVR", "CHOROID_PLEXUS_SUVR"],
        low_memory=False,
    )
    tau["participant_id"] = "sub-ADNI" + tau["PTID"].astype(str).str.replace("_", "", regex=False)
    tau["tau_dt"] = pd.to_datetime(tau["SCANDATE"], errors="coerce")
    m_tau = nearest_date_match(
        df, tau, "participant_id", "mri_dt", "tau_dt",
        ["TRACER", "qc_flag", "CTX_ENTORHINAL_SUVR", "META_TEMPORAL_SUVR", "CHOROID_PLEXUS_SUVR"],
        "tau", max_days=731.0,
    )
    df["tau_gap_days"] = pd.to_numeric(m_tau["tau_gap_days"], errors="coerce")
    df["tau_tracer"] = m_tau["tau_TRACER"]
    df["tau_qc_flag"] = pd.to_numeric(m_tau["tau_qc_flag"], errors="coerce")
    df["tau_mtl_suvr"] = pd.to_numeric(m_tau["tau_CTX_ENTORHINAL_SUVR"], errors="coerce")
    df["tau_meta_suvr"] = pd.to_numeric(m_tau["tau_META_TEMPORAL_SUVR"], errors="coerce")
    df["tau_neo_suvr"] = np.nan
    df["tau_choroid_suvr"] = pd.to_numeric(m_tau["tau_CHOROID_PLEXUS_SUVR"], errors="coerce")
    df["tau_pos_mtl"] = np.where(df["tau_mtl_suvr"].notna(), (df["tau_mtl_suvr"] >= 1.239).astype(float), np.nan)

    # Plasma biomarkers (UPENN Fujirebio/Quanterix primary + C2N PrecivityAD2 secondary)
    up = pd.read_csv(BASE / "ADNI_demo/UPENN_PLASMA_FUJIREBIO_QUANTERIX_18Dec2026.csv", low_memory=False)
    up["participant_id"] = "sub-ADNI" + up["PTID"].astype(str).str.replace("_", "", regex=False)
    up["pl_dt"] = pd.to_datetime(up["EXAMDATE"], errors="coerce")
    for c in ["pT217_F", "AB42_AB40_F", "pT217_AB42_F", "NfL_Q", "GFAP_Q"]:
        up[c] = pd.to_numeric(up[c], errors="coerce")
        up.loc[up[c] <= 0, c] = np.nan
    m_up = nearest_date_match(df, up, "participant_id", "mri_dt", "pl_dt", ["pT217_F", "AB42_AB40_F", "NfL_Q", "GFAP_Q"], "plf", max_days=366.0)
    df["plasma_ptau217_primary"] = pd.to_numeric(m_up["plf_pT217_F"], errors="coerce")
    df["plasma_ptau217_assay"] = pd.Series(np.where(df["plasma_ptau217_primary"].notna(), "Fujirebio_Lumipulse", ""), index=df.index).replace("", np.nan)
    df["plasma_ab42_40"] = pd.to_numeric(m_up["plf_AB42_AB40_F"], errors="coerce")
    df["plasma_nfl"] = pd.to_numeric(m_up["plf_NfL_Q"], errors="coerce")
    df["plasma_gfap"] = pd.to_numeric(m_up["plf_GFAP_Q"], errors="coerce")
    df["plasma_lod_flag"] = np.nan

    c2n = pd.read_csv(BASE / "ADNI_demo/C2N_PRECIVITYAD2_PLASMA_18Dec2026.csv", low_memory=False)
    c2n["participant_id"] = "sub-ADNI" + c2n["PTID"].astype(str).str.replace("_", "", regex=False)
    c2n["c2n_dt"] = pd.to_datetime(c2n["EXAMDATE"], errors="coerce")
    c2n["pT217_npT217_C2N"] = pd.to_numeric(c2n["pT217_npT217_C2N"], errors="coerce")
    c2n["APS2_C2N"] = pd.to_numeric(c2n["APS2_C2N"], errors="coerce")
    m_c2n = nearest_date_match(df, c2n, "participant_id", "mri_dt", "c2n_dt", ["pT217_npT217_C2N", "APS2_C2N"], "c2n", max_days=366.0)
    df["plasma_c2n_ptau217_ratio"] = pd.to_numeric(m_c2n["c2n_pT217_npT217_C2N"], errors="coerce")
    df["plasma_c2n_aps2"] = pd.to_numeric(m_c2n["c2n_APS2_C2N"], errors="coerce")

    # T1 WMH proxy from UCSFFSX7 ST128SV
    fsx = pd.read_csv(BASE / "ADNI_demo/UCSFFSX7_18Dec2026_1.csv", usecols=["PTID", "EXAMDATE", "ST128SV"], low_memory=False)
    fsx["participant_id"] = "sub-ADNI" + fsx["PTID"].astype(str).str.replace("_", "", regex=False)
    fsx["fsx_dt"] = pd.to_datetime(fsx["EXAMDATE"], errors="coerce")
    fsx["ST128SV"] = pd.to_numeric(fsx["ST128SV"], errors="coerce")
    m_fsx = nearest_date_match(df, fsx, "participant_id", "mri_dt", "fsx_dt", ["ST128SV"], "wmh", max_days=180.0)
    df["t1_wmh_mm3"] = pd.to_numeric(m_fsx["wmh_ST128SV"], errors="coerce")

    # Missing vascular/metabolic cols not in ADNI tables
    for c in ["htn_flag", "dm_flag", "dyslip_flag", "stroke_flag", "cvd_mi_flag", "cvrs_sum", "bmi", "sbp", "dbp", "hachinski", "hba1c", "homa_ir", "king_mri_scale", "gds_score", "scc_flag"]:
        df[c] = np.nan

    # Site/scanner harmonization factor (ADNI: group small sites <10 scans into manufacturer pool)
    df["scanner_manufacturer"] = df["scanner_manufacturer"].fillna("Missing").astype(str)
    df["site_id"] = df["site_id"].fillna("Missing").astype(str)
    raw_site = "ADNI_" + df["scanner_manufacturer"] + "_" + df["site_id"]
    vc = raw_site.value_counts()
    df["site_scanner"] = np.where(raw_site.isin(vc[vc >= 10].index), raw_site, "ADNI_" + df["scanner_manufacturer"] + "_Pool")
    df["scanner_group"] = "ADNI_" + df["scanner_manufacturer"]
    df["is_3t_mprage_like"] = (df["scanner_manufacturer"].isin(["SIEMENS", "Siemens"]) & (pd.to_numeric(df["magnetic_field_strength"], errors="coerce") == 3.0)).astype(int)

    # Longitudinal cognition & diagnosis visits table
    cog_vis = phc[["participant_id", "cogn_dt", "PHC_MEM", "phc_global"]].rename(
        columns={"cogn_dt": "visit_dt", "PHC_MEM": "cogn_memory", "phc_global": "cogn_global"}
    ).copy()
    cog_vis["cohort"] = "ADNI"
    # Merge nearest DX onto cognitive visits
    dx_vis = dx[["participant_id", "visit_dt", "dx_3cat"]].dropna().copy()
    dx_vis["cohort"] = "ADNI"

    return df, dx_vis, cog_vis


def build_mcsa(sl_mcsa: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    print("--- Building MCSA ---")
    vdf = pd.read_csv(BASE / "MCSA_hippocampal_subfield_volumes.csv")
    vols = compute_dual_axis_volumes(vdf)
    df = sl_mcsa.merge(vols, on=["participant_id", "visit"], how="inner")
    df["mri_dt"] = pd.to_datetime(df["mri_date"], errors="coerce")
    df["visit_num"] = pd.to_numeric(df["visit"].str.extract(r"(\d+)")[0], errors="coerce")

    mc = pd.read_csv(BASE / "MCSA_demo/MCSA_Data_18Dec2026.csv", low_memory=False)
    mc["participant_id"] = "sub-" + mc["MCSA_ID"].astype(str).str.replace("_", "", regex=False)
    mc["visit_num"] = pd.to_numeric(mc["visit_num"], errors="coerce")
    mc["visit_dt"] = pd.to_datetime(mc["VisitDate"], errors="coerce")
    mc["dx_3cat"] = pd.to_numeric(mc["FCOGIMPR"], errors="coerce").map({0: "CN", 1: "MCI", 3: "Dementia"})
    mc["female"] = np.where(pd.to_numeric(mc["Male"], errors="coerce") == 0, 1.0, np.where(pd.to_numeric(mc["Male"], errors="coerce") == 1, 0.0, np.nan))
    mc["education_years"] = pd.to_numeric(mc["EDUC"], errors="coerce")
    def map_mcsa_eth(r):
        if pd.to_numeric(r["ETHNICTY"], errors="coerce") == 1:
            return "Hispanic"
        rb = pd.to_numeric(r["race_bin"], errors="coerce")
        if rb == 1:
            return "White"
        if rb == 2:
            return "NonEuropean"
        return "Other"
    mc["eth_group"] = mc.apply(map_mcsa_eth, axis=1)
    mc["apoe4_carrier"] = pd.to_numeric(mc["Any_E4"], errors="coerce")
    mc["apoe4_count"] = np.nan

    # Vascular & metabolic covariates (verified from MCSA_Data_Dictionary)
    mc["htn_flag"] = np.where(pd.to_numeric(mc["HypertensionTxGS"], errors="coerce").notna(), (pd.to_numeric(mc["HypertensionTxGS"], errors="coerce") >= 1).astype(float), np.nan)
    mc["dm_flag"] = np.where(pd.to_numeric(mc["DiabetesGS"], errors="coerce").notna(), (pd.to_numeric(mc["DiabetesGS"], errors="coerce") >= 1).astype(float), np.nan)
    mc["dyslip_flag"] = np.where(pd.to_numeric(mc["DyslipidemiaTxGS"], errors="coerce").notna(), (pd.to_numeric(mc["DyslipidemiaTxGS"], errors="coerce") >= 1).astype(float), np.nan)
    mc["stroke_flag"] = np.where(pd.to_numeric(mc["StrokeGS"], errors="coerce").notna(), (pd.to_numeric(mc["StrokeGS"], errors="coerce") >= 1).astype(float), np.nan)
    mc["cvd_mi_flag"] = np.where(pd.to_numeric(mc["MIGS"], errors="coerce").notna(), (pd.to_numeric(mc["MIGS"], errors="coerce") >= 1).astype(float), np.nan)
    mc["cvrs_sum"] = mc[["htn_flag", "dm_flag", "dyslip_flag", "stroke_flag", "cvd_mi_flag"]].sum(axis=1, min_count=3)
    mc["bmi"] = pd.to_numeric(mc["BMI"], errors="coerce")
    mc["sbp"] = pd.to_numeric(mc["SysBPAvg"], errors="coerce")
    mc["dbp"] = pd.to_numeric(mc["DiaBPAvg"], errors="coerce")
    mc["hachinski"] = pd.to_numeric(mc["HACHTOT"], errors="coerce")
    mc["gds_score"] = pd.to_numeric(mc["BDITOT"], errors="coerce")  # BDI-II depression proxy in MCSA
    mc["cdr_global"] = pd.to_numeric(mc["CDRGLOB"], errors="coerce")
    mc["cdr_sb"] = pd.to_numeric(mc["CDRSUM"], errors="coerce")
    mc["mmse"] = pd.to_numeric(mc["MMSEcalc"], errors="coerce")
    mc["cogn_memory"] = pd.to_numeric(mc["pzmemory"], errors="coerce")
    mc["cogn_global"] = pd.to_numeric(mc["pzglobal"], errors="coerce")

    keep_cols = [
        "participant_id", "visit_num", "dx_3cat", "female", "education_years", "eth_group",
        "apoe4_carrier", "apoe4_count", "cdr_global", "cdr_sb", "mmse", "cogn_memory", "cogn_global",
        "htn_flag", "dm_flag", "dyslip_flag", "stroke_flag", "cvd_mi_flag", "cvrs_sum",
        "bmi", "sbp", "dbp", "hachinski", "gds_score",
    ]
    mc_dedup = mc[keep_cols].drop_duplicates(["participant_id", "visit_num"])
    df = df.merge(mc_dedup, on=["participant_id", "visit_num"], how="left")
    df["is_cn"] = df["dx_3cat"] == "CN"

    for c in [
        "tau_gap_days", "tau_tracer", "tau_qc_flag", "tau_mtl_suvr", "tau_meta_suvr", "tau_neo_suvr",
        "tau_choroid_suvr", "tau_pos_mtl", "plasma_ptau217_primary", "plasma_ptau217_assay",
        "plasma_ab42_40", "plasma_nfl", "plasma_gfap", "plasma_lod_flag", "plasma_c2n_ptau217_ratio",
        "plasma_c2n_aps2", "t1_wmh_mm3", "hba1c", "homa_ir", "king_mri_scale", "scc_flag",
    ]:
        df[c] = np.nan

    df["scanner_manufacturer"] = df["scanner_manufacturer"].fillna("Missing").astype(str)
    df["site_scanner"] = "MCSA_" + df["scanner_manufacturer"]
    df["scanner_group"] = "MCSA_" + df["scanner_manufacturer"]
    df["is_3t_mprage_like"] = (df["scanner_manufacturer"] == "Siemens").astype(int)
    df.drop(columns=["visit_num"], inplace=True)

    dx_vis = mc[["participant_id", "visit_dt", "dx_3cat"]].dropna().copy()
    dx_vis["cohort"] = "MCSA"
    cog_vis = mc[["participant_id", "visit_dt", "cogn_memory", "cogn_global"]].dropna(subset=["visit_dt"]).copy()
    cog_vis["cohort"] = "MCSA"
    return df, dx_vis, cog_vis


def build_habshd(sl_hd: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    print("--- Building HABS-HD ---")
    hd = BASE / "HABS-HD_demo"
    vdf = pd.read_csv(BASE / "HABS-HD_hippocampal_subfield_volumes.csv")
    vols = compute_dual_axis_volumes(vdf)
    df = sl_hd.merge(vols, on=["participant_id", "visit"], how="inner")
    df["mri_dt"] = pd.to_datetime(df["mri_date"], errors="coerce")
    df["MED_ID"] = df["participant_id"].str.replace("sub-HABS", "", regex=False).astype(int)
    v2id = {"ses-Baseline": 1, "ses-Month24followup": 2, "ses-Month48followup": 3, "ses-Month72followup": 4}
    v2hhr = {"ses-Baseline": "scan1", "ses-Month24followup": "scan2", "ses-Month48followup": "scan3", "ses-Month72followup": "scan4"}
    v2tau = {"ses-Baseline": "baseline", "ses-Month24followup": "month 24", "ses-Month48followup": "month 48", "ses-Month72followup": "month 72"}
    df["VISIT_ID"] = df["visit"].map(v2id)
    df["tp_norm"] = df["visit"].map(v2hhr)
    df["mri_match_norm"] = df["visit"].map(v2tau)

    # Demographics (interviewdemographics + residence)
    dem = clean_habshd_missing(pd.read_csv(
        hd / "interviewdemographics_17Dec2026.csv",
        usecols=["MED_ID", "VISIT_ID", "VISIT_MONTH", "VISIT_YEAR", "ID_GENDER", "ETHNICITY", "OM_BMI", "OM_BP1_SYS", "OM_BP1_DIA", "OM_BP2_SYS", "OM_BP2_DIA"],
        low_memory=False,
    ))
    dem["MED_ID"] = pd.to_numeric(dem["MED_ID"], errors="coerce").astype("Int64")
    dem["VISIT_ID"] = pd.to_numeric(dem["VISIT_ID"], errors="coerce").astype("Int64")
    dem["female"] = pd.to_numeric(dem["ID_GENDER"], errors="coerce")
    dem["bmi"] = pd.to_numeric(dem["OM_BMI"], errors="coerce")
    dem["sbp"] = dem[["OM_BP1_SYS", "OM_BP2_SYS"]].apply(pd.to_numeric, errors="coerce").mean(axis=1)
    dem["dbp"] = dem[["OM_BP1_DIA", "OM_BP2_DIA"]].apply(pd.to_numeric, errors="coerce").mean(axis=1)
    dem["eth_group"] = dem["ETHNICITY"].astype(str).replace({"nan": np.nan})

    # Subject-level fallback for sex & eth_group
    dem_subj = dem.sort_values("VISIT_ID").groupby("MED_ID", as_index=False).agg({"female": "first", "eth_group": "first"})
    res = clean_habshd_missing(pd.read_csv(hd / "residence_17Dec2026.csv", usecols=["MED_ID", "VISIT_ID", "ID_EDUCATION"], low_memory=False))
    res["MED_ID"] = pd.to_numeric(res["MED_ID"], errors="coerce").astype("Int64")
    res["education_years"] = pd.to_numeric(res["ID_EDUCATION"], errors="coerce")
    res_subj = res.sort_values("VISIT_ID").groupby("MED_ID", as_index=False).agg({"education_years": "first"})

    gen = clean_habshd_missing(pd.read_csv(hd / "genomics_17Dec2026.csv", usecols=["MED_ID", "APOE4_GENOTYPE", "APOE4_POSITIVITY"], low_memory=False))
    gen["MED_ID"] = pd.to_numeric(gen["MED_ID"], errors="coerce").astype("Int64")
    gen["apoe4_carrier"] = pd.to_numeric(gen["APOE4_POSITIVITY"], errors="coerce")
    gen["apoe4_count"] = gen["APOE4_GENOTYPE"].astype(str).apply(lambda s: s.count("4") if "E" in s else np.nan)
    gen = gen.drop_duplicates("MED_ID")

    df = df.merge(dem_subj, on="MED_ID", how="left")
    df = df.merge(res_subj, on="MED_ID", how="left")
    df = df.merge(gen[["MED_ID", "apoe4_carrier", "apoe4_count"]], on="MED_ID", how="left")
    df = df.merge(dem[["MED_ID", "VISIT_ID", "bmi", "sbp", "dbp"]].drop_duplicates(["MED_ID", "VISIT_ID"]), on=["MED_ID", "VISIT_ID"], how="left")

    # Dx + Vascular consensus + SCC
    dx = clean_habshd_missing(pd.read_csv(
        hd / "dx_17Dec2026.csv",
        usecols=["MED_ID", "VISIT_ID", "VISIT_MONTH", "VISIT_YEAR", "CDX_COG", "CDX_HYPERTENSION", "CDX_DYSLIPIDEMIA", "CDX_DIABETES", "CDX_CVD", "CDX_SCC"],
        low_memory=False,
    ))
    dx["MED_ID"] = pd.to_numeric(dx["MED_ID"], errors="coerce").astype("Int64")
    dx["VISIT_ID"] = pd.to_numeric(dx["VISIT_ID"], errors="coerce").astype("Int64")
    dx["dx_3cat"] = pd.to_numeric(dx["CDX_COG"], errors="coerce").map({0: "CN", 1: "MCI", 2: "Dementia"})
    dx["htn_flag"] = pd.to_numeric(dx["CDX_HYPERTENSION"], errors="coerce")
    dx["dm_flag"] = pd.to_numeric(dx["CDX_DIABETES"], errors="coerce")
    dx["dyslip_flag"] = pd.to_numeric(dx["CDX_DYSLIPIDEMIA"], errors="coerce")
    dx["cvd_mi_flag"] = pd.to_numeric(dx["CDX_CVD"], errors="coerce")
    dx["scc_flag"] = pd.to_numeric(dx["CDX_SCC"], errors="coerce")
    dx["visit_dt"] = [ym_to_date(y, month_to_num(m)) for y, m in zip(dx["VISIT_YEAR"], dx["VISIT_MONTH"])]

    mh = clean_habshd_missing(pd.read_csv(hd / "medhistory_17Dec2026.csv", usecols=["MED_ID", "VISIT_ID", "IMH_STROKE"], low_memory=False))
    mh["MED_ID"] = pd.to_numeric(mh["MED_ID"], errors="coerce").astype("Int64")
    mh["VISIT_ID"] = pd.to_numeric(mh["VISIT_ID"], errors="coerce").astype("Int64")
    mh["stroke_flag"] = pd.to_numeric(mh["IMH_STROKE"], errors="coerce")

    df = df.merge(dx[["MED_ID", "VISIT_ID", "dx_3cat", "htn_flag", "dm_flag", "dyslip_flag", "cvd_mi_flag", "scc_flag"]].drop_duplicates(["MED_ID", "VISIT_ID"]), on=["MED_ID", "VISIT_ID"], how="left")
    df = df.merge(mh[["MED_ID", "VISIT_ID", "stroke_flag"]].drop_duplicates(["MED_ID", "VISIT_ID"]), on=["MED_ID", "VISIT_ID"], how="left")
    df["is_cn"] = df["dx_3cat"] == "CN"
    df["cvrs_sum"] = df[["htn_flag", "dm_flag", "dyslip_flag", "stroke_flag", "cvd_mi_flag"]].sum(axis=1, min_count=3)

    # CDR, MMSE, GDS, ClinicalReads (KING_MRI_SCALE), Bloodwork (HbA1c), HOMA-IR, ZScores
    cdr = clean_habshd_missing(pd.read_csv(hd / "consensuscdr_17Dec2026.csv", usecols=["MED_ID", "VISIT_ID", "CDR_GLOBAL", "CDR_SUM"], low_memory=False))
    cdr["MED_ID"] = pd.to_numeric(cdr["MED_ID"], errors="coerce").astype("Int64")
    cdr["VISIT_ID"] = pd.to_numeric(cdr["VISIT_ID"], errors="coerce").astype("Int64")
    cdr = cdr.rename(columns={"CDR_GLOBAL": "cdr_global", "CDR_SUM": "cdr_sb"}).drop_duplicates(["MED_ID", "VISIT_ID"])
    df = df.merge(cdr, on=["MED_ID", "VISIT_ID"], how="left")

    mm = clean_habshd_missing(pd.read_csv(hd / "mmse_17Dec2026.csv", usecols=["MED_ID", "VISIT_ID", "MMSE_TOTAL"], low_memory=False))
    mm["MED_ID"] = pd.to_numeric(mm["MED_ID"], errors="coerce").astype("Int64")
    mm["VISIT_ID"] = pd.to_numeric(mm["VISIT_ID"], errors="coerce").astype("Int64")
    mm = mm.rename(columns={"MMSE_TOTAL": "mmse"}).drop_duplicates(["MED_ID", "VISIT_ID"])
    df = df.merge(mm, on=["MED_ID", "VISIT_ID"], how="left")

    gds = clean_habshd_missing(pd.read_csv(hd / "gds_17Dec2026.csv", usecols=["MED_ID", "VISIT_ID", "GDS_TOTAL"], low_memory=False))
    gds["MED_ID"] = pd.to_numeric(gds["MED_ID"], errors="coerce").astype("Int64")
    gds["VISIT_ID"] = pd.to_numeric(gds["VISIT_ID"], errors="coerce").astype("Int64")
    gds = gds.rename(columns={"GDS_TOTAL": "gds_score"}).drop_duplicates(["MED_ID", "VISIT_ID"])
    df = df.merge(gds, on=["MED_ID", "VISIT_ID"], how="left")

    cr = clean_habshd_missing(pd.read_csv(hd / "clinicalreads_17Dec2026.csv", usecols=["MED_ID", "VISIT_ID", "KING_MRI_SCALE"], low_memory=False))
    cr["MED_ID"] = pd.to_numeric(cr["MED_ID"], errors="coerce").astype("Int64")
    cr["VISIT_ID"] = pd.to_numeric(cr["VISIT_ID"], errors="coerce").astype("Int64")
    cr["king_mri_scale"] = pd.to_numeric(cr["KING_MRI_SCALE"], errors="coerce")
    df = df.merge(cr[["MED_ID", "VISIT_ID", "king_mri_scale"]].drop_duplicates(["MED_ID", "VISIT_ID"]), on=["MED_ID", "VISIT_ID"], how="left")

    bw = clean_habshd_missing(pd.read_csv(hd / "bloodwork_17Dec2026.csv", usecols=["MED_ID", "VISIT_ID", "BW_HBA1C"], low_memory=False))
    bw["MED_ID"] = pd.to_numeric(bw["MED_ID"], errors="coerce").astype("Int64")
    bw["VISIT_ID"] = pd.to_numeric(bw["VISIT_ID"], errors="coerce").astype("Int64")
    bw["hba1c"] = pd.to_numeric(bw["BW_HBA1C"], errors="coerce")
    df = df.merge(bw[["MED_ID", "VISIT_ID", "hba1c"]].drop_duplicates(["MED_ID", "VISIT_ID"]), on=["MED_ID", "VISIT_ID"], how="left")

    homa = clean_habshd_missing(pd.read_csv(hd / "HOMA-IR_as_calculated_for_the_R7_biomarker_release_17Dec2026.csv", usecols=["MED_ID", "VISIT_ID", "CONCENTRATION"], low_memory=False))
    homa["MED_ID"] = pd.to_numeric(homa["MED_ID"], errors="coerce").astype("Int64")
    homa["VISIT_ID"] = pd.to_numeric(homa["VISIT_ID"], errors="coerce").astype("Int64")
    homa["homa_ir"] = pd.to_numeric(homa["CONCENTRATION"], errors="coerce")
    homa = homa.groupby(["MED_ID", "VISIT_ID"], as_index=False)["homa_ir"].mean()
    df = df.merge(homa, on=["MED_ID", "VISIT_ID"], how="left")

    zs = clean_habshd_missing(pd.read_csv(
        hd / "zscores_17Dec2026.csv",
        usecols=["MED_ID", "VISIT_ID", "VISIT_MONTH", "VISIT_YEAR", "LM2_AB_ZSCORE", "SEVLT_DR_ZSCORE", "DIGIT_SYMBOL_SUBSTITUTION_ZSCORE", "TRAILS_B_ZSCORE", "ANIMAL_ZSCORE"],
        low_memory=False,
    ))
    zs["MED_ID"] = pd.to_numeric(zs["MED_ID"], errors="coerce").astype("Int64")
    zs["VISIT_ID"] = pd.to_numeric(zs["VISIT_ID"], errors="coerce").astype("Int64")
    for c in ["LM2_AB_ZSCORE", "SEVLT_DR_ZSCORE", "DIGIT_SYMBOL_SUBSTITUTION_ZSCORE", "TRAILS_B_ZSCORE", "ANIMAL_ZSCORE"]:
        zs[c] = pd.to_numeric(zs[c], errors="coerce")
    zs["cogn_memory"] = zs[["LM2_AB_ZSCORE", "SEVLT_DR_ZSCORE"]].mean(axis=1)
    zs["cogn_global"] = zs[["LM2_AB_ZSCORE", "SEVLT_DR_ZSCORE", "DIGIT_SYMBOL_SUBSTITUTION_ZSCORE", "TRAILS_B_ZSCORE", "ANIMAL_ZSCORE"]].mean(axis=1)
    zs["visit_dt"] = [ym_to_date(y, month_to_num(m)) for y, m in zip(zs["VISIT_YEAR"], zs["VISIT_MONTH"])]
    df = df.merge(zs[["MED_ID", "VISIT_ID", "cogn_memory", "cogn_global"]].drop_duplicates(["MED_ID", "VISIT_ID"]), on=["MED_ID", "VISIT_ID"], how="left")

    # PI2620 Tau-PET
    pi_xl = pd.ExcelFile(hd / "HABS_HD_RP_8_PI2620_PET_Data_BraskieLab_20260501.xlsx")
    pi_frames = []
    for s in pi_xl.sheet_names:
        if "Inclusion" in s:
            ds = pd.read_excel(pi_xl, sheet_name=s)
            ds.columns = [str(c).strip() for c in ds.columns]
            pi_frames.append(ds)
    pi = pd.concat(pi_frames, ignore_index=True)
    pi["MED_ID"] = pd.to_numeric(pi["Med_ID"], errors="coerce").astype("Int64")
    pi["mri_match_norm"] = pi["MRI_match"].astype(str).str.strip().str.lower()
    pi["abs_mo"] = pd.to_numeric(pi["Month_between_MRI_PET"], errors="coerce").abs()
    pi["tau_mtl_suvr"] = pd.to_numeric(pi["Tennant_MsTL_taucutpoint_weighted_SUVR"], errors="coerce")
    pi["tau_meta_suvr"] = pd.to_numeric(pi["Median_Medial_Temporal_PI2620_SUVR"], errors="coerce")
    pi["tau_neo_suvr"] = pd.to_numeric(pi["Eroded_Lateral_Parietal_PI2620_SUVR"], errors="coerce")
    pi = pi.dropna(subset=["MED_ID", "tau_mtl_suvr"]).sort_values("abs_mo").drop_duplicates(["MED_ID", "mri_match_norm"], keep="first")
    pi["tau_gap_days"] = pi["abs_mo"] * 30.4375
    pi["tau_tracer"] = "PI2620"
    pi["tau_qc_flag"] = 2.0
    pi["tau_choroid_suvr"] = np.nan
    pi["tau_pos_mtl"] = (pi["tau_mtl_suvr"] >= 1.26).astype(float)
    df = df.merge(
        pi[["MED_ID", "mri_match_norm", "tau_gap_days", "tau_tracer", "tau_qc_flag", "tau_mtl_suvr", "tau_meta_suvr", "tau_neo_suvr", "tau_choroid_suvr", "tau_pos_mtl"]],
        on=["MED_ID", "mri_match_norm"], how="left",
    )

    # Plasma p-tau217 (Simoa ALZpath Advantage PLUS primary, V2 fallback), GFAP, NfL
    def load_qtrx(fname: str, assay_label: str) -> pd.DataFrame:
        q = clean_habshd_missing(pd.read_csv(hd / fname, usecols=["MED_ID", "VISIT_ID", "VALUEFLAG", "CONCENTRATION", "RELEASEDVALUE"], low_memory=False))
        q["MED_ID"] = pd.to_numeric(q["MED_ID"], errors="coerce").astype("Int64")
        q["VISIT_ID"] = pd.to_numeric(q["VISIT_ID"], errors="coerce").astype("Int64")
        q["val"] = pd.to_numeric(q["RELEASEDVALUE"], errors="coerce").fillna(pd.to_numeric(q["CONCENTRATION"], errors="coerce"))
        q = q[(q["VALUEFLAG"].astype(str).str.lower() == "in range") & (q["val"] > 0)].copy()
        agg = q.groupby(["MED_ID", "VISIT_ID"], as_index=False)["val"].mean()
        agg["assay"] = assay_label
        return agg

    p217_v1 = load_qtrx("Qtrx_Sma_p-Tau217_rslt_by_pt_visit,_analyte,_plt_rpt_w__run_cmpt_17Dec2026.csv", "Simoa_ALZpath_PLUS")
    p217_v2 = load_qtrx("Qtrx_Sma_p-Tau217V2_rslt_by_pt_visit,_analyte,_plt_rpt_w__run_cm_17Dec2026.csv", "Simoa_ALZpath_V2")
    p217 = pd.concat([p217_v1, p217_v2], ignore_index=True).drop_duplicates(["MED_ID", "VISIT_ID"], keep="first")
    p217 = p217.rename(columns={"val": "plasma_ptau217_primary", "assay": "plasma_ptau217_assay"})
    df = df.merge(p217, on=["MED_ID", "VISIT_ID"], how="left")

    gfap1 = load_qtrx("Qntrx_Sma_GFAP_Adv+_rslt_by_pt_visit,_anlyt,_plt_rpt_w__run_cmpt_17Dec2026.csv", "GFAP_Adv+")
    gfap2 = load_qtrx("Qntrx_Simoa_GFAP_rslt_by_pt_visit,_anlyt,_plt_rplct_w__run_cmpts_17Dec2026.csv", "GFAP_v1")
    gfap = pd.concat([gfap1, gfap2], ignore_index=True).drop_duplicates(["MED_ID", "VISIT_ID"], keep="first").rename(columns={"val": "plasma_gfap"})
    df = df.merge(gfap[["MED_ID", "VISIT_ID", "plasma_gfap"]], on=["MED_ID", "VISIT_ID"], how="left")

    nfl1 = load_qtrx("Qtrx_Sma_NFL_v2_rslt_by_pt_visit,_anlyt_and_plt_rpt_w__run_cmpt_17Dec2026.csv", "NFL_v2")
    nfl2 = load_qtrx("Qtrx_Simoa_NFL_rslt_by_pt_visit,_anlyt,_plt_rplct_w__run_cmpnts_17Dec2026.csv", "NFL_v1")
    nfl = pd.concat([nfl1, nfl2], ignore_index=True).drop_duplicates(["MED_ID", "VISIT_ID"], keep="first").rename(columns={"val": "plasma_nfl"})
    df = df.merge(nfl[["MED_ID", "VISIT_ID", "plasma_nfl"]], on=["MED_ID", "VISIT_ID"], how="left")

    for c in ["plasma_ab42_40", "plasma_lod_flag", "plasma_c2n_ptau217_ratio", "plasma_c2n_aps2", "t1_wmh_mm3", "hachinski"]:
        df[c] = np.nan

    # High-res coronal T2 ASHS (HHR)
    hhr_xl = pd.ExcelFile(hd / "HABS_HD_RP_8_HHR_data_BraskieLab_20260501.xlsx")
    hhr = pd.concat([pd.read_excel(hhr_xl, sheet_name=s) for s in hhr_xl.sheet_names if "Inclusion" in s], ignore_index=True)
    hhr["MED_ID"] = pd.to_numeric(hhr["Med_ID"], errors="coerce").astype("Int64")
    hhr["tp_norm"] = hhr["Time_point_MRI"].astype(str).str.strip().str.lower()
    hhr = hhr.drop_duplicates(["MED_ID", "tp_norm"]).copy()
    hhr["hhr_matched"] = 1
    hhr["hhr_CA1_bi"] = 0.5 * (hhr["CA1_L_volume"] + hhr["CA1_R_volume"])
    hhr["hhr_SUB_bi"] = 0.5 * (hhr["SUB_L_volume"] + hhr["SUB_R_volume"])
    hhr["hhr_CA23DG_bi"] = 0.5 * (hhr["CA23DG_L_volume"] + hhr["CA23DG_R_volume"])
    hhr["hhr_CA1Sub_bi"] = 0.5 * (hhr["CA1_L_volume"] + hhr["CA1_R_volume"] + hhr["SUB_L_volume"] + hhr["SUB_R_volume"])
    hhr["hhr_slices_mean"] = 0.5 * (hhr["Slices_seg_L"] + hhr["Slices_seg_R"])
    hhr_keep = hhr.rename(columns={
        "CA1_L_volume": "hhr_CA1_L", "CA1_R_volume": "hhr_CA1_R",
        "SUB_L_volume": "hhr_SUB_L", "SUB_R_volume": "hhr_SUB_R",
        "CA23DG_L_volume": "hhr_CA23DG_L", "CA23DG_R_volume": "hhr_CA23DG_R",
        "Slices_seg_L": "hhr_slices_L", "Slices_seg_R": "hhr_slices_R",
        "Scanner_MRI": "hhr_scanner",
    })[[
        "MED_ID", "tp_norm", "hhr_matched", "hhr_CA1_L", "hhr_CA1_R", "hhr_CA1_bi",
        "hhr_SUB_L", "hhr_SUB_R", "hhr_SUB_bi", "hhr_CA23DG_L", "hhr_CA23DG_R",
        "hhr_CA23DG_bi", "hhr_CA1Sub_bi", "hhr_slices_L", "hhr_slices_R", "hhr_slices_mean", "hhr_scanner"
    ]]
    df = df.merge(hhr_keep, on=["MED_ID", "tp_norm"], how="left")
    df["hhr_matched"] = df["hhr_matched"].fillna(0).astype(int)

    df["scanner_model"] = df["scanner_model"].fillna("Missing").astype(str)
    df["site_scanner"] = "HABSHD_" + df["scanner_model"]
    df["scanner_group"] = "HABSHD_" + df["scanner_model"]
    df["is_3t_mprage_like"] = (df["scanner_model"] == "Vida1").astype(int)

    dx_vis = dx[["MED_ID", "visit_dt", "dx_3cat"]].dropna().copy()
    dx_vis["participant_id"] = "sub-HABS" + dx_vis["MED_ID"].astype(int).astype(str)
    dx_vis["cohort"] = "HABS-HD"
    dx_vis = dx_vis[["cohort", "participant_id", "visit_dt", "dx_3cat"]]

    cog_vis = zs[["MED_ID", "visit_dt", "cogn_memory", "cogn_global"]].dropna(subset=["visit_dt"]).copy()
    cog_vis["participant_id"] = "sub-HABS" + cog_vis["MED_ID"].astype(int).astype(str)
    cog_vis["cohort"] = "HABS-HD"
    cog_vis = cog_vis[["cohort", "participant_id", "visit_dt", "cogn_memory", "cogn_global"]]

    df.drop(columns=["MED_ID", "VISIT_ID", "tp_norm", "mri_match_norm"], inplace=True)
    return df, dx_vis, cog_vis



def main():
    sl = pd.read_csv(ANALYSIS / "abeta_scanner_audit_scanlevel.csv", low_memory=False)
    adni_df, adni_dx, adni_cog = build_adni(sl[sl["cohort"] == "ADNI"].copy())
    mcsa_df, mcsa_dx, mcsa_cog = build_mcsa(sl[sl["cohort"] == "MCSA"].copy())
    hd_df, hd_dx, hd_cog = build_habshd(sl[sl["cohort"] == "HABS-HD"].copy())

    # Align HHR cols across non-HABS-HD cohorts
    hhr_cols = [c for c in hd_df.columns if c.startswith("hhr_")]
    for d in [adni_df, mcsa_df]:
        for c in hhr_cols:
            d[c] = 0 if c == "hhr_matched" else np.nan

    full = pd.concat([adni_df, mcsa_df, hd_df], ignore_index=True)

    # Sort chronologically within each (cohort, participant_id) to define baseline & follow-up time
    v_ord_hd = {"ses-Baseline": 1, "ses-Month24followup": 2, "ses-Month48followup": 3, "ses-Month72followup": 4}
    full["_vord"] = np.where(full["cohort"] == "HABS-HD", full["visit"].map(v_ord_hd).fillna(99), 0)
    full["mri_dt"] = pd.to_datetime(full["mri_dt"], errors="coerce").astype("datetime64[us]")
    full["_dt_sort"] = full["mri_dt"].fillna(pd.Timestamp("2260-01-01"))
    full = full.sort_values(["cohort", "participant_id", "_vord", "_dt_sort", "visit"]).reset_index(drop=True)

    full["visit_order"] = full.groupby(["cohort", "participant_id"]).cumcount() + 1
    full["is_baseline_mri"] = (full["visit_order"] == 1).astype(int)
    bl_dt = full[full["is_baseline_mri"] == 1].set_index(["cohort", "participant_id"])["mri_dt"]
    full["bl_mri_dt"] = full.set_index(["cohort", "participant_id"]).index.map(bl_dt)
    full["years_from_bl_mri"] = (full["mri_dt"] - full["bl_mri_dt"]).dt.days / 365.25
    full.loc[full["is_baseline_mri"] == 1, "years_from_bl_mri"] = 0.0

    # Longitudinal scanner switch flag per subject
    def calc_switch(s):
        vals = [v for v in s.dropna().unique() if str(v) not in ("Missing", "nan", "")]
        return int(len(vals) >= 2)
    sw_col = np.where(full["cohort"] == "HABS-HD", full["scanner_model"], full["scanner_manufacturer"])
    full["_sw_key"] = sw_col
    sw_map = full.groupby(["cohort", "participant_id"])["_sw_key"].apply(calc_switch)
    full["subj_ever_switched_scanner"] = full.set_index(["cohort", "participant_id"]).index.map(sw_map).astype(int)
    n_scans_map = full.groupby(["cohort", "participant_id"]).size()
    full["n_mri_scans"] = full.set_index(["cohort", "participant_id"]).index.map(n_scans_map).astype(int)

    # QC outlier flag (>4 SD within cohort x sex on left or right whole hippocampus)
    full["qc_outlier_4sd"] = 0
    for (coh, fem), idx in full.groupby(["cohort", "female"], dropna=False).groups.items():
        sub = full.loc[idx]
        for side in ["Whole_hippocampus_L", "Whole_hippocampus_R"]:
            mu, sd = sub[side].mean(), sub[side].std(ddof=1)
            if pd.notna(sd) and sd > 0:
                bad = (sub[side] - mu).abs() > 4.0 * sd
                full.loc[bad[bad].index, "qc_outlier_4sd"] = 1
    full["qc_pass_mri"] = (
        (full["qc_outlier_4sd"] == 0)
        & full["age_at_mri"].notna()
        & full["female"].notna()
        & full["eTIV_mm3"].notna()
        & full["Whole_hippocampus"].notna()
    ).astype(int)

    # SAP v1.0 Frozen Aβ masks (Primary: CL < 20 ±12m, ADNI qc_flag == 2; Sens: Official ±12m, ±24m, CL<25, CL<12)
    full["abeta_official_status"] = pd.to_numeric(full["abeta_status"], errors="coerce")
    full["abeta_centiloid"] = pd.to_numeric(full["abeta_centiloid"], errors="coerce")
    full["abeta_abs_gap_days"] = pd.to_numeric(full["abeta_abs_gap_days"], errors="coerce")
    full["abeta_qc_flag"] = pd.to_numeric(full["abeta_qc_flag"], errors="coerce")
    adni_qc_ok = (full["cohort"] != "ADNI") | (full["abeta_qc_flag"] == 2)
    win12 = full["abeta_abs_gap_days"] <= 365.25
    win24 = full["abeta_abs_gap_days"] <= 730.5

    full["ab_pos_cl20_12m"] = np.where(win12 & adni_qc_ok & full["abeta_centiloid"].notna(), (full["abeta_centiloid"] >= 20.0).astype(float), np.nan)
    full["ab_pos_cl20_12m_allqc"] = np.where(win12 & full["abeta_centiloid"].notna(), (full["abeta_centiloid"] >= 20.0).astype(float), np.nan)
    full["ab_pos_official_12m"] = np.where(win12 & adni_qc_ok & full["abeta_official_status"].isin([0, 1]), full["abeta_official_status"], np.nan)
    full["ab_pos_official_12m_allqc"] = np.where(win12 & full["abeta_official_status"].isin([0, 1]), full["abeta_official_status"], np.nan)
    full["ab_pos_official_24m"] = np.where(win24 & adni_qc_ok & full["abeta_official_status"].isin([0, 1]), full["abeta_official_status"], np.nan)
    full["ab_pos_cl25_12m"] = np.where(win12 & adni_qc_ok & full["abeta_centiloid"].notna(), (full["abeta_centiloid"] >= 25.0).astype(float), np.nan)
    full["ab_neg_cl12_12m"] = np.where(win12 & adni_qc_ok & full["abeta_centiloid"].notna(), (full["abeta_centiloid"] < 12.0).astype(float), np.nan)

    # Reference set flags (baseline scan only, CN, QC pass)
    base_cn_ok = (full["is_baseline_mri"] == 1) & (full["is_cn"] == True) & (full["qc_pass_mri"] == 1)
    full["ref_cl20_12m"] = (base_cn_ok & (full["ab_pos_cl20_12m"] == 0)).astype(int)
    full["ref_cl20_12m_allqc"] = (base_cn_ok & (full["ab_pos_cl20_12m_allqc"] == 0)).astype(int)
    full["ref_official_12m"] = (base_cn_ok & (full["ab_pos_official_12m"] == 0)).astype(int)
    full["ref_official_24m"] = (base_cn_ok & (full["ab_pos_official_24m"] == 0)).astype(int)
    full["ref_cl12_12m"] = (base_cn_ok & (full["ab_neg_cl12_12m"] == 1)).astype(int)
    full["ref_clinical_allcn"] = base_cn_ok.astype(int)

    # A/T biological group (±12m tau)
    tau12 = (full["tau_gap_days"] <= 365.25) & full["tau_pos_mtl"].isin([0, 1])
    full["at_group_cl20_12m"] = pd.Series(
        np.where(
            tau12 & (full["ab_pos_cl20_12m"] == 0) & (full["tau_pos_mtl"] == 0), "A-T-",
            np.where(tau12 & (full["ab_pos_cl20_12m"] == 1) & (full["tau_pos_mtl"] == 0), "A+T-",
                     np.where(tau12 & (full["ab_pos_cl20_12m"] == 1) & (full["tau_pos_mtl"] == 1), "A+T+",
                              np.where(tau12 & (full["ab_pos_cl20_12m"] == 0) & (full["tau_pos_mtl"] == 1), "A-T+", "")))
        ),
        index=full.index,
    ).replace("", np.nan)
    full["ref_atneg_12m"] = (base_cn_ok & (full["at_group_cl20_12m"] == "A-T-")).astype(int)

    full.drop(columns=["_vord", "_dt_sort", "_sw_key", "bl_mri_dt"], inplace=True)

    # Baseline subject table + survival endpoints
    bl = full[full["is_baseline_mri"] == 1].copy().reset_index(drop=True)
    all_dx = pd.concat([adni_dx, mcsa_dx, hd_dx], ignore_index=True)
    all_cog = pd.concat([adni_cog, mcsa_cog, hd_cog], ignore_index=True)

    surv_parts = []
    for coh in ["ADNI", "MCSA", "HABS-HD"]:
        s_coh = compute_survival_from_visits(bl[bl["cohort"] == coh], all_dx[all_dx["cohort"] == coh])
        surv_parts.append(s_coh)
    surv_df = pd.concat(surv_parts).loc[bl.index]
    bl = pd.concat([bl, surv_df], axis=1)

    # Longitudinal cognition table linked to baseline MRI date + visit_number for practice effect residualization
    bl_dates = bl.set_index(["cohort", "participant_id"])["mri_dt"]
    all_cog["bl_mri_dt"] = all_cog.set_index(["cohort", "participant_id"]).index.map(bl_dates)
    all_cog = all_cog.dropna(subset=["bl_mri_dt", "visit_dt"]).copy()
    all_cog["years_from_bl_mri"] = (all_cog["visit_dt"] - all_cog["bl_mri_dt"]).dt.days / 365.25
    all_cog = all_cog.sort_values(["cohort", "participant_id", "visit_dt"]).reset_index(drop=True)
    all_cog["cogn_visit_number"] = all_cog.groupby(["cohort", "participant_id"]).cumcount() + 1
    all_cog.drop(columns=["bl_mri_dt"], inplace=True)

    # Save outputs
    scan_out = OUT_DIR / "harmonized_mri_scanlevel.csv"
    bl_out = OUT_DIR / "harmonized_baseline_subject.csv"
    cog_out = OUT_DIR / "harmonized_longitudinal_cognition.csv"
    full.to_csv(scan_out, index=False, encoding="utf-8-sig")
    bl.to_csv(bl_out, index=False, encoding="utf-8-sig")
    all_cog.to_csv(cog_out, index=False, encoding="utf-8-sig")

    # Audit summary table
    audit_rows = []
    for coh in ["ADNI", "MCSA", "HABS-HD"]:
        s_full = full[full["cohort"] == coh]
        s_bl = bl[bl["cohort"] == coh]
        s_cog = all_cog[all_cog["cohort"] == coh]
        audit_rows.append({
            "cohort": coh,
            "n_scans": len(s_full),
            "n_subjects": len(s_bl),
            "n_longitudinal_mri_subj": int((s_bl["n_mri_scans"] >= 2).sum()),
            "n_qc_outlier_4sd": int(s_full["qc_outlier_4sd"].sum()),
            "n_bl_qc_pass": int(s_bl["qc_pass_mri"].sum()),
            "n_bl_cn": int((s_bl["is_cn"] == True).sum()),
            "n_ref_cl20_12m": int(s_bl["ref_cl20_12m"].sum()),
            "n_ref_cl20_12m_ge70": int(((s_bl["ref_cl20_12m"] == 1) & (s_bl["age_at_mri"] >= 70)).sum()),
            "n_ref_official_12m": int(s_bl["ref_official_12m"].sum()),
            "n_ref_official_24m": int(s_bl["ref_official_24m"].sum()),
            "n_ref_atneg_12m": int(s_bl["ref_atneg_12m"].sum()),
            "n_bl_tau12m": int(((s_bl["tau_gap_days"] <= 365.25) & s_bl["tau_mtl_suvr"].notna()).sum()),
            "n_bl_ptau217": int(s_bl["plasma_ptau217_primary"].notna().sum()),
            "n_bl_hhr": int((s_bl["hhr_matched"] == 1).sum()),
            "n_cn_surv_eligible": int(s_bl["conv_cn_to_impaired_event"].notna().sum()),
            "n_cn_conv_events": int(s_bl["conv_cn_to_impaired_event"].sum(skipna=True)),
            "cn_median_fu_yr": round(float(s_bl["conv_cn_to_impaired_years"].median()), 2) if s_bl["conv_cn_to_impaired_years"].notna().any() else np.nan,
            "n_mci_conv_events": int(s_bl["conv_mci_to_dem_event"].sum(skipna=True)),
            "n_cogn_rows": len(s_cog),
            "n_cogn_subj_ge2": int((s_cog.groupby("participant_id").size() >= 2).sum()),
            "n_site_scanner_levels": int(s_bl["site_scanner"].nunique()),
            "n_subj_switched_scanner": int(s_bl["subj_ever_switched_scanner"].sum()),
            "missing_female": int(s_bl["female"].isna().sum()),
            "missing_edu": int(s_bl["education_years"].isna().sum()),
            "missing_apoe4": int(s_bl["apoe4_carrier"].isna().sum()),
        })
    audit_df = pd.DataFrame(audit_rows)
    audit_df.to_csv(OUT_DIR / "harmonized_dataset_audit.csv", index=False, encoding="utf-8-sig")
    print("\n=== HARMONIZED DATASET AUDIT SUMMARY ===")
    print(audit_df.to_string(index=False))
    print(f"\nSaved harmonized tables to {OUT_DIR}")


if __name__ == "__main__":
    main()
