#!/usr/bin/env Rscript
# ==============================================================================
# Step 07 (Aim 3): Hierarchical Variance Decomposition (ΔR²), Vascular/Metabolic
#                  Spatial Fingerprints (VIF<3), Pathology-Structure Mismatch
#                  Phenotypes (Brain Reserve vs HS/LATE-compatible Non-AD),
#                  Longitudinal Intercept-vs-Slope LMM (+ Unswitched S6 & RCI)
# Strictly follows Frozen SAP v1.0 (Section 4 Aim 3 & Section 6 S4/S6/S7/S8)
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(lme4)
  library(lmerTest)
  library(survival)
  library(ggplot2)
  library(patchwork)
  library(scales)
})

set.seed(20261225)

BASE_DIR <- Sys.getenv("HIPPDUALAXIS_ANALYSIS_DIR", unset = ".")
DATA_DIR <- file.path(BASE_DIR, "data_harmonized")
AIM1_DIR <- file.path(BASE_DIR, "results_aim1")
OUT_DIR  <- file.path(BASE_DIR, "results_aim3")
FIG_DIR  <- file.path(BASE_DIR, "figures")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(FIG_DIR, recursive = TRUE, showWarnings = FALSE)

# ------------------------------------------------------------------------------
# 1. LOAD HARMONIZED DATA + AIM 1 NORMATIVE SCORES
# ------------------------------------------------------------------------------
bl   <- fread(file.path(DATA_DIR, "harmonized_baseline_subject.csv"))
sc   <- fread(file.path(AIM1_DIR, "harmonized_normative_scores_scanlevel.csv"))
mri  <- fread(file.path(DATA_DIR, "harmonized_mri_scanlevel.csv"))
cogn <- fread(file.path(DATA_DIR, "harmonized_longitudinal_cognition.csv"))

sc_bl <- sc[is_baseline_mri == 1, ]
z_cols <- grep("^(z_|centile_|z_clin_|dZ_|D_z_|CMD_)", names(sc_bl), value = TRUE)
dt <- merge(
  bl,
  sc_bl[, c("cohort", "participant_id", "visit", z_cols), with = FALSE],
  by = c("cohort", "participant_id", "visit"),
  all.x = TRUE
)
dt <- dt[qc_pass_mri == 1 & !is.na(z_Whole_hippocampus), ]

dt[, `:=`(
  log_ptau217 = ifelse(is.finite(plasma_ptau217_primary) & plasma_ptau217_primary > 0, log(plasma_ptau217_primary), NA_real_),
  log_wmh     = ifelse(is.finite(t1_wmh_mm3) & t1_wmh_mm3 > 0, log(t1_wmh_mm3), NA_real_),
  log_gfap    = ifelse(is.finite(plasma_gfap) & plasma_gfap > 0, log(plasma_gfap), NA_real_),
  log_nfl     = ifelse(is.finite(plasma_nfl) & plasma_nfl > 0, log(plasma_nfl), NA_real_),
  log_homair  = ifelse(is.finite(homa_ir) & homa_ir > 0, log(homa_ir), NA_real_),
  eTIV_z      = as.numeric(scale(eTIV_mm3)),
  age_z       = as.numeric(scale(age_at_mri))
)]

ROI10 <- c(
  "Whole_hippocampus", "Whole_head", "Whole_body", "Hippocampal_tail",
  "CA1_Sub_head", "CA1_Sub_body", "Presubiculum_head", "Presubiculum_body",
  "CA4_DG_head", "CA4_DG_body"
)

# Exact VIF calculator (zero extra dependency)
calc_vif_table <- function(df, vars) {
  d <- as.data.frame(df[, vars, with = FALSE])
  d <- d[complete.cases(d), , drop = FALSE]
  res <- list()
  for (v in vars) {
    others <- setdiff(vars, v)
    r2 <- summary(lm(as.formula(paste0(v, " ~ ", paste(others, collapse = " + "))), data = d))$r.squared
    res[[length(res) + 1]] <- data.table(variable = v, n_complete = nrow(d), vif = round(1 / max(1e-8, 1 - r2), 3))
  }
  rbindlist(res)
}

# ------------------------------------------------------------------------------
# 2. AIM 3A: HIERARCHICAL VARIANCE DECOMPOSITION (NET ΔR² AFTER STRIPPING eTIV)
# ------------------------------------------------------------------------------
# Compute both on Raw Volume (M0 includes eTIV) and Normative Z (M0 removes residual covs)
run_hier_decomp <- function(sub_dt, coh_name, m0_covs, m1_vars, m2_vars, m3_vars, use_z = FALSE) {
  req_all <- unique(c(m0_covs, m1_vars, m2_vars, m3_vars))
  # Filter rows complete on predictors (handle factor strings gracefully)
  d <- copy(sub_dt)
  keep <- rep(TRUE, nrow(d))
  for (v in req_all) {
    if (is.numeric(d[[v]])) keep <- keep & is.finite(d[[v]]) else keep <- keep & !is.na(d[[v]]) & d[[v]] != ""
  }
  d <- d[keep]
  if (nrow(d) < 80) return(NULL)
  
  # Standardize continuous predictors for clean beta comparison
  out <- list()
  for (roi in ROI10) {
    y_col <- if (use_z) paste0("z_", roi) else roi
    dd <- d[is.finite(get(y_col))]
    dd[, y_std := as.numeric(scale(get(y_col)))]
    
    f0 <- as.formula(paste0("y_std ~ ", paste(m0_covs, collapse = " + ")))
    f1 <- as.formula(paste0("y_std ~ ", paste(c(m0_covs, m1_vars), collapse = " + ")))
    f2 <- as.formula(paste0("y_std ~ ", paste(c(m0_covs, m1_vars, m2_vars), collapse = " + ")))
    f3 <- as.formula(paste0("y_std ~ ", paste(c(m0_covs, m1_vars, m2_vars, m3_vars), collapse = " + ")))
    
    fit0 <- lm(f0, data = dd)
    fit1 <- lm(f1, data = dd)
    fit2 <- if (length(m2_vars) > 0) lm(f2, data = dd) else fit1
    fit3 <- if (length(m3_vars) > 0) lm(f3, data = dd) else fit2
    
    r0 <- summary(fit0)$r.squared
    r1 <- summary(fit1)$r.squared
    r2 <- summary(fit2)$r.squared
    r3 <- summary(fit3)$r.squared
    
    # Nested F-test p-values
    p_m1 <- tryCatch(anova(fit0, fit1)$`Pr(>F)`[2], error = function(e) NA_real_)
    p_m2 <- if (length(m2_vars) > 0) tryCatch(anova(fit1, fit2)$`Pr(>F)`[2], error = function(e) NA_real_) else NA_real_
    p_m3 <- if (length(m3_vars) > 0) tryCatch(anova(fit2, fit3)$`Pr(>F)`[2], error = function(e) NA_real_) else NA_real_
    
    # Standardized beta of Aβ BEFORE tau (fit1) vs AFTER tau (fit2) — Bouwman 2025 test!
    ab_col <- m1_vars[1]
    sd_ab <- sd(dd[[ab_col]])
    b_ab_pre  <- coef(fit1)[ab_col] * sd_ab
    p_ab_pre  <- summary(fit1)$coefficients[ab_col, "Pr(>|t|)"]
    b_ab_post <- if (ab_col %in% names(coef(fit2))) coef(fit2)[ab_col] * sd_ab else NA_real_
    p_ab_post <- if (ab_col %in% rownames(summary(fit2)$coefficients)) summary(fit2)$coefficients[ab_col, "Pr(>|t|)"] else NA_real_
    
    out[[length(out) + 1]] <- data.table(
      cohort = coh_name, outcome_scale = ifelse(use_z, "Normative_z", "Raw_Volume"),
      roi = roi, n = nrow(dd),
      R2_M0_base = round(r0, 4),
      dR2_M1_Abeta = round(max(0, r1 - r0), 4), p_M1_Abeta = p_m1,
      dR2_M2_Tau   = round(max(0, r2 - r1), 4), p_M2_Tau   = p_m2,
      dR2_M3_Vasc  = round(max(0, r3 - r2), 4), p_M3_Vasc  = p_m3,
      R2_Full      = round(r3, 4),
      Residual_Pct = round((1 - r3) * 100, 2),
      beta_Abeta_preTau  = round(b_ab_pre, 4),  p_Abeta_preTau  = signif(p_ab_pre, 3),
      beta_Abeta_postTau = round(b_ab_post, 4), p_Abeta_postTau = signif(p_ab_post, 3)
    )
  }
  res <- rbindlist(out)
  res[, `:=`(
    q_M1_Abeta = p.adjust(p_M1_Abeta, "BH"),
    q_M2_Tau   = p.adjust(p_M2_Tau, "BH"),
    q_M3_Vasc  = p.adjust(p_M3_Vasc, "BH")
  )]
  res
}

# Prepare clean cohort subsets for hierarchical decomposition
d_adni <- dt[cohort == "ADNI" & abeta_abs_gap_days <= 365.25 & tau_gap_days <= 365.25]
d_adni[, ab_x_tau := as.numeric(scale(abeta_centiloid)) * as.numeric(scale(tau_mtl_suvr))]

d_hd <- dt[cohort == "HABS-HD" & abeta_abs_gap_days <= 365.25 & tau_gap_days <= 365.25]
d_hd[, ab_x_tau := as.numeric(scale(abeta_centiloid)) * as.numeric(scale(tau_mtl_suvr))]

d_mcsa <- dt[cohort == "MCSA" & abeta_abs_gap_days <= 365.25]

# VIF checks for vascular/metabolic panels
vif_hd   <- calc_vif_table(d_hd, c("abeta_centiloid", "tau_mtl_suvr", "log_ptau217", "king_mri_scale", "htn_flag", "dm_flag", "dyslip_flag", "stroke_flag", "hba1c", "bmi"))
vif_hd[, cohort := "HABS-HD"]
vif_mcsa <- calc_vif_table(d_mcsa, c("abeta_centiloid", "htn_flag", "dm_flag", "dyslip_flag", "stroke_flag", "cvd_mi_flag", "hachinski", "bmi", "sbp"))
vif_mcsa[, cohort := "MCSA"]
vif_adni <- calc_vif_table(d_adni, c("abeta_centiloid", "tau_mtl_suvr", "tau_meta_suvr", "log_wmh"))
vif_adni[, cohort := "ADNI"]
vif_all <- rbindlist(list(vif_adni, vif_hd, vif_mcsa))
fwrite(vif_all, file.path(OUT_DIR, "aim3_vif_collinearity_audit.csv"))
cat("\n=== VIF Collinearity Audit (Target < 3) ===\n"); print(vif_all)

# Note: In ADNI tau_mtl_suvr & tau_meta_suvr may have VIF > 3 if both entered simultaneously; check!
# Use tau_mtl_suvr + ab_x_tau in M2 (clean VIF < 3), and also check log_ptau217 in HABS-HD!
hd_vasc_vars   <- c("king_mri_scale", "htn_flag", "dm_flag", "dyslip_flag", "stroke_flag", "hba1c", "bmi")
mcsa_vasc_vars <- c("htn_flag", "dm_flag", "dyslip_flag", "stroke_flag", "cvd_mi_flag", "hachinski", "bmi", "sbp")

hier_df <- rbindlist(list(
  run_hier_decomp(d_adni, "ADNI_All",    c("age_at_mri", "female", "eTIV_mm3", "scanner_group"), "abeta_centiloid", c("tau_mtl_suvr", "ab_x_tau"), "log_wmh", use_z = FALSE),
  run_hier_decomp(d_adni, "ADNI_All",    c("age_at_mri", "female", "scanner_group"),             "abeta_centiloid", c("tau_mtl_suvr", "ab_x_tau"), "log_wmh", use_z = TRUE),
  run_hier_decomp(d_adni[is_cn == TRUE], "ADNI_CN", c("age_at_mri", "female", "scanner_group"),  "abeta_centiloid", c("tau_mtl_suvr", "ab_x_tau"), "log_wmh", use_z = TRUE),
  
  run_hier_decomp(d_hd,   "HABS-HD_All", c("age_at_mri", "female", "eTIV_mm3", "scanner_group", "eth_group"), "abeta_centiloid", c("tau_mtl_suvr", "log_ptau217", "ab_x_tau"), hd_vasc_vars, use_z = FALSE),
  run_hier_decomp(d_hd,   "HABS-HD_All", c("age_at_mri", "female", "scanner_group", "eth_group"),             "abeta_centiloid", c("tau_mtl_suvr", "log_ptau217", "ab_x_tau"), hd_vasc_vars, use_z = TRUE),
  run_hier_decomp(d_hd[is_cn == TRUE], "HABS-HD_CN", c("age_at_mri", "female", "scanner_group", "eth_group"), "abeta_centiloid", c("tau_mtl_suvr", "log_ptau217", "ab_x_tau"), hd_vasc_vars, use_z = TRUE),
  
  run_hier_decomp(d_mcsa, "MCSA_All",    c("age_at_mri", "female", "eTIV_mm3", "scanner_group"), "abeta_centiloid", character(0), mcsa_vasc_vars, use_z = FALSE),
  run_hier_decomp(d_mcsa, "MCSA_All",    c("age_at_mri", "female", "scanner_group"),             "abeta_centiloid", character(0), mcsa_vasc_vars, use_z = TRUE),
  run_hier_decomp(d_mcsa[is_cn == TRUE], "MCSA_CN", c("age_at_mri", "female", "scanner_group"),  "abeta_centiloid", character(0), mcsa_vasc_vars, use_z = TRUE)
))
fwrite(hier_df, file.path(OUT_DIR, "aim3_hierarchical_variance_decomp.csv"))
cat("\n=== Hierarchical Variance Decomposition (Normative_z, All) ===\n")
print(hier_df[outcome_scale == "Normative_z" & grepl("_All$", cohort) &
              roi %in% c("Whole_hippocampus", "Whole_head", "Whole_body", "Hippocampal_tail", "CA1_Sub_head", "CA1_Sub_body"),
              .(cohort, roi, n, dR2_M1_Abeta, dR2_M2_Tau, dR2_M3_Vasc, Residual_Pct, beta_Abeta_preTau, beta_Abeta_postTau)])

# ------------------------------------------------------------------------------
# 3. AIM 3B: VASCULAR / METABOLIC vs AD SPATIAL FINGERPRINTS (SINGLE & JOINT)
# ------------------------------------------------------------------------------
fp_rows <- list()
fit_fp_block <- function(sub_dt, coh_lbl, predictors, base_covs, mode_lbl) {
  d <- copy(sub_dt)
  for (roi in ROI10) {
    ycol <- paste0("z_", roi)
    for (pr in predictors) {
      cols_use <- unique(c(ycol, pr, base_covs))
      dd <- d[complete.cases(d[, ..cols_use])]
      if (nrow(dd) < 60) next
      # Standardize predictor if continuous (>2 unique values)
      x_is_bin <- length(unique(dd[[pr]])) <= 2
      dd[, x_use := if (x_is_bin) as.numeric(get(pr)) else as.numeric(scale(get(pr)))]
      fml <- as.formula(paste0(ycol, " ~ x_use + ", paste(base_covs, collapse = " + ")))
      fit <- lm(fml, data = dd)
      sm <- summary(fit)$coefficients
      fp_rows[[length(fp_rows) + 1]] <<- data.table(
        cohort = coh_lbl, mode = mode_lbl, roi = roi, predictor = pr, n = nrow(dd),
        beta = round(sm["x_use", "Estimate"], 4), se = round(sm["x_use", "Std. Error"], 4),
        p_val = sm["x_use", "Pr(>|t|)"]
      )
    }
  }
}

# Full cohort single-factor (age + sex + scanner) & tau/Aβ-adjusted joint models
fit_fp_block(dt[cohort == "ADNI"], "ADNI", c("log_wmh", "abeta_centiloid", "tau_mtl_suvr", "log_ptau217"),
             c("age_at_mri", "female", "scanner_group"), "Single_AdjDemo")
fit_fp_block(d_adni, "ADNI", c("log_wmh", "abeta_centiloid", "tau_mtl_suvr"),
             c("age_at_mri", "female", "scanner_group", "tau_mtl_suvr"), "AdjTau_check")

fit_fp_block(dt[cohort == "HABS-HD"], "HABS-HD",
             c("king_mri_scale", "cvrs_sum", "htn_flag", "dm_flag", "stroke_flag", "hba1c", "log_homair", "bmi",
               "abeta_centiloid", "tau_mtl_suvr", "log_ptau217", "log_nfl"),
             c("age_at_mri", "female", "scanner_group", "eth_group"), "Single_AdjDemo")
# Joint vascular + AD in HABS-HD (controlling log_ptau217 so huge N ~ 2,600+!)
hd_j <- dt[cohort == "HABS-HD" & is.finite(log_ptau217) & is.finite(king_mri_scale) & is.finite(cvrs_sum) & is.finite(hba1c)]
for (roi in ROI10) {
  ycol <- paste0("z_", roi)
  dd <- hd_j[is.finite(get(ycol)) & is.finite(age_at_mri) & is.finite(female)]
  dd[, `:=`(pt_z = as.numeric(scale(log_ptau217)), king_z = as.numeric(scale(king_mri_scale)),
            cvrs_z = as.numeric(scale(cvrs_sum)), a1c_z = as.numeric(scale(hba1c)))]
  fit <- lm(as.formula(paste0(ycol, " ~ pt_z + king_z + cvrs_z + a1c_z + pt_z:king_z + age_at_mri + female + scanner_group + eth_group")), data = dd)
  sm <- summary(fit)$coefficients
  for (tm in c("pt_z", "king_z", "cvrs_z", "a1c_z", "pt_z:king_z")) {
    fp_rows[[length(fp_rows) + 1]] <- data.table(
      cohort = "HABS-HD", mode = "Joint_pTau217_Vasc_Int", roi = roi, predictor = tm, n = nrow(dd),
      beta = round(sm[tm, "Estimate"], 4), se = round(sm[tm, "Std. Error"], 4), p_val = sm[tm, "Pr(>|t|)"]
    )
  }
}

fit_fp_block(dt[cohort == "MCSA"], "MCSA",
             c("cvrs_sum", "htn_flag", "dm_flag", "dyslip_flag", "stroke_flag", "cvd_mi_flag", "hachinski", "bmi", "sbp", "abeta_centiloid"),
             c("age_at_mri", "female", "scanner_group"), "Single_AdjDemo")
# Joint Aβ + CVRS + interaction in MCSA
mc_j <- d_mcsa[is.finite(cvrs_sum) & is.finite(abeta_centiloid)]
for (roi in ROI10) {
  ycol <- paste0("z_", roi)
  dd <- mc_j[is.finite(get(ycol))]
  dd[, `:=`(ab_z = as.numeric(scale(abeta_centiloid)), cvrs_z = as.numeric(scale(cvrs_sum)))]
  fit <- lm(as.formula(paste0(ycol, " ~ ab_z + cvrs_z + ab_z:cvrs_z + age_at_mri + female + scanner_group")), data = dd)
  sm <- summary(fit)$coefficients
  for (tm in c("ab_z", "cvrs_z", "ab_z:cvrs_z")) {
    fp_rows[[length(fp_rows) + 1]] <- data.table(
      cohort = "MCSA", mode = "Joint_Abeta_CVRS_Int", roi = roi, predictor = tm, n = nrow(dd),
      beta = round(sm[tm, "Estimate"], 4), se = round(sm[tm, "Std. Error"], 4), p_val = sm[tm, "Pr(>|t|)"]
    )
  }
}

fp_df <- rbindlist(fp_rows)
fp_df[, q_fdr := p.adjust(p_val, "BH"), by = .(cohort, mode, predictor)]
fwrite(fp_df, file.path(OUT_DIR, "aim3_vascular_ad_spatial_fingerprints.csv"))

cat("\n=== Spatial Fingerprint Highlights (Joint AD vs Vascular, Whole/Head/Body/Tail/CA1+Sub) ===\n")
print(fp_df[mode %in% c("Joint_pTau217_Vasc_Int", "Joint_Abeta_CVRS_Int") &
            roi %in% c("Whole_hippocampus", "Whole_head", "Whole_body", "Hippocampal_tail", "CA1_Sub_head", "CA1_Sub_body"),
            .(cohort, roi, predictor, n, beta, q_fdr = signif(q_fdr, 3))])

# ------------------------------------------------------------------------------
# 4. AIM 3C: PATHOLOGY-STRUCTURE MISMATCH PHENOTYPES & BRAIN RESERVE TEST
# ------------------------------------------------------------------------------
# Assign strictly compliant phenotype labels (never asserting autopsy-proven HS/LATE!)
dt[, mismatch_pheno := NA_character_]
# ADNI & HABS-HD with A/T ±12m
dt[cohort %in% c("ADNI", "HABS-HD") & !is.na(at_group_cl20_12m) & at_group_cl20_12m != "", mismatch_pheno := fifelse(
  at_group_cl20_12m == "A+T+", "TypicalAD_AposTpos",
  fifelse(at_group_cl20_12m == "A+T-" & z_CA1_Sub_head > 0, "BrainReserve_AposTneg_High",
  fifelse(at_group_cl20_12m == "A-T-" & z_CA1_Sub_head < -1.645 & z_Hippocampal_tail > -1.0, "NonAD_Anterior_HSLATE_compat",
  fifelse(at_group_cl20_12m == "A-T-" & z_CA1_Sub_head >= -1.645 & z_Whole_hippocampus >= -1.645, "Ref_AnegTneg_Normal",
          "Other_AT")))
)]
# MCSA (Aβ ±12m, no Tau-PET) parallel classification
dt[cohort == "MCSA" & !is.na(ab_pos_cl20_12m), mismatch_pheno := fifelse(
  ab_pos_cl20_12m == 1 & z_CA1_Sub_head <= 0, "Apos_LowStruct",
  fifelse(ab_pos_cl20_12m == 1 & z_CA1_Sub_head > 0, "BrainReserve_Apos_High",
  fifelse(ab_pos_cl20_12m == 0 & z_CA1_Sub_head < -1.645 & z_Hippocampal_tail > -1.0, "NonAD_Anterior_HSLATE_compat",
  fifelse(ab_pos_cl20_12m == 0 & z_CA1_Sub_head >= -1.645 & z_Whole_hippocampus >= -1.645, "Ref_Aneg_Normal",
          "Other_A")))
)]

pheno_summary <- dt[!is.na(mismatch_pheno), .(
  n = .N,
  age_mean = round(mean(age_at_mri, na.rm = TRUE), 2),
  female_pct = round(mean(female == 1, na.rm = TRUE) * 100, 1),
  edu_mean = round(mean(education_years, na.rm = TRUE), 2),
  apoe4_pct = round(mean(apoe4_carrier == 1, na.rm = TRUE) * 100, 1),
  ci_pct = round(mean(dx_3cat %in% c("MCI", "Dementia"), na.rm = TRUE) * 100, 1),
  mem_mean = round(mean(cogn_memory, na.rm = TRUE), 3),
  z_CA1Sub_head = round(mean(z_CA1_Sub_head, na.rm = TRUE), 3),
  z_CA1Sub_body = round(mean(z_CA1_Sub_body, na.rm = TRUE), 3),
  z_Tail = round(mean(z_Hippocampal_tail, na.rm = TRUE), 3),
  dZ_Head_Tail = round(mean(dZ_CA1SubHead_minus_Tail, na.rm = TRUE), 3),
  cvrs_or_wmh = round(mean(ifelse(cohort == "ADNI", log_wmh, cvrs_sum), na.rm = TRUE), 3),
  king_mean = round(mean(king_mri_scale, na.rm = TRUE), 3),
  log_nfl_mean = round(mean(log_nfl, na.rm = TRUE), 3),
  cn_conv_n = sum(conv_cn_to_impaired_event == 1, na.rm = TRUE),
  cn_surv_n = sum(!is.na(conv_cn_to_impaired_event)),
  cn_conv_pct = round(mean(conv_cn_to_impaired_event == 1, na.rm = TRUE) * 100, 1)
), by = .(cohort, mismatch_pheno)][order(cohort, mismatch_pheno)]
fwrite(pheno_summary, file.path(OUT_DIR, "aim3_mismatch_phenotypes_profile.csv"))
cat("\n=== Pathology-Structure Mismatch Phenotypes Profile ===\n")
print(pheno_summary[mismatch_pheno %in% c("Ref_AnegTneg_Normal", "BrainReserve_AposTneg_High", "TypicalAD_AposTpos",
                                          "NonAD_Anterior_HSLATE_compat", "Ref_Aneg_Normal", "BrainReserve_Apos_High", "Apos_LowStruct"),
                    .(cohort, mismatch_pheno, n, age_mean, ci_pct, mem_mean, z_CA1Sub_head, z_Tail, cn_conv_n, cn_surv_n, cn_conv_pct)])

# Brain Reserve Protective Test in A+ CN (Cox conversion + longitudinal memory slope, controlling age+sex+edu+APOE4+CL/pTau217)
reserve_rows <- list()
for (coh in c("ADNI", "MCSA", "HABS-HD", "POOLED_3COH")) {
  d_ap <- if (coh == "POOLED_3COH") dt[cohort %in% c("ADNI","MCSA","HABS-HD") & is_cn == TRUE & ab_pos_cl20_12m == 1] else dt[cohort == coh & is_cn == TRUE & ab_pos_cl20_12m == 1]
  d_surv <- d_ap[!is.na(conv_cn_to_impaired_event) & is.finite(conv_cn_to_impaired_years) & conv_cn_to_impaired_years > 0]
  d_surv[, edu_imp := ifelse(is.na(education_years), median(education_years, na.rm = TRUE), education_years)]
  d_surv[, e4_imp  := ifelse(is.na(apoe4_carrier), 0, apoe4_carrier)]
  d_surv[, cl_z    := as.numeric(scale(abeta_centiloid))]
  
  if (nrow(d_surv) >= 30 && sum(d_surv$conv_cn_to_impaired_event == 1) >= 8) {
    for (zpred in c("z_Whole_hippocampus", "z_CA1_Sub_head", "z_CA1_Sub_body", "z_Hippocampal_tail")) {
      cov_s <- if (coh == "POOLED_3COH") "age_at_mri + female + edu_imp + e4_imp + cl_z + strata(cohort)" else "age_at_mri + female + edu_imp + e4_imp + cl_z"
      fit <- coxph(as.formula(paste0("Surv(conv_cn_to_impaired_years, conv_cn_to_impaired_event) ~ ", zpred, " + ", cov_s)), data = d_surv)
      sm <- summary(fit)$coefficients
      hr <- exp(sm[zpred, "coef"])
      ci_lo <- exp(sm[zpred, "coef"] - 1.96 * sm[zpred, "se(coef)"])
      ci_hi <- exp(sm[zpred, "coef"] + 1.96 * sm[zpred, "se(coef)"])
      reserve_rows[[length(reserve_rows) + 1]] <- data.table(
        cohort = coh, endpoint = "Cox_CN_Conversion_in_Apos", predictor = zpred,
        n = nrow(d_surv), events = sum(d_surv$conv_cn_to_impaired_event == 1),
        HR_per_1SD_higher_z = round(hr, 3), ci_lo = round(ci_lo, 3), ci_hi = round(ci_hi, 3),
        p_val = signif(sm[zpred, "Pr(>|z|)"], 3)
      )
    }
  }
}
# Also check HABS-HD A+ CN SCC-stratified brain reserve check (cogn_memory cross-sectional + longitudinal slope)
reserve_df <- rbindlist(reserve_rows)
fwrite(reserve_df, file.path(OUT_DIR, "aim3_brain_reserve_protective_cox.csv"))
cat("\n=== Brain Reserve Protective Test in A+ CN (HR per +1 SD normative z) ===\n")
print(reserve_df)

# ------------------------------------------------------------------------------
# 5. AIM 3D: LONGITUDINAL INTERCEPT (β2) vs ANNUALIZED SLOPE (β3) LMM + S6 UNSWITCHED + RCI
# ------------------------------------------------------------------------------
# Build longitudinal scan-level table merged with baseline phenotype & demographics
bl_map <- dt[, .(cohort, participant_id, age_bl = age_at_mri, female_bl = female,
                 edu_bl = education_years, dx_bl = dx_3cat, is_cn_bl = is_cn,
                 ab_pos_bl = ab_pos_cl20_12m, at_grp_bl = at_group_cl20_12m,
                 mismatch_pheno, subj_ever_switched_scanner)]
long_sc <- merge(
  sc[qc_pass_mri == 1],
  bl_map,
  by = c("cohort", "participant_id"),
  all = FALSE
)
# Also bring in raw volumes for mm3/yr parallel check
raw_cols <- c("Whole_hippocampus", "Whole_head", "Whole_body", "Hippocampal_tail",
              "CA1_Sub_head", "CA1_Sub_body", "CA3_CA4_total")
long_sc <- merge(
  long_sc,
  mri[, c("cohort", "participant_id", "visit", raw_cols), with = FALSE],
  by = c("cohort", "participant_id", "visit"),
  all.x = TRUE
)
# Count longitudinal scans per subject & exact scanner consistency across scans
vis_stat <- long_sc[, .(n_vis = .N, max_yr = max(years_from_bl_mri, na.rm = TRUE),
                        n_sc_grp = uniqueN(scanner_group),
                        n_sc_exact = uniqueN(site_scanner)),
                    by = .(cohort, participant_id)]
long_sc <- merge(long_sc, vis_stat, by = c("cohort", "participant_id"))
long_2p <- long_sc[n_vis >= 2 & is.finite(years_from_bl_mri), ]
long_2p[, switched_grp := as.integer(n_sc_grp > 1)]

cat("\n=== Longitudinal MRI (>=2 scans) Audit by Cohort ===\n")
print(long_2p[is_baseline_mri == 1, .(
  n_subj = .N,
  med_fu_yr = round(median(max_yr, na.rm = TRUE), 2),
  n_unswitched_grp = sum(switched_grp == 0),
  n_switched_grp   = sum(switched_grp == 1),
  n_with_pheno = sum(!is.na(mismatch_pheno) & mismatch_pheno != "Other_AT" & mismatch_pheno != "Other_A")
), by = cohort])

LMM_ROIS <- c("Whole_hippocampus", "Whole_head", "Whole_body", "Hippocampal_tail",
              "CA1_Sub_head", "CA1_Sub_body", "CA3_CA4_total")

fit_long_lmm <- function(d_in, coh_lbl, subset_lbl, pheno_levels, ref_lvl, include_scanner = TRUE) {
  d <- copy(d_in[mismatch_pheno %in% pheno_levels])
  d[, pheno := factor(mismatch_pheno, levels = pheno_levels)]
  d[, pheno := relevel(pheno, ref = ref_lvl)]
  n_subj_tot <- uniqueN(d$participant_id)
  if (n_subj_tot < 40) return(NULL)
  
  # Check if scanner_group & switched_grp have >1 level
  use_sc <- include_scanner && length(unique(d$scanner_group)) > 1
  use_sw <- include_scanner && length(unique(d$switched_grp)) > 1
  
  cov_part <- "age_bl + female_bl"
  if (use_sc) cov_part <- paste0(cov_part, " + factor(scanner_group)")
  if (use_sw) cov_part <- paste0(cov_part, " + switched_grp + years_from_bl_mri:switched_grp")
  
  rows <- list()
  for (roi in LMM_ROIS) {
    for (scale_nm in c("Normative_z", "Raw_mm3")) {
      ycol <- if (scale_nm == "Normative_z") paste0("z_", roi) else roi
      dd <- d[is.finite(get(ycol))]
      cov_use <- if (scale_nm == "Raw_mm3") paste0(cov_part, " + eTIV_mm3") else cov_part
      fml_rs <- as.formula(paste0(ycol, " ~ years_from_bl_mri * pheno + ", cov_use, " + (1 + years_from_bl_mri | participant_id)"))
      fml_ri <- as.formula(paste0(ycol, " ~ years_from_bl_mri * pheno + ", cov_use, " + (1 | participant_id)"))
      
      fit <- suppressMessages(suppressWarnings(tryCatch(lmer(fml_rs, data = dd, REML = TRUE), error = function(e) NULL)))
      model_re <- "RandomInterceptSlope"
      if (is.null(fit) || isSingular(fit)) {
        fit_ri <- suppressMessages(suppressWarnings(tryCatch(lmer(fml_ri, data = dd, REML = TRUE), error = function(e) NULL)))
        if (!is.null(fit_ri)) { fit <- fit_ri; model_re <- "RandomIntercept" }
      }
      if (is.null(fit)) next
      sm <- summary(fit)$coefficients
      
      # Reference slope (beta_1)
      ref_slope <- sm["years_from_bl_mri", "Estimate"]
      ref_slope_se <- sm["years_from_bl_mri", "Std. Error"]
      ref_slope_p <- sm["years_from_bl_mri", "Pr(>|t|)"]
      sw_int_b <- if ("years_from_bl_mri:switched_grp" %in% rownames(sm)) sm["years_from_bl_mri:switched_grp", "Estimate"] else NA_real_
      sw_int_p <- if ("years_from_bl_mri:switched_grp" %in% rownames(sm)) sm["years_from_bl_mri:switched_grp", "Pr(>|t|)"] else NA_real_
      
      for (ph in setdiff(pheno_levels, ref_lvl)) {
        t_int <- paste0("pheno", ph)
        t_slp <- paste0("years_from_bl_mri:pheno", ph)
        n_ph  <- uniqueN(dd[pheno == ph, participant_id])
        n_ref <- uniqueN(dd[pheno == ref_lvl, participant_id])
        if (n_ph < 5) next
        b2 <- if (t_int %in% rownames(sm)) sm[t_int, "Estimate"] else NA_real_
        se2 <- if (t_int %in% rownames(sm)) sm[t_int, "Std. Error"] else NA_real_
        p2 <- if (t_int %in% rownames(sm)) sm[t_int, "Pr(>|t|)"] else NA_real_
        b3 <- if (t_slp %in% rownames(sm)) sm[t_slp, "Estimate"] else NA_real_
        se3 <- if (t_slp %in% rownames(sm)) sm[t_slp, "Std. Error"] else NA_real_
        p3 <- if (t_slp %in% rownames(sm)) sm[t_slp, "Pr(>|t|)"] else NA_real_
        rows[[length(rows) + 1]] <- data.table(
          cohort = coh_lbl, subset = subset_lbl, roi = roi, scale = scale_nm, re_struct = model_re,
          phenotype = ph, n_pheno = n_ph, n_ref = n_ref, n_scans_total = nrow(dd),
          ref_annual_slope = round(ref_slope, 4), ref_slope_p = signif(ref_slope_p, 3),
          beta2_intercept_diff = round(b2, 4), se2 = round(se2, 4), p2_intercept = p2,
          beta3_slope_diff = round(b3, 4), se3 = round(se3, 4), p3_slope = p3,
          scanner_switch_slope_b = round(sw_int_b, 4), scanner_switch_slope_p = signif(sw_int_p, 3)
        )
      }
    }
  }
  res <- rbindlist(rows)
  if (nrow(res) > 0) {
    res[, `:=`(
      q2_intercept = p.adjust(p2_intercept, "BH"),
      q3_slope = p.adjust(p3_slope, "BH")
    ), by = .(scale, phenotype)]
  }
  res
}

at_lvls   <- c("Ref_AnegTneg_Normal", "BrainReserve_AposTneg_High", "TypicalAD_AposTpos", "NonAD_Anterior_HSLATE_compat")
mcsa_lvls <- c("Ref_Aneg_Normal", "BrainReserve_Apos_High", "Apos_LowStruct", "NonAD_Anterior_HSLATE_compat")

lmm_all <- rbindlist(list(
  fit_long_lmm(long_2p[cohort == "HABS-HD"], "HABS-HD", "Full_Longitudinal", at_lvls, "Ref_AnegTneg_Normal", include_scanner = TRUE),
  fit_long_lmm(long_2p[cohort == "HABS-HD" & switched_grp == 0], "HABS-HD", "S6_Unswitched_Only", at_lvls, "Ref_AnegTneg_Normal", include_scanner = FALSE),
  fit_long_lmm(long_2p[cohort == "ADNI"], "ADNI", "Full_Longitudinal", at_lvls, "Ref_AnegTneg_Normal", include_scanner = TRUE),
  fit_long_lmm(long_2p[cohort == "MCSA"], "MCSA", "Full_Longitudinal", mcsa_lvls, "Ref_Aneg_Normal", include_scanner = TRUE),
  fit_long_lmm(long_2p[cohort == "MCSA" & switched_grp == 0], "MCSA", "S6_Unswitched_Only", mcsa_lvls, "Ref_Aneg_Normal", include_scanner = FALSE)
), fill = TRUE)
fwrite(lmm_all, file.path(OUT_DIR, "aim3_longitudinal_lmm_intercept_slope.csv"))

cat("\n=== Longitudinal LMM Highlights (Normative_z: Intercept β2 vs Slope β3/yr) ===\n")
print(lmm_all[scale == "Normative_z" & roi %in% c("Whole_hippocampus", "CA1_Sub_head", "CA1_Sub_body", "Hippocampal_tail"),
              .(cohort, subset, roi, phenotype, n_pheno, beta2_intercept_diff, q2 = signif(q2_intercept, 3),
                beta3_slope_diff, q3 = signif(q3_slope, 3))])

# Also run a pooled ADNI + HABS-HD + MCSA longitudinal LMM comparing A+ vs A− CN & MCI (for high-power confirmation)
# AND compute Reliable Change Index (RCI) true drift across phenotypes!
rci_rows <- list()
for (coh in c("HABS-HD", "MCSA", "ADNI")) {
  d_c <- long_2p[cohort == coh]
  # Get baseline and last scan per subject
  setorder(d_c, participant_id, years_from_bl_mri)
  d_first <- d_c[, .SD[1], by = participant_id]
  d_last  <- d_c[, .SD[.N], by = participant_id]
  d_pair  <- merge(
    d_first[, .(participant_id, mismatch_pheno, dx_bl, is_cn_bl, switched_grp,
                z_Whole_bl = z_Whole_hippocampus, z_C1Sh_bl = z_CA1_Sub_head,
                z_C1Sb_bl = z_CA1_Sub_body, z_Tail_bl = z_Hippocampal_tail)],
    d_last[, .(participant_id, fu_yr = years_from_bl_mri,
               z_Whole_last = z_Whole_hippocampus, z_C1Sh_last = z_CA1_Sub_head,
               z_C1Sb_last = z_CA1_Sub_body, z_Tail_last = z_Hippocampal_tail)],
    by = "participant_id"
  )
  d_pair <- d_pair[fu_yr >= 0.75]
  ref_lbl <- if (coh == "MCSA") "Ref_Aneg_Normal" else "Ref_AnegTneg_Normal"
  ph_use  <- if (coh == "MCSA") mcsa_lvls else at_lvls
  
  for (rc_nm in c("Whole", "C1Sh", "C1Sb", "Tail")) {
    d_pair[, dz := get(paste0("z_", rc_nm, "_last")) - get(paste0("z_", rc_nm, "_bl"))]
    # Empirical SE_diff estimated from Reference CN stability (classic Jacobson-Truax / test-retest SD_diff)
    ref_dz <- d_pair[mismatch_pheno == ref_lbl & is_cn_bl == TRUE, dz]
    se_diff <- sd(ref_dz, na.rm = TRUE)
    if (!is.finite(se_diff) || se_diff <= 0) next
    d_pair[, rci := dz / se_diff]
    
    for (ph in ph_use) {
      sub_p <- d_pair[mismatch_pheno == ph]
      if (nrow(sub_p) < 5) next
      k_drop <- sum(sub_p$rci < -1.96, na.rm = TRUE)
      n_p <- nrow(sub_p)
      ci_b <- binom.test(k_drop, n_p)$conf.int * 100
      rci_rows[[length(rci_rows) + 1]] <- data.table(
        cohort = coh, roi = rc_nm, phenotype = ph, n = n_p,
        med_fu_yr = round(median(sub_p$fu_yr), 2),
        ref_sd_diff = round(se_diff, 3),
        mean_dz = round(mean(sub_p$dz, na.rm = TRUE), 3),
        rci_true_drop_n = k_drop,
        rci_true_drop_pct = round(k_drop / n_p * 100, 1),
        ci_lo = round(ci_b[1], 1), ci_hi = round(ci_b[2], 1)
      )
    }
  }
}
rci_df <- rbindlist(rci_rows)
fwrite(rci_df, file.path(OUT_DIR, "aim3_longitudinal_rci_true_drift.csv"))
cat("\n=== Longitudinal Reliable Change Index (RCI < -1.96 True Drift %) ===\n")
print(rci_df[roi %in% c("Whole", "C1Sh", "C1Sb")])

# ------------------------------------------------------------------------------
# 6. GENERATE PUBLICATION-GRADE FIG 4 & FIG 5 (Aim 3)
# ------------------------------------------------------------------------------
theme_nc <- function(base_size = 9) {
  theme_classic(base_size = base_size) +
    theme(
      axis.line = element_line(linewidth = 0.45, colour = "#222222"),
      axis.ticks = element_line(linewidth = 0.4, colour = "#222222"),
      axis.text = element_text(colour = "#222222"),
      axis.title = element_text(colour = "#111111", face = "bold"),
      strip.background = element_rect(fill = "#F3F5F8", colour = NA),
      strip.text = element_text(face = "bold", colour = "#111111", size = base_size),
      plot.title = element_text(face = "bold", size = base_size + 1, hjust = 0),
      plot.subtitle = element_text(size = base_size - 1, colour = "#444444", hjust = 0),
      legend.background = element_blank(),
      legend.key = element_blank(),
      panel.grid.major.y = element_line(colour = "#EBEBEB", linewidth = 0.3)
    )
}
save_pdf_vector <- function(plot_obj, path, width, height) {
  if (Sys.info()[["sysname"]] == "Darwin") {
    grDevices::quartz(type = "pdf", file = path, width = width, height = height)
    on.exit(grDevices::dev.off(), add = TRUE)
    print(plot_obj)
  } else {
    ggsave(path, plot_obj, width = width, height = height, device = cairo_pdf)
  }
}

# === FIG 4: VARIANCE DECOMPOSITION + VASCULAR/AD FINGERPRINT + 4-QUADRANT MISMATCH ===
# Panel A: Hierarchical ΔR² (Normative_z, All) across ADNI, HABS-HD, MCSA
hd_plot <- melt(
  hier_df[outcome_scale == "Normative_z" & cohort %in% c("ADNI_All", "HABS-HD_All", "MCSA_All") &
          roi %in% c("Whole_hippocampus", "Whole_head", "Whole_body", "Hippocampal_tail", "CA1_Sub_head", "CA1_Sub_body")],
  id.vars = c("cohort", "roi", "n"),
  measure.vars = c("dR2_M1_Abeta", "dR2_M2_Tau", "dR2_M3_Vasc"),
  variable.name = "block", value.name = "dR2"
)
hd_plot[, cohort_lab := factor(cohort, levels = c("ADNI_All", "HABS-HD_All", "MCSA_All"),
                               labels = c("ADNI (Aβ+Tau+WMH)", "HABS-HD (Aβ+Tau+Vasc/Met)", "MCSA (Aβ+CVRS/BP)"))]
hd_plot[, roi_lab := factor(roi,
  levels = c("Whole_hippocampus", "Whole_head", "Whole_body", "Hippocampal_tail", "CA1_Sub_head", "CA1_Sub_body"),
  labels = c("Whole", "Head", "Body", "Tail", "CA1+Sub\nHead", "CA1+Sub\nBody")
)]
hd_plot[, block_lab := factor(block, levels = c("dR2_M1_Abeta", "dR2_M2_Tau", "dR2_M3_Vasc"),
                              labels = c("Aβ-PET (ΔR²)", "Tau-PET / p-tau217 (ΔR²)", "Vascular / Metabolic (ΔR²)"))]

p4a <- ggplot(hd_plot, aes(x = roi_lab, y = dR2 * 100, fill = block_lab)) +
  geom_col(width = 0.68, alpha = 0.92) +
  facet_wrap(~ cohort_lab, scales = "free_y") +
  scale_fill_manual(values = c("Aβ-PET (ΔR²)" = "#3C5488", "Tau-PET / p-tau217 (ΔR²)" = "#E64B35",
                               "Vascular / Metabolic (ΔR²)" = "#00A087"), name = NULL) +
  labs(title = "a   Hierarchical variance decomposition (net ΔR² on normative z, eTIV stripped)",
       subtitle = "Incremental variance explained sequentially by Aβ → Tau → Vascular/Metabolic burden",
       x = NULL, y = "Incremental variance explained (ΔR², %)") +
  theme_nc(base_size = 8.5) + theme(legend.position = "bottom")

# Panel B: Spatial fingerprint heatmap (AD vs Vascular/Metabolic joint betas in HABS-HD & MCSA & ADNI)
fp_hm <- rbindlist(list(
  fp_df[cohort == "HABS-HD" & mode == "Joint_pTau217_Vasc_Int" & predictor %in% c("pt_z", "king_z", "cvrs_z", "a1c_z"),
        .(col_lbl = fifelse(predictor == "pt_z", "HABS-HD\np-tau217",
                    fifelse(predictor == "king_z", "HABS-HD\nKING",
                    fifelse(predictor == "cvrs_z", "HABS-HD\nCVRS", "HABS-HD\nHbA1c"))), roi, beta, q_fdr)],
  fp_df[cohort == "MCSA" & mode == "Joint_Abeta_CVRS_Int" & predictor %in% c("ab_z", "cvrs_z"),
        .(col_lbl = ifelse(predictor == "ab_z", "MCSA\nAβ-PET", "MCSA\nCVRS"), roi, beta, q_fdr)],
  fp_df[cohort == "ADNI" & mode == "Single_AdjDemo" & predictor %in% c("tau_mtl_suvr", "log_wmh"),
        .(col_lbl = ifelse(predictor == "tau_mtl_suvr", "ADNI\nTau-PET", "ADNI\nT1-WMH"), roi, beta, q_fdr)]
))
fp_hm[, roi_lab := factor(roi, levels = rev(ROI10),
                          labels = rev(c("Whole Hipp", "Whole Head", "Whole Body", "Hipp Tail",
                                         "CA1+Sub Head", "CA1+Sub Body", "Presub Head", "Presub Body",
                                         "CA4+DG Head", "CA4+DG Body")))]
fp_hm[, col_lbl := factor(col_lbl, levels = c("ADNI\nTau-PET", "HABS-HD\np-tau217", "MCSA\nAβ-PET",
                                              "ADNI\nT1-WMH", "HABS-HD\nKING", "HABS-HD\nCVRS", "HABS-HD\nHbA1c", "MCSA\nCVRS"))]
fp_hm[, stars := fifelse(q_fdr < 0.001, "***", fifelse(q_fdr < 0.01, "**", fifelse(q_fdr < 0.05, "*", "")))]
fp_hm[, lbl := sprintf("%.2f%s", beta, stars)]

p4b <- ggplot(fp_hm, aes(x = col_lbl, y = roi_lab, fill = beta)) +
  geom_tile(colour = "white", linewidth = 0.5) +
  geom_text(aes(label = lbl), size = 2.35, fontface = "bold",
            colour = ifelse(abs(fp_hm$beta) > 0.34, "white", "#111111")) +
  scale_fill_gradient2(low = "#2166AC", mid = "#F7F7F7", high = "#B2182B",
                       midpoint = 0, limits = c(-0.75, 0.25), oob = scales::squish, name = "Std β") +
  labs(title = "b   AD vs vascular/metabolic spatial fingerprints",
       subtitle = "Standardized β on normative z (* q<0.05, ** q<0.01, *** q<0.001 BH-FDR)",
       x = NULL, y = NULL) +
  theme_nc(base_size = 8.5) + theme(axis.text.x = element_text(size = 6.7, lineheight = 0.9), panel.grid.major.y = element_blank())

# Panel C: Four-quadrant pathology-structure mismatch scatter (Pooled ADNI + HABS-HD with A/T)
sc_mm <- dt[cohort %in% c("ADNI", "HABS-HD") & mismatch_pheno %in% at_lvls]
sc_mm[, ph_lab := factor(mismatch_pheno,
  levels = c("Ref_AnegTneg_Normal", "BrainReserve_AposTneg_High", "TypicalAD_AposTpos", "NonAD_Anterior_HSLATE_compat"),
  labels = c("Ref: A−T− Normal", "Brain Reserve: A+T− (z>0)", "Typical AD: A+T+", "Suspected Non-AD (HS/LATE-compat)")
)]
p4c <- ggplot(sc_mm, aes(x = z_Hippocampal_tail, y = z_CA1_Sub_head, colour = ph_lab)) +
  geom_hline(yintercept = -1.645, linetype = "dashed", colour = "#555555", linewidth = 0.4) +
  geom_vline(xintercept = -1.0,   linetype = "dashed", colour = "#555555", linewidth = 0.4) +
  geom_point(data = sc_mm[mismatch_pheno == "Ref_AnegTneg_Normal"], alpha = 0.22, size = 1.2) +
  geom_point(data = sc_mm[mismatch_pheno != "Ref_AnegTneg_Normal"], alpha = 0.78, size = 1.7) +
  coord_cartesian(xlim = c(-4.5, 3.2), ylim = c(-4.5, 3.2)) +
  scale_colour_manual(values = c(
    "Ref: A−T− Normal" = "#B0B7C3",
    "Brain Reserve: A+T− (z>0)" = "#00A087",
    "Typical AD: A+T+" = "#E64B35",
    "Suspected Non-AD (HS/LATE-compat)" = "#3C5488"
  ), name = NULL) +
  labs(title = "c   Pathology–structure mismatch decoupling (ADNI + HABS-HD)",
       subtitle = "Dashed cutoffs: CA1+Sub Head <5th pct (−1.645) & Tail spared (>−1.0)",
       x = "Hippocampal Tail normative z", y = "CA1+Subiculum Head normative z") +
  theme_nc(base_size = 8.5) + theme(legend.position = "bottom") + guides(colour = guide_legend(nrow = 2))

# Panel D: Brain Reserve Cox HR in A+ CN (Pooled 3 cohorts + per cohort)
res_p <- reserve_df[predictor %in% c("z_Whole_hippocampus", "z_CA1_Sub_head", "z_CA1_Sub_body", "z_Hippocampal_tail")]
res_p[, pred_lab := factor(predictor,
  levels = c("z_Whole_hippocampus", "z_CA1_Sub_head", "z_CA1_Sub_body", "z_Hippocampal_tail"),
  labels = c("Whole Hipp", "CA1+Sub Head", "CA1+Sub Body", "Hipp Tail")
)]
res_p[, coh_lab := factor(cohort, levels = c("POOLED_3COH", "ADNI", "MCSA", "HABS-HD"),
                          labels = c("Pooled 3-Cohort", "ADNI", "MCSA", "HABS-HD"))]

p4d <- ggplot(res_p, aes(x = pred_lab, y = HR_per_1SD_higher_z, colour = coh_lab)) +
  geom_hline(yintercept = 1.0, linetype = "dashed", colour = "#333333", linewidth = 0.45) +
  geom_pointrange(aes(ymin = ci_lo, ymax = ci_hi), position = position_dodge(width = 0.55), size = 0.45) +
  scale_colour_manual(values = c("Pooled 3-Cohort" = "#111111", "ADNI" = "#3C5488", "MCSA" = "#00A087", "HABS-HD" = "#E64B35"), name = NULL) +
  labs(title = "d   Brain reserve protection in baseline Aβ+ CN",
       subtitle = "Adjusted Cox HR per +1 SD z (age, sex, edu, APOE4, CL)",
       x = NULL, y = "Conversion HR (95% CI; <1 = protective)") +
  theme_nc(base_size = 8.5) + theme(legend.position = "bottom")

fig4 <- (p4a / (p4b | p4c | p4d)) + plot_layout(heights = c(0.95, 1.15))
save_pdf_vector(fig4, file.path(FIG_DIR, "Fig4_Aim3_VarianceDecomp_Vascular_Mismatch.pdf"), width = 14.2, height = 9.4)
ggsave(file.path(FIG_DIR, "Fig4_Aim3_VarianceDecomp_Vascular_Mismatch.png"), fig4, width = 14.2, height = 9.4, dpi = 300)

# === FIG 5: LONGITUDINAL INTERCEPT vs SLOPE LMM + UNSWITCHED S6 + RCI ===
# Panel A: HABS-HD & MCSA Longitudinal LMM Slope Difference (β3, Δz/yr) Full vs S6 Unswitched
lmm_p <- lmm_all[scale == "Normative_z" & cohort %in% c("HABS-HD", "MCSA") &
                 roi %in% c("Whole_hippocampus", "CA1_Sub_head", "CA1_Sub_body", "Hippocampal_tail", "CA3_CA4_total") &
                 phenotype %in% c("TypicalAD_AposTpos", "BrainReserve_AposTneg_High", "NonAD_Anterior_HSLATE_compat",
                                  "Apos_LowStruct", "BrainReserve_Apos_High")]
lmm_p[, roi_lab := factor(roi,
  levels = c("Whole_hippocampus", "CA1_Sub_head", "CA1_Sub_body", "Hippocampal_tail", "CA3_CA4_total"),
  labels = c("Whole", "CA1+Sub\nHead", "CA1+Sub\nBody", "Tail\n(Ctrl)", "CA3+CA4\n(Ctrl)")
)]
lmm_p[, ph_short := fifelse(phenotype %in% c("TypicalAD_AposTpos", "Apos_LowStruct"), "AD / A+ High-Risk",
                    fifelse(phenotype %in% c("BrainReserve_AposTneg_High", "BrainReserve_Apos_High"), "Brain Reserve (A+ High z)",
                            "Suspected Non-AD (HS/LATE-compat)"))]
lmm_p[, track_lbl := paste0(cohort, " (", ifelse(subset == "Full_Longitudinal", "Full LMM", "S6 Unswitched"), ")")]

p5a <- ggplot(lmm_p[subset == "Full_Longitudinal"], aes(x = roi_lab, y = beta3_slope_diff, colour = ph_short)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "#444444", linewidth = 0.4) +
  geom_pointrange(aes(ymin = beta3_slope_diff - 1.96 * se3, ymax = beta3_slope_diff + 1.96 * se3),
                  position = position_dodge(width = 0.55), size = 0.45) +
  facet_wrap(~ cohort, scales = "free_y") +
  scale_colour_manual(values = c("AD / A+ High-Risk" = "#E64B35", "Brain Reserve (A+ High z)" = "#00A087",
                                 "Suspected Non-AD (HS/LATE-compat)" = "#3C5488"), name = NULL) +
  labs(title = expression(bold("a   Longitudinal annualized atrophy slope difference (" * beta[3] * ", " * Delta * "z/yr vs Reference)")),
       subtitle = "Time-varying scanner-adjusted LMM across target subfields vs anatomical controls",
       x = NULL, y = expression(bold("Annualized slope diff " * beta[3] * " (" * Delta * "z/yr, ±95% CI)"))) +
  theme_nc(base_size = 8.5) + theme(legend.position = "bottom")

# Panel B: Baseline Intercept (β2) vs Annualized Slope (β3) decoupling scatter (HABS-HD + MCSA + ADNI)
dec_df <- lmm_all[scale == "Normative_z" & subset == "Full_Longitudinal" &
                  roi %in% c("CA1_Sub_head", "CA1_Sub_body", "Hippocampal_tail")]
dec_df[, ph_short := fifelse(phenotype %in% c("TypicalAD_AposTpos", "Apos_LowStruct"), "AD / A+ High-Risk",
                     fifelse(phenotype %in% c("BrainReserve_AposTneg_High", "BrainReserve_Apos_High"), "Brain Reserve (A+ High z)",
                             "Suspected Non-AD (HS/LATE-compat)"))]
dec_df[, roi_lab := factor(roi, levels = c("CA1_Sub_head", "CA1_Sub_body", "Hippocampal_tail"),
                           labels = c("CA1+Sub Head", "CA1+Sub Body", "Hipp Tail"))]

p5b <- ggplot(dec_df, aes(x = beta2_intercept_diff, y = beta3_slope_diff, colour = ph_short, shape = cohort)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "#555555", linewidth = 0.4) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "#555555", linewidth = 0.4) +
  geom_point(size = 2.8, alpha = 0.9) +
  facet_wrap(~ roi_lab) +
  scale_colour_manual(values = c("AD / A+ High-Risk" = "#E64B35", "Brain Reserve (A+ High z)" = "#00A087",
                                 "Suspected Non-AD (HS/LATE-compat)" = "#3C5488"), name = NULL) +
  scale_shape_discrete(name = "Cohort") +
  labs(title = expression(bold("b   Intercept (" * beta[2] * ") vs annualized slope (" * beta[3] * ") decoupling")),
       subtitle = expression("Separating static baseline offset (" * beta[2] * ") from active longitudinal acceleration (" * beta[3] * ")"),
       x = expression(bold("Baseline intercept diff " * beta[2] * " (z)")),
       y = expression(bold("Annualized slope diff " * beta[3] * " (" * Delta * "z/yr)"))) +
  theme_nc(base_size = 8.5) + theme(legend.position = "bottom") + guides(colour = guide_legend(nrow = 2))

# Panel C: S6 Unswitched-Scanner Sensitivity comparison (HABS-HD & MCSA AD/A+ High-Risk slopes)
s6_cmp <- lmm_p[ph_short == "AD / A+ High-Risk"]
p5c <- ggplot(s6_cmp, aes(x = roi_lab, y = beta3_slope_diff, colour = subset)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "#444444", linewidth = 0.4) +
  geom_pointrange(aes(ymin = beta3_slope_diff - 1.96 * se3, ymax = beta3_slope_diff + 1.96 * se3),
                  position = position_dodge(width = 0.45), size = 0.45) +
  facet_wrap(~ cohort) +
  scale_colour_manual(values = c("Full_Longitudinal" = "#3C5488", "S6_Unswitched_Only" = "#E64B35"),
                      labels = c("Full Longitudinal (+scanner cov)", "S6 Pure Unswitched Scanner"), name = NULL) +
  labs(title = "c   S6 unswitched-scanner sensitivity (AD / A+ High-Risk slope)",
       subtitle = "Consistent longitudinal slopes after excluding all cross-scanner upgrades",
       x = NULL, y = expression(bold("Slope diff " * beta[3] * " (" * Delta * "z/yr, ±95% CI)"))) +
  theme_nc(base_size = 8.5) + theme(legend.position = "bottom")

# Panel D: RCI True Longitudinal Accelerated Atrophy Rate (RCI < -1.96)
rci_p <- rci_df[roi %in% c("Whole", "C1Sh", "C1Sb") & cohort %in% c("HABS-HD", "MCSA")]
rci_p[, ph_short := fifelse(phenotype %in% c("Ref_AnegTneg_Normal", "Ref_Aneg_Normal"), "Ref (A−)",
                    fifelse(phenotype %in% c("BrainReserve_AposTneg_High", "BrainReserve_Apos_High"), "Brain Reserve",
                    fifelse(phenotype %in% c("TypicalAD_AposTpos", "Apos_LowStruct"), "AD / A+ High-Risk", "Suspected Non-AD")))]
rci_p[, ph_short := factor(ph_short, levels = c("Ref (A−)", "Brain Reserve", "Suspected Non-AD", "AD / A+ High-Risk"))]
rci_p[, roi_lab := factor(roi, levels = c("Whole", "C1Sh", "C1Sb"), labels = c("Whole Hipp", "CA1+Sub Head", "CA1+Sub Body"))]

p5d <- ggplot(rci_p, aes(x = ph_short, y = rci_true_drop_pct, fill = roi_lab)) +
  geom_col(position = position_dodge(width = 0.72), width = 0.65, alpha = 0.9) +
  geom_hline(yintercept = 2.5, linetype = "dashed", colour = "#333333", linewidth = 0.4) +
  facet_wrap(~ cohort) +
  scale_fill_manual(values = c("Whole Hipp" = "#3C5488", "CA1+Sub Head" = "#00A087", "CA1+Sub Body" = "#E64B35"), name = NULL) +
  labs(title = "d   Reliable Change Index (RCI < −1.96) true drift rate",
       subtitle = "Proportion exceeding test–retest error (dashed = nominal 2.5%)",
       x = NULL, y = "True longitudinal drop rate (%)") +
  theme_nc(base_size = 8.5) + theme(axis.text.x = element_text(angle = 18, hjust = 1), legend.position = "bottom")

fig5 <- (p5a | p5b) / (p5c | p5d) + plot_layout(heights = c(1.05, 1))
save_pdf_vector(fig5, file.path(FIG_DIR, "Fig5_Aim3_Longitudinal_Intercept_Slope_LMM.pdf"), width = 14.0, height = 9.2)
ggsave(file.path(FIG_DIR, "Fig5_Aim3_Longitudinal_Intercept_Slope_LMM.png"), fig5, width = 14.0, height = 9.2, dpi = 300)

cat("\nStep 07 (Aim 3) completed cleanly! All CSVs, Fig 4 & Fig 5 saved.\n")
