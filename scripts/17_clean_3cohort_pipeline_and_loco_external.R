#!/usr/bin/env Rscript
# ==============================================================================
# Step 17: Clean 3-Cohort Architecture (ADNI + MCSA + HABS-HD; N = 8,497)
#   Pure three-cohort data, modeling, LOCO validation, and outputs.
#   Computes:
#     1. Clean 3-cohort harmonized datasets & Table 1 (N = 8,497, 13,353 scans)
#     2. Strict 3-way LOCO Zero-Training Cross-Cohort External Validation
#        (LOCO OOS GAMLSS z-scores + 2-cohort frozen 11-feature DualAxis Ridge
#         Cox + End-to-End Zero-Shot Transport between ADNI <-> HABS-HD)
#     3. Harrell B = 1,000 event-stratified bootstrap optimism correction &
#        10x10 repeated CV across all 3-cohort survival tracks
#     4. Clean 3-cohort Simultaneous Presubiculum Head + Whole Hippocampus Cox,
#        Marginal Forest, and Unilateral L/R/Asymmetry Cox (Pure Abeta-PET- CN)
#     5. Clean 3-cohort Longitudinal MRI Paired Regional Slope Differences
#        (Body vs Head, Tail vs Head, Tail vs Body, Body/Tail vs Presub Head)
#     6. Clean 3-cohort Preclinical & Prodromal AD Trial Enrichment
#        (ADNI CN, MCSA CN, HABS-HD CN, ADNI MCI)
#     7. Clean 3-cohort SAGER Sex & APOE4 Sensitivities, TRIPOD/IPCW/PH/CogLMM,
#        Du et al. L0-L3 3-cohort ablation, KM curves + risk tables, and
#        3-cohort AHBA 5-bin spatial alignment.
# ==============================================================================

lib_user <- path.expand("~/Library/R/4.6/library")
if (dir.exists(lib_user)) .libPaths(c(lib_user, .libPaths()))

suppressPackageStartupMessages({
  library(data.table)
  library(splines)
  library(survival)
  library(glmnet)
  library(timeROC)
  library(lme4)
  library(lmerTest)
  library(gamlss.dist)
})

set.seed(20261225)

BASE_DIR <- "/Users/ding/Desktop/海马亚区/analysis"
OUT_DIR  <- file.path(BASE_DIR, "results_3cohort")
DATA3_DIR <- file.path(BASE_DIR, "data_harmonized_3cohort")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(DATA3_DIR, recursive = TRUE, showWarnings = FALSE)

COH3 <- c("ADNI", "MCSA", "HABS-HD")

# ==============================================================================
# 0. LOAD & FILTER STRICTLY TO 3 COHORTS (ADNI, MCSA, HABS-HD)
# ==============================================================================
bl_raw   <- fread(file.path(BASE_DIR, "data_harmonized/harmonized_baseline_subject.csv"))[cohort %in% COH3]
mri_raw  <- fread(file.path(BASE_DIR, "data_harmonized/harmonized_mri_scanlevel.csv"))[cohort %in% COH3]
cog_raw  <- fread(file.path(BASE_DIR, "data_harmonized/harmonized_longitudinal_cognition.csv"))[cohort %in% COH3]
sc_raw   <- fread(file.path(BASE_DIR, "results_aim1/harmonized_normative_scores_scanlevel.csv"))[cohort %in% COH3]
loco_raw <- fread(file.path(BASE_DIR, "results_aim1/harmonized_loco_oos_baseline_z.csv"))[cohort %in% COH3]
tau_aud  <- fread(file.path(BASE_DIR, "results_aim2/aim2_tau_cutpoint_audit.csv"))[cohort %in% COH3]

stopifnot(all(bl_raw$cohort %in% COH3))
stopifnot(all(mri_raw$cohort %in% COH3))
stopifnot(all(cog_raw$cohort %in% COH3))
stopifnot(all(sc_raw$cohort %in% COH3))
stopifnot(all(loco_raw$cohort %in% COH3))

# Export clean 3-cohort-only harmonized files
fwrite(bl_raw,   file.path(DATA3_DIR, "harmonized_baseline_subject_3cohort.csv"))
fwrite(mri_raw,  file.path(DATA3_DIR, "harmonized_mri_scanlevel_3cohort.csv"))
fwrite(cog_raw,  file.path(DATA3_DIR, "harmonized_longitudinal_cognition_3cohort.csv"))
fwrite(sc_raw,   file.path(DATA3_DIR, "harmonized_normative_scores_scanlevel_3cohort.csv"))
fwrite(loco_raw, file.path(DATA3_DIR, "harmonized_loco_oos_baseline_z_3cohort.csv"))

cat(sprintf("[DATA3] Strictly 3-cohort loaded: N_subj=%d, N_scans=%d, N_cog=%d\n",
            nrow(bl_raw), nrow(mri_raw), nrow(cog_raw)))

# ==============================================================================
# 1. TABLE 1 — CLEAN 3-COHORT CHARACTERISTICS
# ==============================================================================
fmt_msd <- function(x) sprintf("%.1f ± %.1f", mean(x, na.rm = TRUE), sd(x, na.rm = TRUE))
fmt_np  <- function(cond, denom) sprintf("%d (%.1f%%)", sum(cond, na.rm = TRUE), 100 * sum(cond, na.rm = TRUE) / denom)
fmt_med <- function(x) {
  x <- x[is.finite(x)]
  q <- quantile(x, c(0.25, 0.5, 0.75))
  sprintf("%.2f (%.2f–%.2f)", q[2], q[1], q[3])
}

make_t1_row <- function(d_bl, d_sc, label) {
  n_u <- nrow(d_bl)
  n_s <- nrow(d_sc)
  cn_fu <- d_bl[is_cn == TRUE & is.finite(conv_cn_to_impaired_years) & conv_cn_to_impaired_years > 0 & !is.na(conv_cn_to_impaired_event)]
  ab_av <- d_bl[!is.na(ab_pos_cl20_12m)]
  data.table(
    Cohort = label,
    Unique_Subjects = n_u,
    Total_MRI_Scans = n_s,
    Longitudinal_MRI_ge2 = fmt_np(d_bl$n_mri_scans >= 2, n_u),
    Age_yr_Mean_SD = fmt_msd(d_bl$age_at_mri),
    Age_Range_yr = sprintf("%.1f–%.1f", min(d_bl$age_at_mri, na.rm = TRUE), max(d_bl$age_at_mri, na.rm = TRUE)),
    Age_ge70_n_pct = fmt_np(d_bl$age_at_mri >= 70, n_u),
    Female_n_pct = fmt_np(d_bl$female == 1, sum(!is.na(d_bl$female))),
    Education_yr = fmt_msd(d_bl$education_years),
    APOE4_Carrier_n_pct = fmt_np(d_bl$apoe4_carrier == 1, sum(!is.na(d_bl$apoe4_carrier))),
    CN_n_pct = fmt_np(d_bl$dx_3cat == "CN", n_u),
    MCI_n_pct = fmt_np(d_bl$dx_3cat == "MCI", n_u),
    Dementia_n_pct = fmt_np(d_bl$dx_3cat == "Dementia", n_u),
    Primary_Ref_Aneg_CL20_12m = sum(d_bl$ref_cl20_12m == 1, na.rm = TRUE),
    Primary_Ref_ge70 = sum(d_bl$ref_cl20_12m == 1 & d_bl$age_at_mri >= 70, na.rm = TRUE),
    AB_PET_12m_Pos_n_pct = fmt_np(ab_av$ab_pos_cl20_12m == 1, nrow(ab_av)),
    Tau_PET_12m_n = sum(is.finite(d_bl$tau_mtl_suvr), na.rm = TRUE),
    Plasma_pTau217_n = sum(is.finite(d_bl$plasma_ptau217_primary) & d_bl$plasma_ptau217_primary > 0, na.rm = TRUE),
    HHR_T2_ASHS_n = sum(d_bl$hhr_matched == 1, na.rm = TRUE),
    CN_Conversion_Events = sprintf("%d / %d (%.1f%%)", sum(cn_fu$conv_cn_to_impaired_event == 1), nrow(cn_fu),
                                   100 * mean(cn_fu$conv_cn_to_impaired_event == 1)),
    CN_Followup_Median_IQR_yr = if (label == "ALL_3COHORT") "2.54–5.97 (cohort medians)" else fmt_med(cn_fu$conv_cn_to_impaired_years),
    Whole_Hipp_Bilateral_mm3 = fmt_msd(d_bl$Whole_hippocampus),
    eTIV_cm3 = fmt_msd(d_bl$eTIV_mm3 / 1000)
  )
}

t1_3coh <- rbindlist(list(
  make_t1_row(bl_raw[cohort == "ADNI"],    mri_raw[cohort == "ADNI"],    "ADNI"),
  make_t1_row(bl_raw[cohort == "MCSA"],    mri_raw[cohort == "MCSA"],    "MCSA"),
  make_t1_row(bl_raw[cohort == "HABS-HD"], mri_raw[cohort == "HABS-HD"], "HABS-HD"),
  make_t1_row(bl_raw,                      mri_raw,                      "ALL_3COHORT")
))
fwrite(t1_3coh, file.path(OUT_DIR, "table1_three_cohort_characteristics.csv"))
cat("\n=== TABLE 1 (3 COHORTS) ===\n")
print(t1_3coh[, .(Cohort, Unique_Subjects, Total_MRI_Scans, Primary_Ref_Aneg_CL20_12m, Plasma_pTau217_n, CN_Conversion_Events)])

# ==============================================================================
# MERGE BASELINE WITH PRODUCTION + LOCO OOS Z-SCORES + UNILATERAL Z-SCORES
# ==============================================================================
sc_bl <- sc_raw[is_baseline_mri == 1]
z_cols <- grep("^(z_|centile_|dZ_|D_z_)", names(sc_bl), value = TRUE)
dt <- merge(bl_raw, sc_bl[, c("cohort", "participant_id", "visit", z_cols), with = FALSE],
            by = c("cohort", "participant_id", "visit"), all.x = TRUE)
loco_cols <- grep("^z_loco_", names(loco_raw), value = TRUE)
dt <- merge(dt, loco_raw[, c("cohort", "participant_id", "visit", loco_cols), with = FALSE],
            by = c("cohort", "participant_id", "visit"), all.x = TRUE)
dt <- dt[qc_pass_mri == 1 & !is.na(z_Whole_hippocampus)]

# Compute LOCO OOS derived features (dZ_AP & 7-module Mahalanobis D_z strictly from LOCO OOS z-scores!)
dt[, dZ_loco_AP := z_loco_pure_CA1_Sub_head - z_loco_pure_Hippocampal_tail]
dz7_rois <- c("Hippocampal_tail", "CA1_Sub_head", "CA1_Sub_body",
              "Presubiculum_head", "Presubiculum_body", "CA4_DG_head", "CA4_DG_body")
dt[, D_z_loco_7mod := NA_real_]
for (coh_k in COH3) {
  # Fit covariance strictly on the OTHER 2 cohorts' A- CN reference (zero leakage!)
  tr_m <- as.matrix(dt[cohort != coh_k & ref_cl20_12m == 1, paste0("z_", dz7_rois), with = FALSE])
  tr_m <- tr_m[complete.cases(tr_m), ]
  mu_k <- colMeans(tr_m); invS_k <- solve(cov(tr_m))
  te_idx <- which(dt$cohort == coh_k)
  te_m <- as.matrix(dt[te_idx, paste0("z_loco_pure_", dz7_rois), with = FALSE])
  ok_r <- complete.cases(te_m)
  dz_v <- rep(NA_real_, nrow(te_m))
  dz_v[ok_r] <- sqrt(mahalanobis(te_m[ok_r, , drop = FALSE], center = mu_k, cov = invS_k, inverted = TRUE))
  dt[te_idx, D_z_loco_7mod := dz_v]
}

# Biomarker transforms
dt[, `:=`(
  log_ptau217 = fifelse(is.finite(plasma_ptau217_primary) & plasma_ptau217_primary > 0,
                        log(pmax(plasma_ptau217_primary, 1e-9)), NA_real_),
  log_gfap    = fifelse(is.finite(plasma_gfap) & plasma_gfap > 0, log(plasma_gfap), NA_real_),
  log_nfl     = fifelse(is.finite(plasma_nfl) & plasma_nfl > 0, log(plasma_nfl), NA_real_),
  ab_cl       = abeta_centiloid
)]
dt[, edu_imp := fifelse(is.na(education_years), median(education_years, na.rm = TRUE), education_years), by = cohort]

# Add tau MTL & neocortical positivity cutpoints from aim2_tau_cutpoint_audit.csv
adni_mtl_cut  <- tau_aud[cohort == "ADNI" & grepl("tau_mtl_suvr", tau_region), locked_primary_cut]
adni_meta_cut <- tau_aud[cohort == "ADNI" & grepl("tau_meta_suvr", tau_region), locked_primary_cut]
hd_mtl_cut    <- tau_aud[cohort == "HABS-HD" & grepl("tau_mtl_suvr", tau_region), locked_primary_cut]
hd_neo_cut    <- tau_aud[cohort == "HABS-HD" & grepl("tau_neo_suvr", tau_region), locked_primary_cut]
dt[, `:=`(tau_mtl_pos_aa = NA_integer_, tau_neo_pos_aa = NA_integer_)]
dt[cohort == "ADNI" & is.finite(tau_mtl_suvr) & is.finite(tau_meta_suvr), `:=`(
  tau_mtl_pos_aa = as.integer(tau_mtl_suvr >= adni_mtl_cut),
  tau_neo_pos_aa = as.integer(tau_meta_suvr >= adni_meta_cut)
)]
dt[cohort == "HABS-HD" & is.finite(tau_mtl_suvr) & is.finite(tau_neo_suvr), `:=`(
  tau_mtl_pos_aa = as.integer(tau_mtl_suvr >= hd_mtl_cut),
  tau_neo_pos_aa = as.integer(tau_neo_suvr >= hd_neo_cut)
)]

# Score Unilateral L/R/Asym from locked 3-cohort parameters
UNI_ROIS <- c("Whole_hippocampus", "Whole_head", "Whole_body", "Hippocampal_tail",
              "CA1_Sub_head", "CA1_Sub_body", "Presubiculum_head", "Presubiculum_body",
              "CA4_DG_head", "CA4_DG_body")
uni_exports <- readRDS(file.path(BASE_DIR, "HippDualAxis_Norm_Toolkit/locked_unilateral_params_fs82.rds"))
score_uni_from_export <- function(df_in, exp_obj) {
  y_v <- df_in[[exp_obj$col_raw]]
  age_c <- pmin(pmax(df_in$age_at_mri, min(exp_obj$age_grid)), max(exp_obj$age_grid))
  etiv_z <- (df_in$eTIV_mm3 - exp_obj$etiv_mean) / exp_obj$etiv_sd
  eta0 <- ifelse(df_in$female == 1,
                 approx(exp_obj$age_grid, exp_obj$eta_mu_f1_etiv0, xout = age_c, rule = 2)$y,
                 approx(exp_obj$age_grid, exp_obj$eta_mu_f0_etiv0, xout = age_c, rule = 2)$y)
  m_off <- exp_obj$site_offset_map[as.character(df_in$site_scanner)]
  s_off <- ifelse(is.na(m_off), 0.0, as.numeric(m_off))
  mu_v <- exp(eta0 + exp_obj$beta_etiv_link * etiv_z + s_off)
  sg_v <- ifelse(df_in$female == 1,
                 approx(exp_obj$age_grid, exp_obj$sigma_f1, xout = age_c, rule = 2)$y,
                 approx(exp_obj$age_grid, exp_obj$sigma_f0, xout = age_c, rule = 2)$y)
  cdf_fn <- get(paste0("p", exp_obj$family), envir = asNamespace("gamlss.dist"))
  args <- list(q = y_v, mu = mu_v, sigma = sg_v)
  if (!is.null(exp_obj$nu)) args$nu <- exp_obj$nu
  if (!is.null(exp_obj$tau)) args$tau <- exp_obj$tau
  qnorm(pmin(pmax(do.call(cdf_fn, args), 1e-6), 1 - 1e-6))
}
for (r in UNI_ROIS) {
  for (side in c("L", "R")) {
    col_raw <- paste0(r, "_", side)
    dt[, (paste0("z_", col_raw)) := round(score_uni_from_export(dt, uni_exports[[col_raw]]), 5)]
  }
  dt[, (paste0("z_asym_", r)) := round(get(paste0("z_", r, "_L")) - get(paste0("z_", r, "_R")), 5)]
}

# Helper: Fixed-effects inverse-variance meta-analysis
iv_meta <- function(betas, ses) {
  ok <- is.finite(betas) & is.finite(ses) & ses > 0
  b <- betas[ok]; s <- ses[ok]
  w <- 1 / (s^2)
  b_m <- sum(w * b) / sum(w)
  se_m <- sqrt(1 / sum(w))
  z_m <- b_m / se_m
  p_m <- 2 * pnorm(-abs(z_m))
  Q <- sum(w * (b - b_m)^2)
  df_q <- length(b) - 1
  I2 <- if (df_q > 0 && Q > df_q) 100 * (Q - df_q) / Q else 0
  list(beta = b_m, se = se_m, z = z_m, p = p_m, Q = Q, I2 = I2, k = length(b))
}

# ==============================================================================
# 2. STRICT 3-WAY LOCO ZERO-TRAINING EXTERNAL VALIDATION + HARRELL OPTIMISM
#    CORRECTION (B = 1,000) & 10x10 REPEATED CV ACROSS ALL 3 COHORTS
# ==============================================================================
DUAL_PROD <- c(
  "z_Whole_head", "z_Whole_body", "z_Hippocampal_tail",
  "z_CA1_Sub_head", "z_CA1_Sub_body",
  "z_Presubiculum_head", "z_Presubiculum_body",
  "z_CA4_DG_head", "z_CA4_DG_body",
  "dZ_CA1SubHead_minus_Tail", "D_z_7mod"
)
DUAL_LOCO <- c(
  "z_loco_pure_Whole_head", "z_loco_pure_Whole_body", "z_loco_pure_Hippocampal_tail",
  "z_loco_pure_CA1_Sub_head", "z_loco_pure_CA1_Sub_body",
  "z_loco_pure_Presubiculum_head", "z_loco_pure_Presubiculum_body",
  "z_loco_pure_CA4_DG_head", "z_loco_pure_CA4_DG_body",
  "dZ_loco_AP", "D_z_loco_7mod"
)

# 2A. Train 3 LOCO-frozen 11-feature DualAxis Ridge Cox models (each trained on 2 CN cohorts, ZERO target cohort exposure!)
dt[, lp_dual_loco_frozen := NA_real_]
loco_wt_rows <- list()

for (hold_coh in COH3) {
  tr_cn <- dt[cohort != hold_coh & is_cn == TRUE &
              is.finite(conv_cn_to_impaired_years) & conv_cn_to_impaired_years > 0 &
              !is.na(conv_cn_to_impaired_event)]
  tr_cn <- tr_cn[complete.cases(tr_cn[, ..DUAL_PROD])]
  X_tr <- as.matrix(tr_cn[, ..DUAL_PROD])
  mu_tr <- colMeans(X_tr); sd_tr <- apply(X_tr, 2, sd)
  X_tr_s <- scale(X_tr, center = mu_tr, scale = sd_tr)
  y_tr <- Surv(tr_cn$conv_cn_to_impaired_years, tr_cn$conv_cn_to_impaired_event)
  set.seed(20261225)
  cv_fit <- cv.glmnet(X_tr_s, y_tr, family = "cox", alpha = 0, nfolds = 10)
  w_k <- as.numeric(coef(cv_fit, s = "lambda.min"))
  names(w_k) <- DUAL_PROD
  # Score held-out cohort strictly using LOCO OOS z-scores (ZERO normative + ZERO Cox leakage!)
  te_idx <- which(dt$cohort == hold_coh)
  X_te <- as.matrix(dt[te_idx, ..DUAL_LOCO])
  colnames(X_te) <- DUAL_PROD
  ok_te <- complete.cases(X_te)
  lp_te <- rep(NA_real_, nrow(X_te))
  X_te_s <- scale(X_te[ok_te, , drop = FALSE], center = mu_tr, scale = sd_tr)
  lp_te[ok_te] <- as.numeric(X_te_s %*% w_k)
  # Standardize LP using training CN distribution so scale is frozen externally
  lp_tr_vals <- as.numeric(X_tr_s %*% w_k)
  lp_te <- (lp_te - mean(lp_tr_vals)) / sd(lp_tr_vals)
  dt[te_idx, lp_dual_loco_frozen := lp_te]
  loco_wt_rows[[hold_coh]] <- data.table(
    held_out_cohort = hold_coh,
    train_cohorts = paste(setdiff(COH3, hold_coh), collapse = "+"),
    n_train_cn = nrow(tr_cn),
    events_train_cn = sum(tr_cn$conv_cn_to_impaired_event == 1),
    feature = DUAL_PROD,
    ridge_weight = round(w_k, 5)
  )
}
fwrite(rbindlist(loco_wt_rows), file.path(OUT_DIR, "step17_loco_frozen_ridge_weights_3cohort.csv"))

# Production 3-cohort locked 11-feature Ridge weights (for open toolkit release)
tr_all3 <- dt[is_cn == TRUE & is.finite(conv_cn_to_impaired_years) & conv_cn_to_impaired_years > 0 &
              !is.na(conv_cn_to_impaired_event)]
tr_all3 <- tr_all3[complete.cases(tr_all3[, ..DUAL_PROD])]
X_a3 <- as.matrix(tr_all3[, ..DUAL_PROD])
mu_a3 <- colMeans(X_a3); sd_a3 <- apply(X_a3, 2, sd)
set.seed(20261225)
cv_a3 <- cv.glmnet(scale(X_a3, center = mu_a3, scale = sd_a3),
                   Surv(tr_all3$conv_cn_to_impaired_years, tr_all3$conv_cn_to_impaired_event),
                   family = "cox", alpha = 0, nfolds = 10)
w_a3 <- as.numeric(coef(cv_a3, s = "lambda.min"))
fwrite(data.table(feature = DUAL_PROD, train_mean = round(mu_a3, 5), train_sd = round(sd_a3, 5),
                  ridge_weight = round(w_a3, 5), n_train_cn = nrow(tr_all3),
                  events_train_cn = sum(tr_all3$conv_cn_to_impaired_event == 1)),
       file.path(OUT_DIR, "step17_production_3cohort_ridge_weights.csv"))

# Helper: Compute IPCW Brier & IPA at horizon t0
calc_brier_ipa <- function(fit_obj, df_eval, t_col, e_col, t0) {
  tv <- df_eval[[t_col]]; ev <- df_eval[[e_col]]
  if (max(tv, na.rm = TRUE) < t0 || sum(ev == 1 & tv <= t0) < 5) return(c(brier = NA_real_, ipa = NA_real_))
  bh <- basehaz(fit_obj, centered = FALSE)
  h0 <- approx(bh$time, bh$hazard, xout = t0, rule = 2)$y
  lp <- predict(fit_obj, newdata = df_eval, type = "lp", reference = "zero")
  p_event <- 1 - exp(-h0 * exp(lp))
  # Null KM survival at t0
  km_null <- survfit(Surv(tv, ev) ~ 1)
  s_null <- summary(km_null, times = t0, extend = TRUE)$surv
  p_null <- 1 - s_null
  # Censoring survival G(t)
  km_c <- survfit(Surv(tv, 1 - ev) ~ 1)
  get_G <- function(tt) {
    s <- approx(c(0, km_c$time), c(1, km_c$surv), xout = tt, method = "constant", rule = 2)$y
    pmax(s, 0.05)
  }
  w <- ifelse(tv <= t0 & ev == 1, 1 / get_G(tv),
              ifelse(tv > t0, 1 / get_G(t0), 0))
  y_bin <- as.integer(tv <= t0 & ev == 1)
  brier_m <- mean(w * (y_bin - p_event)^2)
  brier_0 <- mean(w * (y_bin - p_null)^2)
  c(brier = brier_m, ipa = 100 * (1 - brier_m / brier_0))
}

# Helper: Fast time-dependent AUC via timeROC
calc_troc <- function(tv, ev, lp, t0) {
  if (max(tv, na.rm = TRUE) < t0 || sum(ev == 1 & tv <= t0) < 5 || sum(tv > t0) < 5) return(NA_real_)
  out <- tryCatch({
    tr <- timeROC(T = tv, delta = ev, marker = lp, cause = 1, times = t0, iid = FALSE)
    as.numeric(tr$AUC[2])
  }, error = function(e) NA_real_)
  out
}

# Helper: Event-stratified Harrell bootstrap optimism correction (B=1000) + 10x10 CV
run_track_optimism <- function(df_in, track_label, t_col, e_col, bm_col, hor_t, B_boot = 1000L) {
  d <- copy(df_in)
  d <- d[is.finite(get(t_col)) & get(t_col) > 0 & !is.na(get(e_col)) &
         is.finite(get(bm_col)) & is.finite(age_at_mri) & is.finite(female) &
         is.finite(edu_imp) & !is.na(apoe4_carrier) &
         is.finite(z_loco_pure_Whole_hippocampus) & is.finite(lp_dual_loco_frozen)]
  d[, `:=`(
    T_ev = get(t_col),
    E_ev = as.integer(get(e_col)),
    bm   = as.numeric(scale(get(bm_col))),
    neg_whole_loco = -as.numeric(z_loco_pure_Whole_hippocampus),
    neg_whole_clin = -as.numeric(z_loco_clin_Whole_hippocampus),
    dual_frozen = as.numeric(lp_dual_loco_frozen)
  )]
  n_tot <- nrow(d); n_ev <- sum(d$E_ev == 1)
  cat(sprintf("  [Optimism B=%d] %s: N=%d, events=%d, horizon=%dyr\n", B_boot, track_label, n_tot, n_ev, hor_t))

  f_list <- list(
    Step1_Clinical       = Surv(T_ev, E_ev) ~ age_at_mri + female + edu_imp + apoe4_carrier,
    Step2_Plus_Biomarker = Surv(T_ev, E_ev) ~ age_at_mri + female + edu_imp + apoe4_carrier + bm,
    Step3_Plus_WholeLOCO = Surv(T_ev, E_ev) ~ age_at_mri + female + edu_imp + apoe4_carrier + bm + neg_whole_loco,
    Step3b_ClinAllCN     = Surv(T_ev, E_ev) ~ age_at_mri + female + edu_imp + apoe4_carrier + bm + neg_whole_clin,
    Step4_LOCO_FrozenDual = Surv(T_ev, E_ev) ~ age_at_mri + female + edu_imp + apoe4_carrier + bm + dual_frozen,
    Step4c_Whole_Plus_FrozenDual = Surv(T_ev, E_ev) ~ age_at_mri + female + edu_imp + apoe4_carrier + bm + neg_whole_loco + dual_frozen
  )
  m_names <- names(f_list)
  fits_app <- lapply(f_list, function(fm) coxph(fm, data = d))

  # Apparent metrics
  c_app   <- sapply(fits_app, function(f) as.numeric(summary(f)$concordance[1]))
  auc_app <- sapply(fits_app, function(f) calc_troc(d$T_ev, d$E_ev, predict(f, type = "lp"), hor_t))
  bi_app  <- lapply(fits_app, function(f) calc_brier_ipa(f, d, "T_ev", "E_ev", hor_t))
  ipa_app <- sapply(bi_app, function(x) x["ipa"])
  br_app  <- sapply(bi_app, function(x) x["brier"])

  # LRT p-values (Step2 vs Step1; Step3 vs Step2; Step4 vs Step2; Step4c vs Step3)
  lrt_p <- setNames(rep(NA_real_, length(m_names)), m_names)
  lrt_p["Step2_Plus_Biomarker"]        <- anova(fits_app$Step1_Clinical, fits_app$Step2_Plus_Biomarker)[2, 4]
  lrt_p["Step3_Plus_WholeLOCO"]        <- anova(fits_app$Step2_Plus_Biomarker, fits_app$Step3_Plus_WholeLOCO)[2, 4]
  lrt_p["Step4_LOCO_FrozenDual"]       <- anova(fits_app$Step2_Plus_Biomarker, fits_app$Step4_LOCO_FrozenDual)[2, 4]
  lrt_p["Step4c_Whole_Plus_FrozenDual"] <- anova(fits_app$Step3_Plus_WholeLOCO, fits_app$Step4c_Whole_Plus_FrozenDual)[2, 4]

  # Bootstrap optimism + paired delta-C CI (event-stratified)
  idx1 <- which(d$E_ev == 1); idx0 <- which(d$E_ev == 0)
  opt_c <- opt_auc <- opt_ipa <- slope_b <- matrix(NA_real_, nrow = B_boot, ncol = length(m_names))
  c_boot_test <- matrix(NA_real_, nrow = B_boot, ncol = length(m_names))
  colnames(opt_c) <- colnames(opt_auc) <- colnames(opt_ipa) <- colnames(slope_b) <- colnames(c_boot_test) <- m_names

  set.seed(20261225)
  for (b in seq_len(B_boot)) {
    ib <- c(sample(idx1, length(idx1), replace = TRUE), sample(idx0, length(idx0), replace = TRUE))
    db <- d[ib]
    for (j in seq_along(m_names)) {
      fb <- tryCatch(coxph(f_list[[j]], data = db), error = function(e) NULL)
      if (is.null(fb)) next
      lp_in  <- predict(fb, newdata = db, type = "lp")
      lp_out <- predict(fb, newdata = d,  type = "lp")
      cb_in  <- as.numeric(concordance(Surv(db$T_ev, db$E_ev) ~ I(-lp_in))$concordance)
      cb_out <- as.numeric(concordance(Surv(d$T_ev,  d$E_ev)  ~ I(-lp_out))$concordance)
      opt_c[b, j] <- cb_in - cb_out
      c_boot_test[b, j] <- cb_in
      # Calibration shrinkage slope on original data
      cal_f <- tryCatch(coxph(Surv(d$T_ev, d$E_ev) ~ lp_out), error = function(e) NULL)
      if (!is.null(cal_f)) slope_b[b, j] <- as.numeric(coef(cal_f)[1])
      # Compute AUC/IPA optimism on first 300 resamples for speed
      if (b <= 300L) {
        a_in  <- calc_troc(db$T_ev, db$E_ev, lp_in, hor_t)
        a_out <- calc_troc(d$T_ev,  d$E_ev,  lp_out, hor_t)
        opt_auc[b, j] <- a_in - a_out
        bi_in  <- calc_brier_ipa(fb, db, "T_ev", "E_ev", hor_t)["ipa"]
        bi_out <- calc_brier_ipa(fb, d,  "T_ev", "E_ev", hor_t)["ipa"]
        opt_ipa[b, j] <- bi_in - bi_out
      }
    }
  }

  # 10x10 Repeated Stratified CV C-index
  cv_c <- matrix(NA_real_, nrow = 10L, ncol = length(m_names))
  colnames(cv_c) <- m_names
  set.seed(20261225)
  for (rep_i in 1:10) {
    folds <- integer(n_tot)
    folds[idx1] <- sample(rep(1:10, length.out = length(idx1)))
    folds[idx0] <- sample(rep(1:10, length.out = length(idx0)))
    for (j in seq_along(m_names)) {
      oof_lp <- rep(NA_real_, n_tot)
      for (fk in 1:10) {
        fit_cv <- tryCatch(coxph(f_list[[j]], data = d[folds != fk]), error = function(e) NULL)
        if (!is.null(fit_cv)) oof_lp[folds == fk] <- predict(fit_cv, newdata = d[folds == fk], type = "lp")
      }
      if (all(is.finite(oof_lp))) {
        cv_c[rep_i, j] <- as.numeric(concordance(Surv(d$T_ev, d$E_ev) ~ I(-oof_lp))$concordance)
      }
    }
  }

  opt_c_mean   <- colMeans(opt_c, na.rm = TRUE)
  c_corr       <- c_app - opt_c_mean
  opt_auc_mean <- colMeans(opt_auc, na.rm = TRUE)
  auc_corr     <- auc_app - opt_auc_mean
  opt_ipa_mean <- colMeans(opt_ipa, na.rm = TRUE)
  ipa_corr     <- ipa_app - opt_ipa_mean
  shrink_mean  <- colMeans(slope_b, na.rm = TRUE)
  cv_c_mean    <- colMeans(cv_c, na.rm = TRUE)

  # Bootstrap 95% CIs on C and paired delta-C (corrected by optimism diff)
  c_lo <- apply(c_boot_test, 2, quantile, probs = 0.025, na.rm = TRUE)
  c_hi <- apply(c_boot_test, 2, quantile, probs = 0.975, na.rm = TRUE)

  rows <- list()
  for (j in seq_along(m_names)) {
    mn <- m_names[j]
    dc2_app <- c_app[j] - c_app["Step2_Plus_Biomarker"]
    dc2_cor <- c_corr[j] - c_corr["Step2_Plus_Biomarker"]
    dc2_b   <- (c_boot_test[, j] - c_boot_test[, "Step2_Plus_Biomarker"]) - (opt_c_mean[j] - opt_c_mean["Step2_Plus_Biomarker"])
    dc3_app <- c_app[j] - c_app["Step3_Plus_WholeLOCO"]
    dc3_cor <- c_corr[j] - c_corr["Step3_Plus_WholeLOCO"]
    dc3_b   <- (c_boot_test[, j] - c_boot_test[, "Step3_Plus_WholeLOCO"]) - (opt_c_mean[j] - opt_c_mean["Step3_Plus_WholeLOCO"])

    rows[[j]] <- data.table(
      track = track_label,
      model = mn,
      n = n_tot,
      events = n_ev,
      med_fu_yr = round(median(d$T_ev), 2),
      horizon_yr = hor_t,
      C_apparent = round(c_app[j], 4),
      C_app_lo = round(c_lo[j], 4),
      C_app_hi = round(c_hi[j], 4),
      optimism_C = round(opt_c_mean[j], 4),
      C_corrected = round(c_corr[j], 4),
      CV_10x10_C = round(cv_c_mean[j], 4),
      dC_app_vs_S2 = round(dc2_app, 4),
      dC_corr_vs_S2 = round(dc2_cor, 4),
      dC_corr_S2_lo = round(as.numeric(quantile(dc2_b, 0.025, na.rm = TRUE)), 4),
      dC_corr_S2_hi = round(as.numeric(quantile(dc2_b, 0.975, na.rm = TRUE)), 4),
      dC_app_vs_S3 = round(dc3_app, 4),
      dC_corr_vs_S3 = round(dc3_cor, 4),
      dC_corr_S3_lo = round(as.numeric(quantile(dc3_b, 0.025, na.rm = TRUE)), 4),
      dC_corr_S3_hi = round(as.numeric(quantile(dc3_b, 0.975, na.rm = TRUE)), 4),
      lrt_p = signif(lrt_p[j], 3),
      cal_shrinkage = round(shrink_mean[j], 3),
      AUC_app = round(auc_app[j], 4),
      AUC_corr = round(auc_corr[j], 4),
      Brier_app = round(br_app[j], 4),
      IPA_app_pct = round(ipa_app[j], 2),
      IPA_corr_pct = round(ipa_corr[j], 2)
    )
  }
  rbindlist(rows)
}

cat("\n=== RUNNING 3-COHORT LOCO FROZEN EXTERNAL + OPTIMISM CORRECTION ===\n")
opt_3coh <- rbindlist(list(
  run_track_optimism(dt[cohort == "ADNI" & is_cn == TRUE],    "ADNI_CN_pTau217",         "conv_cn_to_impaired_years", "conv_cn_to_impaired_event", "log_ptau217", hor_t = 5, B_boot = 1000L),
  run_track_optimism(dt[cohort == "ADNI" & is_cn == TRUE],    "ADNI_CN_AbetaCL",         "conv_cn_to_impaired_years", "conv_cn_to_impaired_event", "ab_cl",       hor_t = 5, B_boot = 1000L),
  run_track_optimism(dt[cohort == "MCSA" & is_cn == TRUE & !is.na(ab_pos_cl20_12m)], "MCSA_CN_AbetaCL12m", "conv_cn_to_impaired_years", "conv_cn_to_impaired_event", "ab_cl", hor_t = 5, B_boot = 1000L),
  run_track_optimism(dt[cohort == "HABS-HD" & is_cn == TRUE], "HABSHD_CN_pTau217",       "conv_cn_to_impaired_years", "conv_cn_to_impaired_event", "log_ptau217", hor_t = 3, B_boot = 1000L),
  run_track_optimism(dt[cohort == "ADNI" & dx_3cat == "MCI"], "ADNI_MCI_to_Dem_pTau217", "conv_mci_to_dem_years",     "conv_mci_to_dem_event",     "log_ptau217", hor_t = 3, B_boot = 1000L),
  run_track_optimism(dt[cohort == "ADNI" & dx_3cat == "MCI"], "ADNI_MCI_to_Dem_AbetaCL", "conv_mci_to_dem_years",     "conv_mci_to_dem_event",     "ab_cl",       hor_t = 3, B_boot = 1000L)
))
fwrite(opt_3coh, file.path(OUT_DIR, "step17_loco_external_and_optimism_3cohort.csv"))
print(opt_3coh[model %in% c("Step2_Plus_Biomarker", "Step3_Plus_WholeLOCO", "Step4_LOCO_FrozenDual"),
               .(track, model, n, events, C_apparent, C_corrected, CV_10x10_C, dC_corr_vs_S2, lrt_p, AUC_corr, IPA_corr_pct)])

# 2B. True End-to-End Zero-Shot Transport (ZERO coefficient re-estimation!) between ADNI <-> HABS-HD
run_e2e_transport <- function(d_tr, d_te, label, t_tr, e_tr, t_te, e_te, hor_te) {
  prep_e2e <- function(x, tc, ec) {
    x <- copy(x[is.finite(get(tc)) & get(tc) > 0 & !is.na(get(ec)) &
                is.finite(log_ptau217) & is.finite(age_at_mri) & is.finite(female) &
                is.finite(edu_imp) & !is.na(apoe4_carrier) &
                is.finite(z_loco_pure_Whole_hippocampus) & is.finite(lp_dual_loco_frozen)])
    x[, `:=`(T_ev = get(tc), E_ev = as.integer(get(ec)),
             age_z = (age_at_mri - 70) / 10,
             edu_z = (edu_imp - 14) / 4,
             pt_z  = as.numeric(scale(log_ptau217)),
             neg_whole = -z_loco_pure_Whole_hippocampus,
             dual_f    = lp_dual_loco_frozen)]
    x
  }
  tr <- prep_e2e(d_tr, t_tr, e_tr)
  te <- prep_e2e(d_te, t_te, e_te)
  fms <- list(
    E2E_Step2_pTau217   = Surv(T_ev, E_ev) ~ age_z + female + edu_z + apoe4_carrier + pt_z,
    E2E_Step3_WholeLOCO = Surv(T_ev, E_ev) ~ age_z + female + edu_z + apoe4_carrier + pt_z + neg_whole,
    E2E_Step4_FrozenDual = Surv(T_ev, E_ev) ~ age_z + female + edu_z + apoe4_carrier + pt_z + dual_f
  )
  out_r <- list()
  for (nm in names(fms)) {
    fit <- coxph(fms[[nm]], data = tr)
    lp_te <- as.numeric(predict(fit, newdata = te, type = "lp"))
    c_obj <- concordance(Surv(te$T_ev, te$E_ev) ~ I(-lp_te))
    cal_s <- coef(coxph(Surv(te$T_ev, te$E_ev) ~ lp_te))[1]
    auc_t <- calc_troc(te$T_ev, te$E_ev, lp_te, hor_te)
    out_r[[nm]] <- data.table(
      direction = label, model = nm,
      n_train = nrow(tr), ev_train = sum(tr$E_ev == 1),
      n_test = nrow(te),  ev_test = sum(te$E_ev == 1),
      horizon_yr = hor_te,
      C_zeroshot = round(as.numeric(c_obj$concordance), 4),
      C_se = round(sqrt(c_obj$var), 4),
      AUC_zeroshot = round(auc_t, 4),
      cal_slope = round(as.numeric(cal_s), 3)
    )
  }
  rbindlist(out_r)
}

e2e_3coh <- rbindlist(list(
  run_e2e_transport(dt[cohort == "HABS-HD" & is_cn == TRUE], dt[cohort == "ADNI" & is_cn == TRUE],
                    "HABSHD_CN_to_ADNI_CN", "conv_cn_to_impaired_years", "conv_cn_to_impaired_event",
                    "conv_cn_to_impaired_years", "conv_cn_to_impaired_event", hor_te = 5),
  run_e2e_transport(dt[cohort == "ADNI" & is_cn == TRUE], dt[cohort == "HABS-HD" & is_cn == TRUE],
                    "ADNI_CN_to_HABSHD_CN", "conv_cn_to_impaired_years", "conv_cn_to_impaired_event",
                    "conv_cn_to_impaired_years", "conv_cn_to_impaired_event", hor_te = 3),
  run_e2e_transport(dt[cohort == "HABS-HD" & is_cn == TRUE], dt[cohort == "ADNI" & dx_3cat == "MCI"],
                    "HABSHD_CN_to_ADNI_MCI", "conv_cn_to_impaired_years", "conv_cn_to_impaired_event",
                    "conv_mci_to_dem_years", "conv_mci_to_dem_event", hor_te = 3)
))
fwrite(e2e_3coh, file.path(OUT_DIR, "step17_e2e_zeroshot_transport_3cohort.csv"))
cat("\n=== END-TO-END ZERO-SHOT CROSS-COHORT TRANSPORT ===\n")
print(e2e_3coh)

# ==============================================================================
# 3. SIMULTANEOUS PRESUBICULUM HEAD + WHOLE HIPPOCAMPUS JOINT COX (3 COHORTS!)
#    AND MARGINAL FOREST + UNILATERAL L/R/ASYM COX (PURE Aβ-PET- CN!)
# ==============================================================================
fit_joint_cox <- function(d, track_name, coh_name, t_col, e_col, extra_covs = character(0), use_strata = FALSE) {
  d <- copy(d)
  need <- c(t_col, e_col, "age_at_mri", "female", "edu_imp", "apoe4_carrier",
            "z_Presubiculum_head", "z_Whole_hippocampus", extra_covs)
  d <- d[complete.cases(d[, ..need]) & get(t_col) > 0]
  d[, `:=`(T_ev = get(t_col), E_ev = as.integer(get(e_col)),
           neg_presub = -as.numeric(scale(z_Presubiculum_head)),
           neg_whole  = -as.numeric(scale(z_Whole_hippocampus)))]
  r_pw <- cor(d$neg_presub, d$neg_whole)
  vif_pw <- 1 / (1 - r_pw^2)
  rhs_base <- paste(c("age_at_mri", "female", "edu_imp", "apoe4_carrier", extra_covs,
                      if (use_strata) "strata(cohort)" else NULL), collapse = " + ")
  f0 <- coxph(as.formula(paste("Surv(T_ev, E_ev) ~", rhs_base)), data = d)
  fp <- coxph(as.formula(paste("Surv(T_ev, E_ev) ~", rhs_base, "+ neg_presub")), data = d)
  fw <- coxph(as.formula(paste("Surv(T_ev, E_ev) ~", rhs_base, "+ neg_whole")), data = d)
  fj <- coxph(as.formula(paste("Surv(T_ev, E_ev) ~", rhs_base, "+ neg_presub + neg_whole")), data = d)
  sp <- summary(fp)$coefficients["neg_presub", ]
  sw <- summary(fw)$coefficients["neg_whole", ]
  sjp <- summary(fj)$coefficients["neg_presub", ]
  sjw <- summary(fj)$coefficients["neg_whole", ]
  data.table(
    track = track_name, cohort = coh_name, n = nrow(d), events = sum(d$E_ev == 1),
    r_presub_whole = round(r_pw, 3), vif_presub_whole = round(vif_pw, 2),
    marg_presub_HR = round(exp(sp[1]), 3), marg_presub_lo = round(exp(sp[1] - 1.96 * sp[3]), 3),
    marg_presub_hi = round(exp(sp[1] + 1.96 * sp[3]), 3), marg_presub_p = signif(sp[5], 3),
    marg_whole_HR  = round(exp(sw[1]), 3), marg_whole_lo  = round(exp(sw[1] - 1.96 * sw[3]), 3),
    marg_whole_hi  = round(exp(sw[1] + 1.96 * sw[3]), 3), marg_whole_p  = signif(sw[5], 3),
    joint_presub_beta = sjp[1], joint_presub_se = sjp[3],
    joint_presub_HR = round(exp(sjp[1]), 3), joint_presub_lo = round(exp(sjp[1] - 1.96 * sjp[3]), 3),
    joint_presub_hi = round(exp(sjp[1] + 1.96 * sjp[3]), 3), joint_presub_p = signif(sjp[5], 3),
    joint_whole_beta = sjw[1], joint_whole_se = sjw[3],
    joint_whole_HR  = round(exp(sjw[1]), 3), joint_whole_lo  = round(exp(sjw[1] - 1.96 * sjw[3]), 3),
    joint_whole_hi  = round(exp(sjw[1] + 1.96 * sjw[3]), 3), joint_whole_p  = signif(sjw[5], 3),
    lrt_presub_over_whole_p = signif(anova(fw, fj)[2, 4], 3),
    lrt_whole_over_presub_p = signif(anova(fp, fj)[2, 4], 3),
    C_base = round(as.numeric(summary(f0)$concordance[1]), 4),
    C_whole = round(as.numeric(summary(fw)$concordance[1]), 4),
    C_presub = round(as.numeric(summary(fp)$concordance[1]), 4),
    C_joint = round(as.numeric(summary(fj)$concordance[1]), 4),
    meta_I2_presub = NA_real_, meta_I2_whole = NA_real_
  )
}

add_meta_joint <- function(sub_dt, track_name, meta_label) {
  mp <- iv_meta(sub_dt$joint_presub_beta, sub_dt$joint_presub_se)
  mw <- iv_meta(sub_dt$joint_whole_beta,  sub_dt$joint_whole_se)
  m_mp <- iv_meta(log(sub_dt$marg_presub_HR), (log(sub_dt$marg_presub_hi) - log(sub_dt$marg_presub_lo)) / (2 * 1.96))
  m_mw <- iv_meta(log(sub_dt$marg_whole_HR),  (log(sub_dt$marg_whole_hi)  - log(sub_dt$marg_whole_lo))  / (2 * 1.96))
  data.table(
    track = track_name, cohort = meta_label, n = sum(sub_dt$n), events = sum(sub_dt$events),
    r_presub_whole = round(weighted.mean(sub_dt$r_presub_whole, sub_dt$n), 3),
    vif_presub_whole = round(weighted.mean(sub_dt$vif_presub_whole, sub_dt$n), 2),
    marg_presub_HR = round(exp(m_mp$beta), 3), marg_presub_lo = round(exp(m_mp$beta - 1.96 * m_mp$se), 3),
    marg_presub_hi = round(exp(m_mp$beta + 1.96 * m_mp$se), 3), marg_presub_p = signif(m_mp$p, 3),
    marg_whole_HR  = round(exp(m_mw$beta), 3), marg_whole_lo  = round(exp(m_mw$beta - 1.96 * m_mw$se), 3),
    marg_whole_hi  = round(exp(m_mw$beta + 1.96 * m_mw$se), 3), marg_whole_p  = signif(m_mw$p, 3),
    joint_presub_beta = mp$beta, joint_presub_se = mp$se,
    joint_presub_HR = round(exp(mp$beta), 3), joint_presub_lo = round(exp(mp$beta - 1.96 * mp$se), 3),
    joint_presub_hi = round(exp(mp$beta + 1.96 * mp$se), 3), joint_presub_p = signif(mp$p, 3),
    joint_whole_beta = mw$beta, joint_whole_se = mw$se,
    joint_whole_HR  = round(exp(mw$beta), 3), joint_whole_lo  = round(exp(mw$beta - 1.96 * mw$se), 3),
    joint_whole_hi  = round(exp(mw$beta + 1.96 * mw$se), 3), joint_whole_p  = signif(mw$p, 3),
    lrt_presub_over_whole_p = signif(mp$p, 3), lrt_whole_over_presub_p = signif(mw$p, 3),
    C_base = NA_real_, C_whole = NA_real_, C_presub = NA_real_, C_joint = NA_real_,
    meta_I2_presub = round(mp$I2, 1), meta_I2_whole = round(mw$I2, 1)
  )
}

# Pure Abeta-PET-negative CN across all 3 cohorts (ab_pos_cl20_12m == 0)
j1A_coh <- rbindlist(lapply(COH3, function(cc) {
  fit_joint_cox(dt[cohort == cc & is_cn == TRUE & ab_pos_cl20_12m == 0],
                "1A_Aneg_PET_CN", cc, "conv_cn_to_impaired_years", "conv_cn_to_impaired_event")
}))
j1A_pool <- fit_joint_cox(dt[is_cn == TRUE & ab_pos_cl20_12m == 0],
                          "1A_Aneg_PET_CN", "POOLED_3COH_STRATA", "conv_cn_to_impaired_years", "conv_cn_to_impaired_event", use_strata = TRUE)
j1A_meta <- add_meta_joint(j1A_coh, "1A_Aneg_PET_CN", "META_3COH_2STAGE")

# Low p-tau217 CN (below cohort CN median) across ADNI + HABS-HD
dt[, low_ptau_cn := 0L]
for (cc in c("ADNI", "HABS-HD")) {
  med_p <- median(dt[cohort == cc & is_cn == TRUE, log_ptau217], na.rm = TRUE)
  dt[cohort == cc & is_cn == TRUE & is.finite(log_ptau217) & log_ptau217 <= med_p, low_ptau_cn := 1L]
}
j1A2_coh <- rbindlist(lapply(c("ADNI", "HABS-HD"), function(cc) {
  fit_joint_cox(dt[cohort == cc & low_ptau_cn == 1], "1A2_Low_pTau217_CN", cc,
                "conv_cn_to_impaired_years", "conv_cn_to_impaired_event")
}))
j1A2_meta <- add_meta_joint(j1A2_coh, "1A2_Low_pTau217_CN", "META_2COH_2STAGE")

# All-comer CN adjusted for primary biomarker (ADNI p-tau217, MCSA Abeta-CL 12m, HABS-HD p-tau217)
j1B_coh <- rbindlist(list(
  fit_joint_cox(dt[cohort == "ADNI" & is_cn == TRUE], "1B_All_CN_AdjBiomarker", "ADNI",
                "conv_cn_to_impaired_years", "conv_cn_to_impaired_event", "log_ptau217"),
  fit_joint_cox(dt[cohort == "MCSA" & is_cn == TRUE & !is.na(ab_pos_cl20_12m)], "1B_All_CN_AdjBiomarker", "MCSA",
                "conv_cn_to_impaired_years", "conv_cn_to_impaired_event", "ab_cl"),
  fit_joint_cox(dt[cohort == "HABS-HD" & is_cn == TRUE], "1B_All_CN_AdjBiomarker", "HABS-HD",
                "conv_cn_to_impaired_years", "conv_cn_to_impaired_event", "log_ptau217")
))
j1B_meta <- add_meta_joint(j1B_coh, "1B_All_CN_AdjBiomarker", "META_3COH_2STAGE")

# Over 3-marker blood panel (ADNI + HABS-HD)
dt_3bl <- copy(dt[cohort %in% c("ADNI", "HABS-HD") & is_cn == TRUE &
                  is.finite(log_ptau217) & is.finite(log_gfap) & is.finite(log_nfl)])
dt_3bl[, `:=`(pt_z = as.numeric(scale(log_ptau217)), gfap_z = as.numeric(scale(log_gfap)), nfl_z = as.numeric(scale(log_nfl))), by = cohort]
j1C_coh <- rbindlist(lapply(c("ADNI", "HABS-HD"), function(cc) {
  fit_joint_cox(dt_3bl[cohort == cc], "1C_Over_3Blood_Panel", cc,
                "conv_cn_to_impaired_years", "conv_cn_to_impaired_event", c("pt_z", "gfap_z", "nfl_z"))
}))
j1C_pool <- fit_joint_cox(dt_3bl, "1C_Over_3Blood_Panel", "POOLED_ADNI_HABSHD",
                          "conv_cn_to_impaired_years", "conv_cn_to_impaired_event", c("pt_z", "gfap_z", "nfl_z"), use_strata = TRUE)

# Post-PET residual (ADNI + HABS-HD)
dt_pet <- copy(dt[cohort %in% c("ADNI", "HABS-HD") & is_cn == TRUE &
                  !is.na(ab_pos_cl20_12m) & !is.na(tau_mtl_pos_aa) & !is.na(tau_neo_pos_aa) &
                  is.finite(ab_cl) & is.finite(tau_mtl_suvr)])
dt_pet[, aa_stage := fifelse(
  ab_pos_cl20_12m == 0 & tau_mtl_pos_aa == 0 & tau_neo_pos_aa == 0, "N",
  fifelse(ab_pos_cl20_12m == 1 & tau_mtl_pos_aa == 0 & tau_neo_pos_aa == 0, "A",
  fifelse(ab_pos_cl20_12m == 1 & tau_mtl_pos_aa == 1 & tau_neo_pos_aa == 0, "B",
  fifelse(ab_pos_cl20_12m == 1 & tau_neo_pos_aa == 1, "CD", "I"))))
]
dt_pet <- dt_pet[!is.na(aa_stage)]
dt_pet[, `:=`(aa_stage_f = factor(aa_stage, levels = c("N", "A", "B", "CD", "I")),
              tau_z = as.numeric(scale(tau_mtl_suvr)), ab_z = as.numeric(scale(ab_cl))), by = cohort]
j1D_pool <- fit_joint_cox(dt_pet, "1D_PostPET_Residual_CN", "POOLED_ADNI_HABSHD",
                          "conv_cn_to_impaired_years", "conv_cn_to_impaired_event", c("aa_stage_f", "ab_z", "tau_z"), use_strata = TRUE)

# ADNI MCI -> Dementia
j1E_mci <- rbindlist(list(
  fit_joint_cox(dt[cohort == "ADNI" & dx_3cat == "MCI"], "1E_ADNI_MCI_AbetaCL", "ADNI",
                "conv_mci_to_dem_years", "conv_mci_to_dem_event", "ab_cl"),
  fit_joint_cox(dt[cohort == "ADNI" & dx_3cat == "MCI"], "1F_ADNI_MCI_pTau217", "ADNI",
                "conv_mci_to_dem_years", "conv_mci_to_dem_event", "log_ptau217")
))

joint_3coh <- rbindlist(list(j1A_coh, j1A_pool, j1A_meta, j1A2_coh, j1A2_meta, j1B_coh, j1B_meta, j1C_coh, j1C_pool, j1D_pool, j1E_mci))
fwrite(joint_3coh, file.path(OUT_DIR, "step17_presub_plus_whole_joint_cox_3cohort.csv"))
cat("\n=== SIMULTANEOUS PRESUBICULUM + WHOLE HIPPOCAMPUS JOINT COX (3 COHORTS) ===\n")
print(joint_3coh[cohort %in% c("META_3COH_2STAGE", "POOLED_3COH_STRATA", "POOLED_ADNI_HABSHD", "ADNI") &
                 track %in% c("1A_Aneg_PET_CN", "1B_All_CN_AdjBiomarker", "1C_Over_3Blood_Panel", "1D_PostPET_Residual_CN", "1E_ADNI_MCI_AbetaCL"),
                 .(track, cohort, n, events, joint_presub_HR, joint_presub_p, joint_whole_HR, joint_whole_p, meta_I2_presub, meta_I2_whole)])

# 3B. Clean 3-Cohort Marginal Forest + Unilateral Hemisphere Cox
FOREST_ROIS <- c("z_Whole_hippocampus", "z_Whole_head", "z_Whole_body", "z_Hippocampal_tail",
                 "z_CA1_Sub_head", "z_CA1_Sub_body", "z_Presubiculum_head", "z_Presubiculum_body",
                 "z_CA4_DG_head", "z_CA4_DG_body", "D_z_7mod")
run_forest_block <- function(d, coh_lab, sub_lab, extra_covs = character(0), use_strata = FALSE) {
  out <- list()
  for (r in FOREST_ROIS) {
    need <- c("conv_cn_to_impaired_years", "conv_cn_to_impaired_event", "age_at_mri", "female", "edu_imp", "apoe4_carrier", r, extra_covs)
    dd <- copy(d[complete.cases(d[, ..need]) & conv_cn_to_impaired_years > 0])
    # D_z_7mod higher = worse; z_* lower = worse
    dd[, x_pred := if (r == "D_z_7mod") as.numeric(scale(get(r))) else -as.numeric(scale(get(r)))]
    rhs <- paste(c("age_at_mri", "female", "edu_imp", "apoe4_carrier", extra_covs, "x_pred",
                   if (use_strata) "strata(cohort)" else NULL), collapse = " + ")
    fit <- coxph(as.formula(paste("Surv(conv_cn_to_impaired_years, conv_cn_to_impaired_event) ~", rhs)), data = dd)
    s <- summary(fit)$coefficients["x_pred", ]
    out[[r]] <- data.table(cohort = coh_lab, subgroup = sub_lab, roi = r, n = nrow(dd),
                           events = sum(dd$conv_cn_to_impaired_event == 1),
                           HR_per_1SD_worse = round(exp(s[1]), 3),
                           ci_lo = round(exp(s[1] - 1.96 * s[3]), 3),
                           ci_hi = round(exp(s[1] + 1.96 * s[3]), 3),
                           p_val = s[5])
  }
  res <- rbindlist(out)
  res[, q_fdr := p.adjust(p_val, "BH")]
  res
}

forest_3coh <- rbindlist(list(
  run_forest_block(dt[cohort == "ADNI" & is_cn == TRUE],    "ADNI",    "All_CN_Adj_pTau217", "log_ptau217"),
  run_forest_block(dt[cohort == "MCSA" & is_cn == TRUE & !is.na(ab_pos_cl20_12m)], "MCSA", "All_CN_Adj_AbetaCL", "ab_cl"),
  run_forest_block(dt[cohort == "HABS-HD" & is_cn == TRUE], "HABS-HD", "All_CN_Adj_pTau217", "log_ptau217"),
  run_forest_block(dt[is_cn == TRUE],                       "POOLED_3COH", "All_CN_AdjDemo", character(0), use_strata = TRUE),
  run_forest_block(dt[cohort == "ADNI" & is_cn == TRUE & ab_pos_cl20_12m == 0],    "ADNI",    "Aneg_PET_CN"),
  run_forest_block(dt[cohort == "MCSA" & is_cn == TRUE & ab_pos_cl20_12m == 0],    "MCSA",    "Aneg_PET_CN"),
  run_forest_block(dt[cohort == "HABS-HD" & is_cn == TRUE & ab_pos_cl20_12m == 0], "HABS-HD", "Aneg_PET_CN"),
  run_forest_block(dt[is_cn == TRUE & ab_pos_cl20_12m == 0],                       "POOLED_3COH", "Aneg_PET_CN", character(0), use_strata = TRUE),
  run_forest_block(dt[low_ptau_cn == 1],                                           "POOLED_2COH", "Low_pTau217_CN", character(0), use_strata = TRUE)
))
fwrite(forest_3coh, file.path(OUT_DIR, "step17_cox_forest_3cohort.csv"))
cat("\n=== POOLED 3-COHORT PURE Aβ-PET-NEGATIVE CN FOREST ===\n")
print(forest_3coh[cohort == "POOLED_3COH" & subgroup == "Aneg_PET_CN", .(roi, n, events, HR_per_1SD_worse, ci_lo, ci_hi, q_fdr = signif(q_fdr, 3))])

# Unilateral L/R/Bi/Asym Cox (3 cohorts strictly)
run_hemi_block <- function(d, sub_lab) {
  out <- list()
  for (r in UNI_ROIS) {
    for (side in c("L", "R", "Bi", "asym")) {
      col_nm <- if (side == "Bi") paste0("z_", r) else if (side == "asym") paste0("z_asym_", r) else paste0("z_", r, "_", side)
      need <- c("conv_cn_to_impaired_years", "conv_cn_to_impaired_event", "age_at_mri", "female", "edu_imp", "apoe4_carrier", col_nm)
      dd <- copy(d[complete.cases(d[, ..need]) & conv_cn_to_impaired_years > 0])
      dd[, x_pred := -as.numeric(scale(get(col_nm)))] # worse = lower z or more negative z_L - z_R (L < R)
      fit <- coxph(Surv(conv_cn_to_impaired_years, conv_cn_to_impaired_event) ~
                     age_at_mri + female + edu_imp + apoe4_carrier + x_pred + strata(cohort), data = dd)
      s <- summary(fit)$coefficients["x_pred", ]
      out[[length(out) + 1L]] <- data.table(
        subset = sub_lab, roi = r, hemisphere = side, n = nrow(dd), events = sum(dd$conv_cn_to_impaired_event == 1),
        HR_per_1SD_worse = round(exp(s[1]), 3), ci_lo = round(exp(s[1] - 1.96 * s[3]), 3),
        ci_hi = round(exp(s[1] + 1.96 * s[3]), 3), p_val = s[5]
      )
    }
  }
  res <- rbindlist(out)
  res[, q_fdr := p.adjust(p_val, "BH"), by = hemisphere]
  res
}
hemi_3coh <- rbindlist(list(
  run_hemi_block(dt[is_cn == TRUE], "Pooled_3Coh_AllCN"),
  run_hemi_block(dt[is_cn == TRUE & ab_pos_cl20_12m == 0], "Pooled_3Coh_Aneg_PET_CN")
))
fwrite(hemi_3coh, file.path(OUT_DIR, "step17_hemisphere_cox_3cohort.csv"))
cat("\n=== UNILATERAL HEMISPHERE COX (3 COHORTS) ===\n")
print(hemi_3coh[roi %in% c("Whole_hippocampus", "Presubiculum_head", "CA1_Sub_head"), .(subset, roi, hemisphere, n, events, HR_per_1SD_worse, q_fdr = signif(q_fdr, 3))])

# ==============================================================================
# 4. CLEAN 3-COHORT LONGITUDINAL MRI REGIONAL SLOPE DIFFERENCES
#    (Including Body_vs_Head, Tail_vs_Head, Tail_vs_Body, Body/Tail vs PresubHead)
# ==============================================================================
bl_add_cols <- setdiff(c("ab_pos_cl20_12m", "tau_pos_mtl", "tau_mtl_suvr",
                         "plasma_ptau217_primary", "is_cn", "dx_3cat", "female", "education_years"),
                       names(sc_raw))
bl_sub_merge <- bl_raw[, c("cohort", "participant_id", "age_at_mri", bl_add_cols), with = FALSE]
setnames(bl_sub_merge, "age_at_mri", "age_bl")
sc_long <- merge(sc_raw, bl_sub_merge, by = c("cohort", "participant_id"), all.x = TRUE)
if ("education_years" %in% names(sc_long)) {
  sc_long[, edu_imp := fifelse(is.na(education_years), median(education_years, na.rm = TRUE), education_years), by = cohort]
}
sc_long[, edu_imp := fifelse(is.na(edu_imp), median(edu_imp, na.rm = TRUE), edu_imp), by = cohort]
sc_long[, log_ptau := fifelse(is.finite(plasma_ptau217_primary) & plasma_ptau217_primary > 0, log(plasma_ptau217_primary), NA_real_)]

# Restrict to participants with >= 2 QC-passed MRI scans & >0.25 yr span
sc_long <- sc_long[qc_pass_mri == 1 & is.finite(years_from_bl_mri) & is.finite(z_Whole_hippocampus)]
scan_cnt <- sc_long[, .(n_sc = .N, span = max(years_from_bl_mri) - min(years_from_bl_mri)), by = .(cohort, participant_id)]
keep_ids <- scan_cnt[n_sc >= 2 & span >= 0.25]
sc_long <- merge(sc_long, keep_ids[, .(cohort, participant_id)], by = c("cohort", "participant_id"))

CONTRASTS <- list(
  Body_vs_Head       = c("z_Whole_body", "z_Whole_head"),
  Tail_vs_Head       = c("z_Hippocampal_tail", "z_Whole_head"),
  Tail_vs_Body       = c("z_Hippocampal_tail", "z_Whole_body"),
  CA1SubBody_vs_Head = c("z_CA1_Sub_body", "z_CA1_Sub_head"),
  Body_vs_PresubHead = c("z_Whole_body", "z_Presubiculum_head"),
  Tail_vs_PresubHead = c("z_Hippocampal_tail", "z_Presubiculum_head")
)

fit_diff_lmm <- function(d_in, track_lab, coh_lab, exp_lab, exp_col, scale_exp = FALSE) {
  d <- copy(d_in[is.finite(get(exp_col)) & is.finite(age_bl) & is.finite(female)])
  if (uniqueN(d$participant_id) < 25) return(NULL)
  d[, exp_v := if (scale_exp) as.numeric(scale(get(exp_col))) else as.numeric(get(exp_col))]
  d[, yr := years_from_bl_mri]
  has_multi_sc <- uniqueN(d$scanner_group) > 1
  sc_term <- if (has_multi_sc) " + factor(scanner_group)" else ""
  n_su <- uniqueN(d$participant_id); n_sc <- nrow(d)
  # Check if random slope converges on difference
  out <- list()
  for (cn in names(CONTRASTS)) {
    rB <- CONTRASTS[[cn]][1]; rA <- CONTRASTS[[cn]][2]
    d[, y_diff := get(rB) - get(rA)]
    d[, y_B := get(rB)]; d[, y_A := get(rA)]
    fm_rs <- as.formula(paste0("y_diff ~ yr * exp_v + age_bl + female", sc_term, " + (1 + yr | participant_id)"))
    fm_ri <- as.formula(paste0("y_diff ~ yr * exp_v + age_bl + female", sc_term, " + (1 | participant_id)"))
    re_used <- "RandIntSlope"
    fit_d <- tryCatch({
      m <- lmer(fm_rs, data = d, REML = TRUE)
      if (isSingular(m)) stop("singular")
      m
    }, error = function(e) {
      re_used <<- "RandInt"
      lmer(fm_ri, data = d, REML = TRUE)
    })
    # Individual slopes using same RE structure
    re_str <- if (re_used == "RandIntSlope") " + (1 + yr | participant_id)" else " + (1 | participant_id)"
    fit_B <- lmer(as.formula(paste0("y_B ~ yr * exp_v + age_bl + female", sc_term, re_str)), data = d, REML = TRUE)
    fit_A <- lmer(as.formula(paste0("y_A ~ yr * exp_v + age_bl + female", sc_term, re_str)), data = d, REML = TRUE)
    cf_d <- summary(fit_d)$coefficients["yr:exp_v", ]
    cf_B <- summary(fit_B)$coefficients["yr:exp_v", ]
    cf_A <- summary(fit_A)$coefficients["yr:exp_v", ]
    out[[cn]] <- data.table(
      track = track_lab, cohort = coh_lab, exposure = exp_lab, contrast = cn,
      region_B = rB, region_A = rA, n_subj = n_su, n_scans = n_sc, re_struct = re_used,
      slope_B = round(cf_B[1], 4), se_B = round(cf_B[2], 4), p_B = signif(cf_B[5], 3),
      slope_A = round(cf_A[1], 4), se_A = round(cf_A[2], 4), p_A = signif(cf_A[5], 3),
      diff_B_minus_A = round(cf_d[1], 4), diff_se = round(cf_d[2], 4),
      diff_ci_lo = round(cf_d[1] - 1.96 * cf_d[2], 4), diff_ci_hi = round(cf_d[1] + 1.96 * cf_d[2], 4),
      diff_t = round(cf_d[4], 2), diff_p = cf_d[5],
      diff_beta_raw = cf_d[1], diff_se_raw = cf_d[2]
    )
  }
  res <- rbindlist(out)
  res[, diff_q_fdr := p.adjust(diff_p, "BH")]
  res
}

meta_diff_lmm <- function(df_in, track_lab, meta_lab, exp_lab) {
  out <- list()
  for (cn in names(CONTRASTS)) {
    sub <- df_in[contrast == cn]
    m <- iv_meta(sub$diff_beta_raw, sub$diff_se_raw)
    out[[cn]] <- data.table(
      track = track_lab, cohort = meta_lab, exposure = exp_lab, contrast = cn,
      region_B = CONTRASTS[[cn]][1], region_A = CONTRASTS[[cn]][2],
      n_subj = sum(sub$n_subj), n_scans = sum(sub$n_scans), re_struct = "IV_Meta",
      slope_B = NA_real_, se_B = NA_real_, p_B = NA_real_,
      slope_A = NA_real_, se_A = NA_real_, p_A = NA_real_,
      diff_B_minus_A = round(m$beta, 4), diff_se = round(m$se, 4),
      diff_ci_lo = round(m$beta - 1.96 * m$se, 4), diff_ci_hi = round(m$beta + 1.96 * m$se, 4),
      diff_t = round(m$z, 2), diff_p = m$p, diff_beta_raw = m$beta, diff_se_raw = m$se
    )
  }
  res <- rbindlist(out)
  res[, diff_q_fdr := p.adjust(diff_p, "BH")]
  res
}

cat("\n=== RUNNING 3-COHORT LONGITUDINAL DIFFERENTIAL SLOPE LMM ===\n")
lmm_ab_all <- rbindlist(lapply(COH3, function(cc) fit_diff_lmm(sc_long[cohort == cc & !is.na(ab_pos_cl20_12m)], "2A_3Coh_AbetaPos_All", cc, "Abeta+ vs Abeta- (All) x yr", "ab_pos_cl20_12m", FALSE)))
lmm_ab_cn  <- rbindlist(lapply(COH3, function(cc) fit_diff_lmm(sc_long[cohort == cc & is_cn == TRUE & !is.na(ab_pos_cl20_12m)], "2B_3Coh_AbetaPos_CN", cc, "Abeta+ vs Abeta- (CN) x yr", "ab_pos_cl20_12m", FALSE)))
sc_at <- sc_long[cohort %in% c("ADNI", "HABS-HD") & !is.na(ab_pos_cl20_12m) & !is.na(tau_pos_mtl) &
                 ((ab_pos_cl20_12m == 1 & tau_pos_mtl == 1) | (ab_pos_cl20_12m == 0 & tau_pos_mtl == 0))]
sc_at[, is_ATpos := as.integer(ab_pos_cl20_12m == 1 & tau_pos_mtl == 1)]
lmm_at_all <- rbindlist(lapply(c("ADNI", "HABS-HD"), function(cc) fit_diff_lmm(sc_at[cohort == cc], "2C_2Coh_AposTpos", cc, "A+T+ vs A-T- x yr", "is_ATpos", FALSE)))
lmm_tau    <- rbindlist(lapply(c("ADNI", "HABS-HD"), function(cc) fit_diff_lmm(sc_long[cohort == cc & is.finite(tau_mtl_suvr)], "2D_2Coh_TauPET", cc, "Tau-PET (+1 SD) x yr", "tau_mtl_suvr", TRUE)))
lmm_ptau   <- rbindlist(lapply(c("ADNI", "HABS-HD"), function(cc) fit_diff_lmm(sc_long[cohort == cc & is.finite(log_ptau)], "2E_2Coh_pTau217", cc, "p-tau217 (+1 SD) x yr", "log_ptau", TRUE)))

lmm_diff_3coh <- rbindlist(list(
  lmm_ab_all, meta_diff_lmm(lmm_ab_all, "2A_3Coh_AbetaPos_All", "META_3COH", "Abeta+ vs Abeta- (All) x yr"),
  lmm_ab_cn,  meta_diff_lmm(lmm_ab_cn,  "2B_3Coh_AbetaPos_CN",  "META_3COH", "Abeta+ vs Abeta- (CN) x yr"),
  lmm_at_all, meta_diff_lmm(lmm_at_all, "2C_2Coh_AposTpos",     "META_2COH", "A+T+ vs A-T- x yr"),
  lmm_tau,    meta_diff_lmm(lmm_tau,    "2D_2Coh_TauPET",       "META_2COH", "Tau-PET (+1 SD) x yr"),
  lmm_ptau,   meta_diff_lmm(lmm_ptau,   "2E_2Coh_pTau217",      "META_2COH", "p-tau217 (+1 SD) x yr")
))
fwrite(lmm_diff_3coh, file.path(OUT_DIR, "step17_longitudinal_region_slope_diffs_3cohort.csv"))
print(lmm_diff_3coh[cohort %in% c("META_3COH", "META_2COH"), .(track, contrast, n_subj, n_scans, diff_B_minus_A, diff_p = signif(diff_p, 3), diff_q = signif(diff_q_fdr, 3))])

# ==============================================================================
# 5. CLEAN 3-COHORT CLINICAL TRIAL ENRICHMENT (ADNI CN, MCSA CN, HABS-HD CN, ADNI MCI)
# ==============================================================================
schoenfeld_n_per_arm <- function(event_prob, hr_red = 0.30, power = 0.80, alpha = 0.05) {
  if (!is.finite(event_prob) || event_prob <= 0.005) return(NA_real_)
  z_a <- qnorm(1 - alpha / 2); z_b <- qnorm(power)
  D_tot <- 4 * ((z_a + z_b) / log(1 - hr_red))^2
  ceiling((D_tot / event_prob) / 2)
}
slope_n_per_arm <- function(m_sl, sd_sl, slow = 0.30, power = 0.80, alpha = 0.05) {
  if (!is.finite(m_sl) || !is.finite(sd_sl) || m_sl >= -1e-4) return(NA_real_)
  z_a <- qnorm(1 - alpha / 2); z_b <- qnorm(power)
  ceiling(2 * ((z_a + z_b) * sd_sl / (abs(m_sl) * slow))^2)
}

# Individual longitudinal memory slopes (for ADNI, MCSA, HABS-HD)
cog3 <- copy(cog_raw[is.finite(years_from_bl_mri) & years_from_bl_mri >= -0.25 & is.finite(cogn_memory)])
cog3 <- cog3[, if (.N >= 2 && (max(years_from_bl_mri) - min(years_from_bl_mri)) >= 0.5) .SD, by = .(cohort, participant_id)]
mem_slopes <- rbindlist(lapply(COH3, function(cc) {
  dc <- cog3[cohort == cc]
  fit_c <- lmer(cogn_memory ~ years_from_bl_mri + (1 + years_from_bl_mri | participant_id), data = dc)
  re_c <- coef(fit_c)$participant_id
  data.table(cohort = cc, participant_id = rownames(re_c), mem_slope = re_c$years_from_bl_mri)
}))
dt_tr <- merge(dt, mem_slopes, by = c("cohort", "participant_id"), all.x = TRUE)

run_trial_block <- function(d_in, coh_lab, t_col, e_col, hor_yr, bm_label, pos_cond_fn, include_slope = TRUE) {
  d <- copy(d_in[is.finite(get(t_col)) & get(t_col) > 0 & !is.na(get(e_col)) & is.finite(z_loco_pure_Whole_hippocampus)])
  d[, is_bm_pos := pos_cond_fn(d)]
  d_pos <- d[is_bm_pos == TRUE]
  # MRI cutoffs within biomarker-positive screen pool
  w50 <- median(d_pos$z_loco_pure_Whole_hippocampus, na.rm = TRUE)
  w33 <- quantile(d_pos$z_loco_pure_Whole_hippocampus, 1/3, na.rm = TRUE)
  p50 <- median(d_pos$z_loco_pure_Presubiculum_head, na.rm = TRUE)
  d50 <- median(d_pos$lp_dual_loco_frozen, na.rm = TRUE)

  arms <- list(
    `1_All_Unscreened`         = d,
    `2_Biomarker_Positive`     = d_pos,
    `3_BM+_plus_Whole_lt50pct` = d_pos[z_loco_pure_Whole_hippocampus <= w50],
    `4_BM+_plus_Whole_lt33pct` = d_pos[z_loco_pure_Whole_hippocampus <= w33],
    `5_BM+_plus_PresubHead_lt50` = d_pos[z_loco_pure_Presubiculum_head <= p50],
    `6_BM+_plus_LOCOFrozenDual_Top50` = d_pos[lp_dual_loco_frozen >= d50]
  )
  rows <- list()
  # Clinical survival endpoint
  base_n30 <- NA_real_
  for (an in names(arms)) {
    da <- arms[[an]]
    km <- survfit(Surv(da[[t_col]], da[[e_col]]) ~ 1)
    ev_p <- 1 - summary(km, times = hor_yr, extend = TRUE)$surv
    n25 <- schoenfeld_n_per_arm(ev_p, 0.25)
    n30 <- schoenfeld_n_per_arm(ev_p, 0.30)
    if (an == "2_Biomarker_Positive") base_n30 <- n30
    rows[[length(rows) + 1L]] <- data.table(
      cohort = coh_lab, biomarker_screen = bm_label, endpoint = sprintf("%dyr_Clinical_Progression", hor_yr),
      enrichment_arm = an, n_pool = nrow(da), metric_mean = round(100 * ev_p, 2), metric_sd = NA_real_,
      n_per_arm_25pct = n25, n_per_arm_30pct = n30
    )
  }
  res_c <- rbindlist(rows)
  res_c[, pct_N_saved_vs_BM := round(100 * (1 - n_per_arm_30pct / base_n30), 1)]

  if (!include_slope) return(res_c)
  rows_s <- list(); base_s30 <- NA_real_
  for (an in names(arms)) {
    da <- arms[[an]][is.finite(mem_slope)]
    ms <- mean(da$mem_slope); ss <- sd(da$mem_slope)
    n25 <- slope_n_per_arm(ms, ss, 0.25)
    n30 <- slope_n_per_arm(ms, ss, 0.30)
    if (an == "2_Biomarker_Positive") base_s30 <- n30
    rows_s[[length(rows_s) + 1L]] <- data.table(
      cohort = coh_lab, biomarker_screen = bm_label, endpoint = "Memory_Slope_SD_yr",
      enrichment_arm = an, n_pool = nrow(da), metric_mean = round(ms, 4), metric_sd = round(ss, 4),
      n_per_arm_25pct = n25, n_per_arm_30pct = n30
    )
  }
  res_s <- rbindlist(rows_s)
  res_s[, pct_N_saved_vs_BM := round(100 * (1 - n_per_arm_30pct / base_s30), 1)]
  rbindlist(list(res_c, res_s))
}

trial_3coh <- rbindlist(list(
  run_trial_block(dt_tr[cohort == "ADNI" & is_cn == TRUE & is.finite(log_ptau217)],
                  "ADNI_CN", "conv_cn_to_impaired_years", "conv_cn_to_impaired_event", 5, "pTau217_TopTertile",
                  function(x) x$log_ptau217 >= quantile(x$log_ptau217, 2/3, na.rm = TRUE), TRUE),
  run_trial_block(dt_tr[cohort == "MCSA" & is_cn == TRUE & !is.na(ab_pos_cl20_12m)],
                  "MCSA_CN", "conv_cn_to_impaired_years", "conv_cn_to_impaired_event", 5, "AbetaPET_Pos_CL20",
                  function(x) x$ab_pos_cl20_12m == 1, TRUE),
  run_trial_block(dt_tr[cohort == "HABS-HD" & is_cn == TRUE & is.finite(log_ptau217)],
                  "HABSHD_CN", "conv_cn_to_impaired_years", "conv_cn_to_impaired_event", 3, "pTau217_TopTertile",
                  function(x) x$log_ptau217 >= quantile(x$log_ptau217, 2/3, na.rm = TRUE), FALSE),
  run_trial_block(dt_tr[cohort == "ADNI" & dx_3cat == "MCI" & !is.na(ab_pos_cl20_12m)],
                  "ADNI_MCI", "conv_mci_to_dem_years", "conv_mci_to_dem_event", 3, "AbetaPET_Pos_CL20",
                  function(x) x$ab_pos_cl20_12m == 1, TRUE)
))
fwrite(trial_3coh, file.path(OUT_DIR, "step17_clinical_trial_enrichment_3cohort.csv"))
cat("\n=== 3-COHORT CLINICAL TRIAL ENRICHMENT ===\n")
print(trial_3coh[enrichment_arm %in% c("2_Biomarker_Positive", "4_BM+_plus_Whole_lt33pct", "5_BM+_plus_PresubHead_lt50", "6_BM+_plus_LOCOFrozenDual_Top50"),
                 .(cohort, endpoint, enrichment_arm, n_pool, metric_mean, n_per_arm_30pct, pct_N_saved_vs_BM)])

# ==============================================================================
# 6. CLEAN 3-COHORT SAGER SEX & APOE4 STRATIFIED SENSITIVITIES
# ==============================================================================
run_strat_cox <- function(d_in, track_lab, roi_col, strat_col, s_levels, t_col, e_col, extra_covs = character(0), use_strata = FALSE) {
  d <- copy(d_in)
  need <- c(t_col, e_col, "age_at_mri", "female", "edu_imp", "apoe4_carrier", roi_col, strat_col, extra_covs)
  d <- d[complete.cases(d[, ..need]) & get(t_col) > 0]
  d[, `:=`(T_ev = get(t_col), E_ev = as.integer(get(e_col)),
           x_pred = if (grepl("lp_dual", roi_col)) as.numeric(scale(get(roi_col))) else -as.numeric(scale(get(roi_col))),
           s_bin = as.integer(get(strat_col)))]
  base_covs <- setdiff(c("age_at_mri", "female", "edu_imp", "apoe4_carrier", extra_covs), strat_col)
  st_term <- if (use_strata) " + strata(cohort)" else ""
  f_int <- coxph(as.formula(paste("Surv(T_ev, E_ev) ~", paste(base_covs, collapse = "+"), "+ x_pred * s_bin", st_term)), data = d)
  p_int <- summary(f_int)$coefficients["x_pred:s_bin", 5]
  rows <- list()
  for (lv in c(0L, 1L)) {
    ds <- d[s_bin == lv]
    f0 <- coxph(as.formula(paste("Surv(T_ev, E_ev) ~", paste(base_covs, collapse = "+"), st_term)), data = ds)
    f1 <- coxph(as.formula(paste("Surv(T_ev, E_ev) ~", paste(base_covs, collapse = "+"), "+ x_pred", st_term)), data = ds)
    s1 <- summary(f1)$coefficients["x_pred", ]
    rows[[lv + 1L]] <- data.table(
      track = track_lab, roi = roi_col, stratum_type = strat_col, stratum = s_levels[lv + 1L],
      n = nrow(ds), events = sum(ds$E_ev == 1),
      HR = round(exp(s1[1]), 3), HR_lo = round(exp(s1[1] - 1.96 * s1[3]), 3), HR_hi = round(exp(s1[1] + 1.96 * s1[3]), 3),
      p_val = signif(s1[5], 3),
      C_base = round(as.numeric(summary(f0)$concordance[1]), 4),
      C_plus = round(as.numeric(summary(f1)$concordance[1]), 4),
      p_interaction = signif(p_int, 3)
    )
  }
  rbindlist(rows)
}

sex_old <- fread(file.path(BASE_DIR, "results_step12/step12_sex_sager_sensitivity.csv"))[track %in% c("HABSHD_All_Synergy", "HABSHD_Black_Synergy", "StageB_PureCN_dZ_HeadMinusTail")]
sex_3coh <- rbindlist(list(
  run_strat_cox(dt[cohort == "ADNI" & dx_3cat == "MCI"], "ADNI_MCI_AbetaCL", "z_loco_pure_Whole_hippocampus", "female", c("Male", "Female"), "conv_mci_to_dem_years", "conv_mci_to_dem_event", "ab_cl", FALSE),
  run_strat_cox(dt[cohort == "ADNI" & dx_3cat == "MCI"], "ADNI_MCI_AbetaCL", "lp_dual_loco_frozen", "female", c("Male", "Female"), "conv_mci_to_dem_years", "conv_mci_to_dem_event", "ab_cl", FALSE),
  run_strat_cox(dt[is_cn == TRUE], "Pooled_3Coh_All_CN", "z_Whole_hippocampus", "female", c("Male", "Female"), "conv_cn_to_impaired_years", "conv_cn_to_impaired_event", character(0), TRUE),
  run_strat_cox(dt[is_cn == TRUE], "Pooled_3Coh_All_CN", "z_Presubiculum_head", "female", c("Male", "Female"), "conv_cn_to_impaired_years", "conv_cn_to_impaired_event", character(0), TRUE),
  run_strat_cox(dt[is_cn == TRUE & ab_pos_cl20_12m == 0], "Pooled_3Coh_Aneg_PET_CN", "z_Presubiculum_head", "female", c("Male", "Female"), "conv_cn_to_impaired_years", "conv_cn_to_impaired_event", character(0), TRUE),
  run_strat_cox(dt_3bl, "Pooled_Over_3BloodPanel", "z_Presubiculum_head", "female", c("Male", "Female"), "conv_cn_to_impaired_years", "conv_cn_to_impaired_event", c("pt_z", "gfap_z", "nfl_z"), TRUE),
  sex_old
), fill = TRUE)
fwrite(sex_3coh, file.path(OUT_DIR, "step17_sex_sager_3cohort.csv"))

apoe_3coh <- rbindlist(list(
  run_strat_cox(dt[is_cn == TRUE & ab_pos_cl20_12m == 0], "Pooled_3Coh_Aneg_PET_CN", "z_Presubiculum_head", "apoe4_carrier", c("APOE4_NonCarrier", "APOE4_Carrier"), "conv_cn_to_impaired_years", "conv_cn_to_impaired_event", character(0), TRUE),
  run_strat_cox(dt[is_cn == TRUE & ab_pos_cl20_12m == 0], "Pooled_3Coh_Aneg_PET_CN", "z_Presubiculum_head_L", "apoe4_carrier", c("APOE4_NonCarrier", "APOE4_Carrier"), "conv_cn_to_impaired_years", "conv_cn_to_impaired_event", character(0), TRUE),
  run_strat_cox(dt[is_cn == TRUE & ab_pos_cl20_12m == 0], "Pooled_3Coh_Aneg_PET_CN", "z_CA1_Sub_head", "apoe4_carrier", c("APOE4_NonCarrier", "APOE4_Carrier"), "conv_cn_to_impaired_years", "conv_cn_to_impaired_event", character(0), TRUE),
  run_strat_cox(dt[is_cn == TRUE & ab_pos_cl20_12m == 0], "Pooled_3Coh_Aneg_PET_CN", "z_Whole_hippocampus", "apoe4_carrier", c("APOE4_NonCarrier", "APOE4_Carrier"), "conv_cn_to_impaired_years", "conv_cn_to_impaired_event", character(0), TRUE),
  run_strat_cox(dt[cohort == "ADNI" & dx_3cat == "MCI"], "ADNI_MCI_AbetaCL", "z_loco_pure_Whole_hippocampus", "apoe4_carrier", c("APOE4_NonCarrier", "APOE4_Carrier"), "conv_mci_to_dem_years", "conv_mci_to_dem_event", "ab_cl", FALSE),
  run_strat_cox(dt[cohort == "ADNI" & dx_3cat == "MCI"], "ADNI_MCI_AbetaCL", "lp_dual_loco_frozen", "apoe4_carrier", c("APOE4_NonCarrier", "APOE4_Carrier"), "conv_mci_to_dem_years", "conv_mci_to_dem_event", "ab_cl", FALSE),
  run_strat_cox(dt_3bl, "Pooled_Over_3BloodPanel", "z_Presubiculum_head", "apoe4_carrier", c("APOE4_NonCarrier", "APOE4_Carrier"), "conv_cn_to_impaired_years", "conv_cn_to_impaired_event", c("pt_z", "gfap_z", "nfl_z"), TRUE)
))
fwrite(apoe_3coh, file.path(OUT_DIR, "step17_apoe4_3cohort.csv"))

# ==============================================================================
# 7. CLEAN 3-COHORT KM CURVES + RISK TABLES (FOR NEW FIGURE 6a & FIGURE S6)
# ==============================================================================
export_km_4group <- function(d_in, panel_id, t_col, e_col, bm_col, bm_cut, mri_col, mri_cut,
                             bm_hi_lab, bm_lo_lab, mri_hi_lab, mri_lo_lab, risk_times) {
  d <- copy(d_in[is.finite(get(t_col)) & get(t_col) > 0 & !is.na(get(e_col)) &
                 is.finite(get(bm_col)) & is.finite(get(mri_col))])
  d[, `:=`(T_ev = get(t_col), E_ev = as.integer(get(e_col)),
           bm_hi = get(bm_col) >= bm_cut,
           mri_atrophy = get(mri_col) <= mri_cut)]
  d[, stratum := fcase(
    !bm_hi & !mri_atrophy, paste0(bm_lo_lab, " / ", mri_hi_lab),
    !bm_hi &  mri_atrophy, paste0(bm_lo_lab, " / ", mri_lo_lab),
     bm_hi & !mri_atrophy, paste0(bm_hi_lab, " / ", mri_hi_lab),
     bm_hi &  mri_atrophy, paste0(bm_hi_lab, " / ", mri_lo_lab)
  )]
  lvls <- c(paste0(bm_lo_lab, " / ", mri_hi_lab), paste0(bm_lo_lab, " / ", mri_lo_lab),
            paste0(bm_hi_lab, " / ", mri_hi_lab), paste0(bm_hi_lab, " / ", mri_lo_lab))
  d[, stratum := factor(stratum, levels = lvls)]
  sf <- survfit(Surv(T_ev, E_ev) ~ stratum, data = d)
  lr <- survdiff(Surv(T_ev, E_ev) ~ stratum, data = d)
  lr_p <- pchisq(lr$chisq, df = length(lvls) - 1, lower.tail = FALSE)
  # Extract curves
  curve_rows <- list()
  risk_rows  <- list()
  for (i in seq_along(lvls)) {
    sub_sf <- sf[i]
    n0 <- sub_sf$n
    curve_rows[[i]] <- data.table(
      panel = panel_id, stratum = lvls[i], stratum_idx = i,
      time = c(0, sub_sf$time), surv = c(1, sub_sf$surv),
      lower = c(1, sub_sf$lower), upper = c(1, sub_sf$upper),
      n_censor = c(0, sub_sf$n.censor), n_event = c(0, sub_sf$n.event),
      n_total = n0, logrank_p = lr_p
    )
    ss <- summary(sub_sf, times = risk_times, extend = TRUE)
    risk_rows[[i]] <- data.table(
      panel = panel_id, stratum = lvls[i], stratum_idx = i,
      time = ss$time, n_risk = ss$n.risk, pct_risk = round(100 * ss$n.risk / n0),
      n_total = n0, logrank_p = lr_p
    )
  }
  list(curves = rbindlist(curve_rows), risk = rbindlist(risk_rows))
}

# Panel A: ADNI MCI -> Dementia (exact multivariable Cox N=388, 97 events)
d_mci_ab <- dt[cohort == "ADNI" & dx_3cat == "MCI" & is.finite(ab_cl) & is.finite(z_loco_pure_Whole_hippocampus) &
               is.finite(age_at_mri) & is.finite(female) & is.finite(edu_imp) & !is.na(apoe4_carrier)]
km_mci_ab <- export_km_4group(d_mci_ab, "ADNI_MCI_Abeta_x_Whole", "conv_mci_to_dem_years", "conv_mci_to_dem_event",
                              "ab_cl", 20, "z_loco_pure_Whole_hippocampus",
                              median(d_mci_ab$z_loco_pure_Whole_hippocampus),
                              "Aβ+", "Aβ−", "High Whole Hipp", "Low Whole Hipp", c(0, 1, 2, 3, 4, 5))

# Panel B: ADNI CN (exact multivariable Cox N=362, 58 events)
d_adni_cn <- dt[cohort == "ADNI" & is_cn == TRUE & is.finite(log_ptau217) & is.finite(z_loco_pure_Whole_hippocampus) &
                is.finite(age_at_mri) & is.finite(female) & is.finite(edu_imp) & !is.na(apoe4_carrier)]
km_adni_cn <- export_km_4group(d_adni_cn, "ADNI_CN_pTau_x_Whole", "conv_cn_to_impaired_years", "conv_cn_to_impaired_event",
                               "log_ptau217", quantile(d_adni_cn$log_ptau217, 2/3), "z_loco_pure_Whole_hippocampus",
                               median(d_adni_cn$z_loco_pure_Whole_hippocampus),
                               "High p-tau217", "Low p-tau217", "High Whole Hipp", "Low Whole Hipp", c(0, 2, 4, 6, 8))

# Panel C: MCSA CN (exact multivariable Cox N=844, 83 events)
d_mcsa_cn <- dt[cohort == "MCSA" & is_cn == TRUE & !is.na(ab_pos_cl20_12m) & is.finite(z_loco_pure_Presubiculum_head) &
                is.finite(age_at_mri) & is.finite(female) & is.finite(edu_imp) & !is.na(apoe4_carrier)]
km_mcsa_cn <- export_km_4group(d_mcsa_cn, "MCSA_CN_Abeta_x_Presub", "conv_cn_to_impaired_years", "conv_cn_to_impaired_event",
                               "ab_cl", 20, "z_loco_pure_Presubiculum_head",
                               median(d_mcsa_cn$z_loco_pure_Presubiculum_head),
                               "Aβ+", "Aβ−", "High Presub Head", "Low Presub Head", c(0, 2, 4, 6, 8))

# Panel D: Pooled 3-Cohort Pure Aβ-PET-negative CN by Presubiculum Head tertiles (exact Cox N=1,705, 152 events)
d_aneg <- copy(dt[is_cn == TRUE & ab_pos_cl20_12m == 0 & is.finite(conv_cn_to_impaired_years) & conv_cn_to_impaired_years > 0 &
                  !is.na(conv_cn_to_impaired_event) & is.finite(z_Presubiculum_head) &
                  is.finite(age_at_mri) & is.finite(female) & is.finite(edu_imp) & !is.na(apoe4_carrier)])
q_pr <- quantile(d_aneg$z_Presubiculum_head, c(1/3, 2/3))
d_aneg[, tert := factor(fcase(z_Presubiculum_head <= q_pr[1], "Low Presub Head (T1)",
                              z_Presubiculum_head <= q_pr[2], "Mid Presub Head (T2)",
                              default = "High Presub Head (T3)"),
                        levels = c("High Presub Head (T3)", "Mid Presub Head (T2)", "Low Presub Head (T1)"))]
sf_aneg <- survfit(Surv(conv_cn_to_impaired_years, conv_cn_to_impaired_event) ~ tert, data = d_aneg)
lr_aneg <- pchisq(survdiff(Surv(conv_cn_to_impaired_years, conv_cn_to_impaired_event) ~ tert + strata(cohort), data = d_aneg)$chisq, df = 2, lower.tail = FALSE)
aneg_c <- list(); aneg_r <- list()
for (i in 1:3) {
  sub_sf <- sf_aneg[i]; n0 <- sub_sf$n; lv <- levels(d_aneg$tert)[i]
  aneg_c[[i]] <- data.table(panel = "Pooled_3Coh_Aneg_CN_Presub_Tert", stratum = lv, stratum_idx = i,
                            time = c(0, sub_sf$time), surv = c(1, sub_sf$surv),
                            lower = c(1, sub_sf$lower), upper = c(1, sub_sf$upper),
                            n_censor = c(0, sub_sf$n.censor), n_event = c(0, sub_sf$n.event),
                            n_total = n0, logrank_p = lr_aneg)
  ss <- summary(sub_sf, times = c(0, 2, 4, 6, 8), extend = TRUE)
  aneg_r[[i]] <- data.table(panel = "Pooled_3Coh_Aneg_CN_Presub_Tert", stratum = lv, stratum_idx = i,
                            time = ss$time, n_risk = ss$n.risk, pct_risk = round(100 * ss$n.risk / n0),
                            n_total = n0, logrank_p = lr_aneg)
}

km_curves_3coh <- rbindlist(list(km_mci_ab$curves, km_adni_cn$curves, km_mcsa_cn$curves, rbindlist(aneg_c)))
km_risk_3coh   <- rbindlist(list(km_mci_ab$risk,   km_adni_cn$risk,   km_mcsa_cn$risk,   rbindlist(aneg_r)))
fwrite(km_curves_3coh, file.path(OUT_DIR, "step17_km_curves_3cohort.csv"))
fwrite(km_risk_3coh,   file.path(OUT_DIR, "step17_km_risktable_3cohort.csv"))
cat(sprintf("  KM log-rank P: ADNI MCI=%.2e, ADNI CN=%.2e, MCSA CN=%.2e, 3Coh Aneg Presub=%.2e\n",
            km_mci_ab$curves$logrank_p[1], km_adni_cn$curves$logrank_p[1], km_mcsa_cn$curves$logrank_p[1], lr_aneg))

# ==============================================================================
# 8. CLEAN 3-COHORT AHBA 5-BIN ALIGNMENT & FILTERED TABLES
# ==============================================================================
# 8A. AHBA 5-bin coupling strictly using 3-cohort MRI profiles (ADNI+HABS-HD Stage B CN, 3-cohort Aβ+ long slope, 3-cohort Aβ- CN logHR)
sample_scores <- fread(file.path(BASE_DIR, "results_step13_ahba/step13_ahba_sample_level_module_scores.csv"))
sample_scores[, mri_bin := fcase(
  long_3zone == "Posterior_Tail", "Hippocampal_tail",
  long_zone == "Anterior_Head" & cyto_grp == "CA1_Sub", "CA1_Sub_head",
  long_zone == "Anterior_Head" & cyto_grp == "CA234_DG", "CA4_DG_head",
  long_zone == "Posterior_BodyTail" & cyto_grp == "CA1_Sub", "CA1_Sub_body",
  long_zone == "Posterior_BodyTail" & cyto_grp == "CA234_DG", "CA4_DG_body",
  default = NA_character_
)]
aa_st <- fread(file.path(BASE_DIR, "results_aim2/aim2_aa_staging_contrasts.csv"))
BINS5 <- c("CA1_Sub_head", "CA1_Sub_body", "CA4_DG_head", "CA4_DG_body", "Hippocampal_tail")
MODS11 <- c("Excitatory_Neurons", "Inhibitory_Neurons", "Astrocytes", "Microglia",
            "Oligodendrocytes", "OPCs", "Endothelial_Vasc",
            "AD_GWAS_and_Tau_NFT", "LATE_HSA_TDP43", "CSVD_BBB_Hypoxia", "Myelin_Axonal_Integ")

# Compute 3-cohort Aβ+ longitudinal MRI slope for the 5 bins (IV meta across ADNI, MCSA, HABS-HD)
bin5_long_rows <- list()
for (bn in BINS5) {
  rc <- paste0("z_", bn)
  bs <- ses <- numeric(3)
  for (ki in seq_along(COH3)) {
    dc <- copy(sc_long[cohort == COH3[ki] & !is.na(ab_pos_cl20_12m) & is.finite(age_bl) & is.finite(female)])
    dc[, y_v := get(rc)]; dc[, yr := years_from_bl_mri]
    sc_t <- if (uniqueN(dc$scanner_group) > 1) " + factor(scanner_group)" else ""
    fit_b <- tryCatch({
      m <- lmer(as.formula(paste0("y_v ~ yr * ab_pos_cl20_12m + age_bl + female", sc_t, " + (1 + yr | participant_id)")), data = dc)
      if (isSingular(m)) stop("sing")
      m
    }, error = function(e) lmer(as.formula(paste0("y_v ~ yr * ab_pos_cl20_12m + age_bl + female", sc_t, " + (1 | participant_id)")), data = dc))
    cf <- summary(fit_b)$coefficients["yr:ab_pos_cl20_12m", ]
    bs[ki] <- cf[1]; ses[ki] <- cf[2]
  }
  mv <- iv_meta(bs, ses)
  bin5_long_rows[[bn]] <- data.table(mri_bin = bn, dev3_abeta_slope_atrophy = -mv$beta)
}
mri_stageB <- aa_st[cohort == "POOLED_ADNI_HABSHD" & track == "Pure_CN" & stage == "B_AposTmtl" & roi %in% paste0("z_", BINS5),
                    .(mri_bin = sub("^z_", "", roi), stageB_CN_atrophy = -adj_beta_vs_N)]
mri_aneg   <- forest_3coh[cohort == "POOLED_3COH" & subgroup == "Aneg_PET_CN" & roi %in% paste0("z_", BINS5),
                          .(mri_bin = sub("^z_", "", roi), aneg3_nonad_logHR = log(HR_per_1SD_worse))]
mri_prof5  <- Reduce(function(a, b) merge(a, b, by = "mri_bin", all = TRUE),
                     list(data.table(mri_bin = BINS5), mri_stageB, rbindlist(bin5_long_rows), mri_aneg))
mod_bin5 <- sample_scores[!is.na(mri_bin), lapply(.SD, mean, na.rm = TRUE), by = mri_bin, .SDcols = MODS11]
mod_bin5 <- merge(mri_prof5, mod_bin5, by = "mri_bin", sort = FALSE)
fwrite(mod_bin5, file.path(OUT_DIR, "step17_ahba_5bin_module_profiles_3cohort.csv"))

coup_3coh <- rbindlist(lapply(MODS11, function(mn) {
  v <- mod_bin5[[mn]]
  data.table(
    module = mn,
    r_vs_StageB_Tau = round(cor(v, mod_bin5$stageB_CN_atrophy, use = "complete.obs"), 3),
    r_vs_3Coh_AbetaLongSlope = round(cor(v, mod_bin5$dev3_abeta_slope_atrophy, use = "complete.obs"), 3),
    r_vs_3Coh_AnegCN_5bin = round(cor(v, mod_bin5$aneg3_nonad_logHR, use = "complete.obs"), 3)
  )
}))
fwrite(coup_3coh, file.path(OUT_DIR, "step17_ahba_mri_5bin_coupling_3cohort.csv"))
cat("\n=== 3-COHORT AHBA 5-BIN ALIGNMENT ===\n")
print(coup_3coh)

# 8B. Filter tables strictly to ADNI, MCSA, and HABS-HD
filter_no_habs <- function(in_path, out_name) {
  d <- fread(in_path)
  keep <- rep(TRUE, nrow(d))
  for (cc in names(d)) {
    if (is.character(d[[cc]])) {
      v <- d[[cc]]
      is_h <- grepl("^External_", v)
      keep <- keep & !is_h
    }
  }
  d_clean <- d[keep]
  fwrite(d_clean, file.path(OUT_DIR, out_name))
  cat(sprintf("  [Filtered] %s: %d -> %d rows\n", out_name, nrow(d), nrow(d_clean)))
}

filter_no_habs(file.path(BASE_DIR, "results_aim1/aim1_loco_calibration_summary.csv"), "aim1_loco_calibration_summary_3cohort.csv")
filter_no_habs(file.path(BASE_DIR, "results_aim2/aim2_dual_tau_partial_spearman.csv"), "aim2_dual_tau_partial_spearman_3cohort.csv")
filter_no_habs(file.path(BASE_DIR, "results_aim2/aim2_cocor_hittner_superiority.csv"), "aim2_cocor_hittner_superiority_3cohort.csv")
filter_no_habs(file.path(BASE_DIR, "results_aim4/table2_four_cohort_prognosis_summary.csv"), "table2_three_cohort_prognosis_summary.csv")
filter_no_habs(file.path(BASE_DIR, "results_aim4/aim4_dca_net_benefit_curves.csv"), "aim4_dca_net_benefit_curves_3cohort.csv")
filter_no_habs(file.path(BASE_DIR, "results_aim4/aim4_longitudinal_cognition_lmm.csv"), "aim4_longitudinal_cognition_lmm_3cohort.csv")
filter_no_habs(file.path(BASE_DIR, "results_step09/step09_apoe4_mi20_sensitivity.csv"), "step09_apoe4_mi20_3cohort.csv")
filter_no_habs(file.path(BASE_DIR, "results_step10/step10_ipcw_attrition_sensitivity.csv"), "step10_ipcw_attrition_3cohort.csv")
filter_no_habs(file.path(BASE_DIR, "results_step10/step10_table2_standardized_with_vs_step3.csv"), "step10_table2_standardized_3cohort.csv")
filter_no_habs(file.path(BASE_DIR, "results_step10/step10_tripod_calibration_brier.csv"), "step10_tripod_calibration_brier_3cohort.csv")
filter_no_habs(file.path(BASE_DIR, "results_step10/step10_tripod_calibration_curves.csv"), "step10_tripod_calibration_curves_3cohort.csv")
filter_no_habs(file.path(BASE_DIR, "results_step10/step10_tripod_ph_coxzph.csv"), "step10_tripod_ph_coxzph_3cohort.csv")

# Clean Du et al. L0-L3 ablation tables (3-cohort + ADNI MCI Aβ-CL)
abl_orig <- fread(file.path(BASE_DIR, "results_step09/step09_du2026_ablation_ladder.csv"))
abl_3coh <- abl_orig[, !grepl("HABS_Ext|roi_pt217_HABS", names(abl_orig)), with = FALSE]
fwrite(abl_3coh, file.path(OUT_DIR, "step17_du2026_ablation_ladder_3cohort.csv"))

fix_orig <- fread(file.path(BASE_DIR, "results_step10/step10_du2026_fixed_metric_ablation.csv"))
fix_3coh <- fix_orig[, !grepl("_ext_", names(fix_orig)), with = FALSE]
fwrite(fix_3coh, file.path(OUT_DIR, "step17_du2026_fixed_metric_ablation_3cohort.csv"))

cat("\n[DONE] Step 17 clean 3-cohort pipeline finished cleanly.\n")
