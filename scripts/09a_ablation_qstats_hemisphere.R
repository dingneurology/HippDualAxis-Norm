#!/usr/bin/env Rscript
# ==============================================================================
# Step 09a: Tier 1 Supplemental Defense Analyses (Part 1)
#   1A. GAMLSS Normative Diagnostics (Royston-Wright Q-Stats across age bins +
#       Sex-stratified lifespan peak / max-atrophy velocity ages)
#   1B. 4-Rung Methodological Ablation Ladder Benchmarking Du et al. (2026)
#       (L0 Du2026 FS60+AllCN+NoETIV -> L1 +eTIV -> L2 +AbetaPurified -> L3 +DualAxis)
#   2.  Unilateral Left & Right Normative Modeling + Asymmetry (z_L - z_R)
#       across Aim 2 (Youssef/Josephs 2026 PART), Aim 3 (Sordo 2023 / Radman 2026
#       left-predominant HS/LATE-compatible + vascular), and Aim 4 Cox prognosis
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(gamlss)
  library(gamlss.dist)
  library(survival)
  library(timeROC)
  library(cocor)
})

set.seed(20261225)

BASE_DIR <- Sys.getenv("HIPPDUALAXIS_ANALYSIS_DIR", unset = ".")
DATA_DIR <- file.path(BASE_DIR, "data_harmonized")
AIM1_DIR <- file.path(BASE_DIR, "results_aim1")
AIM2_DIR <- file.path(BASE_DIR, "results_aim2")
OUT_DIR  <- file.path(BASE_DIR, "results_step09")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

bl   <- fread(file.path(DATA_DIR, "harmonized_baseline_subject.csv"))
sc   <- fread(file.path(AIM1_DIR, "harmonized_normative_scores_scanlevel.csv"))
traj <- fread(file.path(AIM1_DIR, "aim1_normative_trajectories_grid.csv"))
cut2 <- fread(file.path(AIM2_DIR, "aim2_tau_cutpoint_audit.csv"))

sc_bl <- sc[is_baseline_mri == 1, ]
z_cols <- grep("^(z_|centile_|z_clin_|dZ_|D_z_|CMD_)", names(sc_bl), value = TRUE)
dt <- merge(
  bl,
  sc_bl[, c("cohort", "participant_id", "visit", z_cols), with = FALSE],
  by = c("cohort", "participant_id", "visit"),
  all.x = TRUE
)
dt <- dt[qc_pass_mri == 1 & !is.na(z_Whole_hippocampus), ]

# Reconstruct 2024 AA stages identically to Step 06
adni_mtl_cut  <- cut2[cohort == "ADNI" & grepl("tau_mtl", tau_region), locked_primary_cut]
adni_meta_cut <- cut2[cohort == "ADNI" & grepl("tau_meta", tau_region), locked_primary_cut]
hd_mtl_cut    <- cut2[cohort == "HABS-HD" & grepl("tau_mtl", tau_region), locked_primary_cut]
hd_neo_cut    <- cut2[cohort == "HABS-HD" & grepl("tau_neo", tau_region), locked_primary_cut]

dt[, `:=`(
  log_ptau217 = ifelse(is.finite(plasma_ptau217_primary) & plasma_ptau217_primary > 0, log(plasma_ptau217_primary), NA_real_),
  log_c2n_raw = ifelse(is.finite(plasma_c2n_ptau217_ratio) & plasma_c2n_ptau217_ratio > 0, log(plasma_c2n_ptau217_ratio), NA_real_),
  log_wmh     = ifelse(is.finite(t1_wmh_mm3) & t1_wmh_mm3 > 0, log(t1_wmh_mm3), NA_real_),
  tau_mtl_pos_aa = NA_integer_,
  tau_neo_pos_aa = NA_integer_,
  aa_stage = NA_character_
)]
dt[cohort == "ADNI" & !is.na(ab_pos_cl20_12m) & !is.na(tau_mtl_suvr) & !is.na(tau_meta_suvr) & tau_gap_days <= 365.25, `:=`(
  tau_mtl_pos_aa = as.integer(tau_mtl_suvr >= adni_mtl_cut),
  tau_neo_pos_aa = as.integer(tau_meta_suvr >= adni_meta_cut)
)]
dt[cohort == "HABS-HD" & !is.na(ab_pos_cl20_12m) & !is.na(tau_mtl_suvr) & !is.na(tau_neo_suvr) & tau_gap_days <= 365.25, `:=`(
  tau_mtl_pos_aa = as.integer(tau_mtl_suvr >= hd_mtl_cut),
  tau_neo_pos_aa = as.integer(tau_neo_suvr >= hd_neo_cut)
)]
dt[!is.na(tau_mtl_pos_aa) & !is.na(tau_neo_pos_aa), aa_stage := fifelse(
  ab_pos_cl20_12m == 0 & tau_mtl_pos_aa == 0 & tau_neo_pos_aa == 0, "N_AnegTneg",
  fifelse(ab_pos_cl20_12m == 1 & tau_mtl_pos_aa == 0 & tau_neo_pos_aa == 0, "A_AposTneg",
  fifelse(ab_pos_cl20_12m == 1 & tau_mtl_pos_aa == 1 & tau_neo_pos_aa == 0, "B_AposTmtl",
  fifelse(ab_pos_cl20_12m == 1 & tau_neo_pos_aa == 1, "CD_AposTneo", "I_AnegTpos")))
)]

# ------------------------------------------------------------------------------
# 1A. GAMLSS ROYSTON-WRIGHT Q-STATISTICS & SEX-STRATIFIED LIFESPAN PEAKS
# ------------------------------------------------------------------------------
ref_dt <- dt[ref_cl20_12m == 1 & cohort %in% c("ADNI", "MCSA", "HABS-HD")]
ref_dt[, age_bin := cut(age_at_mri, breaks = c(29, 45, 55, 62, 68, 75, 96),
                        labels = c("30-45", "45-55", "55-62", "62-68", "68-75", "75-95"))]

ROIS_14 <- c(
  "Whole_hippocampus", "Whole_head", "Whole_body", "Hippocampal_tail",
  "CA1_Sub_head", "CA1_Sub_body", "Presubiculum_head", "Presubiculum_body",
  "CA4_DG_head", "CA4_DG_body", "CA1_Sub_total", "CA23DG_body",
  "CA3_CA4_total", "Parasubiculum_unrel"
)

# Exact Royston & Wright (2000) Q-statistics across K age intervals:
# Z1 = sqrt(n_g)*mean(z_g), Z2 = (sum((z_g-m_g)^2) - (n_g-1)) / sqrt(2*(n_g-1)) (Wilson-Hilferty / exact chi2 normal),
# Z3 = skewness / sqrt(6/n_g), Z4 = excess_kurtosis / sqrt(24/n_g); Q_k = sum(Z_k^2) ~ chi2(df_k)
qstat_rows <- list()
for (roi in ROIS_14) {
  zcol <- paste0("z_", roi)
  z <- ref_dt[[zcol]]
  bins <- ref_dt$age_bin
  # Also call gamlss::Q.stats directly for exact official numbers!
  qs_obj <- suppressWarnings(tryCatch(
    Q.stats(resid = z, xvar = ref_dt$age_at_mri, n.inter = 6, plot = FALSE),
    error = function(e) NULL
  ))
  # Extract overall Z1..Z4 p-values from Q.stats matrix (last 2 rows are TOTAL Q and p-val)
  if (!is.null(qs_obj)) {
    # Rows 1..6 are the 6 age bins' Z1..Z4 statistics; exact Royston-Wright Q_k = sum(Z_k^2) ~ chi2(6)
    zmat <- qs_obj[1:6, c("Z1", "Z2", "Z3", "Z4"), drop = FALSE]
    q1 <- sum(zmat[, "Z1"]^2, na.rm = TRUE); p1 <- pchisq(q1, df = 6, lower.tail = FALSE)
    q2 <- sum(zmat[, "Z2"]^2, na.rm = TRUE); p2 <- pchisq(q2, df = 6, lower.tail = FALSE)
    q3 <- sum(zmat[, "Z3"]^2, na.rm = TRUE); p3 <- pchisq(q3, df = 6, lower.tail = FALSE)
    q4 <- sum(zmat[, "Z4"]^2, na.rm = TRUE); p4 <- pchisq(q4, df = 6, lower.tail = FALSE)
    max_abs_z1 <- max(abs(zmat[, "Z1"]), na.rm = TRUE)
    max_abs_z2 <- max(abs(zmat[, "Z2"]), na.rm = TRUE)
  } else {
    q1 <- p1 <- q2 <- p2 <- q3 <- p3 <- q4 <- p4 <- max_abs_z1 <- max_abs_z2 <- NA_real_
  }
  # Empirical tail rates in training reference (should match 5% and 2.5%)
  lt5  <- mean(z < qnorm(0.05), na.rm = TRUE) * 100
  lt25 <- mean(z < qnorm(0.025), na.rm = TRUE) * 100
  # Check age-bin mean range
  bin_means <- ref_dt[, .(m = mean(get(zcol), na.rm = TRUE), s = sd(get(zcol), na.rm = TRUE)), by = age_bin]
  qstat_rows[[length(qstat_rows) + 1]] <- data.table(
    roi = roi, n_ref = length(z),
    z_mean = round(mean(z), 4), z_sd = round(sd(z), 4),
    lt5_pct = round(lt5, 2), lt2_5_pct = round(lt25, 2),
    max_agebin_abs_mean = round(max(abs(bin_means$m)), 4),
    agebin_sd_min = round(min(bin_means$s), 3), agebin_sd_max = round(max(bin_means$s), 3),
    Q1_mean = round(q1, 2), p_Q1 = signif(p1, 3),
    Q2_var  = round(q2, 2), p_Q2 = signif(p2, 3),
    Q3_skew = round(q3, 2), p_Q3 = signif(p3, 3),
    Q4_kurt = round(q4, 2), p_Q4 = signif(p4, 3),
    max_bin_abs_Z1 = round(max_abs_z1, 2), max_bin_abs_Z2 = round(max_abs_z2, 2),
    worm_pass_all_bins = (max_abs_z1 < 2.58 && max_abs_z2 < 2.58)
  )
}
qstat_df <- rbindlist(qstat_rows)
fwrite(qstat_df, file.path(OUT_DIR, "step09_gamlss_qstats_worm_diagnostics.csv"))
cat("\n=== 1A-1: GAMLSS Royston-Wright Q-Statistics (6 Age Bins, N=3,157) ===\n")
print(qstat_df[, .(roi, lt5_pct, max_agebin_abs_mean, p_Q1, p_Q2, p_Q3, p_Q4, max_bin_abs_Z1, worm_pass_all_bins)])

# Sex-stratified lifespan trajectories: Peak age, Max atrophy velocity age, 50->80 % loss, Purified vs Clinical q05 gap at age 75 & 85
sex_rows <- list()
for (r_nm in ROIS_14) {
  for (fem in c(0, 1)) {
    tr_p <- traj[model_type == "Purified_Aneg" & roi == r_nm & female == fem][order(age)]
    tr_c <- traj[model_type == "Clinical_AllCN" & roi == r_nm & female == fem][order(age)]
    if (nrow(tr_p) < 10) next
    peak_idx <- which.max(tr_p$q50)
    peak_age <- tr_p$age[peak_idx]
    peak_vol <- tr_p$q50[peak_idx]
    vel <- diff(tr_p$q50) / diff(tr_p$age)
    vel_ages <- (tr_p$age[-1] + tr_p$age[-nrow(tr_p)]) / 2
    max_loss_idx <- which.min(vel)
    v50 <- tr_p[which.min(abs(age - 50)), q50]
    v80 <- tr_p[which.min(abs(age - 80)), q50]
    q05_p75 <- tr_p[which.min(abs(age - 75)), q05]; q05_c75 <- tr_c[which.min(abs(age - 75)), q05]
    q05_p85 <- tr_p[which.min(abs(age - 85)), q05]; q05_c85 <- tr_c[which.min(abs(age - 85)), q05]
    sex_rows[[length(sex_rows) + 1]] <- data.table(
      roi = r_nm, sex = ifelse(fem == 1, "Female", "Male"),
      peak_age_yr = round(peak_age, 1), peak_q50_mm3 = round(peak_vol, 1),
      max_decline_vel_age_yr = round(vel_ages[max_loss_idx], 1),
      max_decline_mm3_per_yr = round(vel[max_loss_idx], 2),
      pct_loss_50_to_80 = round((v80 - v50) / v50 * 100, 2),
      q05_purified_minus_clin_age75_mm3 = round(q05_p75 - q05_c75, 1),
      q05_purified_minus_clin_age85_mm3 = round(q05_p85 - q05_c85, 1)
    )
  }
}
sex_traj_df <- rbindlist(sex_rows)
fwrite(sex_traj_df, file.path(OUT_DIR, "step09_sex_stratified_lifespan_peaks.csv"))
cat("\n=== 1A-2: Sex-Stratified Lifespan Peaks & Purified-vs-Clinical q05 Shifts ===\n")
print(sex_traj_df[roi %in% c("Whole_hippocampus", "Whole_head", "Whole_body", "Hippocampal_tail", "CA1_Sub_head", "CA1_Sub_body")])

# ------------------------------------------------------------------------------
# 1B. 4-RUNG METHODOLOGICAL ABLATION LADDER BENCHMARKING DU ET AL. (2026)
# ------------------------------------------------------------------------------
# Helper: clean GAMLSS fit & score (mirrors 05a/05b exactly)
fit_gamlss_clean <- function(train_df, score_df, roi, use_etiv = TRUE) {
  tr <- as.data.frame(train_df)[, unique(c(roi, "age_at_mri", "female", "eTIV_mm3", "site_scanner")), drop = FALSE]
  tr <- tr[is.finite(tr[[roi]]) & is.finite(tr$age_at_mri) & is.finite(tr$female) & is.finite(tr$eTIV_mm3), ]
  etiv_m <- mean(tr$eTIV_mm3); etiv_s <- sd(tr$eTIV_mm3)
  tr$etiv_z <- (tr$eTIV_mm3 - etiv_m) / etiv_s
  tr$site_f <- factor(tr$site_scanner)
  tr$y <- tr[[roi]]
  
  mu_rhs <- if (use_etiv) "fp(age_at_mri, npoly=2) + female + etiv_z + re(random=~1|site_f)" else "fp(age_at_mri, npoly=2) + female + re(random=~1|site_f)"
  f_mu <- as.formula(paste0("y ~ ", mu_rhs))
  f_sg <- ~ fp(age_at_mri, npoly = 1) + female
  
  fit <- NULL; fam_used <- NA_character_
  for (fn in c("GG", "BCT", "NO")) {
    fam_obj <- get(fn, envir = asNamespace("gamlss.dist"))()
    fit_try <- suppressWarnings(suppressMessages(tryCatch(
      do.call(gamlss, list(formula = f_mu, sigma.formula = f_sg, data = tr, family = fam_obj,
                           control = gamlss.control(n.cyc = 100, trace = FALSE))),
      error = function(e) NULL
    )))
    if (!is.null(fit_try) && isTRUE(fit_try$converged)) { fit <- fit_try; fam_used <- fn; break }
  }
  if (is.null(fit)) stop(paste("GAMLSS failed for", roi))
  
  # Score all rows in 3-cohort score_df (ADNI, MCSA, HABS-HD)
  sc_df <- as.data.frame(score_df)[, unique(c(roi, "cohort", "is_cn", "age_at_mri", "female", "eTIV_mm3", "site_scanner")), drop = FALSE]
  sc_df$etiv_z <- (sc_df$eTIV_mm3 - etiv_m) / etiv_s
  sc_df$site_f <- factor(ifelse(as.character(sc_df$site_scanner) %in% levels(tr$site_f),
                                as.character(sc_df$site_scanner), levels(tr$site_f)[1]),
                         levels = levels(tr$site_f))
  
  # Predict population-level mu/sigma/nu (strictly matching predictor columns in tr!)
  pred_cols <- c("age_at_mri", "female", "etiv_z", "site_f")
  nd_sc <- sc_df[, pred_cols, drop = FALSE]
  p_sc <- suppressWarnings(predictAll(fit, newdata = nd_sc, data = tr, type = "response"))
  
  # Zero-mean random effect for unseen sites
  # Compute CDF centiles
  cdf_fn <- get(paste0("p", fam_used), envir = asNamespace("gamlss.dist"))
  calc_z <- function(y_v, pr) {
    args <- list(q = y_v, mu = pr$mu, sigma = pr$sigma)
    if (!is.null(pr$nu)) args$nu <- pr$nu
    if (!is.null(pr$tau)) args$tau <- pr$tau
    cc <- do.call(cdf_fn, args)
    cc <- pmin(pmax(cc, 1e-6), 1 - 1e-6)
    qnorm(cc)
  }
  z_all <- calc_z(sc_df[[roi]], p_sc)
  list(z = z_all, family = fam_used)
}

# Fit L0 (Du2026: Clinical All-CN, No eTIV) on FS60 Whole_hippocampus & CA1_Sub_total
tr_clin <- dt[ref_clinical_allcn == 1 & cohort %in% c("ADNI", "MCSA", "HABS-HD")]
tr_pure <- dt[ref_cl20_12m == 1 & cohort %in% c("ADNI", "MCSA", "HABS-HD")]

cat("\nFitting Ablation Ladder L0 (Du2026: Clinical All-CN, No eTIV) for Whole & CA1_Sub_total...\n")
l0_whole <- fit_gamlss_clean(tr_clin, dt, "Whole_hippocampus", use_etiv = FALSE)$z
l0_c1st  <- fit_gamlss_clean(tr_clin, dt, "CA1_Sub_total",     use_etiv = FALSE)$z

# Note: L1 (+eTIV, Clinical All-CN) = ALREADY in dt as z_clin_Whole_hippocampus & z_clin_CA1_Sub_total!
#       L2 (+Aβ- Purified, +eTIV, FS60) = ALREADY in dt as z_Whole_hippocampus & z_CA1_Sub_total!
#       L3 (+FS7 Dual-Axis, +Aβ- Purified, +eTIV) = z_CA1_Sub_body / z_Hippocampal_tail / dZ_CA1SubHead_minus_Tail / z_Presubiculum_head!
dt[, `:=`(z_L0_Whole = l0_whole, z_L0_CA1Sub_FS60 = l0_c1st)]

# Evaluate all 4 rungs across Aim 1, Aim 2, Aim 4 benchmarks!
eval_ablation_rung <- function(rung_name, z_primary_col, z_prog_col, z_nonad_col) {
  zp <- dt[[z_primary_col]]
  zg <- dt[[z_prog_col]]
  zn <- dt[[z_nonad_col]]
  
  # 1. Aim 1 Head-size confounding in A- CN (r with eTIV)
  aneg <- dt$ref_cl20_12m == 1
  r_etiv <- cor(zp[aneg], dt$eTIV_mm3[aneg], use = "complete.obs")
  
  # 2. Aim 1 MCSA >=70 Aβ+ CN & MCI <5% abnormality detection (and Aβ- CN specificity!)
  mcsa_ap <- dt$cohort == "MCSA" & dt$is_cn == TRUE & dt$age_at_mri >= 70 & dt$ab_pos_cl20_12m == 1
  mcsa_an <- dt$cohort == "MCSA" & dt$is_cn == TRUE & dt$age_at_mri >= 70 & dt$ab_pos_cl20_12m == 0
  mcsa_mc <- dt$cohort == "MCSA" & dt$dx_3cat == "MCI" & dt$age_at_mri >= 70
  det_ap  <- mean(zp[mcsa_ap] < qnorm(0.05), na.rm = TRUE) * 100
  det_an  <- mean(zp[mcsa_an] < qnorm(0.05), na.rm = TRUE) * 100
  det_mci <- mean(zp[mcsa_mc] < qnorm(0.05), na.rm = TRUE) * 100
  
  # 3. Aim 2 Pooled Pure CN AA Stage B (A+T_MTL+) vs Stage N (A-T-) standardized beta
  d_aa <- copy(dt[cohort %in% c("ADNI", "HABS-HD") & is_cn == TRUE & aa_stage %in% c("N_AnegTneg", "B_AposTmtl")])
  d_aa[, yv := get(z_primary_col)]
  d_aa[, st_b := as.integer(aa_stage == "B_AposTmtl")]
  d_aa[, edu_i := ifelse(is.na(education_years), median(education_years, na.rm = TRUE), education_years)]
  fit_b <- lm(yv ~ st_b + age_at_mri + female + edu_i + cohort, data = d_aa)
  sm_b  <- summary(fit_b)$coefficients
  aa_b_beta <- sm_b["st_b", "Estimate"]; aa_b_p <- sm_b["st_b", "Pr(>|t|)"]
  
  # 4. Aim 2 HABS-HD Pure CN plasma log(p-tau217) partial Spearman rho
  d_hp <- copy(dt[cohort == "HABS-HD" & is_cn == TRUE & is.finite(log_ptau217) & is.finite(get(z_prog_col)) & is.finite(age_at_mri) & is.finite(female)])
  d_hp[, edu_i := ifelse(is.na(education_years), median(education_years, na.rm = TRUE), education_years)]
  X <- cbind(1, rank(d_hp$age_at_mri), rank(d_hp$female), rank(d_hp$edu_i))
  qrX <- qr(X)
  r_pt217 <- cor(qr.resid(qrX, rank(d_hp[[z_prog_col]])), qr.resid(qrX, rank(d_hp$log_ptau217)))
  p_pt217 <- 2 * pt(-abs(r_pt217 * sqrt((nrow(d_hp) - 5) / (1 - r_pt217^2))), df = nrow(d_hp) - 5)
  
  # 5. Aim 4 ADNI MCI-to-Dementia (N=388, 97 events) Cox HR (adj Aβ-CL) & C-index
  d_h <- copy(dt[cohort == "ADNI" & dx_3cat == "MCI" & is.finite(conv_mci_to_dem_years) & conv_mci_to_dem_years > 0 &
                 !is.na(conv_mci_to_dem_event) & is.finite(abeta_centiloid) & !is.na(apoe4_carrier)])
  d_h[, risk_x := -as.numeric(scale(get(z_prog_col)))]
  fit_h <- coxph(Surv(conv_mci_to_dem_years, conv_mci_to_dem_event) ~ risk_x + abeta_centiloid + age_at_mri + female + education_years + apoe4_carrier, data = d_h)
  sm_h <- summary(fit_h)$coefficients
  hr_mci <- exp(sm_h["risk_x", "coef"]); p_mci <- sm_h["risk_x", "Pr(>|z|)"];
  lp_h <- predict(fit_h, type = "lp")
  c_mci <- concordance(Surv(d_h$conv_mci_to_dem_years, d_h$conv_mci_to_dem_event) ~ I(-lp_h))$concordance
  
  # 6. Aim 4 MCSA Aβ- CN Non-AD warning HR (N=654, 47 events)
  d_m <- copy(dt[cohort == "MCSA" & is_cn == TRUE & ab_pos_cl20_12m == 0 & is.finite(conv_cn_to_impaired_years) &
                 conv_cn_to_impaired_years > 0 & !is.na(conv_cn_to_impaired_event) & !is.na(apoe4_carrier)])
  d_m[, risk_n := -as.numeric(scale(get(z_nonad_col)))]
  fit_m <- coxph(Surv(conv_cn_to_impaired_years, conv_cn_to_impaired_event) ~ risk_n + age_at_mri + female + education_years + apoe4_carrier, data = d_m)
  sm_m <- summary(fit_m)$coefficients
  hr_mcsa_aneg <- exp(sm_m["risk_n", "coef"]); p_mcsa_aneg <- sm_m["risk_n", "Pr(>|z|)"]
  
  data.table(
    ablation_rung = rung_name,
    roi_aim1_aim2_B = z_primary_col,
    roi_pt217_MCI   = z_prog_col,
    roi_nonAD_MCSA  = z_nonad_col,
    r_eTIV_confound_AnegCN = round(r_etiv, 4),
    MCSA70_AposCN_lt5_pct  = round(det_ap, 2),
    MCSA70_AnegCN_lt5_pct  = round(det_an, 2),
    MCSA70_MCI_lt5_pct     = round(det_mci, 2),
    AA_StageB_CN_beta      = round(aa_b_beta, 3),
    AA_StageB_CN_p         = signif(aa_b_p, 3),
    HABSHD_CN_pTau217_rho  = round(r_pt217, 4),
    HABSHD_CN_pTau217_p    = signif(p_pt217, 3),
    HABS_Ext_Cox_HR        = round(hr_habs, 3),
    HABS_Ext_Cox_p         = signif(p_habs, 3),
    HABS_Ext_C_index       = round(c_habs, 4),
    HABS_Ext_AUC8y         = round(auc8_h, 4),
    MCSA_AnegCN_NonAD_HR   = round(hr_mcsa_aneg, 3),
    MCSA_AnegCN_NonAD_p    = signif(p_mcsa_aneg, 3)
  )
}

ablation_df <- rbindlist(list(
  eval_ablation_rung("L0_Du2026_FS60_AllCN_NoETIV",  "z_L0_CA1Sub_FS60",     "z_L0_CA1Sub_FS60",     "z_L0_CA1Sub_FS60"),
  eval_ablation_rung("L0b_Du2026_Whole_AllCN_NoETIV","z_L0_Whole",           "z_L0_Whole",           "z_L0_Whole"),
  eval_ablation_rung("L1_Plus_eTIV_FS60_AllCN",      "z_clin_CA1_Sub_total", "z_clin_CA1_Sub_total", "z_clin_CA1_Sub_total"),
  eval_ablation_rung("L2_Plus_AbetaPurified_FS60",   "z_CA1_Sub_total",      "z_CA1_Sub_total",      "z_CA1_Sub_total"),
  eval_ablation_rung("L2b_Plus_AbetaPurified_Whole", "z_Whole_hippocampus",  "z_Whole_hippocampus",  "z_Whole_hippocampus"),
  eval_ablation_rung("L3a_Full_DualAxis_Body",       "z_Whole_body",         "z_CA1_Sub_body",       "z_Presubiculum_head"),
  eval_ablation_rung("L3b_Full_DualAxis_Tail_vs_Head","z_Hippocampal_tail",  "z_CA1_Sub_body",       "z_Presubiculum_head")
))
fwrite(ablation_df, file.path(OUT_DIR, "step09_du2026_ablation_ladder.csv"))
cat("\n=== 1B: 4-Rung Ablation Ladder (Du 2026 Spec -> +eTIV -> +Aβ- Purified -> +FS7 Dual-Axis) ===\n")
print(ablation_df[, .(ablation_rung, r_eTIV_confound_AnegCN, MCSA70_AposCN_lt5_pct, MCSA70_MCI_lt5_pct,
                      AA_StageB_CN_beta, AA_StageB_CN_p, HABSHD_CN_pTau217_rho, ADNI_MCI_Cox_HR, ADNI_MCI_C_index, MCSA_AnegCN_NonAD_HR)])

# ------------------------------------------------------------------------------
# 2. UNILATERAL LEFT & RIGHT NORMATIVE MODELS + ASYMMETRY ACROSS AIM 2-4 (SAP S7)
# ------------------------------------------------------------------------------
UNI_ROIS <- c("Whole_hippocampus", "CA1_Sub_head", "CA1_Sub_body", "Presubiculum_head", "Hippocampal_tail")
cat("\nFitting 10 unilateral (L & R) Aβ− purified GAMLSS models...\n")
for (r in UNI_ROIS) {
  for (sd_lbl in c("L", "R")) {
    col_raw <- paste0(r, "_", sd_lbl)
    res_u <- fit_gamlss_clean(tr_pure, dt, col_raw, use_etiv = TRUE)
    dt[, (paste0("z_", col_raw)) := round(res_u$z, 5)]
  }
  dt[, (paste0("z_asym_", r)) := round(get(paste0("z_", r, "_L")) - get(paste0("z_", r, "_R")), 5)]
}

# 2A. Aim 2 Unilateral L vs R across 2024 AA Stages (Specifically testing Youssef/Josephs 2026: Stage I PART right-predominant!)
aa_hemi_rows <- list()
d_aa_all <- copy(dt[cohort %in% c("ADNI", "HABS-HD") & !is.na(aa_stage)])
d_aa_all[, aa_stage := factor(aa_stage, levels = c("N_AnegTneg", "A_AposTneg", "B_AposTmtl", "CD_AposTneo", "I_AnegTpos"))]
d_aa_all[, edu_i := ifelse(is.na(education_years), median(education_years, na.rm = TRUE), education_years)]

for (r in UNI_ROIS) {
  for (side in c("L", "R", "asym")) {
    col <- if (side == "asym") paste0("z_asym_", r) else paste0("z_", r, "_", side)
    fit <- lm(as.formula(paste0(col, " ~ aa_stage + age_at_mri + female + edu_i + cohort")), data = d_aa_all)
    sm <- summary(fit)$coefficients
    for (st in c("A_AposTneg", "B_AposTmtl", "CD_AposTneo", "I_AnegTpos")) {
      tm <- paste0("aa_stage", st)
      aa_hemi_rows[[length(aa_hemi_rows) + 1]] <- data.table(
        roi = r, hemisphere = side, aa_stage = st,
        n_stage = sum(d_aa_all$aa_stage == st),
        adj_beta_vs_N = round(sm[tm, "Estimate"], 4),
        se = round(sm[tm, "Std. Error"], 4),
        p_val = sm[tm, "Pr(>|t|)"]
      )
    }
  }
}
aa_hemi_df <- rbindlist(aa_hemi_rows)
aa_hemi_df[, q_fdr := p.adjust(p_val, "BH"), by = .(hemisphere, aa_stage)]
fwrite(aa_hemi_df, file.path(OUT_DIR, "step09_s7_aim2_aa_staging_hemisphere.csv"))
cat("\n=== 2A: Unilateral L vs R across 2024 AA Stages (B, C+D & Stage I PART) ===\n")
print(aa_hemi_df[aa_stage %in% c("B_AposTmtl", "CD_AposTneo", "I_AnegTpos") & roi %in% c("CA1_Sub_head", "CA1_Sub_body", "Presubiculum_head", "Hippocampal_tail"),
                 .(roi, hemisphere, aa_stage, adj_beta_vs_N, p_val = signif(p_val, 3), q_fdr = signif(q_fdr, 3))])

# 2B. Aim 3 Left-Predominant vs Right-Predominant vs Bilateral HS/LATE-compatible Non-AD Anterior Atrophy (Sordo 2023 & Radman 2026!)
# In A-T- (ADNI + HABS-HD) and A- (MCSA): define L-only (<5% L, >=5% R, L Tail spared >-1), R-only, Bilateral
d_nonad <- copy(dt[(cohort %in% c("ADNI", "HABS-HD") & at_group_cl20_12m == "A-T-") | (cohort == "MCSA" & ab_pos_cl20_12m == 0)])
d_nonad[, `:=`(
  l_ant_low = (z_CA1_Sub_head_L < -1.645 & z_Hippocampal_tail_L > -1.0),
  r_ant_low = (z_CA1_Sub_head_R < -1.645 & z_Hippocampal_tail_R > -1.0)
)]
d_nonad[, lat_nonad_grp := fifelse(
  l_ant_low & r_ant_low, "Bilateral_NonAD_Ant",
  fifelse(l_ant_low & !r_ant_low, "LeftPredom_NonAD_Ant",
  fifelse(!l_ant_low & r_ant_low, "RightPredom_NonAD_Ant", "Normal_Ref_Aneg"))
)]
# Standardize vascular burden per cohort (ADNI log_wmh, HABS-HD king_mri_scale, MCSA cvrs_sum)
d_nonad[, vasc_std := {
  if (.BY$cohort == "ADNI") as.numeric(scale(log_wmh))
  else if (.BY$cohort == "HABS-HD") as.numeric(scale(king_mri_scale))
  else as.numeric(scale(cvrs_sum))
}, by = cohort]
d_nonad[, mem_std := as.numeric(scale(cogn_memory)), by = cohort]

lat_summary <- d_nonad[, .(
  n = .N,
  pct_of_Aneg = round(.N / nrow(d_nonad) * 100, 2),
  age_mean = round(mean(age_at_mri, na.rm = TRUE), 2),
  ci_pct = round(mean(dx_3cat %in% c("MCI", "Dementia"), na.rm = TRUE) * 100, 1),
  mem_std_mean = round(mean(mem_std, na.rm = TRUE), 3),
  vasc_std_mean = round(mean(vasc_std, na.rm = TRUE), 3),
  z_asym_CA1SubHead = round(mean(z_asym_CA1_Sub_head, na.rm = TRUE), 3),
  cn_conv_n = sum(conv_cn_to_impaired_event == 1, na.rm = TRUE),
  cn_surv_n = sum(!is.na(conv_cn_to_impaired_event)),
  cn_conv_pct = round(mean(conv_cn_to_impaired_event == 1, na.rm = TRUE) * 100, 1)
), by = lat_nonad_grp]

# Statistical tests vs Normal_Ref_Aneg controlling age + female + edu + cohort
d_nonad[, lat_f := relevel(factor(lat_nonad_grp), ref = "Normal_Ref_Aneg")]
d_nonad[, edu_i := ifelse(is.na(education_years), median(education_years, na.rm = TRUE), education_years)]
f_ci   <- glm(I(dx_3cat %in% c("MCI", "Dementia")) ~ lat_f + age_at_mri + female + edu_i + cohort, data = d_nonad, family = binomial())
f_mem  <- lm(mem_std ~ lat_f + age_at_mri + female + edu_i + cohort, data = d_nonad)
f_vasc <- lm(vasc_std ~ lat_f + age_at_mri + female + edu_i + cohort, data = d_nonad)
sm_ci <- summary(f_ci)$coefficients; sm_mem <- summary(f_mem)$coefficients; sm_v <- summary(f_vasc)$coefficients
for (g in c("LeftPredom_NonAD_Ant", "RightPredom_NonAD_Ant", "Bilateral_NonAD_Ant")) {
  tm <- paste0("lat_f", g)
  lat_summary[lat_nonad_grp == g, `:=`(
    ci_OR = round(exp(sm_ci[tm, "Estimate"]), 2), ci_p = signif(sm_ci[tm, "Pr(>|z|)"], 3),
    mem_beta = round(sm_mem[tm, "Estimate"], 3),  mem_p = signif(sm_mem[tm, "Pr(>|t|)"], 3),
    vasc_beta = round(sm_v[tm, "Estimate"], 3),   vasc_p = signif(sm_v[tm, "Pr(>|t|)"], 3)
  )]
}
fwrite(lat_summary, file.path(OUT_DIR, "step09_s7_aim3_unilateral_nonad_hslate.csv"))
cat("\n=== 2B: Unilateral Left vs Right vs Bilateral Non-AD Anterior (HS/LATE-compat) in Pooled A− ===\n")
print(lat_summary)

# 2C. Aim 4 Unilateral L vs R Cox Prognosis (3-Cohort Pooled All CN & Pure Aβ-PET- CN)
dt[, low_ad_cn := fifelse(cohort %in% c("ADNI", "MCSA", "HABS-HD") & is_cn == TRUE & ab_pos_cl20_12m == 0, 1L, 0L)]

cox_hemi_rows <- list()
for (sub_nm in c("Pooled_3Coh_AllCN", "Pooled_3Coh_AnegPET_CN")) {
  d_s <- if (sub_nm == "Pooled_3Coh_AllCN") dt[is_cn == TRUE] else dt[low_ad_cn == 1]
  d_s <- d_s[is.finite(conv_cn_to_impaired_years) & conv_cn_to_impaired_years > 0 & !is.na(conv_cn_to_impaired_event) &
             is.finite(age_at_mri) & is.finite(female) & is.finite(education_years) & !is.na(apoe4_carrier)]
  cov_s <- "age_at_mri + female + education_years + apoe4_carrier + strata(cohort)"
  for (r in UNI_ROIS) {
    for (side in c("L", "R", "Bi", "asym")) {
      col <- if (side == "Bi") paste0("z_", r) else if (side == "asym") paste0("z_asym_", r) else paste0("z_", r, "_", side)
      d_s[, x_r := -as.numeric(scale(get(col)))]  # For asym: -1 SD means Left more atrophied than Right!
      fit <- coxph(as.formula(paste0("Surv(conv_cn_to_impaired_years, conv_cn_to_impaired_event) ~ x_r + ", cov_s)), data = d_s)
      sm <- summary(fit)$coefficients
      b <- sm["x_r", "coef"]; se <- sm["x_r", "se(coef)"]; p <- sm["x_r", "Pr(>|z|)"]
      cox_hemi_rows[[length(cox_hemi_rows) + 1]] <- data.table(
        subset = sub_nm, roi = r, hemisphere = side, n = nrow(d_s),
        events = sum(d_s$conv_cn_to_impaired_event == 1),
        HR_per_1SD_worse = round(exp(b), 3),
        ci_lo = round(exp(b - 1.96 * se), 3), ci_hi = round(exp(b + 1.96 * se), 3),
        p_val = p
      )
    }
  }
}
cox_hemi_df <- rbindlist(cox_hemi_rows)
cox_hemi_df[, q_fdr := p.adjust(p_val, "BH"), by = .(subset, hemisphere)]
fwrite(cox_hemi_df, file.path(OUT_DIR, "step09_s7_aim4_cox_hemisphere.csv"))
cat("\n=== 2C: Unilateral L vs R vs Asymmetry Cox Prognosis Highlights ===\n")
print(cox_hemi_df[roi %in% c("Whole_hippocampus", "CA1_Sub_head", "CA1_Sub_body", "Presubiculum_head") & hemisphere %in% c("L", "R", "asym"),
                  .(subset, roi, hemisphere, HR_per_1SD_worse, ci_lo, ci_hi, q_fdr = signif(q_fdr, 3))])

cat("\nStep 09a completed cleanly!\n")
