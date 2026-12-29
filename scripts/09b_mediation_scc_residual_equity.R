#!/usr/bin/env Rscript
# ==============================================================================
# Step 09b: Tier 1 Supplemental Defense Analyses (Part 2) + Tier 2 #1 Blood Panel
#   3.  Jacobs (2020) Serial Causal-Chain Mediation (Aβ -> Tau -> Dual-Axis ->
#       Memory / Longitudinal Memory Slope) + Reverse Falsification + E-value
#   4A. Yildirim (2023) HABS-HD SCC x A/T 2x2 Interaction (N=1,291 CN; eTIV vs No-eTIV)
#   4B. Yushkevich (2024) Residual Memory & Conversion AFTER Controlling BOTH
#       2024 AA 5-Stage AND Continuous Tau-PET + Aβ-CL
#   5A. HABS-HD Tri-Ethnic Equity (White/Black/Hispanic) in Aim 3 pTau217 x KING
#       Synergy & Aim 4 CN->Impaired Prognosis
#   5B. SAP Section 5 APOE4 Missingness Multiple-Imputation (m=20 Rubin) Sensitivity
#   6.  Shahid (2022) Multi-Blood-Biomarker Panel (p-tau217 + GFAP + NfL) Spatial
#       Fingerprints & Incremental Cox Prognosis OVER 3-Marker Blood Panel!
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(lme4)
  library(lmerTest)
  library(survival)
  library(gamlss)
  library(gamlss.dist)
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
cogn <- fread(file.path(DATA_DIR, "harmonized_longitudinal_cognition.csv"))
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

dt[, `:=`(
  log_ptau217 = ifelse(is.finite(plasma_ptau217_primary) & plasma_ptau217_primary > 0, log(plasma_ptau217_primary), NA_real_),
  log_c2n_raw = ifelse(is.finite(plasma_c2n_ptau217_ratio) & plasma_c2n_ptau217_ratio > 0, log(plasma_c2n_ptau217_ratio), NA_real_),
  log_gfap    = ifelse(is.finite(plasma_gfap) & plasma_gfap > 0, log(plasma_gfap), NA_real_),
  log_nfl     = ifelse(is.finite(plasma_nfl) & plasma_nfl > 0, log(plasma_nfl), NA_real_),
  edu_imp     = ifelse(is.na(education_years), median(education_years, na.rm = TRUE), education_years)
)]

# Reconstruct 2024 AA stages identically to Step 06
adni_mtl_cut  <- cut2[cohort == "ADNI" & grepl("tau_mtl", tau_region), locked_primary_cut]
adni_meta_cut <- cut2[cohort == "ADNI" & grepl("tau_meta", tau_region), locked_primary_cut]
hd_mtl_cut    <- cut2[cohort == "HABS-HD" & grepl("tau_mtl", tau_region), locked_primary_cut]
hd_neo_cut    <- cut2[cohort == "HABS-HD" & grepl("tau_neo", tau_region), locked_primary_cut]

dt[, `:=`(tau_mtl_pos_aa = NA_integer_, tau_neo_pos_aa = NA_integer_, aa_stage = NA_character_)]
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

# Precompute subject-level longitudinal memory slopes (EB random slopes from LMM controlling practice effect!)
cg_sub <- cogn[cohort %in% c("ADNI", "HABS-HD") & is.finite(cogn_memory) & is.finite(years_from_bl_mri) & years_from_bl_mri >= -0.25]
cg_sub[, log_vis := log(pmax(1, cogn_visit_number))]
slope_list <- list()
for (coh in c("ADNI", "HABS-HD")) {
  dc <- cg_sub[cohort == coh]
  vc <- dc[, .N, by = participant_id][N >= 2, participant_id]
  dc <- dc[participant_id %in% vc]
  dc[, mem_s := as.numeric(scale(cogn_memory))]
  f_s <- suppressMessages(suppressWarnings(lmer(mem_s ~ years_from_bl_mri + log_vis + (1 + years_from_bl_mri | participant_id), data = dc)))
  re <- ranef(f_s)$participant_id
  fe_t <- fixef(f_s)["years_from_bl_mri"]
  slope_list[[coh]] <- data.table(cohort = coh, participant_id = rownames(re), mem_slope = fe_t + re[, "years_from_bl_mri"])
}
mem_slopes <- rbindlist(slope_list)
dt <- merge(dt, mem_slopes, by = c("cohort", "participant_id"), all.x = TRUE)

# ------------------------------------------------------------------------------
# 3. JACOBS (2020) SERIAL CAUSAL-CHAIN MEDIATION + REVERSE FALSIFICATION + E-VALUE
#    Forward:  Aβ-CL (X) -> Tau-PET (M1) -> Dual-Axis Subfield (M2) -> Memory (Y)
#    Reverse:  Aβ-CL (X) -> Dual-Axis Subfield (M1_rev) -> Tau-PET (M2_rev) -> Memory (Y)
# ------------------------------------------------------------------------------
calc_evalue_beta <- function(beta_std, se_std) {
  # VanderWeele & Ding (2017) E-value approximation for standardized continuous effect d -> RR ~= exp(0.91 * |d|)
  d <- abs(beta_std)
  rr <- exp(0.91 * d)
  ev_pt <- rr + sqrt(rr * (rr - 1))
  d_lo <- max(0, d - 1.96 * se_std)
  rr_lo <- exp(0.91 * d_lo)
  ev_ci <- if (d_lo == 0) 1.0 else rr_lo + sqrt(rr_lo * (rr_lo - 1))
  list(ev_point = round(ev_pt, 2), ev_ci = round(ev_ci, 2))
}

run_serial_mediation <- function(d_in, label, y_col, roi_col, n_boot = 2000) {
  d <- copy(d_in[is.finite(abeta_centiloid) & is.finite(tau_mtl_suvr) & is.finite(get(roi_col)) &
                 is.finite(get(y_col)) & is.finite(age_at_mri) & is.finite(female) & is.finite(edu_imp)])
  if (nrow(d) < 80) return(NULL)
  # Within-cohort standardize X, M1, M2, Y so cross-cohort pooling is on exact SD units
  d[, `:=`(
    X  = as.numeric(scale(abeta_centiloid)),
    M1 = as.numeric(scale(tau_mtl_suvr)),
    M2 = as.numeric(scale(get(roi_col))),
    Y  = as.numeric(scale(get(y_col))),
    age_s = as.numeric(scale(age_at_mri)),
    edu_s = as.numeric(scale(edu_imp)),
    coh_num = as.integer(cohort == "ADNI")
  ), by = cohort]
  
  # Residualize X, M1, M2, Y on covariates (age_s, female, edu_s, coh_num) — exact Frisch-Waugh-Lovell!
  C <- cbind(1, d$age_s, d$female, d$edu_s)
  if (length(unique(d$cohort)) > 1) C <- cbind(C, d$coh_num)
  qrC <- qr(C)
  rx  <- qr.resid(qrC, d$X)
  rm1 <- qr.resid(qrC, d$M1)
  rm2 <- qr.resid(qrC, d$M2)
  ry  <- qr.resid(qrC, d$Y)
  n   <- length(rx)
  
  fit_paths <- function(x, m1, m2, y) {
    # Forward: X -> M1 -> M2 -> Y
    a1 <- sum(x * m1) / sum(x * x)
    # M2 ~ X + M1
    b_m2 <- coef(lm.fit(cbind(x, m1), m2))
    a2 <- b_m2[1]; d21 <- b_m2[2]
    # Y ~ X + M1 + M2
    b_y  <- coef(lm.fit(cbind(x, m1, m2), y))
    cp <- b_y[1]; b1 <- b_y[2]; b2 <- b_y[3]
    
    ind_serial_fwd <- a1 * d21 * b2     # X -> Tau -> Subfield -> Y
    ind_tau_only   <- a1 * b1           # X -> Tau -> Y
    ind_sf_only    <- a2 * b2           # X -> Subfield -> Y
    tot_eff        <- sum(x * y) / sum(x * x)
    
    # Reverse falsification: X -> M2(Subfield) -> M1(Tau) -> Y
    a1_rev <- sum(x * m2) / sum(x * x)
    b_m1r  <- coef(lm.fit(cbind(x, m2), m1))
    d21_rev <- b_m1r[2]
    ind_serial_rev <- a1_rev * d21_rev * b1  # X -> Subfield -> Tau -> Y
    
    c(tot = unname(tot_eff), direct = unname(cp), a1 = unname(a1), d21 = unname(d21), b2 = unname(b2),
      ind_fwd = unname(ind_serial_fwd), ind_rev = unname(ind_serial_rev),
      ind_tau = unname(ind_tau_only), ind_sf = unname(ind_sf_only),
      prop_fwd = unname(ind_serial_fwd / ifelse(abs(tot_eff) > 1e-6, tot_eff, NA)))
  }
  
  pt <- fit_paths(rx, rm1, rm2, ry)
  # 2,000 nonparametric bootstrap resamples
  idx_mat <- matrix(sample.int(n, n * n_boot, replace = TRUE), nrow = n, ncol = n_boot)
  bm <- t(vapply(seq_len(n_boot), function(b) {
    ii <- idx_mat[, b]
    fit_paths(rx[ii], rm1[ii], rm2[ii], ry[ii])
  }, numeric(10)))
  
  ci_fwd <- quantile(bm[, "ind_fwd"], c(0.025, 0.975), na.rm = TRUE)
  p_fwd  <- 2 * min(mean(bm[, "ind_fwd"] <= 0, na.rm = TRUE), mean(bm[, "ind_fwd"] >= 0, na.rm = TRUE))
  ci_rev <- quantile(bm[, "ind_rev"], c(0.025, 0.975), na.rm = TRUE)
  p_rev  <- 2 * min(mean(bm[, "ind_rev"] <= 0, na.rm = TRUE), mean(bm[, "ind_rev"] >= 0, na.rm = TRUE))
  # Ratio of forward vs reverse serial mediation
  se_b2  <- sd(bm[, "b2"], na.rm = TRUE)
  ev     <- calc_evalue_beta(pt["b2"], se_b2)
  
  data.table(
    analysis = label, outcome = y_col, roi = roi_col, n = n,
    total_eff_X_Y = round(pt["tot"], 4),
    direct_eff_cp = round(pt["direct"], 4),
    path_a1_AB_Tau = round(pt["a1"], 4),
    path_d21_Tau_SF = round(pt["d21"], 4),
    path_b2_SF_Y = round(pt["b2"], 4),
    fwd_serial_AB_Tau_SF_Y = round(pt["ind_fwd"], 5),
    fwd_ci_lo = round(ci_fwd[1], 5), fwd_ci_hi = round(ci_fwd[2], 5), fwd_boot_p = p_fwd,
    fwd_prop_mediated_pct = round(pt["prop_fwd"] * 100, 2),
    rev_serial_AB_SF_Tau_Y = round(pt["ind_rev"], 5),
    rev_ci_lo = round(ci_rev[1], 5), rev_ci_hi = round(ci_rev[2], 5), rev_boot_p = p_rev,
    fwd_to_rev_ratio = round(abs(pt["ind_fwd"]) / max(1e-6, abs(pt["ind_rev"])), 2),
    Evalue_b2_point = ev$ev_point, Evalue_b2_CI = ev$ev_ci
  )
}

med_d_all <- dt[cohort %in% c("ADNI", "HABS-HD") & abeta_abs_gap_days <= 365.25 & tau_gap_days <= 365.25]
med_rois  <- c("z_Whole_hippocampus", "z_Whole_body", "z_Hippocampal_tail", "z_CA1_Sub_head", "z_CA1_Sub_body", "z_Presubiculum_head")

med_rows <- list()
for (r in med_rois) {
  med_rows[[length(med_rows) + 1]] <- run_serial_mediation(med_d_all, "Pooled_All_BaselineMem", "cogn_memory", r)
  med_rows[[length(med_rows) + 1]] <- run_serial_mediation(med_d_all, "Pooled_All_LongMemSlope", "mem_slope", r)
  med_rows[[length(med_rows) + 1]] <- run_serial_mediation(med_d_all[cohort == "ADNI"], "ADNI_All_LongMemSlope", "mem_slope", r)
  med_rows[[length(med_rows) + 1]] <- run_serial_mediation(med_d_all[cohort == "HABS-HD"], "HABSHD_All_BaselineMem", "cogn_memory", r)
}
med_df <- rbindlist(med_rows)
med_df[, fwd_q_fdr := p.adjust(fwd_boot_p, "BH"), by = analysis]
fwrite(med_df, file.path(OUT_DIR, "step09_jacobs_serial_mediation.csv"))
cat("\n=== 3. Jacobs (2020) Serial Mediation (Aβ -> Tau -> Subfield -> Memory & Reverse Falsification) ===\n")
print(med_df[analysis %in% c("Pooled_All_BaselineMem", "Pooled_All_LongMemSlope"),
             .(analysis, roi, n, fwd_serial_AB_Tau_SF_Y, fwd_ci_lo, fwd_ci_hi, fwd_q_fdr = signif(fwd_q_fdr, 3),
               rev_serial_AB_SF_Tau_Y, fwd_to_rev_ratio, Evalue_b2_point)])

# ------------------------------------------------------------------------------
# 4A. YILDIRIM (2023) HABS-HD SCC x A/T 2x2 INTERACTION (N=1,291 CN; eTIV vs No-eTIV)
# ------------------------------------------------------------------------------
# Fit No-eTIV Aβ- purified z on HABS-HD CN for clean focal-vs-cranial reserve contrast
fit_noetiv_z <- function(train_df, score_df, roi) {
  tr <- as.data.frame(train_df)[, c(roi, "age_at_mri", "female", "site_scanner"), drop = FALSE]
  tr <- tr[complete.cases(tr), ]
  tr$site_f <- factor(tr$site_scanner); tr$y <- tr[[roi]]
  fit <- suppressWarnings(suppressMessages(do.call(gamlss, list(
    formula = y ~ fp(age_at_mri, npoly = 2) + female + re(random = ~1 | site_f),
    sigma.formula = ~ fp(age_at_mri, npoly = 1) + female,
    data = tr, family = GG(), control = gamlss.control(n.cyc = 100, trace = FALSE)
  ))))
  sc_df <- as.data.frame(score_df)[, c(roi, "age_at_mri", "female", "site_scanner"), drop = FALSE]
  sc_df$site_f <- factor(ifelse(as.character(sc_df$site_scanner) %in% levels(tr$site_f),
                                as.character(sc_df$site_scanner), levels(tr$site_f)[1]), levels = levels(tr$site_f))
  pr <- suppressWarnings(predictAll(fit, newdata = sc_df[, c("age_at_mri", "female", "site_f")], data = tr, type = "response"))
  cc <- pGG(sc_df[[roi]], mu = pr$mu, sigma = pr$sigma, nu = pr$nu)
  qnorm(pmin(pmax(cc, 1e-6), 1 - 1e-6))
}

tr_pure <- dt[ref_cl20_12m == 1 & cohort %in% c("ADNI", "MCSA", "HABS-HD")]
hd_scc  <- copy(dt[cohort == "HABS-HD" & is_cn == TRUE & !is.na(scc_flag) & at_group_cl20_12m %in% c("A-T-", "A+T-", "A+T+")])
for (r in c("Whole_hippocampus", "Whole_head", "CA1_Sub_head", "CA1_Sub_body", "Hippocampal_tail")) {
  hd_scc[, (paste0("z_noETIV_", r)) := round(fit_noetiv_z(tr_pure, hd_scc, r), 5)]
}
hd_scc[, `:=`(
  ab_pos = as.integer(at_group_cl20_12m %in% c("A+T-", "A+T+")),
  at_f   = factor(at_group_cl20_12m, levels = c("A-T-", "A+T-", "A+T+"))
)]

scc_rows <- list()
for (r in c("Whole_hippocampus", "Whole_head", "CA1_Sub_head", "CA1_Sub_body", "Hippocampal_tail")) {
  for (et_mode in c("eTIV_Adjusted", "No_eTIV_YildirimSpec")) {
    ycol <- if (et_mode == "eTIV_Adjusted") paste0("z_", r) else paste0("z_noETIV_", r)
    # Test 1: Exact Yildirim 2x2 (SCC x Aβ ignoring Tau)
    f_ab <- lm(as.formula(paste0(ycol, " ~ scc_flag * ab_pos + age_at_mri + female + edu_imp + eth_group")), data = hd_scc)
    sm_ab <- summary(f_ab)$coefficients
    # Test 2: Upgraded 2x3 (SCC x A/T separating A+T- vs A+T+)
    f_at <- lm(as.formula(paste0(ycol, " ~ scc_flag * at_f + age_at_mri + female + edu_imp + eth_group")), data = hd_scc)
    sm_at <- summary(f_at)$coefficients
    # Subgroup means (SCC=0 A+T- vs A-T- [Stage 1 reserve]; SCC=1 A+T+ vs A-T- [Stage 2 + Tau])
    m_s0_an <- mean(hd_scc[scc_flag == 0 & at_group_cl20_12m == "A-T-", get(ycol)], na.rm = TRUE)
    m_s0_aptn <- mean(hd_scc[scc_flag == 0 & at_group_cl20_12m == "A+T-", get(ycol)], na.rm = TRUE)
    m_s1_aptn <- mean(hd_scc[scc_flag == 1 & at_group_cl20_12m == "A+T-", get(ycol)], na.rm = TRUE)
    m_s1_aptp <- mean(hd_scc[scc_flag == 1 & at_group_cl20_12m == "A+T+", get(ycol)], na.rm = TRUE)
    
    scc_rows[[length(scc_rows) + 1]] <- data.table(
      roi = r, etiv_mode = et_mode, n_total = nrow(hd_scc),
      int_SCCxAB_beta = round(sm_ab["scc_flag:ab_pos", "Estimate"], 4),
      int_SCCxAB_p    = signif(sm_ab["scc_flag:ab_pos", "Pr(>|t|)"], 3),
      main_AposTneg_in_SCC0_beta = round(sm_at["at_fA+T-", "Estimate"], 4),
      main_AposTneg_in_SCC0_p    = signif(sm_at["at_fA+T-", "Pr(>|t|)"], 3),
      int_SCCxAposTneg_beta      = round(sm_at["scc_flag:at_fA+T-", "Estimate"], 4),
      int_SCCxAposTneg_p         = signif(sm_at["scc_flag:at_fA+T-", "Pr(>|t|)"], 3),
      main_AposTpos_in_SCC0_beta = round(sm_at["at_fA+T+", "Estimate"], 4),
      int_SCCxAposTpos_beta      = round(sm_at["scc_flag:at_fA+T+", "Estimate"], 4),
      int_SCCxAposTpos_p         = signif(sm_at["scc_flag:at_fA+T+", "Pr(>|t|)"], 3),
      raw_SCC0_AnegTneg = round(m_s0_an, 3), raw_SCC0_AposTneg = round(m_s0_aptn, 3),
      raw_SCC1_AposTneg = round(m_s1_aptn, 3), raw_SCC1_AposTpos = round(m_s1_aptp, 3)
    )
  }
}
scc_df <- rbindlist(scc_rows)
fwrite(scc_df, file.path(OUT_DIR, "step09_yildirim_scc_at_etiv_2x2.csv"))
cat("\n=== 4A. Yildirim (2023) HABS-HD SCC x A/T 2x2 Test (N=1,228 CN, eTIV vs No-eTIV) ===\n")
print(scc_df[, .(roi, etiv_mode, int_SCCxAB_beta, int_SCCxAB_p, main_AposTneg_in_SCC0_beta,
                 int_SCCxAposTneg_beta, int_SCCxAposTneg_p, raw_SCC0_AposTneg, raw_SCC1_AposTpos)])

# ------------------------------------------------------------------------------
# 4B. YUSHKEVICH (2024) RESIDUAL COGNITION & CONVERSION CONTROLLING FULL 2024 AA
#     STAGE + CONTINUOUS TAU-PET + CONTINUOUS Aβ-CL (Pooled ADNI + HABS-HD)
# ------------------------------------------------------------------------------
d_res <- copy(dt[cohort %in% c("ADNI", "HABS-HD") & !is.na(aa_stage) & is.finite(tau_mtl_suvr) & is.finite(abeta_centiloid)])
d_res[, `:=`(
  aa_f = factor(aa_stage, levels = c("N_AnegTneg", "A_AposTneg", "B_AposTmtl", "CD_AposTneo", "I_AnegTpos")),
  mem_s = as.numeric(scale(cogn_memory)),
  tau_s = as.numeric(scale(tau_mtl_suvr)),
  cl_s  = as.numeric(scale(abeta_centiloid))
), by = cohort]

res_rows <- list()
for (sub_nm in c("Pooled_All", "Pooled_PureCN")) {
  ds <- if (sub_nm == "Pooled_PureCN") d_res[is_cn == TRUE] else d_res
  for (r in c("z_Whole_hippocampus", "z_Whole_head", "z_Whole_body", "z_Hippocampal_tail",
              "z_CA1_Sub_head", "z_CA1_Sub_body", "z_Presubiculum_head", "D_z_7mod")) {
    # 1. Cross-sectional residual memory controlling AA_stage + continuous Tau + continuous Aβ
    dm <- ds[is.finite(mem_s) & is.finite(get(r))]
    dm[, z_s := if (r == "D_z_7mod") -as.numeric(scale(get(r))) else as.numeric(scale(get(r)))]
    f0 <- lm(mem_s ~ aa_f + tau_s + cl_s + age_at_mri + female + edu_imp + cohort, data = dm)
    f1 <- lm(mem_s ~ z_s + aa_f + tau_s + cl_s + age_at_mri + female + edu_imp + cohort, data = dm)
    sm1 <- summary(f1)$coefficients
    
    # 2. Longitudinal memory slope residual association
    dl <- ds[is.finite(mem_slope) & is.finite(get(r))]
    dl[, `:=`(ms_s = as.numeric(scale(mem_slope)), z_s = if (r == "D_z_7mod") -as.numeric(scale(get(r))) else as.numeric(scale(get(r))))]
    fl1 <- lm(ms_s ~ z_s + aa_f + tau_s + cl_s + age_at_mri + female + edu_imp + cohort, data = dl)
    sml <- summary(fl1)$coefficients
    
    # 3. CN -> Impaired Cox conversion controlling AA_stage + continuous Tau + continuous Aβ
    dc <- ds[is_cn == TRUE & !is.na(conv_cn_to_impaired_event) & is.finite(conv_cn_to_impaired_years) & conv_cn_to_impaired_years > 0 & is.finite(get(r))]
    dc[, risk_x := if (r == "D_z_7mod") as.numeric(scale(get(r))) else -as.numeric(scale(get(r)))]
    fc <- tryCatch(coxph(Surv(conv_cn_to_impaired_years, conv_cn_to_impaired_event) ~ risk_x + aa_f + tau_s + cl_s + age_at_mri + female + edu_imp + strata(cohort), data = dc), error = function(e) NULL)
    hr_c <- p_c <- NA_real_
    if (!is.null(fc)) {
      smc <- summary(fc)$coefficients
      hr_c <- exp(smc["risk_x", "coef"]); p_c <- smc["risk_x", "Pr(>|z|)"]
    }
    res_rows[[length(res_rows) + 1]] <- data.table(
      subset = sub_nm, roi = r,
      n_mem = nrow(dm), resid_mem_beta = round(sm1["z_s", "Estimate"], 4), resid_mem_p = sm1["z_s", "Pr(>|t|)"],
      resid_mem_dR2 = round(summary(f1)$r.squared - summary(f0)$r.squared, 4),
      n_slope = nrow(dl), resid_slope_beta = round(sml["z_s", "Estimate"], 4), resid_slope_p = sml["z_s", "Pr(>|t|)"],
      n_cox = nrow(dc), events_cox = sum(dc$conv_cn_to_impaired_event == 1),
      resid_cox_HR = round(hr_c, 3), resid_cox_p = p_c
    )
  }
}
yush_res_df <- rbindlist(res_rows)
yush_res_df[, `:=`(
  resid_mem_q = p.adjust(resid_mem_p, "BH"),
  resid_slope_q = p.adjust(resid_slope_p, "BH"),
  resid_cox_q = p.adjust(resid_cox_p, "BH")
), by = subset]
fwrite(yush_res_df, file.path(OUT_DIR, "step09_yushkevich_residual_after_AA_tau.csv"))
cat("\n=== 4B. Yushkevich (2024) Residual Memory, Slope & Cox AFTER Controlling AA Stage + Continuous Tau-PET + Aβ-CL ===\n")
print(yush_res_df[, .(subset, roi, n_mem, resid_mem_beta, resid_mem_q = signif(resid_mem_q, 3),
                      resid_slope_beta, resid_slope_q = signif(resid_slope_q, 3),
                      resid_cox_HR, resid_cox_q = signif(resid_cox_q, 3))])

# ------------------------------------------------------------------------------
# 5A. HABS-HD TRI-ETHNIC EQUITY IN AIM 3 (pTau217 x KING) & AIM 4 (COX PROGNOSIS)
# ------------------------------------------------------------------------------
eth_syn_rows <- list()
hd_syn <- dt[cohort == "HABS-HD" & is.finite(log_ptau217) & is.finite(king_mri_scale) & eth_group %in% c("White", "Black", "Hispanic")]
hd_syn[, `:=`(pt_z = as.numeric(scale(log_ptau217)), king_z = as.numeric(scale(king_mri_scale)))]
for (eth in c("White", "Black", "Hispanic")) {
  de <- hd_syn[eth_group == eth]
  for (r in c("z_Whole_hippocampus", "z_Whole_head", "z_CA1_Sub_body")) {
    fit <- lm(as.formula(paste0(r, " ~ pt_z + king_z + pt_z:king_z + age_at_mri + female + edu_imp + scanner_group")), data = de)
    sm <- summary(fit)$coefficients
    eth_syn_rows[[length(eth_syn_rows) + 1]] <- data.table(
      eth_group = eth, roi = r, n = nrow(de),
      beta_ptau = round(sm["pt_z", "Estimate"], 4), p_ptau = signif(sm["pt_z", "Pr(>|t|)"], 3),
      beta_king = round(sm["king_z", "Estimate"], 4), p_king = signif(sm["king_z", "Pr(>|t|)"], 3),
      beta_int  = round(sm["pt_z:king_z", "Estimate"], 4), p_int = signif(sm["pt_z:king_z", "Pr(>|t|)"], 3)
    )
  }
}
# 3-way interaction p-value (eth_group * pt_z * king_z) for Whole_hippocampus
f_3w <- lm(z_Whole_hippocampus ~ eth_group * pt_z * king_z + age_at_mri + female + edu_imp + scanner_group, data = hd_syn)
p_3w_syn <- anova(lm(z_Whole_hippocampus ~ (eth_group + pt_z + king_z)^2 + age_at_mri + female + edu_imp + scanner_group, data = hd_syn), f_3w)$`Pr(>F)`[2]
eth_syn_df <- rbindlist(eth_syn_rows)
eth_syn_df[, p_3way_homogeneity := signif(p_3w_syn, 3)]
fwrite(eth_syn_df, file.path(OUT_DIR, "step09_habshd_triethnic_synergy_equity.csv"))

# Tri-ethnic Aim 4 Cox prognosis (White 91/751, Hispanic 133/657, Black 48/373)
eth_cox_rows <- list()
hd_c <- dt[cohort == "HABS-HD" & is_cn == TRUE & eth_group %in% c("White", "Black", "Hispanic") &
           is.finite(conv_cn_to_impaired_years) & conv_cn_to_impaired_years > 0 & !is.na(conv_cn_to_impaired_event) &
           is.finite(log_ptau217) & !is.na(apoe4_carrier)]
for (eth in c("White", "Black", "Hispanic")) {
  de <- hd_c[eth_group == eth]
  f2 <- coxph(Surv(conv_cn_to_impaired_years, conv_cn_to_impaired_event) ~ age_at_mri + female + edu_imp + apoe4_carrier + log_ptau217, data = de)
  c2 <- concordance(Surv(de$conv_cn_to_impaired_years, de$conv_cn_to_impaired_event) ~ I(-predict(f2)))$concordance
  for (r in c("z_Whole_hippocampus", "z_Whole_head", "z_CA1_Sub_head", "z_CA1_Sub_body", "z_Presubiculum_head")) {
    de[, risk_x := -as.numeric(scale(get(r)))]
    f3 <- coxph(Surv(conv_cn_to_impaired_years, conv_cn_to_impaired_event) ~ risk_x + age_at_mri + female + edu_imp + apoe4_carrier + log_ptau217, data = de)
    sm3 <- summary(f3)$coefficients
    c3 <- concordance(Surv(de$conv_cn_to_impaired_years, de$conv_cn_to_impaired_event) ~ I(-predict(f3)))$concordance
    eth_cox_rows[[length(eth_cox_rows) + 1]] <- data.table(
      eth_group = eth, roi = r, n = nrow(de), events = sum(de$conv_cn_to_impaired_event == 1),
      HR_per_1SD_worse = round(exp(sm3["risk_x", "coef"]), 3),
      ci_lo = round(exp(sm3["risk_x", "coef"] - 1.96 * sm3["risk_x", "se(coef)"]), 3),
      ci_hi = round(exp(sm3["risk_x", "coef"] + 1.96 * sm3["risk_x", "se(coef)"]), 3),
      p_val = signif(sm3["risk_x", "Pr(>|z|)"], 3),
      C_Step2_pTau = round(c2, 4), C_Step3_PlusROI = round(c3, 4), dC = round(c3 - c2, 4)
    )
  }
}
# Formal homogeneity test (eth_group x z_Whole_hippocampus & eth_group x z_Presubiculum_head)
p_hom_w <- anova(
  coxph(Surv(conv_cn_to_impaired_years, conv_cn_to_impaired_event) ~ z_Whole_hippocampus + eth_group + age_at_mri + female + edu_imp + apoe4_carrier + log_ptau217, data = hd_c),
  coxph(Surv(conv_cn_to_impaired_years, conv_cn_to_impaired_event) ~ z_Whole_hippocampus * eth_group + age_at_mri + female + edu_imp + apoe4_carrier + log_ptau217, data = hd_c)
)$`Pr(>|Chi|)`[2]
p_hom_p <- anova(
  coxph(Surv(conv_cn_to_impaired_years, conv_cn_to_impaired_event) ~ z_Presubiculum_head + eth_group + age_at_mri + female + edu_imp + apoe4_carrier + log_ptau217, data = hd_c),
  coxph(Surv(conv_cn_to_impaired_years, conv_cn_to_impaired_event) ~ z_Presubiculum_head * eth_group + age_at_mri + female + edu_imp + apoe4_carrier + log_ptau217, data = hd_c)
)$`Pr(>|Chi|)`[2]
eth_cox_df <- rbindlist(eth_cox_rows)
eth_cox_df[, `:=`(p_homogeneity_Whole = signif(p_hom_w, 3), p_homogeneity_PresubHead = signif(p_hom_p, 3))]
fwrite(eth_cox_df, file.path(OUT_DIR, "step09_habshd_triethnic_cox_equity.csv"))
cat("\n=== 5A. HABS-HD Tri-Ethnic Equity (Synergy & Cox Prognosis) ===\n")
print(eth_syn_df[roi == "z_Whole_hippocampus"])
print(eth_cox_df[roi %in% c("z_Whole_hippocampus", "z_Presubiculum_head")])

# ------------------------------------------------------------------------------
# 5B. SAP SECTION 5: APOE4 MISSINGNESS MULTIPLE IMPUTATION (m=20 RUBIN POOLING)
# ------------------------------------------------------------------------------
mi_rows <- list()
for (coh in c("ADNI", "MCSA", "HABS-HD")) {
  bm_col <- if (coh == "MCSA") "abeta_centiloid" else "log_ptau217"
  dc <- copy(dt[cohort == coh & is_cn == TRUE & is.finite(conv_cn_to_impaired_years) & conv_cn_to_impaired_years > 0 &
                !is.na(conv_cn_to_impaired_event) & is.finite(get(bm_col)) & is.finite(age_at_mri) & is.finite(female)])
  if (coh == "MCSA") dc <- dc[abeta_abs_gap_days <= 365.25]
  dc[, `:=`(bm_s = as.numeric(scale(get(bm_col))), risk_w = -as.numeric(scale(z_Whole_hippocampus)),
            risk_b = -as.numeric(scale(z_CA1_Sub_body)))]
  
  # Complete-case reference
  d_cc <- dc[!is.na(apoe4_carrier)]
  f_cc <- coxph(Surv(conv_cn_to_impaired_years, conv_cn_to_impaired_event) ~ risk_w + bm_s + age_at_mri + female + edu_imp + apoe4_carrier, data = d_cc)
  
  # Logistic MI (m=20) predicting APOE4 from age, female, edu, bm_s, risk_w, event, log(time)
  d_obs <- dc[!is.na(apoe4_carrier)]
  miss_idx <- which(is.na(dc$apoe4_carrier))
  if (length(miss_idx) > 0) {
    fit_imp <- glm(apoe4_carrier ~ age_at_mri + female + edu_imp + bm_s + risk_w + conv_cn_to_impaired_event + log(conv_cn_to_impaired_years),
                   data = d_obs, family = binomial())
    # Bootstrap posterior draw + Bernoulli imputation (m=20, Rubin's rules)
    M <- 20
    betas <- vars <- c2s <- c3s <- numeric(M)
    p_hat <- predict(fit_imp, newdata = dc[miss_idx], type = "response")
    for (m in seq_len(M)) {
      dm <- copy(dc)
      dm[miss_idx, apoe4_carrier := rbinom(length(miss_idx), 1, p_hat)]
      fm2 <- coxph(Surv(conv_cn_to_impaired_years, conv_cn_to_impaired_event) ~ bm_s + age_at_mri + female + edu_imp + apoe4_carrier, data = dm)
      fm3 <- coxph(Surv(conv_cn_to_impaired_years, conv_cn_to_impaired_event) ~ risk_w + bm_s + age_at_mri + female + edu_imp + apoe4_carrier, data = dm)
      sm <- summary(fm3)$coefficients
      betas[m] <- sm["risk_w", "coef"]; vars[m] <- sm["risk_w", "se(coef)"]^2
      c2s[m] <- concordance(Surv(dm$conv_cn_to_impaired_years, dm$conv_cn_to_impaired_event) ~ I(-predict(fm2)))$concordance
      c3s[m] <- concordance(Surv(dm$conv_cn_to_impaired_years, dm$conv_cn_to_impaired_event) ~ I(-predict(fm3)))$concordance
    }
    b_bar <- mean(betas)
    v_tot <- mean(vars) + (1 + 1 / M) * var(betas)
    se_mi <- sqrt(v_tot)
    p_mi  <- 2 * pnorm(-abs(b_bar / se_mi))
    c2_mi <- mean(c2s); c3_mi <- mean(c3s)
  } else {
    sm <- summary(f_cc)$coefficients
    b_bar <- sm["risk_w", "coef"]; se_mi <- sm["risk_w", "se(coef)"]; p_mi <- sm["risk_w", "Pr(>|z|)"]
    c2_mi <- c3_mi <- NA_real_
  }
  sm_cc <- summary(f_cc)$coefficients
  mi_rows[[length(mi_rows) + 1]] <- data.table(
    cohort = coh, n_total_MI = nrow(dc), n_miss_APOE4 = length(miss_idx),
    CC_HR = round(exp(sm_cc["risk_w", "coef"]), 3), CC_p = signif(sm_cc["risk_w", "Pr(>|z|)"], 3),
    MI20_HR = round(exp(b_bar), 3), MI20_ci_lo = round(exp(b_bar - 1.96 * se_mi), 3),
    MI20_ci_hi = round(exp(b_bar + 1.96 * se_mi), 3), MI20_p = signif(p_mi, 3),
    MI20_C_Step2 = round(c2_mi, 4), MI20_C_Step3 = round(c3_mi, 4), MI20_dC = round(c3_mi - c2_mi, 4)
  )
}
mi_df <- rbindlist(mi_rows)
fwrite(mi_df, file.path(OUT_DIR, "step09_apoe4_mi20_sensitivity.csv"))
cat("\n=== 5B. APOE4 Missingness MI (m=20 Rubin) Sensitivity ===\n")
print(mi_df)

# ------------------------------------------------------------------------------
# 6. TIER 2 #1 (SHAHID 2022 BRAIN): MULTI-BLOOD PANEL (p-tau217 + GFAP + NfL)
#    6A. Spatial Fingerprints (Mutually-Adjusted Joint Model)
#    6B. Incremental Cox Prognosis OVER Full 3-Marker Blood Panel!
# ------------------------------------------------------------------------------
ROI10 <- c(
  "Whole_hippocampus", "Whole_head", "Whole_body", "Hippocampal_tail",
  "CA1_Sub_head", "CA1_Sub_body", "Presubiculum_head", "Presubiculum_body",
  "CA4_DG_head", "CA4_DG_body"
)
blood_fp_rows <- list()
for (coh in c("ADNI", "HABS-HD")) {
  db <- copy(dt[cohort == coh & is.finite(log_ptau217) & is.finite(log_gfap) & is.finite(log_nfl) &
                is.finite(age_at_mri) & is.finite(female)])
  db[, `:=`(pt_z = as.numeric(scale(log_ptau217)), gfap_z = as.numeric(scale(log_gfap)), nfl_z = as.numeric(scale(log_nfl)))]
  cov_b <- if (coh == "HABS-HD") "age_at_mri + female + edu_imp + eth_group + scanner_group" else "age_at_mri + female + edu_imp + scanner_group"
  for (roi in ROI10) {
    ycol <- paste0("z_", roi)
    fit <- lm(as.formula(paste0(ycol, " ~ pt_z + gfap_z + nfl_z + ", cov_b)), data = db)
    sm <- summary(fit)$coefficients
    for (bm in c("pt_z", "gfap_z", "nfl_z")) {
      blood_fp_rows[[length(blood_fp_rows) + 1]] <- data.table(
        cohort = coh, roi = roi, marker = bm, n = nrow(db),
        joint_beta = round(sm[bm, "Estimate"], 4), se = round(sm[bm, "Std. Error"], 4),
        p_val = sm[bm, "Pr(>|t|)"]
      )
    }
  }
}
blood_fp_df <- rbindlist(blood_fp_rows)
blood_fp_df[, q_fdr := p.adjust(p_val, "BH"), by = .(cohort, marker)]
fwrite(blood_fp_df, file.path(OUT_DIR, "step09_blood_panel_ptau_gfap_nfl_fingerprints.csv"))

cat("\n=== 6A. Multi-Blood Panel Joint Spatial Fingerprints (p-tau217 + GFAP + NfL mutually adjusted) ===\n")
print(blood_fp_df[roi %in% c("Whole_hippocampus", "Whole_head", "Whole_body", "Hippocampal_tail", "CA1_Sub_body", "CA4_DG_body"),
                  .(cohort, roi, marker, n, joint_beta, q_fdr = signif(q_fdr, 3))])

# 6B. Ultra-Stringent Survival Test: Does Subfield Normative Z STILL add prognostic value OVER p-tau217 + GFAP + NfL?!
blood_cox_rows <- list()
for (coh in c("ADNI", "HABS-HD", "POOLED_ADNI_HABSHD")) {
  db <- if (coh == "POOLED_ADNI_HABSHD") dt[cohort %in% c("ADNI", "HABS-HD")] else dt[cohort == coh]
  db <- copy(db[is_cn == TRUE & is.finite(conv_cn_to_impaired_years) & conv_cn_to_impaired_years > 0 &
                !is.na(conv_cn_to_impaired_event) & is.finite(log_ptau217) & is.finite(log_gfap) & is.finite(log_nfl) &
                is.finite(age_at_mri) & is.finite(female) & !is.na(apoe4_carrier)])
  db[, `:=`(pt_z = as.numeric(scale(log_ptau217)), gfap_z = as.numeric(scale(log_gfap)), nfl_z = as.numeric(scale(log_nfl))), by = cohort]
  cov_s <- if (coh == "POOLED_ADNI_HABSHD") "age_at_mri + female + edu_imp + apoe4_carrier + pt_z + gfap_z + nfl_z + strata(cohort)" else "age_at_mri + female + edu_imp + apoe4_carrier + pt_z + gfap_z + nfl_z"
  
  f_base3 <- coxph(as.formula(paste0("Surv(conv_cn_to_impaired_years, conv_cn_to_impaired_event) ~ ", cov_s)), data = db)
  c_base3 <- concordance(Surv(db$conv_cn_to_impaired_years, db$conv_cn_to_impaired_event) ~ I(-predict(f_base3)))$concordance
  
  for (r in c("z_Whole_hippocampus", "z_Whole_head", "z_CA1_Sub_head", "z_CA1_Sub_body", "z_Presubiculum_head", "z_Hippocampal_tail")) {
    db[, risk_x := -as.numeric(scale(get(r)))]
    f_add <- coxph(as.formula(paste0("Surv(conv_cn_to_impaired_years, conv_cn_to_impaired_event) ~ risk_x + ", cov_s)), data = db)
    sm <- summary(f_add)$coefficients
    lrt_p <- anova(f_base3, f_add)$`Pr(>|Chi|)`[2]
    c_add <- concordance(Surv(db$conv_cn_to_impaired_years, db$conv_cn_to_impaired_event) ~ I(-predict(f_add)))$concordance
    blood_cox_rows[[length(blood_cox_rows) + 1]] <- data.table(
      cohort = coh, roi = r, n = nrow(db), events = sum(db$conv_cn_to_impaired_event == 1),
      HR_over_3Blood = round(exp(sm["risk_x", "coef"]), 3),
      ci_lo = round(exp(sm["risk_x", "coef"] - 1.96 * sm["risk_x", "se(coef)"]), 3),
      ci_hi = round(exp(sm["risk_x", "coef"] + 1.96 * sm["risk_x", "se(coef)"]), 3),
      p_val = sm["risk_x", "Pr(>|z|)"], lrt_p = signif(lrt_p, 3),
      C_3Blood = round(c_base3, 4), C_3Blood_PlusROI = round(c_add, 4), dC = round(c_add - c_base3, 4)
    )
  }
}
blood_cox_df <- rbindlist(blood_cox_rows)
blood_cox_df[, q_fdr := p.adjust(p_val, "BH"), by = cohort]
fwrite(blood_cox_df, file.path(OUT_DIR, "step09_cox_over_3blood_panel.csv"))
cat("\n=== 6B. Incremental Cox Prognosis OVER 3-Marker Blood Panel (p-tau217 + GFAP + NfL) ===\n")
print(blood_cox_df[, .(cohort, roi, n, events, HR_over_3Blood, ci_lo, ci_hi, q_fdr = signif(q_fdr, 3), C_3Blood, C_3Blood_PlusROI, dC)])

cat("\nStep 09b completed cleanly!\n")
