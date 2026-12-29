#!/usr/bin/env Rscript
# ==============================================================================
# Step 05b: Aim 1 Sensitivities (S1–S5, S7) & HABS-HD High-Res T2 ASHS (HHR)
#           Cross-Modality Normative Modeling Validation (SAP v1.0 Frozen)
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(splines)
  library(gamlss)
  library(gamlss.dist)
  library(lme4)
  library(mgcv)
})

set.seed(20261225)

BASE_DIR <- Sys.getenv("HIPPDUALAXIS_ANALYSIS_DIR", unset = ".")
DATA_DIR <- file.path(BASE_DIR, "data_harmonized")
OUT_DIR  <- file.path(BASE_DIR, "results_aim1")

bl     <- fread(file.path(DATA_DIR, "harmonized_baseline_subject.csv"))
scans_z <- fread(file.path(OUT_DIR, "harmonized_normative_scores_scanlevel.csv"))
bl_z   <- scans_z[is_baseline_mri == 1]
fam_df <- fread(file.path(OUT_DIR, "aim1_gamlss_family_bic.csv"))
prod   <- readRDS(file.path(OUT_DIR, "aim1_gamlss_production_models.rds"))

etiv_mean <- prod$etiv_mean
etiv_sd   <- prod$etiv_sd
AGE_KNOTS <- c(55, 70, 80)
AGE_BOUND <- c(30, 96)

prep_df <- function(df) {
  df$age_c <- df$age_at_mri
  df$female <- as.numeric(df$female)
  df$eTIV_z <- (df$eTIV_mm3 - etiv_mean) / etiv_sd
  df$scanner_group <- as.factor(df$scanner_group)
  B <- ns(pmin(pmax(df$age_c, AGE_BOUND[1]), AGE_BOUND[2]),
          knots = AGE_KNOTS, Boundary.knots = AGE_BOUND)
  for (j in seq_len(ncol(B))) df[[paste0("age_b", j)]] <- as.numeric(B[, j])
  df$age_lin <- (df$age_c - 65) / 10
  df
}
bl <- prep_df(bl)

# Merge primary z & centiles onto baseline table
bl <- merge(bl, bl_z[, c("cohort", "participant_id", "visit",
                         grep("^(z_|centile_|dZ_|D_z|CMD_)", names(bl_z), value = TRUE)), with = FALSE],
            by = c("cohort", "participant_id", "visit"), all.x = TRUE)

ROIS_CORE <- c(
  "Whole_hippocampus", "Whole_head", "Whole_body", "Hippocampal_tail",
  "CA1_Sub_head", "CA1_Sub_body",
  "Presubiculum_head", "Presubiculum_body",
  "CA4_DG_head", "CA4_DG_body",
  "CA1_Sub_total", "CA23DG_body", "CA3_CA4_total"
)

get_dist_fns <- function(fam_name) {
  switch(fam_name,
    "GG"    = list(fam = GG(),    p = pGG,    d = dGG,    npar = 3),
    "SHASH" = list(fam = SHASH(), p = pSHASH, d = dSHASH, npar = 4),
    "BCT"   = list(fam = BCT(),   p = pBCT,   d = dBCT,   npar = 4),
    "NO"    = list(fam = NO(),    p = pNO,    d = dNO,    npar = 2),
    stop("Unknown family")
  )
}

eval_cdf <- function(y, mu, sigma, nu, tau, fam_name) {
  di <- get_dist_fns(fam_name)
  if (di$npar == 2) di$p(y, mu = mu, sigma = sigma)
  else if (di$npar == 3) di$p(y, mu = mu, sigma = sigma, nu = nu)
  else di$p(y, mu = mu, sigma = sigma, nu = nu, tau = tau)
}

fit_and_score_gamlss <- function(train_df, score_df, roi, fam_name, use_re = TRUE, use_etiv = TRUE, extra_covs = NULL, group_col = "scanner_group") {
  req_cols <- unique(c(roi, "age_b1", "age_b2", "age_b3", "age_b4", "age_lin", "female", "eTIV_z", extra_covs, group_col))
  tr <- as.data.frame(train_df)[, req_cols, drop = FALSE]
  names(tr)[1] <- "y"
  tr <- tr[complete.cases(tr), ]
  tr[[group_col]] <- droplevels(as.factor(tr[[group_col]]))
  di <- get_dist_fns(fam_name)

  rhs_terms <- c("age_b1", "age_b2", "age_b3", "age_b4", "female")
  if (use_etiv) rhs_terms <- c(rhs_terms, "eTIV_z")
  if (!is.null(extra_covs)) rhs_terms <- c(rhs_terms, extra_covs)
  rhs_mu <- paste(rhs_terms, collapse = " + ")
  if (use_re && nlevels(tr[[group_col]]) >= 2) {
    f_mu <- as.formula(paste0("y ~ ", rhs_mu, " + re(random = ~1 | ", group_col, ")"))
  } else {
    f_mu <- as.formula(paste0("y ~ ", rhs_mu))
  }
  ctrl <- gamlss.control(n.cyc = 60, trace = FALSE)
  try_f <- function(fn_t) {
    di_t <- get_dist_fns(fn_t)
    args_g <- list(
      formula = f_mu, sigma.formula = ~ age_lin + female, nu.formula = ~ 1,
      family = di_t$fam, data = tr, control = ctrl
    )
    tryCatch(suppressWarnings(do.call(gamlss, args_g)), error = function(e) NULL)
  }
  fit <- try_f(fam_name)
  if (is.null(fit)) {
    for (fb in setdiff(c("GG", "BCT", "SHASH", "NO"), fam_name)) {
      fit <- try_f(fb)
      if (!is.null(fit)) { fam_name <- fb; di <- get_dist_fns(fb); break }
    }
  }
  if (is.null(fit)) return(list(z = rep(NA_real_, nrow(score_df)), centile = rep(NA_real_, nrow(score_df))))

  beta_mu <- coef(fit, what = "mu")
  beta_mu <- beta_mu[!grepl("^re\\(", names(beta_mu))]
  beta_mu[is.na(beta_mu)] <- 0
  re_map <- numeric(0); re_shift <- 0
  if (use_re && nlevels(tr[[group_col]]) >= 2) {
    smo <- tryCatch(getSmo(fit, what = "mu"), error = function(e) NULL)
    if (!is.null(smo) && !is.null(smo$coefficients$random[[group_col]])) {
      rm_mat <- smo$coefficients$random[[group_col]]
      re_map <- as.numeric(rm_mat[, 1]); names(re_map) <- rownames(rm_mat)
      if (!is.null(smo$coefficients$fixed) && "(Intercept)" %in% names(smo$coefficients$fixed)) {
        re_shift <- as.numeric(smo$coefficients$fixed["(Intercept)"])
      }
    }
  }
  beta_mu["(Intercept)"] <- beta_mu["(Intercept)"] + re_shift
  beta_sg <- coef(fit, what = "sigma"); beta_sg[is.na(beta_sg)] <- 0
  nu_val  <- if (di$npar >= 3) make.link(fit$nu.link)$linkinv(as.numeric(coef(fit, what = "nu")[1])) else NA_real_
  tau_val <- if (di$npar >= 4) make.link(fit$tau.link)$linkinv(as.numeric(coef(fit, what = "tau")[1])) else NA_real_

  sc <- as.data.frame(score_df)
  ok <- complete.cases(sc[, req_cols, drop = FALSE])
  z_out <- rep(NA_real_, nrow(sc)); c_out <- rep(NA_real_, nrow(sc))
  if (any(ok)) {
    sub <- sc[ok, , drop = FALSE]
    X_mu <- model.matrix(as.formula(paste0("~ ", rhs_mu)), data = sub)
    eta_mu <- as.numeric(X_mu %*% beta_mu[colnames(X_mu)])
    if (length(re_map) > 0) {
      add_re <- re_map[as.character(sub[[group_col]])]
      add_re[is.na(add_re)] <- 0
      eta_mu <- eta_mu + add_re
    }
    X_sg <- model.matrix(~ age_lin + female, data = sub)
    mu_p <- make.link(fit$mu.link)$linkinv(eta_mu)
    sg_p <- make.link(fit$sigma.link)$linkinv(as.numeric(X_sg %*% beta_sg[colnames(X_sg)]))
    pv <- eval_cdf(sub[[roi]], mu_p, sg_p, nu_val, tau_val, fam_name)
    pc <- pmin(pmax(pv, 1e-6), 1 - 1e-6)
    z_out[ok] <- pmin(pmax(qnorm(pc), -5), 5)
    c_out[ok] <- pv * 100
  }
  list(z = z_out, centile = c_out)
}

# Empirical-Bayes ComBat-GAM harmonization (preserving nonlinear age + sex + eTIV)
combat_gam_harmonize <- function(df, ref_mask, roi, batch_col = "scanner_group") {
  y <- as.numeric(df[[roi]])
  out <- rep(NA_real_, length(y))
  ok <- is.finite(y) & is.finite(df$age_c) & is.finite(df$female) & is.finite(df$eTIV_z) & !is.na(df[[batch_col]])
  ref_ok <- ok & ref_mask
  # Fit nonlinear GAM strictly on Aβ− CN reference
  dat_ref <- data.frame(y = y[ref_ok], age_c = df$age_c[ref_ok], female = df$female[ref_ok], eTIV_z = df$eTIV_z[ref_ok])
  dat_ok  <- data.frame(age_c = df$age_c[ok], female = df$female[ok], eTIV_z = df$eTIV_z[ok])
  gfit <- gam(y ~ s(age_c, k = 6) + female + eTIV_z, data = dat_ref)
  pred_all <- as.numeric(predict(gfit, newdata = dat_ok))
  resid_all <- y[ok] - pred_all

  # Estimate batch location (gamma_hat) & scale (delta_hat^2) on reference scans only
  b_all <- as.character(df[[batch_col]][ok])
  is_ref_in_ok <- ref_mask[ok]
  sig_pool <- sd(resid_all[is_ref_in_ok], na.rm = TRUE)
  s_res <- resid_all / sig_pool

  batches <- unique(b_all[is_ref_in_ok])
  g_hat <- d2_hat <- n_b <- numeric(length(batches))
  names(g_hat) <- names(d2_hat) <- names(n_b) <- batches
  for (b in batches) {
    idx <- which(b_all == b & is_ref_in_ok)
    n_b[b] <- length(idx)
    g_hat[b]  <- mean(s_res[idx])
    d2_hat[b] <- if (length(idx) >= 5) var(s_res[idx]) else 1.0
  }
  # Empirical-Bayes shrinkage toward grand prior (0, 1)
  tau2_prior <- max(var(g_hat[n_b >= 10], na.rm = TRUE), 1e-4)
  g_star <- (n_b * tau2_prior * g_hat) / (n_b * tau2_prior + d2_hat)
  # Shrink variance gently toward 1 (empirical Bayes inverse-gamma style weight)
  d_star <- sqrt((n_b * d2_hat + 5 * 1.0) / (n_b + 5))
  d_star <- pmin(pmax(d_star, 0.5), 2.0)

  s_harm <- s_res
  for (b in unique(b_all)) {
    idx <- which(b_all == b)
    if (b %in% names(g_star) && n_b[b] >= 10) {
      s_harm[idx] <- (s_res[idx] - g_star[b]) / d_star[b]
    }
  }
  out[ok] <- pred_all + s_harm * sig_pool
  out
}

# Hierarchical Bayesian / Empirical-Bayes Location-Scale Regression (HBR sensitivity)
fit_and_score_hbr <- function(train_df, score_df, roi) {
  tr <- as.data.frame(train_df)[, c(roi, "age_b1", "age_b2", "age_b3", "age_b4", "age_lin", "female", "eTIV_z", "scanner_group"), drop = FALSE]
  names(tr)[1] <- "y"
  tr <- tr[complete.cases(tr), ]
  tr$scanner_group <- droplevels(as.factor(tr$scanner_group))

  # Hierarchical mixed model with random site intercept (Bayesian MAP / REML shrinkage)
  m <- lmer(y ~ age_b1 + age_b2 + age_b3 + age_b4 + female + eTIV_z + (1 | scanner_group), data = tr, REML = TRUE)
  res_tr <- residuals(m)
  # Heteroscedastic variance model (age + sex + site-specific empirical-Bayes scale shrinkage)
  vmod <- lm(log(res_tr^2 + 1e-6) ~ age_lin + female, data = tr)
  sd_base_tr <- sqrt(exp(fitted(vmod)))
  z_raw_tr <- res_tr / sd_base_tr
  # Calibrate global scale & per-site scale shrinkage
  global_k <- sd(z_raw_tr)
  site_k <- tapply(z_raw_tr / global_k, tr$scanner_group, function(v) {
    n <- length(v)
    sqrt((n * var(v) + 5 * 1.0) / (n + 5))
  })
  site_k <- pmin(pmax(site_k, 0.5), 2.0)

  sc <- as.data.frame(score_df)
  ok <- complete.cases(sc[, c(roi, "age_b1", "age_b2", "age_b3", "age_b4", "age_lin", "female", "eTIV_z", "scanner_group"), drop = FALSE])
  z_out <- rep(NA_real_, nrow(sc)); c_out <- rep(NA_real_, nrow(sc))
  if (any(ok)) {
    sub <- sc[ok, , drop = FALSE]
    mu_p <- as.numeric(predict(m, newdata = sub, allow.new.levels = TRUE))
    sd_p <- sqrt(exp(as.numeric(predict(vmod, newdata = sub)))) * global_k
    sk <- site_k[as.character(sub$scanner_group)]
    sk[is.na(sk)] <- 1.0
    # Add random-intercept variance for unseen sites (posterior predictive uncertainty)
    vc <- as.data.frame(VarCorr(m))
    tau_site <- vc$sdcor[vc$grp == "scanner_group"][1]
    unseen <- !(as.character(sub$scanner_group) %in% levels(tr$scanner_group))
    sd_tot <- ifelse(unseen, sqrt((sd_p * sk)^2 + tau_site^2), sd_p * sk)
    zv <- pmin(pmax((sub[[roi]] - mu_p) / sd_tot, -5), 5)
    z_out[ok] <- zv
    c_out[ok] <- pnorm(zv) * 100
  }
  list(z = z_out, centile = c_out)
}

# ==============================================================================
# PART 1: SENSITIVITY MATRIX S1–S5 (COMPARED AGAINST PRIMARY GAMLSS ON 3 COHORTS)
# ==============================================================================
cat("=== PART 1: AIM 1 SENSITIVITIES S1-S5 (SPEARMAN RHO & MACD vs PRIMARY) ===\n")
eval_3coh <- bl[cohort %in% c("ADNI", "MCSA", "HABS-HD") & qc_pass_mri == 1, ]
sens_rows <- list()

cmp_against_primary <- function(sens_name, roi, z_new, c_new, sub_mask = rep(TRUE, nrow(eval_3coh))) {
  z0 <- eval_3coh[[paste0("z_", roi)]][sub_mask]
  c0 <- eval_3coh[[paste0("centile_", roi)]][sub_mask]
  zn <- z_new[sub_mask]; cn <- c_new[sub_mask]
  ok <- is.finite(z0) & is.finite(zn)
  if (sum(ok) < 30) return(NULL)
  rho <- suppressWarnings(cor(z0[ok], zn[ok], method = "spearman"))
  rp  <- suppressWarnings(cor(z0[ok], zn[ok], method = "pearson"))
  macd <- mean(abs(c0[ok] - cn[ok]), na.rm = TRUE)
  # Check agreement on <5% extreme flag
  agree5 <- mean((z0[ok] < qnorm(0.05)) == (zn[ok] < qnorm(0.05))) * 100
  # Check >=70 yr A+T+ vs A-T- z difference in ADNI+HABS-HD for biological preservation
  at_sub <- eval_3coh[sub_mask]
  idx_pos <- which(at_sub$is_cn == TRUE & at_sub$at_group_cl20_12m == "A+T+" & is.finite(zn))
  idx_neg <- which(at_sub$is_cn == TRUE & at_sub$at_group_cl20_12m == "A-T-" & is.finite(zn))
  dz_at <- if (length(idx_pos) >= 10 && length(idx_neg) >= 30) mean(zn[idx_pos]) - mean(zn[idx_neg]) else NA_real_
  data.frame(
    sensitivity = sens_name, roi = roi, n_eval = sum(ok),
    spearman_rho = round(rho, 4), pearson_r = round(rp, 4),
    macd_centile = round(macd, 2), agree_lt5_pct = round(agree5, 2),
    cn_all_ATpos_minus_ATneg_z = round(dz_at, 3)
  )
}

for (roi in ROIS_CORE) {
  fn <- prod$pure[[roi]]$fam
  # S1a: Official Aβ ±12m
  r_s1a <- fit_and_score_gamlss(eval_3coh[ref_official_12m == 1], eval_3coh, roi, fn)
  sens_rows[[length(sens_rows) + 1]] <- cmp_against_primary("S1a_Official_12m", roi, r_s1a$z, r_s1a$centile)

  # S1b: Strict CL<12 ±12m
  r_s1b <- fit_and_score_gamlss(eval_3coh[ref_cl12_12m == 1], eval_3coh, roi, fn)
  sens_rows[[length(sens_rows) + 1]] <- cmp_against_primary("S1b_Strict_CL12_12m", roi, r_s1b$z, r_s1b$centile)

  # S2: Official ±24m
  r_s2 <- fit_and_score_gamlss(eval_3coh[ref_official_24m == 1], eval_3coh, roi, fn)
  sens_rows[[length(sens_rows) + 1]] <- cmp_against_primary("S2_Official_24m", roi, r_s2$z, r_s2$centile)

  # S3: Ultra-pure A-T- ±12m (ADNI + HABS-HD)
  at_sub_mask <- eval_3coh$cohort %in% c("ADNI", "HABS-HD")
  r_s3 <- fit_and_score_gamlss(eval_3coh[ref_atneg_12m == 1], eval_3coh, roi, fn)
  sens_rows[[length(sens_rows) + 1]] <- cmp_against_primary("S3_ATneg_DoublePure_ADNI_HABSHD", roi, r_s3$z, r_s3$centile, sub_mask = at_sub_mask)

  # S4a: Jacobs linear eTIV residualization (fitted strictly on Aβ− CN)
  ref_tmp <- eval_3coh[ref_cl20_12m == 1]
  lm_etiv <- lm(as.formula(paste0(roi, " ~ eTIV_mm3")), data = ref_tmp)
  b_etiv <- coef(lm_etiv)[2]
  ev_res <- copy(eval_3coh)
  ev_res[[roi]] <- ev_res[[roi]] - b_etiv * (ev_res$eTIV_mm3 - etiv_mean)
  r_s4a <- fit_and_score_gamlss(ev_res[ref_cl20_12m == 1], ev_res, roi, fn, use_re = TRUE, use_etiv = FALSE)
  sens_rows[[length(sens_rows) + 1]] <- cmp_against_primary("S4a_eTIV_JacobsResidual", roi, r_s4a$z, r_s4a$centile)

  # S4b: No eTIV adjustment (Du 2026 main model spec)
  r_s4b <- fit_and_score_gamlss(eval_3coh[ref_cl20_12m == 1], eval_3coh, roi, fn, use_re = TRUE, use_etiv = FALSE)
  sens_rows[[length(sens_rows) + 1]] <- cmp_against_primary("S4b_No_eTIV_Du2026Spec", roi, r_s4b$z, r_s4b$centile)

  # S5a: ComBat-GAM + Site-Free GAMLSS (preventing double site correction!)
  ev_cb <- copy(eval_3coh)
  ev_cb[[roi]] <- combat_gam_harmonize(ev_cb, ev_cb$ref_cl20_12m == 1, roi)
  r_s5a <- fit_and_score_gamlss(ev_cb[ref_cl20_12m == 1], ev_cb, roi, fn, use_re = FALSE, use_etiv = TRUE)
  sens_rows[[length(sens_rows) + 1]] <- cmp_against_primary("S5a_ComBatGAM_SiteFreeGAMLSS", roi, r_s5a$z, r_s5a$centile)

  # S5b: Hierarchical Bayesian Location-Scale Regression (HBR)
  r_s5b <- fit_and_score_hbr(eval_3coh[ref_cl20_12m == 1], eval_3coh, roi)
  sens_rows[[length(sens_rows) + 1]] <- cmp_against_primary("S5b_HBR_HierarchicalBayes", roi, r_s5b$z, r_s5b$centile)

  # S5c: ADNI All QC (include qc_flag != 2)
  r_s5c <- fit_and_score_gamlss(eval_3coh[ref_cl20_12m_allqc == 1], eval_3coh, roi, fn)
  sens_rows[[length(sens_rows) + 1]] <- cmp_against_primary("S5c_ADNI_IncludeAllQC", roi, r_s5c$z, r_s5c$centile)

  # S6a: Pure 3T MPRAGE-like homogeneous subset (Woodworth Table 3)
  mpr_mask <- eval_3coh$is_3t_mprage_like == 1
  r_s6a <- fit_and_score_gamlss(eval_3coh[ref_cl20_12m == 1 & mpr_mask], eval_3coh, roi, fn)
  sens_rows[[length(sens_rows) + 1]] <- cmp_against_primary("S6a_3T_MPRAGE_Homogeneous", roi, r_s6a$z, r_s6a$centile, sub_mask = mpr_mask)
}

sens_df <- rbindlist(sens_rows)
fwrite(sens_df, file.path(OUT_DIR, "aim1_sensitivity_matrix.csv"))

# Summarize median/range across ROIs per sensitivity
cat("\n--- SENSITIVITY SUMMARY ACROSS 13 ROIS (MEDIAN RHO & MACD vs PRIMARY GAMLSS) ---\n")
print(sens_df[, .(
  n_rois = .N,
  med_rho = round(median(spearman_rho, na.rm = TRUE), 4),
  min_rho = round(min(spearman_rho, na.rm = TRUE), 4),
  med_macd = round(median(macd_centile, na.rm = TRUE), 2),
  max_macd = round(max(macd_centile, na.rm = TRUE), 2),
  med_agree5 = round(median(agree_lt5_pct, na.rm = TRUE), 2)
), by = sensitivity])

# ==============================================================================
# PART 2: LEFT / RIGHT HEMISPHERE NORMATIVE CHECK (S7)
# ==============================================================================
cat("\n=== PART 2: S7 LEFT vs RIGHT HEMISPHERE NORMATIVE CHECK ===\n")
lr_rows <- list()
for (base_roi in c("Whole_hippocampus", "Whole_head", "Whole_body", "Hippocampal_tail", "CA1_Sub_head", "CA1_Sub_body")) {
  for (side in c("L", "R")) {
    col <- paste0(base_roi, "_", side)
    r_lr <- fit_and_score_gamlss(eval_3coh[ref_cl20_12m == 1], eval_3coh, col, "SHASH")
    zv <- r_lr$z
    for (grp_nm in c("CN_ge70_Apos_vs_Aneg", "CN_All_ATpos_vs_ATneg")) {
      if (grp_nm == "CN_ge70_Apos_vs_Aneg") {
        i1 <- which(eval_3coh$is_cn == TRUE & eval_3coh$age_c >= 70 & eval_3coh$ab_pos_cl20_12m == 1 & is.finite(zv))
        i0 <- which(eval_3coh$is_cn == TRUE & eval_3coh$age_c >= 70 & eval_3coh$ab_pos_cl20_12m == 0 & is.finite(zv))
      } else {
        i1 <- which(eval_3coh$is_cn == TRUE & eval_3coh$at_group_cl20_12m == "A+T+" & is.finite(zv))
        i0 <- which(eval_3coh$is_cn == TRUE & eval_3coh$at_group_cl20_12m == "A-T-" & is.finite(zv))
      }
      tt <- t.test(zv[i1], zv[i0])
      lr_rows[[length(lr_rows) + 1]] <- data.frame(
        roi = base_roi, side = side, comparison = grp_nm,
        n_pos = length(i1), n_neg = length(i0),
        mean_z_pos = round(mean(zv[i1]), 4), mean_z_neg = round(mean(zv[i0]), 4),
        diff_z = round(mean(zv[i1]) - mean(zv[i0]), 4), p_val = signif(tt$p.value, 4)
      )
    }
  }
}
lr_df <- rbindlist(lr_rows)
fwrite(lr_df, file.path(OUT_DIR, "aim1_s7_hemisphere_check.csv"))
print(lr_df[comparison == "CN_All_ATpos_vs_ATneg"])

# ==============================================================================
# PART 3: HABS-HD HIGH-RES CORONAL T2 ASHS (HHR) NORMATIVE MODELING &
#         CROSS-MODALITY T1-FS7 vs T2-ASHS VALIDATION (N = 4,809)
# ==============================================================================
cat("\n=== PART 3: HABS-HD HHR (T2 ASHS) NORMATIVE MODELING & CROSS-MODALITY VALIDATION ===\n")
hd_bl <- bl[cohort == "HABS-HD" & qc_pass_mri == 1 & hhr_matched == 1, ]
hd_bl[, hhr_slices_z := (hhr_slices_mean - mean(hhr_slices_mean, na.rm = TRUE)) / sd(hhr_slices_mean, na.rm = TRUE)]
hd_bl[, hhr_scanner := as.factor(hhr_scanner)]

# 3A: HHR QC Missingness Audit (SAP §3.3 requirement)
qc_miss_rows <- list()
for (hc in c("hhr_CA1_bi", "hhr_SUB_bi", "hhr_CA23DG_bi", "hhr_CA1Sub_bi")) {
  is_na <- is.na(hd_bl[[hc]])
  qc_miss_rows[[length(qc_miss_rows) + 1]] <- data.frame(
    hhr_region = hc, n_total = nrow(hd_bl),
    n_pass = sum(!is_na), n_na = sum(is_na), na_pct = round(mean(is_na) * 100, 1),
    age_pass = round(mean(hd_bl$age_c[!is_na], na.rm = TRUE), 2),
    age_na   = round(mean(hd_bl$age_c[is_na], na.rm = TRUE), 2),
    age_p    = signif(t.test(hd_bl$age_c[!is_na], hd_bl$age_c[is_na])$p.value, 3),
    ci_pct_pass = round(mean(hd_bl$dx_3cat[!is_na] %in% c("MCI", "Dementia"), na.rm = TRUE) * 100, 1),
    ci_pct_na   = round(mean(hd_bl$dx_3cat[is_na] %in% c("MCI", "Dementia"), na.rm = TRUE) * 100, 1)
  )
}
qc_miss_df <- rbindlist(qc_miss_rows)
fwrite(qc_miss_df, file.path(OUT_DIR, "aim1_hhr_qc_missingness_audit.csv"))
cat("\nHHR QC Missingness Audit:\n"); print(qc_miss_df)

# 3B: Fit dedicated T2-HHR GAMLSS normative models on HABS-HD Aβ− CN (controlling eTIV + Slices_seg + Scanner)
hd_ref <- hd_bl[ref_cl20_12m == 1, ]
hhr_z_out <- hd_bl[, .(cohort, participant_id, visit, age_at_mri, female, eth_group, dx_3cat, is_cn,
                       ab_pos_cl20_12m, at_group_cl20_12m, hhr_slices_mean, hhr_scanner,
                       z_CA1_Sub_body, z_CA1_Sub_total, z_CA23DG_body, z_CA4_DG_body, z_Whole_body)]

# Also compute T1-FS7 body-only CA1 & Subiculum normative z on HABS-HD for exact 1-to-1 comparison
t1_ca1_b <- fit_and_score_gamlss(eval_3coh[ref_cl20_12m == 1], hd_bl, "CA1_body", "SHASH")
t1_sub_b <- fit_and_score_gamlss(eval_3coh[ref_cl20_12m == 1], hd_bl, "Subiculum_body", "SHASH")
hhr_z_out[, z_T1_CA1_body := round(t1_ca1_b$z, 5)]
hhr_z_out[, z_T1_Subiculum_body := round(t1_sub_b$z, 5)]

for (hc in c("hhr_CA1_bi", "hhr_SUB_bi", "hhr_CA23DG_bi", "hhr_CA1Sub_bi")) {
  res_h <- fit_and_score_gamlss(
    train_df = hd_ref, score_df = hd_bl, roi = hc, fam_name = "SHASH",
    use_re = TRUE, use_etiv = TRUE, extra_covs = "hhr_slices_z", group_col = "hhr_scanner"
  )
  hhr_z_out[, (paste0("z_", hc)) := round(res_h$z, 5)]
  hhr_z_out[, (paste0("centile_", hc)) := round(res_h$centile, 4)]
}
fwrite(hhr_z_out, file.path(OUT_DIR, "aim1_hhr_normative_z_baseline.csv"))

# 3C: T1-FS7 Normative z vs T2-ASHS Normative z Concordance + Bland-Altman + Aβ/AT comparison
hhr_conc_rows <- list()
pairs <- list(
  c("CA1_body",      "z_T1_CA1_body",       "z_hhr_CA1_bi"),
  c("Subiculum_body","z_T1_Subiculum_body", "z_hhr_SUB_bi"),
  c("CA1_Sub_body",  "z_CA1_Sub_body",      "z_hhr_CA1Sub_bi"),
  c("CA1_Sub_total", "z_CA1_Sub_total",     "z_hhr_CA1Sub_bi"),
  c("CA23DG_body",   "z_CA23DG_body",       "z_hhr_CA23DG_bi")
)
for (pr in pairs) {
  lbl <- pr[1]; c1 <- pr[2]; c2 <- pr[3]
  z1 <- hhr_z_out[[c1]]; z2 <- hhr_z_out[[c2]]
  ok <- is.finite(z1) & is.finite(z2)
  r_p <- cor(z1[ok], z2[ok], method = "pearson")
  r_s <- cor(z1[ok], z2[ok], method = "spearman")
  diff_ba <- z1[ok] - z2[ok]
  ba_bias <- mean(diff_ba); ba_sd <- sd(diff_ba)
  # Extreme <5% agreement & Cohen's kappa
  e1 <- z1[ok] < qnorm(0.05); e2 <- z2[ok] < qnorm(0.05)
  p_o <- mean(e1 == e2)
  p_e <- mean(e1) * mean(e2) + (1 - mean(e1)) * (1 - mean(e2))
  kappa <- (p_o - p_e) / (1 - p_e)
  # Compare CN >=70 Aβ+ vs Aβ− & CN All-Age A+T+ vs A-T- in same exact subjects
  cn70_1 <- which(ok & hhr_z_out$is_cn == TRUE & hhr_z_out$age_at_mri >= 70 & hhr_z_out$ab_pos_cl20_12m == 1)
  cn70_0 <- which(ok & hhr_z_out$is_cn == TRUE & hhr_z_out$age_at_mri >= 70 & hhr_z_out$ab_pos_cl20_12m == 0)
  at_1   <- which(ok & hhr_z_out$is_cn == TRUE & hhr_z_out$at_group_cl20_12m == "A+T+")
  at_0   <- which(ok & hhr_z_out$is_cn == TRUE & hhr_z_out$at_group_cl20_12m == "A-T-")
  hhr_conc_rows[[length(hhr_conc_rows) + 1]] <- data.frame(
    region = lbl, n_paired = sum(ok),
    z_pearson_r = round(r_p, 4), z_spearman_rho = round(r_s, 4),
    ba_bias_z = round(ba_bias, 4), ba_loa_lo = round(ba_bias - 1.96 * ba_sd, 3), ba_loa_hi = round(ba_bias + 1.96 * ba_sd, 3),
    lt5_agree_pct = round(p_o * 100, 1), lt5_kappa = round(kappa, 3),
    n_cn70_pos = length(cn70_1), n_cn70_neg = length(cn70_0),
    cn70_T1_dz = round(mean(z1[cn70_1]) - mean(z1[cn70_0]), 3),
    cn70_T1_p  = signif(t.test(z1[cn70_1], z1[cn70_0])$p.value, 3),
    cn70_T2_dz = round(mean(z2[cn70_1]) - mean(z2[cn70_0]), 3),
    cn70_T2_p  = signif(t.test(z2[cn70_1], z2[cn70_0])$p.value, 3),
    n_at_pos = length(at_1), n_at_neg = length(at_0),
    at_T1_dz   = round(mean(z1[at_1]) - mean(z1[at_0]), 3),
    at_T1_p    = signif(t.test(z1[at_1], z1[at_0])$p.value, 3),
    at_T2_dz   = round(mean(z2[at_1]) - mean(z2[at_0]), 3),
    at_T2_p    = signif(t.test(z2[at_1], z2[at_0])$p.value, 3)
  )
}
hhr_conc_df <- rbindlist(hhr_conc_rows)
fwrite(hhr_conc_df, file.path(OUT_DIR, "aim1_hhr_normative_concordance.csv"))
cat("\nT1-FS7 vs T2-HHR Normative Z Concordance & Biological Sensitivity:\n")
print(hhr_conc_df)

cat("\nStep 05b completed cleanly!\n")
