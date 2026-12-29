#!/usr/bin/env Rscript
# ==============================================================================
# Step 05a: Aim 1 — Aβ− Purified Dual-Axis GAMLSS Normative Modeling,
#           Zero-Circularity LOCO External Validation, Clinical-HC Comparison,
#           and Full 4-Cohort Scan-Level Normative Scoring (SAP v1.0 Frozen)
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(splines)
  library(gamlss)
  library(gamlss.dist)
})

set.seed(20261225)

BASE_DIR <- Sys.getenv("HIPPDUALAXIS_ANALYSIS_DIR", unset = ".")
DATA_DIR <- file.path(BASE_DIR, "data_harmonized")
OUT_DIR  <- file.path(BASE_DIR, "results_aim1")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

# Load harmonized datasets
scans <- fread(file.path(DATA_DIR, "harmonized_mri_scanlevel.csv"))
bl    <- fread(file.path(DATA_DIR, "harmonized_baseline_subject.csv"))

# Standardize eTIV globally using 3-cohort primary reference Aβ− CN (CL<20, ±12m)
ref_mask_all3 <- bl$cohort %in% c("ADNI", "MCSA", "HABS-HD") & bl$ref_cl20_12m == 1
etiv_mean <- mean(bl$eTIV_mm3[ref_mask_all3], na.rm = TRUE)
etiv_sd   <- sd(bl$eTIV_mm3[ref_mask_all3], na.rm = TRUE)
cat(sprintf("Global Aβ− CN reference (N=%d): eTIV mean=%.1f, sd=%.1f mm3\n",
            sum(ref_mask_all3), etiv_mean, etiv_sd))

prep_covs <- function(df) {
  df$age_c  <- df$age_at_mri
  df$female <- as.numeric(df$female)
  df$eTIV_z <- (df$eTIV_mm3 - etiv_mean) / etiv_sd
  df$scanner_group <- as.factor(df$scanner_group)
  df
}
bl    <- prep_covs(bl)
scans <- prep_covs(scans)

# Locked 14 ROIs (4 longitudinal + 6 composite dual-axis + 4 comparison/HHR/control)
ROIS <- c(
  "Whole_hippocampus", "Whole_head", "Whole_body", "Hippocampal_tail",
  "CA1_Sub_head", "CA1_Sub_body",
  "Presubiculum_head", "Presubiculum_body",
  "CA4_DG_head", "CA4_DG_body",
  "CA1_Sub_total", "CA23DG_body", "CA3_CA4_total", "Parasubiculum_unrel"
)

# 7 non-overlapping dual-axis modules for z-space Mahalanobis distance (D_z)
MD_ROIS <- c(
  "CA1_Sub_head", "CA1_Sub_body",
  "Presubiculum_head", "Presubiculum_body",
  "CA4_DG_head", "CA4_DG_body",
  "Hippocampal_tail"
)

# Fixed natural cubic spline basis for age (knots at 55, 70, 80; boundary 30, 96)
# Guarantees exact deterministic extrapolation across cohorts with zero refit drift
AGE_KNOTS <- c(55, 70, 80)
AGE_BOUND <- c(30, 96)

add_age_basis <- function(df) {
  B <- ns(pmin(pmax(df$age_c, AGE_BOUND[1]), AGE_BOUND[2]),
          knots = AGE_KNOTS, Boundary.knots = AGE_BOUND)
  for (j in seq_len(ncol(B))) df[[paste0("age_b", j)]] <- as.numeric(B[, j])
  df$age_lin <- (df$age_c - 65) / 10
  df
}
bl    <- add_age_basis(bl)
scans <- add_age_basis(scans)

# Helper: extract CDF & density functions by family name
get_dist_fns <- function(fam_name) {
  switch(fam_name,
    "GG"    = list(fam = GG(),    p = pGG,    d = dGG,    q = qGG,    npar = 3),
    "SHASH" = list(fam = SHASH(), p = pSHASH, d = dSHASH, q = qSHASH, npar = 4),
    "BCT"   = list(fam = BCT(),   p = pBCT,   d = dBCT,   q = qBCT,   npar = 4),
    "NO"    = list(fam = NO(),    p = pNO,    d = dNO,    q = qNO,    npar = 2),
    stop("Unknown family")
  )
}

# Fit GAMLSS model with explicit basis + random site/scanner intercept on mu
fit_gamlss_one <- function(train_df, roi, fam_name = "SHASH", use_re = TRUE, use_etiv = TRUE, allow_fallback = TRUE) {
  df <- as.data.frame(train_df)[, c(roi, "age_b1", "age_b2", "age_b3", "age_b4", "age_lin", "female", "eTIV_z", "scanner_group"), drop = FALSE]
  names(df)[1] <- "y"
  df <- df[complete.cases(df), ]
  df$scanner_group <- droplevels(as.factor(df$scanner_group))
  dinfo <- get_dist_fns(fam_name)

  rhs_mu <- if (use_etiv) "age_b1 + age_b2 + age_b3 + age_b4 + female + eTIV_z" else "age_b1 + age_b2 + age_b3 + age_b4 + female"
  if (use_re && nlevels(df$scanner_group) >= 2) {
    f_mu <- as.formula(paste0("y ~ ", rhs_mu, " + re(random = ~1 | scanner_group)"))
  } else {
    f_mu <- as.formula(paste0("y ~ ", rhs_mu))
  }
  f_sigma <- ~ age_lin + female

  ctrl <- gamlss.control(n.cyc = 60, trace = FALSE)
  try_fit <- function(fn_try) {
    di_try <- get_dist_fns(fn_try)
    args_g <- list(
      formula = f_mu, sigma.formula = f_sigma, nu.formula = ~ 1,
      family = di_try$fam, data = df, control = ctrl
    )
    tryCatch(suppressWarnings(do.call(gamlss, args_g)), error = function(e) NULL)
  }
  fit <- try_fit(fam_name)
  used_fam <- fam_name
  if (is.null(fit) && allow_fallback) {
    for (fb in setdiff(c("GG", "BCT", "SHASH", "NO"), fam_name)) {
      fit <- try_fit(fb)
      if (!is.null(fit)) {
        used_fam <- fb
        cat(sprintf("  [FALLBACK] %s: %s -> %s succeeded\n", roi, fam_name, used_fam))
        break
      }
    }
  }
  if (is.null(fit)) {
    cat(sprintf("  [WARN] gamlss failed for %s (%s) even after fallbacks\n", roi, fam_name))
    return(NULL)
  }
  fam_name <- used_fam
  dinfo <- get_dist_fns(fam_name)

  # Extract fixed effects cleanly
  beta_mu_all <- coef(fit, what = "mu")
  # Exclude re(...) placeholder coefficient if present
  keep_mu <- !grepl("^re\\(", names(beta_mu_all))
  beta_mu <- beta_mu_all[keep_mu]
  beta_mu[is.na(beta_mu)] <- 0

  re_map <- numeric(0)
  re_shift <- 0
  if (use_re && nlevels(df$scanner_group) >= 2) {
    smo <- tryCatch(getSmo(fit, what = "mu"), error = function(e) NULL)
    if (!is.null(smo) && !is.null(smo$coefficients$random$scanner_group)) {
      rm_mat <- smo$coefficients$random$scanner_group
      re_map <- as.numeric(rm_mat[, 1])
      names(re_map) <- rownames(rm_mat)
      if (!is.null(smo$coefficients$fixed) && "(Intercept)" %in% names(smo$coefficients$fixed)) {
        re_shift <- as.numeric(smo$coefficients$fixed["(Intercept)"])
      }
    }
  }

  beta_sigma <- coef(fit, what = "sigma")
  beta_sigma[is.na(beta_sigma)] <- 0
  nu_val  <- if (dinfo$npar >= 3) make.link(fit$nu.link)$linkinv(as.numeric(coef(fit, what = "nu")[1])) else NA_real_
  tau_val <- if (dinfo$npar >= 4) make.link(fit$tau.link)$linkinv(as.numeric(coef(fit, what = "tau")[1])) else NA_real_

  # Self-check exact reconstruction on training set!
  X_mu <- model.matrix(as.formula(paste0("~ ", rhs_mu)), data = df)
  eta_mu <- as.numeric(X_mu %*% beta_mu[colnames(X_mu)]) + re_shift
  if (length(re_map) > 0) {
    add_re <- re_map[as.character(df$scanner_group)]
    add_re[is.na(add_re)] <- 0
    eta_mu <- eta_mu + add_re
  }
  mu_hat <- make.link(fit$mu.link)$linkinv(eta_mu)
  X_sg <- model.matrix(~ age_lin + female, data = df)
  sigma_hat <- make.link(fit$sigma.link)$linkinv(as.numeric(X_sg %*% beta_sigma[colnames(X_sg)]))
  max_err_mu <- max(abs(mu_hat - fitted(fit, "mu")), na.rm = TRUE)
  max_err_sg <- max(abs(sigma_hat - fitted(fit, "sigma")), na.rm = TRUE)
  if (!is.finite(max_err_mu) || max_err_mu > 1e-1) {
    cat(sprintf("  [DIAG] %s (%s): max_err_mu=%.4g, max_err_sg=%.4g, re_shift=%.4g\n",
                roi, fam_name, max_err_mu, max_err_sg, re_shift))
  }
  # Fold re_shift into intercept so predict_eta stays exact
  beta_mu["(Intercept)"] <- beta_mu["(Intercept)"] + re_shift

  # Training quantile residuals summary
  p_tr <- eval_cdf(df$y, mu_hat, sigma_hat, nu_val, tau_val, fam_name)
  z_tr <- qnorm(pmin(pmax(p_tr, 1e-6), 1 - 1e-6))

  list(
    roi = roi, fam = fam_name, converged = isTRUE(fit$converged),
    n_train = nrow(df), bic = AIC(fit, k = log(nrow(df))), aic = AIC(fit),
    mu_link = fit$mu.link, sigma_link = fit$sigma.link,
    rhs_mu = rhs_mu, beta_mu = beta_mu, beta_sigma = beta_sigma,
    re_map = re_map, nu = nu_val, tau = tau_val,
    max_err_mu = max_err_mu, max_err_sg = max_err_sg,
    z_tr_mean = mean(z_tr), z_tr_sd = sd(z_tr),
    z_tr_skew = mean(((z_tr - mean(z_tr)) / sd(z_tr))^3),
    z_tr_kurt = mean(((z_tr - mean(z_tr)) / sd(z_tr))^4) - 3
  )
}

eval_cdf <- function(y, mu, sigma, nu, tau, fam_name) {
  dinfo <- get_dist_fns(fam_name)
  if (dinfo$npar == 2) {
    dinfo$p(y, mu = mu, sigma = sigma)
  } else if (dinfo$npar == 3) {
    dinfo$p(y, mu = mu, sigma = sigma, nu = nu)
  } else {
    dinfo$p(y, mu = mu, sigma = sigma, nu = nu, tau = tau)
  }
}

eval_loglik <- function(y, mu, sigma, nu, tau, fam_name) {
  dinfo <- get_dist_fns(fam_name)
  ll <- tryCatch({
    if (dinfo$npar == 2) {
      dinfo$d(y, mu = mu, sigma = sigma, log = TRUE)
    } else if (dinfo$npar == 3) {
      dinfo$d(y, mu = mu, sigma = sigma, nu = nu, log = TRUE)
    } else {
      dinfo$d(y, mu = mu, sigma = sigma, nu = nu, tau = tau, log = TRUE)
    }
  }, error = function(e) rep(-1e9, length(y)))
  ll[!is.finite(ll)] <- -1e9
  sum(ll)
}

eval_quantile <- function(p, mu, sigma, nu, tau, fam_name) {
  dinfo <- get_dist_fns(fam_name)
  if (dinfo$npar == 2) {
    dinfo$q(p, mu = mu, sigma = sigma)
  } else if (dinfo$npar == 3) {
    dinfo$q(p, mu = mu, sigma = sigma, nu = nu)
  } else {
    dinfo$q(p, mu = mu, sigma = sigma, nu = nu, tau = tau)
  }
}

# Predict linear predictors (mu_eta, sigma_eta) for new data
predict_eta <- function(mod, newdata, use_known_re = TRUE) {
  df <- as.data.frame(newdata)
  X_mu <- model.matrix(as.formula(paste0("~ ", mod$rhs_mu)), data = df)
  eta_mu <- as.numeric(X_mu %*% mod$beta_mu[colnames(X_mu)])
  if (use_known_re && length(mod$re_map) > 0 && "scanner_group" %in% names(df)) {
    add_re <- mod$re_map[as.character(df$scanner_group)]
    add_re[is.na(add_re)] <- 0
    eta_mu <- eta_mu + add_re
  }
  X_sg <- model.matrix(~ age_lin + female, data = df)
  eta_sg <- as.numeric(X_sg %*% mod$beta_sigma[colnames(X_sg)])
  list(eta_mu = eta_mu, eta_sg = eta_sg)
}

# Zero-circularity new-site transfer:
# Estimate per-site (delta_mu, delta_log_sigma) via MLE ONLY on calibration HC
fit_site_transfer <- function(mod, cal_df, roi, group_col = "scanner_group") {
  cal <- as.data.frame(cal_df)
  cal <- cal[!is.na(cal[[roi]]) & !is.na(cal$age_b1) & !is.na(cal$female) & !is.na(cal$eTIV_z), ]
  et <- predict_eta(mod, cal, use_known_re = FALSE)
  mu_inv <- make.link(mod$mu_link)$linkinv
  sg_inv <- make.link(mod$sigma_link)$linkinv

  # Global cohort fallback transfer first
  opt_glob <- optim(
    par = c(0, 0),
    fn = function(par) {
      mu_p <- mu_inv(et$eta_mu + par[1])
      sg_p <- sg_inv(et$eta_sg + par[2])
      if (any(!is.finite(mu_p)) || any(!is.finite(sg_p)) || any(sg_p <= 0)) return(1e12)
      -eval_loglik(cal[[roi]], mu_p, sg_p, mod$nu, mod$tau, mod$fam)
    },
    method = "BFGS", control = list(maxit = 60)
  )
  glob_dmu <- opt_glob$par[1]
  glob_dsg <- pmin(pmax(opt_glob$par[2], log(0.5)), log(2.0))

  # Per-scanner subgroup transfer when n_cal >= 15, else fallback to global cohort transfer
  sg_levels <- unique(as.character(cal[[group_col]]))
  trans_map <- list()
  for (lv in sg_levels) {
    idx <- which(as.character(cal[[group_col]]) == lv)
    if (length(idx) >= 15) {
      opt_lv <- tryCatch(optim(
        par = c(glob_dmu, glob_dsg),
        fn = function(par) {
          mu_p <- mu_inv(et$eta_mu[idx] + par[1])
          sg_p <- sg_inv(et$eta_sg[idx] + par[2])
          if (any(!is.finite(mu_p)) || any(!is.finite(sg_p)) || any(sg_p <= 0)) return(1e12)
          -eval_loglik(cal[[roi]][idx], mu_p, sg_p, mod$nu, mod$tau, mod$fam)
        },
        method = "BFGS", control = list(maxit = 60)
      ), error = function(e) NULL)
      if (!is.null(opt_lv) && opt_lv$convergence == 0) {
        trans_map[[lv]] <- c(opt_lv$par[1], pmin(pmax(opt_lv$par[2], log(0.5)), log(2.0)))
      } else {
        trans_map[[lv]] <- c(glob_dmu, glob_dsg)
      }
    } else {
      trans_map[[lv]] <- c(glob_dmu, glob_dsg)
    }
  }
  list(global = c(glob_dmu, glob_dsg), by_group = trans_map)
}

score_with_transfer <- function(mod, newdata, roi, transfer = NULL, use_known_re = FALSE, group_col = "scanner_group") {
  df <- as.data.frame(newdata)
  n <- nrow(df)
  z_out <- rep(NA_real_, n)
  c_out <- rep(NA_real_, n)
  ok <- !is.na(df[[roi]]) & !is.na(df$age_b1) & !is.na(df$female) & !is.na(df$eTIV_z)
  if (!any(ok)) return(list(z = z_out, centile = c_out))

  sub <- df[ok, , drop = FALSE]
  et <- predict_eta(mod, sub, use_known_re = use_known_re)
  dmu <- rep(0, nrow(sub))
  dsg <- rep(0, nrow(sub))
  if (!is.null(transfer)) {
    gvals <- as.character(sub[[group_col]])
    for (i in seq_len(nrow(sub))) {
      par <- transfer$by_group[[gvals[i]]]
      if (is.null(par)) par <- transfer$global
      dmu[i] <- par[1]
      dsg[i] <- par[2]
    }
  }
  mu_p <- make.link(mod$mu_link)$linkinv(et$eta_mu + dmu)
  sg_p <- make.link(mod$sigma_link)$linkinv(et$eta_sg + dsg)
  p_val <- eval_cdf(sub[[roi]], mu_p, sg_p, mod$nu, mod$tau, mod$fam)
  p_clip <- pmin(pmax(p_val, 1e-6), 1 - 1e-6)
  z_out[ok] <- pmin(pmax(qnorm(p_clip), -5), 5)
  c_out[ok] <- p_val * 100
  list(z = z_out, centile = c_out)
}

# Stratified 50/50 split helper
stratified_half_split <- function(df, seed) {
  set.seed(seed)
  strat <- paste(df$age_c >= 70, df$female, df$scanner_group, sep = "_")
  cal_idx <- integer(0)
  for (s in unique(strat)) {
    ids <- which(strat == s)
    if (length(ids) == 1) {
      if (runif(1) < 0.5) cal_idx <- c(cal_idx, ids)
    } else {
      cal_idx <- c(cal_idx, sample(ids, size = floor(length(ids) / 2)))
    }
  }
  is_cal <- rep(FALSE, nrow(df))
  is_cal[cal_idx] <- TRUE
  is_cal
}

# ==============================================================================
# PART 1: BIC FAMILY SELECTION ON POOLED 3-COHORT Aβ− CN (N = 3,157)
# ==============================================================================
cat("\n=== PART 1: GAMLSS DISTRIBUTION FAMILY SELECTION (BIC, N=3,157 Aβ− CN) ===\n")
train_all3 <- bl[ref_mask_all3, ]
fam_rows <- list()
best_fam_by_roi <- list()
prod_models_pure <- list()
prod_models_clin <- list()

for (roi in ROIS) {
  best_bic <- Inf
  best_mod <- NULL
  for (fn in c("GG", "SHASH", "BCT", "NO")) {
    # Direct single-family fit for BIC selection (no cross-family fallback inside Part 1)
    m <- tryCatch(fit_gamlss_one(train_all3, roi, fam_name = fn, use_re = TRUE, use_etiv = TRUE, allow_fallback = FALSE), error = function(e) NULL)
    if (!is.null(m) && m$fam == fn) {
      fam_rows[[length(fam_rows) + 1]] <- data.frame(
        roi = roi, family = fn, converged = m$converged, n_train = m$n_train,
        bic = round(m$bic, 2), aic = round(m$aic, 2),
        max_err_mu = signif(m$max_err_mu, 3), max_err_sg = signif(m$max_err_sg, 3),
        z_mean = round(m$z_tr_mean, 4), z_sd = round(m$z_tr_sd, 4),
        z_skew = round(m$z_tr_skew, 4), z_kurt = round(m$z_tr_kurt, 4)
      )
      if (m$converged && m$max_err_mu < 1e-2 && m$bic < best_bic) {
        best_bic <- m$bic
        best_mod <- m
      }
    }
  }
  stopifnot(!is.null(best_mod))
  best_fam_by_roi[[roi]] <- best_mod$fam
  prod_models_pure[[roi]] <- best_mod
  cat(sprintf("  %-22s -> Best=%-5s (BIC=%.1f, z_mean=%+.4f, z_sd=%.4f, skew=%+.3f, max_err=%.1e)\n",
              roi, best_mod$fam, best_mod$bic, best_mod$z_tr_mean, best_mod$z_tr_sd, best_mod$z_tr_skew, best_mod$max_err_mu))
}
fam_df <- rbindlist(fam_rows)
fwrite(fam_df, file.path(OUT_DIR, "aim1_gamlss_family_bic.csv"))

# Also fit parallel Clinical All-CN pooled model (N = 6,313) using exact same best family per ROI
clin_mask_all3 <- bl$cohort %in% c("ADNI", "MCSA", "HABS-HD") & bl$ref_clinical_allcn == 1
train_clin3 <- bl[clin_mask_all3, ]
cat(sprintf("\nFitting Clinical All-CN benchmark model (N=%d)...\n", nrow(train_clin3)))
for (roi in ROIS) {
  prod_models_clin[[roi]] <- fit_gamlss_one(train_clin3, roi, fam_name = best_fam_by_roi[[roi]], use_re = TRUE, use_etiv = TRUE)
}

# ==============================================================================
# PART 2: ZERO-CIRCULARITY LOCO EXTERNAL VALIDATION (3 FOLDS x 10 SPLITS)
#         + PURIFIED vs CLINICAL HEAD-TO-HEAD COMPARISON
# ==============================================================================
cat("\n=== PART 2: ZERO-CIRCULARITY LOCO EXTERNAL VALIDATION (3 COHORTS x 10 SPLITS) ===\n")
loco_cal_rows <- list()
purif_cmp_rows <- list()
loco_oos_z <- data.table(
  cohort = bl$cohort, participant_id = bl$participant_id, visit = bl$visit
)

for (test_coh in c("ADNI", "MCSA", "HABS-HD")) {
  cat(sprintf("\n--- LOCO Fold: Held-out = %s ---\n", test_coh))
  tr_pure <- bl[bl$cohort %in% setdiff(c("ADNI", "MCSA", "HABS-HD"), test_coh) & bl$ref_cl20_12m == 1, ]
  tr_clin <- bl[bl$cohort %in% setdiff(c("ADNI", "MCSA", "HABS-HD"), test_coh) & bl$ref_clinical_allcn == 1, ]
  te_all  <- bl[bl$cohort == test_coh & bl$qc_pass_mri == 1, ]
  te_ref_idx <- which(te_all$ref_cl20_12m == 1)
  te_clin_idx <- which(te_all$ref_clinical_allcn == 1)

  # Pre-generate 10 stratified 50/50 splits on held-out Aβ− CN (for pure) and clinical CN (for clinical)
  splits_pure <- lapply(1:10, function(s) stratified_half_split(te_all[te_ref_idx, ], seed = 1000 + s))
  splits_clin <- lapply(1:10, function(s) stratified_half_split(te_all[te_clin_idx, ], seed = 2000 + s))

  for (roi in ROIS) {
    fn <- best_fam_by_roi[[roi]]
    mod_p <- fit_gamlss_one(tr_pure, roi, fam_name = fn, use_re = TRUE, use_etiv = TRUE)
    mod_c <- fit_gamlss_one(tr_clin, roi, fam_name = fn, use_re = TRUE, use_etiv = TRUE)
    if (is.null(mod_p) || is.null(mod_c)) next

    # 2-fold out-of-sample cross-fit on split 1 so EVERY subject in test_coh gets zero-leakage LOCO z!
    s1_cal_pos  <- te_ref_idx[splits_pure[[1]]]
    s1_eval_pos <- te_ref_idx[!splits_pure[[1]]]
    tr_p_foldA <- fit_site_transfer(mod_p, te_all[s1_cal_pos, ], roi)
    tr_p_foldB <- fit_site_transfer(mod_p, te_all[s1_eval_pos, ], roi)
    sc_p_A <- score_with_transfer(mod_p, te_all, roi, transfer = tr_p_foldA)
    sc_p_B <- score_with_transfer(mod_p, te_all, roi, transfer = tr_p_foldB)
    # Non-cal subjects use foldA transfer; cal subjects use foldB transfer -> 100% OOS!
    z_p_oos <- sc_p_A$z
    z_p_oos[s1_cal_pos] <- sc_p_B$z[s1_cal_pos]

    # Same 2-fold OOS cross-fit for clinical model (calibrated on clinical All-CN!)
    c1_cal_pos  <- te_clin_idx[splits_clin[[1]]]
    c1_eval_pos <- te_clin_idx[!splits_clin[[1]]]
    tr_c_foldA <- fit_site_transfer(mod_c, te_all[c1_cal_pos, ], roi)
    tr_c_foldB <- fit_site_transfer(mod_c, te_all[c1_eval_pos, ], roi)
    sc_c_A <- score_with_transfer(mod_c, te_all, roi, transfer = tr_c_foldA)
    sc_c_B <- score_with_transfer(mod_c, te_all, roi, transfer = tr_c_foldB)
    z_c_oos <- sc_c_A$z
    z_c_oos[c1_cal_pos] <- sc_c_B$z[c1_cal_pos]

    # Store LOCO OOS z into baseline table for downstream comparison
    bl_rows <- which(bl$cohort == test_coh & bl$qc_pass_mri == 1)
    loco_oos_z[bl_rows, (paste0("z_loco_pure_", roi)) := z_p_oos]
    loco_oos_z[bl_rows, (paste0("z_loco_clin_", roi)) := z_c_oos]

    # Evaluate 10 repeated 50/50 splits strictly on DISJOINT Evaluation Aβ− CN
    m_all <- sd_all <- lt5_all <- lt25_all <- numeric(10)
    m_70  <- sd_70  <- lt5_70  <- lt25_70  <- numeric(10)
    n_eval_all <- n_eval_70 <- integer(10)

    for (k in 1:10) {
      cal_i  <- te_ref_idx[splits_pure[[k]]]
      eval_i <- te_ref_idx[!splits_pure[[k]]]
      tr_k   <- fit_site_transfer(mod_p, te_all[cal_i, ], roi)
      sc_k   <- score_with_transfer(mod_p, te_all[eval_i, ], roi, transfer = tr_k)
      zk     <- sc_k$z
      agek   <- te_all$age_c[eval_i]
      n_eval_all[k] <- sum(is.finite(zk))
      m_all[k]    <- mean(zk, na.rm = TRUE)
      sd_all[k]   <- sd(zk, na.rm = TRUE)
      lt5_all[k]  <- mean(zk < qnorm(0.05), na.rm = TRUE) * 100
      lt25_all[k] <- mean(zk < qnorm(0.025), na.rm = TRUE) * 100

      ok70 <- which(agek >= 70 & is.finite(zk))
      n_eval_70[k] <- length(ok70)
      if (length(ok70) >= 5) {
        m_70[k]    <- mean(zk[ok70])
        sd_70[k]   <- sd(zk[ok70])
        lt5_70[k]  <- mean(zk[ok70] < qnorm(0.05)) * 100
        lt25_70[k] <- mean(zk[ok70] < qnorm(0.025)) * 100
      } else {
        m_70[k] <- sd_70[k] <- lt5_70[k] <- lt25_70[k] <- NA_real_
      }
    }
    loco_cal_rows[[length(loco_cal_rows) + 1]] <- data.frame(
      heldout_cohort = test_coh, roi = roi, family = fn,
      n_eval_all = round(mean(n_eval_all)),
      eval_z_mean = round(mean(m_all), 4), eval_z_mean_sd = round(sd(m_all), 4),
      eval_z_sd = round(mean(sd_all), 4), eval_z_sd_sd = round(sd(sd_all), 4),
      eval_lt5_pct = round(mean(lt5_all), 2), eval_lt5_sd = round(sd(lt5_all), 2),
      eval_lt2_5_pct = round(mean(lt25_all), 2), eval_lt2_5_sd = round(sd(lt25_all), 2),
      n_eval_ge70 = round(mean(n_eval_70)),
      eval70_z_mean = round(mean(m_70, na.rm = TRUE), 4),
      eval70_z_sd = round(mean(sd_70, na.rm = TRUE), 4),
      eval70_lt5_pct = round(mean(lt5_70, na.rm = TRUE), 2),
      eval70_lt2_5_pct = round(mean(lt25_70, na.rm = TRUE), 2)
    )

    # Head-to-head Purified vs Clinical OOS z-shift & McNemar <5% / <2.5% detection
    sub_groups <- list(
      "CN_ge70_Apos" = which(te_all$is_cn == TRUE & te_all$age_c >= 70 & te_all$ab_pos_cl20_12m == 1),
      "CN_ge70_Aneg" = which(te_all$is_cn == TRUE & te_all$age_c >= 70 & te_all$ab_pos_cl20_12m == 0),
      "CN_All_ATpos" = which(te_all$is_cn == TRUE & te_all$at_group_cl20_12m == "A+T+"),
      "MCI_ge70"     = which(te_all$dx_3cat == "MCI" & te_all$age_c >= 70),
      "Dementia_All" = which(te_all$dx_3cat == "Dementia")
    )
    for (gn in names(sub_groups)) {
      idx <- sub_groups[[gn]]
      zp <- z_p_oos[idx]; zc <- z_c_oos[idx]
      ok <- is.finite(zp) & is.finite(zc)
      if (sum(ok) < 10) next
      zp <- zp[ok]; zc <- zc[ok]
      dz <- zp - zc
      p_wt <- tryCatch(wilcox.test(zp, zc, paired = TRUE)$p.value, error = function(e) NA_real_)
      b5_p <- zp < qnorm(0.05); b5_c <- zc < qnorm(0.05)
      b25_p <- zp < qnorm(0.025); b25_c <- zc < qnorm(0.025)
      mcn5 <- tryCatch(mcnemar.test(table(factor(b5_p, c(FALSE, TRUE)), factor(b5_c, c(FALSE, TRUE))))$p.value, error = function(e) NA_real_)
      mcn25 <- tryCatch(mcnemar.test(table(factor(b25_p, c(FALSE, TRUE)), factor(b25_c, c(FALSE, TRUE))))$p.value, error = function(e) NA_real_)
      purif_cmp_rows[[length(purif_cmp_rows) + 1]] <- data.frame(
        heldout_cohort = test_coh, subgroup = gn, roi = roi, n = length(zp),
        z_pure_mean = round(mean(zp), 4), z_clin_mean = round(mean(zc), 4),
        delta_z_mean = round(mean(dz), 4), wilcox_p = p_wt,
        lt5_pure_pct = round(mean(b5_p) * 100, 2), lt5_clin_pct = round(mean(b5_c) * 100, 2),
        lt5_gain_pp = round((mean(b5_p) - mean(b5_c)) * 100, 2), mcnemar_p5 = mcn5,
        lt2_5_pure_pct = round(mean(b25_p) * 100, 2), lt2_5_clin_pct = round(mean(b25_c) * 100, 2),
        lt2_5_gain_pp = round((mean(b25_p) - mean(b25_c)) * 100, 2), mcnemar_p25 = mcn25
      )
    }
  }
}

# ==============================================================================
# PART 3: THREE-COHORT PRODUCTION SCORING (13,353 MRI SCANS) + D_z & CENTILE CMD
# ==============================================================================
cat("
=== PART 3: THREE-COHORT PRODUCTION SCORING (13,353 SCANS) ===
")

# Build full scan-level normative score table
norm_scores <- scans[, .(cohort, participant_id, visit, is_baseline_mri, years_from_bl_mri, age_at_mri, female, eTIV_mm3, dx_3cat, is_cn, qc_pass_mri, scanner_group, site_scanner)]

# Save fitted trajectory curves (age 30..95, sex=0/1, eTIV_z=0) for Pure vs Clinical Fig 2A
grid_age <- expand.grid(age_c = seq(30, 95, by = 0.5), female = c(0, 1))
grid_age$eTIV_z <- 0
grid_age$scanner_group <- factor("HABSHD_Vida1")
grid_age <- add_age_basis(grid_age)
traj_rows <- list()

for (roi in ROIS) {
  mod_p <- prod_models_pure[[roi]]
  mod_c <- prod_models_clin[[roi]]

  # Trajectory curves (average across sex or by sex)
  for (m_type in c("Purified_Aneg", "Clinical_AllCN")) {
    mm <- if (m_type == "Purified_Aneg") mod_p else mod_c
    et_g <- predict_eta(mm, grid_age, use_known_re = FALSE)
    mu_g <- make.link(mm$mu_link)$linkinv(et_g$eta_mu)
    sg_g <- make.link(mm$sigma_link)$linkinv(et_g$eta_sg)
    traj_rows[[length(traj_rows) + 1]] <- data.frame(
      model_type = m_type, roi = roi, age = grid_age$age_c, female = grid_age$female,
      q025 = eval_quantile(0.025, mu_g, sg_g, mm$nu, mm$tau, mm$fam),
      q05  = eval_quantile(0.05,  mu_g, sg_g, mm$nu, mm$tau, mm$fam),
      q25  = eval_quantile(0.25,  mu_g, sg_g, mm$nu, mm$tau, mm$fam),
      q50  = eval_quantile(0.50,  mu_g, sg_g, mm$nu, mm$tau, mm$fam),
      q75  = eval_quantile(0.75,  mu_g, sg_g, mm$nu, mm$tau, mm$fam),
      q95  = eval_quantile(0.95,  mu_g, sg_g, mm$nu, mm$tau, mm$fam)
    )
  }

  # Score ADNI, MCSA, HABS-HD scans using production model (with known scanner_group random intercepts)
  idx_3coh <- which(scans$cohort %in% c("ADNI", "MCSA", "HABS-HD"))
  sc_3p <- score_with_transfer(mod_p, scans[idx_3coh, ], roi, transfer = NULL, use_known_re = TRUE)
  sc_3c <- score_with_transfer(mod_c, scans[idx_3coh, ], roi, transfer = NULL, use_known_re = TRUE)

  # Write into 3-cohort scan-level normative table
  z_full_p <- rep(NA_real_, nrow(scans))
  c_full_p <- rep(NA_real_, nrow(scans))
  z_full_c <- rep(NA_real_, nrow(scans))
  z_full_p[idx_3coh] <- sc_3p$z; c_full_p[idx_3coh] <- sc_3p$centile; z_full_c[idx_3coh] <- sc_3c$z

  norm_scores[, (paste0("z_", roi)) := round(z_full_p, 5)]
  norm_scores[, (paste0("centile_", roi)) := round(c_full_p, 4)]
  norm_scores[, (paste0("z_clin_", roi)) := round(z_full_c, 5)]
}

# Derived dual-axis indices: Δz(Head - Tail), z-space Mahalanobis D_z, centile-space CMD
norm_scores[, dZ_CA1SubHead_minus_Tail := z_CA1_Sub_head - z_Hippocampal_tail]
norm_scores[, dZ_WholeHead_minus_Body  := z_Whole_head - z_Whole_body]
norm_scores[, dZ_WholeHead_minus_Tail  := z_Whole_head - z_Hippocampal_tail]

# Estimate reference mean & covariance strictly on 3-cohort baseline Aβ− CN
ref_scan_idx <- which(scans$cohort %in% c("ADNI", "MCSA", "HABS-HD") & scans$ref_cl20_12m == 1)
Z_mat <- as.matrix(norm_scores[, paste0("z_", MD_ROIS), with = FALSE])
C_mat <- as.matrix(norm_scores[, paste0("centile_", MD_ROIS), with = FALSE]) / 100.0
mu_z <- colMeans(Z_mat[ref_scan_idx, ], na.rm = TRUE)
S_z  <- cov(Z_mat[ref_scan_idx, ], use = "complete.obs")
mu_c <- colMeans(C_mat[ref_scan_idx, ], na.rm = TRUE)
S_c  <- cov(C_mat[ref_scan_idx, ], use = "complete.obs")

ok_md <- complete.cases(Z_mat)
Dz_vec <- rep(NA_real_, nrow(norm_scores))
CMD_vec <- rep(NA_real_, nrow(norm_scores))
Dz_vec[ok_md]  <- sqrt(mahalanobis(Z_mat[ok_md, ], center = mu_z, cov = S_z))
CMD_vec[ok_md] <- sqrt(mahalanobis(C_mat[ok_md, ], center = mu_c, cov = S_c))
norm_scores[, D_z_7mod := round(Dz_vec, 5)]
norm_scores[, CMD_centile_7mod := round(CMD_vec, 5)]

# Also compute LOCO out-of-sample HABS-HD Tri-Ethnic Fairness (White / Black / Hispanic)
cat("\n=== PART 4: HABS-HD TRI-ETHNIC CALIBRATION FAIRNESS (LOCO OUT-OF-SAMPLE) ===\n")
hd_oos <- merge(
  bl[cohort == "HABS-HD" & ref_cl20_12m == 1, .(cohort, participant_id, visit, age_at_mri, eth_group)],
  loco_oos_z[cohort == "HABS-HD"],
  by = c("cohort", "participant_id", "visit")
)
eth_rows <- list()
for (eth in c("White", "Black", "Hispanic")) {
  for (age_grp in c("AllAge", "Age_ge70")) {
    sub <- if (age_grp == "AllAge") hd_oos[eth_group == eth] else hd_oos[eth_group == eth & age_at_mri >= 70]
    for (roi in c("Whole_hippocampus", "Whole_head", "Whole_body", "Hippocampal_tail", "CA1_Sub_head", "CA1_Sub_body", "Presubiculum_head", "CA4_DG_body")) {
      zv <- sub[[paste0("z_loco_pure_", roi)]]
      zv <- zv[is.finite(zv)]
      n <- length(zv)
      if (n < 5) next
      k5 <- sum(zv < qnorm(0.05)); k25 <- sum(zv < qnorm(0.025))
      ci5 <- binom.test(k5, n)$conf.int * 100
      ci25 <- binom.test(k25, n)$conf.int * 100
      eth_rows[[length(eth_rows) + 1]] <- data.frame(
        eth_group = eth, age_subset = age_grp, roi = roi, n = n,
        z_mean = round(mean(zv), 4), z_sd = round(sd(zv), 4),
        lt5_pct = round(k5 / n * 100, 2), lt5_ci_lo = round(ci5[1], 1), lt5_ci_hi = round(ci5[2], 1),
        lt2_5_pct = round(k25 / n * 100, 2), lt2_5_ci_lo = round(ci25[1], 1), lt2_5_ci_hi = round(ci25[2], 1)
      )
    }
  }
}

# Save all Aim 1 primary outputs
loco_cal_df  <- rbindlist(loco_cal_rows)
purif_cmp_df <- rbindlist(purif_cmp_rows)
traj_df      <- rbindlist(traj_rows)
eth_df       <- rbindlist(eth_rows)

fwrite(loco_cal_df,  file.path(OUT_DIR, "aim1_loco_calibration_summary.csv"))
fwrite(purif_cmp_df, file.path(OUT_DIR, "aim1_purified_vs_clinical_comparison.csv"))
fwrite(traj_df,      file.path(OUT_DIR, "aim1_normative_trajectories_grid.csv"))
fwrite(eth_df,       file.path(OUT_DIR, "aim1_habshd_triethnic_fairness.csv"))
fwrite(norm_scores,  file.path(OUT_DIR, "harmonized_normative_scores_scanlevel.csv"))
fwrite(loco_oos_z,   file.path(OUT_DIR, "harmonized_loco_oos_baseline_z.csv"))
saveRDS(list(pure = prod_models_pure, clin = prod_models_clin, etiv_mean = etiv_mean, etiv_sd = etiv_sd,
             md_rois = MD_ROIS, mu_z = mu_z, S_z = S_z, mu_c = mu_c, S_c = S_c),
        file.path(OUT_DIR, "aim1_gamlss_production_models.rds"))

# Print crisp highlights
cat("\n--- LOCO ZERO-CIRCULARITY CALIBRATION (Selected Core Dual-Axis ROIs) ---\n")
print(loco_cal_df[roi %in% c("Whole_hippocampus", "Whole_head", "Whole_body", "Hippocampal_tail", "CA1_Sub_head", "CA1_Sub_body"),
                  .(heldout_cohort, roi, n_eval_all, eval_z_mean, eval_z_sd, eval_lt5_pct, eval_lt2_5_pct, n_eval_ge70, eval70_z_mean, eval70_lt5_pct)])

cat("\n--- PURIFIED (Aβ−) vs CLINICAL (All-CN) HEAD-TO-HEAD IN >=70 YR Aβ+ CN & MCI ---\n")
print(purif_cmp_df[subgroup %in% c("CN_ge70_Apos", "CN_All_ATpos", "MCI_ge70") &
                   roi %in% c("Whole_hippocampus", "Whole_body", "Hippocampal_tail", "CA1_Sub_head", "CA1_Sub_body"),
                   .(heldout_cohort, subgroup, roi, n, z_pure_mean, z_clin_mean, delta_z_mean, lt5_pure_pct, lt5_clin_pct, lt5_gain_pp, mcnemar_p5)])

cat("\n--- HABS-HD TRI-ETHNIC FAIRNESS (LOCO OOS, Whole_hippocampus & CA1_Sub_body) ---\n")
print(eth_df[roi %in% c("Whole_hippocampus", "CA1_Sub_body")])

cat("\nStep 05a completed cleanly!\n")
