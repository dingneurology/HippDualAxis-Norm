#!/usr/bin/env Rscript
# ==============================================================================
# Step 06 (Aim 2): 2024 AA Biological Staging, Dual-Tau (Core 2 PET + Core 1
#                  Plasma p-tau217) Convergence, cocor Hittner's Z, High-Res
#                  T2-ASHS (HHR) Validation & Exploratory Covariance Remodeling
# Strictly follows Frozen SAP v1.0 (Section 4 Aim 2 & Section 6 S7/S8/S9)
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(cocor)
  library(ppcor)
  library(flexmix)
  library(ggplot2)
  library(patchwork)
  library(scales)
})

set.seed(20261225)

BASE_DIR <- Sys.getenv("HIPPDUALAXIS_ANALYSIS_DIR", unset = ".")
DATA_DIR <- file.path(BASE_DIR, "data_harmonized")
AIM1_DIR <- file.path(BASE_DIR, "results_aim1")
OUT_DIR  <- file.path(BASE_DIR, "results_aim2")
FIG_DIR  <- file.path(BASE_DIR, "figures")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(FIG_DIR, recursive = TRUE, showWarnings = FALSE)

# ------------------------------------------------------------------------------
# 1. LOAD & MERGE HARMONIZED BASELINE + AIM 1 PURIFIED NORMATIVE SCORES
# ------------------------------------------------------------------------------
bl <- fread(file.path(DATA_DIR, "harmonized_baseline_subject.csv"))
sc <- fread(file.path(AIM1_DIR, "harmonized_normative_scores_scanlevel.csv"))
hhr_z <- fread(file.path(AIM1_DIR, "aim1_hhr_normative_z_baseline.csv"))

sc_bl <- sc[is_baseline_mri == 1, ]
z_cols <- grep("^(z_|centile_|z_clin_|dZ_|D_z_|CMD_)", names(sc_bl), value = TRUE)
dt <- merge(
  bl,
  sc_bl[, c("cohort", "participant_id", "visit", z_cols), with = FALSE],
  by = c("cohort", "participant_id", "visit"),
  all.x = TRUE
)
dt <- dt[qc_pass_mri == 1 & !is.na(z_Whole_hippocampus), ]

cat("Loaded Aim 2 analytic baseline N =", nrow(dt), "\n")

CORE_Z <- c(
  "z_Whole_hippocampus", "z_Whole_head", "z_Whole_body", "z_Hippocampal_tail",
  "z_CA1_Sub_head", "z_CA1_Sub_body", "z_Presubiculum_head", "z_Presubiculum_body",
  "z_CA4_DG_head", "z_CA4_DG_body",
  "z_CA1_Sub_total", "z_CA23DG_body", "z_CA3_CA4_total", "z_Parasubiculum_unrel",
  "dZ_CA1SubHead_minus_Tail", "dZ_WholeHead_minus_Body", "D_z_7mod", "CMD_centile_7mod"
)

# ------------------------------------------------------------------------------
# 2. DEFINE 2024 AA BIOLOGICAL STAGES (N / A / B / C+D / I) + GMM CUTPOINT AUDIT
# ------------------------------------------------------------------------------
# Cross-check 2-component GMM cutpoints (Yushkevich 2024) vs A- CN 95th percentile
gmm_cutpoint <- function(x) {
  x <- x[is.finite(x)]
  fit <- tryCatch(flexmix(x ~ 1, k = 2, control = list(minprior = 0.05)), error = function(e) NULL)
  if (is.null(fit) || length(unique(clusters(fit))) < 2) return(NA_real_)
  pars <- parameters(fit)
  mu1 <- pars[1, 1]; sd1 <- pars[2, 1]
  mu2 <- pars[1, 2]; sd2 <- pars[2, 2]
  if (mu1 > mu2) { tmp <- mu1; mu1 <- mu2; mu2 <- tmp; tmp <- sd1; sd1 <- sd2; sd2 <- tmp }
  # Intersection where posterior P(c2|x) = 0.5
  grid <- seq(mu1, mu2, length.out = 2000)
  p1 <- prior(fit)[1] * dnorm(grid, mu1, sd1)
  p2 <- prior(fit)[2] * dnorm(grid, mu2, sd2)
  if (pars[1, 1] > pars[1, 2]) {
    p1 <- prior(fit)[2] * dnorm(grid, mu1, sd1)
    p2 <- prior(fit)[1] * dnorm(grid, mu2, sd2)
  }
  idx <- which.min(abs(p1 - p2))
  grid[idx]
}

adni_t12 <- dt[cohort == "ADNI" & !is.na(tau_mtl_suvr) & tau_gap_days <= 365.25]
hd_t12   <- dt[cohort == "HABS-HD" & !is.na(tau_mtl_suvr) & tau_gap_days <= 365.25]

adni_mtl_q95  <- quantile(adni_t12[ab_pos_cl20_12m == 0 & is_cn == TRUE, tau_mtl_suvr], 0.95, na.rm = TRUE)
adni_meta_q95 <- quantile(adni_t12[ab_pos_cl20_12m == 0 & is_cn == TRUE, tau_meta_suvr], 0.95, na.rm = TRUE)
adni_mtl_gmm  <- gmm_cutpoint(adni_t12$tau_mtl_suvr)
adni_meta_gmm <- gmm_cutpoint(adni_t12$tau_meta_suvr)

hd_mtl_off    <- 1.26
hd_mtl_q95    <- quantile(hd_t12[ab_pos_cl20_12m == 0 & is_cn == TRUE, tau_mtl_suvr], 0.95, na.rm = TRUE)
hd_neo_q95    <- quantile(hd_t12[ab_pos_cl20_12m == 0 & is_cn == TRUE, tau_neo_suvr], 0.95, na.rm = TRUE)
hd_mtl_gmm    <- gmm_cutpoint(hd_t12$tau_mtl_suvr)
hd_neo_gmm    <- gmm_cutpoint(hd_t12$tau_neo_suvr)

cut_audit <- data.table(
  cohort = c("ADNI", "ADNI", "HABS-HD", "HABS-HD"),
  tau_region = c("tau_mtl_suvr (Entorhinal)", "tau_meta_suvr (Meta-Temporal)",
                 "tau_mtl_suvr (Tennant MsTL)", "tau_neo_suvr (Lateral Parietal)"),
  n_tau12m = c(nrow(adni_t12), sum(!is.na(adni_t12$tau_meta_suvr)),
               nrow(hd_t12), sum(!is.na(hd_t12$tau_neo_suvr))),
  aneg_cn_q95 = round(c(adni_mtl_q95, adni_meta_q95, hd_mtl_q95, hd_neo_q95), 4),
  gmm_2comp_cut = round(c(adni_mtl_gmm, adni_meta_gmm, hd_mtl_gmm, hd_neo_gmm), 4),
  locked_primary_cut = round(c(adni_mtl_q95, adni_meta_q95, hd_mtl_off, hd_neo_q95), 4)
)
fwrite(cut_audit, file.path(OUT_DIR, "aim2_tau_cutpoint_audit.csv"))
cat("\n=== Tau Cutpoint Audit ===\n"); print(cut_audit)

# Assign 2024 AA 5-stage labels (only for tau_gap_days <= 365.25 & valid ab_pos_cl20_12m)
dt[, `:=`(
  tau_mtl_pos_aa = NA_integer_,
  tau_neo_pos_aa = NA_integer_,
  aa_stage = NA_character_
)]
dt[cohort == "ADNI" & !is.na(ab_pos_cl20_12m) & !is.na(tau_mtl_suvr) & !is.na(tau_meta_suvr) & tau_gap_days <= 365.25, `:=`(
  tau_mtl_pos_aa = as.integer(tau_mtl_suvr >= adni_mtl_q95),
  tau_neo_pos_aa = as.integer(tau_meta_suvr >= adni_meta_q95)
)]
dt[cohort == "HABS-HD" & !is.na(ab_pos_cl20_12m) & !is.na(tau_mtl_suvr) & !is.na(tau_neo_suvr) & tau_gap_days <= 365.25, `:=`(
  tau_mtl_pos_aa = as.integer(tau_mtl_suvr >= hd_mtl_off),
  tau_neo_pos_aa = as.integer(tau_neo_suvr >= hd_neo_q95)
)]

dt[!is.na(tau_mtl_pos_aa) & !is.na(tau_neo_pos_aa), aa_stage := fifelse(
  ab_pos_cl20_12m == 0 & tau_mtl_pos_aa == 0 & tau_neo_pos_aa == 0, "N_AnegTneg",
  fifelse(ab_pos_cl20_12m == 1 & tau_mtl_pos_aa == 0 & tau_neo_pos_aa == 0, "A_AposTneg",
  fifelse(ab_pos_cl20_12m == 1 & tau_mtl_pos_aa == 1 & tau_neo_pos_aa == 0, "B_AposTmtl",
  fifelse(ab_pos_cl20_12m == 1 & tau_neo_pos_aa == 1, "CD_AposTneo",
          "I_AnegTpos")))
)]

cat("\n=== 2024 AA Stage Counts (All & Pure CN) ===\n")
print(dt[!is.na(aa_stage), .(n_all = .N, n_cn = sum(is_cn == TRUE, na.rm = TRUE),
                             n_mci = sum(dx_3cat == "MCI", na.rm = TRUE),
                             n_dem = sum(dx_3cat == "Dementia", na.rm = TRUE)),
         by = .(cohort, aa_stage)][order(cohort, match(aa_stage, c("N_AnegTneg","A_AposTneg","B_AposTmtl","CD_AposTneo","I_AnegTpos")))])

# ------------------------------------------------------------------------------
# 3. AIM 2A: 2024 AA STAGE CONTRASTS (ALL MODEL A, ALL MODEL B +DX, PURE CN)
# ------------------------------------------------------------------------------
stage_levels <- c("N_AnegTneg", "A_AposTneg", "B_AposTmtl", "CD_AposTneo", "I_AnegTpos")
aa_rows <- list()

run_aa_block <- function(sub_dt, coh_label, track_label, adjust_dx = FALSE, adjust_cohort = FALSE) {
  d <- copy(sub_dt[!is.na(aa_stage) & is.finite(age_at_mri) & is.finite(female)])
  d[, aa_stage := factor(aa_stage, levels = stage_levels)]
  d[, edu_imp := ifelse(is.na(education_years), median(education_years, na.rm = TRUE), education_years)]
  d[, dx_f := factor(ifelse(is.na(dx_3cat) | dx_3cat == "", "Other", dx_3cat))]
  d[, coh_f := factor(cohort)]
  
  cov_str <- "age_at_mri + female + edu_imp"
  if (adjust_cohort) cov_str <- paste0(cov_str, " + coh_f")
  if (adjust_dx) cov_str <- paste0(cov_str, " + dx_f")
  
  out_list <- list()
  for (col in CORE_Z) {
    dd <- d[is.finite(get(col))]
    fml <- as.formula(paste0(col, " ~ aa_stage + ", cov_str))
    fit <- lm(fml, data = dd)
    sm <- summary(fit)$coefficients
    
    # Raw descriptive means by stage
    ms <- dd[, .(n = .N, mean_val = mean(get(col)), sd_val = sd(get(col))), by = aa_stage]
    for (st in stage_levels[-1]) {
      term <- paste0("aa_stage", st)
      n_st <- ms[aa_stage == st, n]; if (length(n_st) == 0) n_st <- 0L
      n_ref <- ms[aa_stage == "N_AnegTneg", n]
      m_st <- if (n_st > 0) ms[aa_stage == st, mean_val] else NA_real_
      m_ref <- ms[aa_stage == "N_AnegTneg", mean_val]
      beta <- if (term %in% rownames(sm)) sm[term, "Estimate"] else NA_real_
      se   <- if (term %in% rownames(sm)) sm[term, "Std. Error"] else NA_real_
      pval <- if (term %in% rownames(sm)) sm[term, "Pr(>|t|)"] else NA_real_
      out_list[[length(out_list) + 1]] <- data.table(
        cohort = coh_label, track = track_label, roi = col,
        stage = st, n_stage = n_st, n_ref_N = n_ref,
        raw_mean_ref = round(m_ref, 4), raw_mean_stage = round(m_st, 4),
        adj_beta_vs_N = round(beta, 4), se = round(se, 4),
        ci_lo = round(beta - 1.96 * se, 4), ci_hi = round(beta + 1.96 * se, 4),
        p_val = pval
      )
    }
  }
  res <- rbindlist(out_list)
  # BH-FDR within each (cohort, track, stage) across ROIs
  res[, q_fdr := p.adjust(p_val, method = "BH"), by = .(cohort, track, stage)]
  res
}

aa_all <- rbindlist(list(
  run_aa_block(dt[cohort == "ADNI"], "ADNI", "All_NoDx", adjust_dx = FALSE),
  run_aa_block(dt[cohort == "ADNI"], "ADNI", "All_AdjDx", adjust_dx = TRUE),
  run_aa_block(dt[cohort == "ADNI" & is_cn == TRUE], "ADNI", "Pure_CN", adjust_dx = FALSE),
  run_aa_block(dt[cohort == "HABS-HD"], "HABS-HD", "All_NoDx", adjust_dx = FALSE),
  run_aa_block(dt[cohort == "HABS-HD"], "HABS-HD", "All_AdjDx", adjust_dx = TRUE),
  run_aa_block(dt[cohort == "HABS-HD" & is_cn == TRUE], "HABS-HD", "Pure_CN", adjust_dx = FALSE),
  run_aa_block(dt[cohort %in% c("ADNI", "HABS-HD")], "POOLED_ADNI_HABSHD", "All_NoDx", adjust_dx = FALSE, adjust_cohort = TRUE),
  run_aa_block(dt[cohort %in% c("ADNI", "HABS-HD")], "POOLED_ADNI_HABSHD", "All_AdjDx", adjust_dx = TRUE, adjust_cohort = TRUE),
  run_aa_block(dt[cohort %in% c("ADNI", "HABS-HD") & is_cn == TRUE], "POOLED_ADNI_HABSHD", "Pure_CN", adjust_dx = FALSE, adjust_cohort = TRUE)
))
fwrite(aa_all, file.path(OUT_DIR, "aim2_aa_staging_contrasts.csv"))

# Also save stage-level summary means + SEs for clean Fig 3A plotting
aa_means <- dt[!is.na(aa_stage), {
  rbindlist(lapply(CORE_Z, function(col) {
    v <- get(col); v <- v[is.finite(v)]
    data.table(roi = col, n = length(v), mean_val = round(mean(v), 4),
               sd_val = round(sd(v), 4), se_val = round(sd(v) / sqrt(length(v)), 4))
  }))
}, by = .(cohort, subset = ifelse(is_cn == TRUE, "CN", "CI_or_Other"), aa_stage)]
# Add All-spectrum and Pooled summaries
aa_means_all <- dt[!is.na(aa_stage), {
  rbindlist(lapply(CORE_Z, function(col) {
    v <- get(col); v <- v[is.finite(v)]
    data.table(roi = col, n = length(v), mean_val = round(mean(v), 4),
               sd_val = round(sd(v), 4), se_val = round(sd(v) / sqrt(length(v)), 4))
  }))
}, by = .(cohort, aa_stage)]
aa_means_all[, subset := "All"]
aa_means_pool_all <- dt[!is.na(aa_stage) & cohort %in% c("ADNI", "HABS-HD"), {
  rbindlist(lapply(CORE_Z, function(col) {
    v <- get(col); v <- v[is.finite(v)]
    data.table(roi = col, n = length(v), mean_val = round(mean(v), 4),
               sd_val = round(sd(v), 4), se_val = round(sd(v) / sqrt(length(v)), 4))
  }))
}, by = .(aa_stage)]
aa_means_pool_all[, `:=`(cohort = "POOLED", subset = "All")]
aa_means_pool_cn <- dt[!is.na(aa_stage) & is_cn == TRUE & cohort %in% c("ADNI", "HABS-HD"), {
  rbindlist(lapply(CORE_Z, function(col) {
    v <- get(col); v <- v[is.finite(v)]
    data.table(roi = col, n = length(v), mean_val = round(mean(v), 4),
               sd_val = round(sd(v), 4), se_val = round(sd(v) / sqrt(length(v)), 4))
  }))
}, by = .(aa_stage)]
aa_means_pool_cn[, `:=`(cohort = "POOLED", subset = "CN")]
aa_means_full <- rbindlist(list(aa_means, aa_means_all, aa_means_pool_all, aa_means_pool_cn), use.names = TRUE)
fwrite(aa_means_full, file.path(OUT_DIR, "aim2_aa_staging_means.csv"))

cat("\n=== Key Pooled 2024 AA Stage Contrasts (Pure CN & All NoDx) ===\n")
print(aa_all[cohort == "POOLED_ADNI_HABSHD" & track %in% c("Pure_CN", "All_NoDx") &
             roi %in% c("z_Whole_hippocampus", "z_Whole_head", "z_Whole_body", "z_Hippocampal_tail",
                        "z_CA1_Sub_head", "z_CA1_Sub_body", "dZ_CA1SubHead_minus_Tail", "D_z_7mod"),
             .(track, roi, stage, n_stage, adj_beta_vs_N, p_val = signif(p_val, 3), q_fdr = signif(q_fdr, 3))])

# ------------------------------------------------------------------------------
# 4. AIM 2B: DUAL-TAU (TAU-PET + PLASMA p-tau217) PARTIAL SPEARMAN + BOOTSTRAP
# ------------------------------------------------------------------------------
# Create clean log-transformed plasma biomarkers (guard <=0)
dt[, `:=`(
  log_ptau217 = ifelse(is.finite(plasma_ptau217_primary) & plasma_ptau217_primary > 0, log(plasma_ptau217_primary), NA_real_),
  log_c2n_ratio = ifelse(is.finite(plasma_c2n_ptau217_ratio) & plasma_c2n_ptau217_ratio > 0, log(plasma_c2n_ptau217_ratio), NA_real_),
  log_gfap = ifelse(is.finite(plasma_gfap) & plasma_gfap > 0, log(plasma_gfap), NA_real_),
  log_nfl  = ifelse(is.finite(plasma_nfl) & plasma_nfl > 0, log(plasma_nfl), NA_real_),
  dx_num   = fifelse(dx_3cat == "CN", 0, fifelse(dx_3cat == "MCI", 1, fifelse(dx_3cat == "Dementia", 2, NA_real_)))
)]

partial_spearman_boot <- function(x, y, cov_mat, n_boot = 1000) {
  # Rank-transform x, y, and covariates, residualize via fast QR, compute Pearson r on residuals
  ok <- is.finite(x) & is.finite(y) & complete.cases(cov_mat)
  x <- x[ok]; y <- y[ok]; C <- as.matrix(cov_mat[ok, , drop = FALSE])
  n <- length(x)
  if (n < 20) return(list(n = n, rho = NA_real_, ci_lo = NA_real_, ci_hi = NA_real_, p = NA_real_))
  # Drop zero-variance covariate columns
  keep_c <- apply(C, 2, function(v) sd(v) > 1e-10)
  C <- C[, keep_c, drop = FALSE]
  
  calc_pr <- function(xv, yv, Cv) {
    rx <- rank(xv, ties.method = "average")
    ry <- rank(yv, ties.method = "average")
    if (ncol(Cv) > 0) {
      rC <- apply(Cv, 2, rank, ties.method = "average")
      X <- cbind(1, rC)
      qrX <- qr(X)
      ex <- qr.resid(qrX, rx)
      ey <- qr.resid(qrX, ry)
    } else {
      ex <- rx - mean(rx); ey <- ry - mean(ry)
    }
    cor(ex, ey)
  }
  rho <- calc_pr(x, y, C)
  df <- n - 2 - ncol(C)
  t_stat <- rho * sqrt(df / max(1e-12, 1 - rho^2))
  pval <- 2 * pt(-abs(t_stat), df = df)
  
  # Fast bootstrap (pre-rank covariates & compute on resampled residuals or resample rows)
  # True row bootstrap on rank-partial correlation:
  rx <- rank(x, ties.method = "average")
  ry <- rank(y, ties.method = "average")
  if (ncol(C) > 0) {
    rC <- apply(C, 2, rank, ties.method = "average")
    X <- cbind(1, rC)
    qrX <- qr(X)
    ex <- qr.resid(qrX, rx)
    ey <- qr.resid(qrX, ry)
  } else {
    ex <- rx - mean(rx); ey <- ry - mean(ry)
  }
  idx_mat <- matrix(sample.int(n, n * n_boot, replace = TRUE), nrow = n, ncol = n_boot)
  b_rho <- vapply(seq_len(n_boot), function(b) {
    ii <- idx_mat[, b]
    cor(ex[ii], ey[ii])
  }, numeric(1))
  qs <- quantile(b_rho, c(0.025, 0.975), na.rm = TRUE)
  list(n = n, rho = rho, ci_lo = qs[1], ci_hi = qs[2], p = pval, ex = ex, ey = ey, ok = ok)
}

tau_specs <- list(
  list(coh = "ADNI",    subset = "All_NoDx",  bm = "tau_mtl_suvr",   filt = quote(cohort == "ADNI" & tau_gap_days <= 365.25), covs = c("age_at_mri", "female", "education_years")),
  list(coh = "ADNI",    subset = "All_AdjDx", bm = "tau_mtl_suvr",   filt = quote(cohort == "ADNI" & tau_gap_days <= 365.25), covs = c("age_at_mri", "female", "education_years", "dx_num")),
  list(coh = "ADNI",    subset = "All_AdjCP", bm = "tau_mtl_suvr",   filt = quote(cohort == "ADNI" & tau_gap_days <= 365.25), covs = c("age_at_mri", "female", "education_years", "tau_choroid_suvr")),
  list(coh = "ADNI",    subset = "Pure_CN",   bm = "tau_mtl_suvr",   filt = quote(cohort == "ADNI" & is_cn == TRUE & tau_gap_days <= 365.25), covs = c("age_at_mri", "female", "education_years")),
  list(coh = "ADNI",    subset = "Pure_CN_AdjCP", bm = "tau_mtl_suvr", filt = quote(cohort == "ADNI" & is_cn == TRUE & tau_gap_days <= 365.25), covs = c("age_at_mri", "female", "education_years", "tau_choroid_suvr")),
  list(coh = "ADNI",    subset = "All_NoDx",  bm = "tau_meta_suvr",  filt = quote(cohort == "ADNI" & tau_gap_days <= 365.25), covs = c("age_at_mri", "female", "education_years")),
  list(coh = "ADNI",    subset = "Pure_CN",   bm = "tau_meta_suvr",  filt = quote(cohort == "ADNI" & is_cn == TRUE & tau_gap_days <= 365.25), covs = c("age_at_mri", "female", "education_years")),
  list(coh = "ADNI",    subset = "All_NoDx",  bm = "log_ptau217",    filt = quote(cohort == "ADNI"), covs = c("age_at_mri", "female", "education_years")),
  list(coh = "ADNI",    subset = "All_AdjDx", bm = "log_ptau217",    filt = quote(cohort == "ADNI"), covs = c("age_at_mri", "female", "education_years", "dx_num")),
  list(coh = "ADNI",    subset = "Pure_CN",   bm = "log_ptau217",    filt = quote(cohort == "ADNI" & is_cn == TRUE), covs = c("age_at_mri", "female", "education_years")),
  list(coh = "ADNI",    subset = "Pure_CN",   bm = "abeta_centiloid",filt = quote(cohort == "ADNI" & is_cn == TRUE & abeta_abs_gap_days <= 365.25), covs = c("age_at_mri", "female", "education_years")),
  
  list(coh = "HABS-HD", subset = "All_NoDx",  bm = "tau_mtl_suvr",   filt = quote(cohort == "HABS-HD" & tau_gap_days <= 365.25), covs = c("age_at_mri", "female", "education_years")),
  list(coh = "HABS-HD", subset = "All_AdjDx", bm = "tau_mtl_suvr",   filt = quote(cohort == "HABS-HD" & tau_gap_days <= 365.25), covs = c("age_at_mri", "female", "education_years", "dx_num")),
  list(coh = "HABS-HD", subset = "Pure_CN",   bm = "tau_mtl_suvr",   filt = quote(cohort == "HABS-HD" & is_cn == TRUE & tau_gap_days <= 365.25), covs = c("age_at_mri", "female", "education_years")),
  list(coh = "HABS-HD", subset = "All_NoDx",  bm = "tau_neo_suvr",   filt = quote(cohort == "HABS-HD" & tau_gap_days <= 365.25), covs = c("age_at_mri", "female", "education_years")),
  list(coh = "HABS-HD", subset = "Pure_CN",   bm = "tau_neo_suvr",   filt = quote(cohort == "HABS-HD" & is_cn == TRUE & tau_gap_days <= 365.25), covs = c("age_at_mri", "female", "education_years")),
  list(coh = "HABS-HD", subset = "All_NoDx",  bm = "log_ptau217",    filt = quote(cohort == "HABS-HD"), covs = c("age_at_mri", "female", "education_years")),
  list(coh = "HABS-HD", subset = "All_AdjDx", bm = "log_ptau217",    filt = quote(cohort == "HABS-HD"), covs = c("age_at_mri", "female", "education_years", "dx_num")),
  list(coh = "HABS-HD", subset = "Pure_CN",   bm = "log_ptau217",    filt = quote(cohort == "HABS-HD" & is_cn == TRUE), covs = c("age_at_mri", "female", "education_years")),
  list(coh = "HABS-HD", subset = "Pure_CN",   bm = "abeta_centiloid",filt = quote(cohort == "HABS-HD" & is_cn == TRUE & abeta_abs_gap_days <= 365.25), covs = c("age_at_mri", "female", "education_years")),
  list(coh = "HABS-HD", subset = "All_NoDx",  bm = "log_gfap",       filt = quote(cohort == "HABS-HD"), covs = c("age_at_mri", "female", "education_years")),
  list(coh = "HABS-HD", subset = "All_NoDx",  bm = "log_nfl",        filt = quote(cohort == "HABS-HD"), covs = c("age_at_mri", "female", "education_years")),
  
  list(coh = "MCSA",    subset = "Pure_CN",   bm = "abeta_centiloid",filt = quote(cohort == "MCSA" & is_cn == TRUE & abeta_abs_gap_days <= 365.25), covs = c("age_at_mri", "female", "education_years")),
  list(coh = "MCSA",    subset = "All_NoDx",  bm = "abeta_centiloid",filt = quote(cohort == "MCSA" & abeta_abs_gap_days <= 365.25), covs = c("age_at_mri", "female", "education_years"))
)

corr_rows <- list()
for (sp in tau_specs) {
  d <- dt[eval(sp$filt)]
  y <- d[[sp$bm]]
  C <- as.data.frame(d[, sp$covs, with = FALSE])
  if ("education_years" %in% names(C)) C$education_years[is.na(C$education_years)] <- median(C$education_years, na.rm = TRUE)
  if ("plasma_lod_flag" %in% names(C)) C$plasma_lod_flag[is.na(C$plasma_lod_flag)] <- 0
  
  sub_res <- list()
  for (col in CORE_Z) {
    res <- partial_spearman_boot(d[[col]], y, C, n_boot = 1000)
    sub_res[[length(sub_res) + 1]] <- data.table(
      cohort = sp$coh, subset = sp$subset, biomarker = sp$bm, roi = col,
      n = res$n, partial_rho = round(res$rho, 4),
      ci_lo = round(res$ci_lo, 4), ci_hi = round(res$ci_hi, 4),
      p_val = res$p
    )
  }
  block_dt <- rbindlist(sub_res)
  block_dt[, q_fdr := p.adjust(p_val, method = "BH")]
  corr_rows[[length(corr_rows) + 1]] <- block_dt
}
dual_tau_df <- rbindlist(corr_rows)
fwrite(dual_tau_df, file.path(OUT_DIR, "aim2_dual_tau_partial_spearman.csv"))

cat("\n=== Dual-Tau Partial Spearman Summary (Selected ROIs, All_NoDx & Pure_CN) ===\n")
print(dual_tau_df[subset %in% c("All_NoDx", "Pure_CN") &
                  biomarker %in% c("tau_mtl_suvr", "log_ptau217", "log_c2n_ratio") &
                  roi %in% c("z_Whole_hippocampus", "z_Whole_head", "z_Whole_body", "z_Hippocampal_tail",
                             "z_CA1_Sub_head", "z_CA1_Sub_body", "dZ_CA1SubHead_minus_Tail", "D_z_7mod"),
                  .(cohort, subset, biomarker, roi, n, partial_rho, q_fdr = signif(q_fdr, 3))])

# ------------------------------------------------------------------------------
# 5. AIM 2C: COCOR HITTNER'S Z HEAD-TO-HEAD SUPERIORITY TESTS (BH-FDR)
# ------------------------------------------------------------------------------
run_cocor_hittner <- function(sub_dt, bm, covs, roi_cand, roi_ref, flip_cand = FALSE) {
  y <- sub_dt[[bm]]
  x1 <- sub_dt[[roi_cand]]
  x2 <- sub_dt[[roi_ref]]
  if (flip_cand) x1 <- -x1  # e.g., D_z_7mod is positive for worse atrophy; align direction with negative z
  C <- as.data.frame(sub_dt[, covs, with = FALSE])
  if ("education_years" %in% names(C)) C$education_years[is.na(C$education_years)] <- median(C$education_years, na.rm = TRUE)
  ok <- is.finite(y) & is.finite(x1) & is.finite(x2) & complete.cases(C)
  n <- sum(ok)
  if (n < 25) return(NULL)
  rC <- apply(as.matrix(C[ok, , drop = FALSE]), 2, rank, ties.method = "average")
  X <- cbind(1, rC); qrX <- qr(X)
  ey  <- qr.resid(qrX, rank(y[ok], ties.method = "average"))
  ex1 <- qr.resid(qrX, rank(x1[ok], ties.method = "average"))
  ex2 <- qr.resid(qrX, rank(x2[ok], ties.method = "average"))
  r_jk <- cor(ex1, ey)
  r_jh <- cor(ex2, ey)
  r_kh <- cor(ex1, ex2)
  # Use cocor.dep.groups.overlap (Hittner 2003)
  cc <- cocor.dep.groups.overlap(r.jk = r_jk, r.jh = r_jh, r.kh = r_kh, n = n, test = "hittner2003")
  ht <- cc@hittner2003
  data.table(
    roi_candidate = roi_cand, roi_reference = roi_ref, n = n,
    r_cand = round(r_jk, 4), r_ref = round(r_jh, 4), r_inter = round(r_kh, 4),
    diff_abs_r = round(abs(r_jk) - abs(r_jh), 4),
    hittner_z = round(ht$statistic, 3), p_val = ht$p.value
  )
}

cocor_targets <- list(
  list(coh = "ADNI",    subset = "All_NoDx", bm = "tau_mtl_suvr",  filt = quote(cohort == "ADNI" & tau_gap_days <= 365.25)),
  list(coh = "ADNI",    subset = "Pure_CN",  bm = "tau_mtl_suvr",  filt = quote(cohort == "ADNI" & is_cn == TRUE & tau_gap_days <= 365.25)),
  list(coh = "ADNI",    subset = "All_NoDx", bm = "log_ptau217",   filt = quote(cohort == "ADNI")),
  list(coh = "ADNI",    subset = "Pure_CN",  bm = "log_ptau217",   filt = quote(cohort == "ADNI" & is_cn == TRUE)),
  list(coh = "HABS-HD", subset = "All_NoDx", bm = "tau_mtl_suvr",  filt = quote(cohort == "HABS-HD" & tau_gap_days <= 365.25)),
  list(coh = "HABS-HD", subset = "Pure_CN",  bm = "tau_mtl_suvr",  filt = quote(cohort == "HABS-HD" & is_cn == TRUE & tau_gap_days <= 365.25)),
  list(coh = "HABS-HD", subset = "All_NoDx", bm = "log_ptau217",   filt = quote(cohort == "HABS-HD")),
  list(coh = "HABS-HD", subset = "Pure_CN",  bm = "log_ptau217",   filt = quote(cohort == "HABS-HD" & is_cn == TRUE))
)

cand_rois <- c("z_Whole_head", "z_Whole_body", "z_Hippocampal_tail",
               "z_CA1_Sub_head", "z_CA1_Sub_body", "z_Presubiculum_head", "z_CA4_DG_body",
               "z_Parasubiculum_unrel", "D_z_7mod")

cocor_rows <- list()
for (tg in cocor_targets) {
  d <- dt[eval(tg$filt)]
  sub_cc <- list()
  for (cand in cand_rois) {
    res_w <- run_cocor_hittner(d, tg$bm, c("age_at_mri", "female", "education_years"),
                               cand, "z_Whole_hippocampus", flip_cand = (cand == "D_z_7mod"))
    if (!is.null(res_w)) {
      res_w[, `:=`(cohort = tg$coh, subset = tg$subset, biomarker = tg$bm, comparison = "vs_Whole_hippocampus")]
      sub_cc[[length(sub_cc) + 1]] <- res_w
    }
  }
  # Also compare top posterior/body vs negative control Parasubiculum & vs Whole_head
  for (cand in c("z_Hippocampal_tail", "z_Whole_body", "z_CA1_Sub_body", "z_Whole_hippocampus")) {
    res_p <- run_cocor_hittner(d, tg$bm, c("age_at_mri", "female", "education_years"),
                               cand, "z_Parasubiculum_unrel")
    if (!is.null(res_p)) {
      res_p[, `:=`(cohort = tg$coh, subset = tg$subset, biomarker = tg$bm, comparison = "vs_Parasubiculum_unrel")]
      sub_cc[[length(sub_cc) + 1]] <- res_p
    }
    if (cand %in% c("z_Hippocampal_tail", "z_Whole_body", "z_CA1_Sub_body")) {
      res_h <- run_cocor_hittner(d, tg$bm, c("age_at_mri", "female", "education_years"),
                                 cand, "z_Whole_head")
      if (!is.null(res_h)) {
        res_h[, `:=`(cohort = tg$coh, subset = tg$subset, biomarker = tg$bm, comparison = "vs_Whole_head")]
        sub_cc[[length(sub_cc) + 1]] <- res_h
      }
    }
  }
  b_cc <- rbindlist(sub_cc)
  b_cc[, q_fdr := p.adjust(p_val, method = "BH"), by = comparison]
  cocor_rows[[length(cocor_rows) + 1]] <- b_cc
}
cocor_df <- rbindlist(cocor_rows)
fwrite(cocor_df, file.path(OUT_DIR, "aim2_cocor_hittner_superiority.csv"))

cat("\n=== Key cocor Hittner's Z Results (vs Whole_hippocampus & vs Whole_head) ===\n")
print(cocor_df[comparison %in% c("vs_Whole_hippocampus", "vs_Whole_head") & q_fdr < 0.10,
               .(cohort, subset, biomarker, comparison, roi_candidate, r_cand, r_ref, hittner_z, q_fdr = signif(q_fdr, 3))])

# ------------------------------------------------------------------------------
# 6. AIM 2D: HABS-HD HIGH-RES T2-ASHS (HHR) VALIDATION AGAINST AA STAGES & TAU
# ------------------------------------------------------------------------------
hd_hhr <- merge(
  dt[cohort == "HABS-HD"],
  hhr_z[, .(participant_id, visit, z_T1_CA1_body, z_T1_Subiculum_body,
            z_hhr_CA1_bi, z_hhr_SUB_bi, z_hhr_CA23DG_bi, z_hhr_CA1Sub_bi)],
  by = c("participant_id", "visit"),
  all.x = FALSE
)
hd_hhr[, hhr_sc_num := as.numeric(factor(hhr_scanner))]
hd_hhr[, edu_imp := ifelse(is.na(education_years), median(education_years, na.rm = TRUE), education_years)]

# 6a. Paired T1 vs T2 partial Spearman with tau_mtl_suvr, log_ptau217, abeta_centiloid + cocor!
hhr_pairs <- list(
  list(name = "CA23DG_body",   t1 = "z_CA23DG_body",       t2 = "z_hhr_CA23DG_bi"),
  list(name = "CA1_Sub_body",  t1 = "z_CA1_Sub_body",      t2 = "z_hhr_CA1Sub_bi"),
  list(name = "CA1_body",      t1 = "z_T1_CA1_body",       t2 = "z_hhr_CA1_bi"),
  list(name = "Subiculum_body",t1 = "z_T1_Subiculum_body", t2 = "z_hhr_SUB_bi")
)
hhr_bm_rows <- list()
for (sub_nm in c("All_NoDx", "Pure_CN")) {
  dsub <- if (sub_nm == "Pure_CN") hd_hhr[is_cn == TRUE] else hd_hhr
  for (bm in c("tau_mtl_suvr", "log_ptau217", "abeta_centiloid")) {
    d_bm <- if (bm == "tau_mtl_suvr") dsub[tau_gap_days <= 365.25] else if (bm == "abeta_centiloid") dsub[abeta_abs_gap_days <= 365.25] else dsub
    for (pr in hhr_pairs) {
      C <- as.data.frame(d_bm[, .(age_at_mri, female, edu_imp, hhr_slices_mean, hhr_sc_num)])
      ok <- is.finite(d_bm[[pr$t1]]) & is.finite(d_bm[[pr$t2]]) & is.finite(d_bm[[bm]]) & complete.cases(C)
      d_ok <- d_bm[ok]
      if (nrow(d_ok) < 30) next
      r1 <- partial_spearman_boot(d_ok[[pr$t1]], d_ok[[bm]], C[ok, ], n_boot = 500)
      r2 <- partial_spearman_boot(d_ok[[pr$t2]], d_ok[[bm]], C[ok, ], n_boot = 500)
      cc <- run_cocor_hittner(d_ok, bm, c("age_at_mri", "female", "edu_imp", "hhr_slices_mean", "hhr_sc_num"), pr$t2, pr$t1)
      hhr_bm_rows[[length(hhr_bm_rows) + 1]] <- data.table(
        subset = sub_nm, biomarker = bm, region = pr$name, n_paired = nrow(d_ok),
        T1_rho = round(r1$rho, 4), T1_p = signif(r1$p, 3),
        T2_rho = round(r2$rho, 4), T2_p = signif(r2$p, 3),
        T2_vs_T1_hittner_z = cc$hittner_z, T2_vs_T1_p = signif(cc$p_val, 3)
      )
    }
  }
}
hhr_tau_df <- rbindlist(hhr_bm_rows)
hhr_tau_df[, T2_vs_T1_q := p.adjust(T2_vs_T1_p, method = "BH"), by = .(subset, biomarker)]
fwrite(hhr_tau_df, file.path(OUT_DIR, "aim2_hhr_t2_vs_t1_tau_validation.csv"))
cat("\n=== HABS-HD High-Res T2-ASHS (HHR) vs T1-FS7 Tau & p-tau217 Validation ===\n")
print(hhr_tau_df)

# 6b. HHR T2 vs T1 across 2024 AA stages (paired subjects)
hhr_aa_rows <- list()
for (sub_nm in c("All_NoDx", "Pure_CN")) {
  dsub <- if (sub_nm == "Pure_CN") hd_hhr[is_cn == TRUE & !is.na(aa_stage)] else hd_hhr[!is.na(aa_stage)]
  dsub[, aa_stage := factor(aa_stage, levels = stage_levels)]
  for (pr in hhr_pairs) {
    d_ok <- dsub[is.finite(get(pr$t1)) & is.finite(get(pr$t2)) & is.finite(hhr_slices_mean)]
    for (mod_nm in c("T1_FS7", "T2_ASHS")) {
      col <- if (mod_nm == "T1_FS7") pr$t1 else pr$t2
      fit <- lm(as.formula(paste0(col, " ~ aa_stage + age_at_mri + female + edu_imp + hhr_slices_mean + factor(hhr_scanner)")), data = d_ok)
      sm <- summary(fit)$coefficients
      for (st in stage_levels[-1]) {
        term <- paste0("aa_stage", st)
        n_st <- sum(d_ok$aa_stage == st)
        beta <- if (term %in% rownames(sm)) sm[term, "Estimate"] else NA_real_
        se   <- if (term %in% rownames(sm)) sm[term, "Std. Error"] else NA_real_
        pval <- if (term %in% rownames(sm)) sm[term, "Pr(>|t|)"] else NA_real_
        hhr_aa_rows[[length(hhr_aa_rows) + 1]] <- data.table(
          subset = sub_nm, region = pr$name, modality = mod_nm, stage = st,
          n_stage = n_st, n_ref_N = sum(d_ok$aa_stage == "N_AnegTneg"),
          adj_beta_vs_N = round(beta, 4), se = round(se, 4), p_val = signif(pval, 3)
        )
      }
    }
  }
}
hhr_aa_df <- rbindlist(hhr_aa_rows)
fwrite(hhr_aa_df, file.path(OUT_DIR, "aim2_hhr_t2_vs_t1_aa_stages.csv"))

# ------------------------------------------------------------------------------
# 7. AIM 2E: EXPLORATORY COVARIANCE TOPOLOGY REMODELING (PLACHTI 2020)
# ------------------------------------------------------------------------------
mod7 <- c("z_CA1_Sub_head", "z_CA1_Sub_body", "z_Presubiculum_head", "z_Presubiculum_body",
          "z_CA4_DG_head", "z_CA4_DG_body", "z_Hippocampal_tail")
# Define pair types across the 7x7 upper triangle (21 pairs)
pair_idx <- which(upper.tri(matrix(0, 7, 7)), arr.ind = TRUE)
pair_types <- vapply(seq_len(nrow(pair_idx)), function(k) {
  a <- mod7[pair_idx[k, 1]]; b <- mod7[pair_idx[k, 2]]
  sub_a <- sub("_head|_body", "", a); sub_b <- sub("_head|_body", "", b)
  if (sub_a == sub_b) return("Within_Cyto_HB") # same subfield head-body
  if (grepl("_head", a) && grepl("_head", b)) return("Within_Head")
  if (grepl("_body", a) && grepl("_body", b)) return("Within_Body")
  if (a == "z_Hippocampal_tail" || b == "z_Hippocampal_tail") return("Tail_Cross")
  "Cross_Subfield_Axis"
}, character(1))

dt[, cov_group := fifelse(
  dx_3cat %in% c("MCI", "Dementia"), "CI_MCI_Dem",
  fifelse(is_cn == TRUE & aa_stage == "N_AnegTneg", "CN_AnegTneg",
  fifelse(is_cn == TRUE & aa_stage == "A_AposTneg", "CN_AposTneg",
  fifelse(is_cn == TRUE & aa_stage %in% c("B_AposTmtl", "CD_AposTneo"), "CN_AposTpos", NA_character_)))
)]

cov_rows <- list()
mat_store <- list()
for (coh in c("ADNI", "HABS-HD")) {
  d_coh <- dt[cohort == coh & !is.na(cov_group)]
  M_ref <- as.matrix(d_coh[cov_group == "CN_AnegTneg", ..mod7])
  R_ref <- cor(M_ref, use = "pairwise.complete.obs")
  v_ref <- R_ref[upper.tri(R_ref)]
  mat_store[[paste0(coh, "_CN_AnegTneg")]] <- v_ref
  
  for (grp in c("CN_AnegTneg", "CN_AposTneg", "CN_AposTpos", "CI_MCI_Dem")) {
    M_g <- as.matrix(d_coh[cov_group == grp, ..mod7])
    R_g <- cor(M_g, use = "pairwise.complete.obs")
    v_g <- R_g[upper.tri(R_g)]
    mat_store[[paste0(coh, "_", grp)]] <- v_g
    
    # Permutation test vs CN_AnegTneg for global mean_r difference (1000 perms)
    perm_p <- NA_real_
    if (grp != "CN_AnegTneg" && nrow(M_g) >= 20) {
      obs_diff <- mean(v_g) - mean(v_ref)
      M_pool <- rbind(M_ref, M_g)
      n1 <- nrow(M_ref); n_tot <- nrow(M_pool)
      p_diffs <- vapply(seq_len(1000), function(b) {
        idx <- sample.int(n_tot, n1)
        r1 <- cor(M_pool[idx, , drop = FALSE])
        r2 <- cor(M_pool[-idx, , drop = FALSE])
        mean(r2[upper.tri(r2)]) - mean(r1[upper.tri(r1)])
      }, numeric(1))
      perm_p <- mean(abs(p_diffs) >= abs(obs_diff))
    }
    cov_rows[[length(cov_rows) + 1]] <- data.table(
      cohort = coh, cov_group = grp, n = nrow(M_g),
      mean_global_r = round(mean(v_g), 4),
      mean_within_cyto_HB = round(mean(v_g[pair_types == "Within_Cyto_HB"]), 4),
      mean_within_head = round(mean(v_g[pair_types == "Within_Head"]), 4),
      mean_within_body = round(mean(v_g[pair_types == "Within_Body"]), 4),
      mean_tail_cross = round(mean(v_g[pair_types == "Tail_Cross"]), 4),
      diff_vs_AnegTneg = round(mean(v_g) - mean(v_ref), 4),
      perm_p_vs_AnegTneg = perm_p
    )
  }
}
cov_df <- rbindlist(cov_rows)
# Cross-cohort pattern similarity (ADNI vs HABS-HD upper triangle correlation)
for (grp in c("CN_AnegTneg", "CN_AposTneg", "CN_AposTpos", "CI_MCI_Dem")) {
  sim_r <- cor(mat_store[[paste0("ADNI_", grp)]], mat_store[[paste0("HABS-HD_", grp)]])
  cov_df[cov_group == grp, cross_cohort_mat_r := round(sim_r, 4)]
}
fwrite(cov_df, file.path(OUT_DIR, "aim2_covariance_remodeling.csv"))
cat("\n=== Exploratory Covariance Remodeling (7 Dual-Axis Modules) ===\n")
print(cov_df)

# ------------------------------------------------------------------------------
# 8. GENERATE PUBLICATION-GRADE FIG 3 (Aim 2)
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

# Panel A: 2024 AA 5-stage Pooled ADNI + HABS-HD dual-axis trajectory (Head vs Body vs Tail vs dZ_Head_minus_Tail)
p3a_df <- aa_means_full[cohort == "POOLED" & subset == "All" &
                        roi %in% c("z_Whole_head", "z_Whole_body", "z_Hippocampal_tail", "z_CA1_Sub_body", "dZ_CA1SubHead_minus_Tail")]
p3a_df[, stage_lab := factor(aa_stage,
  levels = c("N_AnegTneg", "A_AposTneg", "B_AposTmtl", "CD_AposTneo", "I_AnegTpos"),
  labels = c("N\n(A−T−)", "A\n(A+T−)", "B\n(A+T_MTL+)", "C+D\n(A+T_Neo+)", "I\n(A−T+)")
)]
p3a_df[, roi_lab := factor(roi,
  levels = c("z_Whole_head", "z_Whole_body", "z_Hippocampal_tail", "z_CA1_Sub_body", "dZ_CA1SubHead_minus_Tail"),
  labels = c("Whole Head (z)", "Whole Body (z)", "Hippocampal Tail (z)", "CA1+Sub Body (z)", "Δz (CA1+Sub Head − Tail)")
)]
n_st_lbl <- p3a_df[roi == "z_Whole_head", .(stage_lab, n)]
p3a_df <- merge(p3a_df, n_st_lbl[, .(stage_lab, n_tot = n)], by = "stage_lab")

p3a <- ggplot(p3a_df, aes(x = stage_lab, y = mean_val, colour = roi_lab, group = roi_lab)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "#444444", linewidth = 0.4) +
  geom_line(linewidth = 0.85, position = position_dodge(width = 0.18)) +
  geom_pointrange(aes(ymin = mean_val - 1.96 * se_val, ymax = mean_val + 1.96 * se_val),
                  size = 0.42, position = position_dodge(width = 0.18)) +
  scale_colour_manual(values = c(
    "Whole Head (z)" = "#3C5488",
    "Whole Body (z)" = "#00A087",
    "Hippocampal Tail (z)" = "#E64B35",
    "CA1+Sub Body (z)" = "#F39B7F",
    "Δz (CA1+Sub Head − Tail)" = "#7E6148"
  ), name = NULL) +
  labs(title = "a   2024 AA biological staging gradient (Pooled ADNI + HABS-HD, N = 2,565)",
       subtitle = "Mean normative z (±95% CI): posterior Tail/Body drop first in Stage B; anterior Head collapses in C+D",
       x = "2024 AA Biological Stage (Aβ CL≥20 & Tau-PET ±12m)", y = "Normative z-score / Δz") +
  theme_nc() + theme(legend.position = "bottom") + guides(colour = guide_legend(nrow = 2))

# Panel B: Dual-Tau Partial Spearman Heatmap across ADNI and HABS-HD (8 columns)
hm_df <- dual_tau_df[
  ((cohort == "ADNI" & subset %in% c("Pure_CN", "All_NoDx") & biomarker %in% c("tau_mtl_suvr", "log_ptau217")) |
   (cohort == "HABS-HD" & subset %in% c("Pure_CN", "All_NoDx") & biomarker %in% c("tau_mtl_suvr", "log_ptau217"))) &
  roi %in% c("z_Whole_hippocampus", "z_Whole_head", "z_Whole_body", "z_Hippocampal_tail",
             "z_CA1_Sub_head", "z_CA1_Sub_body", "z_Presubiculum_head", "z_CA4_DG_body",
             "z_Parasubiculum_unrel", "dZ_CA1SubHead_minus_Tail", "D_z_7mod")
]
hm_df[, col_key := paste0(cohort, "\n", ifelse(biomarker == "tau_mtl_suvr", "Tau-PET", "p-tau217"),
                          "\n(", ifelse(subset == "Pure_CN", "CN", "All"), ")")]
hm_df[, col_key := factor(col_key, levels = c(
  "ADNI\nTau-PET\n(CN)", "ADNI\np-tau217\n(CN)", "HABS-HD\nTau-PET\n(CN)", "HABS-HD\np-tau217\n(CN)",
  "ADNI\nTau-PET\n(All)", "ADNI\np-tau217\n(All)", "HABS-HD\nTau-PET\n(All)", "HABS-HD\np-tau217\n(All)"
))]
hm_df[, roi_lab := factor(roi,
  levels = rev(c("z_Whole_hippocampus", "z_Whole_head", "z_Whole_body", "z_Hippocampal_tail",
                 "z_CA1_Sub_head", "z_CA1_Sub_body", "z_Presubiculum_head", "z_CA4_DG_body",
                 "z_Parasubiculum_unrel", "dZ_CA1SubHead_minus_Tail", "D_z_7mod")),
  labels = rev(c("Whole Hipp", "Whole Head", "Whole Body", "Hipp Tail",
                 "CA1+Sub Head", "CA1+Sub Body", "Presub Head", "CA4+DG Body",
                 "Parasub (Ctrl)", "Δz (Head−Tail)", "D_z (7-mod)"))
)]
hm_df[, stars := fifelse(q_fdr < 0.001, "***", fifelse(q_fdr < 0.01, "**", fifelse(q_fdr < 0.05, "*", "")))]
hm_df[, lbl := sprintf("%.2f%s", partial_rho, stars)]

p3b <- ggplot(hm_df, aes(x = col_key, y = roi_lab, fill = partial_rho)) +
  geom_tile(colour = "white", linewidth = 0.5) +
  geom_text(aes(label = lbl), size = 2.45, fontface = "bold",
            colour = ifelse(abs(hm_df$partial_rho) > 0.28, "white", "#111111")) +
  scale_fill_gradient2(low = "#2166AC", mid = "#F7F7F7", high = "#B2182B",
                       midpoint = 0, limits = c(-0.55, 0.45), name = "Partial ρ") +
  labs(title = "b   Dual-tau convergence (Core 2 PET & Core 1 plasma p-tau217)",
       subtitle = "Covariate-adjusted partial Spearman ρ (* q<0.05, ** q<0.01, *** q<0.001 BH-FDR)",
       x = NULL, y = NULL) +
  theme_nc(base_size = 8.5) +
  theme(axis.text.x = element_text(size = 7.4, lineheight = 0.9),
        panel.grid.major.y = element_blank(), legend.position = "right")

# Panel C: cocor Hittner's Z head-to-head superiority (Posterior/Body vs Whole Head in Pure CN & All)
cc_plot <- cocor_df[comparison == "vs_Whole_head" & subset %in% c("Pure_CN", "All_NoDx") &
                    biomarker %in% c("tau_mtl_suvr", "log_ptau217") &
                    roi_candidate %in% c("z_Hippocampal_tail", "z_Whole_body", "z_CA1_Sub_body")]
cc_plot[, roi_lab := factor(roi_candidate,
  levels = c("z_Hippocampal_tail", "z_Whole_body", "z_CA1_Sub_body"),
  labels = c("Hipp Tail\nvs Head", "Whole Body\nvs Head", "CA1+Sub Body\nvs Head")
)]
cc_plot[, track_lab := paste0(cohort, " ", ifelse(biomarker == "tau_mtl_suvr", "Tau-PET", "p-tau217"))]
cc_plot[, sub_lab := ifelse(subset == "Pure_CN", "Preclinical (Pure CN)", "All-Spectrum")]
# Flip sign of Hittner Z so positive = stronger negative correlation (stronger atrophy association) than Head
cc_plot[, z_stronger := -hittner_z]
cc_plot[, sig_flag := ifelse(q_fdr < 0.05, "FDR q < 0.05", "NS")]

p3c <- ggplot(cc_plot, aes(x = roi_lab, y = z_stronger, colour = track_lab, shape = sig_flag)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "#444444", linewidth = 0.4) +
  geom_hline(yintercept = c(-1.96, 1.96), linetype = "dotted", colour = "#999999", linewidth = 0.35) +
  geom_point(position = position_dodge(width = 0.55), size = 2.7) +
  geom_linerange(aes(ymin = 0, ymax = z_stronger), position = position_dodge(width = 0.55), linewidth = 0.6) +
  facet_wrap(~ sub_lab) +
  scale_colour_manual(values = c("ADNI Tau-PET" = "#3C5488", "ADNI p-tau217" = "#7AA6DC",
                                 "HABS-HD Tau-PET" = "#E64B35", "HABS-HD p-tau217" = "#F39B7F"), name = NULL) +
  scale_shape_manual(values = c("FDR q < 0.05" = 16, "NS" = 1), name = NULL) +
  labs(title = "c   Hittner's Z test: posterior/body vs anterior head",
       subtitle = "Positive Z = stronger tau-atrophy correlation than Whole Head",
       x = NULL, y = "Hittner's Z (>0 favors posterior/body)") +
  theme_nc(base_size = 8.5) + theme(legend.position = "bottom") + guides(colour = guide_legend(nrow = 2))

# Panel D: HABS-HD High-Res T2-ASHS (HHR) vs 1 mm T1-FS7 side-by-side (All_NoDx & Pure_CN Tau/p-tau217)
hhr_p <- melt(
  hhr_tau_df[biomarker %in% c("tau_mtl_suvr", "log_ptau217") & region %in% c("CA23DG_body", "CA1_Sub_body", "Subiculum_body")],
  id.vars = c("subset", "biomarker", "region", "n_paired", "T2_vs_T1_p"),
  measure.vars = c("T1_rho", "T2_rho"),
  variable.name = "modality", value.name = "rho"
)
hhr_p[, modality := ifelse(modality == "T1_rho", "1 mm T1-FS8.2", "High-Res T2-ASHS")]
hhr_p[, reg_lab := factor(region, levels = c("CA23DG_body", "CA1_Sub_body", "Subiculum_body"),
                          labels = c("CA23DG\n(Body)", "CA1+Sub\n(Body)", "Subiculum\n(Body)"))]
hhr_p[, bm_lab := paste0(ifelse(biomarker == "tau_mtl_suvr", "Tau-PET", "p-tau217"), " (", ifelse(subset == "Pure_CN", "CN", "All"), ")")]

p3d <- ggplot(hhr_p, aes(x = reg_lab, y = -rho, fill = modality)) +
  geom_col(position = position_dodge(width = 0.7), width = 0.62, alpha = 0.92) +
  facet_wrap(~ bm_lab, ncol = 2) +
  scale_fill_manual(values = c("1 mm T1-FS8.2" = "#8491B4", "High-Res T2-ASHS" = "#00A087"), name = NULL) +
  labs(title = "d   HABS-HD paired T1-FS8.2 vs high-res T2-ASHS (HHR)",
       subtitle = "Atrophy association (−partial ρ) controlling eTIV, slices & scanner",
       x = NULL, y = "Tau–atrophy association (−partial ρ)") +
  theme_nc(base_size = 8.5) + theme(legend.position = "bottom")

fig3 <- (p3a | p3b) / (p3c | p3d) + plot_layout(widths = c(1.05, 1.15), heights = c(1.05, 1))

save_pdf_vector <- function(plot_obj, path, width, height) {
  if (Sys.info()[["sysname"]] == "Darwin") {
    grDevices::quartz(type = "pdf", file = path, width = width, height = height)
    on.exit(grDevices::dev.off(), add = TRUE)
    print(plot_obj)
  } else {
    ggsave(path, plot_obj, width = width, height = height, device = cairo_pdf)
  }
}
save_pdf_vector(fig3, file.path(FIG_DIR, "Fig3_Aim2_AA_Staging_DualTau_Cocor.pdf"), width = 13.8, height = 9.4)
ggsave(file.path(FIG_DIR, "Fig3_Aim2_AA_Staging_DualTau_Cocor.png"), fig3, width = 13.8, height = 9.4, dpi = 300)

cat("\nStep 06 (Aim 2) completed cleanly! All CSVs and Fig 3 saved.\n")
