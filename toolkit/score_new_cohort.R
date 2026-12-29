#!/usr/bin/env Rscript
# ==============================================================================
# HippDualAxis-Norm v1.0.0 — Standalone Aβ-Negative Dual-Axis Hippocampal Scorer
# Usage:
#   Rscript score_new_cohort.R --input example_input_fs82.csv 
#     --output scored_output.csv [--calibrate_cn_col is_cn_calib] [--report_pdf demo_report.pdf]
# ==============================================================================

lib_user <- path.expand("~/Library/R/4.6/library")
if (dir.exists(lib_user)) .libPaths(c(lib_user, .libPaths()))

suppressPackageStartupMessages({
  library(data.table)
  library(splines)
  library(gamlss.dist)
  library(ggplot2)
})

args <- commandArgs(trailingOnly = TRUE)
get_arg <- function(flag, default = NULL) {
  idx <- which(args == flag)
  if (length(idx) == 0 || idx[1] == length(args)) return(default)
  args[idx[1] + 1L]
}

in_path   <- get_arg("--input")
out_path  <- get_arg("--output", "hipp_dualaxis_scored.csv")
cal_col   <- get_arg("--calibrate_cn_col", NULL)
rep_pdf   <- get_arg("--report_pdf", NULL)
script_dir <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])))
param_rds <- get_arg("--params", file.path(script_dir, "locked_gamlss_params_fs82.rds"))

if (is.null(in_path)) stop("Please supply --input <path_to_csv>")

params <- readRDS(param_rds)
dt <- fread(in_path)

# Accept either pre-aggregated bilateral composite columns OR raw FreeSurfer 8.2/7 lh_/rh_ subfield columns
if (!("CA1_Sub_head" %in% names(dt)) && ("lh_CA1-head_mm3" %in% names(dt))) {
  bi <- function(a, b) 0.5 * (dt[[a]] + dt[[b]])
  dt[, `:=`(
    Whole_hippocampus = bi("lh_Whole_hippocampus_mm3", "rh_Whole_hippocampus_mm3"),
    Whole_head        = bi("lh_Whole_hippocampal_head_mm3", "rh_Whole_hippocampal_head_mm3"),
    Whole_body        = bi("lh_Whole_hippocampal_body_mm3", "rh_Whole_hippocampal_body_mm3"),
    Hippocampal_tail  = bi("lh_Hippocampal_tail_mm3", "rh_Hippocampal_tail_mm3"),
    CA1_Sub_head      = 0.5 * ((dt[["lh_CA1-head_mm3"]] + dt[["lh_subiculum-head_mm3"]]) + (dt[["rh_CA1-head_mm3"]] + dt[["rh_subiculum-head_mm3"]])),
    CA1_Sub_body      = 0.5 * ((dt[["lh_CA1-body_mm3"]] + dt[["lh_subiculum-body_mm3"]]) + (dt[["rh_CA1-body_mm3"]] + dt[["rh_subiculum-body_mm3"]])),
    Presubiculum_head = bi("lh_presubiculum-head_mm3", "rh_presubiculum-head_mm3"),
    Presubiculum_body = bi("lh_presubiculum-body_mm3", "rh_presubiculum-body_mm3"),
    CA4_DG_head       = 0.5 * ((dt[["lh_CA4-head_mm3"]] + dt[["lh_GC-ML-DG-head_mm3"]]) + (dt[["rh_CA4-head_mm3"]] + dt[["rh_GC-ML-DG-head_mm3"]])),
    CA4_DG_body       = 0.5 * ((dt[["lh_CA4-body_mm3"]] + dt[["lh_GC-ML-DG-body_mm3"]]) + (dt[["rh_CA4-body_mm3"]] + dt[["rh_GC-ML-DG-body_mm3"]]))
  )]
}

# Build exact locked natural cubic spline basis
age_clamped <- pmin(pmax(as.numeric(dt$age_at_mri), params$metadata$spline_boundary_years[1]), params$metadata$spline_boundary_years[2])
B_age <- ns(age_clamped, knots = params$metadata$spline_knots_years, Boundary.knots = params$metadata$spline_boundary_years)
df_cov <- data.frame(
  age_b1 = as.numeric(B_age[, 1]), age_b2 = as.numeric(B_age[, 2]),
  age_b3 = as.numeric(B_age[, 3]), age_b4 = as.numeric(B_age[, 4]),
  female = as.numeric(dt$female),
  eTIV_z = (as.numeric(dt$eTIV_mm3) - params$etiv_standardization$mean_mm3) / params$etiv_standardization$sd_mm3,
  age_lin = (age_clamped - 65) / 10
)

core_rois <- c("Whole_hippocampus", "Whole_head", "Whole_body", "Hippocampal_tail",
               "CA1_Sub_head", "CA1_Sub_body", "Presubiculum_head", "Presubiculum_body",
               "CA4_DG_head", "CA4_DG_body")

for (rn in core_rois) {
  if (!(rn %in% names(dt))) next
  mp <- params$roi_models[[rn]]
  b_mu <- unlist(mp$beta_mu); b_sg <- unlist(mp$beta_sigma)
  X_mu <- model.matrix(as.formula(paste0("~ ", mp$rhs_mu)), data = df_cov)
  X_sg <- model.matrix(~ age_lin + female, data = df_cov)
  mu_val <- make.link(mp$mu_link)$linkinv(as.numeric(X_mu %*% b_mu[colnames(X_mu)]))
  sg_val <- make.link(mp$sigma_link)$linkinv(as.numeric(X_sg %*% b_sg[colnames(X_sg)]))
  y_obs  <- as.numeric(dt[[rn]])
  u <- if (mp$family == "GG") pGG(y_obs, mu = mu_val, sigma = sg_val, nu = mp$nu) else
       if (mp$family == "BCT") pBCT(y_obs, mu = mu_val, sigma = sg_val, nu = mp$nu, tau = mp$tau) else
       pNO(y_obs, mu = mu_val, sigma = sg_val)
  z_raw <- pmin(pmax(qnorm(pmin(pmax(u, 1e-6), 1 - 1e-6)), -5), 5)

  # Optional external site-shift calibration on user-specified CN reference flag
  if (!is.null(cal_col) && cal_col %in% names(dt)) {
    cal_idx <- which(dt[[cal_col]] == 1 & is.finite(z_raw))
    if (length(cal_idx) >= 5L) {
      z_raw <- (z_raw - mean(z_raw[cal_idx])) / sd(z_raw[cal_idx])
    }
  }
  dt[, (paste0("z_", rn)) := round(z_raw, 5)]
  dt[, (paste0("centile_", rn)) := round(100 * pnorm(z_raw), 2)]
}

# Derived dual-axis metrics & Frozen Dev 11-Feature DualAxis Prognostic Risk Score
dt[, dZ_CA1SubHead_minus_Tail := round(z_CA1_Sub_head - z_Hippocampal_tail, 5)]
dz_cols <- paste0("z_", params$mahalanobis_7roi$rois)
if (all(dz_cols %in% names(dt))) {
  Z7 <- as.matrix(dt[, ..dz_cols])
  dt[, D_z_7mod := round(sqrt(mahalanobis(Z7, center = params$mahalanobis_7roi$mu_z,
                                          cov = params$mahalanobis_7roi$inv_cov_z, inverted = TRUE)), 5)]
}

wr <- as.data.table(params$frozen_dualaxis_ridge_cox)
if (all(wr$feature %in% names(dt))) {
  Xf <- as.matrix(dt[, wr$feature, with = FALSE])
  Xf_sc <- scale(Xf, center = wr$dev_mean, scale = wr$dev_sd)
  dt[, DualAxis_FrozenRisk_LP := round(as.numeric(Xf_sc %*% wr$frozen_ridge_beta), 5)]
}

fwrite(dt, out_path)
cat("Scored", nrow(dt), "participants ->", out_path, "
")

# Optional clinical prototype report for first 2 non-calibration (or last 2) cases
if (!is.null(rep_pdf)) {
  plot_ids <- tail(dt$participant_id, min(2L, nrow(dt)))
  p_rois <- c("Whole_hippocampus", "CA1_Sub_head", "CA1_Sub_body", "Presubiculum_head",
              "Presubiculum_body", "CA4_DG_head", "CA4_DG_body", "Hippocampal_tail")
  pl <- melt(dt[participant_id %in% plot_ids, c("participant_id", paste0("centile_", p_rois)), with = FALSE],
             id.vars = "participant_id", variable.name = "roi", value.name = "centile")
  pl[, roi := sub("^centile_", "", roi)]
  g <- ggplot(pl, aes(x = centile, y = roi, fill = participant_id)) +
    annotate("rect", xmin = 0, xmax = 5, ymin = -Inf, ymax = Inf, fill = "#FEE2E2", alpha = 0.7) +
    geom_vline(xintercept = 5, linetype = "dashed", colour = "#DC2626") +
    geom_vline(xintercept = 50, linetype = "dotted", colour = "#475569") +
    geom_col(position = position_dodge(0.72), width = 0.65) +
    scale_fill_manual(values = c("#1B7F79", "#C85A32"), name = "Subject") +
    coord_cartesian(xlim = c(0, 100)) +
    labs(title = "HippDualAxis-Norm Individualized Dual-Axis Report (FreeSurfer v8.2.0)",
         subtitle = "Shaded red zone = <5th centile extreme alert (Aβ-negative purified reference)",
         x = "Aβ-negative purified normative centile (%)", y = NULL) +
    theme_classic(base_size = 10)
  grDevices::quartz(type = "pdf", file = rep_pdf, width = 8.5, height = 5.0)
  print(g)
  grDevices::dev.off()
  cat("Saved individual report PDF ->", rep_pdf, "
")
}

