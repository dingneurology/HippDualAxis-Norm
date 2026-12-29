#!/usr/bin/env Rscript
# ==============================================================================
# Step 10a: TRIPOD Survival Diagnostics (cox.zph PH Checks, 5-yr/8-yr Calibration
#           Curves, Calibration Slopes, Brier Score & IBS, IPCW Attrition
#           Sensitivity, Uniform Standardized Table 2 + Supplementary Fig. S2)
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(survival)
  library(glmnet)
  library(ggplot2)
  library(patchwork)
})

set.seed(20261225)

BASE_DIR <- Sys.getenv("HIPPDUALAXIS_ANALYSIS_DIR", unset = ".")
OUT_DIR  <- file.path(BASE_DIR, "results_step10")
FIG_DIR  <- file.path(BASE_DIR, "figures")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

# Load baseline + normative scores (identical merge to 08_aim4)
bl       <- fread(file.path(BASE_DIR, "data_harmonized/harmonized_baseline_subject.csv"))
sc       <- fread(file.path(BASE_DIR, "results_aim1/harmonized_normative_scores_scanlevel.csv"))
loco_oos <- fread(file.path(BASE_DIR, "results_aim1/harmonized_loco_oos_baseline_z.csv"))

sc_bl <- sc[is_baseline_mri == 1]
z_cols <- grep("^(z_|centile_|z_clin_|dZ_|D_z_|CMD_)", names(sc_bl), value = TRUE)
dt <- merge(bl, sc_bl[, c("cohort", "participant_id", "visit", z_cols), with = FALSE],
            by = c("cohort", "participant_id", "visit"), all.x = TRUE)
dt <- dt[qc_pass_mri == 1 & !is.na(z_Whole_hippocampus)]

# Overwrite training-cohort primary z with strict LOCO OOS z (matching 08_aim4!)
rois_oos <- c("Whole_hippocampus", "Whole_body", "Hippocampal_tail",
              "CA1_Sub_head", "CA1_Sub_body", "Presubiculum_head")
loco_cols <- paste0("z_loco_pure_", rois_oos)
loco_cols <- intersect(loco_cols, names(loco_oos))
if (length(loco_cols) > 0) {
  loco_sub <- loco_oos[cohort %in% c("ADNI", "MCSA", "HABS-HD"),
                       c("cohort", "participant_id", "visit", loco_cols), with = FALSE]
  dt <- merge(dt, loco_sub, by = c("cohort", "participant_id", "visit"), all.x = TRUE)
  for (lc in loco_cols) {
    zc <- sub("^z_loco_pure_", "z_", lc)
    dt[cohort %in% c("ADNI", "MCSA", "HABS-HD") & is.finite(get(lc)), (zc) := get(lc)]
  }
}

# Biomarker transforms
dt[, `:=`(
  log_ptau217 = fifelse(is.finite(plasma_ptau217_primary) & plasma_ptau217_primary > 0, log(pmax(plasma_ptau217_primary, 1e-9)), NA_real_),
  log_c2n_raw = fifelse(is.finite(plasma_c2n_ptau217_ratio) & plasma_c2n_ptau217_ratio > 0, log(pmax(plasma_c2n_ptau217_ratio, 1e-9)), NA_real_),
  log_gfap    = fifelse(is.finite(plasma_gfap) & plasma_gfap > 0, log(plasma_gfap), NA_real_),
  log_nfl     = fifelse(is.finite(plasma_nfl) & plasma_nfl > 0, log(plasma_nfl), NA_real_),
  lod_flag    = as.integer(fifelse(is.na(plasma_lod_flag), 0L, plasma_lod_flag)),
  ab_cl       = as.numeric(abeta_centiloid),
  bm_primary  = fifelse(cohort == "MCSA", abeta_centiloid, log_ptau217), gf_z = as.numeric(scale(log_gfap)), nf_z = as.numeric(scale(log_nfl))), by = cohort]
f_3b <- coxph(Surv(conv_cn_to_impaired_years, conv_cn_to_impaired_event) ~ I(-z_Presubiculum_head) +
                pt_z + gf_z + nf_z + age_at_mri + female + education_years + apoe4_carrier + strata(cohort), data = d_3b)
zp_3b <- cox.zph(f_3b)$table
zph_rows[[length(zph_rows) + 1L]] <- data.table(
  track = "Pooled_Over_3BloodPanel_CN", model = "Presubiculum_head", n = nrow(d_3b),
  events = sum(d_3b$conv_cn_to_impaired_event), zph_global_p = round(zp_3b["GLOBAL", "p"], 4),
  zph_biomarker_p = round(zp_3b["pt_z", "p"], 4), zph_whole_p = NA_real_,
  zph_dualcv_p = round(zp_3b["I(-z_Presubiculum_head)", "p"], 4), ph_ok_005 = (zp_3b["GLOBAL", "p"] >= 0.05)
)

zph_dt   <- rbindlist(zph_rows)
brier_dt <- rbindlist(brier_rows)
curve_dt <- rbindlist(curve_all)
ipcw_dt  <- rbindlist(ipcw_rows)

fwrite(zph_dt,   file.path(OUT_DIR, "step10_tripod_ph_coxzph.csv"))
fwrite(brier_dt, file.path(OUT_DIR, "step10_tripod_calibration_brier.csv"))
fwrite(curve_dt, file.path(OUT_DIR, "step10_tripod_calibration_curves.csv"))
fwrite(ipcw_dt,  file.path(OUT_DIR, "step10_ipcw_attrition_sensitivity.csv"))

# Build Uniform Standardized Table 2 (showing Step 1, Step 2, Step 3, Step 4a, Step 4c uniformly across ALL 5 cohorts!)
t2_orig <- fread(file.path(BASE_DIR, "results_aim4/table2_four_cohort_prognosis_summary.csv"))
keep_cohs <- c("MCSA_CN_AbetaCL12m",
               "ADNI_CN_pTau217", "HABSHD_CN_pTau217", "ADNI_MCI_to_Dem_pTau217")
keep_steps <- c("Step1_BaseClinical", "Step2_Plus_Biomarker", "Step3_Plus_WholeHipp",
                "Step4a_Plus_DualAxis_CV", "Step4c_Whole_Plus_DualCV")
t2_std <- t2_orig[cohort %in% keep_cohs & step %in% keep_steps]
t2_std[, cohort := factor(cohort, levels = keep_cohs)]
t2_std[, step := factor(step, levels = keep_steps)]
setorder(t2_std, cohort, step)
fwrite(t2_std, file.path(OUT_DIR, "step10_table2_standardized_with_vs_step3.csv"))

cat("\n=== STEP 10a SUMMARY ===\n")
print(zph_dt)
cat("\n--- Calibration & Brier (Step 2 vs Step 3 vs Step 4a) ---\n")
print(brier_dt[model %in% c("Step2_Biomarker", "Step3_Plus_Whole", "Step4a_Plus_DualCV")])
cat("\n--- IPCW Attrition Sensitivity ---\n")
print(ipcw_dt)

# ==============================================================================
# Generate Supplementary Fig. S2 (4-panel lowercase a-d TRIPOD Validation)
# ==============================================================================
theme_pub <- theme_classic(base_size = 10, base_family = "Helvetica") +
  theme(
    plot.title = element_text(face = "bold", size = 10.5, hjust = 0, colour = "#0F172A"),
    plot.subtitle = element_text(size = 8.5, hjust = 0, colour = "#475569"),
    axis.title = element_text(face = "bold", size = 9.5, colour = "#1E293B"),
    legend.title = element_blank(),
    legend.position = "bottom"
  )

# Panel a: ADNI MCI (3-yr) & MCSA CN (5-yr) calibration curves
c_cal <- curve_dt[track %in% c("ADNI_MCI_to_Dem_pTau217", "MCSA_CN_AbetaCL12m") & model %in% c("Step2_Biomarker", "Step3_Plus_Whole", "Step4a_Plus_DualCV")]
c_cal[, Horizon := paste0(horizon_yr, "-yr Horizon")]
c_cal[, Model := factor(model,
                         levels = c("Step2_Biomarker", "Step3_Plus_Whole", "Step4a_Plus_DualCV"),
                         labels = c("Step 2: +p-tau217", "Step 3: +Whole (Purified)", "Step 4a: +DualAxis CV"))]
pa <- ggplot(c_cal, aes(x = pred_risk, y = obs_risk, colour = Model, shape = Model)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "#94A3B8", linewidth = 0.6) +
  geom_errorbar(aes(ymin = obs_lo, ymax = obs_hi), width = 0.02, alpha = 0.55) +
  geom_line(linewidth = 0.8) + geom_point(size = 2.4) +
  facet_wrap(~Horizon) +
  scale_colour_manual(values = c("#64748B", "#2B5B84", "#C85A32")) +
  coord_cartesian(xlim = c(0, 0.72), ylim = c(0, 0.75)) +
  labs(title = "a   3-cohort survival calibration (ADNI MCI & MCSA CN)",
       subtitle = "Predicted vs Kaplan-Meier observed risk quartiles (+/-95% CI)",
       x = "Predicted progression risk", y = "Observed progression risk") +
  theme_pub

# Panel b: Scaled Brier (IPA %) improvement across cohorts
b_plot <- brier_dt[(track == "MCSA_CN_AbetaCL12m" & horizon_yr == 5) |
                   (track == "ADNI_CN_pTau217" & horizon_yr == 5) |
                   (track == "HABSHD_CN_pTau217" & horizon_yr == 3) |
                   (track == "ADNI_MCI_to_Dem_pTau217" & horizon_yr == 5)]
b_plot <- b_plot[model %in% c("Step1_Base", "Step2_Biomarker", "Step3_Plus_Whole", "Step4a_Plus_DualCV")]
b_plot[, Track := factor(track,
                         levels = c("ADNI_MCI_to_Dem_pTau217", "MCSA_CN_AbetaCL12m", "ADNI_CN_pTau217", "HABSHD_CN_pTau217"),
                         labels = c("ADNI MCI->Dem\n(5-yr)", "MCSA CN\n(5-yr)", "ADNI CN\n(5-yr)", "HABS-HD CN\n(3-yr)"))]
b_plot[, Model := factor(model,
                         levels = c("Step1_Base", "Step2_Biomarker", "Step3_Plus_Whole", "Step4a_Plus_DualCV"),
                         labels = c("Step 1: Base", "Step 2: +Biomarker", "Step 3: +Whole", "Step 4a: +DualAxis CV"))]
pb <- ggplot(b_plot, aes(x = Track, y = ipa_scaled_brier_pct, fill = Model)) +
  geom_col(position = position_dodge(0.75), width = 0.68) +
  scale_fill_manual(values = c("#CBD5E1", "#64748B", "#2B5B84", "#C85A32")) +
  labs(title = "b   Scaled Brier / Index of Prediction Accuracy (IPA)",
       subtitle = "Higher IPA (%) indicates superior joint discrimination + calibration",
       x = NULL, y = "Scaled Brier IPA (%)") +
  theme_pub

# Panel c: Unweighted vs IPCW Attrition-Weighted Cox HRs
ip_p <- ipcw_dt[track %in% c("MCSA_CN_AbetaCL12m", "ADNI_CN_pTau217", "HABSHD_CN_pTau217") &
                roi %in% c("Whole_hippocampus", "Presubiculum_head")]
ip_long <- rbind(
  ip_p[, .(track, roi, Method = "Standard Cox", HR = unw_HR, lo = unw_lo, hi = unw_hi)],
  ip_p[, .(track, roi, Method = "IPCW Attrition-Weighted", HR = ipcw_HR, lo = ipcw_lo, hi = ipcw_hi)]
)
ip_long[, Label := paste0(sub("_.*", "", track), " | ", ifelse(roi == "Whole_hippocampus", "Whole", "Presub Head"))]
pc <- ggplot(ip_long, aes(x = HR, y = reorder(Label, HR), colour = Method)) +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "#94A3B8") +
  geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0.25, position = position_dodge(0.5)) +
  geom_point(size = 2.3, position = position_dodge(0.5)) +
  scale_colour_manual(values = c("#2B5B84", "#1B7F79")) +
  labs(title = "c   IPCW attrition-weighted Cox sensitivity",
       subtitle = "Stabilized censoring weights verify robustness against selective dropout",
       x = "Adjusted Hazard Ratio per -1 SD z (95% CI)", y = NULL) +
  theme_pub

# Panel d: Schoenfeld PH diagnostics (global & subfield P values)
zp_p <- zph_dt[model %in% c("Step3_Plus_Whole", "Step4a_Plus_DualCV", "Presubiculum_head")]
zp_p[, Label := paste0(gsub("_", " ", track), "\n(", sub("Step.*_", "", model), ")")]
zp_p[, p_use := fifelse(is.finite(zph_dualcv_p), zph_dualcv_p, zph_whole_p)]
pd <- ggplot(zp_p, aes(x = -log10(pmax(zph_global_p, 1e-4)), y = reorder(Label, zph_global_p))) +
  geom_vline(xintercept = -log10(0.05), linetype = "dashed", colour = "#C85A32", linewidth = 0.7) +
  geom_point(aes(colour = "Global PH test"), size = 2.8) +
  geom_point(aes(x = -log10(pmax(p_use, 1e-4)), colour = "MRI predictor PH test"), size = 2.6, shape = 17) +
  scale_colour_manual(values = c("Global PH test" = "#1E3A5F", "MRI predictor PH test" = "#1B7F79")) +
  labs(title = "d   Schoenfeld proportional-hazards audit (cox.zph)",
       subtitle = "Values left of dashed line (P >= 0.05) satisfy proportional hazards",
       x = expression(-log[10](P) ~ "(dashed = 0.05 threshold)"), y = NULL) +
  theme_pub

sfig2 <- (pa | pb) / (pc | pd) + plot_layout(heights = c(1, 1))
ggsave(file.path(FIG_DIR, "SuppFig2_TRIPOD_Calibration_Brier_IPCW.pdf"), sfig2, width = 13.8, height = 9.2, device = cairo_pdf)
ggsave(file.path(FIG_DIR, "SuppFig2_TRIPOD_Calibration_Brier_IPCW.png"), sfig2, width = 13.8, height = 9.2, dpi = 300)
cat("SAVED SuppFig2_TRIPOD_Calibration_Brier_IPCW.{pdf,png}\n")
