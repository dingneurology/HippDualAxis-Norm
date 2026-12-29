#!/usr/bin/env Rscript
# ==============================================================================
# Step 10b: Direct Statistical Tests of All Peer-Review Alternative Hypotheses:
#   1. Major #3: Stage B Hippocampal_tail cohort-stratified replication +
#      Ventricle (Inf-Lat-Vent / Lat-Vent in ADNI) & Peri-hippocampal CSF Fissure
#      (fissure_bi across ADNI & HABS-HD) partial-volume confounding control
#   2. Major #4: Du 2026 fixed-metric ablation (CA1_Sub_body / Whole / Presub / D_z)
#      across L0->L3 (3-cohort ADNI, MCSA, HABS-HD)
#   3. Major #5: HABS-HD tri-ethnic baseline profile, age*race + edu*race +
#      interview_language adjusted synergy/Cox, & continuous Hispanic memory slope
#   4. Minor #3: Brain reserve (A+T- high vs low/mid) continuous memory slope test
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(splines)
  library(survival)
  library(lme4)
  library(lmerTest)
  library(cocor)
  library(gamlss)
  library(gamlss.dist)
})

set.seed(20261225)

BASE_DIR <- Sys.getenv("HIPPDUALAXIS_ANALYSIS_DIR", unset = ".")
OUT_DIR  <- file.path(BASE_DIR, "results_step10")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

bl       <- fread(file.path(BASE_DIR, "data_harmonized/harmonized_baseline_subject.csv"))
sc       <- fread(file.path(BASE_DIR, "results_aim1/harmonized_normative_scores_scanlevel.csv"))
loco_oos <- fread(file.path(BASE_DIR, "results_aim1/harmonized_loco_oos_baseline_z.csv"))
extra    <- fread(file.path(BASE_DIR, "data_harmonized/step10_extra_covariates.csv"))
cog_long <- fread(file.path(BASE_DIR, "data_harmonized/harmonized_longitudinal_cognition.csv"))
mods_prod <- readRDS(file.path(BASE_DIR, "results_aim1/aim1_gamlss_production_models.rds"))

sc_bl <- sc[is_baseline_mri == 1]
z_cols <- grep("^(z_|centile_|z_clin_|dZ_|D_z_|CMD_)", names(sc_bl), value = TRUE)
dt <- merge(bl, sc_bl[, c("cohort", "participant_id", "visit", z_cols), with = FALSE],
            by = c("cohort", "participant_id", "visit"), all.x = TRUE)
dt <- merge(dt, extra[, .(cohort, participant_id, visit, fissure_bi, adni_inf_lat_vent, adni_lat_vent,
                          fs7_inf_lat_vent, fs7_lat_vent, interview_language)],
            by = c("cohort", "participant_id", "visit"), all.x = TRUE)
dt <- dt[qc_pass_mri == 1 & !is.na(z_Whole_hippocampus)]

# Standard transforms
dt[, `:=`(
  log_ptau217 = fifelse(is.finite(plasma_ptau217_primary) & plasma_ptau217_primary > 0, log(pmax(plasma_ptau217_primary, 1e-9)), NA_real_),
  log_c2n_raw = fifelse(is.finite(plasma_c2n_ptau217_ratio) & plasma_c2n_ptau217_ratio > 0, log(pmax(plasma_c2n_ptau217_ratio, 1e-9)), NA_real_),
  fiss_z      = as.numeric(scale(log(pmax(fissure_bi, 1)))),
  inf_vent_z  = as.numeric(scale(log(pmax(fifelse(is.finite(fs7_inf_lat_vent), fs7_inf_lat_vent, adni_inf_lat_vent), 1)))),
  lat_vent_z  = as.numeric(scale(log(pmax(fifelse(is.finite(fs7_lat_vent), fs7_lat_vent, adni_lat_vent), 1)))),
  spanish_lang = as.integer(interview_language == 2L)
)]

# Reconstruct exact 2024 AA 5-stage (bit-for-bit identical to 06_aim2_at_staging_dual_tau.R)
adni_t12 <- dt[cohort == "ADNI" & !is.na(tau_mtl_suvr) & tau_gap_days <= 365.25]
hd_t12   <- dt[cohort == "HABS-HD" & !is.na(tau_mtl_suvr) & tau_gap_days <= 365.25]
adni_mtl_q95  <- quantile(adni_t12[ab_pos_cl20_12m == 0 & is_cn == TRUE, tau_mtl_suvr], 0.95, na.rm = TRUE)
adni_meta_q95 <- quantile(adni_t12[ab_pos_cl20_12m == 0 & is_cn == TRUE, tau_meta_suvr], 0.95, na.rm = TRUE)
hd_mtl_off    <- 1.26
hd_neo_q95    <- quantile(hd_t12[ab_pos_cl20_12m == 0 & is_cn == TRUE, tau_neo_suvr], 0.95, na.rm = TRUE)

dt[, `:=`(tau_mtl_pos = NA_integer_, tau_neo_pos = NA_integer_, aa_stage = NA_character_)]
dt[cohort == "ADNI" & !is.na(ab_pos_cl20_12m) & !is.na(tau_mtl_suvr) & !is.na(tau_meta_suvr) & tau_gap_days <= 365.25, `:=`(
  tau_mtl_pos = as.integer(tau_mtl_suvr >= adni_mtl_q95),
  tau_neo_pos = as.integer(tau_meta_suvr >= adni_meta_q95)
)]
dt[cohort == "HABS-HD" & !is.na(ab_pos_cl20_12m) & !is.na(tau_mtl_suvr) & !is.na(tau_neo_suvr) & tau_gap_days <= 365.25, `:=`(
  tau_mtl_pos = as.integer(tau_mtl_suvr >= hd_mtl_off),
  tau_neo_pos = as.integer(tau_neo_suvr >= hd_neo_q95)
)]
dt[!is.na(tau_mtl_pos) & !is.na(tau_neo_pos), aa_stage := fcase(
  ab_pos_cl20_12m == 0 & tau_mtl_pos == 0 & tau_neo_pos == 0, "StageN_AnegTneg",
  ab_pos_cl20_12m == 1 & tau_mtl_pos == 0 & tau_neo_pos == 0, "StageA_AposTneg",
  ab_pos_cl20_12m == 1 & tau_mtl_pos == 1 & tau_neo_pos == 0, "StageB_AposTmtl",
  ab_pos_cl20_12m == 1 & tau_neo_pos == 1,                    "StageCD_AposTneo",
  ab_pos_cl20_12m == 0 & (tau_mtl_pos == 1 | tau_neo_pos == 1), "StageI_AnegTpos",
  default = NA_character_
)]
dt[, aa_stage := factor(aa_stage, levels = c("StageN_AnegTneg", "StageA_AposTneg", "StageB_AposTmtl", "StageCD_AposTneo", "StageI_AnegTpos"))]
cat("Exact 2024 AA Staging N =", sum(!is.na(dt$aa_stage)), "\n")
print(dt[!is.na(aa_stage), .N, by = .(cohort, aa_stage)])

# ==============================================================================
# PART 1: MAJOR CONCERN #3 — Stage B Hippocampal_tail Ventricle / CSF Defense
# ==============================================================================
st_rows <- list()
d_aa <- dt[cohort %in% c("ADNI", "HABS-HD") & !is.na(aa_stage) & is.finite(age_at_mri) & is.finite(female) & is.finite(education_years)]

run_stageB_test <- function(sub_d, coh_lbl, track_lbl, adj_lbl, extra_rhs = "") {
  n_N <- sum(sub_d$aa_stage == "StageN_AnegTneg")
  n_B <- sum(sub_d$aa_stage == "StageB_AposTmtl")
  if (n_B < 5) return(NULL)
  coh_term <- if (length(unique(sub_d$cohort)) > 1) " + cohort" else ""
  for (roi_col in c("z_Hippocampal_tail", "z_Whole_hippocampus", "z_CA1_Sub_body", "dZ_CA1SubHead_minus_Tail")) {
    fml <- as.formula(paste0(roi_col, " ~ aa_stage + age_at_mri + female + education_years", coh_term, extra_rhs))
    fit <- lm(fml, data = sub_d)
    sm <- summary(fit)$coefficients
    if ("aa_stageStageB_AposTmtl" %in% rownames(sm)) {
      b <- sm["aa_stageStageB_AposTmtl", ]
      st_rows[[length(st_rows) + 1L]] <<- data.table(
        cohort = coh_lbl, track = track_lbl, adjustment = adj_lbl, roi = roi_col,
        n_total = nrow(sub_d), n_StageN = n_N, n_StageB = n_B,
        beta_StageB = round(b["Estimate"], 3), se = round(b["Std. Error"], 3), p_val = signif(b["Pr(>|t|)"], 3)
      )
    }
  }
}

# Pooled + Cohort-stratified (Base vs +Hippocampal Fissure CSF vs +Inf-Lat-Vent & Lat-Vent in ADNI)
run_stageB_test(d_aa,                         "Pooled",  "All_Spectrum", "Base_AgeSexEdu", "")
run_stageB_test(d_aa[is.finite(fiss_z)],      "Pooled",  "All_Spectrum", "Plus_PeriHipp_Fissure_CSF", " + fiss_z")
run_stageB_test(d_aa[is_cn == TRUE],          "Pooled",  "Pure_CN",      "Base_AgeSexEdu", "")
run_stageB_test(d_aa[is_cn == TRUE & is.finite(fiss_z)], "Pooled", "Pure_CN", "Plus_PeriHipp_Fissure_CSF", " + fiss_z")

run_stageB_test(d_aa[cohort == "ADNI"],       "ADNI",    "All_Spectrum", "Base_AgeSexEdu", "")
run_stageB_test(d_aa[cohort == "ADNI" & is.finite(inf_vent_z) & is.finite(lat_vent_z)],
                "ADNI", "All_Spectrum", "Plus_InfLatVent_LatVent_Fissure", " + inf_vent_z + lat_vent_z + fiss_z")
run_stageB_test(d_aa[cohort == "ADNI" & is_cn == TRUE], "ADNI", "Pure_CN", "Base_AgeSexEdu", "")
run_stageB_test(d_aa[cohort == "ADNI" & is_cn == TRUE & is.finite(inf_vent_z) & is.finite(lat_vent_z)],
                "ADNI", "Pure_CN", "Plus_InfLatVent_LatVent_Fissure", " + inf_vent_z + lat_vent_z + fiss_z")

run_stageB_test(d_aa[cohort == "HABS-HD"],    "HABS-HD", "All_Spectrum", "Base_AgeSexEdu", "")
run_stageB_test(d_aa[cohort == "HABS-HD" & is.finite(fiss_z)], "HABS-HD", "All_Spectrum", "Plus_PeriHipp_Fissure_CSF", " + fiss_z")
run_stageB_test(d_aa[cohort == "HABS-HD" & is_cn == TRUE], "HABS-HD", "Pure_CN", "Base_AgeSexEdu", "")
run_stageB_test(d_aa[cohort == "HABS-HD" & is_cn == TRUE & is.finite(fiss_z)], "HABS-HD", "Pure_CN", "Plus_PeriHipp_Fissure_CSF", " + fiss_z")

# Also check Hittner's Z for ADNI CN Tau-PET controlling Inf-Lat-Vent + Lat-Vent + Fissure!
d_adni_cn_tau <- dt[cohort == "ADNI" & is_cn == TRUE & is.finite(tau_mtl_suvr) & is.finite(inf_vent_z) & is.finite(lat_vent_z) & is.finite(fiss_z) & is.finite(education_years)]
res_tau  <- resid(lm(rank(tau_mtl_suvr) ~ age_at_mri + female + education_years + inf_vent_z + lat_vent_z + fiss_z, data = d_adni_cn_tau))
res_tail <- resid(lm(rank(z_Hippocampal_tail) ~ age_at_mri + female + education_years + inf_vent_z + lat_vent_z + fiss_z, data = d_adni_cn_tau))
res_wh   <- resid(lm(rank(z_Whole_hippocampus) ~ age_at_mri + female + education_years + inf_vent_z + lat_vent_z + fiss_z, data = d_adni_cn_tau))
res_hd   <- resid(lm(rank(z_Whole_head) ~ age_at_mri + female + education_years + inf_vent_z + lat_vent_z + fiss_z, data = d_adni_cn_tau))
r_t_tau  <- cor(res_tail, res_tau); r_w_tau <- cor(res_wh, res_tau); r_h_tau <- cor(res_hd, res_tau)
z_tw <- cocor.dep.groups.overlap(r_t_tau, r_w_tau, cor(res_tail, res_wh), nrow(d_adni_cn_tau), test = "hittner2003")@hittner2003
z_th <- cocor.dep.groups.overlap(r_t_tau, r_h_tau, cor(res_tail, res_hd), nrow(d_adni_cn_tau), test = "hittner2003")@hittner2003
st_rows[[length(st_rows) + 1L]] <- data.table(
  cohort = "ADNI_HittnerZ", track = "Pure_CN_TauPET", adjustment = "Plus_InfLatVent_LatVent_Fissure",
  roi = sprintf("Tail(r=%.3f)_vs_Whole(r=%.3f)", r_t_tau, r_w_tau),
  n_total = nrow(d_adni_cn_tau), n_StageN = NA_integer_, n_StageB = NA_integer_,
  beta_StageB = round(z_tw$statistic, 3), se = NA_real_, p_val = signif(z_tw$p.value, 3)
)
st_rows[[length(st_rows) + 1L]] <- data.table(
  cohort = "ADNI_HittnerZ", track = "Pure_CN_TauPET", adjustment = "Plus_InfLatVent_LatVent_Fissure",
  roi = sprintf("Tail(r=%.3f)_vs_Head(r=%.3f)", r_t_tau, r_h_tau),
  n_total = nrow(d_adni_cn_tau), n_StageN = NA_integer_, n_StageB = NA_integer_,
  beta_StageB = round(z_th$statistic, 3), se = NA_real_, p_val = signif(z_th$p.value, 3)
)

stageB_def <- rbindlist(st_rows)
fwrite(stageB_def, file.path(OUT_DIR, "step10_stageB_ventricle_fissure_defense.csv"))

# ==============================================================================
# PART 2: MAJOR CONCERN #4 — Fixed-Metric Ablation across L0->L3 (3 Cohorts)
# ==============================================================================
# Compare fixed CA1_Sub_body & fixed D_z_7mod & fixed Whole_hippocampus alongside L0-L3
ab_orig <- fread(file.path(BASE_DIR, "results_step09/step09_du2026_ablation_ladder.csv"))
eval_fixed_col <- function(lbl, col_z, flip_sign = FALSE) {
  zz <- if (flip_sign) -dt[[col_z]] else dt[[col_z]]
  # 1. r(z, eTIV)
  r_etiv <- cor(zz, dt$eTIV_mm3, use = "complete.obs")
  # 2. MCSA MCI >= 70 <5% (or >95% for D_z)
  m_mci <- dt$cohort == "MCSA" & dt$dx_3cat == "MCI" & dt$age_at_mri >= 70
  m_neg <- dt$cohort == "MCSA" & dt$is_cn == TRUE & dt$age_at_mri >= 70 & dt$ab_pos_cl20_12m == 0
  if (col_z == "D_z_7mod") {
    # 7-df Mahalanobis distance D_z: theoretical 95th centile cutoff = sqrt(qchisq(0.95, df = 7)) = 3.7506
    dz_cut95 <- sqrt(qchisq(0.95, df = 7))
    det_mci <- 100 * mean(dt$D_z_7mod[m_mci] > dz_cut95, na.rm = TRUE)
    fp_neg  <- 100 * mean(dt$D_z_7mod[m_neg] > dz_cut95, na.rm = TRUE)
  } else {
    det_mci <- 100 * mean(zz[m_mci] < -1.64485, na.rm = TRUE)
    fp_neg  <- 100 * mean(zz[m_neg] < -1.64485, na.rm = TRUE)
  }
  # 3. AA Stage B Pure CN beta
  d_b <- dt[cohort %in% c("ADNI", "HABS-HD") & is_cn == TRUE & !is.na(aa_stage) & is.finite(age_at_mri) & is.finite(female) & is.finite(education_years)]
  d_b[, z_tmp := if (flip_sign) -get(col_z) else get(col_z)]
  sm_b <- summary(lm(z_tmp ~ aa_stage + age_at_mri + female + education_years + cohort, data = d_b))$coefficients["aa_stageStageB_AposTmtl", ]
  # 4. HABS-HD CN p-tau217 partial Spearman
  d_p <- dt[cohort == "HABS-HD" & is_cn == TRUE & is.finite(log_ptau217) & is.finite(age_at_mri) & is.finite(female) & is.finite(education_years)]
  d_p[, z_tmp := if (flip_sign) -get(col_z) else get(col_z)]
  rp <- cor.test(resid(lm(rank(z_tmp) ~ age_at_mri + female + education_years, data = d_p)),
                 resid(lm(rank(log_ptau217) ~ age_at_mri + female + education_years, data = d_p)))
  # 5. ADNI MCI Cox HR & C-index
  d_h <- dt[cohort == "ADNI" & dx_3cat == "MCI" & is.finite(conv_mci_to_dem_years) & conv_mci_to_dem_years > 0 &
            !is.na(conv_mci_to_dem_event) & is.finite(abeta_centiloid) & is.finite(education_years) & !is.na(apoe4_carrier)]
  d_h[, z_tmp := if (flip_sign) -get(col_z) else get(col_z)]
  fh <- coxph(Surv(conv_mci_to_dem_years, conv_mci_to_dem_event) ~ I(-z_tmp) + age_at_mri + female + education_years + apoe4_carrier + abeta_centiloid, data = d_h)
  sh <- summary(fh)$coefficients["I(-z_tmp)", ]
  # 6. MCSA Aβ- CN Cox HR
  d_mn <- dt[cohort == "MCSA" & is_cn == TRUE & ab_pos_cl20_12m == 0 & is.finite(conv_cn_to_impaired_years) &
             conv_cn_to_impaired_years > 0 & !is.na(conv_cn_to_impaired_event) & is.finite(education_years) & !is.na(apoe4_carrier)]
  d_mn[, z_tmp := if (flip_sign) -get(col_z) else get(col_z)]
  fm <- coxph(Surv(conv_cn_to_impaired_years, conv_cn_to_impaired_event) ~ I(-z_tmp) + age_at_mri + female + education_years + apoe4_carrier, data = d_mn)
  sm_m <- summary(fm)$coefficients["I(-z_tmp)", ]

  data.table(
    rung = lbl, metric = col_z, r_z_eTIV = round(r_etiv, 4),
    mcsa_mci70_lt5_pct = round(det_mci, 2), mcsa_aneg70_fp_pct = round(fp_neg, 2),
    stageB_cn_beta = round(sm_b["Estimate"], 3), stageB_cn_p = signif(sm_b["Pr(>|t|)"], 3),
    habshd_cn_ptau_rho = round(unname(rp$estimate), 4), habshd_cn_ptau_p = signif(rp$p.value, 3),
    adni_mci_HR = round(exp(sh["coef"]), 3), adni_mci_C = round(summary(fh)$concordance[1], 4),
    mcsa_aneg_HR = round(exp(sm_m["coef"]), 3), mcsa_aneg_p = signif(sm_m["Pr(>|z|)"], 3)
  )
}

fixed_ab <- rbindlist(list(
  eval_fixed_col("L3_Fixed_Whole_hippocampus", "z_Whole_hippocampus", FALSE),
  eval_fixed_col("L3_Fixed_Whole_body",        "z_Whole_body",        FALSE),
  eval_fixed_col("L3_Fixed_CA1_Sub_body",      "z_CA1_Sub_body",      FALSE),
  eval_fixed_col("L3_Fixed_Hippocampal_tail",  "z_Hippocampal_tail",  FALSE),
  eval_fixed_col("L3_Fixed_Presubiculum_head", "z_Presubiculum_head", FALSE),
  eval_fixed_col("L3_Fixed_Multivariate_Dz",   "D_z_7mod",            TRUE)
))
fwrite(fixed_ab, file.path(OUT_DIR, "step10_du2026_fixed_metric_ablation.csv"))

# ==============================================================================
# PART 3: MAJOR CONCERN #5 — HABS-HD Tri-Ethnic Demographics, Confounders &
#         Continuous Longitudinal Episodic Memory Slope
# ==============================================================================
d_hd <- dt[cohort == "HABS-HD" & eth_group %in% c("White", "Black", "Hispanic")]
d_hd[, eth_group := factor(eth_group, levels = c("White", "Black", "Hispanic"))]

# 3a. Ethnoracially stratified baseline & conversion profile
eth_demo <- d_hd[, .(
  N_total = .N,
  Age_mean = round(mean(age_at_mri, na.rm = TRUE), 1),
  Age_SD   = round(sd(age_at_mri, na.rm = TRUE), 1),
  Age_ge70_pct = round(100 * mean(age_at_mri >= 70, na.rm = TRUE), 1),
  Female_pct   = round(100 * mean(female == 1, na.rm = TRUE), 1),
  Edu_mean     = round(mean(education_years, na.rm = TRUE), 1),
  Edu_SD       = round(sd(education_years, na.rm = TRUE), 1),
  Spanish_pct  = round(100 * mean(spanish_lang == 1, na.rm = TRUE), 1),
  APOE4_pct    = round(100 * mean(apoe4_carrier == 1, na.rm = TRUE), 1),
  AB_PET_pos_pct = round(100 * mean(ab_pos_cl20_12m == 1, na.rm = TRUE), 1),
  Tau_MTL_pos_pct = round(100 * mean(tau_mtl_pos == 1, na.rm = TRUE), 1),
  KING_ge2_pct = round(100 * mean(king_mri_scale >= 2, na.rm = TRUE), 1),
  CN_n         = sum(is_cn == TRUE, na.rm = TRUE),
  CN_FU_med_yr = round(median(conv_cn_to_impaired_years[is_cn == TRUE & conv_cn_to_impaired_years > 0], na.rm = TRUE), 2),
  CN_conv_events = sum(conv_cn_to_impaired_event[is_cn == TRUE & conv_cn_to_impaired_years > 0] == 1, na.rm = TRUE),
  CN_conv_pct  = round(100 * mean(conv_cn_to_impaired_event[is_cn == TRUE & conv_cn_to_impaired_years > 0] == 1, na.rm = TRUE), 1),
  BL_mem_mean  = round(mean(cogn_memory[is_cn == TRUE], na.rm = TRUE), 2)
), by = eth_group]
fwrite(eth_demo, file.path(OUT_DIR, "step10_habshd_triethnic_demographics.csv"))

# 3b. Confounder-adjusted 3-way synergy & Cox homogeneity (+ age*eth + edu*eth + spanish_lang)
d_syn <- d_hd[is.finite(log_ptau217) & is.finite(king_mri_scale) & is.finite(education_years) & !is.na(spanish_lang)]
d_syn[, `:=`(pt_z = as.numeric(scale(log_ptau217)), king_z = as.numeric(scale(king_mri_scale)),
             age_z = as.numeric(scale(age_at_mri)), edu_z = as.numeric(scale(education_years)))]
m_syn_red <- lm(z_Whole_hippocampus ~ (pt_z + king_z) * eth_group + age_z * eth_group + edu_z * eth_group + female + spanish_lang, data = d_syn)
m_syn_ful <- lm(z_Whole_hippocampus ~ pt_z * king_z * eth_group + age_z * eth_group + edu_z * eth_group + female + spanish_lang, data = d_syn)
p_3way_adj <- anova(m_syn_red, m_syn_ful)[2, "Pr(>F)"]

conf_rows <- list(data.table(
  analysis = "Synergy_3Way_Adjusted_AgeEth_EduEth_Lang", ethnicity = "All_3_Groups",
  roi = "Whole_hippocampus", n = nrow(d_syn), events = NA_integer_,
  estimate = NA_real_, se = NA_real_, p_val = signif(p_3way_adj, 3)
))

for (eg in c("White", "Black", "Hispanic")) {
  ds <- d_syn[eth_group == eg]
  lang_term <- if (length(unique(na.omit(ds$spanish_lang))) > 1L) " + spanish_lang" else ""
  ms <- lm(as.formula(paste0("z_Whole_hippocampus ~ pt_z * king_z + age_z + edu_z + female", lang_term)), data = ds)
  sm <- summary(ms)$coefficients
  for (trm in c("pt_z", "king_z", "pt_z:king_z")) {
    if (trm %in% rownames(sm)) {
      conf_rows[[length(conf_rows) + 1L]] <- data.table(
        analysis = paste0("Synergy_AdjLang_", trm), ethnicity = eg,
        roi = "Whole_hippocampus", n = nrow(ds), events = NA_integer_,
        estimate = round(sm[trm, "Estimate"], 4), se = round(sm[trm, "Std. Error"], 4),
        p_val = signif(sm[trm, "Pr(>|t|)"], 3)
      )
    }
  }
}

# Adjusted Cox homogeneity (+ age*eth + edu*eth + spanish_lang)
d_hcox <- d_hd[is_cn == TRUE & is.finite(conv_cn_to_impaired_years) & conv_cn_to_impaired_years > 0 &
               !is.na(conv_cn_to_impaired_event) & is.finite(log_ptau217) & is.finite(education_years) &
               !is.na(apoe4_carrier) & !is.na(spanish_lang)]
d_hcox[, `:=`(pt_z = as.numeric(scale(log_ptau217)), age_z = as.numeric(scale(age_at_mri)), edu_z = as.numeric(scale(education_years)))]
fc_red <- coxph(Surv(conv_cn_to_impaired_years, conv_cn_to_impaired_event) ~ I(-z_Whole_hippocampus) + eth_group +
                  age_z * eth_group + edu_z * eth_group + female + apoe4_carrier + pt_z + spanish_lang, data = d_hcox)
fc_ful <- coxph(Surv(conv_cn_to_impaired_years, conv_cn_to_impaired_event) ~ I(-z_Whole_hippocampus) * eth_group +
                  age_z * eth_group + edu_z * eth_group + female + apoe4_carrier + pt_z + spanish_lang, data = d_hcox)
p_cox_het_adj <- anova(fc_red, fc_ful, test = "Chisq")[2, "Pr(>|Chi|)"]
conf_rows[[length(conf_rows) + 1L]] <- data.table(
  analysis = "Cox_Homogeneity_Adjusted_AgeEth_EduEth_Lang", ethnicity = "All_3_Groups",
  roi = "Whole_hippocampus", n = nrow(d_hcox), events = sum(d_hcox$conv_cn_to_impaired_event),
  estimate = NA_real_, se = NA_real_, p_val = signif(p_cox_het_adj, 3)
)
for (eg in c("White", "Black", "Hispanic")) {
  ds <- d_hcox[eth_group == eg]
  lang_term <- if (length(unique(na.omit(ds$spanish_lang))) > 1L) " + spanish_lang" else ""
  for (rnm in c("z_Whole_hippocampus", "z_Presubiculum_head")) {
    ds[, rx := -get(rnm)]
    ff <- coxph(as.formula(paste0("Surv(conv_cn_to_impaired_years, conv_cn_to_impaired_event) ~ rx + age_z + edu_z + female + apoe4_carrier + pt_z", lang_term)), data = ds)
    sm <- summary(ff)$coefficients["rx", ]
    conf_rows[[length(conf_rows) + 1L]] <- data.table(
      analysis = "Cox_AdjLang", ethnicity = eg, roi = sub("^z_", "", rnm),
      n = nrow(ds), events = sum(ds$conv_cn_to_impaired_event),
      estimate = round(exp(sm["coef"]), 3), se = round(sm["se(coef)"], 3), p_val = signif(sm["Pr(>|z|)"], 3)
    )
  }
}
conf_dt <- rbindlist(conf_rows)
fwrite(conf_dt, file.path(OUT_DIR, "step10_habshd_triethnic_confounder_adjusted.csv"))

# 3c. Ethnoracially stratified CONTINUOUS longitudinal episodic memory slope LMM in HABS-HD CN
cog_hd <- cog_long[cohort == "HABS-HD" & is.finite(cogn_memory) & is.finite(years_from_bl_mri)]
cog_hd <- merge(cog_hd, d_hd[is_cn == TRUE, .(participant_id, eth_group, age_at_mri, female, education_years,
                                               apoe4_carrier, log_ptau217, spanish_lang,
                                               z_Whole_hippocampus, z_CA1_Sub_body, z_Presubiculum_head)],
                by = "participant_id", all = FALSE)
cog_hd[, log_vis := log(pmax(as.numeric(cogn_visit_number), 1))]
mem_rows <- list()
for (eg in c("White", "Black", "Hispanic")) {
  dm <- cog_hd[eth_group == eg & is.finite(log_ptau217) & is.finite(education_years) & !is.na(spanish_lang)]
  n_subj <- length(unique(dm$participant_id))
  lang_term <- if (length(unique(na.omit(dm$spanish_lang))) > 1L) " + spanish_lang" else ""
  for (rnm in c("z_Whole_hippocampus", "z_CA1_Sub_body", "z_Presubiculum_head")) {
    dm[, zx := get(rnm)]
    fml_rs <- as.formula(paste0("cogn_memory ~ years_from_bl_mri * zx + years_from_bl_mri * log_ptau217 + age_at_mri + female + education_years", lang_term, " + log_vis + (1 + years_from_bl_mri | participant_id)"))
    fml_ri <- as.formula(paste0("cogn_memory ~ years_from_bl_mri * zx + years_from_bl_mri * log_ptau217 + age_at_mri + female + education_years", lang_term, " + log_vis + (1 | participant_id)"))
    fit_m <- tryCatch(lmer(fml_rs, data = dm, REML = FALSE), error = function(e) lmer(fml_ri, data = dm, REML = FALSE))
    sm <- summary(fit_m)$coefficients
    mem_rows[[length(mem_rows) + 1L]] <- data.table(
      ethnicity = eg, roi = sub("^z_", "", rnm), n_subj = n_subj, n_obs = nrow(dm),
      beta_intercept = round(sm["zx", "Estimate"], 4), p_intercept = signif(sm["zx", "Pr(>|t|)"], 3),
      beta_slope_yr  = round(sm["years_from_bl_mri:zx", "Estimate"], 4),
      se_slope_yr    = round(sm["years_from_bl_mri:zx", "Std. Error"], 4),
      p_slope_yr     = signif(sm["years_from_bl_mri:zx", "Pr(>|t|)"], 3)
    )
  }
}
eth_mem <- rbindlist(mem_rows)
fwrite(eth_mem, file.path(OUT_DIR, "step10_habshd_triethnic_memory_slope.csv"))

# ==============================================================================
# PART 4: MINOR #3 — Brain Reserve (A+T- High vs Low/Mid) Continuous Memory Slope
# ==============================================================================
d_res <- dt[cohort %in% c("ADNI", "HABS-HD") & is_cn == TRUE & aa_stage == "StageA_AposTneg"]
d_res[, high_reserve := as.integer(z_CA1_Sub_head > 0)]
cog_res <- merge(cog_long[cohort %in% c("ADNI", "HABS-HD") & is.finite(cogn_memory) & is.finite(years_from_bl_mri)],
                 d_res[, .(cohort, participant_id, high_reserve, z_Whole_hippocampus, z_CA1_Sub_head,
                           age_at_mri, female, education_years, abeta_centiloid)],
                 by = c("cohort", "participant_id"), all = FALSE)
cog_res <- cog_res[is.finite(education_years) & is.finite(abeta_centiloid)]
cog_res[, log_vis := log(pmax(as.numeric(cogn_visit_number), 1))]
cat("Brain reserve A+T- CN longitudinal memory breakdown:\n")
print(cog_res[, .(n_obs = .N, n_subj = uniqueN(participant_id)), by = cohort])
coh_term_r <- if (uniqueN(cog_res$cohort) > 1L) " + cohort" else ""
fit_r_bin <- tryCatch(
  lmer(as.formula(paste0("cogn_memory ~ years_from_bl_mri * high_reserve + age_at_mri + female + education_years + abeta_centiloid", coh_term_r, " + log_vis + (1 + years_from_bl_mri | participant_id)")), data = cog_res, REML = FALSE),
  error = function(e) lmer(as.formula(paste0("cogn_memory ~ years_from_bl_mri * high_reserve + age_at_mri + female + education_years + abeta_centiloid", coh_term_r, " + log_vis + (1 | participant_id)")), data = cog_res, REML = FALSE)
)
fit_r_cnt <- tryCatch(
  lmer(as.formula(paste0("cogn_memory ~ years_from_bl_mri * z_Whole_hippocampus + age_at_mri + female + education_years + abeta_centiloid", coh_term_r, " + log_vis + (1 + years_from_bl_mri | participant_id)")), data = cog_res, REML = FALSE),
  error = function(e) lmer(as.formula(paste0("cogn_memory ~ years_from_bl_mri * z_Whole_hippocampus + age_at_mri + female + education_years + abeta_centiloid", coh_term_r, " + log_vis + (1 | participant_id)")), data = cog_res, REML = FALSE)
)
sr_b <- summary(fit_r_bin)$coefficients
sr_c <- summary(fit_r_cnt)$coefficients
br_dt <- rbindlist(list(
  data.table(model = "AposTneg_CN_HighReserve_Binary", n_subj = length(unique(cog_res$participant_id)),
             n_obs = nrow(cog_res), beta_intercept = round(sr_b["high_reserve", "Estimate"], 4),
             p_intercept = signif(sr_b["high_reserve", "Pr(>|t|)"], 3),
             beta_slope_yr = round(sr_b["years_from_bl_mri:high_reserve", "Estimate"], 4),
             p_slope_yr = signif(sr_b["years_from_bl_mri:high_reserve", "Pr(>|t|)"], 3)),
  data.table(model = "AposTneg_CN_WholeHipp_Continuous", n_subj = length(unique(cog_res$participant_id)),
             n_obs = nrow(cog_res), beta_intercept = round(sr_c["z_Whole_hippocampus", "Estimate"], 4),
             p_intercept = signif(sr_c["z_Whole_hippocampus", "Pr(>|t|)"], 3),
             beta_slope_yr = round(sr_c["years_from_bl_mri:z_Whole_hippocampus", "Estimate"], 4),
             p_slope_yr = signif(sr_c["years_from_bl_mri:z_Whole_hippocampus", "Pr(>|t|)"], 3))
))
fwrite(br_dt, file.path(OUT_DIR, "step10_brain_reserve_memory_slope_test.csv"))

cat("\n=== STEP 10b SUMMARY ===\n")
cat("\n--- 1. Stage B Ventricle/Fissure Defense ---\n"); print(stageB_def)
cat("\n--- 2a. Fixed-Metric L3 Ablation ---\n"); print(fixed_ab)
cat("\n--- 3a. HABS-HD Tri-Ethnic Demographics ---\n"); print(eth_demo)
cat("\n--- 3b. HABS-HD Tri-Ethnic Confounder-Adjusted ---\n"); print(conf_dt)
cat("\n--- 3c. HABS-HD Tri-Ethnic Continuous Memory Slope ---\n"); print(eth_mem)
cat("\n--- 4. Brain Reserve Continuous Memory Slope (A+T- CN) ---\n"); print(br_dt)
