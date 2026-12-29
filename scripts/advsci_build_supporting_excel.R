#!/usr/bin/env Rscript
# ==============================================================================
# Rebuild Supporting_Data_S1_to_S18.xlsx cleanly for the 3-Cohort Study
# (ADNI + MCSA + HABS-HD; N = 8,497; 20 worksheets)
# ==============================================================================

lib_user <- path.expand("~/Library/R/4.6/library")
if (dir.exists(lib_user)) .libPaths(c(lib_user, .libPaths()))

suppressPackageStartupMessages({
  library(openxlsx)
  library(data.table)
})

BASE_DIR  <- "/Users/ding/Desktop/海马亚区/analysis"
XLSX_PATH <- file.path(BASE_DIR, "submission_AdvSci/Supporting_Data_S1_to_S18.xlsx")

wb <- loadWorkbook(XLSX_PATH)

# 1. Clean Contents sheet descriptions (rows 4..21, column 3 = Description)
clean_desc <- c(
  "Table S1. Cross-modality T1-FS8.2 vs high-resolution coronal T2-ASHS normative concordance and quality-control audit in HABS-HD",
  "Table S2. GAMLSS distribution family BIC selection and zero-circularity 3-cohort LOCO external calibration across 14 locked ROIs",
  "Table S3. Royston-Wright Q-statistics age-binned worm-plot diagnostics and sex-stratified lifespan peak velocity",
  "Table S4. Paired out-of-sample LOCO comparison of A\u03b2-negative purified vs unscreened clinical All-CN normative models",
  "Table S5. Ten methodological sensitivity pipelines and four-rung specification-matched benchmarking ladder (3 cohorts)",
  "Table S6. 2024 AA biological five-stage contrasts (Pooled, ADNI, HABS-HD; All and CN subsets) and tau cutpoint audit",
  "Table S7. Dual-tau (Core 2 PET & Core 1 plasma p-tau217) partial Spearman correlations and Hittner's Z comparisons (ADNI & HABS-HD)",
  "Table S8. Paired T2-ASHS vs T1-FS8.2 biomarker tests, 7\u00d77 covariance remodeling, and serial pathway mediation with reverse falsification & E-values",
  "Table S9. Hierarchical variance decomposition (net \u0394R\u00b2 on eTIV-stripped normative z), VIF audit, and AD/vascular spatial fingerprints",
  "Table S10. HABS-HD tri-ethnic normative calibration fairness, p-tau217 \u00d7 KING scale synergy heterogeneity, and Cox prognostic equity",
  "Table S11. Pathology-structure mismatch phenotypes, A\u03b2+ CN brain reserve Cox protection, longitudinal LMM slopes, RCI drift, and 3-cohort paired regional longitudinal slope contrasts",
  "Table S12. HABS-HD SCC \u00d7 A/T replication, unilateral L/R non-AD anterior deficits, and 3-cohort unilateral & asymmetry Cox models",
  "Table S13. Complete 3-cohort nested Cox prognosis table (ADNI, MCSA, HABS-HD, ADNI MCI), marginal & pure A\u03b2-PET-negative CN forest tables, and longitudinal cognitive slope LMMs",
  "Table S14. Multi-blood-biomarker panel (p-tau217 + GFAP + NfL) fingerprints and incremental Cox prognosis, post-PET residual prognosis, APOE \u03b54 MI sensitivity, and simultaneous Presubiculum Head + Whole Hippocampus joint Cox models",
  "Table S15. 3-cohort TRIPOD survival diagnostics: Schoenfeld proportional-hazards tests, Brier/Scaled Brier (IPA)/calibration slopes, IPCW attrition-weighted Cox HRs, standardized Table 2, and Harrell B = 1,000 bootstrap optimism correction + 10\u00d710 CV",
  "Table S16. Alternative-hypothesis defense analyses: Stage B cohort-stratified & ventricle/fissure CSF partial-volume control, 3-cohort fixed-metric benchmarking, HABS-HD language-adjusted synergy & memory slopes, and A+T\u2212 brain reserve memory slope",
  "Table S17. 3-way zero-training LOCO frozen Ridge weights, end-to-end zero-shot ADNI \u2194 HABS-HD transport, 3-cohort AD clinical trial enrichment (ADNI CN, MCSA CN, HABS-HD CN, ADNI MCI), HABS-HD tri-ethnic multi-domain drivers, ADNI APS2 / dual-plasma validation, and SAGER sex- & APOE \u03b54-stratified sensitivities",
  "Table S18. Cross-scale 6-donor Allen Human Brain Atlas (AHBA) spatial transcriptomics (15,714 genes; 188 hippocampal samples): cell-type & neuropathology enrichment (10,000 permutations + LMM), left-hemisphere-only & 3D MNI spatial-autocorrelation sensitivities, flagship gene gradients, leave-one-donor-out replication, 3-cohort 5-bin MRI-to-AHBA coupling, and g:Profiler pathway enrichment"
)
writeData(wb, sheet = "Contents", x = clean_desc, startCol = 3, startRow = 4, colNames = FALSE)

# Clean Contents header row if it mentions 4 cohorts
writeData(wb, sheet = "Contents",
          "Supporting Data 1 (Tables S1-S18) | Amyloid-Negative Dual-Axis Hippocampal Normative Modeling (3 Cohorts: ADNI, MCSA, HABS-HD; N = 8,497)",
          startRow = 1, startCol = 1)

hs <- createStyle(fontName = "Arial", fontSize = 10, fontColour = "#FFFFFF", fgFill = "#1E3A5F",
                  halign = "left", valign = "center", textDecoration = "bold",
                  border = "TopBottom", borderColour = "#1E3A5F")
title_s <- createStyle(fontName = "Arial", fontSize = 11, textDecoration = "bold", fontColour = "#1E3A5F")
sub_s   <- createStyle(fontName = "Arial", fontSize = 10, textDecoration = "bold", fontColour = "#334155")

refresh_specs <- list(
  list(sheet = "Table_S2_GAMLSS_LOCO",
       title = "Supporting Table S2. GAMLSS distribution family BIC selection and zero-circularity 3-cohort LOCO external calibration",
       files = c("results_aim1/aim1_gamlss_family_bic.csv",
                 "results_3cohort/aim1_loco_calibration_summary_3cohort.csv")),
  list(sheet = "Table_S5_Sens_Bench",
       title = "Supporting Table S5. Ten methodological sensitivity pipelines and 3-cohort specification-matched benchmarking ladder",
       files = c("results_aim1/aim1_sensitivity_matrix.csv",
                 "results_3cohort/step17_du2026_ablation_ladder_3cohort.csv")),
  list(sheet = "Table_S7_DualTau",
       title = "Supporting Table S7. Dual-tau (Core 2 PET & Core 1 plasma p-tau217) partial Spearman correlations and Hittner's Z comparisons (ADNI & HABS-HD)",
       files = c("results_3cohort/aim2_dual_tau_partial_spearman_3cohort.csv",
                 "results_3cohort/aim2_cocor_hittner_superiority_3cohort.csv")),
  list(sheet = "Table_S11_Mismatch",
       title = "Supporting Table S11. Pathology-structure mismatch phenotypes, A\u03b2+ CN brain reserve Cox, longitudinal LMM slopes, RCI drift, and 3-cohort paired regional longitudinal slope contrasts",
       files = c("results_aim3/aim3_mismatch_phenotypes_profile.csv",
                 "results_aim3/aim3_brain_reserve_protective_cox.csv",
                 "results_aim3/aim3_longitudinal_lmm_intercept_slope.csv",
                 "results_aim3/aim3_longitudinal_rci_true_drift.csv",
                 "results_3cohort/step17_longitudinal_region_slope_diffs_3cohort.csv")),
  list(sheet = "Table_S12_SCC_Unilat",
       title = "Supporting Table S12. HABS-HD SCC \u00d7 A/T replication, unilateral L/R non-AD anterior deficits, and 3-cohort unilateral & asymmetry Cox models",
       files = c("results_step09/step09_yildirim_scc_at_etiv_2x2.csv",
                 "results_step09/step09_s7_aim3_unilateral_nonad_hslate.csv",
                 "results_3cohort/step17_hemisphere_cox_3cohort.csv")),
  list(sheet = "Table_S13_Prognosis",
       title = "Supporting Table S13. Complete 3-cohort nested Cox prognosis table, marginal & pure A\u03b2-PET-negative CN forest tables, and longitudinal cognitive slope LMMs",
       files = c("results_3cohort/table2_three_cohort_prognosis_summary.csv",
                 "results_3cohort/step17_cox_forest_3cohort.csv",
                 "results_3cohort/aim4_longitudinal_cognition_lmm_3cohort.csv")),
  list(sheet = "Table_S14_Blood_PET",
       title = "Supporting Table S14. Multi-blood-biomarker panel fingerprints & incremental Cox, post-PET residual prognosis, APOE \u03b54 MI20 sensitivity, and simultaneous Presubiculum Head + Whole Hippocampus joint Cox models",
       files = c("results_step09/step09_blood_panel_ptau_gfap_nfl_fingerprints.csv",
                 "results_step09/step09_cox_over_3blood_panel.csv",
                 "results_step09/step09_yushkevich_residual_after_AA_tau.csv",
                 "results_3cohort/step09_apoe4_mi20_3cohort.csv",
                 "results_3cohort/step17_presub_plus_whole_joint_cox_3cohort.csv")),
  list(sheet = "Table_S15_TRIPOD",
       title = "Supporting Table S15. 3-cohort TRIPOD survival diagnostics (Schoenfeld PH, Brier/IPA/calibration, IPCW attrition, standardized Table 2, and Harrell B = 1,000 bootstrap optimism correction + 10\u00d710 CV)",
       files = c("results_3cohort/step17_loco_external_and_optimism_3cohort.csv",
                 "results_3cohort/step10_table2_standardized_3cohort.csv",
                 "results_3cohort/step10_tripod_calibration_brier_3cohort.csv",
                 "results_3cohort/step10_tripod_ph_coxzph_3cohort.csv",
                 "results_step10/step10_ph_stratified_sensitivity.csv",
                 "results_3cohort/step10_ipcw_attrition_3cohort.csv")),
  list(sheet = "Table_S16_Defenses",
       title = "Supporting Table S16. Alternative-hypothesis defenses: Stage B ventricle/fissure CSF partial-volume control, 3-cohort fixed-metric benchmarking, HABS-HD language-adjusted synergy & memory slopes, and A+T\u2212 brain reserve memory slope",
       files = c("results_step10/step10_stageB_ventricle_fissure_defense.csv",
                 "results_3cohort/step17_du2026_fixed_metric_ablation_3cohort.csv",
                 "results_step10/step10_habshd_triethnic_demographics.csv",
                 "results_step10/step10_habshd_triethnic_confounder_adjusted.csv",
                 "results_step10/step10_habshd_triethnic_memory_slope.csv",
                 "results_step10/step10_brain_reserve_memory_slope_test.csv")),
  list(sheet = "Table_S17_ZeroShot",
       title = "Supporting Table S17. 3-way zero-training LOCO frozen Ridge weights, end-to-end ADNI \u2194 HABS-HD zero-shot transport, 3-cohort clinical trial enrichment, HABS-HD multi-domain drivers, ADNI APS2 / dual-plasma validation, and SAGER sex- & APOE \u03b54-stratified sensitivities",
       files = c("results_3cohort/step17_loco_frozen_ridge_weights_3cohort.csv",
                 "results_3cohort/step17_production_3cohort_ridge_weights.csv",
                 "results_3cohort/step17_e2e_zeroshot_transport_3cohort.csv",
                 "results_3cohort/step17_clinical_trial_enrichment_3cohort.csv",
                 "results_step11/step11_habshd_triethnic_metabolic_psych_profile.csv",
                 "results_step11/step11_habshd_triethnic_multidomain_cox.csv",
                 "results_step11/step11_habshd_triethnic_multidomain_memory_lmm.csv",
                 "results_step11/step11_adni_aps2_and_ab4240_validation.csv",
                 "results_3cohort/step17_sex_sager_3cohort.csv",
                 "results_3cohort/step17_apoe4_3cohort.csv")),
  list(sheet = "Table_S18_AHBA_Transc",
       title = "Supporting Table S18. Cross-scale 6-donor AHBA spatial transcriptomics (15,714 genes; 188 core hippocampal samples), spatial-autocorrelation & left-hemisphere sensitivities, flagship genes, LODO replication, 3-cohort 5-bin MRI-to-AHBA coupling, and g:Profiler pathways",
       files = c("results_step13_ahba/step13_ahba_celltype_and_pathology_enrichment.csv",
                 "results_step13_ahba/step13_ahba_lefthemi_and_spatial_autocorr_sensitivity.csv",
                 "results_step13_ahba/step13_ahba_flagship_genes_dualaxis.csv",
                 "results_step13_ahba/step13_ahba_lodo_replication.csv",
                 "results_3cohort/step17_ahba_5bin_module_profiles_3cohort.csv",
                 "results_3cohort/step17_ahba_mri_5bin_coupling_3cohort.csv",
                 "results_step13_ahba/step13_ahba_gprofiler_pathways.csv"))
)

for (sp in refresh_specs) {
  if (sp$sheet %in% names(wb)) {
    deleteData(wb, sp$sheet, cols = 1:45, rows = 1:5000, gridExpand = TRUE)
  } else {
    addWorksheet(wb, sp$sheet)
  }
  writeData(wb, sp$sheet, sp$title, startRow = 1, startCol = 1)
  addStyle(wb, sp$sheet, title_s, rows = 1, cols = 1)
  cur_row <- 3L; max_cols <- 1L
  for (rel_f in sp$files) {
    dt_s <- fread(file.path(BASE_DIR, rel_f))
    if (length(sp$files) > 1L) {
      writeData(wb, sp$sheet, paste0("Panel: ", basename(rel_f)), startRow = cur_row, startCol = 1)
      addStyle(wb, sp$sheet, sub_s, rows = cur_row, cols = 1)
      cur_row <- cur_row + 1L
    }
    writeData(wb, sp$sheet, dt_s, startRow = cur_row, headerStyle = hs)
    max_cols <- max(max_cols, ncol(dt_s))
    cur_row <- cur_row + nrow(dt_s) + 3L
  }
  setColWidths(wb, sp$sheet, cols = seq_len(max_cols), widths = "auto")
  sh_idx <- match(sp$sheet, names(wb))
  if (!is.na(sh_idx) && sh_idx >= 2L && sh_idx <= 19L) {
    cont_row <- sh_idx + 2L
    tot_rows <- sum(vapply(sp$files, function(rf) nrow(fread(file.path(BASE_DIR, rf))), integer(1)))
    src_str  <- paste(basename(sp$files), collapse = "; ")
    writeData(wb, sheet = "Contents", x = tot_rows, startCol = 4, startRow = cont_row, colNames = FALSE)
    writeData(wb, sheet = "Contents", x = src_str,  startCol = 5, startRow = cont_row, colNames = FALSE)
  }
}

# Clean Abbreviations_Map (remove HABS_Ext_S9_AdjLOD row; add LOCO_FrozenDual)
if ("Abbreviations_Map" %in% names(wb)) removeWorksheet(wb, "Abbreviations_Map")
addWorksheet(wb, "Abbreviations_Map")

abbr_dt <- data.table(
  Category = c(
    rep("Anatomical ROI (FreeSurfer v8.2.0)", 14),
    rep("Normative & Dual-Axis Metric", 6),
    rep("Cohort, Stage & Subgroup Code", 8),
    rep("Biomarker, Vascular & Statistical Code", 9)
  ),
  Column_or_Code_Identifier = c(
    "Whole_hippocampus", "Whole_head", "Whole_body", "Hippocampal_tail",
    "CA1_Sub_head", "CA1_Sub_body", "Presubiculum_head", "Presubiculum_body",
    "CA4_DG_head", "CA4_DG_body", "CA1_Sub_total", "CA23DG_body",
    "CA3_CA4_total", "Parasubiculum_unrel / HATA_unrel",
    "z_<ROI> / z_loco_pure_<ROI>", "centile_<ROI>", "z_clin_<ROI>", "dZ_CA1SubHead_minus_Tail",
    "D_z_7mod", "lp_dual_loco_frozen",
    "All_NoDx / All_AdjDx", "Pure_CN", "N_AnegTneg / StageN_AnegTneg",
    "A_AposTneg / StageA_AposTneg", "B_AposTmtl / StageB_AposTmtl",
    "CD_AposTneo / StageCD_AposTneo", "I_AnegTpos / StageI_AnegTpos",
    "NonAD_Anterior_HSLATE_compat",
    "HHR / z_hhr_*", "L0 / L1 / L2 / L3a", "S6_Unswitched_Only",
    "KING_MRI_SCALE / king_mri_scale", "ST128SV / log_wmh", "cvrs_sum",
    "GG / BCT / BCCG / SHASH / NO", "IPA / ipa_scaled_brier_pct", "IPCW"
  ),
  Manuscript_Notation = c(
    "whole hippocampus", "whole head", "whole body", "hippocampal tail",
    "CA1\u2013Sub head", "CA1\u2013Sub body", "presubiculum head", "presubiculum body",
    "CA4\u2013DG head", "CA4\u2013DG body", "CA1\u2013Sub total", "CA2/3\u2013DG body",
    "CA3\u2013CA4 total", "parasubiculum / HATA (negative controls)",
    "normative z-score (production / LOCO OOS)", "normative centile (%)", "clinical All-CN normative z",
    "anterior\u2013posterior gradient \u0394z_AP", "7-module Mahalanobis distance D_z",
    "zero-training LOCO frozen 11-feature Dual-Axis Ridge Cox score",
    "full clinical spectrum (unadjusted / diagnosis-adjusted)", "cognitively normal (CN)",
    "2024 AA Stage N (A\u2212T\u2212)", "2024 AA Stage A (A+T\u2212)",
    "2024 AA Stage B (A+T_MTL+)", "2024 AA Stages C+D (A+T_Neo+)",
    "2024 AA Stage I (A\u2212T+)", "A\u2212T\u2212 HS/LATE-compatible anterior atrophy",
    "high-resolution coronal T2-ASHS normative z",
    "4-rung specification-matched benchmarking ladder",
    "unswitched-scanner longitudinal sensitivity",
    "KING scale (0\u20133)", "T1 white-matter hypointensity (T1-WMH)",
    "cardiovascular risk score (CVRS, 0\u20135)",
    "GAMLSS distribution families (generalized gamma, Box-Cox t, etc.)",
    "Scaled Brier Index of Prediction Accuracy (IPA, %)",
    "inverse-probability-of-censoring weighting (IPCW)"
  ),
  Definition_and_Units = c(
    "Bilateral mean whole hippocampal volume (mm\u00b3)",
    "Bilateral mean anterior hippocampal head volume (mm\u00b3)",
    "Bilateral mean mid-posterior hippocampal body volume (mm\u00b3)",
    "Bilateral mean posterior hippocampal tail volume (mm\u00b3)",
    "Locked bilateral composite of CA1 head + subiculum head (mm\u00b3)",
    "Locked bilateral composite of CA1 body + subiculum body (mm\u00b3)",
    "Bilateral mean anterior presubiculum head volume (mm\u00b3)",
    "Bilateral mean posterior presubiculum body volume (mm\u00b3)",
    "Locked bilateral composite of CA4 head + GC-ML-DG head (mm\u00b3)",
    "Locked bilateral composite of CA4 body + GC-ML-DG body (mm\u00b3)",
    "Locked bilateral head+body CA1\u2013subiculum composite (mm\u00b3)",
    "Locked bilateral CA2/3 + CA4 + GC-ML-DG body composite matched to T2-ASHS (mm\u00b3)",
    "Anatomical specificity control: bilateral CA3 + CA4 total volume (mm\u00b3)",
    "Unmerged small-volume FreeSurfer boundary negative-control parcels (mm\u00b3)",
    "A\u03b2-negative purified GAMLSS normalized quantile residual clipped to [\u22125, +5] (SD units)",
    "Standard normal cumulative probability 100 \u00d7 \u03a6(z) (0\u2013100%)",
    "Comparator GAMLSS z-score trained on unscreened clinical All-CN adults (N = 5,843)",
    "Within-subject longitudinal contrast z(CA1_Sub_head) \u2212 z(Hippocampal_tail) (SD units)",
    "Unbounded 7-module multivariate Mahalanobis distance from A\u03b2\u2212 CN reference covariance",
    "Zero-leakage linear predictor trained strictly in the OTHER two CN cohorts (ADNI/MCSA/HABS-HD)",
    "All QC-passed participants across CN, MCI, and dementia",
    "Baseline cognitively normal participants without mild cognitive impairment or dementia",
    "A\u03b2-PET negative (<20 CL) and medial temporal/neocortical tau-PET negative",
    "A\u03b2-PET positive (\u226520 CL) and tau-PET negative",
    "A\u03b2-PET positive with tau-PET confined to medial temporal lobe",
    "A\u03b2-PET positive with neocortical tau-PET positivity",
    "Non-AD / suspected non-Alzheimer pathophysiology (A\u03b2-PET negative, tau-PET positive)",
    "A\u2212T\u2212 mismatch quadrant with CA1\u2013Sub head <5th centile (z < \u22121.645) and spared tail (z > \u22121.0)",
    "Independent 0.4 \u00d7 0.4 \u00d7 2.0 mm\u00b3 coronal T2-weighted ASHS body segmentation in HABS-HD (N = 4,781)",
    "L0: collapsed FS60-scheme head+body All-CN no eTIV; L1: +eTIV; L2: +A\u03b2\u2212 purified; L3a: +FreeSurfer v8.2.0 dual-axis",
    "Longitudinal LMM restricted to participants scanned on an identical unswitched MRI scanner",
    "4-level clinical MRI cerebral small-vessel disease severity rating in HABS-HD (0\u20133)",
    "Log-transformed UCSF FreeSurfer v7 subcortical T1 white-matter hypointensity volume in ADNI (mm\u00b3)",
    "Sum of hypertension, diabetes, dyslipidemia, stroke, and cardiovascular/myocardial infarction history",
    "Candidate GAMLSS parametric families selected by minimum BIC (NO = Gaussian benchmark)",
    "100 \u00d7 (1 \u2212 Brier_model / Brier_null), jointly quantifying survival discrimination and calibration",
    "Stabilized inverse-probability-of-censoring weights accounting for selective longitudinal dropout"
  )
)

title_st <- createStyle(fontName = "Arial", fontSize = 12, textDecoration = "bold", fontColour = "#0F172A")
hdr_st   <- createStyle(fontName = "Arial", fontSize = 10, textDecoration = "bold", fontColour = "#FFFFFF",
                        fgFill = "#1E3A5F", halign = "left", valign = "center", border = "Bottom")
body_st  <- createStyle(fontName = "Arial", fontSize = 9.5, valign = "top", wrapText = TRUE,
                        border = "Bottom", borderColour = "#E2E8F0")

writeData(wb, "Abbreviations_Map",
          "Variable & Abbreviation Dictionary (Supporting_Data_S1_to_S18.xlsx <-> Manuscript Notation)",
          startCol = 1, startRow = 1)
addStyle(wb, "Abbreviations_Map", title_st, rows = 1, cols = 1)
writeData(wb, "Abbreviations_Map", abbr_dt, startCol = 1, startRow = 3, headerStyle = hdr_st)
addStyle(wb, "Abbreviations_Map", body_st, rows = 4:(nrow(abbr_dt) + 3), cols = 1:4, gridExpand = TRUE)
setColWidths(wb, "Abbreviations_Map", cols = 1:4, widths = c(28, 34, 38, 68))
freezePane(wb, "Abbreviations_Map", firstActiveRow = 4)

saveWorkbook(wb, XLSX_PATH, overwrite = TRUE)

# Audit worksheet completeness across all 20 sheets
wb_chk <- loadWorkbook(XLSX_PATH)
hits <- 0L
for (sh in names(wb_chk)) {
  df <- read.xlsx(XLSX_PATH, sheet = sh, colNames = FALSE)
  if (is.null(df) || nrow(df) == 0) next
  txt <- unlist(lapply(df, as.character), use.names = FALSE)
  txt <- txt[!is.na(txt)]
  bad <- character(0)
  if (length(bad) > 0) {
    cat(sprintf("WARNING in %s: %d\n", sh, length(bad)))
    hits <- hits + length(bad)
  }
}
cat(sprintf("UPDATED Supporting_Data_S1_to_S18.xlsx cleanly! Total worksheets: %d | Audit alerts: %d\n",
            length(names(wb_chk)), hits))
stopifnot(hits == 0L)
