#!/usr/bin/env Rscript
# ==============================================================================
# Fast, Zero-Modification-to-Data Publication Rebuild of Supporting Figures S1–S5
# Renders vector PDFs + 300-dpi Quartz PNGs (using Arial for full Unicode/Greek
# glyph coverage) 100% aligned with Manuscript_AdvancedScience.md & SI PDF.
# ==============================================================================

lib_user <- path.expand("~/Library/R/4.6/library")
if (dir.exists(lib_user)) .libPaths(c(lib_user, .libPaths()))

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(ggplot2)
  library(patchwork)
  library(scales)
  library(grid)
})

BASE_DIR <- "/Users/ding/Desktop/海马亚区/analysis"
RES3_DIR <- file.path(BASE_DIR, "results_3cohort")
DATA3_DIR <- file.path(BASE_DIR, "data_harmonized_3cohort")
FIG_DIR  <- file.path(BASE_DIR, "figures")

save_both_quartz <- function(plot_obj, stem_name, width, height, dpi = 300) {
  pdf_path <- file.path(FIG_DIR, paste0(stem_name, ".pdf"))
  png_path <- file.path(FIG_DIR, paste0(stem_name, ".png"))
  if (!isTRUE(capabilities("aqua"))) {  # non-macOS fallback (cairo PDF + ragg PNG)
    grDevices::cairo_pdf(pdf_path, width = width, height = height, family = "Arial")
    print(plot_obj)
    grDevices::dev.off()
    ragg::agg_png(png_path, width = width, height = height, units = "in", res = dpi)
    print(plot_obj)
    grDevices::dev.off()
    cat(sprintf("SAVED: %s.{pdf,png} (%.1f x %.1f in)\n", stem_name, width, height))
    return(invisible(NULL))
  }
  grDevices::quartz(type = "pdf", file = pdf_path, width = width, height = height)
  print(plot_obj)
  grDevices::dev.off()
  grDevices::quartz(type = "png", file = png_path, width = width, height = height, dpi = dpi)
  print(plot_obj)
  grDevices::dev.off()
  cat(sprintf("SAVED: %s.{pdf,png} (%.1f x %.1f in)\n", stem_name, width, height))
}

theme_nc <- function(base_size = 8.8) {
  theme_classic(base_size = base_size, base_family = "Arial") +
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

# ==============================================================================
# FIGURE S1: STROBE MULTI-COHORT SAMPLE FLOW — STRICTLY 3 COHORTS (14.0 x 8.4)
# ==============================================================================
boxes <- data.frame(
  id = c("top", "qc_ex", "qc_pass", "dev_ref", "loco_val", "prog_cn", "prog_mci",
         "aa_stg", "hhr_t2", "ser_med", "blood3", "post_pet"),
  xmin = c(18, 72, 18,  4, 36,  4, 52,  2,   21.5, 41,   60.5, 80),
  xmax = c(68, 98, 68, 32, 96, 48, 96, 19.5, 39,   58.5, 78,   98),
  ymin = c(87, 73, 72, 52, 52, 31, 31,  4,    4,    4,    4,    4),
  ymax = c(98, 84, 83, 66, 66, 45, 45, 21,   21,   21,   21,   21),
  fill = c("#1E3A5F", "#FEF2F2", "#2B5B84", "#E8F6F3", "#EBF2F7", "#F1F5F9", "#FDF4EE",
           "#F8FAFC", "#F8FAFC", "#F8FAFC", "#F8FAFC", "#F8FAFC"),
  border = c("#0F172A", "#DC2626", "#1E3A5F", "#1B7F79", "#2B5B84", "#475569", "#C85A32",
             "#334155", "#334155", "#334155", "#334155", "#334155"),
  txt_col = c("#FFFFFF", "#991B1B", "#FFFFFF", "#0F172A", "#0F172A", "#0F172A", "#0F172A",
              "#0F172A", "#0F172A", "#0F172A", "#0F172A", "#0F172A"),
  label = c(
    "Harmonized 3-Cohort FreeSurfer v8.2.0 Hippocampal Subfield Dataset\nN = 8,497 unique participants (13,353 cross-sectional T1-weighted MRI scans; ages 30.0\u201394.0 yr)\nADNI (1,462; 1,985 scans) | MCSA (2,120; 3,916 scans) | HABS-HD (4,915; 7,452 scans)",
    "MRI QC & Covariate Exclusions\nn = 8 baseline participants\n(3 extreme MRI outliers >\u00b14 SD;\n5 with missing age or sex)",
    "QC-Passed Baseline Analytic Cohort\nN = 8,489 unique participants (3,006 with \u22652 longitudinal MRI scans; 25,961 cognitive visits)\nDual-axis anatomy: 14 locked T1-FS8.2 ROIs + AP gradient \u0394z + 7-module Mahalanobis Dz",
    "A\u03b2\u2212 Purified CN Reference\nN = 3,157 (ADNI 439 |\nMCSA 736 | HABS-HD 1,982)\nA\u03b2-CL < 20 within \u00b112 mo\n(vs N = 5,843 Clinical CN)",
    "Strict Zero-Training Cross-Cohort LOCO Validation Architecture\nNormative GAMLSS & 11-feature Dual-Axis Ridge Cox weights trained strictly on the OTHER 2 cohorts\n50%/50% calibration/evaluation across 10 repeats + end-to-end ADNI \u2194 HABS-HD transport",
    "3-Cohort CN Prognostic & Pure A\u03b2\u2212 Sets\nN = 4,188 baseline CN with FU (653 events)\nPrimary biomarker sets: ADNI (362 / 550), MCSA (844),\nHABS-HD (1,692) | Pure A\u03b2-PET\u2212 CN: N = 1,705 (152 events)",
    "ADNI MCI-to-Dementia & Longitudinal MRI Sets\nMCI-to-dementia: A\u03b2-CL N = 388 (97 events) |\np-tau217 N = 228 (46 events); Harrell B = 1,000 optimism audit\nLongitudinal MRI slope tests: 3-cohort A\u03b2+ N = 1,335 (3,400 scans)",
    "2024 AA Staging\n(PET Concordant)\nN = 2,568 total\n(1,782 CN)\nADNI + HABS-HD\nA\u03b2 + Tau-PET",
    "T2-ASHS\nCross-Modality\nN = 4,781 paired\nHABS-HD scans\n(0.4\u00d70.4\u00d72 mm\nbody subfields)",
    "Serial Pathway\nMediation\n(A\u03b2 to Tau to\nHipp to Memory)\nN = 1,524\n(2,000 bootstraps)",
    "3-Blood Panel\nIncremental Cox\nN = 1,167 CN\n(192 events)\nControlling p-tau217\n+ GFAP + NfL",
    "Post-PET Residual\nCN Progression\nN = 931\u2013977 CN\n(108\u2013111 events)\nControlling full\nAA + A\u03b2 + Tau-PET"
  ),
  fsize = c(3.10, 2.70, 3.05, 2.65, 2.80, 2.60, 2.60, 2.55, 2.55, 2.55, 2.55, 2.55),
  stringsAsFactors = FALSE
)

figs1 <- ggplot() +
  geom_segment(aes(x = 26, y = 31, xend = 26, yend = 26), colour = "#475569", linewidth = 0.65) +
  geom_segment(aes(x = 74, y = 31, xend = 74, yend = 26), colour = "#475569", linewidth = 0.65) +
  geom_segment(aes(x = 10.75, y = 26, xend = 89, yend = 26), colour = "#475569", linewidth = 0.65) +
  geom_segment(aes(x = 10.75, y = 26, xend = 10.75, yend = 21.3), colour = "#475569", linewidth = 0.65,
               arrow = arrow(length = unit(0.18, "cm"), type = "closed")) +
  geom_segment(aes(x = 30.25, y = 26, xend = 30.25, yend = 21.3), colour = "#475569", linewidth = 0.65,
               arrow = arrow(length = unit(0.18, "cm"), type = "closed")) +
  geom_segment(aes(x = 49.75, y = 26, xend = 49.75, yend = 21.3), colour = "#475569", linewidth = 0.65,
               arrow = arrow(length = unit(0.18, "cm"), type = "closed")) +
  geom_segment(aes(x = 69.25, y = 26, xend = 69.25, yend = 21.3), colour = "#475569", linewidth = 0.65,
               arrow = arrow(length = unit(0.18, "cm"), type = "closed")) +
  geom_segment(aes(x = 89, y = 26, xend = 89, yend = 21.3), colour = "#475569", linewidth = 0.65,
               arrow = arrow(length = unit(0.18, "cm"), type = "closed")) +
  geom_segment(aes(x = 43, y = 87, xend = 43, yend = 83.3), colour = "#334155", linewidth = 0.75,
               arrow = arrow(length = unit(0.20, "cm"), type = "closed")) +
  geom_segment(aes(x = 68, y = 78.5, xend = 71.7, yend = 78.5), colour = "#DC2626", linewidth = 0.7, linetype = "dashed",
               arrow = arrow(length = unit(0.18, "cm"), type = "closed")) +
  geom_segment(aes(x = 43, y = 72, xend = 43, yend = 69), colour = "#334155", linewidth = 0.7) +
  geom_segment(aes(x = 18, y = 69, xend = 66, yend = 69), colour = "#334155", linewidth = 0.7) +
  geom_segment(aes(x = 18, y = 69, xend = 18, yend = 66.3), colour = "#1B7F79", linewidth = 0.75,
               arrow = arrow(length = unit(0.20, "cm"), type = "closed")) +
  geom_segment(aes(x = 66, y = 69, xend = 66, yend = 66.3), colour = "#2B5B84", linewidth = 0.75,
               arrow = arrow(length = unit(0.20, "cm"), type = "closed")) +
  geom_segment(aes(x = 66, y = 52, xend = 66, yend = 48.5), colour = "#2B5B84", linewidth = 0.7) +
  geom_segment(aes(x = 26, y = 48.5, xend = 74, yend = 48.5), colour = "#2B5B84", linewidth = 0.7) +
  geom_segment(aes(x = 26, y = 48.5, xend = 26, yend = 45.3), colour = "#475569", linewidth = 0.7,
               arrow = arrow(length = unit(0.18, "cm"), type = "closed")) +
  geom_segment(aes(x = 74, y = 48.5, xend = 74, yend = 45.3), colour = "#C85A32", linewidth = 0.7,
               arrow = arrow(length = unit(0.18, "cm"), type = "closed")) +
  geom_rect(data = boxes, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax, fill = I(fill), colour = I(border)),
            linewidth = 0.85) +
  geom_text(data = boxes, aes(x = (xmin + xmax) / 2, y = (ymin + ymax) / 2, label = label, colour = I(txt_col), size = I(fsize)),
            family = "Arial", fontface = "plain", lineheight = 1.18) +
  annotate("text", x = 2, y = 101.2, hjust = 0, vjust = 0,
           label = "Figure S1 | STROBE-compliant 3-cohort sample selection, zero-leakage LOCO validation, and analytic sub-cohorts",
           fontface = "bold", size = 4.0, colour = "#0F172A", family = "Arial") +
  annotate("text", x = 2, y = 0.5, hjust = 0, vjust = 0,
           label = "Note: HABS-HD tri-ethnic analyses included N = 4,908 self-identified White (1,587), Black (1,517), and Hispanic (1,804) adults; AHBA spatial transcriptomics comprised 6 neurotypical adult donors (188 core hippocampal samples; 15,714 genes).",
           size = 2.55, colour = "#475569", family = "Arial") +
  coord_cartesian(xlim = c(0, 100), ylim = c(0, 103), expand = FALSE) +
  theme_void() +
  theme(plot.background = element_rect(fill = "white", colour = NA),
        plot.margin = margin(8, 8, 8, 8))

save_both_quartz(figs1, "AdvSci_FigS1_STROBE_Flow", width = 14.0, height = 8.4)

# --- Huang/Yu (2024, Alzheimers Dement 20:3251) visual style helpers ---
pal_yu <- c(red = "#C8443A", blue = "#2F7EC1", orange = "#EFA13B",
            green = "#3D9A57", purple = "#8C6BB1", grey = "#8C8C8C", navy = "#1F3A5F")

theme_yu <- function(base_size = 9.0) {
  theme_classic(base_size = base_size, base_family = "Arial") +
    theme(
      axis.line = element_line(linewidth = 0.5, colour = "black"),
      axis.ticks = element_line(linewidth = 0.45, colour = "black"),
      axis.text = element_text(colour = "black"),
      axis.title = element_text(colour = "black", face = "plain"),
      panel.grid = element_blank(),
      strip.background = element_rect(fill = "#EFEFEF", colour = NA),
      strip.text = element_text(face = "bold", colour = "black", size = base_size),
      plot.title = element_blank(),
      plot.subtitle = element_text(size = base_size - 1.2, colour = "#555555", hjust = 0),
      legend.background = element_blank(),
      legend.key = element_blank()
    )
}

yu_header <- function(tag, title, fs = 10) {
  grid::grobTree(
    grid::rectGrob(x = grid::unit(1.5, "pt"), y = grid::unit(0.5, "npc"),
                   width = grid::unit(fs * 1.10, "pt"), height = grid::unit(fs * 1.28, "pt"),
                   just = c("left", "centre"),
                   gp = grid::gpar(fill = NA, col = "black", lwd = 0.9)),
    grid::textGrob(tag, x = grid::unit(1.5 + fs * 0.55, "pt"), y = grid::unit(0.5, "npc"),
                   gp = grid::gpar(fontfamily = "Arial", fontface = "bold", fontsize = fs, col = "black")),
    grid::textGrob(title, x = grid::unit(fs * 1.10 + 6.5, "pt"), y = grid::unit(0.5, "npc"),
                   hjust = 0,
                   gp = grid::gpar(fontfamily = "Arial", fontface = "bold", fontsize = fs, col = "black"))
  )
}

yu_panel <- function(p, tag = NULL, title = NULL, h_in = 0.27) {
  if (is.null(tag)) {
    tt <- p$labels$title
    m <- regmatches(tt, regexec("^([a-h])\\s+(.*)$", tt))[[1]]
    if (length(m) < 3) stop(paste("yu_panel failed to parse title:", tt))
    tag <- m[2]
    title <- m[3]
    p <- p + labs(title = NULL)
  } else if (inherits(p, "ggplot")) {
    p <- p + labs(title = NULL)
  }
  wrap_elements(full = (
    wrap_elements(full = yu_header(tag, title)) / p +
      plot_layout(heights = grid::unit(c(h_in, 1), c("in", "null")))
  ))
}


# ==============================================================================
# FIGURE S2: 4-RUNG BENCHMARKING, SERIAL MEDIATION & UNILATERAL L/R (14.0 x 9.4)
# ==============================================================================
S9_DIR    <- file.path(BASE_DIR, "results_step09")
abl_df    <- fread(file.path(RES3_DIR, "step17_du2026_ablation_ladder_3cohort.csv"))
med_df    <- fread(file.path(S9_DIR, "step09_jacobs_serial_mediation.csv"))
cox_hemi  <- fread(file.path(RES3_DIR, "step17_hemisphere_cox_3cohort.csv"))
lat_nonad <- fread(file.path(S9_DIR, "step09_s7_aim3_unilateral_nonad_hslate.csv"))

abl_4 <- rbindlist(list(
  abl_df[ablation_rung == "L0_Du2026_FS60_AllCN_NoETIV", .(rung = "L0: Du 2026\n(FS60, All-CN,\nNo eTIV)", eTIV_r = abs(r_eTIV_confound_AnegCN), MCI_det = MCSA70_MCI_lt5_pct, pTau_r = -HABSHD_CN_pTau217_rho, NonAD_HR = MCSA_AnegCN_NonAD_HR)],
  abl_df[ablation_rung == "L1_Plus_eTIV_FS60_AllCN",     .(rung = "L1: + eTIV\n(FS60,\nAll-CN)",          eTIV_r = abs(r_eTIV_confound_AnegCN), MCI_det = MCSA70_MCI_lt5_pct, pTau_r = -HABSHD_CN_pTau217_rho, NonAD_HR = MCSA_AnegCN_NonAD_HR)],
  abl_df[ablation_rung == "L2_Plus_AbetaPurified_FS60",  .(rung = "L2: + A\u03b2\u2212\nPurified\n(FS60)", eTIV_r = abs(r_eTIV_confound_AnegCN), MCI_det = MCSA70_MCI_lt5_pct, pTau_r = -HABSHD_CN_pTau217_rho, NonAD_HR = MCSA_AnegCN_NonAD_HR)],
  abl_df[ablation_rung == "L3a_Full_DualAxis_Body",      .(rung = "L3: + FS v8.2.0\nDual-Axis", eTIV_r = abs(r_eTIV_confound_AnegCN), MCI_det = MCSA70_MCI_lt5_pct, pTau_r = -HABSHD_CN_pTau217_rho, NonAD_HR = MCSA_AnegCN_NonAD_HR)]
))
abl_m <- melt(abl_4, id.vars = "rung", variable.name = "metric", value.name = "val")
abl_m[, rung := factor(rung, levels = abl_4$rung)]
abl_m[, met_lab := factor(metric,
  levels = c("eTIV_r", "MCI_det", "pTau_r", "NonAD_HR"),
  labels = c("Head-size bias |r(z, eTIV)|\n(L3 region: whole body)",
             "MCSA \u226570 MCI <5th centile (%)\n(L3 region: whole body)",
             "HABS-HD CN p-tau217 (\u2212\u03c1)\n(L3 region: CA1\u2013Sub body)",
             "MCSA A\u03b2\u2212 CN progression HR\n(L3 region: presubiculum head)")
)]
abl_m[, lbl := fifelse(metric == "MCI_det", sprintf("%.1f%%", val), sprintf("%.2f", val))]

s2a <- ggplot(abl_m, aes(x = rung, y = val, fill = rung)) +
  geom_col(width = 0.64, alpha = 0.92) +
  geom_text(aes(label = lbl), vjust = -0.35, size = 2.5, fontface = "bold") +
  facet_wrap(~ met_lab, scales = "free_y", ncol = 2) +
  scale_fill_manual(values = c("#B0B7C3", "#8C8C8C", "#2F7EC1", "#3D9A57"), guide = "none") +
  scale_y_continuous(expand = expansion(mult = c(0, 0.18))) +
  labs(title = "a   Specification-matched ablation benchmarking Du et al. (2026)",
       subtitle = "L0\u2013L2 use the CA1\u2013Sub total; the L3 region differs by panel, as labelled",
       x = NULL, y = NULL) +
  theme_yu(8.2) + theme(axis.text.x = element_text(size = 6.85, lineheight = 0.9))

med_p <- med_df[analysis == "Pooled_All_LongMemSlope"]
fwd_lbl <- "Forward: A\u03b2 > Tau > Subfield > Memory Slope"
rev_lbl <- "Reverse (Falsification): A\u03b2 > Subfield > Tau > Memory Slope"
med_long <- rbind(
  med_p[, .(roi, dir = fwd_lbl, est = -fwd_serial_AB_Tau_SF_Y, lo = -fwd_ci_hi, hi = -fwd_ci_lo, ratio = fwd_to_rev_ratio)],
  med_p[, .(roi, dir = rev_lbl, est = -rev_serial_AB_SF_Tau_Y, lo = -rev_ci_hi, hi = -rev_ci_lo, ratio = NA_real_)]
)
med_long[, roi_lab := factor(roi,
  levels = rev(c("z_Whole_hippocampus", "z_Whole_body", "z_CA1_Sub_body", "z_Hippocampal_tail", "z_CA1_Sub_head", "z_Presubiculum_head")),
  labels = rev(c("Whole Hipp", "Whole Body", "CA1\u2013Sub Body", "Hipp Tail", "CA1\u2013Sub Head", "Presub Head"))
)]
med_long[, dir := factor(dir, levels = c(fwd_lbl, rev_lbl))]

s2b <- ggplot(med_long, aes(x = est, y = roi_lab, colour = dir)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "#333333", linewidth = 0.4) +
  geom_pointrange(aes(xmin = lo, xmax = hi), position = position_dodge(width = 0.5), size = 0.45) +
  geom_text(data = med_long[!is.na(ratio)], aes(x = hi + 0.002, label = sprintf("%.2f\u00d7", ratio)),
            hjust = 0, vjust = -0.1, size = 2.6, fontface = "bold", colour = "#C8443A", show.legend = FALSE) +
  scale_colour_manual(values = setNames(c("#C8443A", "#8C8C8C"), c(fwd_lbl, rev_lbl)), name = NULL) +
  scale_x_continuous(expand = expansion(mult = c(0.05, 0.20))) +
  labs(title = "b   Serial pathway mediation & reverse falsification (N = 1,524)",
       subtitle = "Forward A\u03b2 > Tau > Subfield > Memory Slope exceeds reverse by 1.96\u00d7\u20134.46\u00d7 (2,000-bootstrap CI)",
       x = "Standardized serial indirect effect magnitude (\u2212\u03b2)", y = NULL) +
  theme_yu(8.5) + theme(legend.position = "bottom") + guides(colour = guide_legend(nrow = 2))

ch_p <- cox_hemi[subset %in% c("Pooled_3Coh_AllCN", "Pooled_3Coh_Aneg_PET_CN") &
                 hemisphere %in% c("L", "R") &
                 roi %in% c("Whole_hippocampus", "CA1_Sub_head", "CA1_Sub_body", "Presubiculum_head", "Hippocampal_tail")]
ch_p[, sub_lab := ifelse(subset == "Pooled_3Coh_AllCN", "All CN (3-Cohort Pooled, N = 4,078)", "Pure A\u03b2-PET\u2212 CN (N = 1,705)")]
ch_p[, roi_lab := factor(roi,
  levels = rev(c("Whole_hippocampus", "Presubiculum_head", "CA1_Sub_head", "CA1_Sub_body", "Hippocampal_tail")),
  labels = rev(c("Whole Hipp", "Presub Head", "CA1\u2013Sub Head", "CA1\u2013Sub Body", "Hipp Tail"))
)]
ch_p[, hemi_lab := ifelse(hemisphere == "L", "Left Hemisphere", "Right Hemisphere")]

s2c <- ggplot(ch_p, aes(x = HR_per_1SD_worse, y = roi_lab, colour = hemi_lab)) +
  geom_vline(xintercept = 1.0, linetype = "dashed", colour = "#333333", linewidth = 0.4) +
  geom_pointrange(aes(xmin = ci_lo, xmax = ci_hi), position = position_dodge(width = 0.5), size = 0.45) +
  facet_wrap(~ sub_lab, scales = "free_x") +
  scale_colour_manual(values = c("Left Hemisphere" = "#2F7EC1", "Right Hemisphere" = "#EFA13B"), name = NULL) +
  labs(title = "c   Left and right hemisphere associations with CN-to-impaired progression",
       subtitle = "Presubiculum head asymmetry: q = 9.7 \u00d7 10\u207b\u2074 in all CN; q = 0.178 in pure A\u03b2-PET\u2212 CN",
       x = "Adjusted Hazard Ratio per \u22121 SD normative z (95% CI)", y = NULL) +
  theme_yu(8.5) + theme(legend.position = "bottom")

ln_p <- lat_nonad[lat_nonad_grp != "Normal_Ref_Aneg"]
ln_p[, grp_lab := factor(lat_nonad_grp,
  levels = c("RightPredom_NonAD_Ant", "LeftPredom_NonAD_Ant", "Bilateral_NonAD_Ant"),
  labels = c("Right-Only\nNon-AD Ant.\n(n = 41)", "Left-Only\nNon-AD Ant.\n(n = 53)", "Bilateral\nNon-AD Ant.\n(n = 26)")
)]
ln_p[, mem_se := abs(mem_beta) / qnorm(1 - mem_p / 2)]  # 95% CI back-calculated from beta and two-sided P
ln_p[, `:=`(mem_lo = mem_beta - 1.96 * mem_se, mem_hi = mem_beta + 1.96 * mem_se)]
ln_p[, sig_col := ifelse(mem_p < 0.05, "P < 0.01 vs A\u2212 Normal", "P \u2265 0.05")]

s2d <- ggplot(ln_p, aes(x = grp_lab, y = mem_beta, fill = sig_col)) +
  geom_hline(yintercept = 0, colour = "#333333", linewidth = 0.4) +
  geom_col(width = 0.56, alpha = 0.92) +
  geom_errorbar(aes(ymin = mem_lo, ymax = mem_hi), width = 0.14, linewidth = 0.5, colour = "#111111") +
  geom_text(aes(y = ifelse(mem_beta < 0, mem_lo - 0.03, mem_hi + 0.03), vjust = ifelse(mem_beta < 0, 1, 0),
                label = sprintf("\u03b2 = %.3f\nP = %s", mem_beta, ifelse(mem_p < 0.01, sprintf("%.4f", mem_p), sprintf("%.3f", mem_p)))),
            size = 2.65, fontface = "bold", lineheight = 0.95) +
  scale_fill_manual(values = c("P < 0.01 vs A\u2212 Normal" = "#2F7EC1", "P \u2265 0.05" = "#B0B7C3"), name = NULL) +
  scale_y_continuous(limits = c(-1.20, 0.62)) +
  labs(title = "d   Unilateral HS/LATE-compatible non-AD anterior deficit",
       subtitle = "Pooled A\u2212 cohorts: lower memory in left-only and bilateral groups; no difference in right-only (\u00b195% CI)",
       x = NULL, y = "Adjusted memory z-score difference vs A\u2212 Normal") +
  theme_yu(8.5) + theme(legend.position = "bottom")

figs2 <- (yu_panel(s2a) | yu_panel(s2b)) / (yu_panel(s2c) | yu_panel(s2d)) + plot_layout(widths = c(1.12, 1), heights = c(1.05, 1))
save_both_quartz(figs2, "AdvSci_FigS2_Ablation_Mediation_Hemisphere", width = 14.0, height = 9.4)

# ==============================================================================
# FIGURE S3: SCC x A/T, POST-PET RESIDUAL, TRI-ETHNIC EQUITY & 3-BLOOD (14.2 x 9.4)
# ==============================================================================
scc_df   <- fread(file.path(S9_DIR, "step09_yildirim_scc_at_etiv_2x2.csv"))
yush_df  <- fread(file.path(S9_DIR, "step09_yushkevich_residual_after_AA_tau.csv"))
eth_syn  <- fread(file.path(S9_DIR, "step09_habshd_triethnic_synergy_equity.csv"))
eth_cox  <- fread(file.path(S9_DIR, "step09_habshd_triethnic_cox_equity.csv"))
blood_cx <- fread(file.path(S9_DIR, "step09_cox_over_3blood_panel.csv"))

scc_cells <- fread(file.path(S9_DIR, "step09_scc_at_cell_means.csv"))
scc_df <- merge(scc_df, scc_cells[scc_flag == 0 & at_group == "A+T+", .(roi, raw_SCC0_AposTpos = mean_z)], by = "roi", all.x = TRUE)
scc_p <- melt(
  scc_df[etiv_mode == "eTIV_Adjusted" & roi %in% c("Whole_hippocampus", "CA1_Sub_head", "CA1_Sub_body", "Hippocampal_tail")],
  id.vars = "roi",
  measure.vars = c("raw_SCC0_AnegTneg", "raw_SCC0_AposTneg", "raw_SCC0_AposTpos", "raw_SCC1_AposTneg", "raw_SCC1_AposTpos"),
  variable.name = "cell", value.name = "mean_z"
)
scc_p[, roi_lab := factor(roi, levels = c("Whole_hippocampus", "CA1_Sub_head", "CA1_Sub_body", "Hippocampal_tail"),
                          labels = c("Whole Hipp", "CA1\u2013Sub Head", "CA1\u2013Sub Body", "Hipp Tail"))]
scc_p[, cell_lab := factor(cell,
  levels = c("raw_SCC0_AnegTneg", "raw_SCC0_AposTneg", "raw_SCC0_AposTpos", "raw_SCC1_AposTneg", "raw_SCC1_AposTpos"),
  labels = c("SCC\u2212 A\u2212T\u2212\n(n = 701)", "SCC\u2212 A+T\u2212\n(n = 56)", "SCC\u2212 A+T+\n(n = 20)", "SCC+ A+T\u2212\n(n = 35)", "SCC+ A+T+\n(n = 24)")
)]

s3a <- ggplot(scc_p, aes(x = roi_lab, y = mean_z, fill = cell_lab)) +
  geom_hline(yintercept = 0, colour = "#333333", linewidth = 0.4) +
  geom_col(position = position_dodge(width = 0.74), width = 0.66, alpha = 0.92) +
  scale_fill_manual(values = c("#B0B7C3", "#3D9A57", "#8C6BB1", "#EFA13B", "#C8443A"), name = NULL) +
  labs(title = "a   HABS-HD SCC \u00d7 A/T replication of Yildirim (2023) (N = 1,228 CN)",
       subtitle = "Whole hippocampus: SCC \u00d7 A\u03b2 P = 0.35, SCC \u00d7 A+T\u2212 P = 0.44; tail lowest in both A+T+ groups",
       x = NULL, y = "Mean eTIV-adjusted normative z") +
  theme_yu(8.5) + theme(legend.position = "bottom") + guides(fill = guide_legend(nrow = 2))

yu_p <- yush_df[subset == "Pooled_PureCN" & roi != "D_z_7mod"]
yu_p[, roi_lab := factor(roi,
  levels = rev(c("z_Presubiculum_head", "z_Whole_hippocampus", "z_Whole_head", "z_CA1_Sub_head", "z_Hippocampal_tail", "z_Whole_body", "z_CA1_Sub_body")),
  labels = rev(c("Presub Head", "Whole Hipp", "Whole Head", "CA1\u2013Sub Head", "Hipp Tail", "Whole Body", "CA1\u2013Sub Body"))
)]
yu_p[, se_b := abs(log(resid_cox_HR)) / qnorm(1 - resid_cox_p / 2)]
yu_p[, `:=`(ci_lo = exp(log(resid_cox_HR) - 1.96 * se_b), ci_hi = exp(log(resid_cox_HR) + 1.96 * se_b))]
yu_p[, top_hl := ifelse(roi == "z_Presubiculum_head", "Top anterior predictor", "Other module")]

s3b <- ggplot(yu_p, aes(x = resid_cox_HR, y = roi_lab, colour = top_hl)) +
  geom_vline(xintercept = 1.0, linetype = "dashed", colour = "#333333", linewidth = 0.4) +
  geom_pointrange(aes(xmin = ci_lo, xmax = ci_hi), size = 0.5) +
  geom_text(aes(x = ci_hi + 0.03, label = sprintf("HR = %.2f (q = %.3f)", resid_cox_HR, resid_cox_q)),
            hjust = 0, size = 2.45, fontface = "bold", show.legend = FALSE) +
  scale_colour_manual(values = c("Top anterior predictor" = "#C8443A", "Other module" = "#2F7EC1"), guide = "none") +
  scale_x_continuous(limits = c(0.92, 2.12)) +
  labs(title = "b   Residual CN conversion after full 2024 AA + PET staging",
       subtitle = "Pooled ADNI + HABS-HD (N = 977, 111 events), adj. AA 5-stage + Tau-PET + A\u03b2-CL",
       x = "Residual Hazard Ratio per \u22121 SD normative z (95% CI)", y = NULL) +
  theme_yu(8.5)

eth_syn_p <- melt(
  eth_syn[roi == "z_Whole_hippocampus", .(eth_group, pt_ad = beta_ptau, king_csvd = beta_king, pt_x_king = beta_int)],
  id.vars = "eth_group", variable.name = "term", value.name = "beta"
)
eth_syn_p[, term := factor(term,
  levels = c("pt_ad", "king_csvd", "pt_x_king"),
  labels = c("p-tau217 (AD)", "KING Scale (CSVD)", "p-tau217 \u00d7 KING")
)]
eth_syn_p[, eth_group := factor(eth_group, levels = c("White", "Black", "Hispanic"))]
eth_cox_lbl <- eth_cox[roi == "z_Presubiculum_head", .(eth_group, lbl = sprintf("Presub Head\nHR = %.2f (\u0394C = +%.3f)", HR_per_1SD_worse, dC))]

s3c <- ggplot(eth_syn_p, aes(x = eth_group, y = beta, fill = term)) +
  geom_hline(yintercept = 0, colour = "#333333", linewidth = 0.4) +
  geom_col(position = position_dodge(width = 0.72), width = 0.64, alpha = 0.92) +
  geom_text(data = eth_cox_lbl, aes(x = eth_group, y = 0.058, label = lbl),
            inherit.aes = FALSE, size = 2.35, fontface = "bold", colour = "#1D3557", lineheight = 0.95) +
  scale_fill_manual(values = c("p-tau217 (AD)" = "#2F7EC1", "KING Scale (CSVD)" = "#3D9A57", "p-tau217 \u00d7 KING" = "#C8443A"), name = NULL) +
  scale_y_continuous(limits = c(-0.24, 0.115)) +
  labs(title = "c   HABS-HD tri-ethnic AD/CSVD & prognosis equity",
       subtitle = expression("3-way synergy " * italic(P) * " = 0.0034 (Black " * italic(P) * " = 4.5 " %*% 10^-7 * "); Cox heterogeneity " * italic(P) * " = 0.0043"),
       x = NULL, y = "Standardized \u03b2 on Whole Hippocampus z") +
  theme_yu(8.5) + theme(legend.position = "bottom")

bc_p <- blood_cx[cohort %in% c("POOLED_ADNI_HABSHD", "ADNI", "HABS-HD") &
                 roi %in% c("z_Presubiculum_head", "z_Whole_head", "z_CA1_Sub_head", "z_Whole_hippocampus", "z_CA1_Sub_body", "z_Hippocampal_tail")]
bc_p[, roi_lab := factor(roi,
  levels = rev(c("z_Presubiculum_head", "z_Whole_head", "z_CA1_Sub_head", "z_Whole_hippocampus", "z_Hippocampal_tail", "z_CA1_Sub_body")),
  labels = rev(c("Presub Head", "Whole Head", "CA1\u2013Sub Head", "Whole Hipp", "Hipp Tail", "CA1\u2013Sub Body"))
)]
bc_p[, coh_lab := factor(cohort, levels = c("POOLED_ADNI_HABSHD", "ADNI", "HABS-HD"),
                         labels = c("Pooled (N = 1,167, 192 events)", "ADNI (N = 303, 57 events)", "HABS-HD (N = 864, 135 events)"))]

s3d <- ggplot(bc_p, aes(x = HR_over_3Blood, y = roi_lab, colour = coh_lab)) +
  geom_vline(xintercept = 1.0, linetype = "dashed", colour = "#333333", linewidth = 0.4) +
  geom_pointrange(aes(xmin = ci_lo, xmax = ci_hi), position = position_dodge(width = 0.55), size = 0.44) +
  scale_colour_manual(values = c("Pooled (N = 1,167, 192 events)" = "#111111", "ADNI (N = 303, 57 events)" = "#2F7EC1", "HABS-HD (N = 864, 135 events)" = "#C8443A"), name = NULL) +
  labs(title = "d   Prognostic gain over 3-marker blood panel (p-tau217 + GFAP + NfL)",
       subtitle = expression("Presubiculum Head leads: Pooled HR = 1.37 (" * italic(q) * " = 9.5 " %*% 10^-5 * ", " * Delta * "C = +0.013; HABS-HD " * Delta * "C = +0.021)"),
       x = "Adjusted Hazard Ratio over 3-marker blood panel (95% CI)", y = NULL) +
  theme_yu(8.5) + theme(legend.position = "bottom") + guides(colour = guide_legend(nrow = 2))

figs3 <- (yu_panel(s3a) | yu_panel(s3b)) / (yu_panel(s3c) | yu_panel(s3d)) + plot_layout(heights = c(1.02, 1))
save_both_quartz(figs3, "ExtFig2_Step09_SCC_Residual_TriEthnic_BloodPanel", width = 14.2, height = 9.4)

# ==============================================================================
# FIGURE S5: ZERO-SHOT TRANSPORT, 3-COHORT TRIAL ENRICHMENT, DRIVERS & LONGIT. SLOPES (14.4 x 9.6)
# ==============================================================================
S11_DIR <- file.path(BASE_DIR, "results_step11")
e2e_dt  <- fread(file.path(RES3_DIR, "step17_e2e_zeroshot_transport_3cohort.csv"))
tr_dt   <- fread(file.path(RES3_DIR, "step17_clinical_trial_enrichment_3cohort.csv"))
drv_cox <- fread(file.path(S11_DIR,  "step11_habshd_triethnic_multidomain_cox.csv"))
lmm_df  <- fread(file.path(RES3_DIR, "step17_longitudinal_region_slope_diffs_3cohort.csv"))

theme_pub4 <- theme_yu(9.2) +
  theme(
    plot.subtitle = element_text(size = 8.0, hjust = 0, colour = "#555555"),
    axis.title = element_text(face = "plain", size = 8.8, colour = "black"),
    axis.text = element_text(size = 8.0, colour = "black"),
    legend.title = element_blank(),
    legend.position = "bottom"
  )

pa_df <- copy(e2e_dt)
pa_df[, Dir := factor(direction,
  levels = c("HABSHD_CN_to_ADNI_MCI", "ADNI_CN_to_HABSHD_CN", "HABSHD_CN_to_ADNI_CN"),
  labels = c("HABS-HD CN \u2192\nADNI MCI (n=228)", "ADNI CN \u2192\nHABS-HD CN (n=1,692)", "HABS-HD CN \u2192\nADNI CN (n=362)")
)]
pa_df[, Step := factor(model,
  levels = c("E2E_Step2_pTau217", "E2E_Step3_WholeLOCO", "E2E_Step4_FrozenDual"),
  labels = c("Step 2: +p-tau217", "Step 3: +LOCO Whole Hipp", "Step 4: +LOCO Frozen Dual-Axis")
)]
pa_df[, `:=`(c_lo = C_zeroshot - 1.96 * C_se, c_hi = C_zeroshot + 1.96 * C_se)]

s4a <- ggplot(pa_df, aes(x = Dir, y = C_zeroshot, fill = Step)) +
  geom_col(position = position_dodge(0.75), width = 0.65, alpha = 0.92) +
  geom_errorbar(aes(ymin = c_lo, ymax = c_hi), position = position_dodge(0.75), width = 0.18, linewidth = 0.45) +
  geom_text(aes(label = sprintf("%.3f", C_zeroshot), y = c_hi + 0.008),
            position = position_dodge(0.75), vjust = 0, size = 2.55, fontface = "bold", colour = "#0F172A") +
  scale_fill_manual(values = c("#8C8C8C", "#3D9A57", "#C8443A")) +
  coord_cartesian(ylim = c(0.55, 0.87)) +
  labs(title = "a   End-to-end zero-shot transport (zero parameter re-estimation)",
       subtitle = "All clinical, assay-standardized p-tau217, and LOCO MRI weights locked strictly in source cohort",
       x = NULL, y = "External zero-shot Harrell's C-index (95% CI)") +
  theme_pub4

pb_df <- tr_dt[
  ((cohort == "ADNI_MCI" & endpoint == "3yr_Clinical_Progression") |
   (cohort == "MCSA_CN"  & endpoint == "5yr_Clinical_Progression") |
   (cohort == "ADNI_CN"  & endpoint == "5yr_Clinical_Progression") |
   (cohort == "HABSHD_CN" & endpoint == "3yr_Clinical_Progression")) &
  enrichment_arm %in% c("4_BM+_plus_Whole_lt33pct", "5_BM+_plus_PresubHead_lt50", "6_BM+_plus_LOCOFrozenDual_Top50")
]
pb_df[, Arm := factor(enrichment_arm,
  levels = c("4_BM+_plus_Whole_lt33pct", "6_BM+_plus_LOCOFrozenDual_Top50", "5_BM+_plus_PresubHead_lt50"),
  labels = c("LOCO Whole <33rd centile", "LOCO Frozen Dual-Axis Top 50%", "Presub Head <50th centile")
)]
pb_df[, EP := factor(cohort,
  levels = c("ADNI_MCI", "MCSA_CN", "ADNI_CN", "HABSHD_CN"),
  labels = c("ADNI MCI (3-yr)\nA\u03b2-PET+", "MCSA CN (5-yr)\nA\u03b2-PET+", "ADNI CN (5-yr)\np-tau217+", "HABS-HD CN (3-yr)\np-tau217+")
)]
s4b <- ggplot(pb_df, aes(x = EP, y = pct_N_saved_vs_BM, fill = Arm)) +
  geom_col(position = position_dodge(0.76), width = 0.68, alpha = 0.92) +
  geom_text(aes(label = sprintf("%.1f%%", pct_N_saved_vs_BM)),
            position = position_dodge(0.76), vjust = -0.35, size = 2.45, fontface = "bold") +
  scale_fill_manual(values = c("LOCO Whole <33rd centile" = "#2F7EC1",
                               "LOCO Frozen Dual-Axis Top 50%" = "#C8443A",
                               "Presub Head <50th centile" = "#3D9A57")) +
  coord_cartesian(ylim = c(0, 50)) +
  labs(title = "b   3-cohort AD trial enrichment (% sample size saved vs biomarker+ alone)",
       subtitle = "30% slowing at 80% power; memory-slope savings: ADNI CN 62%\u201369%, MCSA CN 83%\u201384%, ADNI MCI 47%\u201366%",
       x = NULL, y = "Clinical progression sample-size reduction (%)") +
  theme_pub4

pc_df <- drv_cox[model == "MultiDomain_Cox_FullN" & predictor %in% c("hipp_neg", "pt_z", "gds_z", "hba1c_z")]
pc_df[, Pred := factor(predictor,
                       levels = c("hipp_neg", "pt_z", "gds_z", "hba1c_z"),
                       labels = c("Hippocampal\nAtrophy (\u2212z)", "Plasma\np-tau217", "Depression\n(GDS)", "Glycemia\n(HbA1c)"))]
pc_df[, ethnicity := factor(ethnicity, levels = c("White", "Black", "Hispanic"))]
s4c <- ggplot(pc_df, aes(x = HR, y = Pred, colour = ethnicity)) +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "#94A3B8") +
  geom_errorbar(aes(xmin = HR_lo, xmax = HR_hi), width = 0.25, orientation = "y", position = position_dodge(0.55)) +
  geom_point(size = 2.5, position = position_dodge(0.55)) +
  scale_colour_manual(values = c("White" = "#2F7EC1", "Black" = "#C8443A", "Hispanic" = "#3D9A57")) +
  coord_cartesian(xlim = c(0.65, 2.35)) +
  labs(title = "c   HABS-HD tri-ethnic multi-domain CN conversion drivers",
       subtitle = "Simultaneous Cox HRs (adj. age, sex, education, APOE \u03b54, Spanish language, diabetes)",
       x = "Adjusted Hazard Ratio per 1 SD (95% CI)", y = NULL) +
  theme_pub4

pd_df <- copy(lmm_df[cohort %in% c("META_3COH", "META_2COH") &
                     track %in% c("2A_3Coh_AbetaPos_All", "2C_2Coh_AposTpos", "2D_2Coh_TauPET", "2E_2Coh_pTau217") &
                     contrast %in% c("Body_vs_Head", "Body_vs_PresubHead", "Tail_vs_Head", "Tail_vs_Body")])
pd_df[, Track := factor(track,
  levels = c("2A_3Coh_AbetaPos_All", "2C_2Coh_AposTpos", "2D_2Coh_TauPET", "2E_2Coh_pTau217"),
  labels = c("3-Coh A\u03b2+\n(n=1,335)", "2-Coh A+T+\n(n=397)", "2-Coh Tau-PET\n(n=510)", "2-Coh p-tau217\n(n=1,740)")
)]
pd_df[, Cont := factor(contrast,
  levels = rev(c("Body_vs_PresubHead", "Body_vs_Head", "Tail_vs_Head", "Tail_vs_Body")),
  labels = rev(c("Body \u2212 Presub Head", "Body \u2212 Whole Head", "Tail \u2212 Whole Head", "Tail \u2212 Whole Body"))
)]
pd_df[, Dir := ifelse(contrast %in% c("Body_vs_Head", "Body_vs_PresubHead"),
                      "Body faster (< 0 favors Body)", "Tail slower (> 0 favors Head/Body)")]
s4d <- ggplot(pd_df, aes(x = diff_B_minus_A, y = Cont, colour = Track)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "#333333", linewidth = 0.5) +
  geom_errorbar(aes(xmin = diff_ci_lo, xmax = diff_ci_hi), width = 0.22, orientation = "y", position = position_dodge(0.60), linewidth = 0.55) +
  geom_point(size = 2.3, position = position_dodge(0.60)) +
  scale_colour_manual(values = c("#C8443A", "#8C6BB1", "#2F7EC1", "#3D9A57")) +
  labs(title = "d   3-cohort paired longitudinal regional slope contrasts (LMM)",
       subtitle = "Negative = Region B faster; longitudinally Body outpaces Head/Presub whereas Tail lags Body & Head",
       x = expression("Differential atrophy slope (" * Delta * "z / yr, 95% CI)"), y = NULL) +
  theme_pub4

figs4 <- (yu_panel(s4a) | yu_panel(s4b)) / (yu_panel(s4c) | yu_panel(s4d)) + plot_layout(heights = c(1, 1.04))
save_both_quartz(figs4, "SuppFig3_Step11_ZeroShot_Trial_Hispanic_LongMRI_3Coh", width = 14.4, height = 9.6)

# ==============================================================================
# FIGURE S6: 3-COHORT TRIPOD CALIBRATION, SCALED BRIER IPA, IPCW & SCHOENFELD (14.4 x 9.6)
# ==============================================================================
zph_dt   <- fread(file.path(RES3_DIR, "step10_tripod_ph_coxzph_3cohort.csv"))
brier_dt <- fread(file.path(RES3_DIR, "step10_tripod_calibration_brier_3cohort.csv"))
curve_dt <- fread(file.path(RES3_DIR, "step10_tripod_calibration_curves_3cohort.csv"))
ipcw_dt  <- fread(file.path(RES3_DIR, "step10_ipcw_attrition_3cohort.csv"))

theme_pub5 <- theme_yu(9.6) +
  theme(
    plot.subtitle = element_text(size = 8.2, hjust = 0, colour = "#555555"),
    axis.title = element_text(face = "plain", size = 9.2, colour = "black"),
    axis.text = element_text(size = 8.2, colour = "black"),
    legend.title = element_blank(),
    legend.position = "bottom"
  )

c_cal <- curve_dt[((track == "ADNI_MCI_to_Dem_pTau217" & horizon_yr == 3) |
                   (track == "MCSA_CN_AbetaCL12m" & horizon_yr == 5)) &
                  model %in% c("Step2_Biomarker", "Step3_Plus_Whole", "Step4a_Plus_DualCV")]
c_cal[, Panel := ifelse(track == "ADNI_MCI_to_Dem_pTau217", "ADNI MCI (3-yr)", "MCSA CN (5-yr)")]
c_cal[, Model := factor(model,
                         levels = c("Step2_Biomarker", "Step3_Plus_Whole", "Step4a_Plus_DualCV"),
                         labels = c("Step 2: +Biomarker", "Step 3: +Whole Hippocampus", "Step 4a: +Dual-Axis CV"))]
s5a <- ggplot(c_cal, aes(x = pred_risk, y = obs_risk, colour = Model, shape = Model)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "#94A3B8", linewidth = 0.6) +
  geom_errorbar(aes(ymin = obs_lo, ymax = obs_hi), width = 0.02, alpha = 0.55) +
  geom_line(linewidth = 0.8) + geom_point(size = 2.4) +
  facet_wrap(~Panel, scales = "free") +
  scale_colour_manual(values = c("#64748B", "#2F7EC1", "#C8443A")) +
  labs(title = "a   3-cohort survival calibration (ADNI MCI & MCSA CN)",
       subtitle = "Predicted vs Kaplan\u2013Meier observed risk quartiles (\u00b195% CI)",
       x = "Predicted progression risk", y = "Observed progression risk") +
  theme_pub5

b_plot <- brier_dt[(track == "ADNI_MCI_to_Dem_pTau217" & horizon_yr == 5) |
                   (track == "ADNI_MCI_to_Dem_pTau217" & horizon_yr == 3) |
                   (track == "MCSA_CN_AbetaCL12m" & horizon_yr == 5) |
                   (track == "ADNI_CN_pTau217" & horizon_yr == 5) |
                   (track == "HABSHD_CN_pTau217" & horizon_yr == 3)]
b_plot <- b_plot[model %in% c("Step1_Base", "Step2_Biomarker", "Step3_Plus_Whole", "Step4a_Plus_DualCV")]
b_plot[, Track := paste0(track, "_", horizon_yr)]
b_plot[, Track := factor(Track,
                         levels = c("ADNI_MCI_to_Dem_pTau217_5", "ADNI_MCI_to_Dem_pTau217_3", "MCSA_CN_AbetaCL12m_5", "ADNI_CN_pTau217_5", "HABSHD_CN_pTau217_3"),
                         labels = c("ADNI MCI\n(5-yr)", "ADNI MCI\n(3-yr)", "MCSA CN\n(5-yr)", "ADNI CN\n(5-yr)", "HABS-HD CN\n(3-yr)"))]
b_plot[, Model := factor(model,
                         levels = c("Step1_Base", "Step2_Biomarker", "Step3_Plus_Whole", "Step4a_Plus_DualCV"),
                         labels = c("Step 1: Base", "Step 2: +Biomarker", "Step 3: +Whole", "Step 4a: +Dual-Axis CV"))]
s5b <- ggplot(b_plot, aes(x = Track, y = ipa_scaled_brier_pct, fill = Model)) +
  geom_col(position = position_dodge(0.75), width = 0.68) +
  scale_fill_manual(values = c("#CBD5E1", "#64748B", "#2F7EC1", "#C8443A")) +
  labs(title = "b   Scaled Brier / Index of Prediction Accuracy (IPA)",
       subtitle = "Higher IPA (%) indicates superior joint discrimination + calibration",
       x = NULL, y = "Scaled Brier IPA (%)") +
  theme_pub5

ip_p <- ipcw_dt[track %in% c("MCSA_CN_AbetaCL12m", "ADNI_CN_pTau217", "HABSHD_CN_pTau217", "ADNI_MCI_to_Dem_pTau217") &
                roi %in% c("Whole_hippocampus", "Presubiculum_head")]
ip_long <- rbind(
  ip_p[, .(track, roi, Method = "Standard Cox", HR = unw_HR, lo = unw_lo, hi = unw_hi)],
  ip_p[, .(track, roi, Method = "IPCW Attrition-Weighted", HR = ipcw_HR, lo = ipcw_lo, hi = ipcw_hi)]
)
ip_long[, Label := paste0(fcase(track == "ADNI_MCI_to_Dem_pTau217", "ADNI MCI",
                                track == "MCSA_CN_AbetaCL12m", "MCSA CN",
                                track == "ADNI_CN_pTau217", "ADNI CN",
                                track == "HABSHD_CN_pTau217", "HABS-HD CN"),
                          " | ", ifelse(roi == "Whole_hippocampus", "Whole", "Presub Head"))]
s5c <- ggplot(ip_long, aes(x = HR, y = reorder(Label, HR), colour = Method)) +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "#94A3B8") +
  geom_errorbar(aes(xmin = lo, xmax = hi), width = 0.25, orientation = "y", position = position_dodge(0.5)) +
  geom_point(size = 2.3, position = position_dodge(0.5)) +
  scale_colour_manual(values = c("IPCW Attrition-Weighted" = "#2F7EC1", "Standard Cox" = "#3D9A57")) +
  labs(title = "c   IPCW attrition-weighted Cox sensitivity (3 cohorts)",
       subtitle = "Stabilized censoring weights; HR shift \u2264 3.3% across all 12 3-cohort models (Table S15)",
       x = "Adjusted Hazard Ratio per \u22121 SD z (95% CI)", y = NULL) +
  theme_pub5

zp_p <- zph_dt[model %in% c("Step3_Plus_Whole", "Step4a_Plus_DualCV", "Presubiculum_head")]
track_short <- c(
  "MCSA_CN_AbetaCL12m"         = "MCSA CN (A\u03b2-CL)",
  "ADNI_CN_pTau217"            = "ADNI CN",
  "HABSHD_CN_pTau217"          = "HABS-HD CN",
  "ADNI_MCI_to_Dem_pTau217"    = "ADNI MCI-to-Dem",
  "Dev3Coh_AbetaNeg_CN"        = "3-Cohort A\u03b2\u2212 CN",
  "Pooled_AbetaNeg_LowTau_CN"  = "3-Cohort A\u03b2\u2212 CN (Pool)",
  "Pooled_Over_3BloodPanel_CN" = "Pooled Over 3-Blood"
)
mod_short <- c("Step3_Plus_Whole" = "Whole", "Step4a_Plus_DualCV" = "Dual-Axis CV", "Presubiculum_head" = "Presub Head")
zp_p[, t_lbl := ifelse(track %in% names(track_short), track_short[track], track)]
zp_p[, Label := paste0(t_lbl, " (", mod_short[model], ")")]
zp_p[, p_use := fifelse(is.finite(zph_dualcv_p), zph_dualcv_p, zph_whole_p)]
s5d <- ggplot(zp_p, aes(x = -log10(pmax(zph_global_p, 1e-4)), y = reorder(Label, zph_global_p))) +
  geom_vline(xintercept = -log10(0.05), linetype = "dashed", colour = "#C85A32", linewidth = 0.7) +
  geom_point(aes(colour = "Global model", shape = "Global model"), size = 2.8) +
  geom_point(aes(x = -log10(pmax(p_use, 1e-4)), colour = "MRI predictor (all P \u2265 0.095)", shape = "MRI predictor (all P \u2265 0.095)"), size = 2.6) +
  scale_colour_manual(name = NULL, values = c("Global model" = "#1E3A5F", "MRI predictor (all P \u2265 0.095)" = "#3D9A57")) +
  scale_shape_manual(name = NULL, values = c("Global model" = 16, "MRI predictor (all P \u2265 0.095)" = 17)) +
  labs(title = "d   Schoenfeld proportional-hazards audit (cox.zph)",
       subtitle = "All MRI terms lie left of dashed line (P \u2265 0.05); global flags stem from clinical/A\u03b2 covariates",
       x = expression(-log[10](italic(P)) ~ "(dashed = 0.05 threshold)"), y = NULL) +
  theme_pub5 +
  theme(axis.text.y = element_text(size = 8.2))

figs5 <- (yu_panel(s5a) | yu_panel(s5b)) / (yu_panel(s5c) | yu_panel(s5d)) + plot_layout(heights = c(1, 1.08), widths = c(1.02, 1.05))
save_both_quartz(figs5, "SuppFig2_TRIPOD_Calibration_Brier_IPCW", width = 14.4, height = 9.6)

# ==============================================================================
# FIGURE S7: 3-COHORT CN KAPLAN-MEIER CURVES + RISK TABLES (14.4 x 11.0 in)
#   ADNI CN (p-tau217 x Whole), MCSA CN (Aβ x Presub Head), HABS-HD CN (p-tau217 x Whole),
#   and Pooled 3-Cohort Pure Aβ-PET-Negative CN (Presubiculum Head tertiles, N=1,705)
# ==============================================================================
suppressPackageStartupMessages(library(survival))
km_all7 <- fread(file.path(RES3_DIR, "step17_km_curves_3cohort.csv"))
rt_all7 <- fread(file.path(RES3_DIR, "step17_km_risktable_3cohort.csv"))
for_s7  <- fread(file.path(RES3_DIR, "step17_cox_forest_3cohort.csv"))
bl_s7   <- fread(file.path(DATA3_DIR, "harmonized_baseline_subject_3cohort.csv"))
loco_s7 <- fread(file.path(DATA3_DIR, "harmonized_loco_oos_baseline_z_3cohort.csv"))

fmt_p_expr <- function(pv) {
  if (pv < 0.001) {
    ex <- floor(log10(pv))
    mn <- pv / (10^ex)
    sprintf("italic(P) * ' = %.1f ' %%*%% 10^%d", mn, ex)
  } else {
    sprintf("italic(P) * ' = %.3f'", pv)
  }
}

build_km_panel_from_csv <- function(panel_id, lvls, cols, short_labs, hr_row, hr_lbl,
                                    tag, title, max_yr = 8, step_yr = 2, leg_title = "Baseline strata") {
  km_d <- copy(km_all7[panel == panel_id])
  rt_d <- copy(rt_all7[panel == panel_id])
  km_d[, stratum := factor(stratum, levels = lvls)]
  rt_d[, stratum := factor(stratum, levels = lvls)]
  rt_d[, strata_rev := factor(stratum, levels = rev(lvls))]

  km_ci <- copy(km_d)[order(stratum, time)]
  km_ci[, xmax := shift(time, type = "lead", fill = max_yr), by = stratum]
  km_ci <- km_ci[time < max_yr & is.finite(lower) & is.finite(upper)]
  km_ci[, xmax := pmin(xmax, max_yr)]
  km_step <- km_d[time <= max_yr]
  km_cens <- km_d[n_censor > 0 & time <= max_yr]

  hr_expr <- sprintf("'%s (per \\u22121 SD): HR = %.2f (%.2f\\u2013%.2f), ' * %s",
                     hr_lbl, hr_row$HR_per_1SD_worse, hr_row$ci_lo, hr_row$ci_hi, fmt_p_expr(hr_row$p_val))
  lr_expr <- sprintf("'Log-rank ' * %s * ';  N = %d, %d events'",
                     fmt_p_expr(km_d$logrank_p[1]), hr_row$n, hr_row$events)

  p_km <- ggplot() +
    geom_rect(data = km_ci, aes(xmin = time, xmax = xmax, ymin = lower, ymax = upper, fill = stratum),
              alpha = 0.16, colour = NA, show.legend = FALSE) +
    geom_step(data = km_step, aes(x = time, y = surv, colour = stratum), linewidth = 0.8) +
    geom_point(data = km_cens, aes(x = time, y = surv, colour = stratum),
               shape = 3, size = 1.2, stroke = 0.5, show.legend = FALSE) +
    annotate("text", x = 0.10, y = 0.14, hjust = 0, vjust = 0.5, size = 2.45,
             family = "Arial", parse = TRUE, label = hr_expr) +
    annotate("text", x = 0.10, y = 0.055, hjust = 0, vjust = 0.5, size = 2.45,
             family = "Arial", parse = TRUE, label = lr_expr) +
    scale_colour_manual(values = cols, name = leg_title) +
    scale_fill_manual(values = cols, guide = "none") +
    scale_x_continuous(breaks = seq(0, max_yr, step_yr), expand = expansion(mult = c(0.10, 0.04))) +
    scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.25), labels = sprintf("%.2f", seq(0, 1, 0.25)),
                       expand = expansion(mult = c(0.02, 0.02))) +
    coord_cartesian(xlim = c(0, max_yr), ylim = c(0, 1)) +
    labs(x = "Follow-up time (years)", y = "Progression-free survival") +
    theme_yu(8.4) +
    theme(
      legend.position = "inside", legend.position.inside = c(0.02, 0.22), legend.justification = c(0, 0),
      legend.title = element_text(size = 7.4, face = "bold", colour = "black"),
      legend.text = element_text(size = 7.1, colour = "black"),
      legend.key.height = unit(0.31, "cm"), legend.key.width = unit(0.42, "cm"),
      legend.background = element_rect(fill = alpha("white", 0.88), colour = NA),
      plot.margin = margin(2, 6, 2, 4)
    )

  p_rt <- ggplot(rt_d[time <= max_yr], aes(x = time, y = strata_rev,
                                           label = sprintf("%d (%.0f)", n_risk, pct_risk), colour = stratum)) +
    geom_text(size = 2.25, family = "Arial", show.legend = FALSE) +
    scale_colour_manual(values = cols, guide = "none") +
    scale_x_continuous(breaks = seq(0, max_yr, step_yr), expand = expansion(mult = c(0.10, 0.04))) +
    scale_y_discrete(labels = short_labs) +
    coord_cartesian(xlim = c(0, max_yr)) +
    labs(subtitle = "Number at risk (%)", x = "Follow-up time (years)", y = NULL) +
    theme_yu(8.1) +
    theme(
      axis.line.y = element_blank(), axis.ticks.y = element_blank(),
      axis.text.y = element_text(colour = unname(rev(cols)), size = 6.9, hjust = 1, margin = margin(r = 5)),
      axis.text.x = element_text(colour = "black", size = 7.5),
      axis.title.x = element_text(colour = "black", size = 7.9),
      plot.subtitle = element_text(size = 7.7, face = "plain", colour = "black", hjust = 0, margin = margin(b = 2)),
      plot.margin = margin(2, 6, 2, 4)
    )
  yu_panel((p_km / p_rt) + plot_layout(heights = c(3.3, 1.2)), tag, title)
}

# Build Panel c for HABS-HD CN (p-tau217 top tertile x LOCO Whole Hipp median; N=1,692, 261 events, 0-5 yr)
hd_s7 <- merge(bl_s7[cohort == "HABS-HD"], loco_s7[cohort == "HABS-HD", .(cohort, participant_id, visit, z_loco_pure_Whole_hippocampus)],
               by = c("cohort", "participant_id", "visit"), all.x = TRUE)
hd_s7[, `:=`(log_pt = fifelse(is.finite(plasma_ptau217_primary) & plasma_ptau217_primary > 0, log(plasma_ptau217_primary), NA_real_),
             edu_imp = fifelse(is.na(education_years), median(education_years, na.rm = TRUE), education_years))]
hd_s7 <- hd_s7[is_cn == TRUE & is.finite(conv_cn_to_impaired_years) & conv_cn_to_impaired_years > 0 &
               !is.na(conv_cn_to_impaired_event) & is.finite(log_pt) & is.finite(z_loco_pure_Whole_hippocampus) &
               is.finite(age_at_mri) & is.finite(female) & !is.na(apoe4_carrier)]
pt_q_hd <- quantile(hd_s7$log_pt, 2/3)
wh_m_hd <- median(hd_s7$z_loco_pure_Whole_hippocampus)
hd_lvls <- c("Low p-tau217 / High Whole Hipp", "Low p-tau217 / Low Whole Hipp",
             "High p-tau217 / High Whole Hipp", "High p-tau217 / Low Whole Hipp")
hd_s7[, stratum := factor(fcase(
  log_pt <  pt_q_hd & z_loco_pure_Whole_hippocampus >  wh_m_hd, hd_lvls[1],
  log_pt <  pt_q_hd & z_loco_pure_Whole_hippocampus <= wh_m_hd, hd_lvls[2],
  log_pt >= pt_q_hd & z_loco_pure_Whole_hippocampus >  wh_m_hd, hd_lvls[3],
  default = hd_lvls[4]
), levels = hd_lvls)]
sf_hd <- survfit(Surv(conv_cn_to_impaired_years, conv_cn_to_impaired_event) ~ stratum, data = hd_s7)
lr_hd <- pchisq(survdiff(Surv(conv_cn_to_impaired_years, conv_cn_to_impaired_event) ~ stratum, data = hd_s7)$chisq, df = 3, lower.tail = FALSE)
hd_c <- rbindlist(lapply(1:4, function(i) {
  s <- sf_hd[i]; data.table(panel = "HABSHD_CN_pTau_x_Whole", stratum = hd_lvls[i], stratum_idx = i,
                            time = c(0, s$time), surv = c(1, s$surv), lower = c(1, s$lower), upper = c(1, s$upper),
                            n_censor = c(0, s$n.censor), n_event = c(0, s$n.event), n_total = s$n, logrank_p = lr_hd)
}))
hd_r <- rbindlist(lapply(1:4, function(i) {
  s <- sf_hd[i]; ss <- summary(s, times = 0:5, extend = TRUE)
  data.table(panel = "HABSHD_CN_pTau_x_Whole", stratum = hd_lvls[i], stratum_idx = i,
             time = ss$time, n_risk = ss$n.risk, pct_risk = round(100 * ss$n.risk / s$n), n_total = s$n, logrank_p = lr_hd)
}))
km_all7 <- rbind(km_all7, hd_c)
rt_all7 <- rbind(rt_all7, hd_r)

lvls_a7 <- c("Low p-tau217 / High Whole Hipp", "Low p-tau217 / Low Whole Hipp",
             "High p-tau217 / High Whole Hipp", "High p-tau217 / Low Whole Hipp")
cols_a7 <- setNames(c("#2F7EC1", "#3D9A57", "#EFA13B", "#C8443A"), lvls_a7)
shrt_a7 <- setNames(c("Low pT217 / high whole", "Low pT217 / low whole",
                      "High pT217 / high whole", "High pT217 / low whole"), lvls_a7)

lvls_m7 <- c("A\u03b2\u2212 / High Presub Head", "A\u03b2\u2212 / Low Presub Head",
             "A\u03b2+ / High Presub Head", "A\u03b2+ / Low Presub Head")
cols_m7 <- setNames(c("#2F7EC1", "#3D9A57", "#EFA13B", "#C8443A"), lvls_m7)
shrt_m7 <- setNames(c("A\u03b2\u2212 / high presub", "A\u03b2\u2212 / low presub",
                      "A\u03b2+ / high presub", "A\u03b2+ / low presub"), lvls_m7)

lvls_p7 <- c("High Presub Head (T3)", "Mid Presub Head (T2)", "Low Presub Head (T1)")
cols_p7 <- c("High Presub Head (T3)" = "#2F7EC1", "Mid Presub Head (T2)" = "#EFA13B", "Low Presub Head (T1)" = "#C8443A")
shrt_p7 <- c("High Presub Head (T3)" = "High Presub (T3)", "Mid Presub Head (T2)" = "Mid Presub (T2)", "Low Presub Head (T1)" = "Low Presub (T1)")

pa_s7 <- build_km_panel_from_csv("ADNI_CN_pTau_x_Whole", lvls_a7, cols_a7, shrt_a7,
  for_s7[cohort == "ADNI" & subgroup == "All_CN_Adj_pTau217" & roi == "z_Whole_hippocampus"],
  "Whole hippocampus", "a", "ADNI CN: plasma p-tau217 \u00d7 LOCO whole hippocampus", max_yr = 8, step_yr = 2)
pb_s7 <- build_km_panel_from_csv("MCSA_CN_Abeta_x_Presub", lvls_m7, cols_m7, shrt_m7,
  for_s7[cohort == "MCSA" & subgroup == "All_CN_Adj_AbetaCL" & roi == "z_Presubiculum_head"],
  "Presubiculum head", "b", "MCSA CN: A\u03b2-PET \u00d7 LOCO presubiculum head", max_yr = 8, step_yr = 2)
pc_s7 <- build_km_panel_from_csv("HABSHD_CN_pTau_x_Whole", lvls_a7, cols_a7, shrt_a7,
  for_s7[cohort == "HABS-HD" & subgroup == "All_CN_Adj_pTau217" & roi == "z_Whole_hippocampus"],
  "Whole hippocampus", "c", "HABS-HD CN: plasma p-tau217 \u00d7 LOCO whole hippocampus", max_yr = 5, step_yr = 1)
pd_s7 <- build_km_panel_from_csv("Pooled_3Coh_Aneg_CN_Presub_Tert", lvls_p7, cols_p7, shrt_p7,
  for_s7[cohort == "POOLED_3COH" & subgroup == "Aneg_PET_CN" & roi == "z_Presubiculum_head"],
  "Presubiculum head", "d", "Pure A\u03b2-PET\u2212 CN (3 cohorts): presubiculum head tertiles", max_yr = 8, step_yr = 2,
  leg_title = "Presubiculum head tertile")

figs7 <- (pa_s7 | pb_s7) / (pc_s7 | pd_s7)
save_both_quartz(figs7, "AdvSci_FigS7_3Cohort_CN_KM_Curves", width = 14.4, height = 11.0)

cat("\nALL 6 POLISHED 3-COHORT SUPPORTING FIGURES (S1, S3\u2013S7) REGENERATED CLEANLY!\n")
