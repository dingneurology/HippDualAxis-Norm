#!/usr/bin/env Rscript
# ==============================================================================
# Fast, Zero-Modification-to-Data Publication Rebuild of Main Figures 1–7
# Loads locked harmonized & Aim 1–4 / Step 13 CSVs and renders polished vector
# PDFs + 300-dpi Quartz PNGs 100% aligned with Manuscript_AdvancedScience.md.
# ==============================================================================

lib_user <- path.expand("~/Library/R/4.6/library")
if (dir.exists(lib_user)) .libPaths(c(lib_user, .libPaths()))

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(survival)
  library(ggplot2)
  library(patchwork)
  library(scales)
})

BASE_DIR <- "/Users/ding/Desktop/海马亚区/analysis"
DATA_DIR <- file.path(BASE_DIR, "data_harmonized_3cohort")
RES3_DIR <- file.path(BASE_DIR, "results_3cohort")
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

theme_nc <- function(base_size = 9.0) {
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

pal_coh <- c("ADNI" = "#2F7EC1", "MCSA" = "#3D9A57", "HABS-HD" = "#C8443A")

# Load strictly 3-cohort harmonized tables (ADNI, MCSA, HABS-HD; N = 8,497)
bl    <- fread(file.path(DATA_DIR, "harmonized_baseline_subject_3cohort.csv"))
sc    <- fread(file.path(DATA_DIR, "harmonized_normative_scores_scanlevel_3cohort.csv"))
sc_bl <- sc[is_baseline_mri == 1]
z_cols <- grep("^(z_|centile_|z_clin_|dZ_|D_z_|CMD_)", names(sc_bl), value = TRUE)
dt <- merge(
  bl,
  sc_bl[, c("cohort", "participant_id", "visit", z_cols), with = FALSE],
  by = c("cohort", "participant_id", "visit"),
  all.x = TRUE
)
dt <- dt[qc_pass_mri == 1 & !is.na(z_Whole_hippocampus)]

# ==============================================================================
# FIGURE 1: AGE DISTRIBUTION & PAIRED T1-FS8.2 vs T2-ASHS CONCORDANCE (11.2 x 8.2)
# ==============================================================================
hhr_z    <- fread(file.path(BASE_DIR, "results_aim1/aim1_hhr_normative_z_baseline.csv"))
hhr_conc <- fread(file.path(BASE_DIR, "results_aim1/aim1_hhr_normative_concordance.csv"))

age_brks <- seq(27.5, 97.5, by = 2.5)
age_bins_all <- rbindlist(lapply(c("HABS-HD", "MCSA", "ADNI"), function(ch) {
  ages <- bl[ref_cl20_12m == 1 & cohort == ch, age_at_mri]
  hh <- hist(ages, breaks = age_brks, plot = FALSE, right = TRUE)
  data.table(cohort = ch, bin_mid = hh$mids, count = hh$counts)
}))
age_bins_all[, cohort := factor(cohort, levels = c("HABS-HD", "MCSA", "ADNI"))]

n_ref70_ab  <- sum(bl$ref_cl20_12m == 1 & bl$age_at_mri >= 70, na.rm = TRUE)

p1a <- ggplot(age_bins_all[count > 0], aes(x = bin_mid, y = count, fill = cohort)) +
  geom_col(width = 2.5, position = "stack", colour = "white", linewidth = 0.2, alpha = 0.9) +
  geom_vline(xintercept = 70, linetype = "dashed", colour = "#111111", linewidth = 0.6) +
  annotate("text", x = 71.5, y = Inf, vjust = 1.6, hjust = 0, size = 2.9, fontface = "bold",
           label = sprintf("\u226570 yr reference\n(N = %d A\u03b2\u2212 CN;\ntotal N = 3,157)", n_ref70_ab)) +
  scale_fill_manual(values = pal_coh, name = "Cohort",
                    labels = c("HABS-HD (n = 1,982)", "MCSA (n = 736)", "ADNI (n = 439)")) +
  labs(title = "a   Age distribution of the 3-cohort A\u03b2\u2212 CN normative reference",
       x = "Age at baseline MRI (years)", y = "Participants (n)") +
  theme_yu(9.5) + theme(legend.position = c(0.25, 0.80))

hhr_bar <- copy(hhr_conc)
hhr_bar[, region_label := factor(region,
  levels = c("Subiculum_body", "CA1_body", "CA1_Sub_body", "CA1_Sub_total", "CA23DG_body"),
  labels = c("Subiculum\n(single)", "CA1\n(single)", "CA1\u2013Sub\n(body)", "CA1\u2013Sub\n(head + body)", "CA2/3\u2013DG\n(body)")
)]
hhr_bar[, is_merged := ifelse(region %in% c("CA1_Sub_body", "CA1_Sub_total", "CA23DG_body"), "Locked composite", "Single boundary")]

p1b <- ggplot(hhr_bar, aes(x = region_label, y = z_pearson_r, fill = is_merged)) +
  geom_col(width = 0.62, alpha = 0.92) +
  geom_text(aes(label = sprintf("r = %.2f\n(n = %s)", z_pearson_r, comma(n_paired))),
            vjust = -0.25, size = 2.65, fontface = "bold") +
  scale_fill_manual(values = c("Single boundary" = "#B0B7C3", "Locked composite" = "#3D9A57"), name = NULL) +
  scale_y_continuous(limits = c(0, 0.72), expand = expansion(mult = c(0, 0.05))) +
  labs(title = "b   T1-FS8.2 vs T2-ASHS normative z concordance",
       subtitle = sprintf("HABS-HD baseline overlap (N = %s\u2013%s); merging CA1\u2013Sub rescues boundary error",
                          comma(min(hhr_bar$n_paired)), comma(max(hhr_bar$n_paired))),
       x = NULL, y = "Normative z-score Pearson r") +
  theme_yu(9.5) + theme(legend.position = c(0.22, 0.88))

sc_sub <- hhr_z[is.finite(z_CA1_Sub_body) & is.finite(z_hhr_CA1Sub_bi)]
r_c1s <- hhr_conc[region == "CA1_Sub_body", z_pearson_r]
p1c <- ggplot(sc_sub, aes(x = z_CA1_Sub_body, y = z_hhr_CA1Sub_bi)) +
  geom_bin2d(bins = 36) +
  geom_smooth(method = "lm", colour = "#C8443A", linewidth = 0.8, se = FALSE) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "#333333", linewidth = 0.45) +
  scale_fill_gradient(low = "#D9E8F5", high = "#1D3557", name = "Count") +
  coord_cartesian(xlim = c(-3.5, 3.5), ylim = c(-3.5, 3.5)) +
  annotate("text", x = -3.3, y = 3.1, hjust = 0, size = 2.9, fontface = "bold",
           label = sprintf("CA1\u2013Sub body\nr = %.3f, n = %s", r_c1s, comma(nrow(sc_sub)))) +
  labs(title = "c   T1-FS8.2 vs T2-ASHS: CA1\u2013subiculum body",
       x = "1 mm\u00b3 T1-FS8.2 normative z", y = "T2-ASHS normative z") +
  theme_yu(9.5) + theme(legend.position = "right")

sc_dg <- hhr_z[is.finite(z_CA23DG_body) & is.finite(z_hhr_CA23DG_bi)]
r_dg <- hhr_conc[region == "CA23DG_body", z_pearson_r]
p1d <- ggplot(sc_dg, aes(x = z_CA23DG_body, y = z_hhr_CA23DG_bi)) +
  geom_bin2d(bins = 36) +
  geom_smooth(method = "lm", colour = "#C8443A", linewidth = 0.8, se = FALSE) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "#333333", linewidth = 0.45) +
  scale_fill_gradient(low = "#D9F0EC", high = "#006D5B", name = "Count") +
  coord_cartesian(xlim = c(-3.5, 3.5), ylim = c(-3.5, 3.5)) +
  annotate("text", x = -3.3, y = 3.1, hjust = 0, size = 2.9, fontface = "bold",
           label = sprintf("CA2/3\u2013DG body\nr = %.3f, n = %s", r_dg, comma(nrow(sc_dg)))) +
  labs(title = "d   T1-FS8.2 vs T2-ASHS: CA2/3\u2013DG body",
       x = "1 mm\u00b3 T1-FS8.2 normative z", y = "T2-ASHS normative z") +
  theme_yu(9.5) + theme(legend.position = "right")

fig1 <- (yu_panel(p1a) | yu_panel(p1b)) / (yu_panel(p1c) | yu_panel(p1d)) + plot_layout(heights = c(1.05, 1))
save_both_quartz(fig1, "Fig1_Aim1_StudyAge_and_HHR_CrossModality", width = 11.2, height = 8.2)

# ==============================================================================
# FIGURE 2: GAMLSS TRAJECTORIES, LOCO CALIBRATION, PURIFICATION & FAIRNESS (13.5 x 9.0)
# ==============================================================================
loco_cal  <- fread(file.path(RES3_DIR, "aim1_loco_calibration_summary_3cohort.csv"))
purif_cmp <- fread(file.path(BASE_DIR, "results_aim1/aim1_purified_vs_clinical_comparison.csv"))
traj      <- fread(file.path(BASE_DIR, "results_aim1/aim1_normative_trajectories_grid.csv"))
eth_df    <- fread(file.path(BASE_DIR, "results_aim1/aim1_habshd_triethnic_fairness.csv"))

traj_sel <- traj[female == 1 & roi %in% c("Whole_head", "Whole_body", "Hippocampal_tail",
                                           "CA1_Sub_head", "CA1_Sub_body", "Presubiculum_head")]
traj_sel[, roi_lab := factor(roi,
  levels = c("Whole_head", "Whole_body", "Hippocampal_tail", "CA1_Sub_head", "CA1_Sub_body", "Presubiculum_head"),
  labels = c("Whole Head", "Whole Body", "Hippocampal Tail", "CA1\u2013Sub Head", "CA1\u2013Sub Body", "Presubiculum Head")
)]
tr_pure <- traj_sel[model_type == "Purified_Aneg"]
tr_clin <- traj_sel[model_type == "Clinical_AllCN"]

p2a <- ggplot(tr_pure, aes(x = age)) +
  geom_ribbon(aes(ymin = q05, ymax = q95), fill = "#2F7EC1", alpha = 0.14) +
  geom_ribbon(aes(ymin = q25, ymax = q75), fill = "#2F7EC1", alpha = 0.24) +
  geom_line(aes(y = q50, colour = "A\u03b2\u2212 Purified (50th / 5th)"), linewidth = 0.8) +
  geom_line(aes(y = q05, colour = "A\u03b2\u2212 Purified (50th / 5th)"), linetype = "solid", linewidth = 0.65) +
  geom_line(data = tr_clin, aes(y = q05, colour = "Clinical All-CN (5th)"), linetype = "dashed", linewidth = 0.75) +
  geom_vline(xintercept = 70, linetype = "dotted", colour = "#666666", linewidth = 0.45) +
  facet_wrap(~ roi_lab, scales = "free_y", ncol = 3) +
  scale_colour_manual(values = c("A\u03b2\u2212 Purified (50th / 5th)" = "#1D3557", "Clinical All-CN (5th)" = "#C8443A"), name = NULL) +
  labs(title = "a   Dual-axis GAMLSS normative trajectories (30\u201395 yr; A\u03b2\u2212 purified vs clinical 5th centile)",
       x = "Age (years)", y = "Bilateral mean volume (mm\u00b3)") +
  theme_yu(8.5) + theme(legend.position = "top")

cal_sub <- loco_cal[roi %in% c("Whole_hippocampus", "Whole_head", "Whole_body", "Hippocampal_tail", "CA1_Sub_head", "CA1_Sub_body")]
cal_sub[, roi_lab := factor(roi,
  levels = c("Whole_hippocampus", "Whole_head", "Whole_body", "Hippocampal_tail", "CA1_Sub_head", "CA1_Sub_body"),
  labels = c("Whole", "Head", "Body", "Tail", "CA1\u2013Sub\nHead", "CA1\u2013Sub\nBody")
)]
cal_sub[, heldout_cohort := factor(heldout_cohort, levels = c("ADNI", "MCSA", "HABS-HD"))]

p2b <- ggplot(cal_sub, aes(x = roi_lab, y = eval_z_mean, colour = heldout_cohort)) +
  annotate("rect", xmin = -Inf, xmax = Inf, ymin = -0.10, ymax = 0.10, fill = "#E8F5E9", alpha = 0.7) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "#333333", linewidth = 0.4) +
  geom_pointrange(aes(ymin = eval_z_mean - eval_z_mean_sd, ymax = eval_z_mean + eval_z_mean_sd),
                  position = position_dodge(width = 0.5), size = 0.42) +
  scale_colour_manual(values = pal_coh, name = "Held-out Cohort",
                      labels = c("ADNI", "MCSA", "HABS-HD")) +
  coord_cartesian(ylim = c(-0.25, 0.25)) +
  labs(title = "b   Zero-circularity LOCO calibration (disjoint 50% evaluation CN)",
       subtitle = "Green band: target |mean z| \u2264 0.10 across 10 stratified splits",
       x = NULL, y = "Evaluation CN mean z (\u00b1 SD)") +
  theme_yu(8.5) + theme(legend.position = "bottom")

pc_sub <- purif_cmp[subgroup %in% c("CN_ge70_Apos", "MCI_ge70") &
                    roi %in% c("Whole_hippocampus", "Whole_body", "Hippocampal_tail", "CA1_Sub_body")]
pc_sub[, roi_lab := factor(roi,
  levels = c("Whole_hippocampus", "Whole_body", "Hippocampal_tail", "CA1_Sub_body"),
  labels = c("Whole", "Body", "Tail", "CA1\u2013Sub\nBody")
)]
pc_sub[, heldout_cohort := factor(heldout_cohort, levels = c("ADNI", "MCSA", "HABS-HD"))]
pc_sub[, sg_lab := ifelse(subgroup == "CN_ge70_Apos", "CN \u226570 yr (A\u03b2+)", "MCI \u226570 yr")]

p2c <- ggplot(pc_sub, aes(x = roi_lab, y = lt5_gain_pp, fill = heldout_cohort)) +
  geom_hline(yintercept = 0, colour = "#333333", linewidth = 0.4) +
  geom_col(position = position_dodge(width = 0.72), width = 0.65, alpha = 0.9) +
  facet_wrap(~ sg_lab) +
  scale_fill_manual(values = pal_coh, name = "Cohort") +
  labs(title = "c   Purified vs clinical norm: <5th centile detection gain",
       subtitle = "Positive bars = higher abnormality detection via A\u03b2\u2212 reference",
       x = NULL, y = "\u0394 Detection rate at <5th centile (pp)") +
  theme_yu(8.5) + theme(legend.position = "bottom")

eth_sub <- eth_df[age_subset == "AllAge" & roi %in% c("Whole_hippocampus", "Whole_head", "Whole_body", "Hippocampal_tail", "CA1_Sub_head", "CA1_Sub_body")]
eth_sub[, roi_lab := factor(roi,
  levels = c("Whole_hippocampus", "Whole_head", "Whole_body", "Hippocampal_tail", "CA1_Sub_head", "CA1_Sub_body"),
  labels = c("Whole", "Head", "Body", "Tail", "CA1\u2013Sub\nHead", "CA1\u2013Sub\nBody")
)]
eth_sub[, eth_group := factor(eth_group, levels = c("White", "Black", "Hispanic"))]

p2d <- ggplot(eth_sub, aes(x = roi_lab, y = lt5_pct, colour = eth_group)) +
  geom_hline(yintercept = 5.0, linetype = "dashed", colour = "#222222", linewidth = 0.45) +
  geom_pointrange(aes(ymin = lt5_ci_lo, ymax = lt5_ci_hi), position = position_dodge(width = 0.55), size = 0.4) +
  scale_colour_manual(values = c("White" = "#2F7EC1", "Black" = "#3D9A57", "Hispanic" = "#C8443A"), name = "HABS-HD Ethnoracial") +
  labs(title = "d   HABS-HD tri-ethnic fairness (LOCO out-of-sample A\u03b2\u2212 CN)",
       subtitle = "Dashed line: nominal 5% lower-tail rate (95% binomial CI)",
       x = NULL, y = "Empirical <5th centile rate (%)") +
  theme_yu(8.5) + theme(legend.position = "bottom")

fig2 <- yu_panel(p2a) / (yu_panel(p2b) | yu_panel(p2c) | yu_panel(p2d)) + plot_layout(heights = c(1.25, 1))
save_both_quartz(fig2, "Fig2_Aim1_Normative_Trajectories_Calibration", width = 13.5, height = 9.0)

# ==============================================================================
# FIGURE 3: 2024 AA STAGING, DUAL-TAU CONVERGENCE, COCOR & T2 VALIDATION (13.8 x 9.4)
# ==============================================================================
aa_means_full <- fread(file.path(BASE_DIR, "results_aim2/aim2_aa_staging_means.csv"))
dual_tau_df   <- fread(file.path(RES3_DIR, "aim2_dual_tau_partial_spearman_3cohort.csv"))
cocor_df      <- fread(file.path(RES3_DIR, "aim2_cocor_hittner_superiority_3cohort.csv"))
hhr_tau_df    <- fread(file.path(BASE_DIR, "results_aim2/aim2_hhr_t2_vs_t1_tau_validation.csv"))

p3a_df <- aa_means_full[cohort == "POOLED" & subset == "All" &
                        roi %in% c("z_Whole_head", "z_Whole_body", "z_Hippocampal_tail", "z_CA1_Sub_body", "dZ_CA1SubHead_minus_Tail")]
p3a_df[, stage_lab := factor(aa_stage,
  levels = c("N_AnegTneg", "A_AposTneg", "B_AposTmtl", "CD_AposTneo", "I_AnegTpos")
)]
p3a_df[, roi_lab := factor(roi,
  levels = c("z_Whole_head", "z_Whole_body", "z_Hippocampal_tail", "z_CA1_Sub_body", "dZ_CA1SubHead_minus_Tail"),
  labels = c("Whole Head (z)", "Whole Body (z)", "Hippocampal Tail (z)", "CA1\u2013Sub Body (z)", "\u0394z (CA1\u2013Sub Head \u2212 Tail)")
)]

p3a <- ggplot(p3a_df, aes(x = stage_lab, y = mean_val, colour = roi_lab, group = roi_lab)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "#444444", linewidth = 0.4) +
  geom_line(data = p3a_df[aa_stage != "I_AnegTpos"], linewidth = 0.85, position = position_dodge(width = 0.18)) +
  geom_pointrange(aes(ymin = mean_val - 1.96 * se_val, ymax = mean_val + 1.96 * se_val),
                  size = 0.42, position = position_dodge(width = 0.18)) +
  scale_x_discrete(labels = c(
    expression(atop("N", "(A\u2212T\u2212)")),
    expression(atop("A", "(A+T\u2212)")),
    expression(atop("B", "(A+" * T[MTL] * "+)")),
    expression(atop("C+D", "(A+" * T[Neo] * "+)")),
    expression(atop("I", "(A\u2212T+)"))
  )) +
  scale_colour_manual(values = c(
    "Whole Head (z)" = "#2F7EC1",
    "Whole Body (z)" = "#3D9A57",
    "Hippocampal Tail (z)" = "#C8443A",
    "CA1\u2013Sub Body (z)" = "#EFA13B",
    "\u0394z (CA1\u2013Sub Head \u2212 Tail)" = "#7E6148"
  ), name = NULL) +
  labs(title = "a   2024 AA biological staging gradient (Pooled ADNI + HABS-HD, N = 2,568)",
       subtitle = "Mean normative z (\u00b195% CI): Tail/Body reduced from Stage B, Head from C+D; Stage I is not part of the A+ sequence",
       x = "2024 AA Biological Stage (A\u03b2-CL \u2265 20 & Tau-PET \u00b112 mo)", y = "Normative z-score / \u0394z") +
  theme_yu(9.0) + theme(legend.position = "bottom") + guides(colour = guide_legend(nrow = 2))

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
                 "CA1\u2013Sub Head", "CA1\u2013Sub Body", "Presub Head", "CA4\u2013DG Body",
                 "Parasub (Ctrl)", "\u0394z (Head \u2212 Tail)", "Mahalanobis Dz"))
)]
hm_df[, stars := fifelse(q_fdr < 0.001, "***", fifelse(q_fdr < 0.01, "**", fifelse(q_fdr < 0.05, "*", "")))]
hm_df[, lbl := sprintf("%.2f%s", partial_rho, stars)]

p3b <- ggplot(hm_df, aes(x = col_key, y = roi_lab, fill = partial_rho)) +
  geom_tile(colour = "white", linewidth = 0.5) +
  geom_text(aes(label = lbl), size = 2.45, fontface = "bold",
            colour = ifelse(abs(hm_df$partial_rho) > 0.28, "white", "#111111")) +
  scale_fill_gradient2(low = "#2166AC", mid = "#F7F7F7", high = "#B2182B",
                       midpoint = 0, limits = c(-0.55, 0.45), name = "Partial \u03c1") +
  labs(title = "b   Dual-tau convergence (Core 2 PET & Core 1 plasma p-tau217)",
       subtitle = "Covariate-adjusted partial Spearman \u03c1 (* q < 0.05, ** q < 0.01, *** q < 0.001 BH-FDR)",
       x = NULL, y = NULL) +
  theme_yu(8.5) +
  theme(axis.text.x = element_text(size = 7.4, lineheight = 0.9),
        panel.grid.major.y = element_blank(), legend.position = "right")

cc_plot <- cocor_df[comparison == "vs_Whole_head" & subset %in% c("Pure_CN", "All_NoDx") &
                    biomarker %in% c("tau_mtl_suvr", "log_ptau217") &
                    roi_candidate %in% c("z_Hippocampal_tail", "z_Whole_body", "z_CA1_Sub_body")]
cc_plot[, roi_lab := factor(roi_candidate,
  levels = c("z_Hippocampal_tail", "z_Whole_body", "z_CA1_Sub_body"),
  labels = c("Hipp Tail\nvs Head", "Whole Body\nvs Head", "CA1\u2013Sub Body\nvs Head")
)]
cc_plot[, track_lab := paste0(cohort, " ", ifelse(biomarker == "tau_mtl_suvr", "Tau-PET", "p-tau217"))]
cc_plot[, sub_lab := ifelse(subset == "Pure_CN", "Preclinical (CN)", "All-Spectrum")]
cc_plot[, z_stronger := -hittner_z]
cc_plot[, sig_flag := ifelse(q_fdr < 0.05, "q < 0.05", "q \u2265 0.05")]

p3c <- ggplot(cc_plot, aes(x = roi_lab, y = z_stronger, colour = track_lab, shape = sig_flag)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "#444444", linewidth = 0.4) +
  geom_hline(yintercept = c(-1.96, 1.96), linetype = "dotted", colour = "#999999", linewidth = 0.35) +
  geom_point(position = position_dodge(width = 0.55), size = 2.7) +
  geom_linerange(aes(ymin = 0, ymax = z_stronger), position = position_dodge(width = 0.55), linewidth = 0.6) +
  facet_wrap(~ sub_lab) +
  scale_colour_manual(values = c("ADNI Tau-PET" = "#2F7EC1", "ADNI p-tau217" = "#7AA6DC",
                                 "HABS-HD Tau-PET" = "#C8443A", "HABS-HD p-tau217" = "#EFA13B"), name = NULL) +
  scale_shape_manual(values = c("q < 0.05" = 16, "q \u2265 0.05" = 1), name = NULL) +
  labs(title = "c   Hittner's Z test: posterior/body vs anterior head",
       subtitle = "Positive Z = stronger tau\u2013atrophy correlation than Whole Head",
       x = NULL, y = "Hittner's Z (>0 favors posterior/body)") +
  theme_yu(8.5) + theme(legend.position = "bottom") + guides(colour = guide_legend(nrow = 2))

hhr_p <- melt(
  hhr_tau_df[biomarker %in% c("tau_mtl_suvr", "log_ptau217") & region %in% c("CA23DG_body", "CA1_Sub_body", "Subiculum_body")],
  id.vars = c("subset", "biomarker", "region", "n_paired", "T2_vs_T1_p"),
  measure.vars = c("T1_rho", "T2_rho"),
  variable.name = "modality", value.name = "rho"
)
hhr_p[, modality := ifelse(modality == "T1_rho", "1 mm\u00b3 T1-FS8.2", "T2-ASHS")]
hhr_p[, reg_lab := factor(region, levels = c("CA23DG_body", "CA1_Sub_body", "Subiculum_body"),
                          labels = c("CA2/3\u2013DG\n(Body)", "CA1\u2013Sub\n(Body)", "Subiculum\n(Body)"))]
hhr_p[, bm_lab := paste0(ifelse(biomarker == "tau_mtl_suvr", "Tau-PET", "p-tau217"), " (", ifelse(subset == "Pure_CN", "CN", "All"), ")")]

p3d <- ggplot(hhr_p, aes(x = reg_lab, y = -rho, fill = modality)) +
  geom_col(position = position_dodge(width = 0.7), width = 0.62, alpha = 0.92) +
  facet_wrap(~ bm_lab, ncol = 2) +
  scale_fill_manual(values = c("1 mm\u00b3 T1-FS8.2" = "#8C8C8C", "T2-ASHS" = "#3D9A57"), name = NULL) +
  labs(title = "d   HABS-HD paired T1-FS8.2 vs T2-ASHS validation",
       subtitle = "Atrophy association (\u2212partial \u03c1) controlling eTIV, slices & scanner",
       x = NULL, y = "Tau\u2013atrophy association (\u2212partial \u03c1)") +
  theme_yu(8.5) + theme(legend.position = "bottom")

fig3 <- (yu_panel(p3a) | yu_panel(p3b)) / (yu_panel(p3c) | yu_panel(p3d)) + plot_layout(widths = c(1.05, 1.15), heights = c(1.05, 1))
save_both_quartz(fig3, "Fig3_Aim2_AA_Staging_DualTau_Cocor", width = 13.8, height = 9.4)

# ==============================================================================
# FIGURE 4: VARIANCE DECOMPOSITION, FINGERPRINTS, MISMATCH & BRAIN RESERVE (14.2 x 9.4)
# ==============================================================================
hier_df    <- fread(file.path(BASE_DIR, "results_aim3/aim3_hierarchical_variance_decomp.csv"))
fp_df      <- fread(file.path(BASE_DIR, "results_aim3/aim3_vascular_ad_spatial_fingerprints.csv"))
reserve_df <- fread(file.path(BASE_DIR, "results_aim3/aim3_brain_reserve_protective_cox.csv"))

ROI10 <- c("Whole_hippocampus", "Whole_head", "Whole_body", "Hippocampal_tail",
           "CA1_Sub_head", "CA1_Sub_body", "Presubiculum_head", "Presubiculum_body",
           "CA4_DG_head", "CA4_DG_body")

hd_plot <- melt(
  hier_df[outcome_scale == "Normative_z" & cohort %in% c("ADNI_All", "HABS-HD_All", "MCSA_All") &
          roi %in% c("Whole_hippocampus", "Whole_head", "Whole_body", "Hippocampal_tail", "CA1_Sub_head", "CA1_Sub_body")],
  id.vars = c("cohort", "roi", "n"),
  measure.vars = c("dR2_M1_Abeta", "dR2_M2_Tau", "dR2_M3_Vasc"),
  variable.name = "block", value.name = "dR2"
)
hd_plot[, cohort_lab := factor(cohort, levels = c("ADNI_All", "HABS-HD_All", "MCSA_All"),
                               labels = c("ADNI (A\u03b2 + Tau + T1-WMH)", "HABS-HD (A\u03b2 + Tau + Vascular/Metabolic)", "MCSA (A\u03b2 + CVRS / Blood Pressure)"))]
hd_plot[, roi_lab := factor(roi,
  levels = c("Whole_hippocampus", "Whole_head", "Whole_body", "Hippocampal_tail", "CA1_Sub_head", "CA1_Sub_body"),
  labels = c("Whole", "Head", "Body", "Tail", "CA1\u2013Sub\nHead", "CA1\u2013Sub\nBody")
)]
hd_plot[, block_lab := factor(block, levels = c("dR2_M1_Abeta", "dR2_M2_Tau", "dR2_M3_Vasc"),
                              labels = c("A\u03b2-PET (\u0394R\u00b2)", "Tau-PET / p-tau217 (\u0394R\u00b2)", "Vascular / Metabolic (\u0394R\u00b2)"))]

p4a <- ggplot(hd_plot, aes(x = roi_lab, y = dR2 * 100, fill = block_lab)) +
  geom_col(width = 0.68, alpha = 0.92) +
  facet_wrap(~ cohort_lab, scales = "free_y") +
  scale_fill_manual(values = c("A\u03b2-PET (\u0394R\u00b2)" = "#2F7EC1", "Tau-PET / p-tau217 (\u0394R\u00b2)" = "#C8443A",
                               "Vascular / Metabolic (\u0394R\u00b2)" = "#3D9A57"), name = NULL) +
  labs(title = "a   Hierarchical variance decomposition (net \u0394R\u00b2 on normative z, eTIV stripped)",
       subtitle = "Incremental variance explained sequentially by A\u03b2, Tau, and Vascular/Metabolic burden",
       x = NULL, y = "Incremental variance explained (\u0394R\u00b2, %)") +
  theme_yu(8.5) + theme(legend.position = "bottom")

fp_hm <- rbindlist(list(
  fp_df[cohort == "HABS-HD" & mode == "Joint_pTau217_Vasc_Int" & predictor %in% c("pt_z", "king_z", "cvrs_z", "a1c_z"),
        .(col_lbl = fifelse(predictor == "pt_z", "HABS-HD\np-tau217",
                    fifelse(predictor == "king_z", "HABS-HD\nKING",
                    fifelse(predictor == "cvrs_z", "HABS-HD\nCVRS", "HABS-HD\nHbA1c"))), roi, beta, q_fdr)],
  fp_df[cohort == "MCSA" & mode == "Joint_Abeta_CVRS_Int" & predictor %in% c("ab_z", "cvrs_z"),
        .(col_lbl = ifelse(predictor == "ab_z", "MCSA\nA\u03b2-PET", "MCSA\nCVRS"), roi, beta, q_fdr)],
  fp_df[cohort == "ADNI" & mode == "Single_AdjDemo" & predictor %in% c("tau_mtl_suvr", "log_wmh"),
        .(col_lbl = ifelse(predictor == "tau_mtl_suvr", "ADNI\nTau-PET", "ADNI\nT1-WMH"), roi, beta, q_fdr)]
))
fp_hm[, roi_lab := factor(roi, levels = rev(ROI10),
                          labels = rev(c("Whole Hipp", "Whole Head", "Whole Body", "Hipp Tail",
                                         "CA1\u2013Sub Head", "CA1\u2013Sub Body", "Presub Head", "Presub Body",
                                         "CA4\u2013DG Head", "CA4\u2013DG Body")))]
fp_hm[, col_lbl := factor(col_lbl, levels = c("ADNI\nTau-PET", "HABS-HD\np-tau217", "MCSA\nA\u03b2-PET",
                                              "ADNI\nT1-WMH", "HABS-HD\nKING", "HABS-HD\nCVRS", "HABS-HD\nHbA1c", "MCSA\nCVRS"))]
fp_hm[, stars := fifelse(q_fdr < 0.001, "***", fifelse(q_fdr < 0.01, "**", fifelse(q_fdr < 0.05, "*", "")))]
fp_hm[, lbl := sprintf("%.2f%s", beta, stars)]

p4b <- ggplot(fp_hm, aes(x = col_lbl, y = roi_lab, fill = beta)) +
  geom_tile(colour = "white", linewidth = 0.5) +
  geom_text(aes(label = lbl), size = 2.35, fontface = "bold",
            colour = ifelse(abs(fp_hm$beta) > 0.34, "white", "#111111")) +
  scale_fill_gradient2(low = "#2166AC", mid = "#F7F7F7", high = "#B2182B",
                       midpoint = 0, limits = c(-0.75, 0.25), oob = scales::squish, name = "Std \u03b2") +
  labs(title = "b   AD vs vascular/metabolic spatial fingerprints",
       subtitle = "Standardized \u03b2 on normative z (* q < 0.05, ** q < 0.01, *** q < 0.001 BH-FDR)",
       x = NULL, y = NULL) +
  theme_yu(8.5) + theme(axis.text.x = element_text(size = 5.9, lineheight = 0.92), panel.grid.major.y = element_blank())

at_lvls <- c("Ref_AnegTneg_Normal", "BrainReserve_AposTneg_High", "TypicalAD_AposTpos", "NonAD_Anterior_HSLATE_compat")
dt_mm <- copy(dt)
dt_mm[, mismatch_pheno := NA_character_]
dt_mm[cohort %in% c("ADNI", "HABS-HD") & !is.na(at_group_cl20_12m) & at_group_cl20_12m != "", mismatch_pheno := fifelse(
  at_group_cl20_12m == "A+T+", "TypicalAD_AposTpos",
  fifelse(at_group_cl20_12m == "A+T-" & z_CA1_Sub_head > 0, "BrainReserve_AposTneg_High",
  fifelse(at_group_cl20_12m == "A-T-" & z_CA1_Sub_head < -1.645 & z_Hippocampal_tail > -1.0, "NonAD_Anterior_HSLATE_compat",
  fifelse(at_group_cl20_12m == "A-T-" & z_CA1_Sub_head >= -1.645 & z_Whole_hippocampus >= -1.645, "Ref_AnegTneg_Normal",
          "Other_AT")))
)]
sc_mm <- dt_mm[cohort %in% c("ADNI", "HABS-HD") & mismatch_pheno %in% at_lvls]
sc_mm[, ph_lab := factor(mismatch_pheno,
  levels = at_lvls,
  labels = c("Ref: A\u2212T\u2212 Normal", "Brain Reserve: A+T\u2212 (z > 0)", "Typical AD: A+T+", "Suspected Non-AD (HS/LATE-compatible)")
)]
p4c <- ggplot(sc_mm, aes(x = z_Hippocampal_tail, y = z_CA1_Sub_head, colour = ph_lab)) +
  geom_hline(yintercept = -1.645, linetype = "dashed", colour = "#555555", linewidth = 0.4) +
  geom_vline(xintercept = -1.0,   linetype = "dashed", colour = "#555555", linewidth = 0.4) +
  geom_point(data = sc_mm[mismatch_pheno == "Ref_AnegTneg_Normal"], alpha = 0.22, size = 1.2) +
  geom_point(data = sc_mm[mismatch_pheno != "Ref_AnegTneg_Normal"], alpha = 0.78, size = 1.7) +
  coord_cartesian(xlim = c(-4.5, 3.2), ylim = c(-4.5, 3.2)) +
  scale_colour_manual(values = c(
    "Ref: A\u2212T\u2212 Normal" = "#B0B7C3",
    "Brain Reserve: A+T\u2212 (z > 0)" = "#3D9A57",
    "Typical AD: A+T+" = "#C8443A",
    "Suspected Non-AD (HS/LATE-compatible)" = "#2F7EC1"
  ), name = NULL) +
  labs(title = "c   Pathology\u2013structure mismatch groups (ADNI + HABS-HD)",
       subtitle = "Dashed cutoffs: CA1\u2013Sub Head <5th centile (\u22121.645) & Tail spared (>\u22121.0)",
       x = "Hippocampal Tail normative z", y = "CA1\u2013subiculum Head normative z") +
  theme_yu(8.5) + theme(legend.position = "bottom") + guides(colour = guide_legend(nrow = 2))

res_p <- reserve_df[predictor %in% c("z_Whole_hippocampus", "z_CA1_Sub_head", "z_CA1_Sub_body", "z_Hippocampal_tail")]
res_p[, pred_lab := factor(predictor,
  levels = c("z_Whole_hippocampus", "z_CA1_Sub_head", "z_CA1_Sub_body", "z_Hippocampal_tail"),
  labels = c("Whole Hipp", "CA1\u2013Sub Head", "CA1\u2013Sub Body", "Hipp Tail")
)]
res_p[, coh_lab := factor(cohort, levels = c("POOLED_3COH", "ADNI", "MCSA", "HABS-HD"),
                          labels = c("Pooled 3-Cohort", "ADNI", "MCSA", "HABS-HD"))]

p4d <- ggplot(res_p, aes(x = pred_lab, y = HR_per_1SD_higher_z, colour = coh_lab)) +
  geom_hline(yintercept = 1.0, linetype = "dashed", colour = "#333333", linewidth = 0.45) +
  geom_pointrange(aes(ymin = ci_lo, ymax = ci_hi), position = position_dodge(width = 0.55), size = 0.45) +
  scale_colour_manual(values = c("Pooled 3-Cohort" = "#111111", "ADNI" = "#2F7EC1", "MCSA" = "#3D9A57", "HABS-HD" = "#C8443A"), name = NULL) +
  labs(title = "d   Baseline structure and progression in A\u03b2+ CN",
       subtitle = "Adjusted Cox HR per +1 SD z (age, sex, education, APOE \u03b54, A\u03b2-CL)",
       x = NULL, y = "Conversion HR (95% CI; <1 = lower hazard)") +
  theme_yu(8.5) + theme(legend.position = "bottom")

fig4 <- (yu_panel(p4a) / ((yu_panel(p4b) | yu_panel(p4c) | yu_panel(p4d)) + plot_layout(widths = c(1.18, 1.0, 0.90)))) + plot_layout(heights = c(0.95, 1.15))
save_both_quartz(fig4, "Fig4_Aim3_VarianceDecomp_Vascular_Mismatch", width = 14.2, height = 9.4)

# ==============================================================================
# FIGURE 5: LONGITUDINAL INTERCEPT vs SLOPE LMM, UNSWITCHED & RCI (14.0 x 9.2)
# ==============================================================================
lmm_all <- fread(file.path(BASE_DIR, "results_aim3/aim3_longitudinal_lmm_intercept_slope.csv"))
rci_df  <- fread(file.path(BASE_DIR, "results_aim3/aim3_longitudinal_rci_true_drift.csv"))

lmm_p <- lmm_all[scale == "Normative_z" & cohort %in% c("HABS-HD", "MCSA") &
                 roi %in% c("Whole_hippocampus", "CA1_Sub_head", "CA1_Sub_body", "Hippocampal_tail", "CA3_CA4_total") &
                 phenotype %in% c("TypicalAD_AposTpos", "BrainReserve_AposTneg_High", "NonAD_Anterior_HSLATE_compat",
                                  "Apos_LowStruct", "BrainReserve_Apos_High")]
lmm_p[, roi_lab := factor(roi,
  levels = c("Whole_hippocampus", "CA1_Sub_head", "CA1_Sub_body", "Hippocampal_tail", "CA3_CA4_total"),
  labels = c("Whole", "CA1\u2013Sub\nHead", "CA1\u2013Sub\nBody", "Tail", "CA3\u2013CA4\n(Ctrl)")
)]
lmm_p[, ph_short := fifelse(phenotype %in% c("TypicalAD_AposTpos", "Apos_LowStruct"), "AD / A+ High-Risk",
                    fifelse(phenotype %in% c("BrainReserve_AposTneg_High", "BrainReserve_Apos_High"), "Brain Reserve (A+ High z)",
                            "Suspected Non-AD (HS/LATE-compatible)"))]

p5a <- ggplot(lmm_p[subset == "Full_Longitudinal"], aes(x = roi_lab, y = beta3_slope_diff, colour = ph_short)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "#444444", linewidth = 0.4) +
  geom_pointrange(aes(ymin = beta3_slope_diff - 1.96 * se3, ymax = beta3_slope_diff + 1.96 * se3),
                  position = position_dodge(width = 0.55), size = 0.45) +
  facet_wrap(~ cohort) +
  coord_cartesian(ylim = c(-0.34, 0.24)) +
  scale_colour_manual(values = c("AD / A+ High-Risk" = "#C8443A", "Brain Reserve (A+ High z)" = "#3D9A57",
                                 "Suspected Non-AD (HS/LATE-compatible)" = "#2F7EC1"), name = NULL) +
  labs(title = expression(bold("a   Longitudinal annualized atrophy slope difference (" * beta[3] * ", " * Delta * "z/yr vs Reference)")),
       subtitle = "Time-varying scanner-adjusted LMM across hippocampal modules (CA3\u2013CA4 total = anatomical control)",
       x = NULL, y = expression("Annualized slope difference " * beta[3] * " (" * Delta * "z/yr, \u00b195% CI)")) +
  theme_yu(8.5) + theme(legend.position = "bottom")

dec_df <- lmm_all[scale == "Normative_z" & subset == "Full_Longitudinal" &
                  roi %in% c("CA1_Sub_head", "CA1_Sub_body", "Hippocampal_tail")]
dec_df[, ph_short := fifelse(phenotype %in% c("TypicalAD_AposTpos", "Apos_LowStruct"), "AD / A+ High-Risk",
                     fifelse(phenotype %in% c("BrainReserve_AposTneg_High", "BrainReserve_Apos_High"), "Brain Reserve (A+ High z)",
                             "Suspected Non-AD (HS/LATE-compatible)"))]
dec_df[, roi_lab := factor(roi, levels = c("CA1_Sub_head", "CA1_Sub_body", "Hippocampal_tail"),
                           labels = c("CA1\u2013Sub Head", "CA1\u2013Sub Body", "Hipp Tail"))]

p5b <- ggplot(dec_df, aes(x = beta2_intercept_diff, y = beta3_slope_diff, colour = ph_short, shape = cohort)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "#555555", linewidth = 0.4) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "#555555", linewidth = 0.4) +
  geom_point(size = 2.8, alpha = 0.9) +
  facet_wrap(~ roi_lab) +
  scale_colour_manual(values = c("AD / A+ High-Risk" = "#C8443A", "Brain Reserve (A+ High z)" = "#3D9A57",
                                 "Suspected Non-AD (HS/LATE-compatible)" = "#2F7EC1"), name = NULL) +
  scale_shape_discrete(name = "Cohort") +
  labs(title = expression(bold("b   Intercept (" * beta[2] * ") vs annualized slope (" * beta[3] * ")")),
       subtitle = expression("Baseline offset (" * beta[2] * ") plotted against annualized slope (" * beta[3] * ")"),
       x = expression("Baseline intercept difference " * beta[2] * " (z)"),
       y = expression("Annualized slope difference " * beta[3] * " (" * Delta * "z/yr)")) +
  theme_yu(8.5) + theme(legend.position = "bottom") + guides(colour = guide_legend(nrow = 2))

s6_cmp <- lmm_p[ph_short == "AD / A+ High-Risk"]
p5c <- ggplot(s6_cmp, aes(x = roi_lab, y = beta3_slope_diff, colour = subset)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "#444444", linewidth = 0.4) +
  geom_pointrange(aes(ymin = beta3_slope_diff - 1.96 * se3, ymax = beta3_slope_diff + 1.96 * se3),
                  position = position_dodge(width = 0.45), size = 0.45) +
  facet_wrap(~ cohort) +
  coord_cartesian(ylim = c(-0.36, 0.16)) +
  scale_colour_manual(values = c("Full_Longitudinal" = "#2F7EC1", "S6_Unswitched_Only" = "#C8443A"),
                      labels = c("Full Longitudinal (+scanner cov.)", "Unswitched Scanner Only"), name = NULL) +
  labs(title = "c   Unswitched-scanner sensitivity (AD / A+ High-Risk slope)",
       subtitle = "Directionally consistent but less precise after excluding cross-scanner upgrades",
       x = NULL, y = expression("Slope difference " * beta[3] * " (" * Delta * "z/yr, \u00b195% CI)")) +
  theme_yu(8.5) + theme(legend.position = "bottom")

rci_p <- rci_df[roi %in% c("Whole", "C1Sh", "C1Sb") & cohort %in% c("HABS-HD", "MCSA")]
rci_p[, ph_short := fifelse(phenotype %in% c("Ref_AnegTneg_Normal", "Ref_Aneg_Normal"), "Ref (A\u2212)",
                    fifelse(phenotype %in% c("BrainReserve_AposTneg_High", "BrainReserve_Apos_High"), "Brain Reserve",
                    fifelse(phenotype %in% c("TypicalAD_AposTpos", "Apos_LowStruct"), "AD / A+ High-Risk", "Suspected Non-AD")))]
rci_p[, ph_short := factor(ph_short, levels = c("Ref (A\u2212)", "Brain Reserve", "Suspected Non-AD", "AD / A+ High-Risk"))]
rci_p[, roi_lab := factor(roi, levels = c("Whole", "C1Sh", "C1Sb"), labels = c("Whole Hipp", "CA1\u2013Sub Head", "CA1\u2013Sub Body"))]

p5d <- ggplot(rci_p, aes(x = ph_short, y = rci_true_drop_pct, fill = roi_lab)) +
  geom_col(position = position_dodge(width = 0.72), width = 0.65, alpha = 0.9) +
  geom_hline(yintercept = 2.5, linetype = "dashed", colour = "#333333", linewidth = 0.4) +
  facet_wrap(~ cohort) +
  scale_fill_manual(values = c("Whole Hipp" = "#2F7EC1", "CA1\u2013Sub Head" = "#3D9A57", "CA1\u2013Sub Body" = "#C8443A"), name = NULL) +
  labs(title = "d   Reliable Change Index (RCI < \u22121.96) true drift rate",
       subtitle = "Proportion exceeding test\u2013retest error (dashed = nominal 2.5%)",
       x = NULL, y = "True longitudinal drop rate (%)") +
  theme_yu(8.5) + theme(axis.text.x = element_text(angle = 18, hjust = 1), legend.position = "bottom")

fig5 <- (yu_panel(p5a, "a", expression(bold("Longitudinal annualized atrophy slope difference (" * beta[3] * ", " * Delta * "z/yr vs Reference)"))) |
         yu_panel(p5b, "b", expression(bold("Intercept (" * beta[2] * ") vs annualized slope (" * beta[3] * ")")))) /
        (yu_panel(p5c) | yu_panel(p5d)) + plot_layout(heights = c(1.05, 1))
save_both_quartz(fig5, "Fig5_Aim3_Longitudinal_Intercept_Slope_LMM", width = 14.0, height = 9.2)

# ==============================================================================
# FIGURE 6: 3-COHORT PROGNOSIS, LOCO FROZEN VALIDATION, Aβ− RISK & DCA (14.6 x 10.2)
# Strictly 3 cohorts (ADNI, MCSA, HABS-HD; zero leakage LOCO OOS & frozen Ridge)
# ==============================================================================
forest_df <- fread(file.path(RES3_DIR, "step17_cox_forest_3cohort.csv"))
joint_df  <- fread(file.path(RES3_DIR, "step17_presub_plus_whole_joint_cox_3cohort.csv"))
opt_df    <- fread(file.path(RES3_DIR, "step17_loco_external_and_optimism_3cohort.csv"))
dca_all   <- fread(file.path(RES3_DIR, "aim4_dca_net_benefit_curves_3cohort.csv"))
km_all    <- fread(file.path(RES3_DIR, "step17_km_curves_3cohort.csv"))
rt_all    <- fread(file.path(RES3_DIR, "step17_km_risktable_3cohort.csv"))

# Panel 6a: Huang/Yu survminer-style KM + Risk Table — ADNI MCI-to-Dementia (Aβ-PET x LOCO Whole Hipp; N=388, 97 events)
km_v2 <- copy(km_all[panel == "ADNI_MCI_Abeta_x_Whole"])
rt_df <- copy(rt_all[panel == "ADNI_MCI_Abeta_x_Whole"])

km_levels <- c(
  "A\u03b2\u2212 / High Whole Hipp",
  "A\u03b2\u2212 / Low Whole Hipp",
  "A\u03b2+ / High Whole Hipp",
  "A\u03b2+ / Low Whole Hipp"
)
km_cols <- c(
  "A\u03b2\u2212 / High Whole Hipp" = "#2F7EC1",
  "A\u03b2\u2212 / Low Whole Hipp"  = "#3D9A57",
  "A\u03b2+ / High Whole Hipp"      = "#EFA13B",
  "A\u03b2+ / Low Whole Hipp"       = "#C8443A"
)
km_short_labels <- c(
  "A\u03b2\u2212 / High Whole Hipp" = "A\u03b2\u2212 / high whole",
  "A\u03b2\u2212 / Low Whole Hipp"  = "A\u03b2\u2212 / low whole",
  "A\u03b2+ / High Whole Hipp"      = "A\u03b2+ / high whole",
  "A\u03b2+ / Low Whole Hipp"       = "A\u03b2+ / low whole"
)
km_v2[, stratum := factor(stratum, levels = km_levels)]
rt_df[, stratum := factor(stratum, levels = km_levels)]
rt_df[, strata_rev := factor(stratum, levels = rev(km_levels))]

km_ci <- copy(km_v2)[order(stratum, time)]
km_ci[, xmax := shift(time, type = "lead", fill = 5), by = stratum]
km_ci <- km_ci[time < 5 & is.finite(lower) & is.finite(upper)]
km_ci[, xmax := pmin(xmax, 5)]
km_step <- km_v2[time <= 5]
km_cens <- km_v2[n_censor > 0 & time <= 5]

mci_j <- joint_df[track == "1E_ADNI_MCI_AbetaCL" & cohort == "ADNI"]
hr_expr <- sprintf(
  "'LOCO Whole Hipp (per \u22121 SD): HR = %.2f (%.2f\u2013%.2f), ' * italic(P) * ' = 5.8 ' %%*%% 10^-13",
  mci_j$marg_whole_HR, mci_j$marg_whole_lo, mci_j$marg_whole_hi
)
lr_p_mci <- km_v2$logrank_p[1]
lr_exp   <- floor(log10(lr_p_mci))
lr_mant  <- lr_p_mci / (10^lr_exp)
lr_expr  <- sprintf("'Log-rank ' * italic(P) * ' = %.1f ' %%*%% 10^%d * ';  N = %d, %d events'",
                    lr_mant, lr_exp, mci_j$n, mci_j$events)

p6a_km <- ggplot() +
  geom_rect(data = km_ci,
            aes(xmin = time, xmax = xmax, ymin = lower, ymax = upper, fill = stratum),
            alpha = 0.16, colour = NA, show.legend = FALSE) +
  geom_step(data = km_step,
            aes(x = time, y = surv, colour = stratum),
            linewidth = 0.85) +
  geom_point(data = km_cens,
             aes(x = time, y = surv, colour = stratum),
             shape = 3, size = 1.3, stroke = 0.5, show.legend = FALSE) +
  annotate("text", x = 0.08, y = 0.145, hjust = 0, vjust = 0.5, size = 2.45,
           family = "Arial", parse = TRUE, label = hr_expr) +
  annotate("text", x = 0.08, y = 0.060, hjust = 0, vjust = 0.5, size = 2.45,
           family = "Arial", parse = TRUE, label = lr_expr) +
  scale_colour_manual(values = km_cols, name = "Baseline strata (A\u03b2-PET & LOCO z)") +
  scale_fill_manual(values = km_cols, guide = "none") +
  scale_x_continuous(breaks = 0:5, expand = expansion(mult = c(0.08, 0.04))) +
  scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.25),
                     labels = sprintf("%.2f", seq(0, 1, 0.25)),
                     expand = expansion(mult = c(0.02, 0.02))) +
  coord_cartesian(xlim = c(0, 5), ylim = c(0, 1)) +
  labs(x = "Follow-up time (years)", y = "Dementia-free survival") +
  theme_yu(8.5) +
  theme(
    legend.position = "inside",
    legend.position.inside = c(0.02, 0.22),
    legend.justification = c(0, 0),
    legend.title = element_text(size = 7.4, face = "bold", colour = "black"),
    legend.text = element_text(size = 7.2, colour = "black"),
    legend.key.height = unit(0.32, "cm"),
    legend.key.width = unit(0.45, "cm"),
    legend.background = element_rect(fill = alpha("white", 0.88), colour = NA),
    plot.margin = margin(2, 6, 2, 4)
  )

p6a_rt <- ggplot(rt_df, aes(x = time, y = strata_rev,
                            label = sprintf("%d (%.0f)", n_risk, pct_risk),
                            colour = stratum)) +
  geom_text(size = 2.3, family = "Arial", show.legend = FALSE) +
  scale_colour_manual(values = km_cols, guide = "none") +
  scale_x_continuous(breaks = 0:5, expand = expansion(mult = c(0.08, 0.04))) +
  scale_y_discrete(labels = km_short_labels) +
  coord_cartesian(xlim = c(0, 5)) +
  labs(subtitle = "Number at risk (%)", x = "Follow-up time (years)", y = NULL) +
  theme_yu(8.2) +
  theme(
    axis.line.y = element_blank(),
    axis.ticks.y = element_blank(),
    axis.text.y = element_text(colour = unname(rev(km_cols)), size = 7.0, hjust = 1, margin = margin(r = 5)),
    axis.text.x = element_text(colour = "black", size = 7.6),
    axis.title.x = element_text(colour = "black", size = 8.0),
    plot.subtitle = element_text(size = 7.8, face = "plain", colour = "black", hjust = 0, margin = margin(b = 2)),
    plot.margin = margin(2, 6, 2, 4)
  )
p6a_stack <- (p6a_km / p6a_rt) + plot_layout(heights = c(3.3, 1.0))

# Panel 6b: 3-Cohort Forest Plot (All-CN adj biomarker + Pure Aβ-PET-Negative CN N=1,705)
for_p <- forest_df[
  ((subgroup %in% c("All_CN_Adj_pTau217", "All_CN_Adj_AbetaCL")) |
   (cohort == "POOLED_3COH" & subgroup == "Aneg_PET_CN") |
   (cohort == "POOLED_2COH" & subgroup == "Low_pTau217_CN")) &
  roi %in% c("z_Whole_hippocampus", "z_CA1_Sub_head", "z_CA1_Sub_body", "z_Presubiculum_head", "z_Hippocampal_tail", "D_z_7mod")
]
for_p[, roi_lab := factor(roi,
  levels = rev(c("z_Whole_hippocampus", "z_CA1_Sub_head", "z_CA1_Sub_body", "z_Presubiculum_head", "z_Hippocampal_tail", "D_z_7mod")),
  labels = rev(c("Whole Hipp", "CA1\u2013Sub Head", "CA1\u2013Sub Body", "Presub Head", "Hipp Tail", "Mahalanobis Dz"))
)]
for_p[, panel_grp := fifelse(subgroup %in% c("Aneg_PET_CN", "Low_pTau217_CN"),
                             "Biomarker-Negative CN (3-Cohort Pooled)", "All CN (Adj. p-tau217 / A\u03b2-CL)")]
for_p[, coh_lbl := fifelse(subgroup == "Aneg_PET_CN", "Pure A\u03b2-PET\u2212 CN (N = 1,705)",
                   fifelse(subgroup == "Low_pTau217_CN", "Low p-tau217 CN (N = 982)", cohort))]

p6b <- ggplot(for_p, aes(x = HR_per_1SD_worse, y = roi_lab, colour = coh_lbl)) +
  geom_vline(xintercept = 1.0, linetype = "dashed", colour = "#333333", linewidth = 0.45) +
  geom_pointrange(aes(xmin = ci_lo, xmax = ci_hi), position = position_dodge(width = 0.62), size = 0.42) +
  facet_wrap(~ panel_grp, scales = "free_x") +
  scale_colour_manual(values = c(
    "ADNI" = "#2F7EC1", "MCSA" = "#3D9A57", "HABS-HD" = "#C8443A",
    "Pure A\u03b2-PET\u2212 CN (N = 1,705)" = "#1D3557", "Low p-tau217 CN (N = 982)" = "#8C6BB1"
  ), name = NULL) +
  labs(title = expression(bold("b   Cox hazard ratios (per \u22121 SD normative z / +1 SD " * italic(D)[z] * ")")),
       subtitle = "Simultaneous joint Cox in pure A\u03b2\u2212 CN: Presub Head HR = 1.41 (P = 0.0024, I\u00b2 = 0%) vs Whole HR = 1.08 (P = 0.45)",
       x = "Adjusted Hazard Ratio (95% CI)", y = NULL) +
  theme_yu(8.5) + theme(legend.position = "bottom") + guides(colour = guide_legend(nrow = 2))

# Panel 6c: Strict Zero-Training LOCO External Validation (Optimism-Corrected Harrell C-index, B=1,000)
opt_p <- copy(opt_df[track %in% c("MCSA_CN_AbetaCL12m", "HABSHD_CN_pTau217", "ADNI_CN_AbetaCL",
                                  "ADNI_MCI_to_Dem_pTau217", "ADNI_MCI_to_Dem_AbetaCL") &
                     model %in% c("Step2_Plus_Biomarker", "Step3_Plus_WholeLOCO", "Step4_LOCO_FrozenDual")])
opt_p[, Track := factor(track,
  levels = c("MCSA_CN_AbetaCL12m", "HABSHD_CN_pTau217", "ADNI_CN_AbetaCL", "ADNI_MCI_to_Dem_pTau217", "ADNI_MCI_to_Dem_AbetaCL"),
  labels = c("MCSA CN\n(A\u03b2-CL, n=844)", "HABS-HD CN\n(p-tau217, n=1,692)", "ADNI CN\n(A\u03b2-CL, n=550)",
             "ADNI MCI\n(p-tau217, n=228)", "ADNI MCI\n(A\u03b2-CL, n=388)")
)]
opt_p[, Mod := factor(model,
  levels = c("Step2_Plus_Biomarker", "Step3_Plus_WholeLOCO", "Step4_LOCO_FrozenDual"),
  labels = c("Step 2: Clinical + Biomarker", "Step 3: + LOCO Whole Hipp", "Step 4: + LOCO Frozen Dual-Axis")
)]
opt_p[, `:=`(c_lo_corr = C_app_lo - optimism_C, c_hi_corr = C_app_hi - optimism_C)]

p6c <- ggplot(opt_p, aes(x = Track, y = C_corrected, fill = Mod)) +
  geom_col(position = position_dodge(0.76), width = 0.68, alpha = 0.92) +
  geom_errorbar(aes(ymin = c_lo_corr, ymax = c_hi_corr), position = position_dodge(0.76), width = 0.18, linewidth = 0.42) +
  geom_text(aes(label = sprintf("%.3f", C_corrected), y = c_hi_corr + 0.008),
            position = position_dodge(0.76), vjust = 0, size = 2.15, fontface = "bold", colour = "#111111") +
  scale_fill_manual(values = c("Step 2: Clinical + Biomarker" = "#8C8C8C",
                               "Step 3: + LOCO Whole Hipp" = "#3D9A57",
                               "Step 4: + LOCO Frozen Dual-Axis" = "#C8443A"), name = NULL) +
  coord_cartesian(ylim = c(0.58, 0.90)) +
  labs(title = "c   Zero-training LOCO external validation (bootstrap optimism-corrected C)",
       subtitle = "Normative z & 11-feature Ridge weights trained strictly on the OTHER 2 cohorts (MCSA Dual > Whole: P = 0.022)",
       x = NULL, y = "Optimism-corrected C-index (95% CI)") +
  theme_yu(8.3) + theme(legend.position = "bottom", axis.text.x = element_text(size = 7.4))

# Panel 6d: 3-Cohort Decision Curve Analysis (ADNI MCI 3-yr, MCSA CN 5-yr, ADNI CN 5-yr)
dca_p <- dca_all[cohort %in% c("ADNI_MCI_to_Dem_AbetaCL", "MCSA_CN_AbetaCL12m", "ADNI_CN_pTau217")]
dca_p[, coh_lab := factor(cohort,
  levels = c("ADNI_MCI_to_Dem_AbetaCL", "MCSA_CN_AbetaCL12m", "ADNI_CN_pTau217"),
  labels = c("ADNI MCI (3-yr)", "MCSA CN (5-yr)", "ADNI CN (5-yr)")
)]
dca_p[, mod_lab := factor(model,
  levels = c("Step2_pTau217_or_AB", "Step3_WholeHipp", "Step4_DualAxis_CV"),
  labels = c("Step 2: Biomarker", "Step 3: + Whole Hipp", "Step 4: + Dual-Axis")
)]
dca_ref <- unique(dca_p[, .(coh_lab, pt, treat_all, treat_none)])

p6d <- ggplot(dca_p, aes(x = pt * 100, y = net_benefit, colour = mod_lab)) +
  geom_line(data = dca_ref, aes(x = pt * 100, y = treat_all), colour = "#888888", linetype = "dotted", linewidth = 0.55, inherit.aes = FALSE) +
  geom_hline(yintercept = 0, colour = "#222222", linewidth = 0.4) +
  geom_line(linewidth = 0.85) +
  facet_wrap(~ coh_lab, scales = "free_y") +
  coord_cartesian(ylim = c(-0.01, NA)) +
  scale_colour_manual(values = c("Step 2: Biomarker" = "#8C8C8C",
                                 "Step 3: + Whole Hipp" = "#3D9A57",
                                 "Step 4: + Dual-Axis" = "#C8443A"), name = NULL) +
  labs(title = "d   Decision curve analysis (3-yr & 5-yr net clinical benefit)",
       subtitle = "Dotted line = Treat All; largest net benefit gain in prodromal ADNI MCI and community MCSA CN",
       x = "Risk threshold probability (%)", y = "Net clinical benefit") +
  theme_yu(8.4) + theme(legend.position = "bottom")

p6a_panel <- yu_panel(p6a_stack, "a", "ADNI MCI-to-dementia survival (A\u03b2-PET \u00d7 LOCO Whole Hippocampus)")
p6b_panel <- yu_panel(p6b, "b", expression(bold("Cox hazard ratios (per \u22121 SD normative z / +1 SD " * italic(D)[z] * ")")))
fig6 <- (p6a_panel | p6b_panel) / (yu_panel(p6c) | yu_panel(p6d)) + plot_layout(heights = c(1.22, 1.0))
save_both_quartz(fig6, "Fig6_Aim4_Prognosis_LOCO_3Cohort", width = 14.6, height = 10.2)

# ==============================================================================
# FIGURE 7: CROSS-SCALE AHBA SPATIAL TRANSCRIPTOMICS (14.0 x 9.6)
# Decouples top row (p_a | p_b) from bottom row (p_c | p_d) via wrap_elements()
# so Panel a's -log10(q) y-axis title sits flush against Panel a!
# ==============================================================================
RES_AHBA <- file.path(BASE_DIR, "results_step13_ahba")
genes  <- fread(file.path(RES_AHBA, "step13_ahba_whole_transcriptome_dualaxis.csv"))
mods   <- fread(file.path(RES_AHBA, "step13_ahba_celltype_and_pathology_enrichment.csv"))
paths  <- fread(file.path(RES_AHBA, "step13_ahba_gprofiler_pathways.csv"))
prof5  <- fread(file.path(RES3_DIR, "step17_ahba_5bin_module_profiles_3cohort.csv"))
taurho <- fread(file.path(RES3_DIR, "aim2_dual_tau_partial_spearman_3cohort.csv"))

base_theme7 <- theme_yu(9.5) +
  theme(
    plot.subtitle = element_text(size = 8.0, colour = "#555555", hjust = 0, margin = margin(b = 5)),
    axis.title = element_text(face = "plain", size = 8.7, colour = "black"),
    axis.text = element_text(size = 8.0, colour = "black"),
    legend.title = element_text(face = "bold", size = 8.0),
    legend.text = element_text(size = 7.5),
    plot.margin = margin(5, 9, 5, 6)
  )

genes[, `:=`(
  neglogq = pmin(-log10(pmax(q_long, 1e-20)), 18),
  dir_grp = fcase(
    q_long < 0.05 & beta_long_AntPos < 0, "Posterior Tau-Axis (n = 2,024)",
    q_long < 0.05 & beta_long_AntPos > 0, "Anterior Non-AD Axis (n = 852)",
    default = "q \u2265 0.05"
  )
)]
genes[, dir_grp := factor(dir_grp, levels = c("Posterior Tau-Axis (n = 2,024)", "Anterior Non-AD Axis (n = 852)", "q \u2265 0.05"))]

lbl_genes <- data.table(
  gene_symbol = c("PVALB", "SORL1", "SORT1", "UNC13A", "MAPT", "KCNMB2",
                  "NR2F2", "CADM1", "APOE", "CLU", "AQP4"),
  tx = c(-0.46, -0.52, -0.50, -0.09, -0.08, -0.45,  0.46,  0.56,  0.49,  0.14,  0.42),
  ty = c( 9.50,  7.20,  4.80,  6.20,  3.80,  0.80, 17.60, 12.10,  6.80,  4.90,  0.90)
)
lbl_df <- merge(lbl_genes, genes[, .(gene_symbol, beta_long_AntPos, neglogq, dir_grp)], by = "gene_symbol")

p_a <- ggplot(genes, aes(x = beta_long_AntPos, y = neglogq, color = dir_grp)) +
  geom_point(data = genes[dir_grp == "q \u2265 0.05"], size = 0.65, alpha = 0.28) +
  geom_point(data = genes[dir_grp != "q \u2265 0.05"], size = 1.05, alpha = 0.65) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "#64748B", linewidth = 0.45) +
  geom_vline(xintercept = 0, linetype = "dotted", color = "#94A3B8", linewidth = 0.45) +
  geom_segment(data = lbl_df, aes(xend = tx, yend = ty), color = "#475569", linewidth = 0.35, show.legend = FALSE) +
  geom_point(data = lbl_df, shape = 21, fill = "#FFFFFF", stroke = 1.1, size = 2.3, show.legend = FALSE) +
  geom_label(data = lbl_df, aes(x = tx, y = ty, label = gene_symbol),
             size = 2.45, fontface = "bold.italic", label.padding = unit(0.11, "lines"),
             linewidth = 0.25, fill = "#FFFFFF", show.legend = FALSE) +
  scale_color_manual(values = c(
    "Posterior Tau-Axis (n = 2,024)" = "#1D4ED8",
    "Anterior Non-AD Axis (n = 852)" = "#D97706",
    "q \u2265 0.05" = "#CBD5E1"
  )) +
  coord_cartesian(xlim = c(-0.66, 0.72), ylim = c(0, 19.6)) +
  labs(
    title = "a  Whole-transcriptome longitudinal gradient (AHBA, 15,714 genes)",
    subtitle = "6 human donors (188 hippocampal samples; leave-one-donor-out median r = 0.988, range 0.788\u20130.990)",
    x = "Longitudinal effect \u03b2 (< 0 Posterior Body/Tail  |  > 0 Anterior Head)",
    y = expression(-log[10](italic(q))),
    color = NULL
  ) +
  base_theme7 +
  theme(legend.position = c(0.28, 0.89),
        legend.background = element_rect(fill = alpha("#FFFFFF", 0.88), color = NA),
        legend.key.height = unit(0.32, "cm"))

mods_plot <- copy(mods)
mods_plot[, label := fcase(
  module == "Excitatory_Neurons", "Excitatory\nNeurons",
  module == "Inhibitory_Neurons", "Inhibitory\nNeurons",
  module == "Astrocytes",         "Astrocytes",
  module == "Microglia",          "Microglia",
  module == "Oligodendrocytes",   "Oligodendrocytes",
  module == "OPCs",               "Oligodendrocyte\nPrecursors",
  module == "Endothelial_Vasc",   "Endothelial /\nVascular",
  module == "CSVD_BBB_Hypoxia",   "CSVD / BBB /\nHypoxia",
  module == "AD_GWAS_and_Tau_NFT","AD Risk &\nTau/NFT",
  module == "LATE_HSA_TDP43",     "RNA-Binding /\nTDP-43",
  module == "Myelin_Axonal_Integ","Myelin /\nAxonal"
)]
pos_b <- data.table(
  module = c("Excitatory_Neurons", "Inhibitory_Neurons", "Astrocytes", "Microglia",
             "Oligodendrocytes", "OPCs", "Endothelial_Vasc", "CSVD_BBB_Hypoxia",
             "AD_GWAS_and_Tau_NFT", "LATE_HSA_TDP43", "Myelin_Axonal_Integ"),
  lx = c(-3.75, -0.45,  7.90,  3.35,  5.55,  4.70,  5.65,  3.65, -2.55, -2.55, -2.45),
  ly = c(-0.35,  4.55,  1.25,  5.55,  3.25, -0.65,  4.65,  1.40,  1.15, -2.75,  3.15)
)
mods_plot <- merge(mods_plot, pos_b, by = "module")

p_b <- ggplot(mods_plot, aes(x = perm_Z_long, y = perm_Z_cyto)) +
  annotate("rect", xmin = -4.9, xmax = 0, ymin = -3.4, ymax = 7.1, fill = "#EFF6FF", alpha = 0.50) +
  annotate("rect", xmin = 0, xmax = 9.6, ymin = 0, ymax = 7.1, fill = "#FFFBEB", alpha = 0.58) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "#64748B", linewidth = 0.45) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "#64748B", linewidth = 0.45) +
  annotate("text", x = -4.6, y = 6.85, hjust = 0, vjust = 1, size = 2.6, fontface = "bold", color = "#1E40AF",
           label = "Posterior Tau-Vulnerable\n(Excitatory Neuron Niche)") +
  annotate("text", x = 9.3, y = 6.85, hjust = 1, vjust = 1, size = 2.6, fontface = "bold", color = "#B45309",
           label = "Anterior + CA1\u2013Sub Hotspot\n(Glial & Neurovascular Niche)") +
  geom_segment(aes(xend = lx, yend = ly), color = "#94A3B8", linewidth = 0.32) +
  geom_point(aes(fill = category, shape = category), size = 3.3, color = "#0F172A", stroke = 0.7) +
  geom_text(aes(x = lx, y = ly, label = label, color = category),
            size = 2.38, fontface = "bold", lineheight = 0.88, show.legend = FALSE) +
  scale_fill_manual(values = c("Cell_Type" = "#0D9488", "Neuropathology_Module" = "#DC2626"),
                    labels = c("Cell Type Marker Set", "Disease / Vascular Module")) +
  scale_color_manual(values = c("Cell_Type" = "#0F172A", "Neuropathology_Module" = "#991B1B")) +
  scale_shape_manual(values = c("Cell_Type" = 21, "Neuropathology_Module" = 23),
                     labels = c("Cell Type Marker Set", "Disease / Vascular Module")) +
  coord_cartesian(xlim = c(-4.9, 9.6), ylim = c(-3.4, 7.1)) +
  labs(
    title = "b  Dual-axis cellular & neuropathology enrichment (10,000 permutations)",
    subtitle = "Astrocytes (Z = +8.14), Microglia (+5.43), CSVD (+2.08/+2.10) and Excitatory (\u22122.74)",
    x = "Longitudinal enrichment Z (< 0 Posterior  |  > 0 Anterior Head)",
    y = "Cytoarchitectonic Z (< 0 CA4\u2013DG  |  > 0 CA1\u2013Sub)",
    fill = NULL, shape = NULL
  ) +
  base_theme7 +
  theme(legend.position = c(0.73, 0.13),
        legend.background = element_rect(fill = alpha("#FFFFFF", 0.90), color = "#E2E8F0", linewidth = 0.3))

sel_terms <- data.table(
  axis_set = c(
    rep("Posterior_Tau_Axis", 5),
    rep("CA1_Subiculum_Axis", 3),
    rep("Anterior_NonAD_Axis", 6)
  ),
  term_id = c(
    "GO:0098794", "GO:0099572", "GO:0098978", "REAC:R-HSA-112314", "REAC:R-HSA-9617324",
    "GO:0098803", "REAC:R-HSA-611105", "GO:0044391",
    "GO:0061687", "GO:0001568", "GO:0035886", "GO:0043534", "GO:0030198", "GO:0002252"
  ),
  short_name = c(
    "Postsynapse [GO:CC]", "Postsynaptic specialization [GO:CC]", "Glutamatergic synapse [GO:CC]",
    "Postsynaptic signal transmission [Reactome]", "NMDA receptor regulation [Reactome]",
    "Respiratory chain complex [CA1\u2013Sub]", "Respiratory electron transport [CA1\u2013Sub]", "Ribosomal subunit [CA1\u2013Sub]",
    "Inorganic detoxification [GO:BP]", "Blood vessel development [GO:BP]",
    "Vascular smooth muscle diff. [GO:BP]", "Endothelial cell migration [GO:BP]",
    "Extracellular matrix organization [GO:BP]", "Immune effector process [GO:BP]"
  )
)
p_sub <- merge(sel_terms, paths, by = c("axis_set", "term_id"), sort = FALSE)
p_sub[, `:=`(
  score = -log10(p_adj_fdr),
  axis_lbl = factor(fcase(
    axis_set == "Posterior_Tau_Axis",  "Posterior Tau-Axis (Synaptic)",
    axis_set == "CA1_Subiculum_Axis",  "CA1\u2013Subiculum (Metabolic/Hypoxia)",
    axis_set == "Anterior_NonAD_Axis", "Anterior Non-AD Axis (Vascular/Immune)"
  ), levels = c("Posterior Tau-Axis (Synaptic)", "CA1\u2013Subiculum (Metabolic/Hypoxia)", "Anterior Non-AD Axis (Vascular/Immune)")),
  fe_lbl = sprintf("FE %.1f\u00d7", fold_enrichment)
)]
p_sub[, short_name := factor(short_name, levels = rev(sel_terms$short_name))]

p_c <- ggplot(p_sub, aes(x = score, y = short_name, fill = axis_lbl)) +
  geom_col(width = 0.72, alpha = 0.90) +
  geom_text(aes(label = fe_lbl), hjust = -0.12, size = 2.45, fontface = "bold", color = "#334155") +
  geom_vline(xintercept = -log10(0.05), linetype = "dashed", color = "#64748B", linewidth = 0.4) +
  scale_fill_manual(values = c(
    "Posterior Tau-Axis (Synaptic)" = "#1D4ED8",
    "CA1\u2013Subiculum (Metabolic/Hypoxia)" = "#0D9488",
    "Anterior Non-AD Axis (Vascular/Immune)" = "#D97706"
  )) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.25))) +
  labs(
    title = "c  Whole-genome functional pathway decoding (g:Profiler, 15,714-gene background)",
    subtitle = "Background = all 15,714 hippocampal-expressed genes (BH-FDR q < 0.05; FE = fold enrichment)",
    x = expression(-log[10](italic(q))),
    y = NULL,
    fill = NULL
  ) +
  base_theme7 +
  theme(legend.position = "bottom", legend.direction = "horizontal",
        legend.key.size = unit(0.32, "cm"), legend.text = element_text(size = 7.2),
        axis.text.y = element_text(size = 7.3)) +
  guides(fill = guide_legend(nrow = 2, byrow = TRUE))

BINS5 <- c("CA1_Sub_head", "CA1_Sub_body", "CA4_DG_head", "CA4_DG_body", "Hippocampal_tail")
tpet_cn <- taurho[subset == "Pure_CN" & biomarker == "tau_mtl_suvr" & roi %in% paste0("z_", BINS5),
                  .(tpet_cn_atrophy = mean(-partial_rho)), by = .(mri_bin = sub("^z_", "", roi))]
prof5_full <- merge(prof5, tpet_cn, by = "mri_bin", sort = FALSE)
prof5_full[, tau_pet_comp := 0.5 * (as.numeric(scale(stageB_CN_atrophy)) + as.numeric(scale(tpet_cn_atrophy)))]

heat_mods <- c("Excitatory_Neurons", "AD_GWAS_and_Tau_NFT", "Astrocytes",
               "CSVD_BBB_Hypoxia", "Microglia", "Endothelial_Vasc", "Oligodendrocytes")
bin_order  <- c("Hippocampal_tail", "CA4_DG_body", "CA1_Sub_body", "CA4_DG_head", "CA1_Sub_head")
bin_pretty <- c("Hipp Tail\n(Posterior)", "CA4\u2013DG\nBody", "CA1\u2013Sub\nBody", "CA4\u2013DG\nHead", "CA1\u2013Sub\nHead (Anterior)")

r_map <- sapply(heat_mods, function(mn) cor(prof5_full[[mn]], prof5_full$tau_pet_comp))
row2_lbl <- "MRI: CN Tau-PET Atrophy (\u2212\u03c1)"
hm_list <- list(
  data.table(row_lbl = "MRI: Stage B CN Tau Atrophy", mri_bin = prof5_full$mri_bin, val = as.numeric(scale(prof5_full$stageB_CN_atrophy))),
  data.table(row_lbl = row2_lbl,                      mri_bin = prof5_full$mri_bin, val = as.numeric(scale(prof5_full$tpet_cn_atrophy)))
)
mod_names_clean <- c(
  Excitatory_Neurons  = "AHBA: Excitatory Neurons",
  AD_GWAS_and_Tau_NFT = "AHBA: AD/Tau Genes",
  Astrocytes          = "AHBA: Astrocytes",
  CSVD_BBB_Hypoxia    = "AHBA: CSVD/BBB/Hypoxia",
  Microglia           = "AHBA: Microglia",
  Endothelial_Vasc    = "AHBA: Endothelial/Vascular",
  Oligodendrocytes    = "AHBA: Oligodendrocytes"
)
row_order <- c("MRI: Stage B CN Tau Atrophy", row2_lbl)
for (mn in heat_mods) {
  lbl <- sprintf("%s (r = %+.2f)", mod_names_clean[[mn]], r_map[[mn]])
  row_order <- c(row_order, lbl)
  hm_list[[length(hm_list) + 1L]] <- data.table(
    row_lbl = lbl, mri_bin = prof5_full$mri_bin, val = as.numeric(scale(prof5_full[[mn]]))
  )
}
hm_dt <- rbindlist(hm_list)
hm_dt[, mri_bin := factor(mri_bin, levels = bin_order, labels = bin_pretty)]
hm_dt[, row_lbl := factor(row_lbl, levels = rev(row_order))]

p_d <- ggplot(hm_dt, aes(x = mri_bin, y = row_lbl, fill = val)) +
  geom_tile(color = "#FFFFFF", linewidth = 0.85) +
  geom_text(aes(label = sprintf("%+.1f", val)), size = 2.55, fontface = "bold",
            color = ifelse(abs(hm_dt$val) > 0.95, "#FFFFFF", "#0F172A")) +
  geom_hline(yintercept = 7.5, color = "#0F172A", linewidth = 1.0) +
  scale_fill_gradient2(low = "#1D4ED8", mid = "#F8FAFC", high = "#D97706", midpoint = 0, limits = c(-1.7, 1.7), oob = scales::squish) +
  labs(
    title = "d  Cross-scale MRI-to-AHBA coupling across 5 dual-axis compartments",
    subtitle = "Descriptive, n = 5 bins; r vs mean of row-standardized Stage B and CN tau-PET atrophy",
    x = NULL, y = NULL, fill = "Row Z"
  ) +
  base_theme7 +
  theme(axis.text.x = element_text(size = 7.4, face = "bold"),
        axis.text.y = element_text(size = 7.3, face = "bold"),
        legend.position = "right", legend.key.height = unit(0.85, "cm"), legend.key.width = unit(0.28, "cm"))

row_top <- wrap_elements(full = (yu_panel(p_a) | yu_panel(p_b)) + plot_layout(widths = c(1.03, 1.0)))
row_bot <- wrap_elements(full = (yu_panel(p_c) | yu_panel(p_d)) + plot_layout(widths = c(1.08, 1.0)))
fig7 <- (row_top / row_bot) + plot_layout(heights = c(1.04, 1.0))
save_both_quartz(fig7, "Fig7_Step13_AHBA_Spatial_Transcriptomics", width = 14.0, height = 9.6)

cat("\nALL 7 POLISHED MAIN FIGURES REGENERATED CLEANLY!\n")
