#!/usr/bin/env Rscript
# ==============================================================================
# Step 13d: Publication-Grade Figure 7 — Cross-Scale AHBA Spatial Transcriptomics
#           and Cell-Type Decoding of Dual-Axis Hippocampal Vulnerability
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
})

BASE_DIR <- Sys.getenv("HIPPDUALAXIS_ANALYSIS_DIR", unset = ".")
FIG_DIR  <- file.path(BASE_DIR, "figures")
dir.create(FIG_DIR, recursive = TRUE, showWarnings = FALSE)

save_both_quartz <- function(plot_obj, stem_name, width, height, dpi = 300) {
  pdf_path <- file.path(FIG_DIR, paste0(stem_name, ".pdf"))
  png_path <- file.path(FIG_DIR, paste0(stem_name, ".png"))
  if (Sys.info()[["sysname"]] == "Darwin") {
    grDevices::quartz(type = "pdf", file = pdf_path, width = width, height = height)
    print(plot_obj); grDevices::dev.off()
    grDevices::quartz(type = "png", file = png_path, width = width, height = height, dpi = dpi)
    print(plot_obj); grDevices::dev.off()
  } else {
    ggsave(pdf_path, plot_obj, width = width, height = height, device = cairo_pdf)
    ggsave(png_path, plot_obj, width = width, height = height, dpi = dpi)
  }
}

# ==============================================================================
# FIGURE 7: CROSS-SCALE AHBA SPATIAL TRANSCRIPTOMICS (14.0 x 9.6)
# Decouples top row (p_a | p_b) from bottom row (p_c | p_d) via wrap_elements()
# so Panel a's -log10(q) y-axis title sits flush against Panel a!
# ==============================================================================
RES_AHBA <- file.path(BASE_DIR, "results_step13_ahba")
genes  <- fread(file.path(RES_AHBA, "step13_ahba_whole_transcriptome_dualaxis.csv"))
mods   <- fread(file.path(RES_AHBA, "step13_ahba_celltype_and_pathology_enrichment.csv"))
paths  <- fread(file.path(RES_AHBA, "step13_ahba_gprofiler_pathways.csv"))
prof5  <- fread(file.path(RES_AHBA, "step13_ahba_5bin_module_profiles.csv"))
taurho <- fread(file.path(BASE_DIR, "results_aim2/aim2_dual_tau_partial_spearman.csv"))

base_theme7 <- theme_classic(base_size = 9.5, base_family = "Arial") +
  theme(
    plot.title = element_text(face = "bold", size = 10.1, color = "#0F172A", hjust = 0),
    plot.subtitle = element_text(size = 8.0, color = "#475569", hjust = 0, margin = margin(b = 5)),
    axis.title = element_text(face = "bold", size = 8.7, color = "#1E293B"),
    axis.text = element_text(size = 8.0, color = "#334155"),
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
    subtitle = "6 human donors (188 hippocampal samples; leave-one-donor-out r = 0.988); adj. cytoarchitecture & donor",
    x = "Longitudinal effect \u03b2 (< 0 Posterior Body/Tail  |  > 0 Anterior Head)",
    y = expression(bold(-log[10](italic(q)))),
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
    subtitle = "Astrocytes (Z = +8.14), Microglia (+5.43) & CSVD (+2.08/+2.10) decouple from Excitatory (\u22122.74)",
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
    x = expression(bold(-log[10](italic(q)))),
    y = NULL,
    fill = NULL
  ) +
  base_theme7 +
  theme(legend.position = "bottom", legend.direction = "horizontal",
        legend.key.size = unit(0.32, "cm"), legend.text = element_text(size = 7.0),
        axis.text.y = element_text(size = 7.3))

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
    subtitle = "All 5 bins complete (r vs CN Tau-PET composite; ABCC9/CLDN5/PDGFRB peak in CA1\u2013Sub)",
    x = NULL, y = NULL, fill = "Row Z"
  ) +
  base_theme7 +
  theme(axis.text.x = element_text(size = 7.4, face = "bold"),
        axis.text.y = element_text(size = 7.3, face = "bold"),
        legend.position = "right", legend.key.height = unit(0.85, "cm"), legend.key.width = unit(0.28, "cm"))

row_top <- wrap_elements(full = (p_a | p_b) + plot_layout(widths = c(1.03, 1.0)))
row_bot <- wrap_elements(full = (p_c | p_d) + plot_layout(widths = c(1.08, 1.0)))
fig7 <- (row_top / row_bot) + plot_layout(heights = c(1.04, 1.0))
save_both_quartz(fig7, "Fig7_Step13_AHBA_Spatial_Transcriptomics", width = 14.0, height = 9.6)

cat("SAVED Figure 7 cleanly!\n")
