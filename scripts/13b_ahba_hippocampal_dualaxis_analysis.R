#!/usr/bin/env Rscript
# ==============================================================================
# Step 13b: Cross-Scale Human Hippocampal Spatial Transcriptomics & Cell-Type
#           Decoding using Official 6-Donor Allen Human Brain Atlas (AHBA)
# Protocol: Arnatkeviciute et al. (2019) / abagen gold-standard IBF (>=50%),
#           within-donor Scaled Robust Sigmoid (SRS), and Differential Stability
#           (DS) probe selection across all 6 adult human donor brains.
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(lme4)
  library(lmerTest)
})

set.seed(20261225)

BASE_DIR <- Sys.getenv("HIPPDUALAXIS_ANALYSIS_DIR", unset = ".")
AHBA_DIR <- file.path(BASE_DIR, "data_ahba")
OUT_DIR  <- file.path(BASE_DIR, "results_step13_ahba")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

# 1. Load Probes & 6-Donor Hippocampal Samples
probes <- fread(file.path(AHBA_DIR, "Probes.csv"))
ann    <- fread(file.path(AHBA_DIR, "all6_hipp_sample_annot.csv"))
donors <- unique(ann$donor_id)

cat(sprintf("Loaded AHBA: %d probes | %d hippocampal samples across %d donors\n",
            nrow(probes), nrow(ann), length(donors)))
print(ann[, .N, by = .(donor_uid, donor_id)])
print(ann[, .(n = .N, y_mean = round(mean(mni_y), 1), y_min = round(min(mni_y), 1), y_max = round(max(mni_y), 1)),
          by = .(structure_acronym, structure_name)][order(-n)])

# Restrict strictly to core hippocampal formation subfields (CA1, CA2, CA3, CA4, DG, S [subiculum])
CORE_SUBFIELDS <- c("CA1", "CA2", "CA3", "CA4", "DG", "S")
ann <- ann[structure_acronym %in% CORE_SUBFIELDS]
ann[, `:=`(
  cyto_grp = fifelse(structure_acronym %in% c("CA1", "S"), "CA1_Sub", "CA234_DG"),
  cyto_CA1Sub = as.integer(structure_acronym %in% c("CA1", "S")),
  # Canonical Poppenk (2013) / Strange (2014) human hippocampal head-body boundary: MNI y >= -21 mm
  long_zone = fifelse(mni_y >= -21, "Anterior_Head", "Posterior_BodyTail"),
  long_3zone = fcase(mni_y >= -21, "Anterior_Head",
                     mni_y >= -30, "Middle_Body",
                     default = "Posterior_Tail")
)]
ann[, mni_y_z := as.numeric(scale(mni_y)), by = donor_id]
ann[, dual_comp := paste0(long_zone, "_", cyto_grp)]

cat("\nCore Hippocampal Formation Samples (N =", nrow(ann), "):\n")
print(ann[, .N, by = .(long_zone, cyto_grp)])
print(ann[, .N, by = .(donor_uid, long_zone)])

# Load per-donor expression and PACall matrices restricted to core hippocampal sample keys
expr_list <- list(); pa_list <- list()
for (did in donors) {
  keys <- ann[donor_id == did, sample_key]
  e_d  <- fread(file.path(AHBA_DIR, paste0("hipp_expr_", did, ".csv")), select = c("probe_id", keys))
  p_d  <- fread(file.path(AHBA_DIR, paste0("hipp_pacall_", did, ".csv")), select = c("probe_id", keys))
  expr_list[[as.character(did)]] <- e_d
  pa_list[[as.character(did)]]   <- p_d
}

# Align all donors on probe_id
probe_ids <- expr_list[[1]]$probe_id
E_raw <- do.call(cbind, lapply(expr_list, function(d) as.matrix(d[, -1, with = FALSE])))
P_raw <- do.call(cbind, lapply(pa_list,   function(d) as.matrix(d[, -1, with = FALSE])))
rownames(E_raw) <- probe_ids
rownames(P_raw) <- probe_ids

# Ensure column order matches ann$sample_key identically
E_raw <- E_raw[, ann$sample_key, drop = FALSE]
P_raw <- P_raw[, ann$sample_key, drop = FALSE]

# 2. Gold-Standard Arnatkeviciute (2019) / abagen Probe Filtering & Selection
# (a) Valid Entrez ID & annotated gene symbol (drop CUST_/A_ unmapped probes)
pr_ok <- probes[!is.na(entrez_id) & nzchar(gene_symbol) & !grepl("^(CUST_|A_)", gene_symbol)]
# (b) Intensity-Based Filtering (IBF): PACall == 1 in >= 50% of all hippocampal samples
pa_rate <- rowMeans(P_raw[as.character(pr_ok$probe_id), , drop = FALSE] == 1, na.rm = TRUE)
pr_ok[, pa_rate := pa_rate]
pr_keep <- pr_ok[pa_rate >= 0.50]
cat(sprintf("\nProbes passing valid Entrez + IBF >= 50%%: %d probes covering %d unique genes\n",
            nrow(pr_keep), uniqueN(pr_keep$gene_symbol)))

# (c) Within-donor Scaled Robust Sigmoid (SRS) normalization (abagen default)
srs_norm_mat <- function(M, donor_vec) {
  out <- matrix(NA_real_, nrow = nrow(M), ncol = ncol(M), dimnames = dimnames(M))
  for (did in unique(donor_vec)) {
    idx <- which(donor_vec == did)
    sub <- M[, idx, drop = FALSE]
    med <- apply(sub, 1, median, na.rm = TRUE)
    iqr <- apply(sub, 1, IQR, na.rm = TRUE)
    iqr[iqr < 1e-8] <- apply(sub[iqr < 1e-8, , drop = FALSE], 1, sd, na.rm = TRUE)
    iqr[iqr < 1e-8] <- 1.0
    z   <- (sub - med) / (iqr / 1.35)
    sig <- 1 / (1 + exp(-z))
    rmin <- apply(sig, 1, min, na.rm = TRUE)
    rmax <- apply(sig, 1, max, na.rm = TRUE)
    rng  <- rmax - rmin
    rng[rng < 1e-8] <- 1.0
    out[, idx] <- (sig - rmin) / rng
  }
  out
}

E_sub <- E_raw[as.character(pr_keep$probe_id), , drop = FALSE]
E_srs <- srs_norm_mat(E_sub, ann$donor_id)

# (d) Differential Stability (DS) probe selection across 6 donors (mean pairwise Spearman across shared subfields)
# Compute per-donor mean expression across the 6 subfields (CA1, CA2, CA3, CA4, DG, S)
sf_levels <- c("CA1", "CA2", "CA3", "CA4", "DG", "S")
donor_sf_mats <- lapply(donors, function(did) {
  m <- matrix(NA_real_, nrow = nrow(E_srs), ncol = length(sf_levels))
  for (j in seq_along(sf_levels)) {
    idx <- which(ann$donor_id == did & ann$structure_acronym == sf_levels[j])
    if (length(idx) > 0) m[, j] <- rowMeans(E_srs[, idx, drop = FALSE], na.rm = TRUE)
  }
  m
})

# Vectorized DS score per probe
n_pr <- nrow(E_srs)
n_d  <- length(donors)
ds_sum <- numeric(n_pr); ds_cnt <- integer(n_pr)
for (a in 1:(n_d - 1)) {
  for (b in (a + 1):n_d) {
    ma <- donor_sf_mats[[a]]; mb <- donor_sf_mats[[b]]
    shared <- which(colSums(!is.na(ma)) > 0 & colSums(!is.na(mb)) > 0)
    if (length(shared) >= 4) {
      xa <- t(apply(ma[, shared, drop = FALSE], 1, rank))
      xb <- t(apply(mb[, shared, drop = FALSE], 1, rank))
      xa <- xa - rowMeans(xa); xb <- xb - rowMeans(xb)
      denom <- sqrt(rowSums(xa^2) * rowSums(xb^2))
      r_ab <- ifelse(denom > 1e-12, rowSums(xa * xb) / denom, 0)
      ds_sum <- ds_sum + r_ab
      ds_cnt <- ds_cnt + 1L
    }
  }
}
pr_keep[, ds_score := fifelse(ds_cnt > 0, ds_sum / ds_cnt, 0)]
pr_keep[, raw_var  := apply(E_sub, 1, var, na.rm = TRUE)]

# Select single highest-DS probe per gene (breaking ties by raw_var)
setorder(pr_keep, gene_symbol, -ds_score, -raw_var)
pr_sel <- pr_keep[, .SD[1], by = gene_symbol]
G_srs  <- E_srs[as.character(pr_sel$probe_id), , drop = FALSE]
rownames(G_srs) <- pr_sel$gene_symbol

cat(sprintf("Final deduplicated human hippocampal transcriptome: %d unique genes x %d samples\n",
            nrow(G_srs), ncol(G_srs)))

# 3. Whole-Transcriptome Dual-Axis Linear Models (Vectorized Exact OLS controlling donor + both axes!)
# Model: expr ~ mni_y_z (Anterior [+] vs Posterior [-]) + cyto_CA1Sub (CA1/Sub [+] vs CA234/DG [-]) + factor(donor_id)
X <- model.matrix(~ mni_y_z + cyto_CA1Sub + factor(donor_id), data = ann)
df_res <- nrow(X) - ncol(X)
XtX_inv <- solve(crossprod(X))
P_hat   <- XtX_inv %*% t(X)

# Standardize each gene across samples so beta_long and beta_cyto are directly interpretable standardized effect sizes!
G_z <- t(scale(t(G_srs)))
B_mat <- G_z %*% t(P_hat)                  # genes x p
Res_mat <- G_z - B_mat %*% t(X)            # genes x n
sigma2 <- rowSums(Res_mat^2) / df_res

se_long <- sqrt(sigma2 * XtX_inv["mni_y_z", "mni_y_z"])
se_cyto <- sqrt(sigma2 * XtX_inv["cyto_CA1Sub", "cyto_CA1Sub"])
t_long  <- B_mat[, "mni_y_z"] / se_long
t_cyto  <- B_mat[, "cyto_CA1Sub"] / se_cyto
p_long  <- 2 * pt(-abs(t_long), df = df_res)
p_cyto  <- 2 * pt(-abs(t_cyto), df = df_res)

# Also compute unadjusted Anterior-vs-Posterior binary difference (Head y>=-21 minus BodyTail y<-21)
ant_idx <- which(ann$long_zone == "Anterior_Head")
pos_idx <- which(ann$long_zone == "Posterior_BodyTail")
diff_ant_pos <- rowMeans(G_z[, ant_idx, drop = FALSE]) - rowMeans(G_z[, pos_idx, drop = FALSE])

# Leave-One-Donor-Out (LODO) replication consistency of whole-transcriptome longitudinal gradient
lodo_cor <- numeric(length(donors))
names(lodo_cor) <- paste0("Drop_", donors)
single_donor_betas <- matrix(NA_real_, nrow = nrow(G_z), ncol = length(donors))
colnames(single_donor_betas) <- as.character(donors)
for (k in seq_along(donors)) {
  did <- donors[k]
  idx_out <- which(ann$donor_id != did)
  X_lo <- model.matrix(~ mni_y_z + cyto_CA1Sub + factor(donor_id), data = ann[idx_out])
  b_lo <- (G_z[, idx_out, drop = FALSE] %*% t(solve(crossprod(X_lo)) %*% t(X_lo)))[, "mni_y_z"]
  lodo_cor[k] <- cor(B_mat[, "mni_y_z"], b_lo, method = "pearson")

  idx_in <- which(ann$donor_id == did)
  X_in <- model.matrix(~ mni_y_z + cyto_CA1Sub, data = ann[idx_in])
  single_donor_betas[, k] <- (G_z[, idx_in, drop = FALSE] %*% t(solve(crossprod(X_in)) %*% t(X_in)))[, "mni_y_z"]
}
# Directional sign concordance across donors (how many of 6 donors agree on sign of beta_long)
donor_sign_agree <- rowSums(sign(single_donor_betas) == sign(B_mat[, "mni_y_z"]))

gene_res <- data.table(
  gene_symbol = rownames(G_z),
  entrez_id = pr_sel$entrez_id,
  ds_score = round(pr_sel$ds_score, 4),
  pa_rate = round(pr_sel$pa_rate, 3),
  beta_long_AntPos = round(B_mat[, "mni_y_z"], 4),
  se_long = round(se_long, 4),
  t_long = round(t_long, 3),
  p_long = p_long,
  q_long = p.adjust(p_long, "BH"),
  diff_Head_minus_BodyTail = round(diff_ant_pos, 4),
  donor_sign_agree_of6 = donor_sign_agree,
  beta_cyto_CA1Sub = round(B_mat[, "cyto_CA1Sub"], 4),
  t_cyto = round(t_cyto, 3),
  p_cyto = p_cyto,
  q_cyto = p.adjust(p_cyto, "BH")
)
setorder(gene_res, p_long)
fwrite(gene_res, file.path(OUT_DIR, "step13_ahba_whole_transcriptome_dualaxis.csv"))

n_ant_q05 <- sum(gene_res$q_long < 0.05 & gene_res$beta_long_AntPos > 0)
n_pos_q05 <- sum(gene_res$q_long < 0.05 & gene_res$beta_long_AntPos < 0)
n_ant_q01 <- sum(gene_res$q_long < 0.01 & gene_res$beta_long_AntPos > 0)
n_pos_q01 <- sum(gene_res$q_long < 0.01 & gene_res$beta_long_AntPos < 0)
n_ca1_q05 <- sum(gene_res$q_cyto < 0.05 & gene_res$beta_cyto_CA1Sub > 0)
n_dg_q05  <- sum(gene_res$q_cyto < 0.05 & gene_res$beta_cyto_CA1Sub < 0)

cat(sprintf("\n=== WHOLE-TRANSCRIPTOME DUAL-AXIS DISCOVERY (%d genes, N=%d samples, 6 donors) ===\n",
            nrow(gene_res), nrow(ann)))
cat(sprintf("Longitudinal Axis (q<0.05): Anterior-Enriched = %d | Posterior-Enriched = %d\n", n_ant_q05, n_pos_q05))
cat(sprintf("Longitudinal Axis (q<0.01): Anterior-Enriched = %d | Posterior-Enriched = %d\n", n_ant_q01, n_pos_q01))
cat(sprintf("Cytoarchitectonic (q<0.05): CA1/Sub-Enriched  = %d | CA234/DG-Enriched  = %d\n", n_ca1_q05, n_dg_q05))
cat(sprintf("LODO whole-transcriptome replication r: min = %.4f, median = %.4f, max = %.4f\n",
            min(lodo_cor), median(lodo_cor), max(lodo_cor)))

# Export clean gene lists for official g:Profiler REST API pathway enrichment
writeLines(gene_res$gene_symbol, file.path(OUT_DIR, "gprof_background_all_hipp_genes.txt"))
writeLines(gene_res[q_long < 0.01 & beta_long_AntPos < 0][order(t_long)][1:min(.N, 500)]$gene_symbol,
           file.path(OUT_DIR, "gprof_posterior_tau_axis_genes.txt"))
writeLines(gene_res[q_long < 0.01 & beta_long_AntPos > 0][order(-t_long)][1:min(.N, 500)]$gene_symbol,
           file.path(OUT_DIR, "gprof_anterior_nonad_axis_genes.txt"))
writeLines(gene_res[q_cyto < 0.01 & beta_cyto_CA1Sub > 0][order(-t_cyto)][1:min(.N, 500)]$gene_symbol,
           file.path(OUT_DIR, "gprof_ca1sub_axis_genes.txt"))
writeLines(gene_res[q_cyto < 0.01 & beta_cyto_CA1Sub < 0][order(t_cyto)][1:min(.N, 500)]$gene_symbol,
           file.path(OUT_DIR, "gprof_ca4dg_axis_genes.txt"))

# 4. Canonical Adult Human Brain Cell-Type & Neuropathology Module Decoding
# Literature-anchored canonical human brain cell-type markers (Lake 2018 / Darmanis 2015 / Seidlitz 2020)
CELL_SETS <- list(
  Excitatory_Neurons = c("SLC17A7", "CAMK2A", "SATB2", "NEUROD2", "NEUROD6", "TBR1", "SV2B", "NRGN",
                         "SYT1", "SNAP25", "RBFOX3", "GRIN1", "GRIN2A", "GRIN2B", "GRIA1", "GRIA2",
                         "DLG4", "SHANK1", "SHANK3", "ENC1", "HPCAL1", "PCP4", "PROX1", "CALB1", "WFS1", "FN1"),
  Inhibitory_Neurons = c("GAD1", "GAD2", "SLC32A1", "SLC6A1", "PVALB", "SST", "VIP", "LAMP5", "CCK",
                         "CALB2", "NPY", "TAC1", "LHX6", "SOX6", "ERBB4", "RELN", "ADARB2", "HTR3A",
                         "CNR1", "KIT", "NXPH1", "GRIK1", "KCNC1", "KCNC2"),
  Astrocytes         = c("GFAP", "AQP4", "ALDH1L1", "SLC1A2", "SLC1A3", "GLUL", "S100B", "SOX9",
                         "GJA1", "FGFR3", "CLU", "APOE", "NDRG2", "MLC1", "BMPR1B", "ATP1A2",
                         "SLC4A4", "AGT", "ALDOC", "ETNPPL", "DIO2", "GJB6", "RFX4"),
  Microglia          = c("C1QA", "C1QB", "C1QC", "CX3CR1", "P2RY12", "TMEM119", "AIF1", "CSF1R",
                         "TREM2", "TYROBP", "CD68", "CD74", "HLA-DRA", "HLA-DRB1", "ITGAM", "PTPRC",
                         "SPI1", "INPP5D", "LAPTM5", "C3", "MPEG1", "FYB1", "CTSS", "FCER1G", "HEXb"),
  Oligodendrocytes   = c("MBP", "PLP1", "MOG", "MAG", "MOBP", "CNP", "CLDN11", "OLIG1", "OLIG2",
                         "SOX10", "ERMN", "OPALIN", "TF", "UGT8", "FA2H", "GAL3ST1", "PLLP",
                         "MAL", "ENPP2", "GJC2", "ST18", "CAR2", "CRYAB"),
  OPCs               = c("PDGFRA", "CSPG4", "VCAN", "PCDH15", "PTPRZ1", "GPR17", "LHFPL3", "TNR",
                         "SOX6", "NKX2-2", "BCAN", "NEU4", "SMOC1", "MEGF11", "COL20A1", "SEMA5A"),
  Endothelial_Vasc   = c("CLDN5", "FLT1", "PECAM1", "CDH5", "VWF", "ERG", "TIE1", "TEK", "KDR",
                         "ESAM", "ABCB1", "SLC2A1", "MFSD2A", "OCLN", "TJP1", "NOS3", "EPAS1",
                         "PDGFRB", "RGS5", "NOTCH3", "ACTA2", "MYH11", "TAGLN", "COL4A1", "COL4A2", "FN1")
)

# Curated Neuropathology Gene Modules (Bellenguez 2022 AD/Tau; Nelson 2019/Dugan 2022 LATE/HS-A; CSVD/Hypoxia)
PATH_SETS <- list(
  AD_GWAS_and_Tau_NFT = c("MAPT", "APOE", "APP", "PSEN1", "PSEN2", "BIN1", "CLU", "PICALM", "SORL1",
                          "PTK2B", "FERMT2", "ABCA7", "CR1", "MS4A6A", "CD33", "TREM2", "TYROBP",
                          "INPP5D", "SPI1", "CASS4", "EPHA1", "CD2AP", "MEF2C", "ZCWPW1", "GSK3B",
                          "CDK5", "CDK5R1", "FYN", "MARK4", "STUB1", "BAG3", "CLTC", "SNX1", "ADAM10", "BACE1"),
  LATE_HSA_TDP43      = c("TARDBP", "TMEM106B", "GRN", "ABCC9", "KCNMB2", "SORT1", "VCP", "OPTN",
                          "SQSTM1", "TBK1", "FUS", "C9orf72", "ATXN2", "UBQLN2", "TIA1", "HNRNPA1",
                          "HNRNPA2B1", "ELAVL2", "ELAVL3", "ELAVL4", "STMN2", "UNC13A", "KCNJ8", "ANG"),
  CSVD_BBB_Hypoxia    = c("NOTCH3", "COL4A1", "COL4A2", "HTRA1", "TREX1", "GLA", "FOXF2", "TRIM47",
                          "TRIM65", "ICA1L", "WDR12", "NBEAL1", "EFEMP1", "PMF1", "SH3PXD2A",
                          "VEGFA", "KDR", "FLT1", "PECAM1", "CLDN5", "OCLN", "TJP1", "CDH5",
                          "PDGFRB", "VWF", "NOS3", "EDN1", "HIF1A", "EPAS1", "SLC2A1", "MFSD2A"),
  Myelin_Axonal_Integ = c("MBP", "PLP1", "MOG", "MAG", "MOBP", "CNP", "CLDN11", "NEFL", "NEFM", "NEFH",
                          "INA", "MAP2", "TUBB3", "STMN1", "GAP43", "SYP", "BSN", "PCLO")
)

ALL_SETS <- c(CELL_SETS, PATH_SETS)
set_cats <- c(rep("Cell_Type", length(CELL_SETS)), rep("Neuropathology_Module", length(PATH_SETS)))

# Run BOTH (a) Gene-level enrichment along whole-transcriptome t_long & t_cyto (Wilcoxon + 10,000 permutations)
# AND (b) Sample-level LMM module score across all N AHBA samples (lmer: score ~ mni_y_z + cyto_CA1Sub + (1|donor_id))
N_PERM <- 10000L
t_long_vec <- gene_res$t_long; names(t_long_vec) <- gene_res$gene_symbol
t_cyto_vec <- gene_res$t_cyto; names(t_cyto_vec) <- gene_res$gene_symbol
all_genes  <- gene_res$gene_symbol

mod_rows <- list()
sample_scores <- copy(ann[, .(sample_key, donor_uid, donor_id, structure_acronym, cyto_grp, cyto_CA1Sub, mni_x, mni_y, mni_z, mni_y_z, long_zone, long_3zone, dual_comp)])

for (idx in seq_along(ALL_SETS)) {
  snm <- names(ALL_SETS)[idx]
  cat_nm <- set_cats[idx]
  gs  <- intersect(toupper(ALL_SETS[[idx]]), toupper(all_genes))
  # Match exact case in all_genes
  g_matched <- all_genes[toupper(all_genes) %in% gs]
  n_g <- length(g_matched)
  if (n_g < 5) next

  # (a) Gene-level enrichment on t_long (positive = Anterior-enriched; negative = Posterior-enriched)
  obs_mean_long <- mean(t_long_vec[g_matched])
  obs_mean_cyto <- mean(t_cyto_vec[g_matched])
  w_long <- wilcox.test(t_long_vec[g_matched], t_long_vec[setdiff(all_genes, g_matched)])$p.value
  w_cyto <- wilcox.test(t_cyto_vec[g_matched], t_cyto_vec[setdiff(all_genes, g_matched)])$p.value

  # 10,000 random gene-set permutations of identical size n_g
  perm_long <- replicate(N_PERM, mean(sample(t_long_vec, n_g)))
  perm_cyto <- replicate(N_PERM, mean(sample(t_cyto_vec, n_g)))
  z_perm_long <- (obs_mean_long - mean(perm_long)) / sd(perm_long)
  z_perm_cyto <- (obs_mean_cyto - mean(perm_cyto)) / sd(perm_cyto)
  p_perm_long <- (sum(abs(perm_long - mean(perm_long)) >= abs(obs_mean_long - mean(perm_long))) + 1) / (N_PERM + 1)
  p_perm_cyto <- (sum(abs(perm_cyto - mean(perm_cyto)) >= abs(obs_mean_cyto - mean(perm_cyto))) + 1) / (N_PERM + 1)

  # (b) Sample-level module score (mean standardized expression across matched genes) + LMM controlling donor
  sc_vec <- as.numeric(scale(colMeans(G_z[g_matched, , drop = FALSE], na.rm = TRUE)))
  sample_scores[, (snm) := sc_vec]
  fit_lmm <- suppressMessages(lmer(as.formula(paste0(snm, " ~ mni_y_z + cyto_CA1Sub + (1 | donor_id)")), data = sample_scores))
  sm <- summary(fit_lmm)$coefficients

  mod_rows[[length(mod_rows) + 1L]] <- data.table(
    category = cat_nm,
    module = snm,
    n_genes_matched = n_g,
    gene_mean_t_long = round(obs_mean_long, 3),
    perm_Z_long = round(z_perm_long, 2),
    p_perm_long = signif(p_perm_long, 3),
    p_wilcox_long = signif(w_long, 3),
    lmm_beta_long_AntPos = round(sm["mni_y_z", "Estimate"], 3),
    lmm_p_long = signif(sm["mni_y_z", "Pr(>|t|)"], 3),
    gene_mean_t_cyto = round(obs_mean_cyto, 3),
    perm_Z_cyto = round(z_perm_cyto, 2),
    p_perm_cyto = signif(p_perm_cyto, 3),
    lmm_beta_cyto_CA1Sub = round(sm["cyto_CA1Sub", "Estimate"], 3),
    lmm_p_cyto = signif(sm["cyto_CA1Sub", "Pr(>|t|)"], 3),
    dominant_long_axis = fifelse(obs_mean_long > 0, "Anterior_Head_NonAD", "Posterior_BodyTail_Tau")
  )
}
mod_df <- rbindlist(mod_rows)
mod_df[, q_perm_long := signif(p.adjust(p_perm_long, "BH"), 3), by = category]
mod_df[, q_perm_cyto := signif(p.adjust(p_perm_cyto, "BH"), 3), by = category]
mod_df[, q_lmm_long  := signif(p.adjust(lmm_p_long, "BH"), 3),  by = category]
mod_df[, q_lmm_cyto  := signif(p.adjust(lmm_p_cyto, "BH"), 3),  by = category]
fwrite(mod_df, file.path(OUT_DIR, "step13_ahba_celltype_and_pathology_enrichment.csv"))
fwrite(sample_scores, file.path(OUT_DIR, "step13_ahba_sample_level_module_scores.csv"))

# 5. Flagship Individual Candidate Gene Spotlight (AD/Tau, LATE/HS-A, CSVD, Synaptic/Neurovascular)
SPOTLIGHT <- c("MAPT", "APOE", "BIN1", "CLU", "PICALM", "SORL1", "TREM2", "TYROBP", "GFAP", "AQP4",
               "TARDBP", "TMEM106B", "GRN", "ABCC9", "KCNMB2", "SORT1", "STMN2", "UNC13A",
               "NOTCH3", "COL4A1", "COL4A2", "HTRA1", "VEGFA", "FLT1", "CLDN5", "PDGFRB",
               "MBP", "PLP1", "MOG", "MOBP", "NEFL", "PROX1", "WFS1", "CALB1", "GAD1", "PVALB", "SST")
spot_df <- gene_res[gene_symbol %in% SPOTLIGHT][order(t_long)]
fwrite(spot_df, file.path(OUT_DIR, "step13_ahba_flagship_genes_dualaxis.csv"))

# 6. Direct Imaging-Transcriptomics Coupling Across 5 Matched Dual-Axis Hippocampal Compartments
# Map our exact verified 4-cohort MRI vulnerability metrics onto the 5 matching AHBA dual-axis bins:
#   1. Anterior_Head_CA1_Sub   <-> CA1_Sub_head (+ Presubiculum_head)
#   2. Posterior_Body_CA1_Sub  <-> CA1_Sub_body
#   3. Anterior_Head_CA234_DG  <-> CA4_DG_head
#   4. Posterior_Body_CA234_DG <-> CA4_DG_body
#   5. Posterior_Tail          <-> Hippocampal_tail (MNI y < -30 mm)
sample_scores[, mri_bin := fcase(
  long_3zone == "Posterior_Tail", "Hippocampal_tail",
  long_zone == "Anterior_Head" & cyto_grp == "CA1_Sub", "CA1_Sub_head",
  long_zone == "Anterior_Head" & cyto_grp == "CA234_DG", "CA4_DG_head",
  long_zone == "Posterior_BodyTail" & cyto_grp == "CA1_Sub", "CA1_Sub_body",
  long_zone == "Posterior_BodyTail" & cyto_grp == "CA234_DG", "CA4_DG_body",
  default = NA_character_
)]
bin_counts <- sample_scores[, .N, by = mri_bin]
cat("\nAHBA Samples Mapped to 5 FreeSurfer v8.2.0 Dual-Axis Bins:\n")
print(bin_counts)

# Extract exact empirical MRI vulnerability vectors from our Steps 06, 08, 11 verified CSVs!
aa_st <- fread(file.path(BASE_DIR, "results_aim2/aim2_aa_staging_contrasts.csv"))
dual_tau <- fread(file.path(BASE_DIR, "results_aim2/aim2_dual_tau_partial_spearman.csv"))
low_cox <- fread(file.path(BASE_DIR, "results_3cohort/step17_cox_forest_3cohort.csv"))

BINS5 <- c("CA1_Sub_head", "CA1_Sub_body", "CA4_DG_head", "CA4_DG_body", "Hippocampal_tail")
mri_stageB <- aa_st[cohort == "POOLED_ADNI_HABSHD" & track == "Pure_CN" & stage == "B_AposTmtl" & roi %in% paste0("z_", BINS5)]
mri_stageB[, roi_clean := sub("^z_", "", roi)]
mri_tau_cn <- dual_tau[cohort %in% c("ADNI", "HABS-HD") & subset == "Pure_CN" & biomarker == "tau_mtl_suvr" & roi %in% paste0("z_", BINS5),
                       .(taupet_cn_atrophy = mean(-partial_rho, na.rm = TRUE)), by = .(mri_bin = sub("^z_", "", roi))]
mri_lowAD  <- low_cox[cohort == "POOLED_3COH" & subgroup == "Pure_Aneg_PET_CN" & roi %in% paste0("z_", BINS5)]
mri_lowAD[, roi_clean := sub("^z_", "", roi)]

mri_prof <- data.table(mri_bin = BINS5)
mri_prof <- merge(mri_prof, mri_stageB[, .(mri_bin = roi_clean, stageB_CN_atrophy = -adj_beta_vs_N)], by = "mri_bin", all.x = TRUE)
mri_prof <- merge(mri_prof, mri_tau_cn, by = "mri_bin", all.x = TRUE)
mri_prof <- merge(mri_prof, mri_lowAD[, .(mri_bin = roi_clean, lowAD_nonad_logHR = log(HR_per_1SD_worse))], by = "mri_bin", all.x = TRUE)
mri_prof[, tau_composite := 0.5 * (as.numeric(scale(stageB_CN_atrophy)) + as.numeric(scale(taupet_cn_atrophy)))]

# Compute compartment-level cell-type & pathology module means across the 5 bins
mod_bin5 <- sample_scores[!is.na(mri_bin), lapply(.SD, mean, na.rm = TRUE), by = mri_bin, .SDcols = names(ALL_SETS)]
mod_bin5 <- merge(mri_prof, mod_bin5, by = "mri_bin", sort = FALSE)
fwrite(mod_bin5, file.path(OUT_DIR, "step13_ahba_5bin_module_profiles.csv"))

# Direct 5-bin spatial correlation between MRI vulnerability contrast and AHBA cell/pathology modules
coup_rows <- list()
for (mn in names(ALL_SETS)) {
  v_ahba <- mod_bin5[[mn]]
  coup_rows[[length(coup_rows) + 1L]] <- data.table(
    module = mn,
    r_vs_StageB_Tau = round(cor(v_ahba, mod_bin5$stageB_CN_atrophy, use = "complete.obs"), 3),
    r_vs_TauPET_CN = round(cor(v_ahba, mod_bin5$taupet_cn_atrophy, use = "complete.obs"), 3),
    r_vs_TauComposite = round(cor(v_ahba, mod_bin5$tau_composite, use = "complete.obs"), 3),
    r_vs_LowAD_3bin = if (sum(is.finite(mod_bin5$lowAD_nonad_logHR)) >= 3) round(cor(v_ahba, mod_bin5$lowAD_nonad_logHR, use = "complete.obs"), 3) else NA_real_
  )
}
coup_dt <- rbindlist(coup_rows)
fwrite(coup_dt, file.path(OUT_DIR, "step13_ahba_mri_5bin_coupling.csv"))

# Save LODO & summary stats
lodo_dt <- data.table(donor_dropped = names(lodo_cor), whole_transcriptome_r = round(lodo_cor, 4))
fwrite(lodo_dt, file.path(OUT_DIR, "step13_ahba_lodo_replication.csv"))

cat("\n=== 5-BIN MRI-TO-AHBA CROSS-SCALE COUPLING ===\n")
print(coup_dt)

cat("\n=== CELL-TYPE & NEUROPATHOLOGY MODULE ENRICHMENT ALONG DUAL-AXIS ===\n")
print(mod_df[, .(category, module, n_genes_matched, gene_mean_t_long, perm_Z_long, q_perm_long, lmm_beta_long_AntPos, q_lmm_long, dominant_long_axis)])

cat("\n=== TOP 12 POSTERIOR (TAU-AXIS) & TOP 12 ANTERIOR (NON-AD-AXIS) GENES ===\n")
print(gene_res[q_long < 0.01 & beta_long_AntPos < 0][order(t_long)][1:12, .(gene_symbol, beta_long_AntPos, t_long, q_long = signif(q_long, 3), donor_sign_agree_of6)])
print(gene_res[q_long < 0.01 & beta_long_AntPos > 0][order(-t_long)][1:12, .(gene_symbol, beta_long_AntPos, t_long, q_long = signif(q_long, 3), donor_sign_agree_of6)])

cat("\n=== FLAGSHIP NEUROPATHOLOGY & VASCULAR GENES ===\n")
print(spot_df[, .(gene_symbol, beta_long_AntPos, t_long, q_long = signif(q_long, 3), beta_cyto_CA1Sub, q_cyto = signif(q_cyto, 3), donor_sign_agree_of6)])
