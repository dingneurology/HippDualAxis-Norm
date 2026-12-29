#!/usr/bin/env Rscript
# ==============================================================================
# Step 13e: AHBA Anti-Reviewer-Attack Sensitivities (Fulcher et al. / abagen)
#   1. Left-Hemisphere-Only Replication (n = 130 samples across all 6/6 donors):
#      - Whole-transcriptome 15,714-gene longitudinal beta correlation vs bilateral
#      - Sample-level LMM for all 11 cell-type & neuropathology modules
#   2. 3D MNI Spatial-Autocorrelation-Adjusted Mixed-Effects Models:
#      - nlme::lme(..., correlation = corExp(form = ~ mni_x + mni_y + mni_z | donor_id, nugget = TRUE))
#      - Within-donor contiguous circular-shift permutation along sorted MNI y (5,000 perms)
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(lme4)
  library(lmerTest)
  library(nlme)
})

set.seed(20261225)

BASE_DIR <- Sys.getenv("HIPPDUALAXIS_ANALYSIS_DIR", unset = ".")
AHBA_DIR <- file.path(BASE_DIR, "data_ahba")
RES_DIR  <- file.path(BASE_DIR, "results_step13_ahba")

ann_full <- fread(file.path(AHBA_DIR, "all6_hipp_sample_annot.csv"))
sc       <- fread(file.path(RES_DIR, "step13_ahba_sample_level_module_scores.csv"))
genes_bi <- fread(file.path(RES_DIR, "step13_ahba_whole_transcriptome_dualaxis.csv"))
mods_bi  <- fread(file.path(RES_DIR, "step13_ahba_celltype_and_pathology_enrichment.csv"))

# Merge hemisphere & exact structure_name onto sample scores
sc <- merge(sc, ann_full[, .(sample_key, structure_name)], by = "sample_key", all.x = TRUE, sort = FALSE)
sc[, is_left := as.integer(grepl("left", structure_name, ignore.case = TRUE))]
sc[, donor_f := factor(donor_id)]

# Add tiny deterministic jitter (1e-4 mm) ONLY if two samples share identical 3D MNI coordinates inside one donor (required by nlme::corExp)
sc[, `:=`(
  mx_j = mni_x + seq_len(.N) * 1e-4,
  my_j = mni_y + seq_len(.N) * 1e-4,
  mz_j = mni_z + seq_len(.N) * 1e-4
), by = donor_id]

cat(sprintf("AHBA Hemisphere breakdown: Total = %d | Left-Only = %d (across %d donors) | Right = %d (across %d donors)\n",
            nrow(sc), sum(sc$is_left == 1), uniqueN(sc[is_left == 1, donor_id]),
            sum(sc$is_left == 0), uniqueN(sc[is_left == 0, donor_id])))

# ------------------------------------------------------------------------------
# PART 1: Whole-Transcriptome Left-Hemisphere-Only Replication (15,714 genes)
# ------------------------------------------------------------------------------
probes <- fread(file.path(AHBA_DIR, "Probes.csv"))
donors <- unique(sc$donor_id)
expr_list <- list(); pa_list <- list()
for (did in donors) {
  keys <- sc[donor_id == did, sample_key]
  expr_list[[as.character(did)]] <- fread(file.path(AHBA_DIR, paste0("hipp_expr_", did, ".csv")), select = c("probe_id", keys))
  pa_list[[as.character(did)]]   <- fread(file.path(AHBA_DIR, paste0("hipp_pacall_", did, ".csv")), select = c("probe_id", keys))
}
probe_ids <- expr_list[[1]]$probe_id
E_raw <- do.call(cbind, lapply(expr_list, function(d) as.matrix(d[, -1, with = FALSE])))
P_raw <- do.call(cbind, lapply(pa_list,   function(d) as.matrix(d[, -1, with = FALSE])))
rownames(E_raw) <- probe_ids; rownames(P_raw) <- probe_ids
E_raw <- E_raw[, sc$sample_key, drop = FALSE]
P_raw <- P_raw[, sc$sample_key, drop = FALSE]

# Reconstruct exact 15,714 selected probes by matching gene_symbol + highest PA/var in bilateral
pr_ok <- probes[!is.na(entrez_id) & nzchar(gene_symbol) & !grepl("^(CUST_|A_)", gene_symbol)]
pr_ok[, pa_rate := rowMeans(P_raw[as.character(pr_ok$probe_id), , drop = FALSE] == 1, na.rm = TRUE)]
pr_keep <- pr_ok[pa_rate >= 0.50]

srs_norm_mat <- function(M, donor_vec) {
  out <- matrix(NA_real_, nrow = nrow(M), ncol = ncol(M), dimnames = dimnames(M))
  for (did in unique(donor_vec)) {
    idx <- which(donor_vec == did)
    sub <- M[, idx, drop = FALSE]
    med <- apply(sub, 1, median, na.rm = TRUE)
    iqr <- apply(sub, 1, IQR, na.rm = TRUE)
    iqr[iqr < 1e-8] <- apply(sub[iqr < 1e-8, , drop = FALSE], 1, sd, na.rm = TRUE)
    iqr[iqr < 1e-8] <- 1.0
    sig <- 1 / (1 + exp(-(sub - med) / (iqr / 1.35)))
    rmin <- apply(sig, 1, min, na.rm = TRUE); rmax <- apply(sig, 1, max, na.rm = TRUE)
    rng <- rmax - rmin; rng[rng < 1e-8] <- 1.0
    out[, idx] <- (sig - rmin) / rng
  }
  out
}

E_srs <- srs_norm_mat(E_raw[as.character(pr_keep$probe_id), , drop = FALSE], sc$donor_id)
sf_levels <- c("CA1", "CA2", "CA3", "CA4", "DG", "S")
donor_sf_mats <- lapply(donors, function(did) {
  m <- matrix(NA_real_, nrow = nrow(E_srs), ncol = length(sf_levels))
  for (j in seq_along(sf_levels)) {
    idx <- which(sc$donor_id == did & sc$structure_acronym == sf_levels[j])
    if (length(idx) > 0) m[, j] <- rowMeans(E_srs[, idx, drop = FALSE], na.rm = TRUE)
  }
  m
})
ds_sum <- numeric(nrow(E_srs)); ds_cnt <- integer(nrow(E_srs))
for (a in 1:(length(donors) - 1)) {
  for (b in (a + 1):length(donors)) {
    ma <- donor_sf_mats[[a]]; mb <- donor_sf_mats[[b]]
    shared <- which(colSums(!is.na(ma)) > 0 & colSums(!is.na(mb)) > 0)
    if (length(shared) >= 4) {
      xa <- t(apply(ma[, shared, drop = FALSE], 1, rank)); xb <- t(apply(mb[, shared, drop = FALSE], 1, rank))
      xa <- xa - rowMeans(xa); xb <- xb - rowMeans(xb)
      denom <- sqrt(rowSums(xa^2) * rowSums(xb^2))
      ds_sum <- ds_sum + ifelse(denom > 1e-12, rowSums(xa * xb) / denom, 0)
      ds_cnt <- ds_cnt + 1L
    }
  }
}
pr_keep[, `:=`(ds_score = fifelse(ds_cnt > 0, ds_sum / ds_cnt, 0),
               raw_var  = apply(E_raw[as.character(pr_keep$probe_id), , drop = FALSE], 1, var, na.rm = TRUE))]
setorder(pr_keep, gene_symbol, -ds_score, -raw_var)
pr_sel <- pr_keep[, .SD[1], by = gene_symbol]
G_z <- t(scale(t(E_srs[as.character(pr_sel$probe_id), , drop = FALSE])))
rownames(G_z) <- pr_sel$gene_symbol

# Left-Hemisphere-Only OLS (n = 130, 6 donors)
left_idx <- which(sc$is_left == 1)
sc_left  <- copy(sc[left_idx])
sc_left[, mni_y_z_left := as.numeric(scale(mni_y)), by = donor_id]
X_L <- model.matrix(~ mni_y_z_left + cyto_CA1Sub + factor(donor_id), data = sc_left)
B_L <- G_z[, left_idx, drop = FALSE] %*% t(solve(crossprod(X_L)) %*% t(X_L))
b_bi_aligned <- genes_bi[match(rownames(G_z), gene_symbol), beta_long_AntPos]
b_bi_cyto    <- genes_bi[match(rownames(G_z), gene_symbol), beta_cyto_CA1Sub]
r_left_long <- cor(B_L[, "mni_y_z_left"], b_bi_aligned, use = "complete.obs")
r_left_cyto <- cor(B_L[, "cyto_CA1Sub"],  b_bi_cyto,    use = "complete.obs")
cat(sprintf("\nWhole-Transcriptome Left-Hemisphere-Only (n=%d, 6 donors) vs Bilateral (n=%d):\n  Longitudinal beta r = %.4f | Cytoarchitectonic beta r = %.4f\n",
            length(left_idx), nrow(sc), r_left_long, r_left_cyto))

# ------------------------------------------------------------------------------
# PART 2: Module-Level Left-Only LMM + 3D MNI Spatial-Autocorrelation (corExp)
#         + Contiguous Within-Donor MNI-y Circular-Shift Permutation (5,000x)
# ------------------------------------------------------------------------------
MOD_NAMES <- mods_bi$module
N_SPERM <- 5000L

# Precompute donor-sorted indices along MNI y for contiguous circular-shift spatial null
donor_sorted_idx <- lapply(donors, function(did) {
  idx <- which(sc$donor_id == did)
  idx[order(sc$mni_y[idx])]
})

sens_rows <- list()
for (mn in MOD_NAMES) {
  # 1. Primary Bilateral LMM (baseline reference)
  f_bi <- suppressMessages(lmer(as.formula(paste0(mn, " ~ mni_y_z + cyto_CA1Sub + (1 | donor_f)")), data = sc))
  s_bi <- summary(f_bi)$coefficients

  # 2. Left-Hemisphere-Only LMM (n = 130, 6/6 donors)
  f_lo <- suppressMessages(lmer(as.formula(paste0(mn, " ~ mni_y_z_left + cyto_CA1Sub + (1 | donor_f)")), data = sc_left))
  s_lo <- summary(f_lo)$coefficients

  # 3. 3D MNI Exponential Spatial-Autocorrelation Mixed Model (nlme::corExp with nugget)
  f_sa <- tryCatch(
    nlme::lme(as.formula(paste0(mn, " ~ mni_y_z + cyto_CA1Sub")),
              random = ~ 1 | donor_f,
              correlation = nlme::corExp(form = ~ mx_j + my_j + mz_j | donor_f, nugget = TRUE),
              data = sc, method = "REML",
              control = nlme::lmeControl(maxIter = 200, msMaxIter = 200, opt = "optim")),
    error = function(e) NULL
  )
  if (!is.null(f_sa)) {
    s_sa <- summary(f_sa)$tTable
    b_sa_l <- s_sa["mni_y_z", "Value"];     p_sa_l <- s_sa["mni_y_z", "p-value"]
    b_sa_c <- s_sa["cyto_CA1Sub", "Value"]; p_sa_c <- s_sa["cyto_CA1Sub", "p-value"]
  } else {
    b_sa_l <- NA_real_; p_sa_l <- NA_real_; b_sa_c <- NA_real_; p_sa_c <- NA_real_
  }

  # 4. Within-Donor Contiguous Circular-Shift Spatial Null along sorted MNI y (5,000 perms)
  # Preserves local spatial autocorrelation of y-ordered module expression inside every donor!
  y_obs <- sc[[mn]]
  X_full <- model.matrix(~ mni_y_z + cyto_CA1Sub + donor_f, data = sc)
  P_m <- solve(crossprod(X_full)) %*% t(X_full)
  b_obs_l <- as.numeric((P_m %*% y_obs)[2])

  perm_b <- numeric(N_SPERM)
  for (it in seq_len(N_SPERM)) {
    y_sh <- y_obs
    for (idx_s in donor_sorted_idx) {
      k <- length(idx_s)
      if (k > 2) {
        sh <- sample.int(k, 1L)
        ord <- ((seq_len(k) + sh - 2L) %% k) + 1L
        if (runif(1) < 0.5) ord <- rev(ord)  # random polarity flip + circular shift preserves local SA!
        y_sh[idx_s] <- y_obs[idx_s[ord]]
      }
    }
    perm_b[it] <- as.numeric((P_m %*% y_sh)[2])
  }
  p_circ_l <- (sum(abs(perm_b) >= abs(b_obs_l)) + 1) / (N_SPERM + 1)

  sens_rows[[length(sens_rows) + 1L]] <- data.table(
    module = mn,
    bilat_beta_long = round(s_bi["mni_y_z", "Estimate"], 3),
    bilat_p_long = signif(s_bi["mni_y_z", "Pr(>|t|)"], 3),
    leftOnly_beta_long = round(s_lo["mni_y_z_left", "Estimate"], 3),
    leftOnly_p_long = signif(s_lo["mni_y_z_left", "Pr(>|t|)"], 3),
    corExp3D_beta_long = round(b_sa_l, 3),
    corExp3D_p_long = signif(p_sa_l, 3),
    circShift_SA_p_long = signif(p_circ_l, 3),
    bilat_beta_cyto = round(s_bi["cyto_CA1Sub", "Estimate"], 3),
    bilat_p_cyto = signif(s_bi["cyto_CA1Sub", "Pr(>|t|)"], 3),
    leftOnly_beta_cyto = round(s_lo["cyto_CA1Sub", "Estimate"], 3),
    leftOnly_p_cyto = signif(s_lo["cyto_CA1Sub", "Pr(>|t|)"], 3),
    corExp3D_beta_cyto = round(b_sa_c, 3),
    corExp3D_p_cyto = signif(p_sa_c, 3),
    whole_tx_left_vs_bi_r_long = round(r_left_long, 4),
    whole_tx_left_vs_bi_r_cyto = round(r_left_cyto, 4)
  )
}
sens_df <- rbindlist(sens_rows)
fwrite(sens_df, file.path(RES_DIR, "step13_ahba_lefthemi_and_spatial_autocorr_sensitivity.csv"))

cat("\n=== AHBA LEFT-HEMISPHERE-ONLY & 3D MNI SPATIAL-AUTOCORRELATION SENSITIVITIES ===\n")
print(sens_df[, .(module, bilat_beta_long, leftOnly_beta_long, leftOnly_p_long, corExp3D_beta_long, corExp3D_p_long, circShift_SA_p_long, corExp3D_beta_cyto, corExp3D_p_cyto)])
