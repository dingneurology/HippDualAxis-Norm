#!/usr/bin/env Rscript
# ==============================================================================
# Build Official 2026 Wiley Advanced Science Submission Manuscript (.docx)
#   - Standard A4 (210 x 297 mm), 1.0 in (2.54 cm) margins on all sides
#   - Uniform Times New Roman, pure black (#000000) academic typography
#   - Title Page (RESEARCH ARTICLE, 16 pt Title, Authors, Affiliations, E-mail,
#     12 pt double-spaced Abstract & Keywords) -> Page break before 1. Introduction
#   - Main Text (1. Introduction - 5. Experimental Section): 12 pt, DOUBLE-SPACED (2.0),
#     clean paragraph spacing (0 pt before, 6 pt after), H1 14 pt Bold, H2 12 pt Bold Italic
#   - Back Matter & 2026 Adv. Sci. References: 11 pt, 1.5 line spacing, 0.35 in hanging indent
#   - Tables 1-2: Classic academic three-line tables (pure black rules, zero colored fills)
#   - Figures 1-7: High-resolution 300 dpi figures EMBEDDED with captions (1 figure+caption/page)
#   - Final Page: Table of Contents (ToC) Entry (exact 55 x 50 mm graphic + ToC text)
#   - Continuous line numbering injected into portrait sections via OOXML post-step
# ==============================================================================

lib_user <- path.expand("~/Library/R/4.6/library")
if (dir.exists(lib_user)) .libPaths(c(lib_user, .libPaths()))

suppressPackageStartupMessages({
  library(officer)
  library(flextable)
  library(openxlsx)
  library(data.table)
})

BASE_DIR <- "/Users/ding/Desktop/海马亚区/analysis"
SUB_DIR  <- file.path(BASE_DIR, "submission_AdvSci")
FIG_DIR  <- file.path(BASE_DIR, "figures")
MD_PATH  <- file.path(SUB_DIR, "Manuscript_AdvancedScience.md")
TOC_MD   <- file.path(SUB_DIR, "ToC_Entry_AdvancedScience.md")
TOC_PNG  <- file.path(SUB_DIR, "ToC_Graphic_55x50mm.png")
DOCX_OUT <- file.path(SUB_DIR, "Manuscript_AdvancedScience.docx")

lines <- readLines(MD_PATH, encoding = "UTF-8", warn = FALSE)

# Extract ToC text from ToC_Entry_AdvancedScience.md
toc_raw <- paste(readLines(TOC_MD, encoding = "UTF-8", warn = FALSE), collapse = "\n")
toc_text <- sub(".*## ToC Text[^\n]*\n+([^\n]+)\n+.*", "\\1", toc_raw)

# Map Figure 1..7 PNG files & exact aspect ratios (width/height)
fig_files <- c(
  "1" = file.path(FIG_DIR, "Fig1_Aim1_StudyAge_and_HHR_CrossModality.png"),
  "2" = file.path(FIG_DIR, "Fig2_Aim1_Normative_Trajectories_Calibration.png"),
  "3" = file.path(FIG_DIR, "Fig3_Aim2_AA_Staging_DualTau_Cocor.png"),
  "4" = file.path(FIG_DIR, "Fig4_Aim3_VarianceDecomp_Vascular_Mismatch.png"),
  "5" = file.path(FIG_DIR, "Fig5_Aim3_Longitudinal_Intercept_Slope_LMM.png"),
  "6" = file.path(FIG_DIR, "Fig6_Aim4_Prognosis_LOCO_3Cohort.png"),
  "7" = file.path(FIG_DIR, "Fig7_Step13_AHBA_Spatial_Transcriptomics.png")
)
fig_ratios <- c("1" = 1.3659, "2" = 1.5000, "3" = 1.4681, "4" = 1.5106, "5" = 1.5217, "6" = 1.4314, "7" = 1.4583)

sup_map <- c(
  "\u00b9"="1", "\u00b2"="2", "\u00b3"="3", "\u2070"="0", "\u2074"="4",
  "\u2075"="5", "\u2076"="6", "\u2077"="7", "\u2078"="8", "\u2079"="9",
  "\u207b"="-", "\u207a"="+", "\u2020"="†", "\u2021"="‡", "\u00a7"="§", "\u00b6"="¶", "\u2217"="*"
)

parse_inline_to_fpar <- function(text, base_fp, align = "justify", line_sp = 2.0,
                                 pad_top = 0, pad_bot = 6, keep_next = FALSE,
                                 pad_left = 0, first_indent = 0) {
  text <- gsub("`\\*\\*\\*q", "«STAR3»q", text)
  text <- gsub("`\\*\\*q", "«STAR2»q", text)
  text <- gsub("`\\*q", "«STAR1»q", text)
  text <- gsub("`([^`]+)`", "\\1", text)
  text <- gsub("\\*\\*\\*q(?=[[:space:]]*<)", "«STAR3»q", text, perl = TRUE)
  text <- gsub("\\*\\*q(?=[[:space:]]*<)", "«STAR2»q", text, perl = TRUE)
  text <- gsub("\\*q(?=[[:space:]]*<)", "«STAR1»q", text, perl = TRUE)

  pattern <- "(\\*\\*[^*]+\\*\\*|\\*[^*]+\\*|\\^\\[[^\\]]+\\]\\^|<sub>[^<]+</sub>|[¹²³⁰⁴⁵⁶⁷⁸⁹⁻⁺†‡§¶∗]+(?:[–,⁻-][¹²³⁰⁴⁵⁶⁷⁸⁹†‡§¶∗]+)*)"
  m <- gregexpr(pattern, text, perl = TRUE)
  matches <- regmatches(text, m)[[1]]
  splits  <- regmatches(text, m, invert = TRUE)[[1]]

  restore_stars <- function(s) {
    s <- gsub("`", "", s, fixed = TRUE)
    s <- gsub("«STAR3»", "***", s, fixed = TRUE)
    s <- gsub("«STAR2»", "**", s, fixed = TRUE)
    s <- gsub("«STAR1»", "*", s, fixed = TRUE)
    s
  }

  chunks <- list()
  add_chunk <- function(txt, fp) {
    txt <- restore_stars(txt)
    if (nzchar(txt)) chunks[[length(chunks) + 1L]] <<- ftext(txt, prop = fp)
  }

  fp_bold <- update(base_fp, bold = TRUE)
  fp_ital <- update(base_fp, italic = TRUE)
  fp_sup  <- update(base_fp, vertical.align = "superscript")
  fp_sub  <- update(base_fp, vertical.align = "subscript")

  for (i in seq_along(splits)) {
    add_chunk(splits[i], base_fp)
    if (i <= length(matches)) {
      tok <- matches[i]
      if (startsWith(tok, "**") && endsWith(tok, "**")) {
        add_chunk(substr(tok, 3, nchar(tok) - 2), fp_bold)
      } else if (startsWith(tok, "*") && endsWith(tok, "*")) {
        add_chunk(substr(tok, 2, nchar(tok) - 1), fp_ital)
      } else if (startsWith(tok, "^[") && endsWith(tok, "]^")) {
        inner <- substr(tok, 2, nchar(tok) - 1)
        add_chunk(inner, fp_sup)
      } else if (startsWith(tok, "<sub>") && endsWith(tok, "</sub>")) {
        inner <- substr(tok, 6, nchar(tok) - 6)
        add_chunk(inner, fp_sub)
      } else {
        chars <- strsplit(tok, "")[[1]]
        ascii_sup <- paste0(vapply(chars, function(ch) {
          if (ch %in% names(sup_map)) sup_map[[ch]] else ch
        }, character(1)), collapse = "")
        add_chunk(ascii_sup, fp_sup)
      }
    }
  }
  if (length(chunks) == 0L) chunks <- list(ftext("", prop = base_fp))
  p_style <- fp_par(
    text.align = align,
    line_spacing = line_sp,
    padding.top = pad_top,
    padding.bottom = pad_bot,
    padding.left = pad_left,
    keep_with_next = keep_next
  )
  do.call(fpar, c(chunks, list(fp_p = p_style)))
}

# Pure Black Academic Wiley Advanced Science Typography (Times New Roman)
fp_kicker <- fp_text(font.family = "Times New Roman", font.size = 10.5, bold = TRUE, color = "#000000")
fp_title  <- fp_text(font.family = "Times New Roman", font.size = 16.0, bold = TRUE, color = "#000000")
fp_h1     <- fp_text(font.family = "Times New Roman", font.size = 14.0, bold = TRUE, color = "#000000")
fp_h2     <- fp_text(font.family = "Times New Roman", font.size = 12.0, bold = TRUE, italic = TRUE, color = "#000000")
fp_body   <- fp_text(font.family = "Times New Roman", font.size = 12.0, color = "#000000")
fp_author <- fp_text(font.family = "Times New Roman", font.size = 11.5, bold = TRUE, color = "#000000")
fp_affil  <- fp_text(font.family = "Times New Roman", font.size = 9.8, color = "#000000")
fp_consort<- fp_text(font.family = "Times New Roman", font.size = 8.8, color = "#000000")
fp_back   <- fp_text(font.family = "Times New Roman", font.size = 11.0, color = "#000000")
fp_ref    <- fp_text(font.family = "Times New Roman", font.size = 10.5, color = "#000000")
fp_cap    <- fp_text(font.family = "Times New Roman", font.size = 10.0, color = "#000000")
fp_note   <- fp_text(font.family = "Times New Roman", font.size = 9.0, italic = FALSE, color = "#000000")

hdr_fp <- fp_text(font.family = "Times New Roman", font.size = 9.5, italic = TRUE, color = "#333333")
ftr_fp <- fp_text(font.family = "Times New Roman", font.size = 10.0, color = "#000000")

# A4 Portrait (8.27 x 11.69 in), exact 1.0 in (2.54 cm) margins
ps_portrait <- prop_section(
  page_size = page_size(orient = "portrait", width = 8.27, height = 11.69),
  page_margins = page_mar(top = 1.0, bottom = 1.0, left = 1.0, right = 1.0, header = 0.5, footer = 0.5),
  header_default = block_list(fpar(ftext("Amyloid-negative dual-axis hippocampal normative modeling", prop = hdr_fp),
                                   fp_p = fp_par(text.align = "right"))),
  header_first = block_list(fpar(ftext("", prop = hdr_fp))),
  footer_default = block_list(fpar(run_word_field("PAGE"), fp_p = fp_par(text.align = "center"))),
  footer_first   = block_list(fpar(run_word_field("PAGE"), fp_p = fp_par(text.align = "center")))
)

# A4 Landscape for wide Table 2 (11.69 x 8.27 in), clean margins
ps_landscape <- prop_section(
  page_size = page_size(orient = "landscape", width = 11.69, height = 8.27),
  page_margins = page_mar(top = 0.65, bottom = 0.65, left = 0.75, right = 0.75, header = 0.35, footer = 0.35),
  header_default = block_list(fpar(ftext("Amyloid-negative dual-axis hippocampal normative modeling", prop = hdr_fp),
                                   fp_p = fp_par(text.align = "right"))),
  footer_default = block_list(fpar(run_word_field("PAGE"), fp_p = fp_par(text.align = "center")))
)

# Classic Academic Three-Line Table (三线表 — pure black borders, zero colored fills!)
build_three_line_table <- function(md_table_lines, font_sz = 9.0, col_widths = NULL, left_cols = 1L, pad_v = 3.0) {
  rows <- lapply(md_table_lines, function(ln) {
    ln <- trimws(gsub("^\\||\\|$", "", trimws(ln)))
    trimws(strsplit(ln, "\\|")[[1]])
  })
  hdr <- gsub("\\*\\*|\\*|`|\\\\", "", rows[[1]])
  data_rows <- rows[-(1:2)]
  mat <- do.call(rbind, lapply(data_rows, function(r) {
    r <- gsub("\\*\\*|\\*|`|\\\\", "", r)
    if (length(r) < length(hdr)) r <- c(r, rep("", length(hdr) - length(r)))
    r[seq_len(length(hdr))]
  }))
  df <- as.data.frame(mat, stringsAsFactors = FALSE)
  colnames(df) <- hdr

  ft <- flextable(df)
  apoe_idx <- which(grepl("^APOE ", df[[1]]))
  if (length(apoe_idx) == 1L) {
    ft <- compose(ft, i = apoe_idx, j = 1L, value = as_paragraph(as_i("APOE"), " \u03b54 carrier, ", as_i("n"), " (%)"))
  }
  dc_col <- which(grepl("<sub>corr</sub>", hdr, fixed = TRUE))
  if (length(dc_col) == 1L) {
    ft <- compose(ft, part = "header", i = 1L, j = dc_col,
                  value = as_paragraph("\u0394C", as_sub("corr"), " vs Step 2 (95% CI)"))
  }
  ft <- font(ft, fontname = "Times New Roman", part = "all")
  ft <- fontsize(ft, size = font_sz, part = "body")
  ft <- fontsize(ft, size = font_sz + 0.3, part = "header")
  ft <- bold(ft, part = "header")
  ft <- color(ft, color = "#000000", part = "all")
  ft <- bg(ft, bg = "transparent", part = "all")
  ft <- align(ft, j = left_cols, align = "left", part = "all")
  right_cols <- setdiff(seq_len(ncol(df)), left_cols)
  if (length(right_cols) > 0) ft <- align(ft, j = right_cols, align = "right", part = "all")
  ft <- border_remove(ft)
  # Classic academic three-line table: 1.5 pt top, 0.75 pt mid (header bottom), 1.5 pt bottom
  ft <- hline_top(ft, border = fp_border(color = "#000000", width = 1.5), part = "header")
  ft <- hline_bottom(ft, border = fp_border(color = "#000000", width = 0.75), part = "header")
  ft <- hline_bottom(ft, border = fp_border(color = "#000000", width = 1.5), part = "body")
  ft <- padding(ft, padding.top = pad_v, padding.bottom = pad_v, padding.left = 3.5, padding.right = 3.5, part = "all")
  ft <- line_spacing(ft, space = 1.0, part = "all")
  if (pad_v <= 1.2) {
    ft <- height_all(ft, height = 0.21, part = "body")
    ft <- hrule(ft, rule = "exact", part = "body")
  }
  ft <- valign(ft, valign = "center", part = "all")
  ft <- set_table_properties(ft, layout = "fixed", width = 1.0)
  if (!is.null(col_widths) && length(col_widths) == ncol(df)) {
    ft <- width(ft, width = col_widths)
  } else {
    ft <- autofit(ft)
  }
  ft <- paginate(ft, init = TRUE, hdr_ftr = TRUE)
  ft
}

# Pre-parse Figure Legends so we can emit:
#   Front Matter -> Main Text (1-5) -> Back Matter -> References -> Tables (1-2) -> Embedded Figures (1-7) -> ToC Page
doc <- read_docx()
doc <- body_set_default_section(doc, ps_portrait)

# Add RESEARCH ARTICLE kicker at top of Page 1
doc <- body_add_fpar(doc, fpar(ftext("RESEARCH ARTICLE", prop = fp_kicker),
                               fp_p = fp_par(text.align = "left", padding.top = 0, padding.bottom = 6, keep_with_next = TRUE)))

cur_sec <- "FRONT"
fig_legends <- list()
table_blocks <- list()
title_text <- ""

i <- 1L; n_lines <- length(lines)
while (i <= n_lines) {
  trim_ln <- trimws(lines[i])
  if (trim_ln == "" || trim_ln == "---") { i <- i + 1L; next }

  # Collect Figure Legends & Tables for structured Wiley end-of-manuscript placement
  if (startsWith(trim_ln, "## Figure Legends")) {
    cur_sec <- "LEGENDS"; i <- i + 1L; next
  }
  if (startsWith(trim_ln, "## Tables")) {
    cur_sec <- "TABLES"; i <- i + 1L; next
  }
  if (cur_sec == "LEGENDS") {
    fig_legends[[length(fig_legends) + 1L]] <- trim_ln
    i <- i + 1L; next
  }
  if (cur_sec == "TABLES") {
    table_blocks[[length(table_blocks) + 1L]] <- trim_ln
    i <- i + 1L; next
  }

  # Title (# ...)
  if (startsWith(trim_ln, "# ")) {
    title_text <- sub("^#\\s+", "", trim_ln)
    p <- fpar(ftext(title_text, prop = fp_title),
              fp_p = fp_par(text.align = "left", line_spacing = 1.18, padding.top = 0, padding.bottom = 8, keep_with_next = TRUE))
    doc <- body_add_fpar(doc, p); i <- i + 1L; next
  }

  # H1 (## ...)
  if (startsWith(trim_ln, "## ")) {
    h_txt <- sub("^##\\s+", "", trim_ln)
    # Page break before Abstract (separates Title Page with consortium footnotes), 1. Introduction, and References
    if (h_txt %in% c("Abstract", "1. Introduction", "References")) {
      doc <- body_add_break(doc, pos = "after")
    }
    if (h_txt == "Abstract") {
      cur_sec <- "ABSTRACT"
      p <- fpar(ftext(h_txt, prop = fp_h1),
                fp_p = fp_par(text.align = "left", padding.top = 0, padding.bottom = 6, keep_with_next = TRUE))
    } else if (grepl("^[1-5]\\.", h_txt)) {
      cur_sec <- "MAIN"
      p <- fpar(ftext(h_txt, prop = fp_h1),
                fp_p = fp_par(text.align = "left", padding.top = 18, padding.bottom = 6, keep_with_next = TRUE))
    } else if (h_txt == "References") {
      cur_sec <- "REFS"
      p <- fpar(ftext(h_txt, prop = fp_h1),
                fp_p = fp_par(text.align = "left", padding.top = 0, padding.bottom = 8, keep_with_next = TRUE))
    } else {
      cur_sec <- "BACK"
      p <- fpar(ftext(h_txt, prop = fp_h1),
                fp_p = fp_par(text.align = "left", padding.top = 14, padding.bottom = 4, keep_with_next = TRUE))
    }
    doc <- body_add_fpar(doc, p); i <- i + 1L; next
  }

  # H2 (### ...)
  if (startsWith(trim_ln, "### ")) {
    h_txt <- sub("^###\\s+", "", trim_ln)
    p <- fpar(ftext(h_txt, prop = fp_h2),
              fp_p = fp_par(text.align = "left", padding.top = 12, padding.bottom = 4, keep_with_next = TRUE))
    doc <- body_add_fpar(doc, p); i <- i + 1L; next
  }

  # Body / Front / Back / Refs paragraphs
  if (cur_sec == "FRONT") {
    if (startsWith(trim_ln, "Wencai Ding")) {
      p <- parse_inline_to_fpar(trim_ln, fp_author, align = "left", line_sp = 1.20, pad_bot = 5)
    } else if (grepl("^[‡§¶]", trim_ln)) {
      p <- parse_inline_to_fpar(trim_ln, fp_consort, align = "left", line_sp = 1.13, pad_bot = 2.0)
    } else {
      p <- parse_inline_to_fpar(trim_ln, fp_affil, align = "left", line_sp = 1.18, pad_bot = 1.5)
    }
  } else if (cur_sec == "ABSTRACT") {
    if (startsWith(trim_ln, "**Keywords:**")) {
      p <- parse_inline_to_fpar(trim_ln, fp_body, align = "left", line_sp = 1.5, pad_top = 8, pad_bot = 4)
    } else {
      p <- parse_inline_to_fpar(trim_ln, fp_body, align = "justify", line_sp = 2.0, pad_bot = 6)
    }
  } else if (cur_sec == "MAIN") {
    p <- parse_inline_to_fpar(trim_ln, fp_body, align = "justify", line_sp = 2.0, pad_bot = 6)
  } else if (cur_sec == "BACK") {
    back_align <- if (grepl("https?://", trim_ln)) "left" else "justify"
    p <- parse_inline_to_fpar(trim_ln, fp_back, align = back_align, line_sp = 1.5, pad_bot = 5)
  } else if (cur_sec == "REFS") {
    p <- parse_inline_to_fpar(trim_ln, fp_ref, align = "left", line_sp = 1.4, pad_bot = 4)
  } else {
    p <- parse_inline_to_fpar(trim_ln, fp_body, align = "justify", line_sp = 2.0, pad_bot = 6)
  }
  doc <- body_add_fpar(doc, p)
  i <- i + 1L
}

# ==============================================================================
# TABLES SECTION (Table 1 Portrait -> Table 2 Landscape -> Back to Portrait)
# ==============================================================================
doc <- body_add_break(doc, pos = "after")
doc <- body_add_fpar(doc, fpar(ftext("Tables", prop = fp_h1),
                               fp_p = fp_par(text.align = "left", padding.top = 0, padding.bottom = 8, keep_with_next = TRUE)))

j <- 1L; nt <- length(table_blocks)
in_landscape <- FALSE
while (j <= nt) {
  ln <- table_blocks[[j]]
  if (startsWith(ln, "### ")) {
    h_txt <- sub("^###\\s+", "", ln)
    h_txt <- sub(" \\| ", ". ", h_txt)
    if (startsWith(h_txt, "Table 2")) {
      # End portrait section before Table 2 so Table 2 sits on Landscape page
      doc <- body_end_block_section(doc, block_section(ps_portrait))
      in_landscape <- TRUE
      p <- fpar(ftext(h_txt, prop = fp_text(font.family = "Times New Roman", font.size = 11.0, bold = TRUE, color = "#000000")),
                fp_p = fp_par(text.align = "left", padding.top = 0, padding.bottom = 4, keep_with_next = TRUE))
    } else {
      p <- fpar(ftext(h_txt, prop = fp_text(font.family = "Times New Roman", font.size = 11.0, bold = TRUE, color = "#000000")),
                fp_p = fp_par(text.align = "left", padding.top = 4, padding.bottom = 4, keep_with_next = TRUE))
    }
    doc <- body_add_fpar(doc, p); j <- j + 1L; next
  }
  if (startsWith(ln, "|")) {
    tbl_lines <- character(0)
    while (j <= nt && startsWith(table_blocks[[j]], "|")) {
      tbl_lines <- c(tbl_lines, table_blocks[[j]]); j <- j + 1L
    }
    n_cols <- length(strsplit(trimws(gsub("^\\||\\|$", "", trimws(tbl_lines[1]))), "\\|")[[1]])
    if (n_cols == 5L) {
      # Portrait A4 usable width = 8.27 - 2.0 = 6.27 in (Table 1: 3 Cohorts + All)
      ft <- build_three_line_table(tbl_lines, font_sz = 8.9, col_widths = c(2.67, 0.88, 0.88, 0.88, 0.96), left_cols = 1L, pad_v = 3.2)
    } else if (n_cols == 9L) {
      # Landscape A4 usable width = 11.69 - 1.50 = 10.19 in (Table 2: 3-Cohort LOCO + Optimism)
      ft <- build_three_line_table(tbl_lines, font_sz = 7.6, col_widths = c(1.60, 1.75, 1.38, 0.84, 0.78, 1.48, 0.82, 0.77, 0.77), left_cols = c(1L, 2L), pad_v = 1.0)
    } else {
      ft <- build_three_line_table(tbl_lines, font_sz = 8.5, left_cols = 1L)
    }
    doc <- body_add_flextable(doc, ft); next
  }
  if (startsWith(ln, "**Note:") || startsWith(ln, "*Note:")) {
    fp_n <- if (in_landscape) update(fp_note, font.size = 8.2) else fp_note
    p <- parse_inline_to_fpar(ln, fp_n, align = "left", line_sp = 1.15, pad_top = 4, pad_bot = 4)
    doc <- body_add_fpar(doc, p)
  }
  j <- j + 1L
}

# Switch back from Landscape (Table 2) to Portrait for Embedded Figures 1-7 & ToC Page!
if (in_landscape) {
  doc <- body_end_block_section(doc, block_section(ps_landscape))
}

# ==============================================================================
# EMBEDDED FIGURES SECTION (Figures 1-7: 1 High-Res Figure + Full Caption / Page)
# ==============================================================================
doc <- body_add_fpar(doc, fpar(ftext("Figures", prop = fp_h1),
                               fp_p = fp_par(text.align = "left", padding.top = 0, padding.bottom = 6, keep_with_next = TRUE)))

for (idx in seq_along(fig_legends)) {
  if (idx > 1L) doc <- body_add_break(doc, pos = "after")
  fnum <- as.character(idx)
  img_w <- 6.20
  img_h <- img_w / fig_ratios[[fnum]]
  # Keep image height comfortably <= 4.35 in so even long captions fit cleanly on the exact same page!
  if (img_h > 4.35) {
    img_h <- 4.35
    img_w <- img_h * fig_ratios[[fnum]]
  }
  doc <- body_add_fpar(doc, fpar(external_img(src = fig_files[[fnum]], width = img_w, height = img_h),
                                 fp_p = fp_par(text.align = "center", padding.top = 2, padding.bottom = 8, keep_with_next = TRUE)))
  p_leg <- parse_inline_to_fpar(fig_legends[[idx]], fp_cap, align = "justify", line_sp = 1.32, pad_top = 2, pad_bot = 4)
  doc <- body_add_fpar(doc, p_leg)
}

# ==============================================================================
# FINAL PAGE: OFFICIAL WILEY TABLE OF CONTENTS (ToC) ENTRY PAGE
# ==============================================================================
doc <- body_add_break(doc, pos = "after")
doc <- body_add_fpar(doc, fpar(ftext("Table of Contents", prop = fp_h1),
                               fp_p = fp_par(text.align = "left", padding.top = 0, padding.bottom = 12, keep_with_next = TRUE)))
doc <- body_add_fpar(doc, parse_inline_to_fpar(
  "Wencai Ding, Li Chen, Jiale Zhang, Yuhao Guo∗, Jun Zha∗, Tonghua Zhang∗, for the Alzheimer’s Disease Neuroimaging Initiative, Mayo Clinic Study of Aging, and The Health and Aging Brain Study (HABS-HD) Study Team",
  fp_author, align = "left", line_sp = 1.30, pad_bot = 6, keep_next = TRUE
))
doc <- body_add_fpar(doc, fpar(ftext(title_text, prop = fp_text(font.family = "Times New Roman", font.size = 12.0, bold = TRUE, color = "#000000")),
                               fp_p = fp_par(text.align = "left", line_spacing = 1.35, padding.bottom = 10, keep_with_next = TRUE)))
doc <- body_add_fpar(doc, parse_inline_to_fpar(toc_text, fp_body, align = "justify", line_sp = 1.5, pad_bot = 14, keep_next = TRUE))

# Embed ToC Graphic at EXACT Wiley 55 mm x 50 mm (2.1654 in x 1.9685 in)
toc_w_in <- 55.0 / 25.4
toc_h_in <- 50.0 / 25.4
doc <- body_add_fpar(doc, fpar(external_img(src = TOC_PNG, width = toc_w_in, height = toc_h_in),
                               fp_p = fp_par(text.align = "center", padding.top = 6, padding.bottom = 6, keep_with_next = TRUE)))
doc <- body_add_fpar(doc, fpar(ftext("ToC Graphic (exact print size: 55 mm × 50 mm, 600 dpi).", prop = update(fp_note, italic = TRUE)),
                               fp_p = fp_par(text.align = "center", padding.top = 2, padding.bottom = 0)))

doc <- body_set_default_section(doc, ps_portrait)
print(doc, target = DOCX_OUT)
cat("ADVSCI_2026_DOCX_WRITTEN:", DOCX_OUT, "size:", file.info(DOCX_OUT)$size, "bytes\n")
