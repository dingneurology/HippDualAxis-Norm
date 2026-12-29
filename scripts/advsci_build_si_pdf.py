#!/usr/bin/env python3
"""
Build 13-page Publication-Grade Supporting_Information_AdvSci.pdf for Wiley Advanced Science
(100% Three-Cohort Architecture: ADNI + MCSA + HABS-HD; N = 8,497; 13,353 scans):
  Page S1  (Portrait):  Cover (6 authors, 4 affiliations, 3 consortia), TOC & Guide to Tables S1-S18
  Page S2  (Landscape): Figure S1 (STROBE 3-cohort flow — 1st cited in Sec 2.1)
  Page S3  (Landscape): Figure S2 (3D Glass-Brain, bilateral dual-axis surface anatomy & 0.333 mm HBT slices — 2.1, 5.2)
  Page S4  (Landscape): Figure S3 (4-rung benchmarking, serial pathway mediation, 3-cohort left-right comparisons — 2.2)
  Page S5  (Landscape): Figure S4 (SCC x A/T, residual post-PET, tri-ethnic equity, 3-blood panel — 2.4)
  Page S6  (Landscape): Figure S5 (E2E zero-shot transport, 3-cohort trial enrichment, tri-ethnic drivers & 3-cohort longitudinal regional slope contrasts — 2.5, 2.6)
  Page S7  (Landscape): Figure S6 (3-cohort TRIPOD calibration, Scaled Brier IPA, IPCW, Schoenfeld proportional hazards — 2.6)
  Page S8  (Landscape): Figure S7 (3-cohort CN & pooled pure Aβ-PET- CN presubiculum head Kaplan-Meier survival curves — 2.6, 2.7)
  Page S9  (Portrait):  Note S1 (Part A: FreeSurfer v8.2.0 GAMLSS equations [11 scanner_group strata] & Table SN1.1)
  Page S10 (Portrait):  Note S1 (Part B: Table SN1.2 Production 3-Cohort Dual-Axis Ridge weights & Table SN1.3 Three-Cohort Source-Variable Mappings)
  Page S11 (Portrait):  Note S2 (HippDualAxis-Norm v1.0.0 quick-start, 3-cohort verification & verified demo report)
  Page S12 (Portrait):  Note S3 (SAGER sex-stratified 9-track & APOE e4-stratified 7-track tables — 16 tracks)
  Page S13 (Portrait):  Note S4 (Joint presubiculum + whole-hippocampus Cox, formal 3-cohort longitudinal slope contrasts, & 3-cohort LOCO Harrell bootstrap optimism)
"""

import csv
import json
import pathlib
import pymupdf

BASE_DIR = pathlib.Path("/Users/ding/Desktop/海马亚区/analysis")
SUB_DIR = BASE_DIR / "submission_AdvSci"
FIG_DIR = BASE_DIR / "figures"
R3_DIR = BASE_DIR / "results_3cohort"
KIT_DIR = BASE_DIR / "HippDualAxis_Norm_Toolkit"
OUT_PDF = SUB_DIR / "Supporting_Information_AdvSci.pdf"

FONT_DIR = "/System/Library/Fonts/Supplemental"
ARCHIVE = pymupdf.Archive(FONT_DIR)

BASE_CSS = """
@font-face { font-family: 'Ar'; src: url('Arial.ttf'); font-weight: normal; font-style: normal; }
@font-face { font-family: 'Ar'; src: url('Arial Bold.ttf'); font-weight: bold; font-style: normal; }
@font-face { font-family: 'Ar'; src: url('Arial Italic.ttf'); font-weight: normal; font-style: italic; }
@font-face { font-family: 'Ar'; src: url('Arial Bold Italic.ttf'); font-weight: bold; font-style: italic; }
@font-face { font-family: 'Mo'; src: url('Courier New.ttf'); font-weight: normal; font-style: normal; }
* { box-sizing: border-box; }
body { font-family: 'Ar', sans-serif; color: #1E293B; margin: 0; padding: 0; line-height: 1.30; }
h1 { font-size: 13.8pt; color: #0F172A; margin: 0 0 4pt 0; line-height: 1.20; }
h2 { font-size: 10.2pt; color: #1E3A5F; margin: 6pt 0 3pt 0; border-bottom: 1pt solid #CBD5E1; padding-bottom: 2pt; }
h3 { font-size: 9.0pt; color: #1E3A5F; margin: 5pt 0 2.5pt 0; }
p  { font-size: 8.4pt; margin: 0 0 4pt 0; text-align: justify; }
.kicker { font-size: 8.2pt; font-weight: bold; color: #1E3A5F; letter-spacing: 0.8pt; margin-bottom: 3pt; text-transform: uppercase; }
.sub { font-size: 7.2pt; color: #475569; margin: 0 0 4pt 0; text-align: left; line-height: 1.22; }
table { width: 100%; border-collapse: collapse; margin: 2pt 0 5pt 0; font-size: 7.2pt; }
th { background: #1E3A5F; color: #FFFFFF; font-weight: bold; text-align: left; padding: 2.4pt 3.5pt; border-bottom: 1pt solid #0F172A; }
td { padding: 1.8pt 3.5pt; border-bottom: 0.4pt solid #E2E8F0; vertical-align: top; }
tr.alt td { background: #F8FAFC; }
td.num, th.num { text-align: right; white-space: nowrap; }
td.cen, th.cen { text-align: center; white-space: nowrap; }
.codebox { background: #F1F5F9; border: 0.7pt solid #CBD5E1; border-left: 3pt solid #1E3A5F; padding: 6pt 8pt; font-family: 'Mo', monospace; font-size: 7.6pt; line-height: 1.35; margin: 4pt 0 6pt 0; white-space: pre-wrap; color: #0F172A; }
.eqbox { background: #F8FAFC; border: 0.6pt solid #CBD5E1; border-left: 3pt solid #0D9488; padding: 5pt 8pt; font-size: 7.9pt; line-height: 1.35; margin: 4pt 0 6pt 0; color: #0F172A; }
.note { font-size: 7.5pt; color: #475569; font-style: italic; margin-top: 2pt; text-align: left; }
.legend { font-size: 8.0pt; line-height: 1.26; color: #1E293B; text-align: justify; margin: 0; }
"""


def sanitize_ascii_hyphens(s: str) -> str:
    return (
        s.replace("\u2011", "-")
        .replace("\u2012", "-")
        .replace("\u2013", "-")
        .replace("\u2014", "-")
        .replace("\u2212", "-")
    )


def add_chrome(page: pymupdf.Page, page_num: int, total_pages: int, is_cover: bool = False):
    w, h = page.rect.width, page.rect.height
    page.insert_font(fontname="ArR", fontfile=f"{FONT_DIR}/Arial.ttf")
    page.insert_font(fontname="ArI", fontfile=f"{FONT_DIR}/Arial Italic.ttf")
    if is_cover:
        page.draw_rect(pymupdf.Rect(0, 0, w, 10), color=None, fill=(0.118, 0.227, 0.373))
    else:
        margin_x = 42 if w > h else 46
        hdr_y = 22
        page.insert_text(
            pymupdf.Point(margin_x, hdr_y),
            "Supporting Information | Advanced Science | Amyloid-negative dual-axis hippocampal normative modeling",
            fontname="ArI",
            fontsize=7.6,
            color=(0.39, 0.45, 0.55),
        )
        page.draw_line(
            pymupdf.Point(margin_x, hdr_y + 4),
            pymupdf.Point(w - margin_x, hdr_y + 4),
            color=(0.80, 0.84, 0.88),
            width=0.6,
        )
    ftr_txt = f"S{page_num} / S{total_pages}"
    tw = pymupdf.get_text_length(ftr_txt, fontname="helv", fontsize=8.0)
    page.insert_text(
        pymupdf.Point((w - tw) / 2.0, h - 20),
        ftr_txt,
        fontname="ArR",
        fontsize=8.0,
        color=(0.35, 0.42, 0.50),
    )


def put_html(page: pymupdf.Page, rect: pymupdf.Rect, html_body: str, label: str):
    html_clean = sanitize_ascii_hyphens(html_body)
    spare, scale = page.insert_htmlbox(rect, html_clean, css=BASE_CSS, archive=ARCHIVE)
    status = "OK" if (spare >= 0 and scale >= 0.999) else "OVERFLOW"
    print(f"  [{status}] {label}: spare={spare:.1f}pt scale={scale:.3f}")
    if spare < 0 or scale < 0.999:
        raise RuntimeError(f"Overflow/shrinking in {label}: spare={spare:.1f}, scale={scale:.3f}")


def embed_vector_pdf(dst_page: pymupdf.Page, src_path: pathlib.Path, box: pymupdf.Rect):
    src = pymupdf.open(str(src_path))
    sr = src[0].rect
    aspect = sr.width / sr.height
    bw, bh = box.width, box.height
    if bw / bh > aspect:
        fh = bh
        fw = fh * aspect
    else:
        fw = bw
        fh = fw / aspect
    x0 = box.x0 + (bw - fw) / 2.0
    y0 = box.y0 + (bh - fh) / 2.0
    target = pymupdf.Rect(x0, y0, x0 + fw, y0 + fh)
    dst_page.show_pdf_page(target, src, 0)
    dst_page.draw_rect(target, color=(0.85, 0.88, 0.92), width=0.5)
    src.close()
    return target


def fmt_p(val_str: str) -> str:
    try:
        v = float(val_str)
    except Exception:
        return val_str
    if v < 0.001:
        s = f"{v:.2e}"
        base, exp = s.split("e")
        return f"<span style='white-space:nowrap;'>{base}×10<sup>{int(exp)}</sup></span>"
    return f"{v:.3f}"


ROI_DISPLAY_MAP = {
    "Whole_hippocampus": "Whole hippocampus",
    "Whole_head": "Whole head",
    "Whole_body": "Whole body",
    "Hippocampal_tail": "Hippocampal tail",
    "CA1_Sub_head": "CA1-Sub head",
    "CA1_Sub_body": "CA1-Sub body",
    "Presubiculum_head": "Presubiculum head",
    "Presubiculum_body": "Presubiculum body",
    "CA4_DG_head": "CA4-DG head",
    "CA4_DG_body": "CA4-DG body",
    "CA1_Sub_total": "CA1-Sub total",
    "CA23DG_body": "CA2/3-DG body",
    "CA3_CA4_total": "CA3-CA4 total",
    "Parasubiculum_unrel": "Parasubiculum (control)",
    "HATA_unrel": "HATA (control)",
}

FEAT_DISPLAY_MAP = {
    "z_Whole_head": "Whole head z",
    "z_Whole_body": "Whole body z",
    "z_Hippocampal_tail": "Hippocampal tail z",
    "z_CA1_Sub_head": "CA1-Sub head z",
    "z_CA1_Sub_body": "CA1-Sub body z",
    "z_Presubiculum_head": "Presubiculum head z",
    "z_Presubiculum_body": "Presubiculum body z",
    "z_CA4_DG_head": "CA4-DG head z",
    "z_CA4_DG_body": "CA4-DG body z",
    "dZ_CA1SubHead_minus_Tail": "AP gradient Δz<sub>AP</sub>",
    "D_z_7mod": "7-module Mahalanobis <i>D</i><sub>z</sub>",
}


def main():
    doc = pymupdf.open()
    TOTAL_PAGES = 13

    kit_json = json.loads((KIT_DIR / "locked_gamlss_params_fs82.json").read_text(encoding="utf-8"))
    with open(BASE_DIR / "results_aim1/aim1_gamlss_family_bic.csv", encoding="utf-8") as f:
        bic_rows = list(csv.DictReader(f))
    with open(BASE_DIR / "results_step09/step09_gamlss_qstats_worm_diagnostics.csv", encoding="utf-8") as f:
        q_rows = {r["roi"]: r for r in csv.DictReader(f)}
    with open(R3_DIR / "step17_production_3cohort_ridge_weights.csv", encoding="utf-8") as f:
        ridge_rows = list(csv.DictReader(f))
    with open(R3_DIR / "step17_sex_sager_3cohort.csv", encoding="utf-8") as f:
        sex_rows = list(csv.DictReader(f))
    with open(R3_DIR / "step17_apoe4_3cohort.csv", encoding="utf-8") as f:
        apoe_rows = list(csv.DictReader(f))

    # PAGE 1: Cover & Contents (Portrait)
    p1 = doc.new_page(width=612, height=792)
    sdata_rows = [
        ("S1", "Table_S1_HHR_T2", "Cross-modality T1-FS8.2 vs high-resolution T2-ASHS normative concordance & quality-control audit (N = 4,781)"),
        ("S2", "Table_S2_GAMLSS_LOCO", "GAMLSS distribution family BIC selection & zero-circularity 3-cohort LOCO calibration across 14 locked ROIs"),
        ("S3", "Table_S3_QStats_Sex", "Royston-Wright Q-statistics (6 age bins) & sex-stratified physiological peak atrophy velocity"),
        ("S4", "Table_S4_Pure_vs_Clin", "Paired out-of-sample LOCO comparison of Aβ-negative purified vs clinical All-CN normative models"),
        ("S5", "Table_S5_Sens_Bench", "Ten methodological sensitivity pipelines & 4-rung specification-matched benchmarking"),
        ("S6", "Table_S6_AA_Stages", "2024 AA biological 5-stage contrasts (Pooled, ADNI, HABS-HD; All & CN) & tau cutpoint audit"),
        ("S7", "Table_S7_DualTau", "Dual-tau (Core 2 PET & Core 1 plasma p-tau217) partial Spearman & Hittner's Z comparisons"),
        ("S8", "Table_S8_T2_Cov_Med", "Paired T2-ASHS vs T1-FS8.2 biomarker tests, 7×7 covariance remodeling & serial pathway mediation"),
        ("S9", "Table_S9_Var_Vasc", "Hierarchical variance decomposition (net ΔR² on eTIV-stripped z), VIF audit & spatial fingerprints"),
        ("S10", "Table_S10_TriEthnic", "HABS-HD tri-ethnic zero-shot calibration fairness, p-tau217 × KING scale synergy & Cox equity"),
        ("S11", "Table_S11_Mismatch", "Pathology-structure mismatch profiles, brain reserve Cox, longitudinal LMM, RCI drift & 3-cohort paired slope contrasts"),
        ("S12", "Table_S12_SCC_Unilat", "HABS-HD SCC × A/T replication, unilateral L/R non-AD anterior deficits & 3-cohort unilateral Cox meta-analysis"),
        ("S13", "Table_S13_Prognosis", "3-way zero-training LOCO prognosis, pure Aβ-PET- CN (N = 1,705) Cox/meta-analysis & cognitive slope LMMs"),
        ("S14", "Table_S14_Blood_PET", "3-marker blood panel Cox, simultaneous presubiculum + whole joint Cox, post-PET residual & <i>APOE</i> ε4 MI20"),
        ("S15", "Table_S15_TRIPOD", "3-cohort TRIPOD diagnostics: Harrell B = 1,000 optimism, Schoenfeld PH, Brier/IPA, calibration & IPCW"),
        ("S16", "Table_S16_Defenses", "Stage B ventricle/fissure CSF controls, fixed-metric benchmarking & HABS-HD language-adjusted memory LMMs"),
        ("S17", "Table_S17_ZeroShot", "LOCO & production Ridge weights, E2E zero-shot transport, 3-cohort trial enrichment, APS2 & 16-track SAGER/<i>APOE</i> ε4"),
        ("S18", "Table_S18_AHBA_Transc", "6-donor AHBA transcriptomics (15,714 genes), left-hemisphere & 3D spatial-autocorrelation sensitivities, cell/CSVD & g:Profiler"),
    ]
    sdata_html = "".join(
        f"<tr class='{'alt' if idx % 2 == 1 else ''}'>"
        f"<td class='cen' style='padding:0.95pt 3pt;'><b>{tid}</b></td>"
        f"<td style='padding:0.95pt 3pt;'><code>{sh}</code></td>"
        f"<td style='padding:0.95pt 3pt;'>{desc}</td></tr>"
        for idx, (tid, sh, desc) in enumerate(sdata_rows)
    )

    p1_html = f"""
    <div class='kicker'>Advanced Science &nbsp;|&nbsp; Supporting Information</div>
    <h1 style='margin-bottom:3pt;'>Amyloid-negative dual-axis hippocampal normative modeling decouples tau-driven and non-Alzheimer neurodegeneration</h1>
    <div style='font-size:8.0pt; font-weight:bold; color:#0F172A; margin:0 0 2pt 0; line-height:1.22;'>Wencai Ding<sup>1†</sup>, Li Chen<sup>2,3†</sup>, Jiale Zhang<sup>1†</sup>, Yuhao Guo<sup>4*</sup>, Jun Zha<sup>1*</sup>, Tonghua Zhang<sup>1*</sup>, for the Alzheimer's Disease Neuroimaging Initiative<sup>‡</sup>, Mayo Clinic Study of Aging<sup>§</sup>, and The Health and Aging Brain Study (HABS-HD) Study Team<sup>¶</sup></div>
    <div class='sub' style='font-size:6.95pt; line-height:1.18; margin-bottom:3pt;'>
      <sup>1</sup>The Second Affiliated Hospital of Wannan Medical University, Wuhu, Anhui, China.
      <sup>2</sup>The Affiliated Xuzhou Municipal Hospital of Xuzhou Medical University, Xuzhou, Jiangsu, China.
      <sup>3</sup>The First People's Hospital of Xuzhou, Xuzhou, Jiangsu, China.
      <sup>4</sup>Department of Medicine, Danbury Hospital/Zucker School of Medicine at Hofstra/Northwell, Danbury, CT 06810, USA.<br>
      <sup>†</sup>These authors contributed equally to this work. <sup>*</sup>E-mail: danielguomd@gmail.com (Y. Guo); zhajun@wnmc.edu.cn (J. Zha); zth7607@163.com (T. Zhang).<br>
      <sup>‡,§,¶</sup>Full consortium authorship disclaimers, investigator rosters, and funding statements appear on the Main Manuscript Title Page and Acknowledgements.
    </div>

    <h2 style='margin-top:3pt;'>Contents of Supporting Information</h2>
    <table style='font-size:6.55pt; line-height:1.12;'>
      <tr><th style='width:16%; padding:1.5pt 3pt;'>Item</th><th style='width:72%; padding:1.5pt 3pt;'>Title and Scope</th><th class='cen' style='width:12%; padding:1.5pt 3pt;'>Page</th></tr>
      <tr><td style='padding:0.95pt 3pt;'><b>Figure S1</b></td><td style='padding:0.95pt 3pt;'>STROBE-compliant three-cohort sample selection, zero-leakage LOCO split, and analytic sub-cohorts</td><td class='cen' style='padding:0.95pt 3pt;'>S2</td></tr>
      <tr class='alt'><td style='padding:0.95pt 3pt;'><b>Figure S2</b></td><td style='padding:0.95pt 3pt;'>3D glass-brain localization, dual-axis surface anatomy, and 0.333 mm high-resolution multiplanar HBT parcellation</td><td class='cen' style='padding:0.95pt 3pt;'>S3</td></tr>
      <tr><td style='padding:0.95pt 3pt;'><b>Figure S3</b></td><td style='padding:0.95pt 3pt;'>Specification-matched 4-rung benchmarking, serial pathway mediation, and 3-cohort left-right comparisons</td><td class='cen' style='padding:0.95pt 3pt;'>S4</td></tr>
      <tr class='alt'><td style='padding:0.95pt 3pt;'><b>Figure S4</b></td><td style='padding:0.95pt 3pt;'>Preclinical SCC × A/T replication, residual progression beyond full PET staging, tri-ethnic equity, and 3-blood panel</td><td class='cen' style='padding:0.95pt 3pt;'>S5</td></tr>
      <tr><td style='padding:0.95pt 3pt;'><b>Figure S5</b></td><td style='padding:0.95pt 3pt;'>End-to-end zero-shot transport, 3-cohort AD trial enrichment, tri-ethnic drivers, and paired longitudinal slope contrasts</td><td class='cen' style='padding:0.95pt 3pt;'>S6</td></tr>
      <tr class='alt'><td style='padding:0.95pt 3pt;'><b>Figure S6</b></td><td style='padding:0.95pt 3pt;'>3-cohort TRIPOD survival calibration, Scaled Brier accuracy (IPA), IPCW attrition sensitivity, and Schoenfeld audit</td><td class='cen' style='padding:0.95pt 3pt;'>S7</td></tr>
      <tr><td style='padding:0.95pt 3pt;'><b>Figure S7</b></td><td style='padding:0.95pt 3pt;'>Three-cohort CN (ADNI, MCSA, HABS-HD) and pooled pure Aβ-PET- CN presubiculum head Kaplan-Meier curves</td><td class='cen' style='padding:0.95pt 3pt;'>S8</td></tr>
      <tr class='alt'><td style='padding:0.95pt 3pt;'><b>Note S1</b></td><td style='padding:0.95pt 3pt;'>FreeSurfer v8.2.0 GAMLSS specification, 14-ROI audit, production Dual-Axis Ridge weights, and 3-cohort variable mappings</td><td class='cen' style='padding:0.95pt 3pt;'>S9-S10</td></tr>
      <tr><td style='padding:0.95pt 3pt;'><b>Note S2</b></td><td style='padding:0.95pt 3pt;'>Open-source zero-training scoring toolkit (HippDualAxis-Norm v1.0.0) quick-start, verification, and demo report preview</td><td class='cen' style='padding:0.95pt 3pt;'>S11</td></tr>
      <tr class='alt'><td style='padding:0.95pt 3pt;'><b>Note S3</b></td><td style='padding:0.95pt 3pt;'>SAGER sex-stratified (9 tracks) and <i>APOE</i> ε4-stratified (7 tracks) sensitivity analyses across primary endpoints</td><td class='cen' style='padding:0.95pt 3pt;'>S12</td></tr>
      <tr><td style='padding:0.95pt 3pt;'><b>Note S4</b></td><td style='padding:0.95pt 3pt;'>Targeted audits: joint presubiculum + whole Cox, 3-cohort regional slope contrasts, and LOCO Harrell optimism correction</td><td class='cen' style='padding:0.95pt 3pt;'>S13</td></tr>
    </table>

    <h2 style='margin-top:4pt;'>Guide to Supporting Data 1 (Supporting_Data_S1_to_S18.xlsx)</h2>
    <p style='margin-bottom:2pt; font-size:7.35pt;'>Complete machine-readable source data and statistical tables underlying Figures 1-7, Figures S1-S7, and Tables 1-2 are provided in the companion Excel workbook <b>Supporting_Data_S1_to_S18.xlsx</b> (18 data worksheets plus <code>Contents</code> index and <code>Abbreviations_Map</code> dictionary):</p>
    <table style='font-size:6.22pt; line-height:1.12;'>
      <tr><th class='cen' style='width:6%; padding:1.75pt 3pt;'>ID</th><th style='width:24%; padding:1.75pt 3pt;'>Worksheet Name</th><th style='width:70%; padding:1.75pt 3pt;'>Contents Summary</th></tr>
      {sdata_html}
    </table>
    """
    put_html(p1, pymupdf.Rect(46, 20, 566, 764), p1_html, "Page1_Cover_TOC")
    add_chrome(p1, 1, TOTAL_PAGES, is_cover=True)

    # PAGES 2-8 (Landscape): Figures S1 to S7 in STRICT monotonic citation order
    sfig_specs = [
        (2, "AdvSci_FigS1_STROBE_Flow.pdf",
         "<b>Figure S1. STROBE-compliant three-cohort sample selection, zero-leakage LOCO validation split, and analytic sub-cohorts across 8,497 participants.</b> "
         "Complete participant flow from harmonized three-cohort FreeSurfer v8.2.0 3D T1-weighted MRI scans (N = 8,497 unique participants; 13,353 scans across ADNI [1,462; 1,985 scans], MCSA [2,120; 3,916 scans], and HABS-HD [4,915; 7,452 scans]; ages 30.0-94.0 years) through automated summation-conservation quality control and covariate screening (n = 8 baseline exclusions: 3 extreme baseline MRI outliers &gt;±4 SD and 5 participants with missing age or sex) to QC-passed baseline modeling (N = 8,489; 3,006 longitudinal MRI ≥2 scans; 25,961 cognitive visits; primary Aβ-negative CN reference Aβ-CL &lt; 20 within ±12 months, N = 3,157 including 599 aged ≥70 years), strict three-way zero-training cross-cohort LOCO validation (N = 4,188 baseline CN with follow-up [653 conversions]; pure Aβ-PET- CN N = 1,705 [152 events]; ADNI MCI-to-dementia N = 388 Aβ-CL [97 events] / N = 228 p-tau217 [46 events]; longitudinal Aβ+ slope tests N = 1,335 [3,400 scans]), and all downstream analytic sub-studies (2024 AA biological staging N = 2,568, paired coronal T2-ASHS validation N = 4,781, serial pathway mediation N = 1,524, three-marker blood panel N = 1,167, and residual post-PET progression N = 977)."),
        (3, "AdvSci_FigS2_3D_DualAxis_Anatomy.pdf",
         "<b>Figure S2. Three-dimensional glass-brain localization, dual-axis surface anatomy, and 0.333 mm high-resolution multiplanar parcellation of the human hippocampus.</b> "
         "De-identified representative cognitively normal adult from ADNI processed with FreeSurfer v8.2.0 (<i>recon-all</i> + <i>segmentHA_T1.sh</i>; head-body-tail [HBT] dual-axis hierarchy). "
         "<b>a)</b> Frosted-glass bilateral cortical envelope (reconstructed from native pial surfaces) localizing the bilateral longitudinal hippocampus (head, terracotta; body, teal; tail, sapphire) within the medial temporal lobe (left anterior-lateral oblique view). "
         "<b>b)</b> Dorsal-posterior oblique 3D panorama of Taubin-smoothed bilateral dual-axis subfield composites (CA1-subiculum head/body, presubiculum head/body, CA4-DG head/body, hippocampal tail, CA3, molecular layer, fimbria, HATA, and negative-control parasubiculum) with translucent glass amygdala. "
         "<b>c)</b> Left medial-oblique 3D longitudinal HBT divisions (head, body, tail) and glass amygdala. "
         "<b>d)</b> High-resolution 0.333 mm isotropic left sagittal T1 slice (<i>norm.mgz</i>, x = -21.6 mm) overlaid with true HBT dual-axis labels; dashed yellow lines mark coronal section planes <b>e-g</b>. "
         "<b>e-g)</b> Matched-scale coronal 0.333 mm slices through the anterior head (<b>e</b>; CA1-Sub, presubiculum, and CA4-DG head), mid-body (<b>f</b>; matching the HABS-HD coronal T2-ASHS benchmark plane), and posterior hippocampal tail (<b>g</b>; early Stage B cross-sectional tau vulnerability hub)."),
        (4, "AdvSci_FigS2_Ablation_Mediation_Hemisphere.pdf",
         "<b>Figure S3. Stepwise specification-matched benchmarking, serial pathway mediation, and three-cohort left-right hemisphere comparisons.</b> "
         "<b>a)</b> Four-rung benchmarking ladder (L0: unpurified collapsed FS60-scheme head+body All-CN without eTIV → L1: +eTIV → L2: +Aβ-negative purified → L3: +FreeSurfer v8.2.0 dual-axis) for head-size bias (|r[z, eTIV]|), MCSA ≥70 MCI &lt;5th-centile detection (20.4% to 39.4%), HABS-HD CN p-tau217 correlation, and MCSA Aβ-negative CN progression HR (1.40 to 1.71). L0-L2 use the CA1-Sub total; the L3 region differs by panel, as labelled. "
         "<b>b)</b> Pooled ADNI + HABS-HD serial pathway mediation (Aβ-CL → Tau-PET → Subfield → Longitudinal Memory Slope, N = 1,524; 2,000-bootstrap 95% CIs) contrasted against reverse falsification (Aβ-CL → Subfield → Tau-PET → Slope), with forward-to-reverse ratios of 1.96×-4.46×, highest in presubiculum head (VanderWeele E-value = 1.73). "
         "<b>c)</b> Three-cohort unilateral left vs right Cox HRs across pooled CN (ADNI + MCSA + HABS-HD, N = 4,078, 646 events) and pure Aβ-PET- CN (N = 1,705, 152 events). Presubiculum head in pure Aβ-PET- CN: left HR = 1.541 (q = 2.64×10<sup>-6</sup>) vs right 1.274; inter-hemispheric asymmetry (<i>z</i><sub>L</sub> - <i>z</i><sub>R</sub>) q = 9.74×10<sup>-4</sup> in All CN and q = 0.178 in pure Aβ-PET- CN. "
         "<b>d)</b> Pooled three-cohort Aβ-negative episodic memory deficits (N = 2,632; β ± 95% CI) stratified by unilateral non-AD anterior atrophy (Left-Only n = 53, β = -0.342, P = 0.0074; Bilateral n = 26, -0.594, P = 0.0013; Right-Only n = 41, +0.134, P = 0.360)."),
        (5, "ExtFig2_Step09_SCC_Residual_TriEthnic_BloodPanel.pdf",
         "<b>Figure S4. Subjective cognitive complaints by A/T status, and associations of dual-axis deviations with progression beyond PET staging and a three-marker blood panel.</b> "
         "<b>a)</b> HABS-HD CN analysis of subjective cognitive complaints (SCC) × A/T (N = 1,228; mean eTIV-adjusted z; SCC+ A-T-, n = 392, not shown). For whole hippocampus, SCC × Aβ (P = 0.35) and SCC × A+T- (P = 0.44) interactions were not significant; small cells limit these tests. "
         "<b>b)</b> Adjusted residual CN progression HRs (pooled ADNI + HABS-HD, N = 977, 111 events) simultaneously controlling for complete 2024 AA 5-stage classification, continuous tau-PET SUVR, and continuous Aβ-CL, with the largest HR for presubiculum head (HR = 1.400, q = 0.0044). "
         "<b>c)</b> HABS-HD ethnoracial stratification across White, Black, and Hispanic adults showing three-way p-tau217 × KING scale synergy heterogeneity (P = 0.0034; primary Black P = 4.53×10<sup>-7</sup>; confounder-adjusted three-way P = 8.32×10<sup>-6</sup>, Black P = 4.23×10<sup>-7</sup>) and Cox prognostic heterogeneity (P = 0.0043; adjusted P = 0.0097). "
         "<b>d)</b> Incremental CN progression HRs and ΔC-index over a complete three-analyte blood panel (p-tau217 + GFAP + NfL; pooled ADNI + HABS-HD N = 1,167, 192 events; HABS-HD N = 864, 135 events), led by presubiculum head (Pooled HR = 1.374, q = 9.49×10<sup>-5</sup>, ΔC = +0.0128; HABS-HD ΔC = +0.0207)."),
        (6, "SuppFig3_Step11_ZeroShot_Trial_Hispanic_LongMRI_3Coh.pdf",
         "<b>Figure S5. End-to-end zero-shot transport, three-cohort AD trial enrichment, tri-ethnic drivers, and paired longitudinal regional slope contrasts.</b> "
         "<b>a)</b> End-to-end zero-shot transport (0 df: all clinical, assay-standardized plasma p-tau217, and LOCO MRI weights locked strictly in the source cohort without re-estimation) across HABS-HD CN → ADNI MCI (N = 228; C = 0.655 → 0.718 [LOCO whole] → 0.732 [LOCO frozen DualAxis]), ADNI CN → HABS-HD CN (N = 1,692; 0.626 → 0.641 → 0.645), and HABS-HD CN → ADNI CN (N = 362; 0.727 → 0.723 → 0.715). "
         "<b>b)</b> Three-cohort AD trial enrichment simulations (30% slowing, 80% power, two-sided α = 0.05; zero-leakage LOCO MRI) showing per-arm clinical-progression sample-size reductions vs biomarker+ alone: ADNI MCI 3-yr (38.9%-40.7%; memory slope 46.8%-66.2%), MCSA CN 5-yr (36.0%-37.2%; memory 82.6%-84.0%), ADNI CN 5-yr (24.9%-28.5%; memory 61.7%-68.9%), and HABS-HD CN 3-yr (13.0%-24.0%, led by frozen DualAxis). "
         "<b>c)</b> Simultaneous multi-domain Cox HRs in HABS-HD CN (hippocampal atrophy, plasma p-tau217, GDS depression, and HbA1c) stratified across White, Black, and Hispanic adults. "
         "<b>d)</b> Formal paired within-scan longitudinal regional slope contrasts (LMMs; negative Δz yr<sup>-1</sup> = first region atrophies faster) across 3-cohort Aβ+ (N = 1,335, 3,400 scans), Aβ+ CN (N = 1,125), 2-cohort A+T+ (N = 397), tau-PET (N = 510), and p-tau217 (N = 1,740), confirming longitudinal body-predominant loss (Body vs Head -0.0231, q = 0.042; A+T+ -0.0530, P = 0.042) with slower tail decline (Tail vs Body +0.0629, q = 6.81×10<sup>-7</sup>; Body &gt; Head &gt; Tail)."),
        (7, "SuppFig2_TRIPOD_Calibration_Brier_IPCW.pdf",
         "<b>Figure S6. Three-cohort TRIPOD survival calibration, Scaled Brier accuracy, IPCW attrition sensitivity, and proportional-hazards diagnostics.</b> "
         "<b>a)</b> Survival calibration curves (model-predicted vs Kaplan-Meier observed clinical progression risk across risk quartiles; error bars denote 95% CIs; Dual-Axis CV = cross-validated dual-axis ridge score) in ADNI MCI (3-yr, N = 388, 97 events) and MCSA CN (5-yr, N = 844, 83 events). "
         "<b>b)</b> Scaled Brier / Index of Prediction Accuracy (IPA = 1 - Brier / Brier<sub>null</sub>, %) across all primary three-cohort prognostic tracks (ADNI MCI 5-yr apparent IPA 37.19% to 44.96%; 3-yr optimism-corrected IPA 10.45% to 16.50%/16.76%; MCSA CN 5-yr 9.52% to 10.46%; ADNI CN 5-yr 7.79% to 9.66%; HABS-HD CN 3-yr 4.06% to 4.53%). "
         "<b>c)</b> Standard vs stabilized inverse-probability-of-censoring-weighted (IPCW) adjusted Cox HRs (95% CIs; Presub = presubiculum) across representative three-cohort models (all 12 three-cohort tracks in Table S15; largest HR shift ≤ 3.31%). "
         "<b>d)</b> Schoenfeld residual proportional-hazards audit (cox.zph; dashed line P = 0.05); all 14 hippocampal MRI predictor checks across three-cohort models satisfied proportional hazards (P ≥ 0.095), whereas global tests were &lt; 0.05 for MCSA Step 3 and ADNI MCI models and were audited via covariate-stratified sensitivities (Table S15)."),
        (8, "AdvSci_FigS7_3Cohort_CN_KM_Curves.pdf",
         "<b>Figure S7. Three-cohort CN and pooled pure Aβ-PET-negative CN Kaplan-Meier progression-free survival curves.</b> "
         "Progression-free survival from cognitively normal (CN) to MCI or dementia (shaded bands, 95% CIs; +, censored observations; tables give numbers at risk [% of baseline stratum]; insets report multivariable Cox HRs per -1 SD adjusted for age, sex, education, <i>APOE</i> ε4, and cohort biomarker). "
         "<b>a)</b> ADNI CN (N = 362, 58 events) stratified by plasma p-tau217 (top tertile vs remainder) and zero-leakage LOCO whole-hippocampus z-score (below vs above median); log-rank P = 1.9 × 10<sup>-5</sup>, adjusted whole-hippocampus HR = 1.47 (1.12-1.94), P = 0.006. "
         "<b>b)</b> MCSA CN (N = 844, 83 events) stratified by Aβ-PET positivity (Aβ-CL ≥ 20 vs &lt; 20) and LOCO presubiculum head z-score (below vs above median); log-rank P = 2.2 × 10<sup>-6</sup>, adjusted presubiculum head HR = 1.28 (1.04-1.59), P = 0.022. "
         "<b>c)</b> Tri-ethnic HABS-HD CN (N = 1,692, 261 events) stratified by plasma p-tau217 (top tertile vs remainder) and LOCO whole-hippocampus z-score; log-rank P = 9.1 × 10<sup>-10</sup>, adjusted whole-hippocampus HR = 1.25 (1.11-1.41), P = 1.9 × 10<sup>-4</sup>. "
         "<b>d)</b> Pooled pure Aβ-PET-negative CN across all three cohorts (Aβ-CL &lt; 20 within ±12 months; N = 1,705, 152 events) stratified by presubiculum head normative z tertiles (T1 lowest vs T2 vs T3 highest); log-rank P = 6.6 × 10<sup>-5</sup>, marginal adjusted HR = 1.46 (1.24-1.72), P = 4.1 × 10<sup>-6</sup> (simultaneous joint meta-analysis with whole hippocampus: presubiculum head HR = 1.41, P = 0.0024 vs whole 1.08, P = 0.45)."),
    ]
    for pg_num, fig_fn, leg_html in sfig_specs:
        pg = doc.new_page(width=792, height=612)
        embed_vector_pdf(pg, FIG_DIR / fig_fn, pymupdf.Rect(38, 34, 754, 470))
        put_html(pg, pymupdf.Rect(42, 476, 750, 588), f"<p class='legend'>{leg_html}</p>", f"Page{pg_num}_FigS{pg_num-1}")
        add_chrome(pg, pg_num, TOTAL_PAGES)

    # PAGE 9 (Portrait): Note S1 (Part A — GAMLSS equations & Table SN1.1)
    p9_s1a = doc.new_page(width=612, height=792)
    etiv_m = kit_json["etiv_standardization"]["mean_mm3"]
    etiv_s = kit_json["etiv_standardization"]["sd_mm3"]
    bic_by_roi = {}
    for r in bic_rows:
        bic_by_roi.setdefault(r["roi"], {})[r["family"]] = r
    fam_expand = {"GG": "Generalized gamma (GG)", "BCT": "Box-Cox t (BCT)"}
    roi_tbl_rows = []
    for idx, roi_nm in enumerate(kit_json["roi_models"].keys()):
        fam = kit_json["roi_models"][roi_nm]["family"]
        dbic = float(bic_by_roi[roi_nm]["NO"]["bic"]) - float(bic_by_roi[roi_nm][fam]["bic"])
        qr = q_rows[roi_nm]
        disp = ROI_DISPLAY_MAP.get(roi_nm, roi_nm)
        roi_tbl_rows.append(
            f"<tr class='{'alt' if idx % 2 == 1 else ''}'>"
            f"<td><b>{disp}</b> (<code>{roi_nm}</code>)</td><td class='cen'>{fam_expand.get(fam, fam)}</td><td class='num'>+{dbic:.1f}</td>"
            f"<td class='num'>{float(qr['lt5_pct']):.2f}%</td><td class='num'>{float(qr['p_Q1']):.3f}</td>"
            f"<td class='num'>{float(qr['p_Q2']):.3f}</td><td class='cen'>{'Pass' if qr['worm_pass_all_bins'] == 'TRUE' else 'Fail (Neg. Ctrl)'}</td></tr>"
        )
    p9_s1a_html = f"""
    <h2>Note S1 | FreeSurfer v8.2.0 GAMLSS Specification, Production Weights &amp; Variable Mappings</h2>
    <p>All 13,353 3D T1-weighted MRI scans across the three cohorts (ADNI, MCSA, and HABS-HD) were uniformly processed using an identical <b>FreeSurfer v8.2.0</b> pipeline (cross-sectional <code>recon-all</code> followed by Bayesian dual-axis hippocampal segmentation <code>segmentHA_T1.sh</code>; intracranial volume extracted from FreeSurfer <code>aseg.stats</code> EstimatedTotalIntraCranialVol). Primary bilateral mean normative models were fitted in the three-cohort Aβ-negative CN reference (N = 3,157; Aβ-CL &lt; 20 within ±12 months; ages 30.0-94.0 years) using GAMLSS (<code>gamlss</code> v5.5.5 in R v4.6.1) with random intercepts across 11 harmonized vendor/protocol strata (<code>scanner_group</code>: ADNI 4, MCSA 3, HABS-HD 4); for all zero-training cross-cohort LOCO evaluations, separate GAMLSS models were trained strictly on the other two cohorts with zero target-cohort exposure. Unilateral left/right and four-rung L0 benchmarking refits used two-term fractional polynomials <code>fp(age, npoly = 2)</code> with fine-grained <code>site_scanner</code> intercepts (60 populated of 67 training levels):</p>
    <div class='eqbox'>
      <b>Location (μ, log link):</b> log(μ) = β₀ + Σ<sub>k=1..4</sub> β<sub>k</sub> ns<sub>k</sub>(age; knots = [55, 70, 80], boundary = [30, 96]) + β<sub>sex</sub> I(female) + β<sub>eTIV</sub> eTIV<sub>z</sub> + u<sub>scanner_group</sub><br>
      <b>Scale (σ, log link):</b> log(σ) = γ₀ + γ<sub>age</sub> (age - 65)/10 + γ<sub>sex</sub> I(female); &nbsp;&nbsp; <b>Shape (ν, τ):</b> ROI-specific constants (generalized gamma [GG] or Box-Cox t [BCT])<br>
      <b>Global eTIV standardization:</b> eTIV<sub>z</sub> = (eTIV<sub>mm³</sub> - {etiv_m:,.2f}) / {etiv_s:,.2f}<br>
      <b>Normalized quantile residual:</b> z<sub>i</sub> = clip(Φ<sup>-1</sup>[F<sub>GG/BCT</sub>(y<sub>i</sub>; <i>μ</i><sub>i</sub>, <i>σ</i><sub>i</sub>, <i>ν</i>, <i>τ</i>)], -5, +5)<br>
      <b>Anterior-posterior gradient &amp; 7-module Mahalanobis distance:</b> Δz<sub>AP</sub> = z<sub>CA1-Sub head</sub> - z<sub>Hippocampal tail</sub>; &nbsp; <span style='white-space:nowrap;'><i>D</i><sub>z</sub> = √[(<b>z</b> - <b>μ</b><sub>ref</sub>)<sup>T</sup> Σ<sub>ref</sub><sup>-1</sup> (<b>z</b> - <b>μ</b><sub>ref</sub>)]</span>
    </div>
    <h3>Table SN1.1 | Selected Non-Gaussian GAMLSS Families &amp; Royston-Wright Q-Statistics (N = 3,157)</h3>
    <p style='font-size:7.6pt; margin-bottom:3pt;'>Candidate distribution families compared by Bayesian Information Criterion (BIC): normal/Gaussian, generalized gamma (GG), Box-Cox Cole-Green, Box-Cox t (BCT), and sinh-arcsinh. All 13 locked ROIs passed the 6-age-bin worm-plot criterion; only the negative-control parasubiculum failed, because of its variance (P[Q2] = 0.0046). Whole hippocampus also deviated in variance (P[Q2] = 0.033), and five locked ROIs in kurtosis (P[Q4] = 0.001-0.028; Table S3).</p>
    <table style='font-size:7.1pt;'>
      <tr><th>Locked Region (Toolkit Identifier)</th><th class='cen'>Selected Family</th><th class='num'>ΔBIC vs Gaussian</th><th class='num'>&lt;5% Tail</th><th class='num'>P(Q1 Mean)</th><th class='num'>P(Q2 Var)</th><th class='cen'>6-Bin Worm</th></tr>
      {''.join(roi_tbl_rows)}
    </table>
    """
    put_html(p9_s1a, pymupdf.Rect(46, 36, 566, 758), p9_s1a_html, "Page9_NoteS1_PartA")
    add_chrome(p9_s1a, 9, TOTAL_PAGES)

    # PAGE 10 (Portrait): Note S1 (Part B — Table SN1.2 Production 3-Cohort Ridge Weights & Table SN1.3 Three-Cohort Variable Mappings)
    p10_s1b = doc.new_page(width=612, height=792)
    ridge_tbl_rows = [
        f"<tr class='{'alt' if idx % 2 == 1 else ''}'>"
        f"<td><b>{FEAT_DISPLAY_MAP.get(rr['feature'], rr['feature'])}</b> (<code>{rr['feature']}</code>)</td>"
        f"<td class='num'>{float(rr['train_mean']):+.4f}</td>"
        f"<td class='num'>{float(rr['train_sd']):.4f}</td>"
        f"<td class='num'><b>{float(rr['ridge_weight']):+.5f}</b></td></tr>"
        for idx, rr in enumerate(ridge_rows)
    ]
    p10_s1b_html = f"""
    <h2>Note S1 (Continued) | Production Dual-Axis Weights &amp; Cohort Source-Variable Mappings</h2>
    <h3>Table SN1.2 | Production 3-Cohort 11-Feature Dual-Axis Ridge Cox Weights (CN N = 4,187; 653 Events; Released in Toolkit)</h3>
    <p style='font-size:7.6pt; margin-bottom:3pt;'>Trained across cohort-stratified ADNI + MCSA + HABS-HD CN participants for prospective deployment in <code>HippDualAxis-Norm v1.0.0</code>. External linear predictor: LP<sub>frozen</sub> = Σ<sub>j=1..11</sub> w<sub>j</sub> × (x<sub>j</sub> - train_mean<sub>j</sub>) / train_sd<sub>j</sub> (higher values indicate greater progression risk). For all out-of-sample LOCO evaluations in Table 2 and Figure 6, separate 2-cohort Ridge models were trained strictly excluding the held-out cohort (all three fold-specific weight vectors are archived in Supporting Data 1, Table S17).</p>
    <table style='font-size:6.95pt;'>
      <tr><th style='width:48%;'>Dual-Axis Feature (Toolkit Identifier)</th><th class='num' style='width:17%;'>Train Mean</th><th class='num' style='width:17%;'>Train SD</th><th class='num' style='width:18%;'>Ridge Weight (w<sub>j</sub>)</th></tr>
      {''.join(ridge_tbl_rows)}
    </table>

    <h3>Table SN1.3 | Harmonized Three-Cohort Source-Variable Mappings (Neuroimaging, PET, Plasma, Vascular &amp; Cognition)</h3>
    <p style='font-size:7.5pt; margin-bottom:3pt;'>Summary of repository source tables and exact variable fields harmonized in the three-cohort pipeline (referenced in Experimental Section 5.2):</p>
    <table style='font-size:6.8pt; line-height:1.24;'>
      <tr><th style='width:13%;'>Cohort</th><th style='width:22%;'>Modality / Domain</th><th style='width:65%;'>Repository Source Tables &amp; Harmonized Field Mappings</th></tr>
      <tr><td><b>ADNI</b><br>(N = 1,462)</td><td>T1-WMH &amp; Ventricular CSF Controls</td><td><code>UCSFFSX7_18Dec2026_1.csv</code>: <code>ST128SV</code> (subcortical T1 white-matter hypointensity volume, log-transformed); inferior lateral and lateral ventricular volumes extracted for Stage B CSF partial-volume defense alongside bilateral FreeSurfer v8.2.0 peri-hippocampal fissure (<code>fissure_bi</code>).</td></tr>
      <tr class='alt'><td><b>ADNI</b></td><td>Aβ-PET &amp; Tau-PET</td><td><code>UCBERKELEY_AMY_6MM_18Dec2026.csv</code> (Centiloid; Aβ-negative reference &lt; 20 CL within ±12 mo); <code>UCBERKELEY_TAU_6MM_18Dec2026.csv</code> (<code>CTX_ENTORHINAL_SUVR</code> medial temporal tau, <code>META_TEMPORAL_SUVR</code> neocortical meta-temporal tau, <code>CHOROID_PLEXUS_SUVR</code> off-target control).</td></tr>
      <tr><td><b>ADNI</b></td><td>Plasma &amp; Cognition</td><td><code>UPENN_PLASMA_FUJIREBIO_QUANTERIX_18Dec2026.csv</code> (primary Fujirebio Lumipulse <code>pT217_F</code>, <code>AB42_AB40_F</code>; Quanterix <code>GFAP_Q</code>, <code>NfL_Q</code>); <code>C2N_PRECIVITYAD2_PLASMA_18Dec2026.csv</code> (<code>pT217_npT217_C2N</code>, <code>APS2_C2N</code>); <code>ADSP_PHC_COGN_18Dec2026.csv</code> (<code>PHC_MEM</code>, 4-domain composite), <code>DXSUM</code>, <code>CDR</code>, <code>MMSE</code>, <code>APOERES</code>.</td></tr>
      <tr class='alt'><td><b>MCSA</b><br>(N = 2,120)</td><td>PET, Vascular &amp; Cognition</td><td><code>MCSA_Data_18Dec2026.csv</code>: PiB Aβ-PET Centiloid; consensus diagnosis <code>FCOGIMPR</code>; <i>APOE</i> ε4 <code>Any_E4</code>; 5-point <code>cvrs_sum</code> (<code>HypertensionTxGS</code>, <code>DiabetesGS</code>, <code>DyslipidemiaTxGS</code>, <code>StrokeGS</code>, <code>MIGS</code>), <code>SysBPAvg</code>, <code>BMI</code>, <code>HACHTOT</code>; domain z-scores <code>pzmemory</code>, <code>pzglobal</code>.</td></tr>
      <tr><td><b>HABS-HD</b><br>(N = 4,915)</td><td>T2-ASHS, PET &amp; CSVD</td><td>Paired 0.4×0.4×2.0 mm³ coronal T2-ASHS body volumes (<code>CA1</code>, <code>SUB</code>, <code>CA2/3+DG</code>, segmented slice count); <code>PI2620_PET_Data</code> (<code>Tennant_MsTL_taucutpoint_weighted_SUVR</code> ≥ 1.26, <code>Eroded_Lateral_Parietal_PI2620_SUVR</code>); Florbetaben Centiloid; <code>clinicalreads_17Dec2026.csv</code> <code>KING_MRI_SCALE</code> (0-3).</td></tr>
      <tr class='alt'><td><b>HABS-HD</b></td><td>Plasma, Metabolic &amp; Cognition</td><td>Quanterix Simoa <code>ALZpath Advantage PLUS</code> (n = 3,761, primary) / <code>V2</code> (n = 404; matched log-scale mean -1.15 vs -1.11, kit-adjusted/PLUS-only verified) p-tau217, <code>GFAP</code>, <code>NFL</code> (<code>VALUEFLAG == 'in range'</code>); <code>dx_17Dec2026.csv</code> (<code>CDX_COG</code>, <code>CDX_SCC</code>, vascular flags), <code>medhistory</code> (<code>IMH_STROKE</code>), <code>bloodwork</code> (<code>BW_HBA1C</code>), <code>HOMA-IR</code>, <code>gds</code> (<code>GDS_TOTAL</code>), <code>zscores_17Dec2026.csv</code> (<code>LM2_AB</code> + <code>SEVLT_DR</code> memory).</td></tr>
    </table>
    """
    put_html(p10_s1b, pymupdf.Rect(46, 36, 566, 758), p10_s1b_html, "Page10_NoteS1_PartB")
    add_chrome(p10_s1b, 10, TOTAL_PAGES)

    # PAGE 11 (Portrait): Note S2
    p11_s2 = doc.new_page(width=612, height=792)
    p11_s2_html = """
    <h2>Note S2 | Open-Source Toolkit (HippDualAxis-Norm v1.0.0) &amp; Verified Report</h2>
    <p style='text-align:left;'>To enable research scoring of new FreeSurfer v8.2.0 datasets without retraining or sharing raw training scans, all locked GAMLSS distributional parameters (14 bilateral ROIs), the 7-module inverse covariance matrix (<i>D</i><sub>z</sub>, toolkit column <code>D_z_7mod</code>), and the three-cohort production 11-feature Dual-Axis Ridge Cox weights are openly released in <b>HippDualAxis-Norm v1.0.0</b> (<span style='white-space:nowrap;'>https://github.com/dingneurology/HippDualAxis-Norm</span>; MIT License; <code>locked_gamlss_params_fs82.rds</code> and <code>locked_gamlss_params_fs82.json</code>).</p>
    <h3>1. Required Input CSV Columns (FreeSurfer v8.2.0 segmentHA_T1.sh + aseg eTIV)</h3>
    <p style='font-size:8.0pt;'>Each row represents a single 3D T1-weighted MRI scan with columns: <code>participant_id</code>, <code>age_at_mri</code> (30-96 yr), <code>female</code> (0 = Male, 1 = Female), <code>eTIV_mm3</code>, optional <code>is_cn_calib</code> (1 for local Aβ-negative/healthy controls when optional site calibration is requested), and bilateral mean volumes in mm³ (or raw FreeSurfer <code>lh_</code>/<code>rh_</code> subfield outputs, auto-aggregated by the script).</p>
    <h3>2. Command-Line Quick Start (R &gt;= 4.3; data.table, splines, gamlss.dist, ggplot2)</h3>
    <div class='codebox'># (A) Zero-shot scoring (zero site shift, no local controls needed) + automated patient PDF report:
Rscript score_new_cohort.R --input example_input_fs82.csv --output demo_scored.csv --report_pdf demo_report.pdf

# (B) Optional site calibration using &gt;= 20 local healthy controls (is_cn_calib == 1) to remove site mean/SD offset:
Rscript score_new_cohort.R --input my_cohort_fs82.csv --output scored_cal.csv --calibrate_cn_col is_cn_calib</div>
    <p style='font-size:8.0pt;'><b>Calibration advice.</b> Across three-way LOCO validation (Figure 2b), zero-shot site offsets varied modestly across unseen protocols and were eliminated after local calibration on held-out CN controls (|mean z| ≤ 0.025). Option B is recommended whenever absolute centile thresholds (&lt;5th centile), rather than within-cohort ranks, guide decisions. For research use only.</p>
    <h3>3. Exact Numerical Verification Across All 3-Cohort Baseline Scans (N = 8,492)</h3>
    <p style='font-size:8.1pt;'>Running <code>score_new_cohort.R</code> across all 8,492 baseline three-cohort scans (ADNI, MCSA, and HABS-HD) with complete covariates reproduced the locked zero-shift GAMLSS reference equations to machine precision across all 10 core dual-axis ROIs (<b>maximum absolute discrepancy max |z<sub>toolkit</sub> - z<sub>reference</sub>| = 0.000000</b>; correlation r = 1.000000; exact match on <i>D</i><sub>z</sub> and production Dual-Axis linear predictor). Below is the unmodified CLI vector report automatically generated from <code>example_input_fs82.csv</code> (displaying raw toolkit identifiers matching Tables SN1.1-SN1.2):</p>
    """
    put_html(p11_s2, pymupdf.Rect(46, 36, 566, 392), p11_s2_html, "Page11_NoteS2_Text")
    emb_rect = embed_vector_pdf(p11_s2, KIT_DIR / "demo_report_verified.pdf", pymupdf.Rect(46, 394, 566, 686))
    p11_s2_cap = """
    <p class='note'><b>Verified output of HippDualAxis-Norm v1.0.0 (demo_report_verified.pdf).</b> Automatic dual-axis normative centile chart generated from the bundled synthetic test set (<code>example_input_fs82.csv</code>) comparing two age- and eTIV-matched synthetic female profiles: DEMO_009 (77 yr, eTIV 1,510 cm³; severe diffuse atrophy: whole hippocampus = 0.01%, all 8 subfields in &lt;5th centile red alert zone [0.00%-3.70%], <i>D</i><sub>z</sub> = 5.97, Production Dual-Axis LP = +1.61) vs DEMO_010 (78 yr, eTIV 1,505 cm³; preserved aging: whole hippocampus = 92.25%, subfields 49.50%-96.07%, <i>D</i><sub>z</sub> = 3.12, Production Dual-Axis LP = -0.56).</p>
    """
    put_html(p11_s2, pymupdf.Rect(46, emb_rect.y1 + 6, 566, 762), p11_s2_cap, "Page11_NoteS2_Cap")
    add_chrome(p11_s2, 11, TOTAL_PAGES)

    # PAGE 12 (Portrait): Note S3 (SAGER Sex 9 tracks & APOE e4 7 tracks = 16 tracks)
    p12_s3 = doc.new_page(width=612, height=792)
    track_pretty = {
        "ADNI_MCI_AbetaCL": "ADNI MCI→Dem (+Aβ-CL, LOCO)",
        "Pooled_3Coh_All_CN": "3-Cohort Pooled All CN",
        "Pooled_3Coh_Aneg_PET_CN": "3-Cohort Pure Aβ-PET- CN",
        "Pooled_Over_3BloodPanel": "ADNI + HABS-HD over 3-Blood Panel",
        "HABSHD_All_Synergy": "HABS-HD All (p-tau217 × KING)",
        "HABSHD_Black_Synergy": "HABS-HD Black (p-tau217 × KING)",
        "StageB_PureCN_dZ_HeadMinusTail": "Stage B CN (AP gradient Δz<sub>AP</sub>)",
    }
    roi_pretty = {
        "z_loco_pure_Whole_hippocampus": "LOCO Whole hippocampus",
        "lp_dual_loco_frozen": "LOCO Frozen Dual-Axis score",
        "z_Whole_hippocampus": "Whole hippocampus",
        "z_Presubiculum_head": "Presubiculum head",
        "z_Presubiculum_head_L": "Left presubiculum head",
        "z_CA1_Sub_head": "CA1-Sub head",
        "z_Whole_hippocampus (ptau x KING)": "Whole hippocampus (interaction β)",
        "dZ_CA1SubHead_minus_Tail": "AP gradient Δz<sub>AP</sub> (β)",
    }
    sex_pairs = []
    for i in range(0, len(sex_rows), 2):
        m_r, f_r = sex_rows[i], sex_rows[i + 1]
        is_cox = m_r["C_base"] not in ("NA", "")
        def fmt_est(r):
            est, lo, hi, pv = float(r["HR"]), float(r["HR_lo"]), float(r["HR_hi"]), fmt_p(r["p_val"])
            if is_cox:
                return f"HR {est:.2f} ({lo:.2f}-{hi:.2f}), P={pv}<br><span style='color:#475569;'>C {float(r['C_base']):.3f} → {float(r['C_plus']):.3f} (n={r['n']}, events={r['events']})</span>"
            ev_s = f", Stage B={r['events']}" if r["events"] not in ("NA", "") else ""
            return f"β={est:+.3f} ({lo:+.3f} to {hi:+.3f})<br><span style='color:#475569;'>P={pv} (n={r['n']}{ev_s})</span>"
        sex_pairs.append(
            f"<tr class='{'alt' if (i // 2) % 2 == 1 else ''}'>"
            f"<td><b>{track_pretty.get(m_r['track'], m_r['track'])}</b><br><span style='color:#475569;'>{roi_pretty.get(m_r['roi'], m_r['roi'])}</span></td>"
            f"<td>{fmt_est(m_r)}</td><td>{fmt_est(f_r)}</td><td class='num'>{fmt_p(m_r['p_interaction'])}</td></tr>"
        )
    apoe_pairs = []
    for i in range(0, len(apoe_rows), 2):
        nc_r, ca_r = apoe_rows[i], apoe_rows[i + 1]
        def fmt_a(r):
            est, lo, hi, pv = float(r["HR"]), float(r["HR_lo"]), float(r["HR_hi"]), fmt_p(r["p_val"])
            return f"HR {est:.2f} ({lo:.2f}-{hi:.2f}), P={pv}<br><span style='color:#475569;'>C {float(r['C_base']):.3f} → {float(r['C_plus']):.3f} (n={r['n']}, events={r['events']})</span>"
        apoe_pairs.append(
            f"<tr class='{'alt' if (i // 2) % 2 == 1 else ''}'>"
            f"<td><b>{track_pretty.get(nc_r['track'], nc_r['track'])}</b><br><span style='color:#475569;'>{roi_pretty.get(nc_r['roi'], nc_r['roi'])}</span></td>"
            f"<td>{fmt_a(nc_r)}</td><td>{fmt_a(ca_r)}</td><td class='num'>{fmt_p(nc_r['p_interaction'])}</td></tr>"
        )
    p12_s3_html = f"""
    <h2>Note S3 | SAGER Sex-Stratified &amp; <i>APOE</i> ε4-Stratified Sensitivity Analyses</h2>
    <p style='font-size:8.0pt;'>In accordance with Sex and Gender Equity in Research (SAGER) guidelines, all primary three-cohort prognostic, biological-staging, and AD-vascular synergy models were re-evaluated separately in men and women (with Sex × MRI interaction tests). To examine whether anterior biomarker-negative associations and zero-training LOCO prognostic gains are explained by residual <i>APOE</i> ε4-associated occult AD pathology, survival models were additionally stratified by <i>APOE</i> ε4 non-carrier vs carrier status. <b>Associations were statistically significant in both strata across all 16 tracks</b> (9 sex-stratified; 7 <i>APOE</i> ε4-stratified) with <b>zero significant interaction flags</b> (all <i>P</i><sub>int</sub> ≥ 0.085; full tables in Supporting Data 1, Table S17).</p>
    <h3>Table SN3.1 | SAGER Sex-Stratified Sensitivities (Male vs Female; 9 Primary Tracks)</h3>
    <table style='font-size:7.05pt;'>
      <tr><th style='width:31%;'>Cohort / Endpoint &amp; Metric</th><th style='width:30%;'>Male Stratum</th><th style='width:30%;'>Female Stratum</th><th class='num' style='width:9%;'><i>P</i><sub>int</sub></th></tr>
      {''.join(sex_pairs)}
    </table>
    <h3>Table SN3.2 | <i>APOE</i> ε4-Stratified Sensitivities (Non-Carriers vs Carriers; 7 Survival Tracks)</h3>
    <table style='font-size:7.05pt;'>
      <tr><th style='width:31%;'>Cohort / Endpoint &amp; Metric</th><th style='width:30%;'><i>APOE</i> ε4 Non-Carriers</th><th style='width:30%;'><i>APOE</i> ε4 Carriers</th><th class='num' style='width:9%;'><i>P</i><sub>int</sub></th></tr>
      {''.join(apoe_pairs)}
    </table>
    """
    put_html(p12_s3, pymupdf.Rect(46, 36, 566, 762), p12_s3_html, "Page12_NoteS3")
    add_chrome(p12_s3, 12, TOTAL_PAGES)

    # PAGE 13 (Portrait): Note S4 — Three Targeted Statistical Audits (100% 3-Cohort)
    p13_s4 = doc.new_page(width=612, height=792)
    p1_rows = list(csv.DictReader(open(R3_DIR / "step17_presub_plus_whole_joint_cox_3cohort.csv", encoding="utf-8-sig")))
    p2_rows = list(csv.DictReader(open(R3_DIR / "step17_longitudinal_region_slope_diffs_3cohort.csv", encoding="utf-8-sig")))
    p3_rows = list(csv.DictReader(open(R3_DIR / "step17_loco_external_and_optimism_3cohort.csv", encoding="utf-8-sig")))

    t1_sel = [
        ("1A_Aneg_PET_CN", "META_3COH_2STAGE", "Pure Aβ-PET- CN (3-cohort meta)"),
        ("1A_Aneg_PET_CN", "MCSA", "  MCSA Aβ-PET- CN"),
        ("1A_Aneg_PET_CN", "HABS-HD", "  HABS-HD Aβ-PET- CN"),
        ("1A2_Low_pTau217_CN", "META_2COH_2STAGE", "Low p-tau217 CN (2-cohort meta)"),
        ("1B_All_CN_AdjBiomarker", "META_3COH_2STAGE", "All CN adj. biomarker (3-cohort meta)"),
        ("1C_Over_3Blood_Panel", "POOLED_ADNI_HABSHD", "Over 3-blood panel (ADNI + HABS-HD)"),
        ("1D_PostPET_Residual_CN", "POOLED_ADNI_HABSHD", "Beyond 2024 AA + Tau/Aβ PET (CN)"),
        ("1E_ADNI_MCI_AbetaCL", "ADNI", "ADNI MCI→Dem adj. Aβ-CL"),
    ]
    sn41_rows = []
    for idx, (tr, ch, lbl) in enumerate(t1_sel):
        r = next(x for x in p1_rows if x["track"] == tr and x["cohort"] == ch)
        sn41_rows.append(
            f"<tr class='{'alt' if idx % 2 == 1 else ''}'>"
            f"<td>{'<b>' + lbl + '</b>' if not lbl.startswith('  ') else '&nbsp;&nbsp;' + lbl.strip()}</td>"
            f"<td class='cen'>{r['n']} ({r['events']})</td>"
            f"<td class='cen'>{float(r['r_presub_whole']):.2f} / {float(r['vif_presub_whole']):.2f}</td>"
            f"<td><b>{float(r['joint_presub_HR']):.2f}</b> ({float(r['joint_presub_lo']):.2f}-{float(r['joint_presub_hi']):.2f}), P={fmt_p(r['joint_presub_p'])}</td>"
            f"<td><b>{float(r['joint_whole_HR']):.2f}</b> ({float(r['joint_whole_lo']):.2f}-{float(r['joint_whole_hi']):.2f}), P={fmt_p(r['joint_whole_p'])}</td></tr>"
        )

    t2_sel = [
        ("2A_3Coh_AbetaPos_All", "META_3COH", "Body_vs_Head", "3-Cohort Aβ+ (All): Body vs Head"),
        ("2A_3Coh_AbetaPos_All", "META_3COH", "Body_vs_PresubHead", "3-Cohort Aβ+ (All): Body vs Presub Head"),
        ("2A_3Coh_AbetaPos_All", "META_3COH", "Tail_vs_Head", "3-Cohort Aβ+ (All): Tail vs Head"),
        ("2A_3Coh_AbetaPos_All", "META_3COH", "Tail_vs_Body", "3-Cohort Aβ+ (All): Tail vs Body"),
        ("2B_3Coh_AbetaPos_CN", "META_3COH", "Tail_vs_Head", "3-Cohort Aβ+ (CN): Tail vs Head"),
        ("2B_3Coh_AbetaPos_CN", "META_3COH", "Tail_vs_Body", "3-Cohort Aβ+ (CN): Tail vs Body"),
        ("2C_2Coh_AposTpos", "META_2COH", "Body_vs_Head", "2-Cohort A+T+: Body vs Head"),
        ("2D_2Coh_TauPET", "META_2COH", "Tail_vs_Body", "2-Cohort Tau-PET (+1 SD): Tail vs Body"),
        ("2E_2Coh_pTau217", "META_2COH", "Body_vs_PresubHead", "2-Cohort p-tau217 (+1 SD): Body vs Presub Head"),
        ("2E_2Coh_pTau217", "META_2COH", "Tail_vs_Body", "2-Cohort p-tau217 (+1 SD): Tail vs Body"),
    ]
    sn42_rows = []
    for idx, (tr, ch, cn, lbl) in enumerate(t2_sel):
        r = next(x for x in p2_rows if x["track"] == tr and x["cohort"] == ch and x["contrast"] == cn)
        sn42_rows.append(
            f"<tr class='{'alt' if idx % 2 == 1 else ''}'>"
            f"<td><b>{lbl}</b></td>"
            f"<td class='cen'>{r['n_subj']} / {r['n_scans']}</td>"
            f"<td class='num'><b>{float(r['diff_B_minus_A']):+.4f}</b> ({float(r['diff_ci_lo']):+.4f} to {float(r['diff_ci_hi']):+.4f})</td>"
            f"<td class='num'>{fmt_p(r['diff_p'])}</td></tr>"
        )

    t3_sel = [
        ("MCSA_CN_AbetaCL12m", "Step2_Plus_Biomarker", "MCSA CN (5-yr): Step 2 +Aβ-CL"),
        ("MCSA_CN_AbetaCL12m", "Step3_Plus_WholeLOCO", "MCSA CN (5-yr): Step 3 +LOCO Whole"),
        ("MCSA_CN_AbetaCL12m", "Step4_LOCO_FrozenDual", "MCSA CN (5-yr): Step 4 +LOCO Frozen DualAxis"),
        ("HABSHD_CN_pTau217", "Step2_Plus_Biomarker", "HABS-HD CN (3-yr): Step 2 +p-tau217"),
        ("HABSHD_CN_pTau217", "Step3_Plus_WholeLOCO", "HABS-HD CN (3-yr): Step 3 +LOCO Whole"),
        ("HABSHD_CN_pTau217", "Step4_LOCO_FrozenDual", "HABS-HD CN (3-yr): Step 4 +LOCO Frozen DualAxis"),
        ("ADNI_MCI_to_Dem_AbetaCL", "Step2_Plus_Biomarker", "ADNI MCI (3-yr): Step 2 +Aβ-CL"),
        ("ADNI_MCI_to_Dem_AbetaCL", "Step3_Plus_WholeLOCO", "ADNI MCI (3-yr): Step 3 +LOCO Whole"),
        ("ADNI_MCI_to_Dem_AbetaCL", "Step4_LOCO_FrozenDual", "ADNI MCI (3-yr): Step 4 +LOCO Frozen DualAxis"),
        ("ADNI_MCI_to_Dem_pTau217", "Step2_Plus_Biomarker", "ADNI MCI (3-yr): Step 2 +p-tau217"),
        ("ADNI_MCI_to_Dem_pTau217", "Step4_LOCO_FrozenDual", "ADNI MCI (3-yr): Step 4 +LOCO Frozen DualAxis"),
    ]
    sn43_rows = []
    for idx, (tr, mid, lbl) in enumerate(t3_sel):
        r = next(x for x in p3_rows if x["track"] == tr and x["model"] == mid)
        dc2_s = f"{float(r['dC_corr_vs_S2']):+.4f}" if mid != "Step2_Plus_Biomarker" else "—"
        sn43_rows.append(
            f"<tr class='{'alt' if idx % 2 == 1 else ''}'>"
            f"<td><b>{lbl}</b></td>"
            f"<td class='num'>{float(r['C_apparent']):.4f}</td>"
            f"<td class='num'>{float(r['optimism_C']):.4f}</td>"
            f"<td class='num'><b>{float(r['C_corrected']):.4f}</b></td>"
            f"<td class='num'>{float(r['CV_10x10_C']):.4f}</td>"
            f"<td class='num'>{dc2_s}</td>"
            f"<td class='num'>{float(r['cal_shrinkage']):.3f}</td>"
            f"<td class='num'>{float(r['IPA_corr_pct']):.1f}%</td></tr>"
        )

    p13_s4_html = f"""
    <h2>Note S4 | Additional Statistical Audits (Joint Cox, Regional Slope Contrasts &amp; Optimism)</h2>
    <h3>Table SN4.1 | Simultaneous Presubiculum Head + Whole Hippocampus Joint Cox Models (per -1 SD; Table S14)</h3>
    <p style='font-size:6.85pt; margin-bottom:2pt;'>Collinearity was moderate in CN (r = 0.55-0.65; VIF = 1.42-1.71) and higher in MCI (VIF = 2.98). In pure Aβ-PET- CN and over the 3-marker blood panel, presubiculum head remained independently significant while whole hippocampus attenuated; in all-comer biomarker-adjusted CN and ADNI MCI, whole hippocampus dominated.</p>
    <table style='font-size:6.25pt; line-height:1.10;'>
      <tr><th style='width:33%;'>Track / Cohort</th><th class='cen' style='width:12%;'>N (Events)</th><th class='cen' style='width:11%;'>r / VIF</th><th style='width:22%;'>Joint Presub Head HR (95% CI), P</th><th style='width:22%;'>Joint Whole Hipp HR (95% CI), P</th></tr>
      {''.join(sn41_rows)}
    </table>

    <h3>Table SN4.2 | Formal 3-Cohort Longitudinal Atrophy-Rate Contrasts: Body &amp; Tail vs Head (Paired Δz LMM; Table S11)</h3>
    <p style='font-size:6.85pt; margin-bottom:2pt;'>Paired within-scan difference LMMs (outcome = z<sub>B</sub> - z<sub>A</sub>; negative diff = Region B atrophies faster in Δz yr<sup>-1</sup>). Whole body consistently outpaced whole head and presubiculum head, whereas hippocampal tail declined more slowly than both body and head longitudinally (Body &gt; Head &gt; Tail).</p>
    <table style='font-size:6.25pt; line-height:1.10;'>
      <tr><th style='width:42%;'>Track / Exposure &amp; Regional Contrast</th><th class='cen' style='width:15%;'>Subj / Scans</th><th class='num' style='width:31%;'>Slope Diff (Δz yr<sup>-1</sup>, 95% CI)</th><th class='num' style='width:12%;'>P</th></tr>
      {''.join(sn42_rows)}
    </table>

    <h3>Table SN4.3 | Zero-Training LOCO Harrell Bootstrap Optimism Correction (B = 1,000 &amp; 10×10 CV; Table S15)</h3>
    <p style='font-size:6.85pt; margin-bottom:2pt;'>Event-stratified Harrell bootstrap optimism correction (B = 1,000 for C-index/ΔC; B = 300 for AUC/IPA; cross-checked by 10 × 10 repeated CV) for strictly zero-leakage LOCO models across MCSA CN, HABS-HD CN, and ADNI MCI (ADNI CN tracks in Table 2 and Table S15). Frozen DualAxis beat Whole Hippocampus in MCSA CN (nested LRT P = 0.022).</p>
    <table style='font-size:6.15pt; line-height:1.09;'>
      <tr><th style='width:37%;'>Cohort &amp; Zero-Training LOCO Model</th><th class='num' style='width:9%;'>C<sub>app</sub></th><th class='num' style='width:8%;'>Opt</th><th class='num' style='width:9%;'>C<sub>corr</sub></th><th class='num' style='width:9%;'>10×10 CV</th><th class='num' style='width:10%;'>ΔC<sub>corr</sub> vs S2</th><th class='num' style='width:9%;'>Shrink</th><th class='num' style='width:9%;'>IPA<sub>corr</sub></th></tr>
      {''.join(sn43_rows)}
    </table>
    """
    put_html(p13_s4, pymupdf.Rect(46, 36, 566, 764), p13_s4_html, "Page13_NoteS4")
    add_chrome(p13_s4, 13, TOTAL_PAGES)

    doc.save(str(OUT_PDF), garbage=4, deflate=True)
    doc.close()
    print(f"ADVSCI_SI_PDF_WRITTEN: {OUT_PDF} ({OUT_PDF.stat().st_size:,} bytes, {TOTAL_PAGES} pages)")


if __name__ == "__main__":
    main()
