# HippDualAxis-Norm (v1.1.0)

**Amyloid-Negative Reference Modeling Recalibrates Late-Life Hippocampal Abnormality across Three Aging Cohorts**

> **Authors**: Wencai Ding<sup>1†</sup>, Li Chen<sup>2,3†</sup>, Jiale Zhang<sup>1†</sup>, Yuhao Guo<sup>4*</sup>, Jun Zha<sup>1*</sup>, Tonghua Zhang<sup>1*</sup>, for the Alzheimer’s Disease Neuroimaging Initiative, Mayo Clinic Study of Aging, and The Health and Aging Brain Study (HABS-HD) Study Team  
> **Affiliations**:  
> <sup>1</sup>The Second Affiliated Hospital of Wannan Medical University, Wuhu, Anhui, China  
> <sup>2</sup>The Affiliated Xuzhou Municipal Hospital of Xuzhou Medical University, Xuzhou, Jiangsu, China  
> <sup>3</sup>The First People's Hospital of Xuzhou, Xuzhou, Jiangsu, China  
> <sup>4</sup>Department of Medicine, Danbury Hospital/Zucker School of Medicine at Hofstra/Northwell, Danbury, CT 06810, USA  
> <sup>†</sup>Co-first authors. <sup>*</sup>Corresponding authors: `danielguomd@gmail.com` (Y. Guo); `zhajun@wnmc.edu.cn` (J. Zha); `zth7607@163.com` (T. Zhang)  
> **License**: MIT (`LICENSE`)

---

## Overview

`HippDualAxis-Norm` provides the open-source **normative scoring toolkit** and reproducible three-cohort analysis scripts accompanying our manuscript (*Advanced Science*):

- **Three-Cohort Sample & Uniform FreeSurfer v8.2.0 Processing**: `N = 8,497` multi-ethnic adults (`13,353` cross-sectional and longitudinal 3D T1-weighted MRI scans across **ADNI**, **MCSA**, and **HABS-HD**, ages `30–94` years; `3,006` longitudinal MRI participants; `25,961` cognitive visits), processed uniformly with **FreeSurfer v8.2.0** (`recon-all` + `segmentHA_T1.sh`).
- **Aβ-Negative, Head-Size-Adjusted Reference & T2-ASHS Comparison**: Non-Gaussian GAMLSS (`GG`/`BCT`) models adjusted for standardized `eTIV` and trained in `N = 3,157` Aβ-negative cognitively normal (CN) adults (Aβ-CL `< 20` within `±12` months; `599` aged `≥70` years), compared against `4,781` paired coronal T2-ASHS body segmentations in HABS-HD.
- **Classification vs. Prognosis**: In leave-one-cohort-out (LOCO) evaluation, replacing an unscreened CN reference with an Aβ-negative reference raises the proportion of older community MCI participants (MCSA aged `≥70` years, `n = 142`) below the 5th centile of whole-hippocampal volume from `28.2%` to `38.7%` (`+10.6` percentage points, McNemar `P = 3.0 × 10⁻⁴`), whereas survival discrimination is largely unchanged (`ΔC ≤ 0.007`).
- **Regional Associations & Longitudinal Sensitivity**:
  - In `38` CN adults in 2024 Alzheimer’s Association Stage B, whole-hippocampal volume appears normal (`β = −0.049`) while head and tail deviations diverge (`Δz_AP = +0.817`, `q = 1.7 × 10⁻⁴`), tracking medial temporal tau-PET in `1,853` CN adults across ADNI and HABS-HD.
  - Across `1,335` longitudinal participants (`3,400` scans), body volume declines faster than head volume in Aβ-positive adults overall (`−0.023 z yr⁻¹`, `q = 0.042`; persisting after excluding recorded scanner switches), though not in CN adults alone or on a percentage-volume scale (Note S5).
  - In `1,705` Aβ-negative CN adults (`152` events), presubiculum head volume shows the largest pooled association with progression (`HR = 1.460`; joint model with whole hippocampus `HR = 1.408`, `P = 0.0024` vs `1.081`, `P = 0.45`, coefficient-equality `P = 0.18`).
- **Prognostic Value & Trial Enrichment**:
  - **ADNI MCI→Dementia (3-yr, `N = 388`, `97` events)**: Adding whole-hippocampal z-scores to clinical variables + Aβ-CL raises the bootstrap optimism-corrected C-index from `0.736` to `0.790` (`ΔC = +0.055`, 95% CI `0.024–0.100`); the regional score performs similarly (`0.789`, nested `P = 0.45`).
  - **CN Progression (pooled across ADNI, MCSA, HABS-HD)**: The cross-cohort 11-feature regional score adds modest independent prognostic information beyond whole-hippocampal volume (`pooled HR = 1.30 per SD`, 95% CI `1.08–1.55`, `P = 0.0045`, `I² = 0%`; Note S5).
- **Spatial Transcriptomic Context**: Six-donor Allen Human Brain Atlas (`15,714` genes across `188` hippocampal samples) describes posterior excitatory-neuron vs. anterior astroglial–microglial gradients as anatomical context.

---

## Quick Start: Normative Scoring Toolkit (`toolkit/`)

Run the standalone CLI engine on any FreeSurfer v8.2.0 cohort (`R >= 4.3` with `data.table`, `splines`, `gamlss.dist`, `ggplot2`):

```bash
cd toolkit

# (A) Zero-shot scoring (zero site shift) + automated dual-axis PDF report:
Rscript score_new_cohort.R \
  --input example_input_fs82.csv \
  --output demo_scored.csv \
  --report_pdf demo_report.pdf

# (B) Optional local site calibration using >= 20 local Aβ-negative controls (is_cn_calib == 1):
Rscript score_new_cohort.R \
  --input my_cohort_fs82.csv \
  --output scored_calibrated.csv \
  --calibrate_cn_col is_cn_calib
```

### Toolkit Files
- `toolkit/score_new_cohort.R` — Standalone CLI scoring engine accepting either bilateral composite volumes or raw FreeSurfer v8.2.0 `lh_`/`rh_` subfield tables.
- `toolkit/locked_gamlss_params_fs82.rds` & `.json` — Locked non-Gaussian (`GG`/`BCT`) GAMLSS parameters for 14 bilateral ROIs, 7-module Mahalanobis `D_z` inverse covariance matrix, and 3-cohort 11-feature regional Ridge Cox weights (`N = 4,187` CN, `653` events).
- `toolkit/locked_unilateral_params_fs82.rds` — Locked unilateral left/right GAMLSS reference parameters.
- `toolkit/example_input_fs82.csv`, `demo_scored_verified.csv`, `demo_report_verified.pdf` — Bundled 10-subject synthetic verification input and verified outputs.

---

## Repository Structure (`scripts/`)

| Stage | Script | Purpose |
| :--- | :--- | :--- |
| **Data Harmonization** | `03_feasibility_abeta_hhr_audit.py` | Three-cohort MRI QC, Aβ-PET & T2-ASHS coverage audit |
| | `04_build_harmonized_analytic_dataset.py` | Harmonizes ADNI, MCSA, and HABS-HD (`N = 8,497`, `13,353` scans) |
| **Normative Modeling** | `05a_aim1_gamlss_normative.R` | Non-Gaussian GAMLSS (`GG`/`BCT`), 3-cohort LOCO calibration, `D_z` & ethnoracial calibration |
| | `05b_aim1_sensitivities_hhr.R` | Ten methodological sensitivity pipelines & T2-ASHS comparison (`N = 4,781`) |
| **Biological Staging & Tau** | `06_aim2_at_staging_dual_tau.R` | 2024 AA 5-stage contrasts, tau-PET & plasma p-tau217 correlations, Hittner's Z & paired T1/T2 tests |
| **Variance & Longitudinal** | `07_aim3_variance_mismatch_lmm.R` | Hierarchical variance decomposition, vascular/metabolic models, mismatch profiles & LMM/RCI |
| **Sensitivities & Audits** | `09a_ablation_qstats_hemisphere.R` | Stepwise model-specification analysis, Royston-Wright Q-stats & unilateral L/R models |
| | `09b_mediation_scc_residual_equity.R` | Serial pathway mediation, SCC × A/T, post-PET residual, 3-blood panel & *APOE* ε4 MI20 |
| | `10a_tripod_calibration_zph_competing.R` | TRIPOD survival calibration, Scaled Brier IPA, IPCW attrition & Schoenfeld PH audits |
| | `10b_alternative_hypotheses_defense.R` | Stage B ventricle/fissure CSF adjustments, fixed-region specification checks & language-adjusted LMMs |
| **Three-Cohort LOCO Master** | `17_clean_3cohort_pipeline_and_loco_external.R` | Three-cohort LOCO prognosis, Harrell `B = 1,000` optimism & `10 × 10` CV, end-to-end transfer, joint presubiculum + whole Cox, paired longitudinal slope contrasts, trial enrichment & 16-track SAGER/*APOE* ε4 audits |
| **Additional Sensitivity Analyses (Note S5)** | `reanalysis_v2.py` | Post-hoc sensitivity analyses in Supporting Information Note S5 and Table S19: pooled CN increment meta-analysis (including MCSA `±24` mo PET window), presubiculum vs. whole-hippocampus Wald equality test, bootstrap CIs for trial enrichment, scanner-continuity and percentage-volume longitudinal slope models, and PET/cardiometabolic biomarker × KING interactions |
| **Spatial Transcriptomics** | `13a_download_ahba_donors.py`, `13b_ahba_hippocampal_dualaxis_analysis.R`, `13c_gprofiler_enrichment.py`, `13d_figure7_ahba_transcriptomics.R`, `13e_ahba_spatial_and_lefthemi_sensitivity.R` | Six-donor AHBA (`15,714` genes, `188` samples), cell-type/disease permutations, `g:Profiler`, left-hemisphere & 3D spatial-autocorrelation sensitivities |
| **Figures & Deliverables** | `advsci_figS2_3d_dualaxis_anatomy.py`, `advsci_rebuild_main_figures_1_to_7.R`, `advsci_rebuild_supp_figures_S1_to_S7.R`, `advsci_build_supporting_excel.R`, `advsci_build_si_pdf.py`, `advsci_build_manuscript_docx.R`, `advsci_postprocess_docx.py` | Reproducible scripts for main figures, supporting figures, Supporting Data (`Tables S1–S19`), Supporting Information PDF, and manuscript formatting |

---

## Data Availability & Three-Cohort Acknowledgements

Individual-level neuroimaging, clinical, and biomarker data are **not** included in this repository and must be requested directly from the respective parent cohorts under their Data Use Agreements:
- **ADNI** (*Alzheimer’s Disease Neuroimaging Initiative*): https://adni.loni.usc.edu — Funded by the National Institute on Aging (NIH Grant U19 AG024904) and private sector contributions through the FNIH. ADNI investigators contributed to the design and implementation of ADNI and/or provided data but did not participate in the analysis or writing of this report.
- **MCSA** (*Mayo Clinic Study of Aging*): https://www.mayo.edu/research/centers-programs/alzheimers-disease-research-center/research-activities/mayo-clinic-study-aging/overview — The investigators and staff of the MCSA contributed to producing the shared data, but they did not participate in this study's design, its analyses, or the writing of this publication. The MCSA ensures only the scientific integrity of the data that it shared, but they did not review this publication and are not responsible for its content. Funded by NIH U01 AG006786, R01 AG034676, R37 AG011378, R01 AG041851, R01 NS097495, R01 AG056366, R01 AG068206, P30 AG062677, GHR Foundation, Elsie and Marvin Dekelboum Family Foundation, Liston Award, Schuler Foundation, Alexander Foundation, and Mayo Foundation for Medical Education and Research.
- **HABS-HD** (*Health and Aging Brain Study: Health Disparities*): https://apps.unthsc.edu/itr/researchers — Supported by the National Institute on Aging of the NIH under Award Numbers R01AG054073, R01AG058533, R01AG070862, P41EB015922, and U19AG078109. The content is solely the responsibility of the authors and does not necessarily represent the official views of the National Institutes of Health.
- **AHBA** (*Allen Human Brain Atlas*): Openly available via the Allen Institute for Brain Science (https://human.brain-map.org).

*For research use only. Not cleared as a clinical diagnostic device.*
