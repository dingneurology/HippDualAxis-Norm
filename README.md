# HippDualAxis-Norm (v1.0.0)

**Amyloid-negative dual-axis hippocampal normative modeling decouples tau-driven and non-Alzheimer neurodegeneration**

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

`HippDualAxis-Norm` provides the open-source **zero-training normative scoring toolkit** and full reproducible three-cohort analysis pipeline accompanying our manuscript (*Advanced Science*):

- **Scale & Uniform Segmentation**: `N = 8,497` multi-ethnic adults (`13,353` cross-sectional and longitudinal 3D T1-weighted MRI scans across **ADNI**, **MCSA**, and **HABS-HD**, ages `30–94` years; `3,006` longitudinal MRI participants; `25,961` cognitive visits), uniformly processed with **FreeSurfer v8.2.0** (`recon-all` + `segmentHA_T1.sh`).
- **Aβ-Negative Purified Reference & T2-ASHS Anchoring**: Non-Gaussian GAMLSS (`GG`/`BCT`) dual-axis reference models trained strictly in amyloid-PET-negative cognitively normal adults (`N = 3,157`, Aβ-CL `< 20` within `±12` months, including `599` aged `≥70` years) and anchored against `4,781` paired high-resolution (`0.4 × 0.4 × 2.0 mm³`) coronal T2-ASHS scans.
- **Specification-Matched Ablation**: Adding intracranial-volume (`eTIV`) scaling, Aβ-negative reference purification, and FreeSurfer v8.2.0 head–body–tail composites raises extreme (`<5th`-centile) abnormality detection in community MCI (`≥70` yr) from `20.4%` to `39.4%`.
- **Decoupled Dual-Axis Biology**:
  - **AD Tau Axis**: 2024 Alzheimer's Association Stage B (`N = 2,568`) and continuous tau-PET (`1,853` CN) localize cross-sectional early atrophy posteriorly to hippocampal tail and CA1–subiculum body, transitioning longitudinally into body-predominant active volume loss (`Body > Head > Tail`; paired within-scan LMMs across `N = 1,335` Aβ-positive adults, `3,400` scans).
  - **Non-AD Anterior Axis**: Clinical progression in pure Aβ-PET-negative CN adults (`N = 1,705`, `152` events) tracks anterior presubiculum head independently of whole hippocampus in simultaneous joint Cox models (`meta HR = 1.41, P = 0.0024, I² = 0%` vs whole hippocampus `HR = 1.08, P = 0.45`), alongside a Black-specific `p-tau217 × KING` small-vessel-disease synergy.
  - **Spatial Transcriptomics**: Six-donor Allen Human Brain Atlas (AHBA; `15,714` genes across `188` core hippocampal samples) contextualizes posterior excitatory glutamatergic (`MAPT`) versus anterior astroglial–microglial and transverse CA1–subiculum vascular–mitochondrial (`ABCC9`) niches.
- **Strict Three-Way Zero-Training LOCO Validation**: For every target cohort, both normative GAMLSS z-scores and the 11-feature `DualAxis` Ridge Cox linear predictor are trained strictly on the **other two cohorts** (zero target-cohort exposure) and audited with Harrell event-stratified bootstrap optimism correction (`B = 1,000`) and `10 × 10` repeated cross-validation:
  - **MCSA CN (5-yr, `N = 844, 83` events)**: Aβ-CL `C_corr = 0.770` → LOCO Whole `0.779` → **LOCO Frozen DualAxis `0.793`** (outperforming LOCO Whole, nested `LRT P = 0.022`).
  - **HABS-HD CN (3-yr, `N = 1,692, 261` events)**: p-tau217 `0.659` → LOCO Whole `0.669` → **LOCO Frozen DualAxis `0.676`** (`LRT P = 4.56 × 10⁻⁵`).
  - **ADNI MCI→Dementia (3-yr, `N = 388, 97` events)**: Aβ-CL `0.736` → **LOCO Whole `0.790`** (`LRT P = 4.68 × 10⁻¹²`; simulated 3-year trial sample-size reduction `38.9%–40.7%`).

---

## Quick Start: Zero-Training Scoring Toolkit (`toolkit/`)

Run the standalone CLI engine on any new FreeSurfer v8.2.0 cohort (`R >= 4.3` with `data.table`, `splines`, `gamlss.dist`, `ggplot2`):

```bash
cd toolkit

# (A) Zero-shot scoring (zero site shift) + automated dual-axis PDF report:
Rscript score_new_cohort.R \
  --input example_input_fs82.csv \
  --output demo_scored.csv \
  --report_pdf demo_report.pdf

# (B) Optional local site calibration using >= 20 local healthy controls (is_cn_calib == 1):
Rscript score_new_cohort.R \
  --input my_cohort_fs82.csv \
  --output scored_calibrated.csv \
  --calibrate_cn_col is_cn_calib
```

### Toolkit Files
- `toolkit/score_new_cohort.R` — Standalone CLI scoring engine accepting either bilateral composite volumes or raw FreeSurfer v8.2.0 `lh_`/`rh_` subfield tables.
- `toolkit/locked_gamlss_params_fs82.rds` & `.json` — Locked non-Gaussian (`GG`/`BCT`) GAMLSS parameters for 14 bilateral ROIs, 7-module Mahalanobis `D_z` inverse covariance matrix, and production 3-cohort 11-feature `DualAxis` Ridge Cox weights (`N = 4,187` CN, `653` events).
- `toolkit/locked_unilateral_params_fs82.rds` — Locked unilateral left/right GAMLSS reference parameters.
- `toolkit/example_input_fs82.csv`, `demo_scored_verified.csv`, `demo_report_verified.pdf` — Bundled 10-subject synthetic verification input and verified outputs.

---

## Repository Structure (`scripts/`)

| Stage | Script | Purpose |
| :--- | :--- | :--- |
| **Data Harmonization** | `03_feasibility_abeta_hhr_audit.py` | Three-cohort MRI QC, Aβ-PET & T2-ASHS coverage audit |
| | `04_build_harmonized_analytic_dataset.py` | Harmonizes ADNI, MCSA, and HABS-HD (`N = 8,497`, `13,353` scans) |
| **Aim 1: Normative Modeling** | `05a_aim1_gamlss_normative.R` | Non-Gaussian GAMLSS (`GG`/`BCT`), 3-cohort LOCO calibration, `D_z` & tri-ethnic equity |
| | `05b_aim1_sensitivities_hhr.R` | Ten methodological sensitivity pipelines & T2-ASHS concordance (`N = 4,781`) |
| **Aim 2: Biological Staging** | `06_aim2_at_staging_dual_tau.R` | 2024 AA 5-stage contrasts, dual-tau convergence, Hittner's Z & paired T1/T2 tests |
| **Aim 3: Variance & Longitudinal** | `07_aim3_variance_mismatch_lmm.R` | Hierarchical variance decomposition, vascular/metabolic fingerprints, mismatch & LMM/RCI |
| **Sensitivities & Defenses** | `09a_ablation_qstats_hemisphere.R` | Specification-matched 4-rung ablation, Royston-Wright Q-stats & unilateral L/R models |
| | `09b_mediation_scc_residual_equity.R` | Serial pathway mediation, SCC × A/T, post-PET residual, 3-blood panel & *APOE* ε4 MI20 |
| | `10a_tripod_calibration_zph_competing.R` | TRIPOD survival calibration, Scaled Brier IPA, IPCW attrition & Schoenfeld PH audits |
| | `10b_alternative_hypotheses_defense.R` | Stage B ventricle/fissure CSF defenses, fixed-metric ablation & language-adjusted LMMs |
| **Aim 4 & LOCO Master** | `17_clean_3cohort_pipeline_and_loco_external.R` | Strict 3-way zero-training LOCO prognosis, Harrell `B = 1,000` optimism & `10 × 10` CV, E2E zero-shot transport, simultaneous Presubiculum + Whole joint Cox, paired longitudinal regional slope contrasts (`Body > Head > Tail`), 3-cohort trial enrichment & 16-track SAGER/*APOE* ε4 audits |
| **Spatial Transcriptomics** | `13a_download_ahba_donors.py`, `13b_ahba_hippocampal_dualaxis_analysis.R`, `13c_gprofiler_enrichment.py`, `13d_figure7_ahba_transcriptomics.R`, `13e_ahba_spatial_and_lefthemi_sensitivity.R` | 6-donor AHBA (`15,714` genes, `188` samples), cell-type/CSVD permutations, `g:Profiler`, left-hemisphere & 3D spatial-autocorrelation sensitivities |
| **Figures & Deliverables** | `advsci_figS2_3d_dualaxis_anatomy.py`, `advsci_rebuild_main_figures_1_to_7.R`, `advsci_rebuild_supp_figures_S1_to_S7.R`, `advsci_build_supporting_excel.R`, `advsci_build_si_pdf.py`, `advsci_build_manuscript_docx.R`, `advsci_postprocess_docx.py` | Reproducible generation of Figures 1–7, Figures S1–S7, `Supporting_Data_S1_to_S18.xlsx`, `Supporting_Information_AdvSci.pdf`, and `Manuscript_AdvancedScience.docx` |

---

## Data Availability & Three-Cohort Acknowledgements

Individual-level neuroimaging, clinical, and biomarker data are **not** included in this repository and must be requested directly from the respective cohorts under their Data Use Agreements:
- **ADNI** (*Alzheimer’s Disease Neuroimaging Initiative*): https://adni.loni.usc.edu — Funded by the National Institute on Aging (NIH Grant U19 AG024904) and private sector contributions through the FNIH. ADNI investigators contributed to the design and implementation of ADNI and/or provided data but did not participate in the analysis or writing of this report.
- **MCSA** (*Mayo Clinic Study of Aging*): https://www.mayo.edu/research/centers-programs/alzheimers-disease-research-center/research-activities/mayo-clinic-study-aging/overview — The investigators and staff of the MCSA contributed to producing the shared data, but they did not participate in this study's design, its analyses, or the writing of this publication. Funded by NIH U01 AG006786, R01 AG034676, R37 AG011378, R01 AG041851, R01 NS097495, R01 AG056366, R01 AG068206, P30 AG062677, GHR Foundation, Elsie and Marvin Dekelboum Family Foundation, Liston Award, Schuler Foundation, Alexander Foundation, and Mayo Foundation for Medical Education and Research.
- **HABS-HD** (*Health and Aging Brain Study: Health Disparities*): https://apps.unthsc.edu/itr/researchers — Supported by the National Institute on Aging of the NIH under Award Numbers R01AG054073, R01AG058533, R01AG070862, P41EB015922, and U19AG078109. The content is solely the responsibility of the authors and does not necessarily represent the official views of the National Institutes of Health.
- **AHBA** (*Allen Human Brain Atlas*): Openly available via the Allen Institute for Brain Science (https://human.brain-map.org).

*For research use only. Not cleared as a clinical diagnostic device.*
