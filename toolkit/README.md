# HippDualAxis-Norm (v1.0.0)

Standalone open-source scoring toolkit implementing the **amyloid-negative, intracranial-volume-adjusted dual-axis hippocampal subfield normative models** trained across ADNI, MCSA and HABS-HD (`N = 3,157` Aβ-negative cognitively unimpaired adults aged 30–96 yr; uniformly processed with **FreeSurfer v8.2.0** `recon-all` + `segmentHA_T1.sh`).

## Contents
- `locked_gamlss_params_fs82.rds` / `.json`: Locked non-Gaussian GAMLSS (`GG`/`BCT`) parameters for all 14 bilateral ROIs, 7-ROI Mahalanobis `D_z` inverse covariance matrix, and cross-cohort frozen 11-feature `DualAxis` Ridge Cox prognostic weights.
- `score_new_cohort.R`: Zero-training CLI scoring engine supporting both uncalibrated zero-shot scoring (`site_shift = 0`) and optional site calibration from a user-provided CN subset, plus automated individualized clinical centile reports.
- `example_input_fs82.csv`: 10-subject synthetic test dataset.

## Quick Start
```bash
Rscript score_new_cohort.R 
  --input example_input_fs82.csv 
  --output demo_scored.csv 
  --report_pdf demo_report.pdf
```

## Requirements
- R `>= 4.3` with packages: `data.table`, `splines`, `gamlss.dist`, `ggplot2`.

## Cohort Data Acknowledgements
- **ADNI**: Data used in developing the locked normative parameters were obtained from the Alzheimer’s Disease Neuroimaging Initiative (ADNI) database (`adni.loni.usc.edu`), funded by the National Institute on Aging (NIH Grant U19 AG024904) and private sector contributions through the FNIH; ADNI investigators contributed to ADNI design/data collection but did not participate in this analysis.
- **MCSA**: Data used in developing the locked normative parameters were shared by the Mayo Clinic Study of Aging (MCSA; `https://www.mayo.edu/research/centers-programs/alzheimers-disease-research-center/research-activities/mayo-clinic-study-aging/overview`). The investigators and staff of the MCSA contributed to producing the shared data, but they did not participate in this study's design, its analyses, or the writing of this publication. The MCSA ensures only the scientific integrity of the data that it shared, but they did not review this publication and not responsible for its content. Funded by NIH U01 AG006786, R01 AG034676, R37 AG011378, R01 AG041851, R01 NS097495, R01 AG056366, R01 AG068206, P30 AG062677, GHR Foundation, Elsie and Marvin Dekelboum Family Foundation, Liston Award, Schuler Foundation, Alexander Foundation, Mayo Foundation for Medical Education and Research.
- **HABS-HD** (*Health and Aging Brain Study: Health Disparities*): Supported by the National Institute on Aging of the NIH under Award Numbers R01AG054073, R01AG058533, R01AG070862, P41EB015922 and U19AG078109. The content is solely the responsibility of the authors and does not necessarily represent the official views of the National Institutes of Health.

