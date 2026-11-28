# Multi-Modal Machine Learning, Deep Learning & Stacked Ensemble Framework for Buruli Ulcer

[![TRIPOD+AI Compliant](https://img.shields.io/badge/Reporting-TRIPOD%2BAI%20%7C%20CLAIM-00468B.svg)]()
[![Language: R](https://img.shields.io/badge/Language-R%20(%3E%3D4.3)-276DC3.svg)]()
[![Reproducible Seed](https://img.shields.io/badge/Seed-2026-AD002A.svg)]()

A reproducible, end-to-end computational pipeline in R integrating **epidemiological time-series forecasting**, **spatially blocked ensemble machine learning**, **multi-modal clinical–vision deep learning**, and **in-silico cheminformatics (QSAR)** for precision surveillance, differential triage, and therapeutic discovery in Buruli ulcer (*Mycobacterium ulcerans*).

---

## Analytical Architecture

The pipeline executes seven automated stages across four harmonized data modalities (`set.seed(2026)`):

1. **Modality 1 — Longitudinal Surveillance Forecasting (`fable` / `tsibble`):**
   - Ingests historical case series from the WHO Global Health Observatory (`BURULI_0000000001`, `BURULI_0000000002`) or local CSV overrides.
   - Fits **ARIMA** and state-space **ETS** models to generate 5-year out-of-sample case forecasts across sentinel endemic countries (`GHA`, `CIV`, `BEN`, `CMR`, `AUS`, `NGA`).

2. **Modality 2 — Geospatial Suitability & Spatial Block Cross-Validation (`sf` / `spatialsample` / `tidymodels` / `stacks`):**
   - Partitions hexagonal grid cells via 5-fold **spatial block cross-validation** to eliminate spatial autocorrelation leakage.
   - Benchmarks six base learners (**Penalized GLM**, **Random Forest**, **XGBoost**, **LightGBM**, **RBF-SVM**, and **Deep MLP**) and combines them into a non-negative LASSO **Super-Learner Stacked Ensemble**.
   - Evaluates discrimination (**AUROC** with 95% DeLong CIs, **PR-AUC**), **logistic calibration** (slope & intercept), **decision curve analysis** (net benefit), **SHAP / permutation feature attribution**, and **GAM environmental tipping points**.

3. **Modality 3 — Multi-Modal Clinical Triage & Fairness Auditing (`torch` / `luz` / `tabnet` / `magick`):**
   - Extracts 2,048-dimensional deep visual embeddings from cutaneous lesion photography via a pretrained **ResNet-50** backbone (compressed via PCA) and fuses them with structured clinical and spatial-risk covariates.
   - Trains a **PyTorch Late-Fusion Neural Network** (GELU + BatchNorm + Dropout, AdamW) alongside an **Attentive TabNet** classifier to distinguish PCR-confirmed Buruli ulcer from clinical mimics (leprosy, mycetoma, tropical ulcer, yaws).
   - Performs **Youden's $J$ threshold optimization** and stratified **age/sex algorithmic fairness auditing**.

4. **Modality 4 — Genomic & Cheminformatics QSAR Screening (`tidymodels` / `xgboost`):**
   - Trains a target-stratified **XGBoost QSAR classifier** across four validated *M. ulcerans* drug targets (`CYP450_7SH5`, `DHFR_6UWW`, `Mycolactone_PKS`, `QcrB_Complex`) to prioritize potent small-molecule inhibitors ($\text{MIC} < 2.0~\mu\text{g/mL}$).

---

## Repository & Output Structure

Running the pipeline automatically initializes the workspace and exports **20 publication-ready CSV tables** and **20 high-resolution figures (300 DPI)** formatted in a clean *Lancet*-style visual theme:

```text
├── buruli_ulcer_pipeline.R                 # Main end-to-end R script
├── data/
│   ├── 01_who_epidemiology/                # Optional local WHO surveillance CSV
│   ├── 02_spatial_hex_grids/               # Optional local spatial CSV / GPKG / SHP
│   ├── 03_clinical_lesion_images/          # Optional metadata.csv + images/ folder
│   └── 04_genomic_cheminformatics/         # Optional local bioassay CSV
└── lancet_outputs/
    ├── tables/                             # Table_01 to Table_20 (.csv) + TRIPOD+AI audit log
    └── figures/                            # Fig_01 to Fig_20 (.png, 300 DPI)
