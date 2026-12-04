# Early Versus Deferred IV Loop Diuretic Deresuscitation After Circulatory Shock Stabilization

Reproducible Python/DuckDB code for the multi-database target trial emulation evaluating early (0–24 h) versus deferred (>24 h) intravenous loop diuretic initiation after shock stabilization across **MIMIC-IV v3.1**, **AmsterdamUMCdb v1.0.2**, and **eICU-CRD v2.0**.

## Requirements
- Python 3.10+ (tested on Python 3.13)
- Install dependencies:
  ```bash
  pip install -r requirements.txt
  ```
- Credentialed local copies of:
  - **MIMIC-IV v3.1** (PhysioNet)
  - **AmsterdamUMCdb v1.0.2** (DANS / Amsterdam UMC)
  - **eICU-CRD v2.0** (PhysioNet)

## Configuration
Set data paths via environment variables (no hardcoded local paths are used):

```bash
# Linux / macOS
export MIMIC_DIR=/path/to/mimic-iv-3.1
export AUMC_DIR=/path/to/amsterdamumcdb-1.0.2
export EICU_DIR=/path/to/eicu-crd-2.0
export WORK_DIR=./work

# Windows PowerShell
$env:MIMIC_DIR = "D:\MIMIC-IV\3.1"
$env:AUMC_DIR  = "D:\Data\AmsterdamUMCdb\1.0.2"
$env:EICU_DIR  = "D:\eicu-crd-2.0"
$env:WORK_DIR  = ".\work"
```

## End-to-End Execution Order
1. **Cohort Extraction & Common Time-Zero Alignment**
   - `python 01_mimic_extract_cohort.py` — Adult first ICU stays, exclusions, concurrent vasopressor NEE, time-proportional fluid balance, common $T_0$
   - `python 02_mimic_features_outcomes.py` — Baseline/lagged labs, vitals, sedation/weaning covariates (RASS, sedative infusions, spontaneous mode/SBT), fluid fidelity, IV KCl, ICUFD-28, K+ testing frequency, and negative control outcomes
   - `python 03_aumc_extract_cohort.py` — AmsterdamUMCdb extraction, invasive ventilation modes, common $T_0$, outcomes, K+ frequency, and negative control outcomes
   - `python 04_eicu_extract_cohort.py` — eICU-CRD extraction, vasopressor/fluid/ventilation tables, common $T_0$, outcomes, K+ frequency, and negative control outcomes
2. **Mathematical Verification & Clone-Censor-Weighting Models**
   - `python 05_verify_grace_weights.py` — Worked 6-timeline verification of continuous-time piecewise-exponential grace-period weights
   - `python 06_run_mimic_tte.py` — Primary MIMIC-IV unified 1,000-iteration bootstrap (broad cohort, invasive ventilation strata, interaction, safety, ICUFD-28, K+ surveillance checks, negative controls)
   - `python 07_run_external_tte.py` — External AmsterdamUMCdb (patient-level, B=1,000) and eICU-CRD (82-hospital cluster, B=1,000) analyses
   - `python 08_sensitivity_analyses.py` — Airway-only exclusion, eICU respiratory-care subset, K+ testing-rate-adjusted hypokalemia, and deterministic missing-outcome bounds
3. **Tables & Figures**
   - `python 09_build_tables.py` — Clinical Table 1, covariate balance, and outcome summary tables
   - `python 10_build_figures.py` — Publication-ready Figures 1–4 and eFigure 1 (PNG and PDF)

## License
Released under the MIT License (see `LICENSE`).
