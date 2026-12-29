# Subtype-Calibrated Pathologic Response Surrogacy, Registry Endpoint Auditing, and Immunotherapy Restricted Mean Survival in Neoadjuvant Breast Cancer

Reproducible data-acquisition scripts, trial-family-clustered multivariate meta-regression (`metafor::rma.mv` + `clubSandwich` CR2 pointwise Satterthwaite inference), co-primary integration of NSABP B-59/GeparDouze (`k = 56`), perioperative EFS and OS Kaplan–Meier digitization and RMST analysis (`IPDfromKM` + `survRM2`), HC3 modified Poisson registry modeling, figure-generation code, and frozen summary outputs accompanying the study above. All inputs derive exclusively from open-access ClinicalTrials.gov, PubMed/PMC, US FDA, and EU EMA public records.

## Contents

### `code/`
- `code/01_download_full_data.py`, `code/01b_download_supplemental_rcts.py`, `code/01c_download_more_rcts.py`: Public ClinicalTrials.gov v2, PubMed E-utilities, FDA, and EMA data retrieval.
- `code/02_analyze_cohort.py`: Trial curation, variance provenance audit, bivariate measurement-error REML helpers, and ClinicalTrials.gov feature extraction.
- `code/02c_digitize_ici_km.py`: High-resolution pixel digitization of KEYNOTE-522 (FDA BLA 125514 Fig 46 EFS & Fig 47 OS) and IMpassion031 (Nature Medicine 2025 Fig 2a EFS & Fig 2d OS) Kaplan–Meier curves.
- `code/02d_rmamv_and_rmst.R`: Primary (`k = 55`, 48 families) and co-primary (`k = 56`, 49 families) hierarchical multivariate REML meta-regressions with pointwise Bell–McCaffrey/Satterthwaite `df(x)` CR2 inference, valid global STE bounds, intact-family LOTO cross-validation, subtype/era interactions, Eribulin-FAC P-consistent SE & GeparTrio/NATT sensitivities, and reconstructed-IPD perioperative EFS (36m) and OS (36m & 60m) RMST with bounded early-censoring stress testing.
- `code/02e_supp_and_poisson.py`: Exploratory bivariate ME-REML, 24-specification multiverse with 1,500-replicate family-cluster bootstrap CIs, HC3 robust-variance modified Poisson regressions on the 449-trial ClinicalTrials.gov subset, and `stats_ledger.json` synthesis.
- `code/02b_r_cross_verify.R`: Independent Python–R cross-verification.
- `code/04_make_figures.py`: Publication-grade vector PDF & 300-DPI PNG generation for Figures 1–3 and Supplementary Figures S1–S3 (including PRISMA 2020 flow diagram).

### `results/`
- `results/rmamv_rmst_results.json` & `results/stats_ledger.json`: Complete statistical model ledger, pointwise CR2 bands, LOTO metrics, HC3 modified Poisson aRRs, and perioperative EFS/OS RMST outputs.
- `results/master_surrogacy_ledger_locked55.csv` & `results/master_surrogacy_ledger_coprimary56.csv`: Audited 55-contrast locked and 56-contrast co-primary contrast catalogs.
- `results/loto_family_locked55_predictions.csv` & `results/loto_family_coprimary56_predictions.csv`: Trial-family LOTO cross-validation predictions.
- `results/multiverse_24_specs.csv`: 24-specification multiverse with 95% bootstrap CIs and CI-based IQWiG A10-05 grades.
- `results/ctgov_449_census_enriched.csv`, `results/ctgov_poisson_dataset.csv`, `results/ctgov_poisson_hc3_results.csv`: 449-trial pCR/RCB-mentioning ClinicalTrials.gov subset and HC3 modified Poisson adjusted risk ratios.
- `results/fda_ema_neoadjuvant_only.csv`: US FDA and EU EMA neoadjuvant regulatory chronology.
- `results/ici_km_digitized/`: Digitized EFS & OS coordinates, Number-at-Risk tables, Guyot-reconstructed IPD CSVs, and calibration metadata for KEYNOTE-522 and IMpassion031.

### `environment/`
- `environment/manifest_sha256.json`: SHA-256 checksums for all code and result files.
- `environment/python_environment.txt` & `environment/r_session_info.txt`: Recorded runtime software versions.

## Reproduction

```bash
python3 code/02c_digitize_ici_km.py
Rscript code/02d_rmamv_and_rmst.R
python3 code/02e_supp_and_poisson.py
python3 code/04_make_figures.py
```

## License

Released under the MIT License. See `LICENSE` for details.
