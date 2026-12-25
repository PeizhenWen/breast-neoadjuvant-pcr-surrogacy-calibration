# Subtype-Calibrated Pathologic Response Surrogacy, Registry Endpoint Auditing, and Immunotherapy Restricted Mean Survival in Neoadjuvant Breast Cancer

Reproducible data-acquisition scripts, trial-family-clustered multivariate meta-regression (`metafor::rma.mv` + `clubSandwich` CR2), immunotherapy Kaplan-Meier digitization and RMST analysis (`survRM2`), Python-R cross-verification, figure-generation code, and frozen summary tables accompanying the study above. All inputs derive exclusively from open-access ClinicalTrials.gov, PubMed, FDA, and EMA public records.

## Contents

### `code/`
- `code/01_download_full_data.py`
- `code/01b_download_supplemental_rcts.py`
- `code/01c_download_more_rcts.py`
- `code/02_analyze_b17.py`
- `code/02b_r_cross_verify.R`
- `code/02c_digitize_ici_km.py`
- `code/02d_v32_a38_rmamv_and_rmst.R`
- `code/02e_v32_a38_supp_and_ledger.py`
- `code/04_make_figures.py`

### `results/`
- `results/a38_v32_rmamv_rmst_results.json`
- `results/ctgov_449_census_enriched.csv`
- `results/ctgov_poisson_dataset.csv`
- `results/fda_ema_neoadjuvant_only_v32.csv`
- `results/fda_ema_regulatory_triangulation.csv`
- `results/ici_km_digitized/IMpassion031_EFS_atezo_coords.csv`
- `results/ici_km_digitized/IMpassion031_EFS_nrisk.csv`
- `results/ici_km_digitized/IMpassion031_EFS_placebo_coords.csv`
- `results/ici_km_digitized/IMpassion031_guyot_ipd.csv`
- `results/ici_km_digitized/KEYNOTE-522_guyot_ipd.csv`
- `results/ici_km_digitized/KEYNOTE522_EFS_nrisk.csv`
- `results/ici_km_digitized/KEYNOTE522_EFS_pembro_coords.csv`
- `results/ici_km_digitized/KEYNOTE522_EFS_placebo_coords.csv`
- `results/ici_km_digitized/digitization_calibration.json`
- `results/loto_family_v32_predictions.csv`
- `results/loto_pcr_efs_predictions.csv`
- `results/master_results.json`
- `results/master_surrogacy_ledger.csv`
- `results/master_surrogacy_ledger_v32.csv`
- `results/multiverse_24_specs.csv`
- `results/multiverse_24_specs_v32.csv`
- `results/r_cross_verification.json`

### `environment/`
- `environment/manifest_sha256.json`
- `environment/python_environment.txt`
- `environment/r_session_info.txt`

## Reproduction

1. Install the Python and R dependencies recorded in `environment/python_environment.txt` and `environment/r_session_info.txt`.
2. Verify file integrity against `environment/manifest_sha256.json`.
3. Execute the data-acquisition, statistical analysis, cross-verification, and figure-generation scripts in order:

```bash
python3 code/01_download_full_data.py && python3 code/01b_download_supplemental_rcts.py && python3 code/01c_download_more_rcts.py
python3 code/02_analyze_b17.py && python3 code/02c_digitize_ici_km.py
Rscript code/02d_v32_a38_rmamv_and_rmst.R && python3 code/02e_v32_a38_supp_and_ledger.py
Rscript code/02b_r_cross_verify.R && python3 code/04_make_figures.py
```

## License

Released under the MIT License. See `LICENSE` for details.
