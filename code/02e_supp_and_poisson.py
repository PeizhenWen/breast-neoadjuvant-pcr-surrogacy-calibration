#!/usr/bin/env python3
"""
Supplementary Recompute, HC3 Modified Poisson Registry Modeling, and Master stats_ledger.json Builder:
  - Reruns exploratory bivariate measurement-error REML and 24-spec multiverse with 1,500-rep bootstrap CIs
  - Fits HC3 robust-variance Modified Poisson regressions on the 449-trial ClinicalTrials.gov subset
    (sponsor class, phase III vs II/other, post-2018 vs pre-2018) for ambiguous pCR definition,
    retrospective registration (>21 d), and >=12-month results non-posting
  - Isolates FDA/EMA neoadjuvant approvals cleanly from post-neoadjuvant rescue trials
  - Emits _WORK/stats_ledger.json (SSOT for code == text == table == fig)
"""
import importlib.util
import json
from pathlib import Path
import numpy as np
import pandas as pd
import statsmodels.api as sm
import statsmodels.formula.api as smf

ROOT = Path(".")
RES = ROOT / "results"

spec = importlib.util.spec_from_file_location("cohort", str(ROOT / "code/02_analyze_cohort.py"))
cohort = importlib.util.module_from_spec(spec)
spec.loader.exec_module(cohort)

df_all = pd.read_csv(RES / "master_surrogacy_ledger_locked55.csv")
df = df_all[df_all["included_primary_efs"] == 1].copy()
df_56 = pd.read_csv(RES / "master_surrogacy_ledger_coprimary56.csv")

with open(RES / "rmamv_rmst_results.json") as f:
    r_res = json.load(f)
with open(RES / "master_results.json") as f:
    old_mr = json.load(f)

assert not any(t.upper() in ("KATHERINE", "CREATE-X", "OLYMPIA") for t in df_56["trial_id"])
assert len(df_all) == 55 and len(df) == 55 and df["family_id"].nunique() == 48 and int(df["is_strict18"].sum()) == 18
assert len(df_56) == 56 and df_56["family_id"].nunique() == 49
assert not any(s in ("pval_null_approx", "fallback") for s in df_56["efs_se_source"].dropna())
assert not any(s in ("pval_null_approx", "fallback") for s in df_56["os_se_source"].dropna())
assert int((df_all["subtype"] == "HR+/HER2-").sum()) == 2
kn = df.loc[df["contrast_id"] == "KN522"].iloc[0]
assert int(kn["pcr_e1"]) == 494 and int(kn["pcr_n1"]) == 784 and int(kn["pcr_e0"]) == 217 and int(kn["pcr_n0"]) == 390

# 1. Exploratory Bivariate Measurement-Error REML
def run_biv(sub, xcol="log_or_pcr", sex="se_log_or_pcr", ycol="log_hr_efs", sey="se_log_hr_efs", rho=-0.35):
    s = sub.dropna(subset=[xcol, sex, ycol, sey])
    res = cohort.fit_bivariate_reml(s[xcol].values, s[sex].values, s[ycol].values, s[sey].values, rho_within=rho)
    out = {"k": int(len(s)), "n_families": int(s["family_id"].nunique())}
    for k, v in res.items():
        if k == "iqwig_grade":
            continue
        if isinstance(v, (int, float, np.floating, np.integer)):
            out[k] = round(float(v), 4) if np.isfinite(v) else None
        elif isinstance(v, (bool, str)) or v is None:
            out[k] = v
    if out.get("boundary_singular"):
        out["iqwig_exploratory_note"] = "Boundary-Singular (Interpret via primary rma.mv + CR2)"
    elif out.get("r2_trial_reml") is not None and out["r2_trial_reml"] >= 0.7225:
        out["iqwig_exploratory_note"] = "Point |r| >= 0.85 (no CI; exploratory ME-REML)"
    elif out.get("r2_trial_reml") is not None and out["r2_trial_reml"] <= 0.49:
        out["iqwig_exploratory_note"] = "Point |r| <= 0.70 (exploratory ME-REML)"
    else:
        out["iqwig_exploratory_note"] = "Intermediate point |r| (0.70-0.85; exploratory ME-REML)"
    return out

biv_res = {
    "full_55_pcr_efs": run_biv(df),
    "coprimary_56_pcr_efs": run_biv(df_56),
    "strict_18_pcr_efs": run_biv(df[df["is_strict18"] == 1]),
    "her2_pcr_efs": run_biv(df[df["subtype"] == "HER2+"]),
    "tnbc_pcr_efs": run_biv(df[df["subtype"] == "TNBC"]),
    "tnbc_12_b59_pcr_efs": run_biv(df_56[df_56["subtype"] == "TNBC"]),
    "her2neg_mixed_pcr_efs": run_biv(df[df["subtype"] == "HER2-_Mixed"]),
    "allcomer_mixed_pcr_efs": run_biv(df[df["subtype"] == "AllComer_Mixed"]),
    "full_os_pcr": run_biv(df_all, ycol="log_hr_os", sey="se_log_hr_os"),
    "full_os_efs": run_biv(df, xcol="log_hr_efs", sex="se_log_hr_efs", ycol="log_hr_os", sey="se_log_hr_os", rho=0.50),
    "rho_within_sens_0": run_biv(df, rho=0.0),
    "rho_within_sens_neg05": run_biv(df, rho=-0.50),
}

# 2. 24-Specification Multiverse with 1,500-replicate conditional family-cluster bootstrap CIs
mv_rows = []
rng_mv = np.random.default_rng(20261226)
subsets = [
    ("Primary_55_verifiable_SE", df),
    ("Primary_50_one_per_ctrl", df[df["is_primary_contrast"] == 1]),
    ("Direct_CI_51_only", df[df["efs_se_source"] == "direct_ci"]),
    ("Strict_18_EFS_ypT0isN0", df[df["is_strict18"] == 1]),
]
x_metrics = [("logOR", "log_or_pcr"), ("logRR", "log_rr_pcr"), ("delta_pCR", "delta_pcr")]
w_modes = ["ivw_reml", "sample_size"]
for sname, sdf in subsets:
    fams = sdf["family_id"].unique()
    fam_idx = [np.where(sdf["family_id"].values == f)[0] for f in fams]
    for xm_name, xcol in x_metrics:
        for wm in w_modes:
            xv = sdf[xcol].values
            yv = sdf["log_hr_efs"].values
            sev = sdf["se_log_hr_efs"].values
            nev = sdf["n_eff"].values
            fit = cohort.fit_wls_meta_reg(xv, yv, sev, n_eff=nev, weights_mode=wm)
            wv = nev.astype(float) if wm == "sample_size" else (1.0 / (sev ** 2 + fit["tau2"]))
            br2 = []
            for _ in range(1500):
                picks = rng_mv.integers(0, len(fams), size=len(fams))
                idx = np.concatenate([fam_idx[p] for p in picks])
                xb, yb, wb = xv[idx], yv[idx], wv[idx]
                mxb = np.sum(wb * xb) / np.sum(wb)
                myb = np.sum(wb * yb) / np.sum(wb)
                vx = np.sum(wb * (xb - mxb) ** 2)
                vy = np.sum(wb * (yb - myb) ** 2)
                if vx > 1e-12 and vy > 1e-12:
                    rb = np.sum(wb * (xb - mxb) * (yb - myb)) / np.sqrt(vx * vy)
                    br2.append(rb ** 2)
            r2_lo, r2_hi = [float(q) for q in np.quantile(br2, [0.025, 0.975])]
            if r2_lo >= 0.7225:
                iq_ci = "High/Strong"
            elif r2_hi <= 0.49:
                iq_ci = "Low/Weak"
            else:
                iq_ci = "Medium/Uncertain"
            mv_rows.append({
                "spec": f"{sname}__{xm_name}__{wm}",
                "subset": sname, "x_metric": xm_name, "weights": wm,
                "k": int(len(sdf)), "n_families": int(sdf["family_id"].nunique()),
                "slope": round(float(fit["slope"]), 4),
                "p_val": float(fit["p_slope"]),
                "r2": round(float(fit["r2"]), 4),
                "r2_ci_lo": round(r2_lo, 4),
                "r2_ci_hi": round(r2_hi, 4),
                "iqwig_high_point_07225": bool(fit["r2"] >= 0.7225),
                "iqwig_medium_point_049": bool(0.49 <= fit["r2"] < 0.7225),
                "iqwig_ci_grade": iq_ci,
            })
mv_df = pd.DataFrame(mv_rows)
mv_df.to_csv(RES / "multiverse_24_specs.csv", index=False)

# 3. Clean FDA/EMA Regulatory Triangulation (Neoadjuvant ONLY)
reg_old = pd.read_csv(RES / "fda_ema_regulatory_triangulation.csv")
is_post_nact = reg_old["pivotal_trial"].str.contains("KATHERINE|CREATE-X|OlympiA", case=False, na=False)
reg_neoadj = reg_old[~is_post_nact].copy()
reg_rescue_bg = reg_old[is_post_nact].copy()
p_mask = reg_neoadj["agent"].str.contains("Pertuzumab \\(Perjeta\\)", regex=True, na=False)
reg_neoadj.loc[p_mask, "fda_endpoint_basis"] = (
    "Accelerated Approval (Sep 30, 2013) evaluated on FDA-preferred tpCR (ypT0/is ypN0: 39.3% vs 21.5%, Δ +17.8% in NeoSphere; primary trial endpoint bpCR +16.8%); converted to Regular Approval on APHINITY iDFS (Dec 20, 2017)"
)
reg_neoadj.to_csv(RES / "fda_ema_neoadjuvant_only.csv", index=False)

# 4. 449-Trial ClinicalTrials.gov v2 Registry Subset & HC3 Modified Poisson Regressions
ct_df = pd.read_csv(RES / "ctgov_449_census_enriched.csv")
po_df = pd.read_csv(RES / "ctgov_poisson_dataset.csv")
assert len(ct_df) == 449 and len(po_df) == 449

m_ct = ct_df.merge(
    po_df[["nct_id", "no_results", "no_any_report", "is_phase3", "era_trans", "era_modern", "is_large"]],
    on="nct_id", how="left",
)
m_ct["post_2018"] = (m_ct["start_year"] >= 2018).astype(int)

pcr_prim_mask = ct_df["pcr_primary"] == 1
ct_exact = {
    "total_trials": 449,
    "total_enrollment_sum": int(old_mr.get("ctgov_census", {}).get("total_enrollment_sum", 152837)),
    "pcr_primary_n": int(pcr_prim_mask.sum()),
    "pcr_primary_pct": round(float(pcr_prim_mask.mean() * 100.0), 1),
    "pcr_primary_def_specified_n": int((pcr_prim_mask & (ct_df["pcr_ambiguous"] == 0)).sum()),
    "pcr_primary_def_specified_pct": round(float((ct_df.loc[pcr_prim_mask, "pcr_ambiguous"] == 0).mean() * 100.0), 1),
    "pcr_primary_def_unspecified_n": int((pcr_prim_mask & (ct_df["pcr_ambiguous"] == 1)).sum()),
    "pcr_primary_def_unspecified_pct": round(float((ct_df.loc[pcr_prim_mask, "pcr_ambiguous"] == 1).mean() * 100.0), 1),
    "non_pcr_primary_n": int((~pcr_prim_mask).sum()),
    "rcb_any_n": int((ct_df["has_rcb"] == 1).sum()),
    "rcb_any_pct": round(float((ct_df["has_rcb"] == 1).mean() * 100.0), 1),
    "rcb_prospective_n": int(((ct_df["has_rcb"] == 1) & (ct_df["retro_reg"] == 0)).sum()),
    "rcb_prospective_pct": round(float((((ct_df["has_rcb"] == 1) & (ct_df["retro_reg"] == 0)).mean()) * 100.0), 1),
    "retrospective_reg_n": int((ct_df["retro_reg"] == 1).sum()),
    "retrospective_reg_pct": round(float((ct_df["retro_reg"] == 1).mean() * 100.0), 1),
    "results_posted_n": int((ct_df["has_results"] == 1).sum()),
    "results_posted_pct": round(float((ct_df["has_results"] == 1).mean() * 100.0), 1),
    "actual_enrollment_sum": int(ct_df.loc[ct_df["enroll_type"] == "ACTUAL", "enrollment"].fillna(0).sum()),
    "estimated_enrollment_sum": int(ct_df.loc[ct_df["enroll_type"] != "ACTUAL", "enrollment"].fillna(0).sum()),
    "strict_completed_n": int((ct_df["is_strict_completed"] == 1).sum()),
    "strict_completed_results_posted_n": int(((ct_df["is_strict_completed"] == 1) & (ct_df["res_event"] == 1)).sum()),
    "strict_completed_results_posted_pct": round(float(ct_df.loc[ct_df["is_strict_completed"] == 1, "res_event"].mean() * 100.0), 1),
    "completed_elig_n": int((ct_df["is_completed_elig"] == 1).sum()),
    "completed_results_posted_n": int(((ct_df["is_completed_elig"] == 1) & (ct_df["res_event"] == 1)).sum()),
    "completed_results_posted_pct": round(float(ct_df.loc[ct_df["is_completed_elig"] == 1, "res_event"].mean() * 100.0), 1),
}

def fit_hc3_poisson(df_sub, outcome_col, predictors, model_key):
    d = df_sub.dropna(subset=[outcome_col] + predictors).copy()
    formula = f"{outcome_col} ~ " + " + ".join(predictors)
    res = smf.glm(formula=formula, data=d, family=sm.families.Poisson()).fit(cov_type="HC3")
    rows = []
    out_dict = {"n": int(len(d)), "events": int(d[outcome_col].sum()), "prevalence_pct": round(float(100.0 * d[outcome_col].mean()), 1), "terms": {}}
    for v in predictors:
        b = float(res.params[v]); se = float(res.bse[v]); p = float(res.pvalues[v])
        rr = float(np.exp(b)); lo = float(np.exp(b - 1.96 * se)); hi = float(np.exp(b + 1.96 * se))
        out_dict["terms"][v] = {"aRR": round(rr, 3), "ci_lo": round(lo, 3), "ci_hi": round(hi, 3), "p_val": float(f"{p:.4g}")}
        rows.append({"model": model_key, "outcome": outcome_col, "n": int(len(d)), "events": int(d[outcome_col].sum()),
                     "predictor": v, "aRR": round(rr, 3), "ci_lo": round(lo, 3), "ci_hi": round(hi, 3), "p_val": float(f"{p:.4g}")})
    return out_dict, rows

preds_main = ["is_industry", "is_phase3", "post_2018"]
pois_hc3 = {}
pois_rows = []
for mkey, sub_df, ycol in [
    ("ambiguous_pcr_among_pcr_primary", m_ct[m_ct["pcr_primary"] == 1], "pcr_ambiguous"),
    ("retrospective_registration_all449", m_ct, "retro_reg"),
    ("no_results_ge12m_all_eligible235", m_ct[m_ct["is_completed_elig"] == 1], "no_results"),
    ("no_results_ge12m_confirmed_completed126", m_ct[m_ct["is_strict_completed"] == 1], "no_results"),
]:
    od, rws = fit_hc3_poisson(sub_df, ycol, preds_main, mkey)
    pois_hc3[mkey] = od
    pois_rows.extend(rws)

pd.DataFrame(pois_rows).to_csv(RES / "ctgov_poisson_hc3_results.csv", index=False)

# 5. Consolidate Master stats_ledger.json
ledger = {
    "study_id": "neoadj_bc_pcr_surrogacy",
    "version": "1.0_published",
    "target_journal": "ESMO Open",
    "target_journal_if": 10.6,
    "main_display_budget": "3F+2T",
    "causal_purge": r_res["causal_purge_verified"],
    "corpus": r_res["corpus_integrity"],
    "rmamv_cr2_models": r_res["rmamv_cr2_models"],
    "era_interaction_cr2": r_res["era_interaction_cr2"],
    "subtype_interaction_cr2": r_res["subtype_interaction_cr2"],
    "strict18_diagnostics_cr2": r_res["strict18_diagnostics_cr2"],
    "loto_family_cv": r_res["loto_family_cv"],
    "loto_family_cv_coprimary56": r_res["loto_family_cv_coprimary56"],
    "ici_non_ici_reference_meta": r_res["ici_non_ici_reference_meta"],
    "ici_4rct_non_ici_residuals": r_res["ici_4rct_non_ici_residuals"],
    "ici_perioperative_rmst": r_res["ici_perioperative_rmst"],
    "bivariate_me_reml_supp": biv_res,
    "multiverse_24_supp": {
        "n_specs": int(len(mv_df)),
        "r2_min": round(float(mv_df["r2"].min()), 4),
        "r2_median": round(float(mv_df["r2"].median()), 4),
        "r2_max": round(float(mv_df["r2"].max()), 4),
        "n_below_iqwig_strong_07225": int((mv_df["r2"] < 0.7225).sum()),
        "n_below_iqwig_medium_049": int((mv_df["r2"] < 0.49).sum()),
        "iqwig_ci_high_n": int((mv_df["iqwig_ci_grade"] == "High/Strong").sum()),
        "iqwig_ci_medium_n": int((mv_df["iqwig_ci_grade"] == "Medium/Uncertain").sum()),
        "iqwig_ci_low_n": int((mv_df["iqwig_ci_grade"] == "Low/Weak").sum()),
    },
    "ctgov_449_census_supp": ct_exact,
    "ctgov_poisson_hc3_supp": pois_hc3,
    "regulatory_neoadj_count": int(len(reg_neoadj)),
    "regulatory_post_nact_background_only_trials": list(reg_rescue_bg["pivotal_trial"].unique()),
    "benchmarks_published": {
        "CTNeoBC_2014_Cortazar": {"k_trials": 12, "n_patients": 11955, "r2_efs": 0.03, "r2_os": 0.24, "pmid": "24529560"},
        "Conforti_BMJ_2021": {"k_trials": 54, "n_patients": 32611, "r2_dfs": 0.14, "r2_os": 0.08, "pmid": "34933868"},
        "Conforti_JAMAOncol_2022": {"type": "critical_analysis", "pmid": "36201176"},
        "Squifflet_JCO_2023": {"k_trials": 11, "n_patients": 3980, "r2_efs_her2": 0.23, "r2_os_her2": 0.02, "pmid": "36977286"},
        "Conforti_JCO_2025": {"k_trials": 11, "k_contrasts": 15, "n_patients": 12247, "r2_idfs_os": 0.46, "r2_pcr_os": 0.07, "pmid": "39883887"},
        "Yoshino_JNCICS_2025": {"k_trials": 8, "n_patients": 2342, "r2_efs_tnbc": 0.20, "r2_os_tnbc": 0.19, "pmid": "39992221"},
        "Conforti_CancerCell_2026": {"k_trials": 9, "n_patients": 8359, "r2_cpseg_neobioscore": [0.03, 0.24], "pmid": "42945961"},
    },
}

with open(ROOT / "results/stats_ledger.json", "w") as f:
    json.dump(ledger, f, ensure_ascii=False, indent=2)

print("=== 1.0 stats_ledger.json BUILT CLEANLY ===")
print("Multiverse 24:", json.dumps(ledger["multiverse_24_supp"]))
print("CT.gov HC3 Poisson:", json.dumps(pois_hc3, indent=2))
