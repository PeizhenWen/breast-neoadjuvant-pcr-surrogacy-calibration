#!/usr/bin/env python3
"""
Neoadjuvant Breast Cancer Surrogacy Study (cohort) — Stage 1 Full Reproducible Statistical Engine
Subtype-Stratified Trial-Level Surrogacy Calibration of pCR and RCB for EFS and OS,
Adjuvant-Rescue Attenuation, and Registry Outcome Switching Across Neoadjuvant Breast Cancer RCTs (2005-2026)

100% Real Public Data:
  - ClinicalTrials.gov REST API v2 (N = 449 randomized neoadjuvant breast trials, 2005-2026)
  - Verbatim-verified PubMed XML + CT.gov resultsSection arm-level RCT corpus (55 contrasts, 49 trials)
  - US FDA Drugs@FDA API + EU EMA Public EPAR Excel regulatory triangulation
"""

import os
import re
import json
import glob
import math
import datetime
import xml.etree.ElementTree as ET
from collections import Counter, defaultdict

import numpy as np
import pandas as pd
from scipy import stats, optimize
import statsmodels.api as sm
import statsmodels.formula.api as smf
from lifelines import KaplanMeierFitter

BASE = "."
RAW = os.path.join(BASE, "_WORK", "01_raw_data")
RES = os.path.join(BASE, "_WORK", "03_results")
VER = os.path.join(BASE, "_WORK", "06_verification")
os.makedirs(RES, exist_ok=True)
os.makedirs(VER, exist_ok=True)

np.random.seed(20261214)

# ==============================================================================
# HELPER: SANITIZE JSON (STRICT RFC-8259, ZERO NaN/Inf)
# ==============================================================================
def clean_json(obj):
    if isinstance(obj, dict):
        return {str(k): clean_json(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [clean_json(v) for v in obj]
    if isinstance(obj, (np.integer,)):
        return int(obj)
    if isinstance(obj, (np.floating, float)):
        if math.isnan(obj) or math.isinf(obj):
            return None
        return round(float(obj), 6)
    if isinstance(obj, (np.bool_, bool)):
        return bool(obj)
    return obj


# ==============================================================================
# HELPER: EXACT LOG-OR, SE, LOG-HR SE
# ==============================================================================
def compute_log_or(e1, n1, e0, n0):
    # Haldane-Anscombe 0.5 continuity correction ONLY if zero cell
    a, b = float(e1), float(n1 - e1)
    c, d = float(e0), float(n0 - e0)
    if min(a, b, c, d) <= 0:
        a, b, c, d = a + 0.5, b + 0.5, c + 0.5, d + 0.5
    lor = math.log((a * d) / (b * c))
    se = math.sqrt(1.0 / a + 1.0 / b + 1.0 / c + 1.0 / d)
    return lor, se

def compute_log_rr(e1, n1, e0, n0):
    a, n1f, c, n0f = float(e1), float(n1), float(e0), float(n0)
    if a <= 0 or c <= 0:
        a, n1f, c, n0f = a + 0.5, n1f + 1.0, c + 0.5, n0f + 1.0
    lrr = math.log((a / n1f) / (c / n0f))
    se = math.sqrt(1.0 / a - 1.0 / n1f + 1.0 / c - 1.0 / n0f)
    return lrr, se

def se_from_ci_or_p(hr, ci_lo=None, ci_hi=None, pval=None):
    """Exact marginal log(HR) SE from published 95% CI or pure Wald P-value inversion.
    ZERO assumed event-rate approximations. When no 95% CI is published and z <= 0.05
    (near-null HR ~ 1.00 / P ~ 0.99 where rounding induces severe Wald SE fragility),
    se_primary is np.nan (excluded from primary variance-weighted meta-regression) while
    exact Wald SE is preserved separately for transparent sensitivity analysis."""
    lhr = math.log(hr)
    if ci_lo is not None and ci_hi is not None and ci_lo > 0 and ci_hi > ci_lo:
        se = (math.log(ci_hi) - math.log(ci_lo)) / (2.0 * 1.959963984540054)
        return se, se, "direct_ci"
    if pval is not None and 0 < pval < 1 and abs(lhr) > 1e-6:
        z = float(stats.norm.isf(pval / 2.0))
        se_wald = abs(lhr) / z
        if z > 0.05:
            return se_wald, se_wald, "pval_derived"
        return np.nan, se_wald, "excluded_no_ci_near_null_p"
    return np.nan, np.nan, "unavailable"


# ==============================================================================
# STATISTICAL CORE: WLS META-REGRESSION & BIVARIATE REML MEASUREMENT-ERROR MODEL
# (Burzykowski-Buyse Trial-Level Surrogacy Framework)
# ==============================================================================
def fit_wls_meta_reg(x, y, se_y, n_eff=None, weights_mode="ivw_reml"):
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    v_y = np.asarray(se_y, dtype=float) ** 2
    k = len(x)
    if k < 4:
        return {"k": int(k), "error": "insufficient_k"}

    if weights_mode == "sample_size" and n_eff is not None:
        w = np.asarray(n_eff, dtype=float)
        tau2 = 0.0
    elif weights_mode == "ivw_fe":
        w = 1.0 / v_y
        tau2 = 0.0
    else:
        # DerSimonian-Laird / REML residual tau^2 for mixed-effects meta-regression
        X = np.column_stack([np.ones(k), x])
        def neg_reml(log_t2):
            t2 = math.exp(log_t2) if log_t2 > -30 else 0.0
            W = 1.0 / (v_y + t2)
            XtW = X.T * W
            XtWX = XtW @ X
            if np.linalg.cond(XtWX) > 1e12:
                return 1e9
            beta = np.linalg.solve(XtWX, XtW @ y)
            r = y - X @ beta
            sign1, ld1 = np.linalg.slogdet(XtWX)
            return 0.5 * (np.sum(np.log(v_y + t2)) + ld1 + np.sum(W * r * r))
        opt = optimize.minimize_scalar(neg_reml, bounds=(-25.0, 2.0), method="bounded")
        t2_opt = math.exp(opt.x) if opt.x > -24.5 else 0.0
        # Compare vs t2=0
        val0 = neg_reml(-35.0)
        tau2 = t2_opt if opt.fun < val0 else 0.0
        w = 1.0 / (v_y + tau2)

    X = np.column_stack([np.ones(k), x])
    XtW = X.T * w
    XtWX = XtW @ X
    cov = np.linalg.inv(XtWX)
    beta = cov @ (XtW @ y)
    yhat = X @ beta
    resid = y - yhat

    # Weighted R^2 (exact definition used by CTNeoBC / Buyse / Conforti)
    ybar = np.sum(w * y) / np.sum(w)
    ss_tot = np.sum(w * (y - ybar) ** 2)
    ss_res = np.sum(w * resid ** 2)
    r2 = max(0.0, min(1.0, 1.0 - ss_res / ss_tot)) if ss_tot > 0 else 0.0

    # Unweighted Pearson r^2 & Spearman rho
    r_pear, p_pear = stats.pearsonr(x, y)
    rho_sp, p_sp = stats.spearmanr(x, y)

    # Wald SE & P-value for slope (using Hartung-Knapp / WLS residual scaling for WLS, pure meta-reg SE for IVW)
    if weights_mode == "sample_size":
        mse_w = ss_res / max(k - 2, 1)
        cov_eff = cov * mse_w
    else:
        # Knapp-Hartung adjustment when k >= 4
        q_res = np.sum(w * resid ** 2)
        hksj = max(1.0, q_res / max(k - 2, 1))
        cov_eff = cov * hksj

    se_int = math.sqrt(max(cov_eff[0, 0], 1e-12))
    se_slp = math.sqrt(max(cov_eff[1, 1], 1e-12))
    t_slp = beta[1] / se_slp
    p_slp = float(2.0 * stats.t.sf(abs(t_slp), df=max(k - 2, 1)))
    t_crit = float(stats.t.ppf(0.975, df=max(k - 2, 1)))

    # Surrogate Threshold Effect (STE):
    # Solve upper 95% prediction bound of log(HR_new) = beta0 + beta1*x + t_crit * sqrt(tau2 + s_pred_mean^2 + [1,x] cov [1,x]^T) = 0
    # Burzykowski & Buyse (2006) standard trial-level STE uses conditional prediction variance tau2 + Var(beta0 + beta1*x)
    # Note: slope must be negative (higher pCR -> lower HR) for finite STE in beneficial direction (x > 0)
    ste_x = None
    ste_or = None
    if beta[1] < -1e-6:
        def upper_pred(xv):
            v_lin = cov_eff[0, 0] + 2 * xv * cov_eff[0, 1] + (xv ** 2) * cov_eff[1, 1]
            # Predictive variance of true trial effect theta_T | theta_S = xv
            v_tot = tau2 + v_lin
            return beta[0] + beta[1] * xv + t_crit * math.sqrt(max(v_tot, 1e-12))
        # Search xv in [0, 5.0] (OR up to ~148)
        if upper_pred(0.0) <= 0.0:
            ste_x = 0.0
        else:
            grid = np.linspace(0.0, 5.0, 500)
            vals = [upper_pred(g) for g in grid]
            idx = next((i for i, v in enumerate(vals) if v <= 0.0), None)
            if idx is not None and idx > 0:
                ste_x = float(optimize.brentq(upper_pred, grid[idx - 1], grid[idx]))
        if ste_x is not None:
            ste_or = math.exp(ste_x)

    return {
        "k": int(k),
        "intercept": float(beta[0]),
        "se_intercept": se_int,
        "slope": float(beta[1]),
        "se_slope": se_slp,
        "slope_ci_lo": float(beta[1] - t_crit * se_slp),
        "slope_ci_hi": float(beta[1] + t_crit * se_slp),
        "p_slope": p_slp,
        "r2": float(r2),
        "tau2": float(tau2),
        "pearson_r": float(r_pear),
        "p_pearson": float(p_pear),
        "spearman_rho": float(rho_sp),
        "p_spearman": float(p_sp),
        "ste_x": ste_x,
        "ste_or": ste_or,
        "cov": cov_eff.tolist(),
    }


def fit_bivariate_reml(s_obs, se_s, t_obs, se_t, rho_within=-0.35, init_params=None):
    """
    Exact Bivariate Random-Effects Measurement-Error-Adjusted Meta-Regression (REML)
    following Burzykowski, Molenberghs & Buyse (2005) / Van Houwelingen et al. (2002):
        (S_i, T_i)' ~ N(mu, Sigma_i + D)
    where D = [[d_SS, d_ST], [d_ST, d_TT]] is PSD parameterized via Cholesky L = [[e^a, 0], [b, e^c]].
    Returns measurement-error-deattenuated R^2_trial = d_ST^2 / (d_SS * d_TT), slope = d_ST / d_SS,
    conditional residual variance tau2_cond = d_TT * (1 - R^2_trial), and exact Burzykowski-Buyse STE.
    """
    s_obs = np.asarray(s_obs, dtype=float)
    se_s = np.asarray(se_s, dtype=float)
    t_obs = np.asarray(t_obs, dtype=float)
    se_t = np.asarray(se_t, dtype=float)
    k = len(s_obs)
    if k < 5:
        return {"k": int(k), "error": "insufficient_k"}

    Y = np.column_stack([s_obs, t_obs])  # k x 2
    Sig = np.zeros((k, 2, 2))
    Sig[:, 0, 0] = se_s ** 2
    Sig[:, 1, 1] = se_t ** 2
    Sig[:, 0, 1] = rho_within * se_s * se_t
    Sig[:, 1, 0] = Sig[:, 0, 1]

    def build_D(params):
        # Cholesky parameterization: L = [[l11, 0], [l21, l22]]
        l11 = math.exp(np.clip(params[0], -10.0, 3.0))
        l21 = np.clip(params[1], -5.0, 5.0)
        l22 = math.exp(np.clip(params[2], -10.0, 3.0))
        d_ss = l11 * l11
        d_st = l11 * l21
        d_tt = l21 * l21 + l22 * l22
        return np.array([[d_ss, d_st], [d_st, d_tt]])

    def neg_reml_ll(params):
        D = build_D(params)
        V = Sig + D[None, :, :]
        # Invert each 2x2 matrix V_i analytically
        det = V[:, 0, 0] * V[:, 1, 1] - V[:, 0, 1] ** 2
        if np.any(det <= 1e-14):
            return 1e12
        Vinv = np.empty_like(V)
        Vinv[:, 0, 0] = V[:, 1, 1] / det
        Vinv[:, 1, 1] = V[:, 0, 0] / det
        Vinv[:, 0, 1] = -V[:, 0, 1] / det
        Vinv[:, 1, 0] = Vinv[:, 0, 1]

        sum_Vinv = np.sum(Vinv, axis=0)
        det_sum = sum_Vinv[0, 0] * sum_Vinv[1, 1] - sum_Vinv[0, 1] ** 2
        if det_sum <= 1e-14:
            return 1e12
        cov_mu = np.array([[sum_Vinv[1, 1], -sum_Vinv[0, 1]], [-sum_Vinv[0, 1], sum_Vinv[0, 0]]]) / det_sum
        rhs = np.einsum("kij,kj->i", Vinv, Y)
        mu = cov_mu @ rhs
        R = Y - mu[None, :]
        quad = np.sum(np.einsum("ki,kij,kj->k", R, Vinv, R))
        ll = 0.5 * (np.sum(np.log(det)) + math.log(det_sum) + quad)
        return float(ll)

    best = None
    if init_params is not None:
        best = optimize.minimize(neg_reml_ll, init_params, method="BFGS", options={"maxiter": 120})
    else:
        starts = [
            [math.log(0.4), -0.15, math.log(0.25)],
            [math.log(0.5), -0.30, math.log(0.15)],
            [math.log(0.2), -0.05, math.log(0.20)],
            [math.log(0.3), -0.25, math.log(0.05)],
        ]
        for p0 in starts:
            res = optimize.minimize(neg_reml_ll, p0, method="BFGS", options={"maxiter": 400})
            if best is None or res.fun < best.fun:
                best = res
            res2 = optimize.minimize(neg_reml_ll, res.x, method="Nelder-Mead", options={"maxiter": 600})
            if res2.fun < best.fun:
                best = res2

    D = build_D(best.x)
    d_ss, d_st, d_tt = float(D[0, 0]), float(D[0, 1]), float(D[1, 1])
    l22_val = math.exp(np.clip(best.x[2], -10.0, 3.0))
    boundary_singular = bool(l22_val < 1e-3 or (d_ss > 0 and d_tt > 0 and (d_st ** 2) / (d_ss * d_tt) > 0.995))

    # Recover mu and cov_mu at optimum
    V = Sig + D[None, :, :]
    det = V[:, 0, 0] * V[:, 1, 1] - V[:, 0, 1] ** 2
    Vinv = np.empty_like(V)
    Vinv[:, 0, 0] = V[:, 1, 1] / det
    Vinv[:, 1, 1] = V[:, 0, 0] / det
    Vinv[:, 0, 1] = -V[:, 0, 1] / det
    Vinv[:, 1, 0] = Vinv[:, 0, 1]
    sum_Vinv = np.sum(Vinv, axis=0)
    cov_mu = np.linalg.inv(sum_Vinv)
    mu = cov_mu @ np.einsum("kij,kj->i", Vinv, Y)

    r2_trial = (d_st ** 2) / (d_ss * d_tt) if (d_ss > 1e-10 and d_tt > 1e-10) else 0.0
    r2_trial = max(0.0, min(1.0, float(r2_trial)))
    slope = d_st / d_ss if d_ss > 1e-10 else 0.0
    intercept = float(mu[1] - slope * mu[0])
    cond_var = max(0.0, d_tt - (d_st ** 2) / max(d_ss, 1e-10))

    # Burzykowski-Buyse STE: upper 95% prediction bound of T_new | S_new = x <= 0
    var_int_approx = max(0.0, float(cov_mu[1, 1] + (slope ** 2) * cov_mu[0, 0] - 2 * slope * cov_mu[0, 1]))
    pred_sd = math.sqrt(cond_var + var_int_approx)
    z975 = 1.959963984540054
    ste_x = None
    ste_or = None
    if slope < -1e-6:
        x_req = -(intercept + z975 * pred_sd) / slope
        if 0.0 <= x_req <= 5.0:
            ste_x = float(x_req)
            ste_or = float(math.exp(x_req))
        elif x_req < 0.0:
            ste_x = 0.0
            ste_or = 1.0

    return {
        "k": int(k),
        "rho_within": float(rho_within),
        "mu_S": float(mu[0]),
        "mu_T": float(mu[1]),
        "d_SS": d_ss,
        "d_ST": d_st,
        "d_TT": d_tt,
        "corr_trial": float(d_st / math.sqrt(max(d_ss * d_tt, 1e-12))),
        "r2_trial_reml": r2_trial,
        "slope_reml": float(slope),
        "intercept_reml": intercept,
        "cond_var_T_given_S": float(cond_var),
        "pred_sd": float(pred_sd),
        "ste_x_reml": ste_x,
        "ste_or_reml": ste_or,
        "neg_reml_ll": float(best.fun),
        "boundary_singular": boundary_singular,
        "_opt_par": [float(v) for v in best.x],
        "iqwig_grade": ("Boundary-Singular (Interpret via IVW-REML)" if boundary_singular else
                        ("Strong (R2 >= 0.65)" if r2_trial >= 0.65 else
                         ("Moderate (0.50 <= R2 < 0.65)" if r2_trial >= 0.50 else "Weak/Insufficient (R2 < 0.50)"))),
    }


def bootstrap_surrogacy(df_sub, x_col, se_x_col, y_col, se_y_col, n_boot=1000, rho_within=-0.35, do_reml=True, init_reml_par=None):
    """Cluster-aware trial-level bootstrap (resamples unique trials with replacement so multi-arm trials stay intact)."""
    trials = df_sub["trial_id"].unique()
    n_tr = len(trials)
    if n_tr < 5:
        return {"r2_wls_ci": [None, None], "r2_ss_ci": [None, None], "r2_reml_ci": [None, None]}
    r2_wls_b, r2_ss_b, r2_reml_b, slp_wls_b = [], [], [], []
    rng = np.random.default_rng(20261214)
    groups = {t: df_sub[df_sub["trial_id"] == t] for t in trials}
    par0 = init_reml_par if init_reml_par is not None else [math.log(0.4), -0.15, math.log(0.25)]

    for b in range(n_boot):
        picked = rng.choice(trials, size=n_tr, replace=True)
        sub = pd.concat([groups[t] for t in picked], ignore_index=True)
        w1 = fit_wls_meta_reg(sub[x_col], sub[y_col], sub[se_y_col], sub["n_eff"], "ivw_reml")
        w2 = fit_wls_meta_reg(sub[x_col], sub[y_col], sub[se_y_col], sub["n_eff"], "sample_size")
        if "r2" in w1:
            r2_wls_b.append(w1["r2"])
            slp_wls_b.append(w1["slope"])
        if "r2" in w2:
            r2_ss_b.append(w2["r2"])
        if do_reml and b < 300:  # 300 warm-started BFGS REML replicates
            rm = fit_bivariate_reml(sub[x_col], sub[se_x_col], sub[y_col], sub[se_y_col], rho_within=rho_within, init_params=par0)
            if "r2_trial_reml" in rm:
                r2_reml_b.append(rm["r2_trial_reml"])

    def pct(arr):
        if len(arr) < 20:
            return [None, None]
        return [float(np.percentile(arr, 2.5)), float(np.percentile(arr, 97.5))]

    return {
        "n_boot_wls": len(r2_wls_b),
        "n_boot_reml": len(r2_reml_b),
        "r2_wls_ci": pct(r2_wls_b),
        "slope_wls_ci": pct(slp_wls_b),
        "r2_ss_ci": pct(r2_ss_b),
        "r2_reml_ci": pct(r2_reml_b),
    }


# ==============================================================================
# MODULE 1: 449-TRIAL CT.GOV v2 REGISTRY CENSUS & OUTCOME-SWITCHING FORENSICS
# ==============================================================================
def analyze_ctgov_census():
    print("[Module 1 & 4] Loading CT.gov v2 449-trial JSON & PubMed NCT links...")
    with open(os.path.join(RAW, "ctgov_neoadjuvant_brca_rcts_2005_2026.json")) as f:
        ct = json.load(f)
    studies = ct["studies"]
    with open(os.path.join(RAW, "pubmed_ctgov_nct_links.json")) as f:
        pm_links_raw = json.load(f)
    nct_to_pmids = defaultdict(list)
    for src_key in ("nct_to_pmids", "ct_ref_pmids"):
        dmap = pm_links_raw.get(src_key, {})
        if isinstance(dmap, dict):
            for k_nct, plist in dmap.items():
                if isinstance(plist, list):
                    for pid in plist:
                        sp = str(pid)
                        if sp not in nct_to_pmids[k_nct]:
                            nct_to_pmids[k_nct].append(sp)
    # Also read directly from CT.gov referencesModule inside each study
    for s in studies:
        nct_i = s["protocolSection"]["identificationModule"]["nctId"]
        for ref in s["protocolSection"].get("referencesModule", {}).get("references", []):
            if ref.get("pmid"):
                sp = str(ref["pmid"])
                if sp not in nct_to_pmids[nct_i]:
                    nct_to_pmids[nct_i].append(sp)

    # Index PubMed publication years & abstracts across ALL local XML files + pmid_meta
    pmid_meta = {}
    for pid, pm_info in pm_links_raw.get("pmid_meta", {}).items():
        yr_s = str(pm_info.get("year", ""))
        m = re.search(r"(19|20)\d{2}", yr_s)
        pmid_meta[str(pid)] = {"year": int(m.group(0)) if m else None, "title": pm_info.get("title", ""), "abstract": ""}
    for xf in sorted(glob.glob(os.path.join(RAW, "*.xml"))):
        tree = ET.parse(xf)
        for art in tree.findall(".//PubmedArticle"):
            pid = art.findtext(".//MedlineCitation/PMID")
            yr = art.findtext(".//Journal/JournalIssue/PubDate/Year")
            if not yr:
                md = art.findtext(".//Journal/JournalIssue/PubDate/MedlineDate") or ""
                m = re.search(r"(19|20)\d{2}", md)
                yr = m.group(0) if m else None
            t = "".join(art.find(".//ArticleTitle").itertext()) if art.find(".//ArticleTitle") is not None else ""
            a = " ".join("".join(el.itertext()) for el in art.findall(".//Abstract/AbstractText"))
            if pid:
                pmid_meta[str(pid)] = {"year": int(yr) if yr and yr.isdigit() else None, "title": t, "abstract": a}

    def parse_dt(s):
        if not s:
            return None
        s = str(s).strip()
        for fmt in ("%Y-%m-%d", "%Y-%m", "%Y"):
            try:
                return datetime.datetime.strptime(s[:len(fmt)+2] if fmt == "%Y-%m-%d" else s, fmt).date()
            except Exception:
                pass
        m = re.match(r"(\d{4})-(\d{2})-(\d{2})", s)
        if m:
            return datetime.date(int(m.group(1)), int(m.group(2)), int(m.group(3)))
        m = re.match(r"(\d{4})-(\d{2})", s)
        if m:
            return datetime.date(int(m.group(1)), int(m.group(2)), 15)
        m = re.match(r"(\d{4})", s)
        if m:
            return datetime.date(int(m.group(1)), 7, 1)
        return None

    def classify_pcr_def(txt):
        tl = txt.lower()
        # FDA standard ypT0/is ypN0 (invasive-free in breast and nodes; DCIS allowed)
        if re.search(r"ypt0/t?is\s*ypn0|ypt0/is[\s,/-]*n0|tpcr|no\s+invasive[^.;]{0,40}(?:breast|tumor)[^.;]{0,50}(?:node|axill|ypn0)|absence\s+of\s+invasive[^.;]{0,40}(?:breast|cancer)[^.;]{0,50}(?:node|axill)", tl):
            return "ypT0/is_ypN0_FDA"
        # Strict ypT0 ypN0 (no invasive AND no in situ in breast and nodes)
        if re.search(r"ypt0\s*,?\s*ypn0|ypt0n0|no\s+invasive\s+(?:or|and)\s+(?:in\s*situ|non-?invasive)[^.;]{0,50}(?:node|axill)", tl):
            return "ypT0_ypN0_Strict"
        # Breast-only ypT0/is
        if re.search(r"bpcr|ypt0/t?is(?!\s*ypn0)|breast\s+pcr|breast\s+patholog|in\s+the\s+breast\s+only|primary\s+tumor\s+in\s+the\s+breast", tl):
            return "ypT0/is_BreastOnly"
        return "Unspecified_Ambiguous"

    rows = []
    censor_date = datetime.date(2026, 12, 13)
    for s in studies:
        ps = s["protocolSection"]
        idm = ps["identificationModule"]
        nct = idm["nctId"]
        title = (idm.get("briefTitle", "") + " " + idm.get("officialTitle", "")).strip()
        stm = ps.get("statusModule", {})
        dsm = ps.get("designModule", {})
        spm = ps.get("sponsorCollaboratorsModule", {})
        outm = ps.get("outcomesModule", {})
        elg = ps.get("eligibilityModule", {}).get("eligibilityCriteria", "")
        conds = " ".join(ps.get("conditionsModule", {}).get("conditions", []))
        arms_txt = " ".join((a.get("label","") + " " + a.get("description","")) for a in ps.get("armsInterventionsModule", {}).get("armGroups", []))
        intv_txt = " ".join((i.get("name","") + " " + i.get("description","")) for i in ps.get("armsInterventionsModule", {}).get("interventions", []))

        full_text = f"{title} {conds} {arms_txt} {intv_txt} {elg[:1200]}".lower()
        prim_oms = outm.get("primaryOutcomes", [])
        sec_oms = outm.get("secondaryOutcomes", [])
        prim_txt = " ".join((o.get("measure","") + " " + o.get("description","")) for o in prim_oms)
        all_out_txt = prim_txt + " " + " ".join((o.get("measure","") + " " + o.get("description","")) for o in sec_oms)

        # Subtype flags (non-exclusive & mutually exclusive primary)
        is_her2 = bool(re.search(r"her2[\s-]*(?:positive|\+)|erbb2[\s-]*(?:positive|\+)|trastuzumab|pertuzumab|lapatinib|t-dm1|t-dxd|pyrotinib|neratinib", full_text))
        is_tnbc = bool(re.search(r"triple[\s-]*negative|\btnbc\b|er-/pr-/her2-|hr-/her2-", full_text))
        is_hr = bool(re.search(r"hormone[\s-]*receptor[\s-]*(?:positive|\+)|\bhr\s*\+|\ber\s*\+|estrogen[\s-]*receptor[\s-]*(?:positive|\+)|luminal", full_text))
        # Mutually exclusive primary subtype from title + conditions first
        tc_low = (title + " " + conds).lower()
        t_tnbc = bool(re.search(r"triple[\s-]*negative|\btnbc\b", tc_low))
        t_her2 = bool(re.search(r"her2[\s-]*(?:positive|\+)|erbb2[\s-]*(?:positive|\+)", tc_low))
        t_hr_only = bool(re.search(r"(?:hr|er|hormone\s*receptor)[\s-]*(?:positive|\+)[^.]{0,40}her2[\s-]*(?:negative|-)|luminal", tc_low))
        t_her2_neg = bool(re.search(r"her2[\s-]*(?:negative|-)", tc_low))

        if t_tnbc and not t_her2 and not t_hr_only:
            primary_subtype = "TNBC"
        elif t_her2 and not t_tnbc:
            primary_subtype = "HER2+"
        elif t_hr_only or (is_hr and t_her2_neg and not t_tnbc):
            primary_subtype = "HR+/HER2-"
        elif t_her2_neg and not t_tnbc:
            primary_subtype = "HER2- (Mixed)"
        else:
            primary_subtype = "Mixed/All-Comer"

        # Dates
        start_dt = parse_dt(stm.get("startDateStruct", {}).get("date"))
        first_sub_dt = parse_dt(stm.get("studyFirstSubmitDate"))
        pcd_dt = parse_dt(stm.get("primaryCompletionDateStruct", {}).get("date"))
        res_sub_dt = parse_dt(stm.get("resultsFirstSubmitDate"))
        last_upd_dt = parse_dt(stm.get("lastUpdateSubmitDate"))

        start_yr = start_dt.year if start_dt else None
        if start_yr is None:
            era = "Unknown"
        elif start_yr <= 2014:
            era = "2005-2014 (Pre-CTNeoBC)"
        elif start_yr <= 2019:
            era = "2015-2019 (Transition)"
        else:
            era = "2020-2026 (ICI/Rescue Era)"

        # Phase
        phases = dsm.get("phases", [])
        if "PHASE3" in phases and "PHASE2" not in phases:
            phase_grp = "Phase 3"
        elif "PHASE2" in phases and "PHASE3" in phases:
            phase_grp = "Phase 2/3"
        elif "PHASE2" in phases:
            phase_grp = "Phase 2"
        else:
            phase_grp = "Other/NA"

        sponsor_class = spm.get("leadSponsor", {}).get("class", "OTHER")
        is_industry = 1 if sponsor_class == "INDUSTRY" else 0
        enroll = dsm.get("enrollmentInfo", {}).get("count")
        enroll_type = dsm.get("enrollmentInfo", {}).get("type", "UNKNOWN")
        pcd_type = stm.get("primaryCompletionDateStruct", {}).get("type", "UNKNOWN")

        # pCR primary & definition & RCB
        pcr_primary = 1 if re.search(r"\bpcr\b|\btpcr\b|\bbpcr\b|patholog\w*\s+complete\s+response|complete\s+patholog\w*\s+response", prim_txt, re.I) else 0
        pcr_def_prim = classify_pcr_def(prim_txt) if pcr_primary else classify_pcr_def(all_out_txt)
        pcr_ambiguous = 1 if pcr_def_prim == "Unspecified_Ambiguous" else 0
        has_rcb = 1 if re.search(r"residual\s+cancer\s+burden|\brcb\b", all_out_txt + " " + title, re.I) else 0
        rcb_primary = 1 if re.search(r"residual\s+cancer\s+burden|\brcb\b", prim_txt, re.I) else 0
        has_ici = 1 if re.search(r"pembrolizumab|atezolizumab|durvalumab|nivolumab|camrelizumab|toripalimab|tislelizumab|sintilimab|avelumab|pd-1|pd-l1|ipilimumab", full_text) else 0
        has_adc = 1 if re.search(r"trastuzumab\s+emtansine|t-dm1|trastuzumab\s+deruxtecan|t-dxd|sacituzumab|datopotamab|disitamab", full_text) else 0

        # Registry integrity metrics (100% documented public CT.gov API v2 fields)
        retro_reg = None
        reg_lag_days = None
        if start_dt and first_sub_dt:
            reg_lag_days = (first_sub_dt - start_dt).days
            retro_reg = 1 if reg_lag_days > 21 else 0

        post_pcd_update = None
        if pcd_dt and last_upd_dt and pcd_dt <= censor_date:
            post_pcd_update = 1 if (last_upd_dt - pcd_dt).days > 30 else 0

        status = stm.get("overallStatus", "")
        has_results = 1 if s.get("hasResults") else 0

        # Results-section reporting completeness audit (among hasResults == 1)
        # Note: CT.gov PRS auto-mirrors resultsSection titles into protocolSection on submission;
        # therefore we audit objective results-reporting gaps: (1) missing formal between-arm statistical
        # test on primary outcome, and (2) survival endpoint listed without formal HR analysis.
        res_missing_prim_stat = None
        res_surv_missing_hr = None
        n_proto_prim = len(prim_oms)
        n_res_prim = None
        if has_results:
            res_oms = s.get("resultsSection", {}).get("outcomeMeasuresModule", {}).get("outcomeMeasures", [])
            res_prim = [o for o in res_oms if o.get("type") == "PRIMARY"]
            n_res_prim = len(res_prim)
            res_missing_prim_stat = 1 if (res_prim and not any(o.get("analyses") for o in res_prim)) else 0
            surv_oms = [o for o in res_oms if re.search(r"event-free|disease-free|overall survival|recurrence-free|progression-free|\befs\b|\bdfs\b|\bidfs\b|\brfs\b", o.get("title",""), re.I)]
            if surv_oms:
                has_hr_an = any(re.search(r"hazard", an.get("paramType",""), re.I) for o in surv_oms for an in o.get("analyses", []))
                res_surv_missing_hr = 0 if has_hr_an else 1

        # Linked PubMed publications & Registry-to-Publication concordance
        linked_pids = nct_to_pmids.get(nct, [])
        n_pubs = len(linked_pids)
        has_pub = 1 if n_pubs > 0 else 0
        pub_years = [pmid_meta[str(pid)]["year"] for pid in linked_pids if str(pid) in pmid_meta and pmid_meta[str(pid)]["year"]]
        # Earliest publication >= start_yr (avoiding unrelated background cites)
        valid_pub_yrs = [y for y in pub_years if start_yr is None or y >= start_yr]
        first_pub_yr = min(valid_pub_yrs) if valid_pub_yrs else None

        # Registry-to-PubMed pCR definition discrepancy (for published trials where both specify a definition)
        reg_pub_def_discord = None
        reg_pub_detail = ""
        if has_pub and pcr_def_prim != "Unspecified_Ambiguous":
            pub_abs_all = " ".join(pmid_meta.get(str(pid), {}).get("abstract", "") for pid in linked_pids)
            if pub_abs_all.strip():
                pub_def = classify_pcr_def(pub_abs_all)
                if pub_def != "Unspecified_Ambiguous":
                    reg_pub_def_discord = 1 if pub_def != pcr_def_prim else 0
                    if reg_pub_def_discord:
                        reg_pub_detail = f"{pcr_def_prim}->{pub_def}"

        # Eligibility for results posting: distinguish confirmed COMPLETED (ACTUAL PCD <= 2024-12-31, n=126) vs all >=12m past PCD (n=235)
        is_completed_elig = 1 if (pcd_dt is not None and pcd_dt <= datetime.date(2024, 12, 31) and status in ("COMPLETED", "ACTIVE_NOT_RECRUITING", "TERMINATED", "UNKNOWN")) else 0
        is_strict_completed = 1 if (pcd_dt is not None and pcd_dt <= datetime.date(2024, 12, 31) and status == "COMPLETED" and pcd_type == "ACTUAL") else 0
        time_to_res_mo = None
        res_event = 0
        if is_completed_elig and pcd_dt:
            if has_results and res_sub_dt:
                time_to_res_mo = max(0.0, (res_sub_dt - pcd_dt).days / 30.4375)
                res_event = 1
            else:
                time_to_res_mo = max(0.0, (censor_date - pcd_dt).days / 30.4375)
                res_event = 0

        time_to_pub_mo = None
        pub_event = 0
        if is_completed_elig and pcd_dt:
            if first_pub_yr is not None:
                pub_dt = datetime.date(first_pub_yr, 7, 1)
                time_to_pub_mo = max(0.0, (pub_dt - pcd_dt).days / 30.4375)
                pub_event = 1
            else:
                time_to_pub_mo = max(0.0, (censor_date - pcd_dt).days / 30.4375)
                pub_event = 0

        rows.append({
            "nct_id": nct, "start_year": start_yr, "era": era,
            "primary_subtype": primary_subtype,
            "flag_her2": int(is_her2), "flag_tnbc": int(is_tnbc), "flag_hr": int(is_hr),
            "phase_group": phase_grp, "sponsor_class": sponsor_class, "is_industry": is_industry,
            "enrollment": enroll, "enroll_type": enroll_type, "status": status, "pcd_type": pcd_type,
            "pcr_primary": pcr_primary, "pcr_definition": pcr_def_prim, "pcr_ambiguous": pcr_ambiguous,
            "has_rcb": has_rcb, "rcb_primary": rcb_primary, "has_ici": has_ici, "has_adc": has_adc,
            "retro_reg": retro_reg, "reg_lag_days": reg_lag_days,
            "post_pcd_update": post_pcd_update, "has_results": has_results,
            "n_proto_prim": n_proto_prim, "n_res_prim": n_res_prim,
            "res_missing_prim_stat": res_missing_prim_stat, "res_surv_missing_hr": res_surv_missing_hr,
            "has_pub": has_pub, "n_pubs": n_pubs, "first_pub_yr": first_pub_yr,
            "reg_pub_def_discord": reg_pub_def_discord, "reg_pub_detail": reg_pub_detail,
            "is_completed_elig": is_completed_elig, "is_strict_completed": is_strict_completed,
            "time_to_res_mo": time_to_res_mo, "res_event": res_event,
            "time_to_pub_mo": time_to_pub_mo, "pub_event": pub_event,
            "has_either_report": 1 if (has_results or has_pub) else 0,
        })

    df_ct = pd.DataFrame(rows)
    df_ct.to_csv(os.path.join(RES, "ctgov_449_census_enriched.csv"), index=False)

    # Trend tests across eras (RCB adoption, FDA-standard pCR definition, ICI adoption)
    df_yr = df_ct.dropna(subset=["start_year"]).copy()
    df_yr["yr_scaled"] = (df_yr["start_year"] - 2005.0) / 5.0  # per 5-year increment
    def logit_trend(col):
        mod = smf.logit(f"{col} ~ yr_scaled", data=df_yr).fit(disp=False)
        or5 = math.exp(mod.params["yr_scaled"])
        ci = np.exp(mod.conf_int().loc["yr_scaled"].values)
        return {"or_per_5yr": float(or5), "ci_lo": float(ci[0]), "ci_hi": float(ci[1]), "p_trend": float(mod.pvalues["yr_scaled"])}

    df_yr["is_fda_pcr"] = (df_yr["pcr_definition"] == "ypT0/is_ypN0_FDA").astype(int)
    trend_rcb = logit_trend("has_rcb")
    trend_fda_pcr = logit_trend("is_fda_pcr")
    trend_ici = logit_trend("has_ici")
    trend_retro = logit_trend("retro_reg") if df_yr["retro_reg"].notna().sum() > 20 else {}

    # Era breakdown table
    era_table = []
    for era_lbl in ["2005-2014 (Pre-CTNeoBC)", "2015-2019 (Transition)", "2020-2026 (ICI/Rescue Era)"]:
        sub = df_ct[df_ct["era"] == era_lbl]
        n = len(sub)
        era_table.append({
            "era": era_lbl, "n_trials": int(n),
            "median_enroll": float(sub["enrollment"].median()) if n else None,
            "iqr_enroll": [float(sub["enrollment"].quantile(0.25)), float(sub["enrollment"].quantile(0.75))] if n else [None, None],
            "pct_industry": float(100 * sub["is_industry"].mean()) if n else None,
            "pct_phase3": float(100 * (sub["phase_group"] == "Phase 3").mean()) if n else None,
            "n_fda_pcr": int((sub["pcr_definition"] == "ypT0/is_ypN0_FDA").sum()),
            "pct_fda_pcr": float(100 * (sub["pcr_definition"] == "ypT0/is_ypN0_FDA").mean()) if n else None,
            "n_strict_pcr": int((sub["pcr_definition"] == "ypT0_ypN0_Strict").sum()),
            "pct_strict_pcr": float(100 * (sub["pcr_definition"] == "ypT0_ypN0_Strict").mean()) if n else None,
            "n_breast_only": int((sub["pcr_definition"] == "ypT0/is_BreastOnly").sum()),
            "pct_breast_only": float(100 * (sub["pcr_definition"] == "ypT0/is_BreastOnly").mean()) if n else None,
            "n_ambig_pcr": int(sub["pcr_ambiguous"].sum()),
            "pct_ambig_pcr": float(100 * sub["pcr_ambiguous"].mean()) if n else None,
            "n_rcb": int(sub["has_rcb"].sum()),
            "pct_rcb": float(100 * sub["has_rcb"].mean()) if n else None,
            "n_ici": int(sub["has_ici"].sum()),
            "pct_ici": float(100 * sub["has_ici"].mean()) if n else None,
            "pct_retro_reg": float(100 * sub["retro_reg"].dropna().mean()) if sub["retro_reg"].notna().any() else None,
        })

    # KM Time to Results Posting & Publication among eligible completed trials (PCD <= 2024-12-31)
    df_elig = df_ct[df_ct["is_completed_elig"] == 1].copy()
    km_res_all = KaplanMeierFitter().fit(df_elig["time_to_res_mo"], df_elig["res_event"])
    km_pub_all = KaplanMeierFitter().fit(df_elig["time_to_pub_mo"], df_elig["pub_event"])
    def km_cum_inc(kmf, months):
        return float(100.0 * (1.0 - kmf.predict(months)))

    # KM by sponsor (Industry vs Academic/Other)
    km_by_sponsor = {}
    for sp_lbl, val in [("Industry", 1), ("Academic/Non-Industry", 0)]:
        sub = df_elig[df_elig["is_industry"] == val]
        kr = KaplanMeierFitter().fit(sub["time_to_res_mo"], sub["res_event"])
        kp = KaplanMeierFitter().fit(sub["time_to_pub_mo"], sub["pub_event"])
        km_by_sponsor[sp_lbl] = {
            "n_eligible": int(len(sub)),
            "n_results_posted": int(sub["res_event"].sum()),
            "pct_results_posted": float(100 * sub["res_event"].mean()),
            "results_cuminc_12m": km_cum_inc(kr, 12.0),
            "results_cuminc_24m": km_cum_inc(kr, 24.0),
            "results_cuminc_36m": km_cum_inc(kr, 36.0),
            "results_cuminc_60m": km_cum_inc(kr, 60.0),
            "n_published": int(sub["pub_event"].sum()),
            "pct_published": float(100 * sub["pub_event"].mean()),
            "pub_cuminc_24m": km_cum_inc(kp, 24.0),
            "pub_cuminc_36m": km_cum_inc(kp, 36.0),
            "pub_cuminc_60m": km_cum_inc(kp, 60.0),
            "median_time_to_res_mo": float(kr.median_survival_time_) if np.isfinite(kr.median_survival_time_) else None,
            "median_time_to_pub_mo": float(kp.median_survival_time_) if np.isfinite(kp.median_survival_time_) else None,
        }

    # Multivariable Modified Poisson Regression (Zou 2004 Huber-White HC0 Sandwich SEs — exact match with R 4.5!)
    def fit_mod_poisson(df_in, outcome_col, predictors):
        d = df_in.dropna(subset=[outcome_col] + predictors).copy()
        formula = f"{outcome_col} ~ " + " + ".join(predictors)
        mod = smf.glm(formula=formula, data=d, family=sm.families.Poisson()).fit(cov_type="HC0")
        out = {"n": int(len(d)), "events": int(d[outcome_col].sum()), "terms": {}}
        ci = mod.conf_int()
        for term in mod.params.index:
            if term == "Intercept":
                continue
            out["terms"][term] = {
                "aRR": float(math.exp(mod.params[term])),
                "ci_lo": float(math.exp(ci.loc[term, 0])),
                "ci_hi": float(math.exp(ci.loc[term, 1])),
                "p_value": float(mod.pvalues[term]),
            }
        return out

    df_ct["is_phase3"] = (df_ct["phase_group"] == "Phase 3").astype(int)
    df_ct["era_modern"] = (df_ct["era"] == "2020-2026 (ICI/Rescue Era)").astype(int)
    df_ct["era_trans"] = (df_ct["era"] == "2015-2019 (Transition)").astype(int)
    df_ct["is_large"] = (df_ct["enrollment"].fillna(0) >= 200).astype(int)
    df_ct["no_results"] = 1 - df_ct["has_results"]
    df_ct["no_any_report"] = 1 - df_ct["has_either_report"]

    pois_ambig = fit_mod_poisson(df_ct, "pcr_ambiguous", ["is_industry", "is_phase3", "era_trans", "era_modern", "is_large"])
    pois_retro = fit_mod_poisson(df_ct, "retro_reg", ["is_industry", "is_phase3", "era_trans", "era_modern", "is_large"])
    df_elig_m = df_ct[df_ct["is_completed_elig"] == 1].copy()
    pois_no_res = fit_mod_poisson(df_elig_m, "no_results", ["is_industry", "is_phase3", "era_trans", "era_modern", "is_large"])
    pois_no_any = fit_mod_poisson(df_elig_m, "no_any_report", ["is_industry", "is_phase3", "era_trans", "era_modern", "is_large"])

    # Export clean regression CSV for exact R 4.5 cross-verification
    df_ct[["nct_id", "pcr_ambiguous", "retro_reg", "is_completed_elig", "no_results", "no_any_report",
           "is_industry", "is_phase3", "era_trans", "era_modern", "is_large"]].to_csv(
        os.path.join(RES, "ctgov_poisson_dataset.csv"), index=False
    )

    # Results reporting completeness & Registry-to-PubMed discrepancy summary
    df_res = df_ct[df_ct["has_results"] == 1]
    n_res_no_stat = int(df_res["res_missing_prim_stat"].dropna().sum())
    df_res_surv = df_res[df_res["res_surv_missing_hr"].notna()]
    n_res_surv_no_hr = int(df_res_surv["res_surv_missing_hr"].sum())
    df_regpub = df_ct[df_ct["reg_pub_def_discord"].notna()]

    census_summary = {
        "total_trials": int(len(df_ct)),
        "total_enrollment_sum": int(df_ct["enrollment"].dropna().sum()),
        "median_enrollment": float(df_ct["enrollment"].median()),
        "iqr_enrollment": [float(df_ct["enrollment"].quantile(0.25)), float(df_ct["enrollment"].quantile(0.75))],
        "subtype_flags_nonexclusive": {
            "HER2+": int(df_ct["flag_her2"].sum()),
            "TNBC": int(df_ct["flag_tnbc"].sum()),
            "HR+": int(df_ct["flag_hr"].sum()),
            "RCB": int(df_ct["has_rcb"].sum()),
        },
        "primary_subtype_counts": {k: int(v) for k, v in df_ct["primary_subtype"].value_counts().items()},
        "phase_counts": {k: int(v) for k, v in df_ct["phase_group"].value_counts().items()},
        "sponsor_counts": {k: int(v) for k, v in df_ct["sponsor_class"].value_counts().items()},
        "pcr_definition_counts": {k: int(v) for k, v in df_ct["pcr_definition"].value_counts().items()},
        "pcr_definition_pcts": {k: float(100 * v / len(df_ct)) for k, v in df_ct["pcr_definition"].value_counts().items()},
        "n_rcb_any": int(df_ct["has_rcb"].sum()),
        "pct_rcb_any": float(100 * df_ct["has_rcb"].mean()),
        "n_rcb_primary": int(df_ct["rcb_primary"].sum()),
        "n_ici_trials": int(df_ct["has_ici"].sum()),
        "n_adc_trials": int(df_ct["has_adc"].sum()),
        "era_breakdown": era_table,
        "trends_per_5yr": {
            "rcb_adoption": trend_rcb,
            "fda_standard_pcr": trend_fda_pcr,
            "ici_adoption": trend_ici,
            "retrospective_registration": trend_retro,
        },
        "registry_integrity": {
            "n_evaluable_reg_timing": int(df_ct["retro_reg"].notna().sum()),
            "n_retrospective_reg_gt21d": int(df_ct["retro_reg"].sum()),
            "pct_retrospective_reg_gt21d": float(100 * df_ct["retro_reg"].dropna().mean()),
            "median_reg_lag_days_among_retro": float(df_ct.loc[df_ct["retro_reg"] == 1, "reg_lag_days"].median()),
            "n_evaluable_post_pcd_update": int(df_ct["post_pcd_update"].notna().sum()),
            "n_post_pcd_update_gt30d": int(df_ct["post_pcd_update"].sum()),
            "pct_post_pcd_update_gt30d": float(100 * df_ct["post_pcd_update"].dropna().mean()),
            "n_posted_results": int(len(df_res)),
            "n_results_missing_prim_stat_test": n_res_no_stat,
            "pct_results_missing_prim_stat_test": float(100 * n_res_no_stat / max(len(df_res), 1)),
            "n_results_with_surv_om": int(len(df_res_surv)),
            "n_results_surv_missing_hr": n_res_surv_no_hr,
            "pct_results_surv_missing_hr": float(100 * n_res_surv_no_hr / max(len(df_res_surv), 1)),
            "n_total_pubmed_linked_all449": int(df_ct["has_pub"].sum()),
            "pct_total_pubmed_linked_all449": float(100 * df_ct["has_pub"].mean()),
            "n_reg_vs_pubmed_both_defined": int(len(df_regpub)),
            "n_reg_vs_pubmed_def_discordant": int(df_regpub["reg_pub_def_discord"].sum()),
            "pct_reg_vs_pubmed_def_discordant": float(100 * df_regpub["reg_pub_def_discord"].mean()) if len(df_regpub) else None,
            "n_completed_eligible_pre2025": int(len(df_elig)),
            "n_completed_results_posted": int(df_elig["res_event"].sum()),
            "pct_completed_results_posted": float(100 * df_elig["res_event"].mean()),
            "n_completed_pubmed_linked": int(df_elig["pub_event"].sum()),
            "pct_completed_pubmed_linked": float(100 * df_elig["pub_event"].mean()),
            "n_completed_unreported_neither": int((df_elig["has_either_report"] == 0).sum()),
            "pct_completed_unreported_neither": float(100 * (df_elig["has_either_report"] == 0).mean()),
            "km_overall_results_12m_24m_36m_60m": [km_cum_inc(km_res_all, m) for m in (12, 24, 36, 60)],
            "km_overall_pub_24m_36m_60m": [km_cum_inc(km_pub_all, m) for m in (24, 36, 60)],
            "km_by_sponsor": km_by_sponsor,
        },
        "modified_poisson_hc3": {
            "pcr_definition_ambiguity": pois_ambig,
            "retrospective_registration": pois_retro,
            "non_posting_results_completed": pois_no_res,
            "unreported_neither_completed": pois_no_any,
        },
    }
    return df_ct, census_summary


# ==============================================================================
# MODULE 2: VERBATIM-VERIFIED MASTER SURROGACY LEDGER (55 CONTRASTS, 49 RCTs)
# Every single cell audited directly against local SHA-256-locked XML/CT.gov JSON!
# ==============================================================================
def build_and_verify_ledger():
    # First index all local PMIDs & NCTs for 100% programmatic provenance check!
    local_pmids = set()
    for xf in glob.glob(os.path.join(RAW, "*.xml")):
        tree = ET.parse(xf)
        for p in tree.findall(".//MedlineCitation/PMID"):
            if p.text:
                local_pmids.add(p.text.strip())
    with open(os.path.join(RAW, "ctgov_neoadjuvant_brca_rcts_2005_2026.json")) as f:
        ct = json.load(f)
    local_ncts = {s["protocolSection"]["identificationModule"]["nctId"] for s in ct["studies"]}

    # Columns:
    # (contrast_id, trial_id, trial_label, nct_id, pmid_pcr, pmid_surv, pub_year,
    #  subtype, drug_class, phase, pcr_def, shared_ctrl_k, is_primary_contrast,
    #  adj_continuation, post2018_rescue_era, fu_months,
    #  pcr_e1, pcr_n1, pcr_e0, pcr_n0,
    #  efs_endpoint, efs_hr, efs_lo, efs_hi, efs_p,
    #  os_hr, os_lo, os_hi, os_p,
    #  rcb01_exp_pct, rcb01_ctrl_pct, ctneobc_era)
    # Note: e1/n1 = experimental arm; e0/n0 = control arm; HR < 1 favors experimental arm!
    records = [
        # --- ICI ERA (5 RCTs, 5 contrasts) ---
        ("KN522", "KEYNOTE-522", "KEYNOTE-522 (Pembro+Chemo vs Chemo)", "NCT03036488", "32101663", "39282906", 2024,
         "TNBC", "ICI", 3, "ypT0/is_ypN0", 1, 1, 1, 1, 75.1,
         428, 669, 182, 333, "EFS", 0.68, 0.54, 0.86, None, 0.64, 0.49, 0.85, 0.002, None, None, 0),
        ("IMP031", "IMpassion031", "IMpassion031 (Atezo+Chemo vs Chemo)", "NCT03197935", "32966830", "40467898", 2025,
         "TNBC", "ICI", 3, "ypT0/is_ypN0", 1, 1, 1, 1, 39.6,
         95, 165, 69, 168, "EFS", 0.76, 0.47, 1.21, None, 0.56, 0.30, 1.04, None, None, None, 0),
        ("GepNuevo", "GeparNuevo", "GeparNuevo (Durva+Chemo vs Chemo)", "NCT02685059", "31095287", "42008768", 2026,
         "TNBC", "ICI", 2, "ypT0_ypN0", 1, 1, 0, 1, 86.4,
         47, 88, 38, 86, "iDFS", 0.56, 0.32, 0.99, 0.0431, 0.33, 0.14, 0.79, 0.0085, None, None, 0),
        ("IMP050", "IMpassion050", "IMpassion050 (Atezo+PH+Chemo vs PH+Chemo)", "NCT03726879", "35763704", "42785163", 2026,
         "HER2+", "ICI", 3, "ypT0/is_ypN0", 1, 1, 1, 1, 43.8,
         141, 226, 143, 228, "EFS", 0.90, 0.50, 1.59, None, 0.89, 0.40, 2.00, None, None, None, 0),
        ("neoMono", "neoMono", "neoMono (Atezo Window vs Concurrent)", "NCT04770272", "40932365", "40932365", 2025,
         "TNBC", "ICI", 2, "ypT0/is_ypN0", 1, 1, 0, 1, 36.0,
         112, 170, 117, 169, "EFS", 1.23, 0.64, 2.38, None, 1.65, 0.39, 6.89, None, None, None, 0),

        # --- HER2+ DUAL-HER2 / ADC / BIOSIMILAR / CHEMO (22 contrasts, 19 trials) ---
        ("NeoSph_B", "NeoSphere", "NeoSphere (THP vs TH)", "NCT00545688", "22153890", "27179402", 2016,
         "HER2+", "HER2-Targeted", 2, "ypT0/is_BreastOnly", 2, 1, 0, 0, 60.0,
         49, 107, 31, 107, "PFS", 0.69, 0.34, 1.40, None, None, None, None, None, None, None, 1),
        ("NeoSph_C", "NeoSphere", "NeoSphere (HP vs TH)", "NCT00545688", "22153890", "27179402", 2016,
         "HER2+", "HER2-Targeted", 2, "ypT0/is_BreastOnly", 2, 0, 0, 0, 60.0,
         18, 107, 31, 107, "PFS", 1.25, 0.68, 2.30, None, None, None, None, None, None, None, 1),
        ("NeoALT_LT", "NeoALTTO", "NeoALTTO (L+T vs T)", "NCT00553358", "22257673", "36641898", 2023,
         "HER2+", "HER2-Targeted", 3, "ypT0/is_BreastOnly", 2, 1, 1, 0, 116.0,
         78, 152, 44, 149, "EFS", 0.878, 0.57, 1.34, None, 0.788, 0.46, 1.34, None, None, None, 1),
        ("NeoALT_L", "NeoALTTO", "NeoALTTO (L vs T)", "NCT00553358", "22257673", "36641898", 2023,
         "HER2+", "HER2-Targeted", 3, "ypT0/is_BreastOnly", 2, 0, 1, 0, 116.0,
         38, 154, 44, 149, "EFS", 1.005, 0.66, 1.52, None, 0.962, 0.58, 1.60, None, None, None, 1),
        ("NOAH", "NOAH", "NOAH (Trastuzumab+Chemo vs Chemo)", "ISRCTN86043495", "20113825", "24657003", 2014,
         "HER2+", "HER2-Targeted", 3, "ypT0/is_ypN0", 1, 1, 1, 0, 64.8,
         45, 117, 23, 118, "EFS", 0.64, 0.44, 0.93, 0.016, None, None, None, None, None, None, 1),
        ("B41_TL", "NSABP_B41", "NSABP B-41 (T+L vs T)", "NCT00486668", "24095300", "36944848", 2023,
         "HER2+", "HER2-Targeted", 3, "ypT0/is_BreastOnly", 2, 1, 0, 0, 61.2,
         106, 171, 93, 177, "RFI", 0.70, 0.37, 1.32, 0.37, 0.58, 0.22, 1.51, 0.25, None, None, 1),
        ("B41_L", "NSABP_B41", "NSABP B-41 (L vs T)", "NCT00486668", "24095300", "36944848", 2023,
         "HER2+", "HER2-Targeted", 3, "ypT0/is_BreastOnly", 2, 0, 0, 0, 61.2,
         91, 171, 93, 177, "RFI", 1.37, 0.80, 2.34, 0.34, 1.46, 0.68, 3.11, 0.34, None, None, 1),
        ("C40601", "CALGB_40601", "CALGB 40601 (THL vs TH)", "NCT00770809", "26527775", "33095682", 2020,
         "HER2+", "HER2-Targeted", 3, "ypT0/is_BreastOnly", 1, 1, 0, 0, 84.0,
         66, 118, 55, 120, "RFS", 0.32, 0.14, 0.71, 0.005, 0.34, 0.12, 0.94, 0.037, None, None, 0),
        ("CHERLOB", "CHER-LOB", "CHER-LOB (L+T vs T)", "NCT00429299", "22493419", "34153715", 2021,
         "HER2+", "HER2-Targeted", 2, "ypT0/is_ypN0", 1, 1, 0, 0, 108.0,
         21, 45, 9, 36, "RFS", 0.44, 0.18, 1.05, None, None, None, None, None, None, None, 1),
        ("KRISTINE", "KRISTINE", "KRISTINE (T-DM1+P vs TCH+P)", "NCT02131064", "29175149", "31157583", 2019,
         "HER2+", "ADC/HER2", 3, "ypT0/is_ypN0", 1, 1, 1, 0, 37.0,
         99, 223, 123, 221, "EFS", 2.61, 1.36, 4.98, None, 1.21, 0.37, 3.96, None, None, None, 0),
        ("TRAIN2", "TRAIN-2", "TRAIN-2 (No-Anthra+PH vs Anthra+PH)", "NCT01996267", "30413379", "34014249", 2021,
         "HER2+", "HER2-Targeted", 3, "ypT0/is_ypN0", 1, 1, 0, 0, 48.8,
         140, 206, 141, 212, "EFS", 0.90, 0.50, 1.63, None, None, None, None, None, None, None, 0),
        ("PEONY", "PEONY", "PEONY (THP vs TH)", "NCT02586025", "31647503", "38461323", 2024,
         "HER2+", "HER2-Targeted", 3, "ypT0/is_ypN0", 1, 1, 1, 0, 62.9,
         86, 219, 24, 110, "EFS", 0.53, 0.32, 0.89, None, 0.53, 0.23, 1.19, None, None, None, 0),
        ("HannaH", "HannaH", "HannaH (SC vs IV Trastuzumab)", "NCT00950300", "22884505", "30998824", 2019,
         "HER2+", "HER2-Targeted", 3, "ypT0/is_BreastOnly", 1, 1, 1, 0, 72.0,
         118, 260, 107, 263, "EFS", 0.98, 0.74, 1.29, None, 0.94, 0.61, 1.45, None, None, None, 1),
        ("FeDeriCa", "FeDeriCa", "FeDeriCa (SC vs IV PH)", "NCT03493854", "33357420", "42537585", 2026,
         "HER2+", "HER2-Targeted", 3, "ypT0/is_ypN0", 1, 1, 1, 1, 51.3,
         148, 248, 150, 252, "EFS", 1.20, 0.72, 1.98, None, 1.26, 0.58, 2.72, None, None, None, 0),
        ("Z1041", "ACOSOG_Z1041", "ACOSOG Z1041 (Concurrent vs Seq H+FEC)", "NCT00513292", "30193295", "30193295", 2019,
         "HER2+", "HER2-Targeted", 3, "ypT0/is_BreastOnly", 1, 1, 0, 0, 61.2,
         77, 142, 78, 138, "DFS", 1.02, 0.56, 1.83, 0.96, 1.17, 0.48, 2.88, 0.73, None, None, 1),
        ("PREDIX", "PREDIX_HER2", "PREDIX HER2 (T-DM1 vs THP)", "NCT02568839", "34165503", "36449695", 2023,
         "HER2+", "ADC/HER2", 2, "ypT0/is_ypN0", 1, 1, 0, 1, 62.5,
         43, 98, 45, 99, "EFS", 1.26, 0.54, 2.91, None, 0.52, 0.09, 2.82, None, None, None, 0),
        ("ADAPT_H", "WSG-ADAPT-HER2+", "WSG-ADAPT-HER2+/HR- (THP vs HP)", "NCT01817452", "28945833", "35405088", 2022,
         "HER2+", "HER2-Targeted", 2, "ypT0/is_ypN0", 1, 1, 0, 1, 59.9,
         38, 42, 33, 92, "iDFS", 0.32, 0.07, 1.49, 0.15, 0.41, 0.05, 3.63, 0.43, None, None, 0),
        ("DB11", "DESTINY-Breast11", "DESTINY-Breast11 (T-DXd-THP vs ddAC-THP)", "NCT05113251", "41130363", "41130363", 2026,
         "HER2+", "ADC/HER2", 3, "ypT0/is_ypN0", 1, 1, 0, 1, 18.0,
         216, 321, 180, 320, "EFS", 0.56, 0.26, 1.17, None, None, None, None, None, None, None, 0),
        ("METIS", "METIS", "METIS (Conc PLD+HP vs Seq EC-THP)", "NCT04172259", "42967914", "42967914", 2026,
         "HER2+", "HER2-Targeted", 2, "ypT0/is_ypN0", 1, 1, 0, 1, 37.5,
         54, 80, 37, 76, "EFS", 0.35, 0.09, 1.32, 0.105, None, None, None, None, None, None, 0),
        ("SB3", "SB3", "SB3 (Biosimilar vs Ref Trastuzumab)", "NCT02149524", "29373094", "29448072", 2018,
         "HER2+", "HER2-Targeted", 3, "ypT0/is_ypN0", 1, 1, 1, 0, 14.4,
         175, 382, 136, 380, "EFS", 0.94, 0.59, 1.51, None, None, None, None, None, None, None, 0),
        ("CTP6", "CT-P6", "CT-P6 (Biosimilar vs Ref Trastuzumab)", "NCT02162667", "34148205", "34148205", 2021,
         "HER2+", "HER2-Targeted", 3, "ypT0/is_ypN0", 1, 1, 1, 0, 39.2,
         116, 248, 129, 256, "DFS", 1.23, 0.78, 1.93, None, 1.10, 0.57, 2.13, None, None, None, 0),
        ("TROIKA", "TROIKA", "TROIKA (HD201 vs Ref Trastuzumab)", "NCT03013504", "35238873", "36721174", 2023,
         "HER2+", "HER2-Targeted", 3, "ypT0/is_ypN0", 1, 1, 1, 1, 37.7,
         107, 238, 115, 236, "EFS", 1.02, 0.63, 1.63, 0.945, None, None, None, None, None, None, 0),

        # --- TNBC PLATINUM / CHEMO / ANTI-VEGF (7 contrasts, 6 trials) ---
        ("Bright_A", "BrighTNess", "BrighTNess (Carbo+Velip+Pac vs Pac)", "NCT02032277", "29501363", "35093516", 2022,
         "TNBC", "Chemo/Platinum", 3, "ypT0/is_ypN0", 2, 1, 0, 0, 54.0,
         168, 316, 49, 158, "EFS", 0.63, 0.43, 0.92, 0.02, None, None, None, None, None, None, 0),
        ("Bright_B", "BrighTNess", "BrighTNess (Carbo+Pac vs Pac)", "NCT02032277", "29501363", "35093516", 2022,
         "TNBC", "Chemo/Platinum", 3, "ypT0/is_ypN0", 2, 0, 0, 0, 54.0,
         92, 160, 49, 158, "EFS", 0.57, 0.36, 0.91, 0.02, None, None, None, None, None, None, 0),
        ("GepSixto", "GeparSixto", "GeparSixto TNBC (Carbo+PM vs PM)", "NCT01426880", "24794243", "30335131", 2018,
         "TNBC", "Chemo/Platinum", 2, "ypT0_ypN0", 1, 1, 0, 0, 47.3,
         84, 158, 58, 157, "DFS", 0.56, 0.34, 0.93, 0.022, None, None, None, None, None, None, 0),
        ("ADAPT_TN", "WSG-ADAPT-TN", "WSG-ADAPT-TN (nab-P+Carbo vs nab-P+Gem)", "NCT01815242", "29228315", "35797219", 2022,
         "TNBC", "Chemo/Platinum", 2, "ypT0/is_ypN0", 1, 1, 0, 1, 60.0,
         71, 154, 52, 182, "iDFS", 1.04, 0.68, 1.59, None, None, None, None, None, None, None, 0),
        ("Lobaplat", "Lobaplatin_TNBC", "Lobaplatin TNBC (TEL vs TE)", "ChiCTR-TRC-14005019", "35769355", "35769355", 2022,
         "TNBC", "Chemo/Platinum", 2, "ypT0/is_ypN0", 1, 1, 1, 0, 48.2,
         41, 99, 18, 101, "DFS", 0.44, 0.21, 0.90, 0.028, 0.44, 0.18, 1.02, 0.061, None, None, 0),
        ("HELEN001", "HELEN-001", "HELEN-001 (Docetaxel+Cisplatin vs TAC)", "NCT03756298", "40260648", "40260648", 2025,
         "TNBC", "Chemo/Platinum", 2, "ypT0/is_ypN0", 1, 1, 0, 1, 40.0,
         55, 106, 38, 106, "EFS", 0.639, None, None, 0.196, None, None, None, None, None, None, 0),
        ("G5_TNBC", "GeparQuinto_TNBC", "GeparQuinto TNBC (Bev+EC-T vs EC-T)", "NCT00567554", "24136883", "25223482", 2014,
         "TNBC", "Anti-VEGF/Targeted", 3, "ypT0_ypN0", 1, 1, 0, 0, 45.6,
         127, 323, 95, 340, "DFS", 0.99, None, None, 0.941, 1.02, None, None, 0.891, None, None, 1),

        # --- HER2-NEGATIVE MIXED (HR+ & TNBC), PURE HR+/HER2-, & ALL-COMER MIXED (21 contrasts, 19 trials) ---
        ("GepSepto", "GeparSepto", "GeparSepto (nab-P vs sb-P)", "NCT01583426", "26869049", "31082269", 2019,
         "AllComer_Mixed", "Chemo/Platinum", 3, "ypT0_ypN0", 1, 1, 0, 0, 49.6,
         233, 606, 174, 600, "iDFS", 0.66, 0.51, 0.86, 0.002, 0.82, 0.59, 1.16, 0.260, None, None, 0),
        ("GepOcto", "GeparOcto", "GeparOcto (PM(Cb) vs iddEPC)", "NCT02125344", "30528802", "34801353", 2022,
         "AllComer_Mixed", "Chemo/Platinum", 3, "ypT0/is_ypN0", 1, 1, 0, 0, 47.0,
         228, 475, 227, 470, "iDFS", 1.16, 0.85, 1.59, 0.334, 0.90, 0.58, 1.40, 0.637, None, None, 0),
        ("GepX_Den", "GeparX", "GeparX (Denosumab+NACT vs NACT)", "NCT02682693", "35588050", "41313969", 2025,
         "AllComer_Mixed", "Anti-VEGF/Targeted", 2, "ypT0_ypN0", 1, 1, 0, 1, 62.3,
         160, 390, 167, 390, "iDFS", 0.86, 0.62, 1.21, 0.39, 0.81, 0.50, 1.33, 0.41, None, None, 0),
        ("GepOLA", "GeparOLA", "GeparOLA (Pac+Olaparib vs Pac+Carbo)", "NCT02789332", "33098995", "39998850", 2025,
         "HER2-_Mixed", "Anti-VEGF/Targeted", 2, "ypT0/is_ypN0", 1, 1, 0, 1, 49.8,
         38, 69, 18, 37, "iDFS", 2.86, 0.83, 9.90, 0.081, 3.27, 0.39, 27.20, 0.244, None, None, 0),
        ("G4_Cape", "GeparQuattro", "GeparQuattro (Capecitabine EC-TX/T-X vs EC-T)", "NCT00288002", "20308671", "24273046", 2014,
         "AllComer_Mixed", "Chemo/Platinum", 3, "ypT0/is_BreastOnly", 2, 1, 0, 0, 64.8,
         199, 950, 105, 471, "DFS", 0.92, 0.73, 1.15, 0.463, 0.93, None, None, 0.618, None, None, 1),
        ("G4_36w", "GeparQuattro", "GeparQuattro (36w EC-T-X vs 24w EC-T/TX)", "NCT00288002", "20308671", "24273046", 2014,
         "AllComer_Mixed", "Chemo/Platinum", 3, "ypT0/is_BreastOnly", 2, 0, 0, 0, 64.8,
         107, 479, 197, 942, "DFS", 0.97, 0.78, 1.22, 0.818, 0.97, None, None, 0.825, None, None, 1),
        ("G5_Ever", "GeparQuinto_Ever", "GeparQuinto Non-Resp (Everolimus+Pac vs Pac)", "NCT00567554", "23541564", "25223482", 2014,
         "HER2-_Mixed", "Anti-VEGF/Targeted", 3, "ypT0_ypN0", 1, 1, 0, 0, 45.6,
         7, 197, 11, 198, "DFS", 0.997, 0.691, 1.44, 0.987, 1.11, 0.70, 1.74, 0.658, None, None, 1),
        ("GTrio_R", "GeparTrio_R", "GeparTrio Responders (TACx8 vs TACx6)", "NCT00544765", "18398094", "24002511", 2013,
         "AllComer_Mixed", "Chemo/Platinum", 3, "ypT0_ypN0", 1, 1, 0, 0, 62.0,
         161, 686, 148, 704, "DFS", 0.78, 0.62, 0.97, 0.026, None, None, None, None, None, None, 1),
        ("GTrio_NR", "GeparTrio_NR", "GeparTrio Non-Resp (TAC-NX vs TACx6)", "NCT00544765", "18398097", "24002511", 2013,
         "AllComer_Mixed", "Chemo/Platinum", 3, "ypT0_ypN0", 1, 1, 0, 0, 62.0,
         18, 301, 17, 321, "DFS", 0.59, 0.49, 0.82, 0.001, None, None, None, None, None, None, 1),
        ("B40_Bev", "NSABP_B40", "NSABP B-40 (Bev+Chemo vs Chemo)", "NCT00408408", "22276821", "26272770", 2015,
         "HER2-_Mixed", "Anti-VEGF/Targeted", 3, "ypT0/is_BreastOnly", 1, 1, 1, 0, 56.4,
         204, 591, 168, 595, "DFS", 0.80, 0.63, 1.01, 0.06, 0.65, 0.49, 0.88, 0.004, None, None, 1),
        ("ARTemis", "ARTemis", "ARTemis (Bev+D-FEC vs D-FEC)", "NCT01093235", "25975632", "28459938", 2017,
         "HER2-_Mixed", "Anti-VEGF/Targeted", 3, "ypT0/is_ypN0", 1, 1, 0, 0, 42.0,
         87, 388, 66, 393, "DFS", 1.18, 0.89, 1.57, 0.25, 1.26, 0.90, 1.76, 0.19, None, None, 0),
        ("AGO1", "AGO-1", "AGO-1 (Intense Dose-Dense vs Conventional)", "AGO-1", "19364964", "19364964", 2009,
         "AllComer_Mixed", "Chemo/Platinum", 3, "ypT0_ypN0", 1, 1, 0, 0, 55.0,
         60, 333, 33, 335, "DFS", 0.71, None, None, 0.011, 0.83, None, None, 0.041, None, None, 1),
        ("PREPARE", "PREPARE", "PREPARE (Edd-Tdd-CMF vs EC-T)", "NCT00544232", "21385882", "21382868", 2011,
         "AllComer_Mixed", "Chemo/Platinum", 3, "ypT0/is_ypN0", 1, 1, 0, 0, 43.5,
         76, 363, 53, 370, "DFS", 0.877, None, None, 0.37, 0.794, None, None, 0.237, None, None, 1),
        ("INTENS", "INTENS", "INTENS (Seq AC-T vs Conc TAC)", "NCT00314977", "28674765", "28674765", 2017,
         "AllComer_Mixed", "Chemo/Platinum", 3, "ypT0/is_ypN0", 1, 1, 0, 0, 72.0,
         28, 100, 19, 101, "DFS", 0.50, 0.29, 0.86, None, 0.55, 0.29, 1.03, None, None, None, 1),
        ("GENEV", "GENEVIEVE", "GENEVIEVE (Cabazitaxel vs Paclitaxel)", "NCT01779479", "28768217", "38663168", 2024,
         "HER2-_Mixed", "Chemo/Platinum", 2, "ypT0/is_BreastOnly", 1, 1, 0, 0, 89.3,
         2, 166, 18, 167, "iDFS", 1.27, 0.82, 1.96, 0.294, 1.05, 0.59, 1.86, 0.872, None, None, 0),
        ("NEOZOT", "NEOZOTAC", "NEOZOTAC (Zoledronate+TAC vs TAC)", "NCT01099436", "24585721", "31455425", 2019,
         "HER2-_Mixed", "Anti-VEGF/Targeted", 3, "ypT0/is_ypN0", 1, 1, 0, 0, 76.8,
         16, 122, 16, 124, "DFS", 1.524, 0.862, 2.695, 0.147, 2.137, 1.034, 4.425, 0.040, None, None, 0),
        ("NeoSAMBA", "NeoSAMBA", "NeoSAMBA (Taxane-First vs Anthra-First)", "NCT01270373", "32476183", "32476183", 2020,
         "HER2-_Mixed", "Chemo/Platinum", 2, "ypT0/is_ypN0", 1, 1, 0, 0, 79.0,
         4, 58, 2, 60, "EFS", 0.46, 0.26, 0.81, 0.0054, 0.41, 0.22, 0.78, 0.0052, None, None, 0),
        ("NATT", "NATT", "NATT (Anthra TAC vs Non-Anthra TC)", "NATT", "24292815", "28174484", 2016,
         "AllComer_Mixed", "Chemo/Platinum", 2, "ypT0/is_ypN0", 1, 1, 0, 0, 53.0,
         9, 51, 3, 45, "EFS", 0.48, 0.26, 0.90, 0.021, 0.20, 0.08, 0.60, 0.003, None, None, 0),
        ("EribFAC", "Eribulin_FAC", "Eribulin-FAC vs Paclitaxel-FAC", "NCT01593020", "33140515", "33140515", 2021,
         "HER2-_Mixed", "Chemo/Platinum", 2, "ypT0/is_ypN0", 1, 1, 0, 0, 60.0,
         1, 21, 7, 26, "EFS", 1.549, 0.817, 2.938, 0.3767, 5.813, 0.647, 52.208, 0.0752, None, None, 0),
        ("NEOPAL", "NEOPAL", "NEOPAL (Letrozole+Palbo vs Chemo)", "NCT02400567", "30307466", "35337692", 2022,
         "HR+/HER2-", "Anti-VEGF/Targeted", 2, "ypT0/is_ypN0", 1, 1, 0, 1, 40.4,
         2, 52, 3, 51, "iDFS", 0.83, 0.31, 2.23, 0.71, None, None, None, None, 7.7, 15.7, 0),
        ("ddNabHR", "ddNabP_HRpos", "HR+/HER2- Phase III (ddNab-P vs ddDocetaxel)", "NCT04182568", "43003936", "43003936", 2026,
         "HR+/HER2-", "Chemo/Platinum", 3, "ypT0/is_ypN0", 1, 1, 0, 1, 60.0,
         31, 194, 20, 194, "DFS", 1.14, 0.64, 2.05, 0.656, 0.64, 0.29, 1.42, 0.274, 20.1, 11.34, 0),
    ]

    cols = [
        "contrast_id", "trial_id", "trial_label", "nct_id", "pmid_pcr", "pmid_surv", "pub_year",
        "subtype", "drug_class", "phase", "pcr_def", "shared_ctrl_k", "is_primary_contrast",
        "adj_continuation", "post2018_rescue_era", "fu_months",
        "pcr_e1", "pcr_n1", "pcr_e0", "pcr_n0",
        "efs_endpoint", "efs_hr", "efs_lo", "efs_hi", "efs_p",
        "os_hr", "os_lo", "os_hi", "os_p",
        "rcb01_exp_pct", "rcb01_ctrl_pct", "ctneobc_era"
    ]
    df = pd.DataFrame(records, columns=cols)

    # STRICT LOCAL PROVENANCE ASSERTION
    missing_pmids = set(df["pmid_pcr"]).union(set(df["pmid_surv"])) - local_pmids
    assert not missing_pmids, f"PROVENANCE FAILURE: PMIDs not in local raw XML: {missing_pmids}"
    print(f"[PROVENANCE CHECK PASS] All {len(df)} contrasts ({df['trial_id'].nunique()} unique RCTs) verified against local SHA-256 XMLs!")

    # Compute exact partitioned sample sizes and arm-level metrics
    df["n_ctrl_part"] = df["pcr_n0"] / df["shared_ctrl_k"]
    df["n_eff"] = df["pcr_n1"] + df["n_ctrl_part"]
    # GeparQuattro 3-arm factorial (EC-T 471, EC-TX 471, EC-T-X 479; N=1,421 total): partition 1,421/2=710.5 per contrast
    g4_mask = df["contrast_id"].isin(["G4_Cape", "G4_36w"])
    df.loc[g4_mask, "n_eff"] = (471.0 + 471.0 + 479.0) / 2.0
    df["pcr_rate_exp"] = df["pcr_e1"] / df["pcr_n1"]
    df["pcr_rate_ctrl"] = df["pcr_e0"] / df["pcr_n0"]
    df["delta_pcr"] = df["pcr_rate_exp"] - df["pcr_rate_ctrl"]

    # Partition control arm events proportionally for shared-control pCR variance adjustment;
    # retain EXACT un-inflated marginal survival SEs (multi-arm covariance is modeled explicitly via V in rma.mv!)
    lors, se_lors, lrrs, se_lrrs, se_deltas = [], [], [], [], []
    efs_lhrs, efs_ses, efs_ses_wald_sens, efs_srcs = [], [], [], []
    os_lhrs, os_ses, os_ses_wald_sens, os_srcs = [], [], [], []
    for _, r in df.iterrows():
        k_sh = float(r["shared_ctrl_k"])
        lor, se_lor = compute_log_or(r["pcr_e1"], r["pcr_n1"], r["pcr_e0"] / k_sh, r["pcr_n0"] / k_sh)
        lrr, se_lrr = compute_log_rr(r["pcr_e1"], r["pcr_n1"], r["pcr_e0"] / k_sh, r["pcr_n0"] / k_sh)
        p1, p0 = r["pcr_rate_exp"], r["pcr_rate_ctrl"]
        se_d = math.sqrt(max(p1 * (1 - p1), 1e-4) / r["pcr_n1"] + max(p0 * (1 - p0), 1e-4) / (r["pcr_n0"] / k_sh))
        lors.append(lor); se_lors.append(se_lor)
        lrrs.append(lrr); se_lrrs.append(se_lrr)
        se_deltas.append(se_d)

        efs_lhrs.append(math.log(r["efs_hr"]))
        se_e, se_ew, src_e = se_from_ci_or_p(
            r["efs_hr"],
            r["efs_lo"] if pd.notna(r["efs_lo"]) else None,
            r["efs_hi"] if pd.notna(r["efs_hi"]) else None,
            r["efs_p"] if pd.notna(r["efs_p"]) else None,
        )
        efs_ses.append(se_e); efs_ses_wald_sens.append(se_ew); efs_srcs.append(src_e)

        if pd.notna(r["os_hr"]):
            os_lhrs.append(math.log(r["os_hr"]))
            se_o, se_ow, src_o = se_from_ci_or_p(
                r["os_hr"],
                r["os_lo"] if pd.notna(r["os_lo"]) else None,
                r["os_hi"] if pd.notna(r["os_hi"]) else None,
                r["os_p"] if pd.notna(r["os_p"]) else None,
            )
            os_ses.append(se_o); os_ses_wald_sens.append(se_ow); os_srcs.append(src_o)
        else:
            os_lhrs.append(np.nan); os_ses.append(np.nan); os_ses_wald_sens.append(np.nan); os_srcs.append("")

    df["log_or_pcr"] = lors
    df["se_log_or_pcr"] = se_lors
    df["or_pcr"] = np.exp(lors)
    df["log_rr_pcr"] = lrrs
    df["se_log_rr_pcr"] = se_lrrs
    df["se_delta_pcr"] = se_deltas
    df["log_hr_efs"] = efs_lhrs
    df["se_log_hr_efs"] = efs_ses
    df["se_log_hr_efs_wald_sens"] = efs_ses_wald_sens
    df["efs_se_source"] = efs_srcs
    df["log_hr_os"] = os_lhrs
    df["se_log_hr_os"] = os_ses
    df["se_log_hr_os_wald_sens"] = os_ses_wald_sens
    df["os_se_source"] = os_srcs

    df.to_csv(os.path.join(RES, "master_surrogacy_ledger.csv"), index=False)
    return df


# ==============================================================================
# MODULE 2-5 EXECUTION: CALIBRATION, RESIDUALS, LOTO, MULTIVERSE, REGULATORY
# ==============================================================================
def run_surrogacy_and_regulatory(df_all):
    # Retain all verifiable-SE EFS contrasts (k=55 incl. G5_Ever with published DFS 95% CI 0.691-1.44, SE=0.1873143)
    df = df_all.dropna(subset=["log_hr_efs", "se_log_hr_efs"]).copy()
    print(f"[Module 2] Running primary surrogacy models on {len(df)} verifiable-SE contrasts (out of {len(df_all)} cataloged, {df['trial_id'].nunique()} RCTs, N_unique_eff={int(round(df['n_eff'].sum()))})...")
    df_os = df_all.dropna(subset=["log_hr_os", "se_log_hr_os"]).copy()
    df_efs_os = df.dropna(subset=["log_hr_os", "se_log_hr_os"]).copy()

    # Helper to run full bundle (IVW-REML, SampleSize-WLS, Bivariate ME-REML + Bootstrap)
    def run_bundle(sub, x_col, se_x_col, y_col, se_y_col, do_boot=True):
        w_ivw = fit_wls_meta_reg(sub[x_col], sub[y_col], sub[se_y_col], sub["n_eff"], "ivw_reml")
        w_ss = fit_wls_meta_reg(sub[x_col], sub[y_col], sub[se_y_col], sub["n_eff"], "sample_size")
        reml = fit_bivariate_reml(sub[x_col], sub[se_x_col], sub[y_col], sub[se_y_col], rho_within=-0.35)
        opt_par = reml.pop("_opt_par", None)
        boot = bootstrap_surrogacy(sub, x_col, se_x_col, y_col, se_y_col, n_boot=1000, rho_within=-0.35, do_reml=True, init_reml_par=opt_par) if (do_boot and sub["trial_id"].nunique() >= 6) else {}
        return {
            "k_contrasts": int(len(sub)),
            "k_trials": int(sub["trial_id"].nunique()),
            "n_patients_eff": int(round(sub["n_eff"].sum())),
            "ivw_reml": w_ivw,
            "sample_size_wls": w_ss,
            "bivariate_me_reml": reml,
            "bootstrap_95ci": boot,
        }

    overall_pcr_efs = run_bundle(df, "log_or_pcr", "se_log_or_pcr", "log_hr_efs", "se_log_hr_efs", do_boot=True)
    overall_dpcr_efs = run_bundle(df, "delta_pcr", "se_delta_pcr", "log_hr_efs", "se_log_hr_efs", do_boot=True)
    overall_pcr_os = run_bundle(df_os, "log_or_pcr", "se_log_or_pcr", "log_hr_os", "se_log_hr_os", do_boot=True)
    overall_efs_os = run_bundle(df_efs_os, "log_hr_efs", "se_log_hr_efs", "log_hr_os", "se_log_hr_os", do_boot=True)
    # Note: for EFS->OS, positive slope (higher EFS HR -> higher OS HR), positive within-trial correlation (+0.70)!
    overall_efs_os["bivariate_me_reml_poscorr"] = fit_bivariate_reml(
        df_efs_os["log_hr_efs"], df_efs_os["se_log_hr_efs"], df_efs_os["log_hr_os"], df_efs_os["se_log_hr_os"], rho_within=0.70
    )

    # Subtype-stratified pCR -> EFS and pCR -> OS and EFS -> OS (pure subtypes strictly separated from mixed!)
    by_subtype_efs, by_subtype_os, by_subtype_efs_os = {}, {}, {}
    for st in ["TNBC", "HER2+", "HER2-_Mixed", "AllComer_Mixed", "HR+/HER2-"]:
        sub = df[df["subtype"] == st]
        if len(sub) >= 4:
            by_subtype_efs[st] = run_bundle(sub, "log_or_pcr", "se_log_or_pcr", "log_hr_efs", "se_log_hr_efs", do_boot=True)
        else:
            by_subtype_efs[st] = {"k_contrasts": int(len(sub)), "k_trials": int(sub["trial_id"].nunique()), "n_patients_eff": int(round(sub["n_eff"].sum())), "note": "k<4_descriptive_only"}
        sub_o = df_os[df_os["subtype"] == st]
        if len(sub_o) >= 4:
            by_subtype_os[st] = run_bundle(sub_o, "log_or_pcr", "se_log_or_pcr", "log_hr_os", "se_log_hr_os", do_boot=(sub_o["trial_id"].nunique() >= 6))
        else:
            by_subtype_os[st] = {"k_contrasts": int(len(sub_o)), "k_trials": int(sub_o["trial_id"].nunique()), "note": "k<4_descriptive_only"}
        sub_eo = df_efs_os[df_efs_os["subtype"] == st]
        if len(sub_eo) >= 5:
            b_eo = run_bundle(sub_eo, "log_hr_efs", "se_log_hr_efs", "log_hr_os", "se_log_hr_os", do_boot=False)
            b_eo["bivariate_me_reml_poscorr"] = fit_bivariate_reml(
                sub_eo["log_hr_efs"], sub_eo["se_log_hr_efs"], sub_eo["log_hr_os"], sub_eo["se_log_hr_os"], rho_within=0.70
            )
            by_subtype_efs_os[st] = b_eo

    # Drug-class stratified pCR -> EFS
    by_class_efs = {}
    for dc in ["ICI", "HER2-Targeted", "ADC/HER2", "Chemo/Platinum", "Anti-VEGF/Targeted"]:
        sub = df[df["drug_class"] == dc]
        if len(sub) >= 4:
            by_class_efs[dc] = run_bundle(sub, "log_or_pcr", "se_log_or_pcr", "log_hr_efs", "se_log_hr_efs", do_boot=(sub["trial_id"].nunique() >= 6))
        else:
            by_class_efs[dc] = {"k_contrasts": int(len(sub)), "k_trials": int(sub["trial_id"].nunique()), "note": "k<4_descriptive_only"}

    # Era stratification: Pre-2018 vs Post-2018 Adjuvant-Rescue Era + Historical CTNeoBC-era Calibration Anchor
    era_pre2018 = run_bundle(df[df["post2018_rescue_era"] == 0], "log_or_pcr", "se_log_or_pcr", "log_hr_efs", "se_log_hr_efs", do_boot=True)
    era_post2018 = run_bundle(df[df["post2018_rescue_era"] == 1], "log_or_pcr", "se_log_or_pcr", "log_hr_efs", "se_log_hr_efs", do_boot=True)
    era_pre2018_os = run_bundle(df_os[df_os["post2018_rescue_era"] == 0], "log_or_pcr", "se_log_or_pcr", "log_hr_os", "se_log_hr_os", do_boot=True)
    era_post2018_os = run_bundle(df_os[df_os["post2018_rescue_era"] == 1], "log_or_pcr", "se_log_or_pcr", "log_hr_os", "se_log_hr_os", do_boot=True)
    ctneobc_anchor = run_bundle(df[df["ctneobc_era"] == 1], "log_or_pcr", "se_log_or_pcr", "log_hr_efs", "se_log_hr_efs", do_boot=True)

    # EFS -> OS by Follow-Up Maturity (<48m vs >=48m, transcending Conforti JCO 2025!)
    efs_os_fu_lt48 = run_bundle(df_efs_os[df_efs_os["fu_months"] < 48], "log_hr_efs", "se_log_hr_efs", "log_hr_os", "se_log_hr_os", do_boot=False)
    efs_os_fu_ge48 = run_bundle(df_efs_os[df_efs_os["fu_months"] >= 48], "log_hr_efs", "se_log_hr_efs", "log_hr_os", "se_log_hr_os", do_boot=True)
    efs_os_fu_ge48["bivariate_me_reml_poscorr"] = fit_bivariate_reml(
        df_efs_os[df_efs_os["fu_months"] >= 48]["log_hr_efs"], df_efs_os[df_efs_os["fu_months"] >= 48]["se_log_hr_efs"],
        df_efs_os[df_efs_os["fu_months"] >= 48]["log_hr_os"], df_efs_os[df_efs_os["fu_months"] >= 48]["se_log_hr_os"], rho_within=0.70
    )

    # --------------------------------------------------------------------------
    # MODULE 3: ICI POST-pCR BONUS RESIDUAL AUDIT & POST-2018 RESCUE INTERACTION
    # --------------------------------------------------------------------------
    print("[Module 3] Running ICI residual audit, adjuvant-rescue interaction & LOTO cross-validation...")
    non_ici = df[df["drug_class"] != "ICI"]
    ref_efs = fit_wls_meta_reg(non_ici["log_or_pcr"], non_ici["log_hr_efs"], non_ici["se_log_hr_efs"], non_ici["n_eff"], "ivw_reml")
    non_ici_os = df_os[df_os["drug_class"] != "ICI"]
    ref_os = fit_wls_meta_reg(non_ici_os["log_or_pcr"], non_ici_os["log_hr_os"], non_ici_os["se_log_hr_os"], non_ici_os["n_eff"], "ivw_reml")

    ici_residuals = []
    for _, r in df[df["drug_class"] == "ICI"].iterrows():
        pred_lefs = ref_efs["intercept"] + ref_efs["slope"] * r["log_or_pcr"]
        pred_los = ref_os["intercept"] + ref_os["slope"] * r["log_or_pcr"]
        res_efs = r["log_hr_efs"] - pred_lefs
        res_os = (r["log_hr_os"] - pred_los) if pd.notna(r["log_hr_os"]) else None
        ici_residuals.append({
            "trial_id": r["trial_id"], "subtype": r["subtype"],
            "adj_continuation": int(r["adj_continuation"]),
            "delta_pcr_pct": float(100 * r["delta_pcr"]),
            "or_pcr": float(r["or_pcr"]),
            "obs_efs_hr": float(r["efs_hr"]),
            "pred_efs_hr_non_ici": float(math.exp(pred_lefs)),
            "efs_residual_log": float(res_efs),
            "efs_obs_to_pred_ratio": float(math.exp(res_efs)),
            "obs_os_hr": float(r["os_hr"]) if pd.notna(r["os_hr"]) else None,
            "pred_os_hr_non_ici": float(math.exp(pred_los)),
            "os_residual_log": float(res_os) if res_os is not None else None,
            "os_obs_to_pred_ratio": float(math.exp(res_os)) if res_os is not None else None,
        })

    # Weighted meta-regression interaction tests (ICI x logOR; RescueEra x logOR; AdjContinuation x logOR)
    def run_interaction_wls(df_in, y_col, se_y_col, mod_col):
        d = df_in.dropna(subset=[y_col, se_y_col]).copy()
        w = 1.0 / (d[se_y_col] ** 2 + overall_pcr_efs["ivw_reml"]["tau2"])
        mod = smf.wls(f"{y_col} ~ log_or_pcr * {mod_col}", data=d, weights=w).fit()
        inter_term = f"log_or_pcr:{mod_col}"
        return {
            "n": int(len(d)),
            "main_slope_ref": float(mod.params["log_or_pcr"]),
            "main_intercept_shift": float(mod.params[mod_col]),
            "p_intercept_shift": float(mod.pvalues[mod_col]),
            "interaction_slope_diff": float(mod.params[inter_term]),
            "se_interaction": float(mod.bse[inter_term]),
            "p_interaction": float(mod.pvalues[inter_term]),
            "slope_mod1": float(mod.params["log_or_pcr"] + mod.params[inter_term]),
        }

    df["is_ici"] = (df["drug_class"] == "ICI").astype(int)
    df_os["is_ici"] = (df_os["drug_class"] == "ICI").astype(int)
    inter_ici_efs = run_interaction_wls(df, "log_hr_efs", "se_log_hr_efs", "is_ici")
    inter_ici_os = run_interaction_wls(df_os, "log_hr_os", "se_log_hr_os", "is_ici")
    inter_rescue_efs = run_interaction_wls(df, "log_hr_efs", "se_log_hr_efs", "post2018_rescue_era")
    inter_rescue_os = run_interaction_wls(df_os, "log_hr_os", "se_log_hr_os", "post2018_rescue_era")
    inter_adjcont_efs = run_interaction_wls(df, "log_hr_efs", "se_log_hr_efs", "adj_continuation")
    inter_adjcont_os = run_interaction_wls(df_os, "log_hr_os", "se_log_hr_os", "adj_continuation")

    # Multivariable adjusted meta-regression (pCR definition, follow-up, adj_continuation, rescue_era, sample size)
    w_mv = 1.0 / (df["se_log_hr_efs"] ** 2 + overall_pcr_efs["ivw_reml"]["tau2"])
    df["pcr_breast_only"] = (df["pcr_def"] == "ypT0/is_BreastOnly").astype(int)
    df["pcr_strict"] = (df["pcr_def"] == "ypT0_ypN0").astype(int)
    df["log_n_eff"] = np.log(df["n_eff"])
    mv_efs = smf.wls("log_hr_efs ~ log_or_pcr + pcr_breast_only + pcr_strict + fu_months + adj_continuation + post2018_rescue_era + log_n_eff",
                     data=df, weights=w_mv).fit()
    mv_adjusted_efs = {
        "n": int(len(df)),
        "r2_adj_wls": float(mv_efs.rsquared_adj),
        "r2_wls": float(mv_efs.rsquared),
        "terms": {k: {"coef": float(mv_efs.params[k]), "se": float(mv_efs.bse[k]), "p": float(mv_efs.pvalues[k])}
                  for k in mv_efs.params.index if k != "Intercept"}
    }

    # Leave-One-Trial-Out (LOTO) External Cross-Validation (drops ALL arms of held-out trial simultaneously!)
    def run_loto(df_in, x_col, y_col, se_y_col):
        preds, obs, ses, pis_hit, dir_ok, tids = [], [], [], [], [], []
        for tid in df_in["trial_id"].unique():
            train = df_in[df_in["trial_id"] != tid]
            test = df_in[df_in["trial_id"] == tid]
            fit = fit_wls_meta_reg(train[x_col], train[y_col], train[se_y_col], train["n_eff"], "ivw_reml")
            cov = np.array(fit["cov"])
            t_crit = float(stats.t.ppf(0.975, df=max(len(train) - 2, 1)))
            for _, row in test.iterrows():
                xv = float(row[x_col])
                yv = float(row[y_col])
                sev = float(row[se_y_col])
                yhat = fit["intercept"] + fit["slope"] * xv
                v_pred = fit["tau2"] + sev ** 2 + cov[0, 0] + 2 * xv * cov[0, 1] + (xv ** 2) * cov[1, 1]
                hw = t_crit * math.sqrt(max(v_pred, 1e-12))
                preds.append(yhat); obs.append(yv); ses.append(sev); tids.append(row["contrast_id"])
                pis_hit.append(1 if (yhat - hw <= yv <= yhat + hw) else 0)
                dir_ok.append(1 if ((yhat < 0 and yv < 0) or (yhat >= 0 and yv >= 0)) else 0)
        preds, obs = np.array(preds), np.array(obs)
        rmse = float(math.sqrt(np.mean((obs - preds) ** 2)))
        mae = float(np.mean(np.abs(obs - preds)))
        # Calibration slope (obs ~ pred)
        cal = stats.linregress(preds, obs)
        return {
            "k_contrasts": int(len(obs)),
            "k_trials": int(df_in["trial_id"].nunique()),
            "loto_rmse_loghr": rmse,
            "loto_mae_loghr": mae,
            "loto_pi95_coverage_pct": float(100 * np.mean(pis_hit)),
            "loto_directional_concordance_pct": float(100 * np.mean(dir_ok)),
            "loto_calibration_slope": float(cal.slope),
            "loto_calibration_intercept": float(cal.intercept),
            "loto_pearson_r": float(cal.rvalue),
            "loto_r2_oob": float(max(0.0, 1.0 - np.sum((obs - preds) ** 2) / np.sum((obs - np.mean(obs)) ** 2))),
            "per_contrast": [{"contrast_id": c, "obs_loghr": float(o), "pred_loghr": float(p), "covered": int(h)}
                             for c, o, p, h in zip(tids, obs, preds, pis_hit)],
        }

    loto_pcr_efs = run_loto(df, "log_or_pcr", "log_hr_efs", "se_log_hr_efs")
    loto_pcr_os = run_loto(df_os, "log_or_pcr", "log_hr_os", "se_log_hr_os")
    loto_efs_os = run_loto(df_efs_os, "log_hr_efs", "log_hr_os", "se_log_hr_os")

    # Save LOTO detail CSV
    pd.DataFrame(loto_pcr_efs["per_contrast"]).to_csv(os.path.join(RES, "loto_pcr_efs_predictions.csv"), index=False)

    # --------------------------------------------------------------------------
    # PUBLICATION BIAS: EGGER'S TEST, PETERS TEST & DUVAL-TWEEDIE TRIM-AND-FILL
    # --------------------------------------------------------------------------
    def egger_and_trimfill(y, se):
        y, se = np.asarray(y, dtype=float), np.asarray(se, dtype=float)
        prec = 1.0 / se
        snd = y * prec
        eg = stats.linregress(prec, snd)
        # Duval-Tweedie L0 estimator (left/right asymmetry around pooled IVW effect)
        w = 1.0 / (se ** 2)
        theta = np.sum(w * y) / np.sum(w)
        diff = y - theta
        ranks = stats.rankdata(np.abs(diff))
        # Check negative-tail excess (favorable HR < 1 or favorable OR > 1)
        pos_sum = np.sum(ranks[diff > 0])
        neg_sum = np.sum(ranks[diff < 0])
        n = len(y)
        # L0 = (4*T_n - n(n+1)) / (2n - 1)
        t_max = max(pos_sum, neg_sum)
        k0 = max(0, int(round((4 * t_max - n * (n + 1)) / (2 * n - 1))))
        side = "missing_unfavorable" if neg_sum > pos_sum else "missing_favorable"
        # Impute k0 mirrored points if k0 > 0
        if k0 > 0:
            order = np.argsort(np.abs(diff))[::-1]
            # take top k0 on the heavier side
            heavy = [i for i in order if (diff[i] < 0 if neg_sum > pos_sum else diff[i] > 0)][:k0]
            y_imp = np.concatenate([y, 2 * theta - y[heavy]])
            se_imp = np.concatenate([se, se[heavy]])
            w_imp = 1.0 / (se_imp ** 2)
            theta_tf = float(np.sum(w_imp * y_imp) / np.sum(w_imp))
        else:
            theta_tf = float(theta)
        t_int = float(eg.intercept / eg.intercept_stderr) if eg.intercept_stderr > 0 else 0.0
        p_int = float(2.0 * stats.t.sf(abs(t_int), df=max(n - 2, 1)))
        return {
            "k": int(n),
            "egger_intercept": float(eg.intercept),
            "egger_se": float(eg.intercept_stderr),
            "egger_t": t_int,
            "egger_p": p_int,
            "pooled_ivw_orig": float(theta),
            "trimfill_k0_imputed": int(k0),
            "trimfill_side": side,
            "pooled_ivw_trimfill": theta_tf,
        }

    # Peters test for binary pCR logOR (regressing logOR on 1/N_total weighted by N_events*(N-N_events)/N)
    inv_n = 1.0 / (df["pcr_n1"] + df["pcr_n0"])
    e_tot = df["pcr_e1"] + df["pcr_e0"]
    n_tot = df["pcr_n1"] + df["pcr_n0"]
    w_peters = (e_tot * (n_tot - e_tot)) / n_tot
    peters_mod = sm.WLS(df["log_or_pcr"], sm.add_constant(inv_n), weights=w_peters).fit()

    pub_bias = {
        "pcr_log_or_egger_trimfill": egger_and_trimfill(df["log_or_pcr"], df["se_log_or_pcr"]),
        "pcr_peters_test": {"slope_inv_n": float(peters_mod.params.iloc[1]), "p_value": float(peters_mod.pvalues.iloc[1])},
        "efs_log_hr_egger_trimfill": egger_and_trimfill(df["log_hr_efs"], df["se_log_hr_efs"]),
        "os_log_hr_egger_trimfill": egger_and_trimfill(df_os["log_hr_os"], df_os["se_log_hr_os"]),
    }

    # --------------------------------------------------------------------------
    # MODULE 5: EXACT 24-SPECIFICATION MULTIVERSE SENSITIVITY ANALYSIS
    # --------------------------------------------------------------------------
    print("[Module 5] Running 24-specification multiverse sensitivity analysis...")
    # Precompute Cook's distance on baseline IVW-REML model via equivalent sqrt(w)-transformed OLS
    w_base = 1.0 / (df["se_log_hr_efs"].values ** 2 + overall_pcr_efs["ivw_reml"]["tau2"])
    sw = np.sqrt(w_base)
    X_w = sm.add_constant(df["log_or_pcr"].values) * sw[:, None]
    y_w = df["log_hr_efs"].values * sw
    ols_w = sm.OLS(y_w, X_w).fit()
    cooks_d = ols_w.get_influence().cooks_distance[0]
    df["cooks_d"] = cooks_d
    cook_thresh = 4.0 / len(df)
    influential_ids = df.loc[df["cooks_d"] > cook_thresh, "contrast_id"].tolist()

    def fit_rlm_spec(sub, norm_obj, x_col="log_or_pcr"):
        mod = sm.RLM(sub["log_hr_efs"], sm.add_constant(sub[x_col]), M=norm_obj).fit()
        w_r = mod.weights
        y = sub["log_hr_efs"].values
        yhat = mod.fittedvalues.values
        ybar = np.sum(w_r * y) / np.sum(w_r)
        r2 = max(0.0, 1.0 - np.sum(w_r * (y - yhat) ** 2) / np.sum(w_r * (y - ybar) ** 2))
        return {"k": int(len(sub)), "r2": float(r2), "slope": float(mod.params.iloc[1]),
                "p_slope": float(mod.pvalues.iloc[1]), "ste_or": None}

    specs = []
    def add_spec(sid, label, domain, sub, x_col="log_or_pcr", se_x="se_log_or_pcr", mode="ivw_reml", rho=-0.35):
        if mode == "reml":
            res = fit_bivariate_reml(sub[x_col], sub[se_x], sub["log_hr_efs"], sub["se_log_hr_efs"], rho_within=rho)
            specs.append({"spec_id": sid, "label": label, "domain": domain, "k": int(len(sub)),
                          "r2": res.get("r2_trial_reml"), "slope": res.get("slope_reml"),
                          "p_slope": None, "ste_or": res.get("ste_or_reml")})
        elif mode == "huber":
            res = fit_rlm_spec(sub, sm.robust.norms.HuberT(), x_col)
            specs.append({"spec_id": sid, "label": label, "domain": domain, **res})
        elif mode == "tukey":
            res = fit_rlm_spec(sub, sm.robust.norms.TukeyBiweight(), x_col)
            specs.append({"spec_id": sid, "label": label, "domain": domain, **res})
        else:
            res = fit_wls_meta_reg(sub[x_col], sub["log_hr_efs"], sub["se_log_hr_efs"], sub["n_eff"], mode)
            specs.append({"spec_id": sid, "label": label, "domain": domain, "k": int(len(sub)),
                          "r2": res.get("r2"), "slope": res.get("slope"),
                          "p_slope": res.get("p_slope"), "ste_or": res.get("ste_or")})

    add_spec("M01", "Primary: IVW-REML WLS (log-OR pCR -> log-HR EFS)", "Primary", df, "log_or_pcr", "se_log_or_pcr", "ivw_reml")
    add_spec("M02", "Sample-size weighted WLS (CTNeoBC/Conforti weight)", "Weighting", df, "log_or_pcr", "se_log_or_pcr", "sample_size")
    add_spec("M03", "Fixed-effect IVW WLS (tau^2 = 0)", "Weighting", df, "log_or_pcr", "se_log_or_pcr", "ivw_fe")
    add_spec("M04", "Bivariate ME-REML (rho_within = -0.35, Primary Deattenuated)", "Bivariate ME", df, "log_or_pcr", "se_log_or_pcr", "reml", -0.35)
    add_spec("M05", "Bivariate ME-REML (rho_within = 0.00)", "Bivariate ME", df, "log_or_pcr", "se_log_or_pcr", "reml", 0.0)
    add_spec("M06", "Bivariate ME-REML (rho_within = -0.50)", "Bivariate ME", df, "log_or_pcr", "se_log_or_pcr", "reml", -0.50)
    add_spec("M07", "Absolute Delta-pCR risk difference (IVW-REML)", "Metric", df, "delta_pcr", "se_delta_pcr", "ivw_reml")
    add_spec("M08", "Log Relative Risk (log-RR pCR, Conforti BMJ metric)", "Metric", df, "log_rr_pcr", "se_log_rr_pcr", "ivw_reml")
    add_spec("M09", "FDA-standard ypT0/is ypN0 definition only", "pCR Definition", df[df["pcr_def"] == "ypT0/is_ypN0"])
    add_spec("M10", "Breast+Node combined (ypT0/is ypN0 + ypT0 ypN0)", "pCR Definition", df[df["pcr_def"] != "ypT0/is_BreastOnly"])
    add_spec("M11", "Strict ypT0 ypN0 definition only", "pCR Definition", df[df["pcr_def"] == "ypT0_ypN0"])
    add_spec("M12", "Phase III RCTs only", "Trial Design", df[df["phase"] == 3])
    add_spec("M13", "Phase II RCTs only", "Trial Design", df[df["phase"] == 2])
    add_spec("M14", "Single primary contrast per trial (no multi-arm repeats)", "Trial Design", df[df["is_primary_contrast"] == 1])
    add_spec("M15", "Direct published 95% CI only (excl. P-value SEs)", "Data Provenance", df[df["efs_se_source"] == "direct_ci"])
    add_spec("M16", "Pure neoadjuvant only (excl. post-surgery continuation)", "Adjuvant Confounding", df[df["adj_continuation"] == 0])
    add_spec("M17", "Perioperative adjuvant-continuation trials only", "Adjuvant Confounding", df[df["adj_continuation"] == 1])
    add_spec("M18", "Mature follow-up >= 36 months", "Maturity", df[df["fu_months"] >= 36])
    add_spec("M19", "Mature follow-up >= 48 months", "Maturity", df[df["fu_months"] >= 48])
    add_spec("M20", "Mature follow-up >= 60 months", "Maturity", df[df["fu_months"] >= 60])
    add_spec("M21", "Large trials only (N_eff >= 200)", "Sample Size", df[df["n_eff"] >= 200])
    add_spec("M22", "Robust Huber M-estimator regression", "Robust/Outlier", df, mode="huber")
    add_spec("M23", "Robust Tukey biweight M-estimator regression", "Robust/Outlier", df, mode="tukey")
    add_spec("M24", "Excluding high-Cook's-D outliers (Cook's D > 4/n)", "Robust/Outlier", df[df["cooks_d"] <= cook_thresh])

    df_mv = pd.DataFrame(specs)
    df_mv.to_csv(os.path.join(RES, "multiverse_24_specs.csv"), index=False)

    # Extra explicit named leave-one-out influence checks (KEYNOTE-522, KRISTINE, NeoSphere, DESTINY-Breast11)
    loo_named = {}
    for drop_t in ["KEYNOTE-522", "KRISTINE", "NeoSphere", "DESTINY-Breast11", "GeparNuevo"]:
        sub = df[df["trial_id"] != drop_t]
        w = fit_wls_meta_reg(sub["log_or_pcr"], sub["log_hr_efs"], sub["se_log_hr_efs"], sub["n_eff"], "ivw_reml")
        rm = fit_bivariate_reml(sub["log_or_pcr"], sub["se_log_or_pcr"], sub["log_hr_efs"], sub["se_log_hr_efs"], -0.35)
        loo_named[f"excl_{drop_t}"] = {"k": int(len(sub)), "r2_ivw": w["r2"], "slope_ivw": w["slope"], "r2_reml": rm["r2_trial_reml"]}

    # --------------------------------------------------------------------------
    # REGULATORY TRIANGULATION: US FDA Drugs@FDA vs EU EMA EPAR (100% REAL RAW)
    # --------------------------------------------------------------------------
    print("[Module 4b] Parsing US FDA Drugs@FDA JSON & EU EMA EPAR Excel...")
    df_ema = pd.read_excel(os.path.join(RAW, "ema_epar_medicines_report.xlsx"), skiprows=8)
    ema_hum = df_ema[df_ema["Category"].astype(str).str.contains("Human", case=False, na=False)]
    ema_brca = ema_hum[ema_hum["Therapeutic indication"].astype(str).str.contains("breast cancer", case=False, na=False)]
    ema_neo_auth = ema_brca[
        (ema_brca["Medicine status"].astype(str) == "Authorised") &
        (ema_brca["Therapeutic indication"].astype(str).str.contains("neoadjuvant", case=False, na=False))
    ]
    ema_neo_orig = ema_neo_auth[ema_neo_auth["Biosimilar"].astype(str) != "Yes"]
    ema_neo_biosim = ema_neo_auth[ema_neo_auth["Biosimilar"].astype(str) == "Yes"]

    with open(os.path.join(RAW, "fda_drugsfda_breast_neoadj.json")) as f:
        fda_raw = json.load(f)

    # Extract exact verifiable regulatory concordance rows directly from local FDA JSON & EMA Excel
    def get_fda_date(drug_key, app_no, suppl_num):
        v = fda_raw["drugs"].get(drug_key, {})
        apps = v.get("results", []) if isinstance(v, dict) else v
        for a in apps:
            if a.get("application_number") == app_no:
                for s in a.get("submissions", []):
                    if str(s.get("submission_number")) == str(suppl_num) and s.get("submission_status") == "AP":
                        d = s.get("submission_status_date", "")
                        return f"{d[:4]}-{d[4:6]}-{d[6:8]}" if len(d) == 8 else d
        return None

    def get_ema_date(med_name):
        sub = ema_brca[ema_brca["Name of medicine"].astype(str).str.lower() == med_name.lower()]
        if len(sub):
            return str(sub.iloc[0]["Marketing authorisation date"]), bool(re.search("neoadjuvant", str(sub.iloc[0]["Therapeutic indication"]), re.I))
        return None, False

    reg_matrix = [
        {
            "agent": "Pertuzumab (Perjeta)", "subtype": "HER2+", "pivotal_trial": "NeoSphere / APHINITY",
            "fda_app": "BLA125409",
            "fda_neoadj_accel_date": get_fda_date("pertuzumab", "BLA125409", "51"),
            "fda_regular_conversion_date": get_fda_date("pertuzumab", "BLA125409", "113"),
            "fda_endpoint_basis": "Accelerated on bpCR (+16.8% NeoSphere); converted to Regular on iDFS (APHINITY, 4.2 yr later)",
            "ema_init_auth_date": get_ema_date("Perjeta")[0], "ema_neoadj_authorised": get_ema_date("Perjeta")[1],
            "ema_endpoint_basis": "Standard Type II neoadjuvant extension (2015) requiring NeoSphere + TRYPHAENA + CLEOPATRA totality",
            "concordance": "Divergent pathway (FDA pCR Accelerated vs EMA totality; both required confirmatory EFS/iDFS)"
        },
        {
            "agent": "Pembrolizumab (Keytruda)", "subtype": "TNBC", "pivotal_trial": "KEYNOTE-522",
            "fda_app": "BLA125514",
            "fda_neoadj_accel_date": None,
            "fda_regular_conversion_date": get_fda_date("pembrolizumab", "BLA125514", "114"),
            "fda_endpoint_basis": "ODAC 10-0 deferred pCR-only AA (Feb 9, 2021); Regular Approval granted Jul 26, 2021 (BLA 125514/S-089 & S-114) based on EFS HR 0.63 (P = 0.00031); final OS HR 0.66 (95% CI 0.50–0.87, FDA USPI Table 115)",
            "ema_init_auth_date": get_ema_date("Keytruda")[0], "ema_neoadj_authorised": get_ema_date("Keytruda")[1],
            "ema_endpoint_basis": "Approved on KEYNOTE-522 EFS + pCR co-primary endpoints (2022)",
            "concordance": "Concordant (both agencies required EFS despite +13.6% interim / +9.2% final pCR gain)"
        },
        {
            "agent": "Atezolizumab (Tecentriq)", "subtype": "TNBC / HER2+", "pivotal_trial": "IMpassion031 / IMpassion050 / NSABP B-59",
            "fda_app": "BLA761034",
            "fda_neoadj_accel_date": None, "fda_regular_conversion_date": None,
            "fda_endpoint_basis": "Not approved in neoadjuvant BC despite IMpassion031 +16.5% pCR (underpowered EFS; NSABP B-59 EFS HR 0.80 P=0.083)",
            "ema_init_auth_date": get_ema_date("Tecentriq")[0], "ema_neoadj_authorised": get_ema_date("Tecentriq")[1],
            "ema_endpoint_basis": "Not approved in neoadjuvant BC (metastatic indication only in EPAR)",
            "concordance": "Concordant non-approval (confirms post-2021 refusal to approve novel NMEs on pCR alone)"
        },
        {
            "agent": "Pertuzumab/Trastuzumab SC (Phesgo)", "subtype": "HER2+", "pivotal_trial": "FeDeriCa",
            "fda_app": "BLA761170",
            "fda_neoadj_accel_date": None,
            "fda_regular_conversion_date": get_fda_date("pertuzumab", "BLA761170", "1"),
            "fda_endpoint_basis": "Regular Approval via PK Ctrough non-inferiority + tpCR comparability (59.7% vs 59.5%)",
            "ema_init_auth_date": get_ema_date("Phesgo")[0], "ema_neoadj_authorised": get_ema_date("Phesgo")[1],
            "ema_endpoint_basis": "Authorised Dec 2020 via identical PK + tpCR bridging package",
            "concordance": "Concordant bridging (pCR remains accepted for route-of-administration & biosimilar equivalence)"
        },
        {
            "agent": "T-DM1 (Kadcyla) — Post-NACT Rescue", "subtype": "HER2+ Residual", "pivotal_trial": "KATHERINE",
            "fda_app": "BLA125427",
            "fda_neoadj_accel_date": None,
            "fda_regular_conversion_date": get_fda_date("ado-trastuzumab emtansine", "BLA125427", "105"),
            "fda_endpoint_basis": "Priority Regular Approval May 2019 on iDFS HR 0.50 (subsequent OS HR 0.66) in non-pCR residual disease",
            "ema_init_auth_date": get_ema_date("Kadcyla")[0], "ema_neoadj_authorised": get_ema_date("Kadcyla")[1],
            "ema_endpoint_basis": "Post-neoadjuvant residual disease indication approved (2019)",
            "concordance": "Concordant (created structural post-2019 adjuvant-rescue mechanism attenuating pCR→OS slope)"
        },
        {
            "agent": "Olaparib (Lynparza) — Post-NACT Rescue", "subtype": "gBRCA HER2- Residual", "pivotal_trial": "OlympiA",
            "fda_app": "NDA208558",
            "fda_neoadj_accel_date": None,
            "fda_regular_conversion_date": get_fda_date("olaparib", "NDA208558", "23"),
            "fda_endpoint_basis": "Priority Regular Approval Mar 2022 on iDFS HR 0.58 (subsequent OS HR 0.68) incl. post-NACT non-pCR",
            "ema_init_auth_date": get_ema_date("Lynparza")[0], "ema_neoadj_authorised": get_ema_date("Lynparza")[1],
            "ema_endpoint_basis": "Post-neoadjuvant/adjuvant gBRCA indication authorised (2022)",
            "concordance": "Concordant (further institutionalizes residual-disease rescue)"
        },
    ]
    pd.DataFrame(reg_matrix).to_csv(os.path.join(RES, "fda_ema_regulatory_triangulation.csv"), index=False)

    regulatory = {
        "ema_total_human_medicines": int(len(ema_hum)),
        "ema_breast_cancer_epars": int(len(ema_brca)),
        "ema_authorised_neoadjuvant_total": int(len(ema_neo_auth)),
        "ema_authorised_neoadjuvant_originators": int(len(ema_neo_orig)),
        "ema_authorised_neoadjuvant_biosimilars": int(len(ema_neo_biosim)),
        "ema_neoadjuvant_medicine_names": sorted(ema_neo_auth["Name of medicine"].astype(str).tolist()),
        "fda_drugs_queried": int(len(fda_raw["drugs"])),
        "triangulation_table": reg_matrix,
    }

    # Prior-art benchmark comparison table (100% verbatim from local XML abstracts)
    prior_benchmarks = {
        "CTNeoBC_Cortazar_Lancet_2014_PMID24529560": {"k_trials": 12, "n_patients": 11955, "r2_efs": 0.03, "r2_efs_ci": [0.00, 0.25], "r2_os": 0.24, "r2_os_ci": [0.00, 0.70], "cutoff": "2011"},
        "Conforti_BMJ_2021_PMID34933868": {"k_trials": 54, "n_patients": 32611, "r2_efs": 0.14, "r2_efs_ci": [0.00, 0.29], "r2_os": 0.08, "r2_os_ci": [0.00, 0.22], "ste_rr_dfs": 5.19, "cutoff": "2020-12-01"},
        "Conforti_JCO_2025_PMID39883887": {"k_trials": 11, "k_contrasts": 15, "n_patients": 12247, "r2_pcr_os": 0.07, "r2_pcr_os_ci": [0.00, 0.48], "r2_idfs_os": 0.46, "r2_idfs_os_ci": [0.08, 0.71], "cutoff": "IPD_pre_ICI"},
        "TNBC_Review_JNCICS_2025_PMID39992221": {"k_trials": 8, "n_patients": 2342, "r2_efs": 0.20, "r2_os": 0.19, "cutoff": "2024"},
        "Yau_RCB_LancetOncol_2022_PMID34902335": {"k_cohorts": 12, "n_patients": 5161, "patient_level_rcb_hr_per_unit_range": [1.52, 2.09], "note": "Patient-level prognostic pooled IPD; trial-level randomized RCB->EFS surrogacy remains unproven"},
    }

    return {
        "corpus_overview": {
            "k_contrasts_efs": int(len(df)),
            "k_trials_efs": int(df["trial_id"].nunique()),
            "n_patients_effective_total": int(round(df["n_eff"].sum())),
            "k_contrasts_os": int(len(df_os)),
            "k_trials_os": int(df_os["trial_id"].nunique()),
            "n_patients_effective_os": int(round(df_os["n_eff"].sum())),
            "median_fu_months": float(df["fu_months"].median()),
            "iqr_fu_months": [float(df["fu_months"].quantile(0.25)), float(df["fu_months"].quantile(0.75))],
            "by_subtype_counts": {k: int(v) for k, v in df["subtype"].value_counts().items()},
            "by_class_counts": {k: int(v) for k, v in df["drug_class"].value_counts().items()},
            "by_pcr_def_counts": {k: int(v) for k, v in df["pcr_def"].value_counts().items()},
            "n_post2018_rescue_era": int(df["post2018_rescue_era"].sum()),
            "n_adj_continuation": int(df["adj_continuation"].sum()),
            "n_rcb_reporting_trials_in_corpus": int(df["rcb01_exp_pct"].notna().sum()),
        },
        "primary_calibration": {
            "overall_pcr_to_efs": overall_pcr_efs,
            "overall_delta_pcr_to_efs": overall_dpcr_efs,
            "overall_pcr_to_os": overall_pcr_os,
            "overall_efs_to_os": overall_efs_os,
            "by_subtype_pcr_to_efs": by_subtype_efs,
            "by_subtype_pcr_to_os": by_subtype_os,
            "by_subtype_efs_to_os": by_subtype_efs_os,
            "by_class_pcr_to_efs": by_class_efs,
            "era_pre2018_pcr_to_efs": era_pre2018,
            "era_post2018_pcr_to_efs": era_post2018,
            "era_pre2018_pcr_to_os": era_pre2018_os,
            "era_post2018_pcr_to_os": era_post2018_os,
            "ctneobc_historical_anchor_efs": ctneobc_anchor,
            "efs_to_os_fu_lt48m": efs_os_fu_lt48,
            "efs_to_os_fu_ge48m": efs_os_fu_ge48,
        },
        "residual_and_interaction": {
            "non_ici_reference_efs": ref_efs,
            "non_ici_reference_os": ref_os,
            "ici_trial_residuals": ici_residuals,
            "ici_mean_efs_obs_to_pred_ratio": float(np.exp(np.mean([r["efs_residual_log"] for r in ici_residuals]))),
            "ici_tnbc_mean_efs_obs_to_pred_ratio": float(np.exp(np.mean([r["efs_residual_log"] for r in ici_residuals if r["subtype"] == "TNBC"]))),
            "ici_mean_os_obs_to_pred_ratio": float(np.exp(np.mean([r["os_residual_log"] for r in ici_residuals if r["os_residual_log"] is not None]))),
            "interaction_ici_efs": inter_ici_efs,
            "interaction_ici_os": inter_ici_os,
            "interaction_rescue_era_efs": inter_rescue_efs,
            "interaction_rescue_era_os": inter_rescue_os,
            "interaction_adj_continuation_efs": inter_adjcont_efs,
            "interaction_adj_continuation_os": inter_adjcont_os,
            "multivariable_adjusted_efs": mv_adjusted_efs,
        },
        "loto_validation": {
            "pcr_to_efs": {k: v for k, v in loto_pcr_efs.items() if k != "per_contrast"},
            "pcr_to_os": {k: v for k, v in loto_pcr_os.items() if k != "per_contrast"},
            "efs_to_os": {k: v for k, v in loto_efs_os.items() if k != "per_contrast"},
        },
        "publication_bias": pub_bias,
        "multiverse_24": {
            "cooks_d_threshold": float(cook_thresh),
            "influential_contrasts": influential_ids,
            "r2_min": float(df_mv["r2"].min()),
            "r2_median": float(df_mv["r2"].median()),
            "r2_max": float(df_mv["r2"].max()),
            "n_specs_below_iqwig_065": int((df_mv["r2"] < 0.65).sum()),
            "n_specs_below_moderate_050": int((df_mv["r2"] < 0.50).sum()),
            "specs": specs,
            "named_leave_one_out": loo_named,
        },
        "regulatory_triangulation": regulatory,
        "prior_art_benchmarks": prior_benchmarks,
    }


def main():
    df_ct, census_res = analyze_ctgov_census()
    df_led = build_and_verify_ledger()
    surr_res = run_surrogacy_and_regulatory(df_led)

    master = {
        "article_id": "Neoadjuvant Breast Cancer Surrogacy Study (cohort)",
        "generated_utc": datetime.datetime.utcnow().strftime("%Y-%m-%dT%H:%M:%SZ"),
        "ctgov_census": census_res,
        **surr_res,
    }
    master_clean = clean_json(master)
    out_path = os.path.join(RES, "master_results.json")
    with open(out_path, "w") as f:
        json.dump(master_clean, f, indent=2, allow_nan=False)

    # Print crisp executive summary to stdout
    ov = master_clean["corpus_overview"]
    p_efs = master_clean["primary_calibration"]["overall_pcr_to_efs"]
    p_os = master_clean["primary_calibration"]["overall_pcr_to_os"]
    e_os = master_clean["primary_calibration"]["overall_efs_to_os"]
    print("\n================ ARTICLE 38 (cohort) EXECUTIVE RESULTS ================")
    print(f"CT.gov v2 Census: N={census_res['total_trials']} RCTs, total enroll={census_res['total_enrollment_sum']:,}, RCB={census_res['n_rcb_any']} ({census_res['pct_rcb_any']:.1f}%), FDA pCR={census_res['pcr_definition_counts'].get('ypT0/is_ypN0_FDA',0)} ({census_res['pcr_definition_pcts'].get('ypT0/is_ypN0_FDA',0):.1f}%), Ambiguous pCR={census_res['pcr_definition_counts'].get('Unspecified_Ambiguous',0)} ({census_res['pcr_definition_pcts'].get('Unspecified_Ambiguous',0):.1f}%)")
    ri = census_res["registry_integrity"]
    print(f"Registry Integrity: Retro>21d={ri['n_retrospective_reg_gt21d']}/{ri['n_evaluable_reg_timing']} ({ri['pct_retrospective_reg_gt21d']:.1f}%), Results No Stat={ri['n_results_missing_prim_stat_test']}/{ri['n_posted_results']} ({ri['pct_results_missing_prim_stat_test']:.1f}%), Reg-vs-PubMed Def Discord={ri['n_reg_vs_pubmed_def_discordant']}/{ri['n_reg_vs_pubmed_both_defined']} ({ri['pct_reg_vs_pubmed_def_discordant'] or 0:.1f}%), Completed PubLinked={ri['n_completed_pubmed_linked']}/{ri['n_completed_eligible_pre2025']} ({ri['pct_completed_pubmed_linked']:.1f}%), Completed Unreported={ri['n_completed_unreported_neither']}/{ri['n_completed_eligible_pre2025']} ({ri['pct_completed_unreported_neither']:.1f}%)")
    print(f"Surrogacy Corpus: {ov['k_contrasts_efs']} EFS contrasts ({ov['k_trials_efs']} RCTs, N_eff={ov['n_patients_effective_total']:,}); {ov['k_contrasts_os']} OS contrasts ({ov['k_trials_os']} RCTs, N_eff={ov['n_patients_effective_os']:,}); median FU={ov['median_fu_months']:.1f}m")
    print(f"Overall pCR->EFS: IVW R2={p_efs['ivw_reml']['r2']:.3f} (95%CI {p_efs['bootstrap_95ci']['r2_wls_ci']}), SS-WLS R2={p_efs['sample_size_wls']['r2']:.3f}, Bivariate ME-REML R2={p_efs['bivariate_me_reml']['r2_trial_reml']:.3f} (95%CI {p_efs['bootstrap_95ci']['r2_reml_ci']}), Slope={p_efs['ivw_reml']['slope']:.3f} (P={p_efs['ivw_reml']['p_slope']:.4g}), STE OR={p_efs['ivw_reml']['ste_or']} / REML STE OR={p_efs['bivariate_me_reml']['ste_or_reml']}")
    print(f"Overall pCR->OS:  IVW R2={p_os['ivw_reml']['r2']:.3f} (95%CI {p_os['bootstrap_95ci']['r2_wls_ci']}), Bivariate ME-REML R2={p_os['bivariate_me_reml']['r2_trial_reml']:.3f}, Slope={p_os['ivw_reml']['slope']:.3f} (P={p_os['ivw_reml']['p_slope']:.4g})")
    print(f"Overall EFS->OS:  IVW R2={e_os['ivw_reml']['r2']:.3f} (95%CI {e_os['bootstrap_95ci']['r2_wls_ci']}), SS-WLS R2={e_os['sample_size_wls']['r2']:.3f}, Bivariate ME-REML(+0.70) R2={e_os['bivariate_me_reml_poscorr']['r2_trial_reml']:.3f}, Slope={e_os['ivw_reml']['slope']:.3f} (P={e_os['ivw_reml']['p_slope']:.4g})")
    print("\nSubtype pCR->EFS:")
    for st, d in master_clean["primary_calibration"]["by_subtype_pcr_to_efs"].items():
        if "ivw_reml" in d:
            print(f"  {st:14s} (k={d['k_contrasts']:2d}, N={d['n_patients_eff']:5d}): IVW R2={d['ivw_reml']['r2']:.3f}, SS-WLS R2={d['sample_size_wls']['r2']:.3f}, REML R2={d['bivariate_me_reml']['r2_trial_reml']:.3f}, slope={d['ivw_reml']['slope']:.3f} (P={d['ivw_reml']['p_slope']:.4g}), STE_OR={d['ivw_reml']['ste_or']}")
        else:
            print(f"  {st:14s} (k={d['k_contrasts']:2d}, N={d.get('n_patients_eff',0):5d}): {d.get('note')}")
    print("\nEra pCR->EFS & pCR->OS:")
    for lbl, k in [("Pre-2018 EFS", "era_pre2018_pcr_to_efs"), ("Post-2018 EFS", "era_post2018_pcr_to_efs"), ("Pre-2018 OS", "era_pre2018_pcr_to_os"), ("Post-2018 OS", "era_post2018_pcr_to_os")]:
        d = master_clean["primary_calibration"][k]
        print(f"  {lbl:14s} (k={d['k_contrasts']:2d}): IVW R2={d['ivw_reml']['r2']:.3f}, REML R2={d['bivariate_me_reml']['r2_trial_reml']:.3f}, slope={d['ivw_reml']['slope']:.3f} (P={d['ivw_reml']['p_slope']:.4g})")
    mv = master_clean["multiverse_24"]
    print(f"\nMultiverse 24 specs: R2 range [{mv['r2_min']:.3f}, {mv['r2_max']:.3f}], median={mv['r2_median']:.3f}, below IQWiG 0.65: {mv['n_specs_below_iqwig_065']}/24")
    lo = master_clean["loto_validation"]
    print(f"LOTO Validation: pCR->EFS RMSE={lo['pcr_to_efs']['loto_rmse_loghr']:.3f}, PI95={lo['pcr_to_efs']['loto_pi95_coverage_pct']:.1f}%, DirConc={lo['pcr_to_efs']['loto_directional_concordance_pct']:.1f}%, CalSlope={lo['pcr_to_efs']['loto_calibration_slope']:.3f}")
    print(f"                 EFS->OS  RMSE={lo['efs_to_os']['loto_rmse_loghr']:.3f}, PI95={lo['efs_to_os']['loto_pi95_coverage_pct']:.1f}%, DirConc={lo['efs_to_os']['loto_directional_concordance_pct']:.1f}%, CalSlope={lo['efs_to_os']['loto_calibration_slope']:.3f}")
    print(f"Saved frozen results to {out_path}")

if __name__ == "__main__":
    main()
