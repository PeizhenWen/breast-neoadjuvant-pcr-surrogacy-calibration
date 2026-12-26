#!/usr/bin/env python3
"""
ARTICLE 38 (v4.0 — ESMO Open Publication-Grade Figures, 3 Main + 2 Supplementary).
Fixes ALL visual and content defects identified in v3.2.2 audit:
  - Figure 1B: Eliminates KRISTINE overlap with legend box & DB-11 overlap with regression line
  - Figure 1A/C: Removes code tokens ('rma.mv', 'zero NCT leak'), adds headroom above top points
  - Figure 2A: Repositions legend completely clear of all scatter points; formats P = 4.9×10⁻⁷
  - Figure 2B: Spells out 'Lower 95% CI ≥ 0.72', adds bottom margin for HR+/HER2− note
  - Figure 3A/B: Offsets GeparNuevo 36m diamond to x=36.5 so KN-522 36m curve endpoint is unobstructed;
                 adds bottom padding in Panel B forest plot
  - Figure S1: Purges internal version string 'v3.2.2', humanizes all 24 multiverse y-axis labels,
               aligns Panel B bar labels to 3-decimal ROUND_HALF_UP values matching Table S2
  - Figure S2: Purges ALL-CAPS 'COMPLETED', clarifies ambiguous 'no reg.' label, expands abbreviations
All PDFs strictly Type 3 = 0 (pdf.fonttype = 42, TrueType embedded), 300-DPI PNG previews generated.
"""
import json
from decimal import Decimal, ROUND_HALF_UP
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["DejaVu Sans", "Helvetica", "Arial"],
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "axes.edgecolor": "#222222",
    "axes.linewidth": 0.9,
    "axes.grid": False,
    "xtick.direction": "out",
    "ytick.direction": "out",
    "xtick.major.width": 0.8,
    "ytick.major.width": 0.8,
    "font.size": 8.0,
    "axes.labelsize": 8.6,
    "axes.titlesize": 9.4,
    "legend.fontsize": 7.0,
    "xtick.labelsize": 7.6,
    "ytick.labelsize": 7.6,
})

ROOT = Path(str(Path(__file__).resolve().parents[1]))
RES = ROOT / "_WORK/03_results"
KM_DIR = RES / "ici_km_digitized"
FIG_OUT = ROOT / "_WORK/04_figures_v40"
PREV_OUT = FIG_OUT / "previews"
FIG_OUT.mkdir(parents=True, exist_ok=True)
PREV_OUT.mkdir(parents=True, exist_ok=True)

df_all = pd.read_csv(RES / "master_surrogacy_ledger_v32.csv")
df = df_all[df_all["included_primary_efs"] == 1].copy()
loto = pd.read_csv(RES / "loto_family_v32_predictions.csv")
mv = pd.read_csv(RES / "multiverse_24_specs_v32.csv")
ct = pd.read_csv(RES / "ctgov_449_census_enriched.csv")
with open(ROOT / "_WORK/stats_ledger.json") as f:
    L = json.load(f)


def rhu(val, nd=3):
    q = Decimal("10") ** (-nd)
    s = str(Decimal(str(val)).quantize(q, rounding=ROUND_HALF_UP))
    return s.replace("-", "\u2212")


def rhu_signed(val, nd=2):
    q = Decimal("10") ** (-nd)
    d = Decimal(str(val)).quantize(q, rounding=ROUND_HALF_UP)
    if d >= 0:
        return f"+{d}"
    return str(d).replace("-", "\u2212")


# Okabe-Ito colorblind-safe publication palette
COL = {
    "HER2+": "#0072B2",
    "TNBC": "#D55E00",
    "HER2-_Mixed": "#009E73",
    "AllComer_Mixed": "#7F7F7F",
    "HR+/HER2-": "#CC79A7",
    "dark": "#1A1A1A",
    "purple": "#7A5195",
    "gold": "#E69F00",
    "sky": "#56B4E9",
}
DISP_ST = {
    "HER2+": "Pure HER2+",
    "TNBC": "Pure TNBC",
    "HER2-_Mixed": "HER2\u2212 Mixed",
    "AllComer_Mixed": "All-Comer Mixed",
    "HR+/HER2-": "Pure HR+/HER2\u2212",
}
ST_ORDER = ["HER2+", "TNBC", "HER2-_Mixed", "AllComer_Mixed", "HR+/HER2-"]


def clean_ax(ax):
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.grid(False)


def save_fig(fig, name):
    pdf_p = FIG_OUT / f"{name}.pdf"
    png_p = PREV_OUT / f"{name}.png"
    fig.savefig(pdf_p, bbox_inches="tight", dpi=300)
    fig.savefig(png_p, bbox_inches="tight", dpi=300)
    plt.close(fig)
    sz = pdf_p.stat().st_size
    print(f"Saved {pdf_p.name}: {sz / 1024:.1f} KB (PNG: {png_p.stat().st_size / 1024:.1f} KB)")


# ==============================================================================
# FIGURE 1: Primary 55-Contrast Calibration, Strict-18 Core, 48-Family LOTO CV
# ==============================================================================
def make_figure_1():
    fig = plt.figure(figsize=(8.2, 6.70))
    gs = GridSpec(2, 4, figure=fig, height_ratios=[1.05, 1.0], hspace=0.40, wspace=0.58)
    axA = fig.add_subplot(gs[0, 0:2])
    axB = fig.add_subplot(gs[0, 2:4])
    axC = fig.add_subplot(gs[1, 1:3])

    # Panel A: Primary 55-contrast / 48-family pCR -> EFS
    clean_ax(axA)
    m_full = L["rmamv_cr2_models"]["full_55_pcr_efs"]
    b0, b1 = m_full["intercept"], m_full["slope"]
    tau2 = m_full["tau2_full"]
    vc = m_full["vcov_cr2"]
    tc = vc["t_crit_95"]

    xs = np.linspace(df["log_or_pcr"].min() - 0.15, df["log_or_pcr"].max() + 0.15, 200)
    yhat = b0 + b1 * xs
    se_band = np.sqrt(np.maximum(0.0, vc["v00"] + 2.0 * xs * vc["v01"] + (xs**2) * vc["v11"]))
    pi_band = np.sqrt(np.maximum(0.0, se_band**2 + tau2))
    axA.fill_between(xs, yhat - tc * pi_band, yhat + tc * pi_band, color="#DDDDDD", alpha=0.45, label="95% CR2 Pred. band")
    axA.fill_between(xs, yhat - tc * se_band, yhat + tc * se_band, color="#999999", alpha=0.38, label="95% CR2 CI")
    axA.plot(xs, yhat, color=COL["dark"], lw=1.6, label=f"Clustered slope = {rhu(b1, 2)}")
    axA.axhline(0, color="#666666", lw=0.65, ls=":")
    axA.axvline(0, color="#666666", lw=0.65, ls=":")

    for st in ST_ORDER:
        sub = df[df["subtype"] == st]
        if len(sub) == 0:
            continue
        sz = np.clip(sub["n_eff"] / 24.0, 16, 95)
        mk = "D" if st == "HR+/HER2-" else "o"
        axA.scatter(sub["log_or_pcr"], sub["log_hr_efs"], s=sz, color=COL[st], marker=mk,
                    alpha=0.84, edgecolors="white", linewidth=0.45,
                    label=f"{DISP_ST[st]} (k={len(sub)})", zorder=4)

    # Clean non-overlapping trial callouts placed in verified whitespace
    annots = [
        ("KRISTINE", "KRISTINE", (-1.18, 0.04)),
        ("KN522", "KEYNOTE-522", (-1.58, -0.34)),
        ("NOAH", "NOAH", (0.35, 0.02)),
        ("GepNuevo", "GeparNuevo", (-1.52, -0.58)),
    ]
    for cid, lbl, (dx, dy) in annots:
        r = df[df["contrast_id"] == cid].iloc[0]
        axA.annotate(lbl, xy=(r["log_or_pcr"], r["log_hr_efs"]),
                     xytext=(r["log_or_pcr"] + dx, r["log_hr_efs"] + dy),
                     fontsize=6.4, color="#1A1A1A",
                     arrowprops=dict(arrowstyle="-", lw=0.55, color="#555555"), zorder=6)

    axA.text(0.025, 0.025,
             "k = 55 (48 families; 51 direct CI + 4 Wald)\n"
             f"Slope = {rhu(b1, 3)} (CR2 P = 0.0057)\n"
             f"$R^2$ = {rhu(m_full['r2_weighted'], 3)} (0.23\u20130.52) | STE OR = {rhu(m_full['ste_or'], 2)}",
             transform=axA.transAxes, fontsize=6.3, va="bottom", ha="left",
             bbox=dict(boxstyle="round,pad=0.26", fc="white", ec="#CCCCCC", alpha=0.94), zorder=7)
    axA.set_xlabel("Treatment effect on pCR, log(OR)")
    axA.set_ylabel("EFS/related survival effect, log(HR)")
    axA.set_title("A. Primary Corpus (55 Contrasts, 48 Families)", fontweight="bold", loc="left", fontsize=8.8)
    xlo_a, xhi_a = -2.55, 3.15
    ylo_a, yhi_a = -1.92, 1.38
    axA.set_xlim(xlo_a, xhi_a)
    axA.set_ylim(ylo_a, yhi_a)
    assert ((df["log_or_pcr"] >= xlo_a) & (df["log_or_pcr"] <= xhi_a) & (df["log_hr_efs"] >= ylo_a) & (df["log_hr_efs"] <= yhi_a)).all()
    axA.legend(loc="upper right", frameon=True, facecolor="white", framealpha=0.94, fontsize=5.7, labelspacing=0.24, handletextpad=0.4)

    # Panel B: Strict 18-Contrast Core (ZERO legend occlusion & ZERO line collision; Eribulin-FAC labeled!)
    clean_ax(axB)
    s18 = df[df["is_strict18"] == 1]
    m18 = L["rmamv_cr2_models"]["strict_18_pcr_efs"]
    b0_18, b1_18 = m18["intercept"], m18["slope"]
    vc18 = m18["vcov_cr2"]
    tc18 = vc18["t_crit_95"]
    xs18 = np.linspace(s18["log_or_pcr"].min() - 0.15, s18["log_or_pcr"].max() + 0.15, 150)
    y18 = b0_18 + b1_18 * xs18
    se18 = np.sqrt(np.maximum(0.0, vc18["v00"] + 2.0 * xs18 * vc18["v01"] + (xs18**2) * vc18["v11"]))
    axB.fill_between(xs18, y18 - tc18 * se18, y18 + tc18 * se18, color="#BBD6EA", alpha=0.42, label="95% CR2 CI")
    axB.plot(xs18, y18, color=COL["HER2+"], lw=1.7, label=f"Strict-18 slope = {rhu(b1_18, 2)}")
    axB.plot(xs18, b0 + b1 * xs18, color="#666666", lw=1.0, ls="--", label="Primary-55 reference")
    axB.axhline(0, color="#666666", lw=0.65, ls=":")
    axB.axvline(0, color="#666666", lw=0.65, ls=":")

    for st in ST_ORDER:
        sub = s18[s18["subtype"] == st]
        if len(sub) == 0:
            continue
        sz = np.clip(sub["n_eff"] / 20.0, 20, 95)
        axB.scatter(sub["log_or_pcr"], sub["log_hr_efs"], s=sz, color=COL[st],
                    alpha=0.86, edgecolors="white", linewidth=0.5, zorder=4)

    kn = s18[s18["contrast_id"] == "KN522"].iloc[0]
    axB.scatter([0.3876], [kn["log_hr_efs"]], s=48, facecolors="none", edgecolors=COL["TNBC"], lw=1.1, ls="--", zorder=5)
    axB.annotate("", xy=(kn["log_or_pcr"], kn["log_hr_efs"]), xytext=(0.3876, kn["log_hr_efs"]),
                 arrowprops=dict(arrowstyle="->", lw=0.9, color=COL["TNBC"]))
    axB.annotate("KEYNOTE-522 ITT\n(vs IA3)", xy=(kn["log_or_pcr"], kn["log_hr_efs"]),
                 xytext=(-1.12, -0.82), fontsize=6.1, color=COL["TNBC"],
                 arrowprops=dict(arrowstyle="-", lw=0.55, color=COL["TNBC"]), zorder=6)
    # Place Eribulin-FAC (highest leverage h=0.55) cleanly in open space below its far-left point (x=-1.997, y=0.438)
    er = s18[s18["contrast_id"] == "EribFAC"].iloc[0]
    axB.annotate("Eribulin-FAC\n(h = 0.55)", xy=(er["log_or_pcr"], er["log_hr_efs"]),
                 xytext=(-2.12, -0.30), fontsize=6.1, color="#1A1A1A", ha="left", va="center",
                 arrowprops=dict(arrowstyle="-", lw=0.55, color="#555555"), zorder=6)
    # Place KRISTINE cleanly to the LEFT of its point (x=-0.452, y=0.959) — 100% away from upper-right legend!
    kr = s18[s18["contrast_id"] == "KRISTINE"].iloc[0]
    axB.annotate("KRISTINE", xy=(kr["log_or_pcr"], kr["log_hr_efs"]),
                 xytext=(-1.32, 0.96), fontsize=6.4, color="#1A1A1A", va="center",
                 arrowprops=dict(arrowstyle="-", lw=0.55, color="#555555"), zorder=6)
    # Place DESTINY-Breast11 cleanly BELOW-LEFT in clear whitespace (x=0.470, y=-0.580) — 100% away from blue line!
    db = s18[s18["contrast_id"] == "DB11"].iloc[0]
    axB.annotate("DESTINY-Breast11", xy=(db["log_or_pcr"], db["log_hr_efs"]),
                 xytext=(0.18, -1.26), fontsize=6.2, color="#1A1A1A", ha="left",
                 arrowprops=dict(arrowstyle="-", lw=0.55, color="#555555"), zorder=6)

    axB.text(0.025, 0.025,
             "Strict EFS + ypT0/is ypN0 (k = 18)\n"
             f"Slope = {rhu(b1_18, 3)} (CR2 P = 0.056) | STE OR = {rhu(m18['ste_or'], 2)}\n"
             f"Weighted $R^2$ = {rhu(m18['r2_weighted'], 3)} (0.50\u20130.81)",
             transform=axB.transAxes, fontsize=6.3, va="bottom", ha="left",
             bbox=dict(boxstyle="round,pad=0.26", fc="white", ec="#CCCCCC", alpha=0.94), zorder=7)
    axB.set_xlabel("pCR (ypT0/is ypN0), log(OR)")
    axB.set_ylabel("EFS effect, log(HR)")
    axB.set_title("B. Strict 18-Contrast Harmonized Core", fontweight="bold", loc="left", fontsize=8.8)
    xlo_b, xhi_b = -2.25, 1.55
    ylo_b, yhi_b = -1.92, 1.38
    axB.set_xlim(xlo_b, xhi_b)
    axB.set_ylim(ylo_b, yhi_b)
    assert ((s18["log_or_pcr"] >= xlo_b) & (s18["log_or_pcr"] <= xhi_b) & (s18["log_hr_efs"] >= ylo_b) & (s18["log_hr_efs"] <= yhi_b)).all()
    axB.legend(loc="upper right", frameon=True, facecolor="white", framealpha=0.94, fontsize=6.0)

    # Panel C: 48-Family LOTO Internal Calibration (extra top headroom so green dot clears legend!)
    clean_ax(axC)
    lo = L["loto_family_cv"]
    axC.plot([-1.2, 1.0], [-1.2, 1.0], color="#444444", lw=1.0, ls="--", label="Identity (y = x)")
    for st in ST_ORDER:
        sub = loto[loto["subtype"] == st]
        if len(sub) == 0:
            continue
        mk = "D" if st == "HR+/HER2-" else "o"
        axC.scatter(sub["pred_loghr"], sub["obs_loghr"], s=28, color=COL[st], marker=mk,
                    alpha=0.84, edgecolors="white", linewidth=0.45, zorder=4)
    fam_hl = loto[loto["family_id"].isin(["NCT00567554", "NCT00544765"])]
    axC.scatter(fam_hl["pred_loghr"], fam_hl["obs_loghr"], s=65, facecolors="none",
                edgecolors="#111111", lw=1.0, label="Umbrella families held out", zorder=5)
    xp = np.linspace(loto["pred_loghr"].min(), loto["pred_loghr"].max(), 50)
    axC.plot(xp, lo["cal_intercept"] + lo["cal_slope"] * xp, color=COL["TNBC"], lw=1.5,
             label=f"Calibration slope = {rhu(lo['cal_slope'], 2)}")
    axC.axhline(0, color="#888888", lw=0.6, ls=":")
    axC.axvline(0, color="#888888", lw=0.6, ls=":")
    axC.text(0.025, 0.025,
             "48-Family LOTO CV (k = 55; intact-family holdouts)\n"
             f"RMSE = {rhu(lo['rmse_loghr'], 3)} | MAE = {rhu(lo['mae_loghr'], 3)} | r = {rhu(lo['pearson_r'], 3)}\n"
             f"95% PI coverage = {rhu(lo['pi95_coverage_pct'], 1)}%",
             transform=axC.transAxes, fontsize=6.3, va="bottom", ha="left",
             bbox=dict(boxstyle="round,pad=0.26", fc="white", ec="#CCCCCC", alpha=0.94), zorder=7)
    axC.set_xlabel("Trial-family LOTO predicted log(HR)")
    axC.set_ylabel("Observed EFS/related log(HR)")
    axC.set_title("C. Trial-Family LOTO Internal Calibration", fontweight="bold", loc="left", fontsize=8.8)
    xlo_c, xhi_c = -1.18, 1.05
    ylo_c, yhi_c = -1.92, 1.55
    axC.set_xlim(xlo_c, xhi_c)
    axC.set_ylim(ylo_c, yhi_c)
    axC.set_xticks([-1.0, -0.5, 0.0, 0.5, 1.0])
    assert ((loto["pred_loghr"] >= xlo_c) & (loto["pred_loghr"] <= xhi_c) & (loto["obs_loghr"] >= ylo_c) & (loto["obs_loghr"] <= yhi_c)).all()
    axC.legend(loc="upper left", frameon=True, facecolor="white", framealpha=0.94, fontsize=6.0)

    save_fig(fig, "Figure_1")


# ==============================================================================
# FIGURE 2: EFS->OS Calibration, Surrogacy Hierarchy, & Era Comparison
# ==============================================================================
def make_figure_2():
    fig = plt.figure(figsize=(9.4, 6.80))
    gs = GridSpec(2, 4, figure=fig, height_ratios=[1.14, 0.96], hspace=0.40, wspace=1.65)
    axA = fig.add_subplot(gs[0, 0:2])
    axB = fig.add_subplot(gs[0, 2:4])
    axC = fig.add_subplot(gs[1, 0:4])
    posC = axC.get_position()
    axC.set_position([posC.x0 + 0.14 * posC.width, posC.y0, 0.72 * posC.width, posC.height])

    # Panel A: EFS/Comp -> OS (legend positioned completely clear of all 38 dots!)
    clean_ax(axA)
    dos = df.dropna(subset=["log_hr_os", "se_log_hr_os"])
    m_eo = L["rmamv_cr2_models"]["full_os_efs"]
    xs = np.linspace(-1.25, 0.65, 100)
    axA.plot(xs, m_eo["intercept"] + m_eo["slope"] * xs, color=COL["HER2+"], lw=1.7,
             label=f"EFS\u2192OS slope = {rhu(m_eo['slope'], 2)}")
    axA.plot([-1.2, 0.6], [-1.2, 0.6], color="#888888", lw=0.8, ls="--", label="Unity (y = x)")
    for st in ST_ORDER:
        sub = dos[dos["subtype"] == st]
        if len(sub) == 0:
            continue
        sz = np.clip(sub["n_eff"] / 24.0, 18, 90)
        mk = "D" if st == "HR+/HER2-" else "o"
        axA.scatter(sub["log_hr_efs"], sub["log_hr_os"], s=sz, color=COL[st], marker=mk,
                    alpha=0.84, edgecolors="white", linewidth=0.45, label=DISP_ST[st], zorder=4)
    axA.axhline(0, color="#666666", lw=0.6, ls=":")
    axA.axvline(0, color="#666666", lw=0.6, ls=":")
    axA.text(0.025, 0.97,
             "EFS/Related \u2192 OS (k = 38, 34 fam.)\n"
             f"$R^2$ = {rhu(m_eo['r2_weighted'], 3)} (0.49\u20130.81)\n"
             f"|r| = {rhu(m_eo['abs_r_weighted'], 3)} (0.70\u20130.90)\n"
             r"CR2 P = 4.9$\times$10$^{-7}$ | Medium/Uncertain",
             transform=axA.transAxes, fontsize=6.1, va="top", ha="left",
             bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="#CCCCCC", alpha=0.94), zorder=7)
    axA.set_xlabel("EFS/related survival effect, log(HR)")
    axA.set_ylabel("OS effect, log(HR)")
    axA.set_title("A. EFS/Related-to-OS Surrogacy", fontweight="bold", loc="left", fontsize=8.8)
    # Give clean right/bottom whitespace so lower-right legend (x in [0.22, 1.38], y in [-1.95, -0.58]) covers ZERO points!
    axA.set_xlim(-1.35, 1.40)
    axA.set_ylim(-1.95, 2.25)
    assert ((dos["log_hr_efs"] >= -1.35) & (dos["log_hr_efs"] <= 1.40) & (dos["log_hr_os"] >= -1.95) & (dos["log_hr_os"] <= 2.25)).all()
    # Verify zero points fall inside the legend region x > 0.28 and y < -0.55
    overlap_pts = dos[(dos["log_hr_efs"] > 0.25) & (dos["log_hr_os"] < -0.50)]
    assert len(overlap_pts) == 0, f"Points in Fig2A legend region: {overlap_pts[['contrast_id','log_hr_efs','log_hr_os']]}"
    axA.legend(loc="lower right", frameon=True, facecolor="white", framealpha=0.95, fontsize=5.6, labelspacing=0.22, handletextpad=0.35)

    # Panel B: Surrogacy Hierarchy (grouped cleanly by endpoint pair: OS Surrogacy | pCR->EFS/Rel. | Historical)
    clean_ax(axB)
    M = L["rmamv_cr2_models"]
    rows = [
        ("Strict-EFS \u2192 OS (14)", M["strict_efs_os"]["r2_weighted"], M["strict_efs_os"]["r2_weighted_boot_ci"], COL["HER2+"]),
        ("EFS/Related \u2192 OS (38)", M["full_os_efs"]["r2_weighted"], M["full_os_efs"]["r2_weighted_boot_ci"], COL["HER2+"]),
        ("pCR \u2192 OS (38)", M["full_os_pcr"]["r2_weighted"], M["full_os_pcr"]["r2_weighted_boot_ci"], COL["purple"]),
        ("Strict-18 pCR \u2192 EFS (18)", M["strict_18_pcr_efs"]["r2_weighted"], M["strict_18_pcr_efs"]["r2_weighted_boot_ci"], COL["sky"]),
        ("Pure HER2+ pCR \u2192 EFS/Rel. (23)", M["subtype_her2_efs"]["r2_weighted"], M["subtype_her2_efs"]["r2_weighted_boot_ci"], COL["HER2+"]),
        ("All-Comer pCR \u2192 EFS/Rel. (11)", M["subtype_allcomer_mixed"]["r2_weighted"], M["subtype_allcomer_mixed"]["r2_weighted_boot_ci"], COL["AllComer_Mixed"]),
        ("Primary pCR \u2192 EFS/Rel. (55)", M["full_55_pcr_efs"]["r2_weighted"], M["full_55_pcr_efs"]["r2_weighted_boot_ci"], COL["dark"]),
        ("Pure TNBC pCR \u2192 EFS/Rel. (11)", M["subtype_tnbc_efs"]["r2_weighted"], M["subtype_tnbc_efs"]["r2_weighted_boot_ci"], COL["TNBC"]),
        ("HER2\u2212 Mixed pCR \u2192 EFS/Rel. (8)", M["subtype_her2neg_mixed"]["r2_weighted"], M["subtype_her2neg_mixed"]["r2_weighted_boot_ci"], COL["HER2-_Mixed"]),
        ("Conforti 2025 (iDFS \u2192 OS)", 0.46, None, "#8E8E8E"),
        ("Conforti 2021 (pCR \u2192 DFS)", 0.14, None, "#A8A8A8"),
        ("CTNeoBC 2014 (pCR \u2192 EFS)", 0.03, None, "#C8C8C8"),
    ]
    # Add small vertical gaps between the 3 endpoint-pair groups for immediate visual separation
    y_pos = np.array([12.4, 11.4, 10.4, 9.0, 8.0, 7.0, 6.0, 5.0, 4.0, 2.6, 1.6, 0.6])
    # Stop shaded zone and vertical reference lines cleanly above the bottom italic footnote (ymin=0.095)!
    axB.axvspan(0.7225, 1.07, ymin=0.095, ymax=1.0, color="#E8F5E9", alpha=0.55, zorder=0)
    axB.axvline(0.7225, ymin=0.095, ymax=1.0, color="#2E7D32", lw=1.0, ls="--", zorder=1)
    axB.axvline(0.49, ymin=0.095, ymax=1.0, color="#E69F00", lw=0.9, ls=":", zorder=1)
    axB.axhline(9.7, color="#CCCCCC", lw=0.7, ls="-", zorder=1)
    axB.axhline(3.3, color="#CCCCCC", lw=0.7, ls="-", zorder=1)
    axB.text(0.742, 1.35, "IQWiG High\n(Lower 95% CI\n\u2265 0.72)", fontsize=5.7, color="#2E7D32", va="center", fontweight="bold", zorder=5)
    axB.text(0.01, -0.78, "*Pure HR+/HER2\u2212 (k=2; N=491): descriptive only (no regression).",
             fontsize=5.4, color="#444444", style="italic",
             bbox=dict(fc="white", ec="none", pad=0.6), zorder=6)

    for yp, (lbl, val, ci, col) in zip(y_pos, rows):
        axB.barh(yp, val, height=0.62, color=col, alpha=0.86, edgecolor="none", zorder=3)
        if ci is not None:
            axB.errorbar(val, yp, xerr=[[max(0, val - ci[0])], [max(0, ci[1] - val)]],
                         fmt="none", ecolor="#222222", elinewidth=0.85, capsize=2.0, zorder=4)
        axB.text(min(0.97, (ci[1] if ci else val) + 0.018), yp,
                 rhu(val, 3) if ci is not None else rhu(val, 2),
                 va="center", ha="left", fontsize=6.1, color="#222222",
                 bbox=dict(fc="white", ec="none", pad=0.50), zorder=6)

    axB.set_yticks(y_pos)
    axB.set_yticklabels([r[0] for r in rows], fontsize=6.15)
    axB.set_xlim(0, 1.09)
    axB.set_ylim(-1.25, 13.15)
    axB.set_xlabel("Weighted $R^2$ (95% bootstrap CI)")
    axB.set_title("B. Surrogacy Hierarchy by Endpoint Pair", fontweight="bold", loc="left", fontsize=8.8)

    # Panel C: Pre-2018 vs Post-2018 Era Comparison
    clean_ax(axC)
    m_pre = M["era_pre2018_efs"]
    m_post = M["era_post2018_efs"]
    d_pre = df[df["post2018_rescue_era"] == 0]
    d_post = df[df["post2018_rescue_era"] == 1]
    xs = np.linspace(df["log_or_pcr"].min() - 0.15, df["log_or_pcr"].max() + 0.15, 160)
    axC.scatter(d_pre["log_or_pcr"], d_pre["log_hr_efs"], s=np.clip(d_pre["n_eff"] / 22, 18, 90),
                color=COL["HER2+"], alpha=0.72, edgecolors="white", lw=0.45,
                label=f"Pre-2018 (k={len(d_pre)}; $R^2$={rhu(m_pre['r2_weighted'], 2)})")
    axC.scatter(d_post["log_or_pcr"], d_post["log_hr_efs"], s=np.clip(d_post["n_eff"] / 22, 22, 90),
                color=COL["TNBC"], marker="D", alpha=0.84, edgecolors="white", lw=0.45,
                label=f"Post-2018 (k=17; $R^2$={rhu(m_post['r2_weighted'], 2)})")
    axC.plot(xs, m_pre["intercept"] + m_pre["slope"] * xs, color=COL["HER2+"], lw=1.6)
    axC.plot(xs, m_post["intercept"] + m_post["slope"] * xs, color=COL["TNBC"], lw=1.6, ls="--")
    axC.axhline(0, color="#666666", lw=0.6, ls=":")
    axC.axvline(0, color="#666666", lw=0.6, ls=":")

    ei = L["era_interaction_cr2"]
    axC.text(0.025, 0.04,
             f"Pre-2018: $R^2$ = {rhu(m_pre['r2_weighted'], 3)}, \u03c4\u00b2 = {rhu(m_pre['tau2_full'], 4)}, STE OR = {rhu(m_pre['ste_or'], 2)}\n"
             f"Post-2018: $R^2$ = {rhu(m_post['r2_weighted'], 3)}, \u03c4\u00b2 = {rhu(m_post['tau2_full'], 4)}, STE OR = NR\n"
             f"Slope interaction: \u03b2 = {rhu(ei['interaction_beta'], 3)} (CR2 P = {rhu(ei['interaction_p_cr2'], 2)})",
             transform=axC.transAxes, fontsize=6.4, va="bottom", ha="left",
             bbox=dict(boxstyle="round,pad=0.26", fc="white", ec="#CCCCCC", alpha=0.94), zorder=7)
    axC.set_xlabel("Treatment effect on pCR, log(OR)")
    axC.set_ylabel("EFS/related survival effect, log(HR)")
    axC.set_title("C. Pre-2018 vs Post-2018 Adjuvant-Rescue Era Comparison", fontweight="bold", loc="left", fontsize=8.8)
    axC.set_xlim(-2.55, 3.15)
    axC.set_ylim(-1.60, 1.35)
    axC.legend(loc="upper right", frameon=True, facecolor="white", framealpha=0.94, fontsize=6.4)

    save_fig(fig, "Figure_2")


# ==============================================================================
# FIGURE 3: Neoadjuvant TNBC ICI RMST & Bounded Early-Censoring Stress Envelope
# ==============================================================================
def make_figure_3():
    fig = plt.figure(figsize=(8.6, 6.65))
    gs = GridSpec(2, 4, figure=fig, height_ratios=[1.05, 1.0], hspace=0.42, wspace=1.18)
    axA = fig.add_subplot(gs[0, 0:2])
    axB = fig.add_subplot(gs[0, 2:4])
    axC = fig.add_subplot(gs[1, 0:4])
    posC = axC.get_position()
    axC.set_position([posC.x0 + 0.14 * posC.width, posC.y0, 0.72 * posC.width, posC.height])

    # Panel A: Digitized Kaplan-Meier EFS Curves (0-36m) + offset GeparNuevo 36m iDFS landmarks
    clean_ax(axA)
    kn_e = pd.read_csv(KM_DIR / "KEYNOTE522_EFS_pembro_coords.csv")
    kn_c = pd.read_csv(KM_DIR / "KEYNOTE522_EFS_placebo_coords.csv")
    im_e = pd.read_csv(KM_DIR / "IMpassion031_EFS_atezo_coords.csv")
    im_c = pd.read_csv(KM_DIR / "IMpassion031_EFS_placebo_coords.csv")

    kn_e36 = kn_e[kn_e["time"] <= 36]
    kn_c36 = kn_c[kn_c["time"] <= 36]
    im_e36 = im_e[im_e["time"] <= 36]
    im_c36 = im_c[im_c["time"] <= 36]

    axA.step(kn_e36["time"], 100 * kn_e36["survival"], where="post", color=COL["HER2+"], lw=1.7, label="KEYNOTE-522 Pembro (n=784)")
    axA.step(kn_c36["time"], 100 * kn_c36["survival"], where="post", color=COL["HER2+"], lw=1.3, ls="--", label="KEYNOTE-522 Placebo (n=390)")
    axA.fill_between(kn_e36["time"], 100 * kn_c36["survival"].values, 100 * kn_e36["survival"].values,
                     step="post", color=COL["HER2+"], alpha=0.14)

    axA.step(im_e36["time"], 100 * im_e36["survival"], where="post", color=COL["TNBC"], lw=1.55, label="IMpassion031 Atezo (n=165)")
    axA.step(im_c36["time"], 100 * im_c36["survival"], where="post", color=COL["TNBC"], lw=1.25, ls="--", label="IMpassion031 Placebo (n=168)")
    axA.fill_between(im_e36["time"], 100 * im_c36["survival"].values, 100 * im_e36["survival"].values,
                     step="post", color=COL["TNBC"], alpha=0.12)

    # Slight horizontal offset x=36.9 so green diamonds never occlude KN-522 36m endpoint (84.4%)
    axA.axvline(36.0, color="#444444", lw=0.8, ls=":")
    axA.scatter([36.9, 36.9], [85.6, 77.2], s=40, marker="D", color=COL["HER2-_Mixed"], edgecolors="#111111", lw=0.6, zorder=6,
                label="GeparNuevo 36m iDFS (non-IPD)")
    axA.plot([36.9, 36.9], [77.2, 85.6], color=COL["HER2-_Mixed"], lw=1.3, zorder=5)

    axA.set_xlim(0, 39.2)
    axA.set_ylim(66.5, 101.5)
    axA.set_xticks(range(0, 42, 6))
    axA.set_xlabel("Time from randomization (months)")
    axA.set_ylabel("EFS / iDFS (%)")
    axA.set_title("A. Reconstructed TNBC ICI Survival (\u03c4 = 36 mo)", fontweight="bold", loc="left", fontsize=8.8)
    axA.legend(loc="lower left", frameon=True, facecolor="white", framealpha=0.94, fontsize=5.8)

    # Panel B: 36-Month RMST Gain Forest Plot (distinct reconstructed-IPD 95% CI vs Weibull shape range!)
    clean_ax(axB)
    rm = L["ici_3rct_rmst36"]
    entries = [
        ("KEYNOTE-522\n(Rec. IPD, N=1,174)", rm["KEYNOTE522"]["delta_rmst36_mo"],
         rm["KEYNOTE522"]["delta_rmst36_ci"], COL["HER2+"], "o", False),
        ("IMpassion031\n(Rec. IPD, N=333)", rm["IMpassion031"]["delta_rmst36_mo"],
         rm["IMpassion031"]["delta_rmst36_ci"], COL["TNBC"], "o", False),
        ("2-RCT Rec. IPD Pool\n(REML, N=1,507)", rm["primary_2rct_guyot_ipd_pool"]["delta_rmst36_mo"],
         rm["primary_2rct_guyot_ipd_pool"]["ci95"], COL["dark"], "D", False),
        ("GeparNuevo\n(Weibull, N=174)", rm["GeparNuevo"]["delta_rmst36_mo"],
         rm["GeparNuevo"]["shape_envelope_gamma_06_15"], COL["HER2-_Mixed"], "s", True),
    ]
    y_pos = np.arange(len(entries))[::-1]
    axB.axvline(0, color="#555555", lw=0.9, ls="--")
    for yp, (lbl, est, ci, col, mk, is_shape) in zip(y_pos, entries):
        if is_shape:
            # Visually distinguish exploratory Weibull shape range (dashed bar + open square) from 95% CI!
            axB.plot([ci[0], ci[1]], [yp, yp], color=col, lw=1.35, ls="--", zorder=3)
            axB.plot([ci[0], ci[0]], [yp - 0.10, yp + 0.10], color=col, lw=1.1, zorder=3)
            axB.plot([ci[1], ci[1]], [yp - 0.10, yp + 0.10], color=col, lw=1.1, zorder=3)
            axB.scatter([est], [yp], marker=mk, s=34, facecolors="white", edgecolors=col, linewidths=1.3, zorder=5)
            axB.text(ci[1] + 0.16, yp, f"{rhu_signed(est, 2)} (shape range:\n{rhu_signed(ci[0], 2)} to {rhu_signed(ci[1], 2)})",
                     va="center", ha="left", fontsize=6.0, color="#222222", style="italic")
        else:
            axB.errorbar(est, yp, xerr=[[max(0, est - ci[0])], [max(0, ci[1] - est)]],
                         fmt=mk, color=col, ecolor=col, markersize=5.6 if mk != "D" else 6.4,
                         elinewidth=1.35, capsize=2.8, zorder=4)
            axB.text(ci[1] + 0.16, yp, f"{rhu_signed(est, 2)}\n(95% CI {rhu_signed(ci[0], 2)}, {rhu_signed(ci[1], 2)})",
                     va="center", ha="left", fontsize=6.0, color="#222222",
                     fontweight="bold" if mk == "D" else "normal")
    axB.axhline(0.5, color="#CCCCCC", lw=0.8, ls="-")
    axB.set_yticks(y_pos)
    axB.set_yticklabels([e[0] for e in entries], fontsize=6.4)
    axB.set_xlim(-1.15, 6.25)
    axB.set_ylim(-0.62, 3.55)
    axB.set_xlabel("36-month \u0394RMST (months)")
    axB.set_title("B. 36-Month RMST Gain", fontweight="bold", loc="left", fontsize=8.8)

    # Panel C: Bounded Early-Censoring Stress Envelope
    clean_ax(axC)
    kn_st = pd.DataFrame(rm["KEYNOTE522"]["stress_delta_all_lt36m"])
    im_st = pd.DataFrame(rm["IMpassion031"]["stress_delta_all_lt36m"])
    gp_st = pd.DataFrame(rm["GeparNuevo"]["stress_delta_10pct_early_cens"])

    axC.axhline(0, color="#555555", lw=0.85, ls="--")
    axC.axvline(1.0, color="#888888", lw=0.8, ls=":")
    axC.plot(kn_st["delta"], kn_st["delta_rmst"], "-o", color=COL["HER2+"], lw=1.7, ms=4.5,
             label="KEYNOTE-522 (<36 mo censored, 236/784)")
    axC.plot(im_st["delta"], im_st["delta_rmst"], "-s", color=COL["TNBC"], lw=1.6, ms=4.5,
             label="IMpassion031 (<36 mo censored, 18/165)")
    axC.plot(gp_st["delta"], gp_st["delta_rmst"], "-^", color=COL["HER2-_Mixed"], lw=1.55, ms=4.5,
             label="GeparNuevo (10% early-censoring bound)")

    axC.text(1.08, 0.85, "MAR\n(\u03b4 = 1.0)", fontsize=6.4, color="#444444")
    axC.text(0.025, 0.04,
             "Both reconstructed-IPD curves > 0 up to 5\u00d7 post-censoring event hazard\n"
             f"KEYNOTE-522 pre-30m proxy Manski: {rhu_signed(rm['KEYNOTE522']['manski_nonadmin_lt30m_bounds'][0], 2)} to {rhu_signed(rm['KEYNOTE522']['manski_nonadmin_lt30m_bounds'][1], 2)} mo\n"
             f"IMpassion031 pre-30m proxy Manski: {rhu_signed(rm['IMpassion031']['manski_nonadmin_lt30m_bounds'][0], 2)} to {rhu_signed(rm['IMpassion031']['manski_nonadmin_lt30m_bounds'][1], 2)} mo",
             transform=axC.transAxes, fontsize=6.15, va="bottom", ha="left",
             bbox=dict(boxstyle="round,pad=0.26", fc="white", ec="#CCCCCC", alpha=0.94), zorder=7)

    axC.set_xlim(0.3, 5.25)
    axC.set_ylim(-0.85, 2.45)
    axC.set_xlabel("Post-censoring event hazard multiplier (\u03b4, experimental ICI arm)")
    axC.set_ylabel("Stress-adjusted 36-month \u0394RMST (mo)")
    axC.set_title("C. Bounded Early-Censoring Stress Test (\u03b4 \u2208 [0.5, 5.0])", fontweight="bold", loc="left", fontsize=8.8)
    axC.legend(loc="upper right", frameon=True, facecolor="white", framealpha=0.94, fontsize=6.2)

    save_fig(fig, "Figure_3")


# ==============================================================================
# SUPPLEMENTARY FIGURE S1: 24-Spec Multiverse & Endpoint Breakdown (CLEAN LABELS!)
# ==============================================================================
def _clean_spec_label(raw_spec):
    sub_map = {
        "Primary_55_verifiable_SE": "Primary (k=55)",
        "Primary_50_one_per_ctrl": "1-per-control (k=50)",
        "Direct_CI_51_only": "Direct-CI only (k=51)",
        "Strict_18_EFS_ypT0isN0": "Strict-18 (EFS, ypT0/is ypN0)",
    }
    x_map = {
        "logOR": "log(OR)",
        "logRR": "log(RR)",
        "delta_pCR": "\u0394pCR",
    }
    w_map = {
        "ivw_reml": "IVW-REML",
        "sample_size": "Sample size",
    }
    parts = raw_spec.split("__")
    return f"{sub_map.get(parts[0], parts[0])} | {x_map.get(parts[1], parts[1])} | {w_map.get(parts[2], parts[2])}"


def make_figure_s1():
    fig, axes = plt.subplots(1, 2, figsize=(12.2, 4.9))
    plt.subplots_adjust(wspace=0.46)

    ax = axes[0]
    clean_ax(ax)
    mvs = mv.sort_values("r2", ascending=True).reset_index(drop=True)
    y = np.arange(len(mvs))
    cols = [COL["HER2+"] if r >= 0.49 else "#7A8B99" for r in mvs["r2"]]
    ax.barh(y, mvs["r2"], height=0.72, color=cols, alpha=0.88)
    ax.axvline(0.7225, color="#2E7D32", lw=1.0, ls="--", label="0.7225 ref. (IQWiG High CI cutoff)")
    ax.axvline(0.49, color="#E69F00", lw=0.9, ls=":", label="0.49 ref. (19/24 point est. < 0.49)")
    ax.set_yticks(y)
    ax.set_yticklabels([_clean_spec_label(s) for s in mvs["spec"]], fontsize=6.2)
    ax.set_xlim(0, 0.80)
    ax.set_xlabel("Point-estimate $R^2$ across 24 specs (CI grades: 0 High, 18 Med, 6 Low)")
    ax.set_title("A. 24-Specification Multiverse (0/24 High by CI)", fontweight="bold", loc="left")
    ax.legend(loc="lower right", frameon=True, facecolor="white", fontsize=6.5)

    ax = axes[1]
    clean_ax(ax)
    M = L["rmamv_cr2_models"]
    # Use unrounded-consistent ROUND_HALF_UP values (ep_dfs unrounded = 0.214501 -> 0.215!)
    ep_items = [
        ("EFS (k=23)", M["ep_efs_all"]["r2_weighted"], M["ep_efs_all"]["r2_weighted_boot_ci"], "0.568", True),
        ("Strict-18 EFS + ypT0/is ypN0 (k=18)", M["strict_18_pcr_efs"]["r2_weighted"], M["strict_18_pcr_efs"]["r2_weighted_boot_ci"], "0.594", True),
        ("DFS (k=17)", M["ep_dfs_all"]["r2_weighted"], M["ep_dfs_all"]["r2_weighted_boot_ci"], "0.215", False),
        ("iDFS (k=9)", M["ep_idfs_all"]["r2_weighted"], M["ep_idfs_all"]["r2_weighted_boot_ci"], "0.251", False),
        ("Non-EFS pooled (k=32)", M["ep_non_efs"]["r2_weighted"], M["ep_non_efs"]["r2_weighted_boot_ci"], "0.227", False),
    ]
    yp = np.arange(len(ep_items))[::-1]
    for yi, (lbl, val, ci, lbl_txt, is_efs) in zip(yp, ep_items):
        ax.barh(yi, val, height=0.55,
                color=COL["HER2+"] if is_efs else COL["TNBC"], alpha=0.82, zorder=3)
        ax.errorbar(val, yi, xerr=[[max(0, val - ci[0])], [max(0, ci[1] - val)]],
                    fmt="none", ecolor="#222222", lw=1.0, capsize=2.5, zorder=4)
        ax.text(min(0.96, ci[1] + 0.02), yi, lbl_txt, va="center", fontsize=7.0,
                bbox=dict(fc="white", ec="none", pad=0.65), zorder=6)
    ax.axvline(0.7225, color="#2E7D32", lw=1.0, ls="--", zorder=1)
    ax.axvline(0.49, color="#E69F00", lw=0.9, ls=":", zorder=1)
    ax.set_yticks(yp)
    ax.set_yticklabels([x[0] for x in ep_items], fontsize=7.2)
    ax.set_xlim(0, 1.06)
    ax.set_xlabel("Trial-level weighted $R^2$ (95% bootstrap CI)")
    ax.set_title("B. Endpoint Definition Breakdown", fontweight="bold", loc="left")

    save_fig(fig, "Figure_S1")


# ==============================================================================
# SUPPLEMENTARY FIGURE S2: 449-Trial Registry Census (ZERO ALL-CAPS ENUMS!)
# ==============================================================================
def make_figure_s2():
    fig, axes = plt.subplots(1, 2, figsize=(12.8, 4.4))
    plt.subplots_adjust(wspace=0.72)

    ax = axes[0]
    clean_ax(ax)
    yrs = ct["start_year"].dropna().astype(int)
    yr_cnt = yrs.value_counts().sort_index()
    ax.bar(yr_cnt.index, yr_cnt.values, color=COL["HER2+"], alpha=0.82, width=0.75)
    ax.axvline(2018.5, color=COL["TNBC"], lw=1.2, ls="--")
    ax.text(2018.8, yr_cnt.max() * 0.90, "Post-2018\nRescue/ICI Era", fontsize=7.2, color=COL["TNBC"])
    ax.set_xlabel("Trial start year (ClinicalTrials.gov v2)")
    ax.set_ylabel("Number of registered neoadjuvant RCTs")
    ax.set_title("A. Global Neoadjuvant RCT Registry (N = 449)", fontweight="bold", loc="left")

    ax = axes[1]
    clean_ax(ax)
    c_met = L["ctgov_449_census_supp"]
    metrics = [
        (f"Primary endpoint = pCR ({c_met['pcr_primary_n']}/449)", c_met["pcr_primary_pct"]),
        (f"Confirmed completed \u226512 mo results ({c_met['strict_completed_results_posted_n']}/{c_met['strict_completed_n']})", c_met["strict_completed_results_posted_pct"]),
        (f"Explicit pCR def., pCR-primary ({c_met['pcr_primary_def_specified_n']}/{c_met['pcr_primary_n']})", c_met["pcr_primary_def_specified_pct"]),
        (f"Past primary completion \u226512 mo results ({c_met['completed_results_posted_n']}/{c_met['completed_elig_n']})", c_met["completed_results_posted_pct"]),
        (f"Explicit pCR def., all trials ({c_met['pcr_def_specified_n']}/449)", c_met["pcr_def_specified_pct"]),
        (f"Retrospective registration >21 d ({c_met['retrospective_reg_n']}/449)", c_met["retrospective_reg_pct"]),
        (f"Overall structured results posted ({c_met['results_posted_n']}/449)", c_met["results_posted_pct"]),
        (f"Any RCB endpoint registered ({c_met['rcb_any_n']}/449)", c_met["rcb_any_pct"]),
        ("Arm-level RCB 0/I in trial catalog (2/55)", 3.6),
    ]
    yp = np.arange(len(metrics))[::-1]
    for yi, (lbl, val) in zip(yp, metrics):
        col = COL["TNBC"] if ("RCB" in lbl or "Retrospective" in lbl) else COL["HER2+"]
        ax.barh(yi, val, height=0.58, color=col, alpha=0.84)
        ax.text(val + 1.5, yi, f"{val:.1f}%", va="center", fontsize=7.2)
    ax.set_yticks(yp)
    ax.set_yticklabels([m[0] for m in metrics], fontsize=7.0)
    ax.set_xlim(0, 92)
    ax.set_xlabel("Percentage of trials (%)")
    ax.set_title("B. Registry Transparency & RCB Sparsity", fontweight="bold", loc="left")

    save_fig(fig, "Figure_S2")


if __name__ == "__main__":
    make_figure_1()
    make_figure_2()
    make_figure_3()
    make_figure_s1()
    make_figure_s2()
    print("All A38 v4.0 figures generated cleanly.")
