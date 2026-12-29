#!/usr/bin/env python3
"""
Publication-Grade Figures (3 Main + 3 Supplementary) for Neoadjuvant Breast Cancer
pCR/RCB Surrogacy Calibration, Registry Auditing, and Perioperative ICI RMST.
Upgrades:
  - Figure 1A/B: Exact pointwise Bell-McCaffrey/Satterthwaite df(x) 95% CR2 CI & latent
                 prediction bands; Strict-18 STE = NR (slope P = 0.056) with upper prediction
                 hyperbola visually flaring above zero; KEYNOTE-522 ITT (vs IA2); NSABP B-59
                 co-primary (k = 56) annotated cleanly in Panel A.
  - Figure 2B: Renamed 'EFS-only -> OS (14)' + added true 'Strict-18 intersect OS (11)' +
               added Squifflet JCO 2023 (HER2+ IPD) & Yoshino JNCI CS 2025 (TNBC) benchmarks;
               Figure 2C updated to exact pointwise-df STE OR = 2.11.
  - Figure 3 (2x2): Panel A EFS curves (0-36m), Panel B NEW OS curves (0-60m: FDA Fig 47 &
                    Nat Med Fig 2d), Panel C EFS-RMST (36m) & OS-RMST (36m/60m) forest plot
                    highlighting individual trials + FE pool (noting k=2 mKH t1 CI spans zero)
                    + GeparNuevo neoadjuvant-only Weibull, Panel D bounded censoring stress
                    curves with pooled stress Delta-RMST at delta = 3x and 5x.
  - Figure S1A: Added 95% bootstrap CI error bars on all 24 bars + color-coded by CI-based
                IQWiG A10-05 grade (0 High, 18 Medium/Uncertain, 6 Low/Weak).
  - Figure S2: Honest 'pCR/RCB-Mentioning Neoadjuvant RCT Subset (N = 449)' framing; primary
               pCR-definition metric anchored strictly on pCR-primary trials (127/278 = 45.7%).
  - Figure S3: NEW PRISMA 2020 screening & eligibility flow diagram (742 PubMed + 449 CT.gov
               -> 55 locked / 56 co-primary contrasts).
All PDFs strictly Type 3 = 0 (pdf.fonttype = 42), 300-DPI PNG previews generated.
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
from matplotlib.patches import FancyBboxPatch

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

ROOT = Path(".")
RES = ROOT / "results"
KM_DIR = RES / "ici_km_digitized"
FIG_OUT = ROOT / "figures"
PREV_OUT = FIG_OUT / "previews"
FIG_OUT.mkdir(parents=True, exist_ok=True)
PREV_OUT.mkdir(parents=True, exist_ok=True)

df_all = pd.read_csv(RES / "master_surrogacy_ledger_locked55.csv")
df = df_all[df_all["included_primary_efs"] == 1].copy()
df_56 = pd.read_csv(RES / "master_surrogacy_ledger_coprimary56.csv")
loto = pd.read_csv(RES / "loto_family_locked55_predictions.csv")
mv = pd.read_csv(RES / "multiverse_24_specs.csv")
ct = pd.read_csv(RES / "ctgov_449_census_enriched.csv")
with open(ROOT / "results/stats_ledger.json") as f:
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
    print(f"Saved {pdf_p.name}: {pdf_p.stat().st_size / 1024:.1f} KB (PNG: {png_p.stat().st_size / 1024:.1f} KB)")


# ==============================================================================
# FIGURE 1: Primary/Co-Primary Calibration, Strict-18 Core (+95% PI), LOTO CV
# ==============================================================================
def make_figure_1():
    fig = plt.figure(figsize=(8.4, 6.85))
    gs = GridSpec(2, 4, figure=fig, height_ratios=[1.06, 1.0], hspace=0.40, wspace=0.58)
    axA = fig.add_subplot(gs[0, 0:2])
    axB = fig.add_subplot(gs[0, 2:4])
    axC = fig.add_subplot(gs[1, 1:3])

    # Panel A: Primary 55 (+ Co-Primary NSABP B-59 k=56) with pointwise df(x) bands
    clean_ax(axA)
    m_full = L["rmamv_cr2_models"]["full_55_pcr_efs"]
    m_56 = L["rmamv_cr2_models"]["coprimary_56_pcr_efs"]
    pb = m_full["pointwise_band"]
    xs = np.array(pb["x"])
    axA.fill_between(xs, pb["pi_latent_lo"], pb["pi_latent_hi"], color="#DDDDDD", alpha=0.45, label="95% CR2 Pred. band")
    axA.fill_between(xs, pb["ci_lo"], pb["ci_hi"], color="#999999", alpha=0.38, label="95% CR2 CI")
    axA.plot(xs, pb["yhat"], color=COL["dark"], lw=1.6, label=f"Clustered slope = {rhu(m_full['slope'], 2)}")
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

    # Highlight co-primary NSABP B-59 (k=56) as an open-ring TNBC star/diamond
    b59 = df_56[df_56["contrast_id"] == "NSABP_B59"].iloc[0]
    axA.scatter([b59["log_or_pcr"]], [b59["log_hr_efs"]], s=68, marker="*",
                color=COL["TNBC"], edgecolors="#111111", lw=0.6, label="NSABP B-59 (co-prim. k=56)", zorder=6)

    annots = [
        ("KRISTINE", "KRISTINE", (-1.22, 0.04)),
        ("KN522", "KEYNOTE-522", (-1.58, -0.34)),
        ("NOAH", "NOAH", (0.35, 0.02)),
        ("GepNuevo", "GeparNuevo", (-1.55, -0.58)),
    ]
    for cid, lbl, (dx, dy) in annots:
        r = df[df["contrast_id"] == cid].iloc[0]
        axA.annotate(lbl, xy=(r["log_or_pcr"], r["log_hr_efs"]),
                     xytext=(r["log_or_pcr"] + dx, r["log_hr_efs"] + dy),
                     fontsize=6.3, color="#1A1A1A",
                     arrowprops=dict(arrowstyle="-", lw=0.55, color="#555555"), zorder=6)
    axA.annotate("NSABP B-59", xy=(b59["log_or_pcr"], b59["log_hr_efs"]),
                 xytext=(1.35, -1.06), fontsize=6.2, color=COL["TNBC"],
                 arrowprops=dict(arrowstyle="-", lw=0.55, color=COL["TNBC"]), zorder=7)

    axA.text(0.025, 0.025,
             f"Locked k = 55 (48 fam.): $R^2$ = {rhu(m_full['r2_weighted'], 3)}, STE OR = {rhu(m_full['ste_or'], 2)}\n"
             f"Co-primary k = 56 (+B-59): $R^2$ = {rhu(m_56['r2_weighted'], 3)}, STE OR = {rhu(m_56['ste_or'], 2)}\n"
             f"Slope = {rhu(m_full['slope'], 3)} (CR2 P = 0.0057) | Medium/Uncertain",
             transform=axA.transAxes, fontsize=6.0, va="bottom", ha="left",
             bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="#CCCCCC", alpha=0.94), zorder=7)
    axA.set_xlabel("Treatment effect on pCR, log(OR)")
    axA.set_ylabel("EFS/related survival effect, log(HR)")
    axA.set_title("A. Primary (k=55) & Co-Primary (k=56) Corpus", fontweight="bold", loc="left", fontsize=8.7)
    xlo_a, xhi_a = -2.55, 3.15
    ylo_a, yhi_a = -1.92, 1.38
    axA.set_xlim(xlo_a, xhi_a)
    axA.set_ylim(ylo_a, yhi_a)
    axA.legend(loc="upper right", frameon=True, facecolor="white", framealpha=0.94, fontsize=5.4, labelspacing=0.20, handletextpad=0.35)

    # Panel B: Strict 18-Contrast Core WITH pointwise df(x) 95% CR2 CI AND 95% CR2 PREDICTION BAND!
    clean_ax(axB)
    s18 = df[df["is_strict18"] == 1]
    m18 = L["rmamv_cr2_models"]["strict_18_pcr_efs"]
    pb18 = m18["pointwise_band"]
    xs18 = np.array(pb18["x"])
    axB.fill_between(xs18, pb18["pi_latent_lo"], pb18["pi_latent_hi"], color="#DCEBF5", alpha=0.42, label="95% CR2 Pred. band")
    axB.fill_between(xs18, pb18["ci_lo"], pb18["ci_hi"], color="#95C1E2", alpha=0.45, label="95% CR2 CI")
    axB.plot(xs18, pb18["yhat"], color=COL["HER2+"], lw=1.7, label=f"Strict-18 slope = {rhu(m18['slope'], 2)}")
    axB.plot(xs18, m_full["intercept"] + m_full["slope"] * xs18, color="#666666", lw=1.0, ls="--", label="Primary-55 ref.")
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
    axB.annotate("KEYNOTE-522 ITT\n(vs IA2)", xy=(kn["log_or_pcr"], kn["log_hr_efs"]),
                 xytext=(-1.18, -0.82), fontsize=6.0, color=COL["TNBC"],
                 arrowprops=dict(arrowstyle="-", lw=0.55, color=COL["TNBC"]), zorder=6)
    er = s18[s18["contrast_id"] == "EribFAC"].iloc[0]
    axB.annotate("Eribulin-FAC\n(h = 0.55)", xy=(er["log_or_pcr"], er["log_hr_efs"]),
                 xytext=(-2.12, -0.32), fontsize=6.0, color="#1A1A1A", ha="left", va="center",
                 arrowprops=dict(arrowstyle="-", lw=0.55, color="#555555"), zorder=6)
    kr = s18[s18["contrast_id"] == "KRISTINE"].iloc[0]
    axB.annotate("KRISTINE", xy=(kr["log_or_pcr"], kr["log_hr_efs"]),
                 xytext=(-1.35, 0.98), fontsize=6.3, color="#1A1A1A", va="center",
                 arrowprops=dict(arrowstyle="-", lw=0.55, color="#555555"), zorder=6)
    db = s18[s18["contrast_id"] == "DB11"].iloc[0]
    axB.annotate("DESTINY-Breast11", xy=(db["log_or_pcr"], db["log_hr_efs"]),
                 xytext=(0.14, -1.25), fontsize=6.1, color="#1A1A1A", ha="left",
                 arrowprops=dict(arrowstyle="-", lw=0.55, color="#555555"), zorder=6)

    axB.text(0.025, 0.025,
             "Strict EFS + ypT0/is ypN0 (k = 18)\n"
             f"Slope = {rhu(m18['slope'], 3)} (CR2 P = 0.056) | STE OR = NR\n"
             f"$R^2$ = {rhu(m18['r2_weighted'], 3)} (0.50\u20130.81) | Excl. Erib.: STE = 1.47",
             transform=axB.transAxes, fontsize=5.95, va="bottom", ha="left",
             bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="#CCCCCC", alpha=0.94), zorder=7)
    axB.set_xlabel("pCR (ypT0/is ypN0), log(OR)")
    axB.set_ylabel("EFS effect, log(HR)")
    axB.set_title("B. Strict-18 Harmonized Core (STE = NR)", fontweight="bold", loc="left", fontsize=8.7)
    axB.set_xlim(-2.25, 1.55)
    axB.set_ylim(-1.92, 1.48)
    axB.legend(loc="upper right", frameon=True, facecolor="white", framealpha=0.94, fontsize=5.6, labelspacing=0.22)

    # Panel C: 48-Family LOTO Internal Calibration
    clean_ax(axC)
    lo = L["loto_family_cv"]
    lo56 = L["loto_family_cv_coprimary56"]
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
             f"48-Family LOTO (k=55): RMSE = {rhu(lo['rmse_loghr'], 3)} | MAE = {rhu(lo['mae_loghr'], 3)}\n"
             f"r = {rhu(lo['pearson_r'], 3)} | Obs. 95% PI cov. = {rhu(lo['pi95_coverage_pct'], 1)}%\n"
             f"Co-primary 49-Fam. (k=56): RMSE = {rhu(lo56['rmse_loghr'], 3)} ({rhu(lo56['pi95_coverage_pct'], 1)}%)",
             transform=axC.transAxes, fontsize=5.95, va="bottom", ha="left",
             bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="#CCCCCC", alpha=0.94), zorder=7)
    axC.set_xlabel("Trial-family LOTO predicted log(HR)")
    axC.set_ylabel("Observed EFS/related log(HR)")
    axC.set_title("C. Trial-Family LOTO Internal Calibration", fontweight="bold", loc="left", fontsize=8.7)
    axC.set_xlim(-1.18, 1.05)
    axC.set_ylim(-1.92, 1.78)
    axC.set_xticks([-1.0, -0.5, 0.0, 0.5, 1.0])
    axC.legend(loc="upper left", frameon=True, facecolor="white", framealpha=0.94, fontsize=5.9)

    save_fig(fig, "Figure_1")


# ==============================================================================
# FIGURE 2: EFS->OS Calibration, Surrogacy Hierarchy (+External Benchmarks), Era
# ==============================================================================
def make_figure_2():
    fig = plt.figure(figsize=(9.6, 7.15))
    gs = GridSpec(2, 4, figure=fig, height_ratios=[1.22, 0.94], hspace=0.38, wspace=1.78)
    axA = fig.add_subplot(gs[0, 0:2])
    axB = fig.add_subplot(gs[0, 2:4])
    axC = fig.add_subplot(gs[1, 0:4])
    posC = axC.get_position()
    axC.set_position([posC.x0 + 0.14 * posC.width, posC.y0, 0.72 * posC.width, posC.height])

    # Panel A: EFS/Related -> OS
    clean_ax(axA)
    dos = df.dropna(subset=["log_hr_os", "se_log_hr_os"])
    m_eo = L["rmamv_cr2_models"]["full_os_efs"]
    m_eo56 = L["rmamv_cr2_models"]["coprimary_os_39_efs"]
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
             f"EFS/Related \u2192 OS (k = 38, 34 fam.)\n"
             f"$R^2$ = {rhu(m_eo['r2_weighted'], 3)} ({rhu(m_eo['r2_weighted_boot_ci'][0], 2)}\u2013{rhu(m_eo['r2_weighted_boot_ci'][1], 2)})\n"
             f"Co-primary k = 39 (+B-59): $R^2$ = {rhu(m_eo56['r2_weighted'], 3)}\n"
             r"CR2 P = 4.9$\times$10$^{-7}$ | Medium/Uncertain",
             transform=axA.transAxes, fontsize=5.95, va="top", ha="left",
             bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="#CCCCCC", alpha=0.94), zorder=7)
    axA.set_xlabel("EFS/related survival effect, log(HR)")
    axA.set_ylabel("OS effect, log(HR)")
    axA.set_title("A. EFS/Related-to-OS Surrogacy", fontweight="bold", loc="left", fontsize=8.8)
    axA.set_xlim(-1.35, 1.40)
    axA.set_ylim(-1.95, 2.25)
    axA.legend(loc="lower right", frameon=True, facecolor="white", framealpha=0.95, fontsize=5.5, labelspacing=0.20, handletextpad=0.35)

    # Panel B: Surrogacy Hierarchy (EFS-only -> OS [14], Strict-18 intersect OS [11], + Squifflet 2023 & Yoshino 2025!)
    clean_ax(axB)
    M = L["rmamv_cr2_models"]
    rows = [
        ("EFS-only \u2192 OS (14)", M["efs_only_os_14"]["r2_weighted"], M["efs_only_os_14"]["r2_weighted_boot_ci"], COL["HER2+"]),
        ("EFS/Related \u2192 OS (38)", M["full_os_efs"]["r2_weighted"], M["full_os_efs"]["r2_weighted_boot_ci"], COL["HER2+"]),
        ("Strict-18 \u2229 OS (11)", M["strict18_intersect_os_11"]["r2_weighted"], M["strict18_intersect_os_11"]["r2_weighted_boot_ci"], COL["sky"]),
        ("pCR \u2192 OS (38)", M["full_os_pcr"]["r2_weighted"], M["full_os_pcr"]["r2_weighted_boot_ci"], COL["purple"]),
        ("Strict-18 pCR \u2192 EFS (18)", M["strict_18_pcr_efs"]["r2_weighted"], M["strict_18_pcr_efs"]["r2_weighted_boot_ci"], COL["sky"]),
        ("Pure HER2+ pCR \u2192 EFS/Rel. (23)", M["subtype_her2_efs"]["r2_weighted"], M["subtype_her2_efs"]["r2_weighted_boot_ci"], COL["HER2+"]),
        ("All-Comer pCR \u2192 EFS/Rel. (11)", M["subtype_allcomer_mixed"]["r2_weighted"], M["subtype_allcomer_mixed"]["r2_weighted_boot_ci"], COL["AllComer_Mixed"]),
        ("Co-Prim. pCR \u2192 EFS/Rel. (56)", M["coprimary_56_pcr_efs"]["r2_weighted"], M["coprimary_56_pcr_efs"]["r2_weighted_boot_ci"], COL["dark"]),
        ("Pure TNBC + B-59 (12)", M["coprimary_tnbc_12_efs"]["r2_weighted"], M["coprimary_tnbc_12_efs"]["r2_weighted_boot_ci"], COL["TNBC"]),
        ("HER2\u2212 Mixed (8)", M["subtype_her2neg_mixed"]["r2_weighted"], M["subtype_her2neg_mixed"]["r2_weighted_boot_ci"], COL["HER2-_Mixed"]),
        ("Conforti 2025 (iDFS \u2192 OS)", 0.46, None, "#8E8E8E"),
        ("Squifflet 2023 (HER2+ IPD)", 0.23, None, "#9A9A9A"),
        ("Yoshino 2025 (TNBC EFS)", 0.20, None, "#A8A8A8"),
        ("Conforti 2021 (pCR \u2192 DFS)", 0.14, None, "#B8B8B8"),
        ("CTNeoBC 2014 (pCR \u2192 EFS)", 0.03, None, "#CBCBCB"),
    ]
    y_pos = np.array([15.8, 14.8, 13.8, 12.8, 11.4, 10.4, 9.4, 8.4, 7.4, 6.4, 5.0, 4.0, 3.0, 2.0, 1.0])
    axB.axvspan(0.7225, 1.08, ymin=0.075, ymax=1.0, color="#E8F5E9", alpha=0.55, zorder=0)
    axB.axvline(0.7225, ymin=0.075, ymax=1.0, color="#2E7D32", lw=1.0, ls="--", zorder=1)
    axB.axvline(0.49, ymin=0.075, ymax=1.0, color="#E69F00", lw=0.9, ls=":", zorder=1)
    axB.axhline(12.1, color="#CCCCCC", lw=0.7, ls="-", zorder=1)
    axB.axhline(5.7, color="#CCCCCC", lw=0.7, ls="-", zorder=1)
    axB.text(0.742, 2.2, "IQWiG High\n(Lower 95% CI\n\u2265 0.72)", fontsize=5.5, color="#2E7D32", va="center", fontweight="bold", zorder=5)
    axB.text(0.01, -0.42, "*Pure HR+/HER2\u2212 (k=2; N=491): descriptive only (no regression).",
             fontsize=5.2, color="#444444", style="italic", bbox=dict(fc="white", ec="none", pad=0.5), zorder=6)

    for yp, (lbl, val, ci, col) in zip(y_pos, rows):
        axB.barh(yp, val, height=0.64, color=col, alpha=0.86, edgecolor="none", zorder=3)
        if ci is not None:
            axB.errorbar(val, yp, xerr=[[max(0, val - ci[0])], [max(0, ci[1] - val)]],
                         fmt="none", ecolor="#222222", elinewidth=0.80, capsize=1.8, zorder=4)
        axB.text(min(0.96, (ci[1] if ci else val) + 0.016), yp,
                 rhu(val, 3) if ci is not None else rhu(val, 2),
                 va="center", ha="left", fontsize=5.8, color="#222222",
                 bbox=dict(fc="white", ec="none", pad=0.35), zorder=6)

    axB.set_yticks(y_pos)
    axB.set_yticklabels([r[0] for r in rows], fontsize=5.85)
    axB.set_xlim(0, 1.09)
    axB.set_ylim(-0.95, 16.55)
    axB.set_xlabel("Weighted $R^2$ (95% bootstrap CI)")
    axB.set_title("B. Surrogacy Hierarchy & Benchmarks", fontweight="bold", loc="left", fontsize=8.8)

    # Panel C: Pre-2018 vs Post-2018 Era Comparison (updated pointwise STE OR = 2.11)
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
                label=f"Post-2018 (k={len(d_post)}; $R^2$={rhu(m_post['r2_weighted'], 2)})")
    axC.plot(xs, m_pre["intercept"] + m_pre["slope"] * xs, color=COL["HER2+"], lw=1.6)
    axC.plot(xs, m_post["intercept"] + m_post["slope"] * xs, color=COL["TNBC"], lw=1.6, ls="--")
    axC.axhline(0, color="#666666", lw=0.6, ls=":")
    axC.axvline(0, color="#666666", lw=0.6, ls=":")

    ei = L["era_interaction_cr2"]
    axC.text(0.025, 0.04,
             f"Pre-2018: $R^2$ = {rhu(m_pre['r2_weighted'], 3)}, \u03c4\u00b2 = {rhu(m_pre['tau2_full'], 4)}, STE OR = {rhu(m_pre['ste_or'], 2)}\n"
             f"Post-2018: $R^2$ = {rhu(m_post['r2_weighted'], 3)}, \u03c4\u00b2 = {rhu(m_post['tau2_full'], 4)}, STE OR = NR\n"
             f"Era\u00d7slope interaction: \u03b2 = {rhu(ei['interaction_beta'], 3)} (CR2 P = {rhu(ei['interaction_p_cr2'], 2)})",
             transform=axC.transAxes, fontsize=6.3, va="bottom", ha="left",
             bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="#CCCCCC", alpha=0.94), zorder=7)
    axC.set_xlabel("Treatment effect on pCR, log(OR)")
    axC.set_ylabel("EFS/related survival effect, log(HR)")
    axC.set_title("C. Pre-2018 vs Post-2018 Adjuvant-Rescue Era Comparison", fontweight="bold", loc="left", fontsize=8.8)
    axC.set_xlim(-2.55, 3.15)
    axC.set_ylim(-1.60, 1.35)
    axC.legend(loc="upper right", frameon=True, facecolor="white", framealpha=0.94, fontsize=6.3)

    save_fig(fig, "Figure_2")


# ==============================================================================
# FIGURE 3 (2x2): Perioperative TNBC ICI EFS (36m) & OS (60m) RMST + Stress Audit
# ==============================================================================
def make_figure_3():
    fig = plt.figure(figsize=(9.2, 7.10))
    gs = GridSpec(2, 2, figure=fig, height_ratios=[1.0, 1.08], hspace=0.40, wspace=0.42)
    axA = fig.add_subplot(gs[0, 0])
    axB = fig.add_subplot(gs[0, 1])
    axC = fig.add_subplot(gs[1, 0])
    axD = fig.add_subplot(gs[1, 1])

    rm = L["ici_perioperative_rmst"]

    # Panel A: Reconstructed Perioperative EFS Curves (0-36m) + GeparNuevo 36m iDFS (neoadj.-only)
    clean_ax(axA)
    kn_e = pd.read_csv(KM_DIR / "KEYNOTE522_EFS_pembro_coords.csv")
    kn_c = pd.read_csv(KM_DIR / "KEYNOTE522_EFS_placebo_coords.csv")
    im_e = pd.read_csv(KM_DIR / "IMpassion031_EFS_atezo_coords.csv")
    im_c = pd.read_csv(KM_DIR / "IMpassion031_EFS_placebo_coords.csv")
    kn_e36, kn_c36 = kn_e[kn_e["time"] <= 36], kn_c[kn_c["time"] <= 36]
    im_e36, im_c36 = im_e[im_e["time"] <= 36], im_c[im_c["time"] <= 36]

    axA.step(kn_e36["time"], 100 * kn_e36["survival"], where="post", color=COL["HER2+"], lw=1.6, label="KEYNOTE-522 Pembro (IA4)")
    axA.step(kn_c36["time"], 100 * kn_c36["survival"], where="post", color=COL["HER2+"], lw=1.2, ls="--", label="KEYNOTE-522 Placebo")
    axA.fill_between(kn_e36["time"], 100 * kn_c36["survival"].values, 100 * kn_e36["survival"].values, step="post", color=COL["HER2+"], alpha=0.13)
    axA.step(im_e36["time"], 100 * im_e36["survival"], where="post", color=COL["TNBC"], lw=1.5, label="IMpassion031 Atezo (final)")
    axA.step(im_c36["time"], 100 * im_c36["survival"], where="post", color=COL["TNBC"], lw=1.15, ls="--", label="IMpassion031 Placebo")
    axA.fill_between(im_e36["time"], 100 * im_c36["survival"].values, 100 * im_e36["survival"].values, step="post", color=COL["TNBC"], alpha=0.11)
    axA.axvline(36.0, color="#444444", lw=0.75, ls=":")
    axA.scatter([37.0, 37.0], [85.6, 77.2], s=36, marker="D", color=COL["HER2-_Mixed"], edgecolors="#111111", lw=0.6, zorder=6,
                label="GeparNuevo 36m iDFS (neoadj.-only)")
    axA.plot([37.0, 37.0], [77.2, 85.6], color=COL["HER2-_Mixed"], lw=1.2, zorder=5)
    axA.set_xlim(0, 39.2)
    axA.set_ylim(66.5, 101.5)
    axA.set_xticks(range(0, 42, 6))
    axA.set_xlabel("Time from randomization (months)")
    axA.set_ylabel("Event-free / iDFS (%)")
    axA.set_title("A. Perioperative EFS Curves (\u03c4 = 36 mo)", fontweight="bold", loc="left", fontsize=8.7)
    axA.legend(loc="lower left", frameon=True, facecolor="white", framealpha=0.94, fontsize=5.55)

    # Panel B: NEW! Reconstructed Perioperative OS Curves (0-60m: FDA Fig 47 & Nat Med Fig 2d)
    clean_ax(axB)
    kno_e = pd.read_csv(KM_DIR / "KEYNOTE522_OS_pembro_coords.csv")
    kno_c = pd.read_csv(KM_DIR / "KEYNOTE522_OS_placebo_coords.csv")
    imo_e = pd.read_csv(KM_DIR / "IMpassion031_OS_atezo_coords.csv")
    imo_c = pd.read_csv(KM_DIR / "IMpassion031_OS_placebo_coords.csv")
    kno_e60, kno_c60 = kno_e[kno_e["time"] <= 60], kno_c[kno_c["time"] <= 60]
    imo_e60, imo_c60 = imo_e[imo_e["time"] <= 60], imo_c[imo_c["time"] <= 60]

    axB.step(kno_e60["time"], 100 * kno_e60["survival"], where="post", color=COL["HER2+"], lw=1.6, label="KEYNOTE-522 Pembro OS (60m: 86.6%)")
    axB.step(kno_c60["time"], 100 * kno_c60["survival"], where="post", color=COL["HER2+"], lw=1.2, ls="--", label="KEYNOTE-522 Placebo OS (60m: 81.7%)")
    axB.fill_between(kno_e60["time"], 100 * kno_c60["survival"].values, 100 * kno_e60["survival"].values, step="post", color=COL["HER2+"], alpha=0.13)
    axB.step(imo_e60["time"], 100 * imo_e60["survival"], where="post", color=COL["TNBC"], lw=1.5, label="IMpassion031 Atezo OS (60m: 89.5%)")
    axB.step(imo_c60["time"], 100 * imo_c60["survival"], where="post", color=COL["TNBC"], lw=1.15, ls="--", label="IMpassion031 Placebo OS (60m: 80.2%)")
    axB.fill_between(imo_e60["time"], 100 * imo_c60["survival"].values, 100 * imo_e60["survival"].values, step="post", color=COL["TNBC"], alpha=0.11)
    axB.axvline(36.0, color="#777777", lw=0.75, ls=":")
    axB.axvline(60.0, color="#333333", lw=0.75, ls=":")
    axB.text(36.9, 98.5, "36 mo", fontsize=6.2, color="#444444", va="top")
    axB.set_xlim(0, 62.5)
    axB.set_ylim(70.5, 101.5)
    axB.set_xticks(range(0, 66, 12))
    axB.set_xlabel("Time from randomization (months)")
    axB.set_ylabel("Overall survival (%)")
    axB.set_title("B. Perioperative OS Curves (\u03c4 = 36 & 60 mo)", fontweight="bold", loc="left", fontsize=8.7)
    axB.legend(loc="lower left", frameon=True, facecolor="white", framealpha=0.94, fontsize=5.45)

    # Panel C: Paired EFS-RMST (36m) & OS-RMST (36m, 60m) Forest Plot (Individual Trials First + FE Pool!)
    clean_ax(axC)
    entries = [
        ("KEYNOTE-522 EFS (36m)", rm["efs_KEYNOTE522"]["delta_rmst36_mo"], rm["efs_KEYNOTE522"]["delta_rmst36_ci"], COL["HER2+"], "o", False),
        ("IMpassion031 EFS (36m)", rm["efs_IMpassion031"]["delta_rmst36_mo"], rm["efs_IMpassion031"]["delta_rmst36_ci"], COL["TNBC"], "o", False),
        ("2-RCT FE Pool EFS (36m)*", rm["efs_2rct_pool_36m"]["fe_delta_mo"], rm["efs_2rct_pool_36m"]["fe_ci95"], COL["dark"], "D", False),
        ("GeparNuevo iDFS (36m, neoadj.)", rm["efs_GeparNuevo_neoadj_only"]["delta_rmst36_mo"], rm["efs_GeparNuevo_neoadj_only"]["shape_envelope_gamma_06_15"], COL["HER2-_Mixed"], "s", True),
        ("KEYNOTE-522 OS (36m)", rm["os_KEYNOTE522"]["delta_rmst36_mo"], rm["os_KEYNOTE522"]["delta_rmst36_ci"], COL["sky"], "o", False),
        ("IMpassion031 OS (36m)", rm["os_IMpassion031"]["delta_rmst36_mo"], rm["os_IMpassion031"]["delta_rmst36_ci"], COL["gold"], "o", False),
        ("KEYNOTE-522 OS (60m)", rm["os_KEYNOTE522"]["delta_rmst60_mo"], rm["os_KEYNOTE522"]["delta_rmst60_ci"], COL["HER2+"], "^", False),
        ("IMpassion031 OS (60m)", rm["os_IMpassion031"]["delta_rmst60_mo"], rm["os_IMpassion031"]["delta_rmst60_ci"], COL["TNBC"], "^", False),
        ("2-RCT FE Pool OS (60m)*", rm["os_2rct_pool_60m"]["fe_delta_mo"], rm["os_2rct_pool_60m"]["fe_ci95"], COL["dark"], "D", False),
    ]
    y_pos = np.array([9.4, 8.4, 7.4, 6.4, 4.9, 3.9, 2.7, 1.7, 0.7])
    axC.axvline(0, color="#555555", lw=0.85, ls="--")
    axC.axhline(5.65, color="#CCCCCC", lw=0.8, ls="-")
    for yp, (lbl, est, ci, col, mk, is_shape) in zip(y_pos, entries):
        if is_shape:
            axC.plot([ci[0], ci[1]], [yp, yp], color=col, lw=1.25, ls="--", zorder=3)
            axC.scatter([est], [yp], marker=mk, s=30, facecolors="white", edgecolors=col, linewidths=1.2, zorder=5)
            axC.text(ci[1] + 0.18, yp, f"{rhu_signed(est, 2)} (shape {rhu_signed(ci[0], 2)} to {rhu_signed(ci[1], 2)})",
                     va="center", ha="left", fontsize=5.35, color="#222222", style="italic")
        else:
            axC.errorbar(est, yp, xerr=[[max(0, est - ci[0])], [max(0, ci[1] - est)]],
                         fmt=mk, color=col, ecolor=col, markersize=4.8 if mk != "D" else 5.4,
                         elinewidth=1.2, capsize=2.2, zorder=4)
            axC.text(ci[1] + 0.18, yp, f"{rhu_signed(est, 2)} ({rhu_signed(ci[0], 2)}, {rhu_signed(ci[1], 2)})",
                     va="center", ha="left", fontsize=5.4, color="#222222",
                     fontweight="bold" if mk == "D" else "normal")
    axC.text(0.0, -0.255, "*FE 95% CI shown; conservative k=2 t\u2081 mKH CIs span zero\n (EFS \u22124.67 to +7.49; OS60m \u22129.31 to +12.45 mo).",
             transform=axC.transAxes, fontsize=5.3, color="#444444", style="italic", va="top")
    axC.set_yticks(y_pos)
    axC.set_yticklabels([e[0] for e in entries], fontsize=5.85)
    axC.set_xlim(-1.45, 10.65)
    axC.set_ylim(0.0, 10.1)
    axC.set_xlabel("Reconstructed-IPD \u0394RMST (months; 95% CI)")
    axC.set_title("C. Perioperative EFS & OS \u0394RMST Gains", fontweight="bold", loc="left", fontsize=8.7)

    # Panel D: Bounded Early-Censoring EFS Stress Test (delta in [0.5, 5.0]) + Pooled Stress Values
    clean_ax(axD)
    kn_st = pd.DataFrame(rm["efs_KEYNOTE522"]["stress_delta_all_lt36m"])
    im_st = pd.DataFrame(rm["efs_IMpassion031"]["stress_delta_all_lt36m"])
    gp_st = pd.DataFrame(rm["efs_GeparNuevo_neoadj_only"]["stress_delta_10pct_early_cens"])
    d3p = rm["efs_2rct_pool_stress_d3"]
    d5p = rm["efs_2rct_pool_stress_d5"]

    axD.axhline(0, color="#555555", lw=0.85, ls="--")
    axD.axvline(1.0, color="#888888", lw=0.8, ls=":")
    axD.plot(kn_st["delta"], kn_st["delta_rmst"], "-o", color=COL["HER2+"], lw=1.6, ms=4.2,
             label="KEYNOTE-522 (<36m cens., 236/784)")
    axD.plot(im_st["delta"], im_st["delta_rmst"], "-s", color=COL["TNBC"], lw=1.5, ms=4.2,
             label="IMpassion031 (<36m cens., 18/165)")
    axD.plot(gp_st["delta"], gp_st["delta_rmst"], "-^", color=COL["HER2-_Mixed"], lw=1.45, ms=4.2,
             label="GeparNuevo (neoadj.-only; 10% bound)")

    axD.text(1.08, 0.78, "MAR\n(\u03b4 = 1.0)", fontsize=6.0, color="#444444")
    axD.text(0.025, 0.035,
             f"2-RCT FE stress \u03b4=3\u00d7: {rhu_signed(d3p['fe_delta_mo'], 2)} ({rhu_signed(d3p['fe_ci95'][0], 2)}, {rhu_signed(d3p['fe_ci95'][1], 2)}) mo\n"
             f"2-RCT FE stress \u03b4=5\u00d7: {rhu_signed(d5p['fe_delta_mo'], 2)} ({rhu_signed(d5p['fe_ci95'][0], 2)}, {rhu_signed(d5p['fe_ci95'][1], 2)}) mo\n"
             f"Pre-30m proxy Manski: KN522 [{rhu_signed(rm['efs_KEYNOTE522']['manski_nonadmin_lt30m_bounds'][0], 2)}, {rhu_signed(rm['efs_KEYNOTE522']['manski_nonadmin_lt30m_bounds'][1], 2)}]; "
             f"IMP031 [{rhu_signed(rm['efs_IMpassion031']['manski_nonadmin_lt30m_bounds'][0], 2)}, {rhu_signed(rm['efs_IMpassion031']['manski_nonadmin_lt30m_bounds'][1], 2)}]",
             transform=axD.transAxes, fontsize=5.45, va="bottom", ha="left",
             bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="#CCCCCC", alpha=0.94), zorder=7)
    axD.set_xlim(0.3, 5.25)
    axD.set_ylim(-0.95, 2.45)
    axD.set_xlabel("Post-censoring event hazard multiplier (\u03b4, ICI arm)")
    axD.set_ylabel("Stress-adjusted 36-mo EFS \u0394RMST (mo)")
    axD.set_title("D. Early-Censoring EFS Stress Test (\u03b4 \u2208 [0.5, 5.0])", fontweight="bold", loc="left", fontsize=8.7)
    axD.legend(loc="upper right", frameon=True, facecolor="white", framealpha=0.94, fontsize=5.65)

    save_fig(fig, "Figure_3")


# ==============================================================================
# SUPPLEMENTARY FIGURE S1: 24-Spec Multiverse WITH 95% CI Error Bars & IQWiG Color
# ==============================================================================
def _clean_spec_label(raw_spec):
    sub_map = {
        "Primary_55_verifiable_SE": "Primary (k=55)",
        "Primary_50_one_per_ctrl": "1-per-control (k=50)",
        "Direct_CI_51_only": "Direct-CI only (k=51)",
        "Strict_18_EFS_ypT0isN0": "Strict-18 (EFS, ypT0/is ypN0)",
    }
    x_map = {"logOR": "log(OR)", "logRR": "log(RR)", "delta_pCR": "\u0394pCR"}
    w_map = {"ivw_reml": "IVW-REML", "sample_size": "Sample size"}
    parts = raw_spec.split("__")
    return f"{sub_map.get(parts[0], parts[0])} | {x_map.get(parts[1], parts[1])} | {w_map.get(parts[2], parts[2])}"


def make_figure_s1():
    fig, axes = plt.subplots(1, 2, figsize=(12.6, 5.2))
    plt.subplots_adjust(wspace=0.46)

    ax = axes[0]
    clean_ax(ax)
    mvs = mv.sort_values("r2", ascending=True).reset_index(drop=True)
    y = np.arange(len(mvs))
    # Color strictly by CI-based IQWiG A10-05 grade (0 High, 18 Medium/Uncertain, 6 Low/Weak)
    grade_colors = {"High/Strong": "#2E7D32", "Medium/Uncertain": COL["HER2+"], "Low/Weak": "#8A9AA8"}
    cols = [grade_colors.get(g, "#8A9AA8") for g in mvs["iqwig_ci_grade"]]
    ax.barh(y, mvs["r2"], height=0.68, color=cols, alpha=0.86, zorder=3)
    xerr_lo = np.maximum(0.0, mvs["r2"].values - mvs["r2_ci_lo"].values)
    xerr_hi = np.maximum(0.0, mvs["r2_ci_hi"].values - mvs["r2"].values)
    ax.errorbar(mvs["r2"].values, y, xerr=[xerr_lo, xerr_hi], fmt="none",
                ecolor="#222222", elinewidth=0.75, capsize=1.6, zorder=4)

    ax.axvline(0.7225, color="#2E7D32", lw=1.0, ls="--", zorder=2)
    ax.axvline(0.49, color="#E69F00", lw=0.9, ls=":", zorder=2)
    # Custom clean legend
    from matplotlib.patches import Patch
    from matplotlib.lines import Line2D
    leg_items = [
        Patch(facecolor=COL["HER2+"], alpha=0.86, label="IQWiG Medium/Uncertain (18/24)"),
        Patch(facecolor="#8A9AA8", alpha=0.86, label="IQWiG Low/Weak (6/24)"),
        Line2D([0], [0], color="#2E7D32", lw=1.0, ls="--", label="0.7225 (High lower CI; 0/24)"),
        Line2D([0], [0], color="#E69F00", lw=0.9, ls=":", label="0.49 (Low upper CI cutoff)"),
    ]
    ax.set_yticks(y)
    ax.set_yticklabels([_clean_spec_label(s) for s in mvs["spec"]], fontsize=6.1)
    ax.set_xlim(0, 0.94)
    ax.set_xlabel("Weighted $R^2$ with 95% family-cluster bootstrap CI (1,500 replicates)")
    ax.set_title("A. 24-Specification Multiverse (CI-Based IQWiG Grades)", fontweight="bold", loc="left")
    ax.legend(handles=leg_items, loc="lower right", frameon=True, facecolor="white", framealpha=0.95, fontsize=6.0)

    ax = axes[1]
    clean_ax(ax)
    M = L["rmamv_cr2_models"]
    ep_items = [
        ("EFS + NSABP B-59 (k=24)", M["ep_efs_all_b59"]["r2_weighted"], M["ep_efs_all_b59"]["r2_weighted_boot_ci"], True),
        ("EFS locked (k=23)", M["ep_efs_all"]["r2_weighted"], M["ep_efs_all"]["r2_weighted_boot_ci"], True),
        ("Strict-18 EFS + ypT0/is ypN0 (k=18)", M["strict_18_pcr_efs"]["r2_weighted"], M["strict_18_pcr_efs"]["r2_weighted_boot_ci"], True),
        ("DFS (k=17)", M["ep_dfs_all"]["r2_weighted"], M["ep_dfs_all"]["r2_weighted_boot_ci"], False),
        ("iDFS (k=9)", M["ep_idfs_all"]["r2_weighted"], M["ep_idfs_all"]["r2_weighted_boot_ci"], False),
        ("Non-EFS pooled (k=32)", M["ep_non_efs"]["r2_weighted"], M["ep_non_efs"]["r2_weighted_boot_ci"], False),
    ]
    yp = np.arange(len(ep_items))[::-1]
    for yi, (lbl, val, ci, is_efs) in zip(yp, ep_items):
        ax.barh(yi, val, height=0.55, color=COL["HER2+"] if is_efs else COL["TNBC"], alpha=0.82, zorder=3)
        ax.errorbar(val, yi, xerr=[[max(0, val - ci[0])], [max(0, ci[1] - val)]],
                    fmt="none", ecolor="#222222", lw=1.0, capsize=2.5, zorder=4)
        ax.text(min(0.95, ci[1] + 0.02), yi, rhu(val, 3), va="center", fontsize=6.9,
                bbox=dict(fc="white", ec="none", pad=0.55), zorder=6)
    ax.axvline(0.7225, color="#2E7D32", lw=1.0, ls="--", zorder=1)
    ax.axvline(0.49, color="#E69F00", lw=0.9, ls=":", zorder=1)
    ax.set_yticks(yp)
    ax.set_yticklabels([x[0] for x in ep_items], fontsize=7.0)
    ax.set_xlim(0, 1.06)
    ax.set_xlabel("Trial-level weighted $R^2$ (95% bootstrap CI)")
    ax.set_title("B. Endpoint Definition Breakdown", fontweight="bold", loc="left")

    save_fig(fig, "Figure_S1")


# ==============================================================================
# SUPPLEMENTARY FIGURE S2: pCR/RCB-Mentioning Neoadjuvant RCT Subset (N = 449)
# ==============================================================================
def make_figure_s2():
    fig, axes = plt.subplots(1, 2, figsize=(12.8, 4.5))
    plt.subplots_adjust(wspace=0.72)

    ax = axes[0]
    clean_ax(ax)
    yrs = ct["start_year"].dropna().astype(int)
    yr_cnt = yrs.value_counts().sort_index()
    ax.bar(yr_cnt.index, yr_cnt.values, color=COL["HER2+"], alpha=0.82, width=0.75)
    ax.axvline(2017.5, color=COL["TNBC"], lw=1.2, ls="--")
    ax.text(2017.8, yr_cnt.max() * 0.90, "Post-2018\nRescue/ICI Era\n(n = 274)", fontsize=7.0, color=COL["TNBC"])
    ax.set_xlabel("Trial start year (ClinicalTrials.gov v2)")
    ax.set_ylabel("Number of registered RCTs")
    ax.set_title("A. pCR/RCB-Mentioning Neoadjuvant RCT Subset (N = 449)", fontweight="bold", loc="left", fontsize=9.0)

    ax = axes[1]
    clean_ax(ax)
    c_met = L["ctgov_449_census_supp"]
    metrics = [
        (f"Primary endpoint = pCR ({c_met['pcr_primary_n']}/449)", c_met["pcr_primary_pct"]),
        (f"Omitted pCR def., pCR-primary ({c_met['pcr_primary_def_unspecified_n']}/{c_met['pcr_primary_n']})", c_met["pcr_primary_def_unspecified_pct"]),
        (f"Confirmed completed \u226512 mo results ({c_met['strict_completed_results_posted_n']}/{c_met['strict_completed_n']})", c_met["strict_completed_results_posted_pct"]),
        (f"Explicit pCR def., pCR-primary ({c_met['pcr_primary_def_specified_n']}/{c_met['pcr_primary_n']})", c_met["pcr_primary_def_specified_pct"]),
        (f"All eligible \u226512 mo results ({c_met['completed_results_posted_n']}/{c_met['completed_elig_n']})", c_met["completed_results_posted_pct"]),
        (f"Retrospective registration >21 d ({c_met['retrospective_reg_n']}/449)", c_met["retrospective_reg_pct"]),
        (f"Overall structured results posted ({c_met['results_posted_n']}/449)", c_met["results_posted_pct"]),
        (f"Any RCB endpoint registered ({c_met['rcb_any_n']}/449)", c_met["rcb_any_pct"]),
        ("Arm-level RCB 0/I in catalog (2/55)", 3.6),
    ]
    yp = np.arange(len(metrics))[::-1]
    for yi, (lbl, val) in zip(yp, metrics):
        col = COL["TNBC"] if ("Omitted" in lbl or "RCB" in lbl or "Retrospective" in lbl) else COL["HER2+"]
        ax.barh(yi, val, height=0.58, color=col, alpha=0.84)
        ax.text(val + 1.5, yi, f"{val:.1f}%", va="center", fontsize=7.1)
    ax.set_yticks(yp)
    ax.set_yticklabels([m[0] for m in metrics], fontsize=6.9)
    ax.set_xlim(0, 92)
    ax.set_xlabel("Percentage of trials (%)")
    ax.set_title("B. Endpoint Governance & RCB Reporting Sparsity", fontweight="bold", loc="left", fontsize=9.0)

    save_fig(fig, "Figure_S2")


# ==============================================================================
# SUPPLEMENTARY FIGURE S3: PRISMA 2020 Screening & Selection Flow Diagram
# ==============================================================================
def make_figure_s3():
    fig, ax = plt.subplots(figsize=(9.2, 6.8))
    ax.set_xlim(0, 10)
    ax.set_ylim(0, 10)
    ax.axis("off")

    def box(x, y, w, h, title, body, fc="#FFFFFF", ec="#222222", title_col="#000000", lw=1.0, ls=1.28):
        p = FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.10,rounding_size=0.12",
                           facecolor=fc, edgecolor=ec, linewidth=lw)
        ax.add_patch(p)
        ax.text(x + w / 2, y + h - 0.16, title, ha="center", va="top", fontsize=7.4, fontweight="bold", color=title_col)
        ax.text(x + w / 2, y + h - 0.44, body, ha="center", va="top", fontsize=6.65, color="#1A1A1A", linespacing=ls)

    def arrow(x1, y1, x2, y2):
        ax.annotate("", xy=(x2, y2), xytext=(x1, y1),
                    arrowprops=dict(arrowstyle="-|>,head_width=0.22,head_length=0.32", lw=1.0, color="#333333"))

    ax.text(5.0, 9.78, "PRISMA 2020 Study Identification, Screening, and Co-Primary Corpus Assembly",
            ha="center", va="top", fontsize=9.8, fontweight="bold", color="#111111")

    # Stage 1: Identification (2 top boxes)
    box(0.3, 7.85, 4.3, 1.45, "ClinicalTrials.gov REST API v2 (Dec 13, 2026)",
        "pCR/RCB-mentioning randomized neoadjuvant\nbreast cancer trials (2005\u20132026): N = 449\n\u2192 488 NCT-linked PubMed records",
        fc="#F2F7FB", ec=COL["HER2+"])
    box(5.4, 7.85, 4.3, 1.45, "Targeted PubMed & Regulatory (Dec 14, 2026)",
        "Landmark & companion survival PubMed queries:\n254 additional unique PubMed records\n+ US FDA BLA 125514/125409/761170 & EU EMA EPARs",
        fc="#F2F7FB", ec=COL["HER2+"])

    arrow(2.45, 7.75, 3.6, 7.16)
    arrow(7.55, 7.75, 6.4, 7.16)

    # Stage 2: Combined Screened
    box(1.9, 6.02, 6.2, 1.04, "Unique PubMed Records Screened (N = 742)",
        "488 NCT-linked + 254 landmark/companion reports cross-referenced\nagainst 449 registry records and regulatory label tables",
        fc="#FFFFFF", ec="#222222", lw=1.1)

    # Stage 3: Screening Exclusion (right) + Full-text assessed (left)
    box(0.3, 3.55, 4.4, 1.65, "Peer-Reviewed Trial Reports Eligible (n = 87)",
        "86 primary/companion reports in locked baseline\n+ 1 Oct 2026 phase III TNBC ICI update\n(NSABP B-59/GeparDouze, PMID 42680950)\nLine-by-line SE, denominator & subtype audit",
        fc="#F7FAF7", ec="#2E7D32")
    box(5.2, 3.12, 4.5, 2.08, "Records Excluded (n = 655)",
        "\u2022 Non-randomized, single-arm, biomarker, or\n  patient-level responder-only analyses\n\u2022 Post-neoadjuvant rescue trials randomizing\n  post-surgery (KATHERINE, CREATE-X, OlympiA)\n\u2022 Unpublished peer-reviewed EFS (incl. NeoTRIPaPDL1)\n\u2022 Missing paired arm pCR / verifiable SE / unaligned\n  factorial mITT (incl. CALGB 40603)",
        fc="#FDF6F3", ec=COL["TNBC"], ls=1.22)

    arrow(4.3, 5.92, 2.55, 5.30)
    arrow(5.7, 5.92, 7.45, 5.30)

    # Stage 4: Final Included Modules (3 cleanly separated bottom boxes)
    arrow(2.50, 3.45, 1.68, 2.75)
    arrow(2.50, 3.45, 5.00, 2.75)
    arrow(2.50, 3.45, 8.32, 2.75)

    box(0.25, 0.35, 2.85, 2.30, "Locked Primary Corpus",
        "48 trial families (55 contrasts)\nEffective N = 23,810\n\u2022 51 direct CI + 4 Wald P SE\n\u2022 Strict-18 core (N = 7,112)\n\u2022 OS hierarchy: k = 38 (34 fam.)\n\u2022 Excl. GeparTrio sens.: k = 53",
        fc="#FFFFFF", ec=COL["HER2+"])
    box(3.575, 0.35, 2.85, 2.30, "Co-Primary (+ NSABP B-59)",
        "49 trial families (56 contrasts)\nEffective N = 25,360\n\u2022 Strict-19 core (N = 8,662)\n\u2022 Pure TNBC: k = 12 (N = 5,930)\n\u2022 OS hierarchy: k = 39 (35 fam.)\n\u2022 Strict-19 \u2229 OS: k = 12",
        fc="#F2F7FB", ec=COL["HER2+"], lw=1.2)
    box(6.90, 0.35, 2.85, 2.30, "TNBC ICI RMST & Registry",
        "Reconstructed IPD (N = 1,507):\n\u2022 KEYNOTE-522 EFS & OS (60m)\n\u2022 IMpassion031 EFS & OS (60m)\nNon-IPD / HR audit:\n\u2022 GeparNuevo (Weibull; neoadj.)\n\u2022 NSABP B-59 + 449 CT.gov",
        fc="#FFFFFF", ec=COL["purple"])

    save_fig(fig, "Figure_S3")


if __name__ == "__main__":
    make_figure_1()
    make_figure_2()
    make_figure_3()
    make_figure_s1()
    make_figure_s2()
    make_figure_s3()
    print("All 6 1.0 figures generated cleanly.")
