#!/usr/bin/env python3
"""
High-precision pixel digitization of published Kaplan-Meier EFS curves for:
  1) KEYNOTE-522 (Official FDA BLA 125514 Label, Fig 46, p. 185, N=1,174)
  2) IMpassion031 (Mittendorf et al., Nature Medicine 2025, PMC12283416, Fig 2a, N=333)

Produces:
  - Digitized step coordinates (time_months, survival_prob) per arm in CSV
  - Exact published Number-at-Risk tables in CSV
  - Visual verification overlay PNGs plotting digitized points on top of original figures
    to audit sub-pixel alignment before Guyot (2012) IPDfromKM reconstruction.
"""
import json
from pathlib import Path
import numpy as np
import pandas as pd
from PIL import Image
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(".")
SRC_DIR = ROOT / "raw_data/ici_km_sources"
OUT_DIR = ROOT / "_WORK/03_results/ici_km_digitized"
OUT_DIR.mkdir(parents=True, exist_ok=True)


def find_plot_box_dark_axes(gray, x_min_frac=0.05, x_max_frac=0.95, y_min_frac=0.05, y_max_frac=0.95, dark_thresh=100):
    """Locate exact y-axis spine (vertical line) and x-axis spine (horizontal line)."""
    H, W = gray.shape
    mask = gray < dark_thresh
    # Restrict search window
    y0, y1 = int(H * y_min_frac), int(H * y_max_frac)
    x0, x1 = int(W * x_min_frac), int(W * x_max_frac)
    sub = mask[y0:y1, x0:x1]

    # Longest contiguous or densest vertical line on left half for y-axis
    col_counts = sub[:, : (x1 - x0) // 2].sum(axis=0)
    y_axis_x = x0 + int(np.argmax(col_counts))

    # Densest horizontal line on bottom half for x-axis
    row_counts = sub[(y1 - y0) // 2 :, :].sum(axis=1)
    x_axis_y = y0 + (y1 - y0) // 2 + int(np.argmax(row_counts))

    # Find top & bottom extent of y-axis spine
    y_col = mask[:, max(0, y_axis_x - 2) : min(W, y_axis_x + 3)].any(axis=1)
    ys = np.where(y_col[y0:y1])[0] + y0
    # Longest contiguous vertical run containing x_axis_y
    top_y = x_axis_y
    while top_y > y0 and y_col[top_y - 1]:
        top_y -= 1
    # Find right extent of x-axis spine
    x_row = mask[max(0, x_axis_y - 2) : min(H, x_axis_y + 3), :].any(axis=0)
    right_x = y_axis_x
    while right_x < x1 - 1 and x_row[right_x + 1]:
        right_x += 1

    return y_axis_x, right_x, top_y, x_axis_y


def digitize_impassion031():
    """
    IMpassion031 Nature Medicine 2025 Fig 2a (top-left panel of IMpassion031_Fig2.png):
      Red curve = Atezolizumab + CT (n=165, 31 events)
      Blue curve = Placebo + CT (n=168, 41 events)
      X-axis = 0 to 60 months (ticks every 3 months); Y-axis = 0 to 100% (ticks every 10%)
    """
    img = np.array(Image.open(SRC_DIR / "IMpassion031_Fig2.png").convert("RGB"))
    H, W, _ = img.shape
    # Crop Panel a (top-left quadrant: x in [0, 0.48*W], y in [0, 0.48*H])
    crop = img[: int(H * 0.47), : int(W * 0.49), :]
    gray = crop.mean(axis=2)
    y_axis_x, right_x, top_y, x_axis_y = find_plot_box_dark_axes(
        gray, x_min_frac=0.10, x_max_frac=0.98, y_min_frac=0.01, y_max_frac=0.95, dark_thresh=140
    )

    # Refine exact y=100% tick and x=60 tick via tick marks along y_axis_x and x_axis_y
    # Tick marks extend LEFT of y_axis_x (x = y_axis_x - 6 .. y_axis_x - 3)
    left_strip = (gray[:, y_axis_x - 8 : y_axis_x - 2] < 150).any(axis=1)
    tick_ys = []
    in_run = False
    for y in range(max(0, top_y - 10), x_axis_y + 5):
        if left_strip[y] and not in_run:
            start = y
            in_run = True
        elif not left_strip[y] and in_run:
            tick_ys.append(0.5 * (start + y - 1))
            in_run = False
    if in_run:
        tick_ys.append(0.5 * (start + x_axis_y))
    # Expect 11 ticks (100, 90, ..., 0)
    y_100 = tick_ys[0] if len(tick_ys) >= 11 else float(top_y)
    y_0 = tick_ys[-1] if len(tick_ys) >= 11 else float(x_axis_y)

    # Bottom ticks extend BELOW x_axis_y (y = x_axis_y + 3 .. x_axis_y + 8)
    bot_strip = (gray[x_axis_y + 3 : x_axis_y + 9, :] < 150).any(axis=0)
    tick_xs = []
    in_run = False
    for x in range(y_axis_x - 5, min(crop.shape[1], right_x + 10)):
        if bot_strip[x] and not in_run:
            start = x
            in_run = True
        elif not bot_strip[x] and in_run:
            tick_xs.append(0.5 * (start + x - 1))
            in_run = False
    if in_run:
        tick_xs.append(0.5 * (start + right_x))
    # Expect 21 ticks (0, 3, 6, ..., 60)
    x_0 = tick_xs[0] if len(tick_xs) >= 21 else float(y_axis_x)
    x_60 = tick_xs[20] if len(tick_xs) >= 21 else float(right_x)

    print(f"[IMpassion031] y_ticks={len(tick_ys)} (y100={y_100:.1f}, y0={y_0:.1f}), x_ticks={len(tick_xs)} (x0={x_0:.1f}, x60={x_60:.1f})")

    # Color masks inside plot region (above y=55% to exclude legend table!)
    R = crop[:, :, 0].astype(float)
    G = crop[:, :, 1].astype(float)
    B = crop[:, :, 2].astype(float)
    y_cut_low = int(y_100 + 0.45 * (y_0 - y_100))  # S >= 55% (both EFS curves stay above 70%!)

    red_mask = (R > 160) & (R - G > 55) & (R - B > 55)
    blue_mask = (B > 120) & (B - R > 45) & (B - G > 15)

    def trace_monotone(mask, x_start, x_end, t_max):
        xs = np.arange(int(round(x_start)), int(round(x_end)) + 1)
        pts = [(0.0, 1.0)]
        raw_s = []
        for x in xs:
            ys = np.where(mask[max(0, int(y_100) - 5) : y_cut_low, x])[0] + max(0, int(y_100) - 5)
            if len(ys) > 0:
                # Use median y (censoring ticks are symmetric vertical bars centered on curve!)
                y_med = float(np.median(ys))
                t = (x - x_0) / (x_60 - x_0) * t_max
                s = (y_0 - y_med) / (y_0 - y_100)
                if 0.0 <= t <= t_max + 0.5:
                    raw_s.append((t, float(np.clip(s, 0.0, 1.0))))
        # Enforce monotone non-increasing survival via rolling median smoothing + isotonic enforcement
        df_r = pd.DataFrame(raw_s, columns=["t", "s"])
        df_r["s_med"] = df_r["s"].rolling(3, center=True, min_periods=1).median()
        # Sample on 0.5-month grid and enforce non-increasing
        grid = np.arange(0.0, t_max + 0.01, 0.5)
        out = []
        cur_s = 1.0
        for tg in grid:
            sub = df_r[(df_r["t"] >= tg - 0.35) & (df_r["t"] <= tg + 0.35)]
            if len(sub) > 0:
                s_val = float(sub["s_med"].median())
                cur_s = min(cur_s, s_val)
            out.append((round(float(tg), 2), round(cur_s, 4)))
        return pd.DataFrame(out, columns=["time", "survival"])

    df_atezo = trace_monotone(red_mask, x_0, x_60, 60.0)
    df_pbo = trace_monotone(blue_mask, x_0, x_60, 60.0)

    # Save CSVs & exact risk table from Fig 2a
    df_atezo.to_csv(OUT_DIR / "IMpassion031_EFS_atezo_coords.csv", index=False)
    df_pbo.to_csv(OUT_DIR / "IMpassion031_EFS_placebo_coords.csv", index=False)
    nar = pd.DataFrame({
        "time": list(range(0, 63, 3)),
        "atezo_nrisk": [165, 158, 157, 152, 151, 146, 139, 135, 132, 130, 130, 127, 120, 89, 78, 75, 73, 66, 48, 24, 3],
        "placebo_nrisk": [168, 161, 153, 146, 143, 139, 132, 128, 125, 123, 119, 116, 112, 79, 69, 67, 66, 56, 37, 21, 3],
    })
    nar.to_csv(OUT_DIR / "IMpassion031_EFS_nrisk.csv", index=False)

    # Visual verification overlay
    fig, ax = plt.subplots(figsize=(8, 6), dpi=180)
    ax.imshow(crop)
    ax.plot(x_0 + df_atezo["time"] / 60.0 * (x_60 - x_0), y_0 - df_atezo["survival"] * (y_0 - y_100),
            "lime", lw=1.2, ls="--", label="Digitized Atezo+CT")
    ax.plot(x_0 + df_pbo["time"] / 60.0 * (x_60 - x_0), y_0 - df_pbo["survival"] * (y_0 - y_100),
            "cyan", lw=1.2, ls="--", label="Digitized Placebo+CT")
    ax.legend(loc="lower left", fontsize=8)
    ax.set_title("IMpassion031 Fig 2a Digitization Overlay Check")
    fig.tight_layout()
    fig.savefig(OUT_DIR / "verify_overlay_IMpassion031.png")
    plt.close(fig)

    print(f"  Atezo 12m={df_atezo.loc[df_atezo.time==12,'survival'].values[0]:.3f}, 24m={df_atezo.loc[df_atezo.time==24,'survival'].values[0]:.3f}, 36m={df_atezo.loc[df_atezo.time==36,'survival'].values[0]:.3f}")
    print(f"  Pbo   12m={df_pbo.loc[df_pbo.time==12,'survival'].values[0]:.3f}, 24m={df_pbo.loc[df_pbo.time==24,'survival'].values[0]:.3f}, 36m={df_pbo.loc[df_pbo.time==36,'survival'].values[0]:.3f}")
    return {"y_100": y_100, "y_0": y_0, "x_0": x_0, "x_60": x_60}


def digitize_keynote522():
    """
    KEYNOTE-522 FDA Keytruda Label Fig 46 (KEYNOTE522_Fig46_EFS_0.png, 1878 x 1681):
      Black solid curve = KEYTRUDA + Chemo/KEYTRUDA (n=784, 123 events)
      Gray dashed curve = Placebo + Chemo/Placebo (n=390, 93 events)
      X-axis = 0 to 51 months (major ticks every 3 months); Y-axis = 0 to 100% (ticks every 10%)
    """
    img = np.array(Image.open(SRC_DIR / "KEYNOTE522_Fig46_EFS_0.png").convert("RGB"))
    H, W, _ = img.shape
    gray = img.mean(axis=2)

    # Locate the plot box (black frame border around the KM plot)
    y_axis_x, right_x, top_y, x_axis_y = find_plot_box_dark_axes(
        gray, x_min_frac=0.05, x_max_frac=0.98, y_min_frac=0.02, y_max_frac=0.90, dark_thresh=80
    )

    # Find major y-ticks extending LEFT of y_axis_x (length ~15-25px)
    left_strip = (gray[:, y_axis_x - 18 : y_axis_x - 8] < 100).any(axis=1)
    tick_ys = []
    in_run = False
    for y in range(max(0, top_y - 10), x_axis_y + 10):
        if left_strip[y] and not in_run:
            start = y; in_run = True
        elif not left_strip[y] and in_run:
            tick_ys.append(0.5 * (start + y - 1)); in_run = False
    if in_run:
        tick_ys.append(0.5 * (start + x_axis_y))
    # Major ticks (100, 90, ..., 0) are 11 ticks; minor ticks may be shorter
    # Filter by length >= 14 px left of y_axis_x
    left_long = (gray[:, y_axis_x - 20 : y_axis_x - 12] < 100).any(axis=1)
    major_ys = []
    in_run = False
    for y in range(max(0, top_y - 10), x_axis_y + 10):
        if left_long[y] and not in_run:
            start = y; in_run = True
        elif not left_long[y] and in_run:
            major_ys.append(0.5 * (start + y - 1)); in_run = False
    if in_run:
        major_ys.append(0.5 * (start + x_axis_y))
    y_100 = major_ys[0] if len(major_ys) == 11 else tick_ys[0]
    y_0 = major_ys[-1] if len(major_ys) == 11 else tick_ys[-1]

    # Major x-ticks extending BELOW x_axis_y (0, 3, 6, ..., 51 = 18 major ticks)
    bot_long = (gray[x_axis_y + 12 : x_axis_y + 20, :] < 100).any(axis=0)
    major_xs = []
    in_run = False
    for x in range(max(0, y_axis_x - 10), min(W, right_x + 10)):
        if bot_long[x] and not in_run:
            start = x; in_run = True
        elif not bot_long[x] and in_run:
            major_xs.append(0.5 * (start + x - 1)); in_run = False
    if in_run:
        major_xs.append(0.5 * (start + right_x))
    x_0 = major_xs[0] if len(major_xs) >= 18 else float(y_axis_x)
    x_51 = major_xs[17] if len(major_xs) >= 18 else float(right_x)

    print(f"[KEYNOTE-522] img={W}x{H}, major_ys={len(major_ys)} (y100={y_100:.1f}, y0={y_0:.1f}), major_xs={len(major_xs)} (x0={x_0:.1f}, x51={x_51:.1f})")

    # Distinguish BLACK solid curve (gray < 55) vs GRAY dashed curve (gray in [95, 175])
    # Restrict search to S in [65%, 100%] and x from x_0 to x_48 (excluding top-right legend box at t>31 & S>88%)
    y_s65 = int(y_0 - 0.65 * (y_0 - y_100))
    y_s88 = int(y_0 - 0.88 * (y_0 - y_100))
    x_leg = int(x_0 + 30.0 / 51.0 * (x_51 - x_0))

    black_mask = (gray < 65)
    gray_mask = (gray >= 85) & (gray <= 175)
    # Mask out top-right legend box
    black_mask[:y_s88, x_leg:] = False
    gray_mask[:y_s88, x_leg:] = False
    # Mask out axis frame lines
    black_mask[: int(y_100) - 4, :] = False
    black_mask[:, : int(x_0) + 2] = False
    black_mask[:, int(x_51) - 4 :] = False
    gray_mask[: int(y_100) - 4, :] = False
    gray_mask[:, : int(x_0) + 2] = False
    gray_mask[:, int(x_51) - 4 :] = False

    def trace_kn522(mask, t_max_curve, init_split_t=6.0):
        raw = []
        for x in range(int(x_0) + 3, int(x_0 + t_max_curve / 51.0 * (x_51 - x_0))):
            t = (x - x_0) / (x_51 - x_0) * 51.0
            ys = np.where(mask[int(y_100) - 3 : y_s65, x])[0] + (int(y_100) - 3)
            if len(ys) > 0:
                y_med = float(np.median(ys))
                s = (y_0 - y_med) / (y_0 - y_100)
                raw.append((t, float(np.clip(s, 0.0, 1.0))))
        df_r = pd.DataFrame(raw, columns=["t", "s"])
        df_r["s_med"] = df_r["s"].rolling(7, center=True, min_periods=1).median()
        grid = np.arange(0.0, t_max_curve + 0.01, 0.5)
        out = []
        cur_s = 1.0
        for tg in grid:
            sub = df_r[(df_r["t"] >= tg - 0.6) & (df_r["t"] <= tg + 0.6)]
            if len(sub) > 0:
                s_val = float(sub["s_med"].median())
                cur_s = min(cur_s, s_val)
            out.append((round(float(tg), 2), round(cur_s, 4)))
        return pd.DataFrame(out, columns=["time", "survival"])

    # Trace black (pembro) first, then trace gray (placebo) strictly masking out pixels
    # within 10px of the black curve after t > 11 months (eliminates anti-aliased gray halo
    # around black censoring ticks at t=24m)
    df_pembro = trace_kn522(black_mask, 48.0)
    gray_clean = gray_mask.copy()
    for x in range(int(x_0 + 11.5 / 51.0 * (x_51 - x_0)), int(x_0 + 47.0 / 51.0 * (x_51 - x_0))):
        t_val = (x - x_0) / (x_51 - x_0) * 51.0
        s_p = float(np.interp(t_val, df_pembro["time"], df_pembro["survival"]))
        y_p = int(round(y_0 - s_p * (y_0 - y_100)))
        gray_clean[: min(H, y_p + 16), x] = False
    df_pbo = trace_kn522(gray_clean, 46.5)

    df_pembro.to_csv(OUT_DIR / "KEYNOTE522_EFS_pembro_coords.csv", index=False)
    df_pbo.to_csv(OUT_DIR / "KEYNOTE522_EFS_placebo_coords.csv", index=False)

    nar = pd.DataFrame({
        "time": list(range(0, 54, 3)),
        "pembro_nrisk": [784, 781, 769, 751, 728, 718, 702, 692, 681, 671, 652, 551, 433, 303, 165, 28, 0, 0],
        "placebo_nrisk": [390, 386, 382, 368, 358, 342, 328, 319, 310, 304, 297, 250, 195, 140, 83, 17, 0, 0],
    })
    nar.to_csv(OUT_DIR / "KEYNOTE522_EFS_nrisk.csv", index=False)

    # Visual overlay check
    fig, ax = plt.subplots(figsize=(8, 7), dpi=180)
    ax.imshow(img)
    ax.plot(x_0 + df_pembro["time"] / 51.0 * (x_51 - x_0), y_0 - df_pembro["survival"] * (y_0 - y_100),
            "red", lw=1.4, ls="--", label="Digitized Pembro+Chemo")
    ax.plot(x_0 + df_pbo["time"] / 51.0 * (x_51 - x_0), y_0 - df_pbo["survival"] * (y_0 - y_100),
            "dodgerblue", lw=1.4, ls="--", label="Digitized Placebo+Chemo")
    ax.legend(loc="lower left", fontsize=8)
    ax.set_title("KEYNOTE-522 FDA Fig 46 Digitization Overlay Check")
    fig.tight_layout()
    fig.savefig(OUT_DIR / "verify_overlay_KEYNOTE522.png")
    plt.close(fig)

    print(f"  Pembro 12m={df_pembro.loc[df_pembro.time==12,'survival'].values[0]:.3f}, 24m={df_pembro.loc[df_pembro.time==24,'survival'].values[0]:.3f}, 36m={df_pembro.loc[df_pembro.time==36,'survival'].values[0]:.3f}")
    print(f"  Pbo    12m={df_pbo.loc[df_pbo.time==12,'survival'].values[0]:.3f}, 24m={df_pbo.loc[df_pbo.time==24,'survival'].values[0]:.3f}, 36m={df_pbo.loc[df_pbo.time==36,'survival'].values[0]:.3f}")
    return {"y_100": y_100, "y_0": y_0, "x_0": x_0, "x_51": x_51}


def digitize_impassion031_os():
    """
    IMpassion031 Nature Medicine 2025 Fig 2d (bottom-right quadrant of IMpassion031_Fig2.png):
      Red curve  = Atezolizumab + CT (n=165, 16 events; 1-yr 99%, 2-yr 95%)
      Blue curve = Placebo + CT (n=168, 28 events; 1-yr 96%, 2-yr 90%)
      X-axis = 0 to 60 months (ticks every 3 months); Y-axis = 0 to 100% (ticks every 10%)
    """
    img = np.array(Image.open(SRC_DIR / "IMpassion031_Fig2.png").convert("RGB"))
    H, W, _ = img.shape
    crop = img[int(H * 0.49) :, int(W * 0.49) :, :]
    gray = crop.mean(axis=2)
    y_axis_x, right_x, top_y, x_axis_y = find_plot_box_dark_axes(
        gray, x_min_frac=0.05, x_max_frac=0.98, y_min_frac=0.01, y_max_frac=0.92, dark_thresh=140
    )

    left_strip = (gray[:, y_axis_x - 8 : y_axis_x - 2] < 150).any(axis=1)
    tick_ys = []
    in_run = False
    for y in range(max(0, top_y - 10), x_axis_y + 5):
        if left_strip[y] and not in_run:
            start = y; in_run = True
        elif not left_strip[y] and in_run:
            tick_ys.append(0.5 * (start + y - 1)); in_run = False
    if in_run:
        tick_ys.append(0.5 * (start + x_axis_y))
    y_100 = tick_ys[0] if len(tick_ys) >= 11 else float(top_y)
    y_0 = tick_ys[-1] if len(tick_ys) >= 11 else float(x_axis_y)

    bot_strip = (gray[x_axis_y + 3 : x_axis_y + 9, :] < 150).any(axis=0)
    tick_xs = []
    in_run = False
    for x in range(y_axis_x - 5, min(crop.shape[1], right_x + 10)):
        if bot_strip[x] and not in_run:
            start = x; in_run = True
        elif not bot_strip[x] and in_run:
            tick_xs.append(0.5 * (start + x - 1)); in_run = False
    if in_run:
        tick_xs.append(0.5 * (start + right_x))
    x_0 = tick_xs[0] if len(tick_xs) >= 21 else float(y_axis_x)
    x_60 = tick_xs[20] if len(tick_xs) >= 21 else float(right_x)

    print(f"[IMpassion031 OS] y_ticks={len(tick_ys)} (y100={y_100:.1f}, y0={y_0:.1f}), x_ticks={len(tick_xs)} (x0={x_0:.1f}, x60={x_60:.1f})")

    R = crop[:, :, 0].astype(float)
    G = crop[:, :, 1].astype(float)
    B = crop[:, :, 2].astype(float)
    # Both OS curves stay above 70%; legend/inset table is below S ~ 62%
    y_cut_low = int(y_100 + 0.34 * (y_0 - y_100))

    red_mask = (R > 160) & (R - G > 55) & (R - B > 55)
    blue_mask = (B > 120) & (B - R > 45) & (B - G > 15)

    def trace_monotone(mask, x_start, x_end, t_max):
        xs = np.arange(int(round(x_start)), int(round(x_end)) + 1)
        raw_s = []
        for x in xs:
            ys = np.where(mask[max(0, int(y_100) - 5) : y_cut_low, x])[0] + max(0, int(y_100) - 5)
            if len(ys) > 0:
                y_med = float(np.median(ys))
                t = (x - x_0) / (x_60 - x_0) * t_max
                s = (y_0 - y_med) / (y_0 - y_100)
                if 0.0 <= t <= t_max + 0.5:
                    raw_s.append((t, float(np.clip(s, 0.0, 1.0))))
        df_r = pd.DataFrame(raw_s, columns=["t", "s"])
        df_r["s_med"] = df_r["s"].rolling(3, center=True, min_periods=1).median()
        grid = np.arange(0.0, t_max + 0.01, 0.5)
        out = []
        cur_s = 1.0
        for tg in grid:
            sub = df_r[(df_r["t"] >= tg - 0.35) & (df_r["t"] <= tg + 0.35)]
            if len(sub) > 0:
                s_val = float(sub["s_med"].median())
                cur_s = min(cur_s, s_val)
            out.append((round(float(tg), 2), round(cur_s, 4)))
        return pd.DataFrame(out, columns=["time", "survival"])

    df_atezo = trace_monotone(red_mask, x_0, x_60, 60.0)
    df_pbo = trace_monotone(blue_mask, x_0, x_60, 60.0)

    df_atezo.to_csv(OUT_DIR / "IMpassion031_OS_atezo_coords.csv", index=False)
    df_pbo.to_csv(OUT_DIR / "IMpassion031_OS_placebo_coords.csv", index=False)
    nar = pd.DataFrame({
        "time": list(range(0, 63, 3)),
        "atezo_nrisk":   [165, 161, 161, 157, 156, 153, 148, 146, 145, 144, 139, 137, 128, 96, 82, 79, 77, 68, 49, 24, 3],
        "placebo_nrisk": [168, 166, 159, 153, 151, 149, 146, 142, 139, 137, 134, 127, 121, 87, 77, 75, 74, 64, 41, 21, 3],
    })
    nar.to_csv(OUT_DIR / "IMpassion031_OS_nrisk.csv", index=False)

    fig, ax = plt.subplots(figsize=(8, 6), dpi=180)
    ax.imshow(crop)
    ax.plot(x_0 + df_atezo["time"] / 60.0 * (x_60 - x_0), y_0 - df_atezo["survival"] * (y_0 - y_100),
            "lime", lw=1.2, ls="--", label="Digitized Atezo+CT OS")
    ax.plot(x_0 + df_pbo["time"] / 60.0 * (x_60 - x_0), y_0 - df_pbo["survival"] * (y_0 - y_100),
            "cyan", lw=1.2, ls="--", label="Digitized Placebo+CT OS")
    ax.legend(loc="lower left", fontsize=8)
    ax.set_title("IMpassion031 Fig 2d OS Digitization Overlay Check")
    fig.tight_layout()
    fig.savefig(OUT_DIR / "verify_overlay_IMpassion031_OS.png")
    plt.close(fig)

    for tm in (12, 24, 36, 60):
        print(f"  OS {tm}m: Atezo={df_atezo.loc[df_atezo.time==tm,'survival'].values[0]:.4f}, Pbo={df_pbo.loc[df_pbo.time==tm,'survival'].values[0]:.4f}")
    return {"y_100": y_100, "y_0": y_0, "x_0": x_0, "x_60": x_60}


def digitize_keynote522_os():
    """
    KEYNOTE-522 FDA Keytruda Label Fig 47 (KEYNOTE522_Fig47_OS_0.png, 1876 x 1683):
      Black solid curve = KEYTRUDA + Chemo/KEYTRUDA (n=784, 115 deaths)
      Gray dashed curve = Placebo + Chemo/Placebo (n=390, 85 deaths)
      X-axis = 0 to 84 months (major ticks every 6 months = 15 major ticks); Y-axis = 0 to 100%
    """
    img = np.array(Image.open(SRC_DIR / "KEYNOTE522_Fig47_OS_0.png").convert("RGB"))
    H, W, _ = img.shape
    gray = img.mean(axis=2)

    y_axis_x, right_x, top_y, x_axis_y = find_plot_box_dark_axes(
        gray, x_min_frac=0.05, x_max_frac=0.98, y_min_frac=0.01, y_max_frac=0.88, dark_thresh=80
    )

    left_long = (gray[:, y_axis_x - 20 : y_axis_x - 12] < 100).any(axis=1)
    major_ys = []
    in_run = False
    for y in range(max(0, top_y - 10), x_axis_y + 10):
        if left_long[y] and not in_run:
            start = y; in_run = True
        elif not left_long[y] and in_run:
            major_ys.append(0.5 * (start + y - 1)); in_run = False
    if in_run:
        major_ys.append(0.5 * (start + x_axis_y))
    y_100 = major_ys[0] if len(major_ys) >= 11 else float(top_y)
    y_0 = major_ys[-1] if len(major_ys) >= 11 else float(x_axis_y)

    # Major x-ticks extending BELOW x_axis_y (0, 6, 12, ..., 84 = 15 major ticks)
    bot_long = (gray[x_axis_y + 12 : x_axis_y + 20, :] < 100).any(axis=0)
    major_xs = []
    in_run = False
    for x in range(max(0, y_axis_x - 10), min(W, right_x + 10)):
        if bot_long[x] and not in_run:
            start = x; in_run = True
        elif not bot_long[x] and in_run:
            major_xs.append(0.5 * (start + x - 1)); in_run = False
    if in_run:
        major_xs.append(0.5 * (start + right_x))
    x_0 = major_xs[0] if len(major_xs) >= 15 else float(y_axis_x)
    x_84 = major_xs[14] if len(major_xs) >= 15 else float(right_x)

    print(f"[KEYNOTE-522 OS] img={W}x{H}, major_ys={len(major_ys)} (y100={y_100:.1f}, y0={y_0:.1f}), major_xs={len(major_xs)} (x0={x_0:.1f}, x84={x_84:.1f})")

    # Both OS curves stay in [73%, 100%]; legend lines are at t in [50, 62] and S in [92%, 98%]
    y_s70 = int(y_0 - 0.70 * (y_0 - y_100))
    y_s91 = int(y_0 - 0.91 * (y_0 - y_100))
    x_leg_lo = int(x_0 + 48.0 / 84.0 * (x_84 - x_0))
    x_leg_hi = int(x_0 + 68.0 / 84.0 * (x_84 - x_0))

    black_mask = (gray < 65)
    gray_mask = (gray >= 85) & (gray <= 175)
    # Mask legend box region (t in [48, 68], S > 91%)
    black_mask[:y_s91, x_leg_lo:x_leg_hi] = False
    gray_mask[:y_s91, x_leg_lo:x_leg_hi] = False
    # Mask axis borders
    black_mask[: int(y_100) - 5, :] = False
    black_mask[:, : int(x_0) + 2] = False
    black_mask[:, int(x_84) + 2 :] = False
    gray_mask[: int(y_100) - 5, :] = False
    gray_mask[:, : int(x_0) + 2] = False
    gray_mask[:, int(x_84) + 2 :] = False

    def trace_kn_os(mask, t_max_curve, step=0.5):
        raw = []
        x_end = int(min(W - 1, x_0 + t_max_curve / 84.0 * (x_84 - x_0)))
        for x in range(int(x_0) + 3, x_end + 1):
            t = (x - x_0) / (x_84 - x_0) * 84.0
            ys = np.where(mask[int(y_100) - 4 : y_s70, x])[0] + (int(y_100) - 4)
            if len(ys) > 0:
                y_med = float(np.median(ys))
                s = (y_0 - y_med) / (y_0 - y_100)
                raw.append((t, float(np.clip(s, 0.0, 1.0))))
        df_r = pd.DataFrame(raw, columns=["t", "s"])
        df_r["s_med"] = df_r["s"].rolling(7, center=True, min_periods=1).median()
        grid = np.arange(0.0, t_max_curve + 0.01, step)
        out = []
        cur_s = 1.0
        for tg in grid:
            sub = df_r[(df_r["t"] >= tg - 0.6) & (df_r["t"] <= tg + 0.6)]
            if len(sub) > 0:
                s_val = float(sub["s_med"].median())
                cur_s = min(cur_s, s_val)
            out.append((round(float(tg), 2), round(cur_s, 4)))
        return pd.DataFrame(out, columns=["time", "survival"])

    # Trace black (pembro) up to 84.0m
    df_pembro = trace_kn_os(black_mask, 84.0, step=0.5)

    # For gray (placebo):
    # - For t > 24.0m, placebo lies strictly below pembro; mask out anti-aliased gray halo around black curve & censoring ticks (above y_p + 14px)
    # - For t <= 24.0m, mask out only pixels immediately within +-3px of black curve where gray is purely anti-aliasing
    gray_clean = gray_mask.copy()
    for x in range(int(x_0) + 3, int(min(W - 1, x_0 + 83.5 / 84.0 * (x_84 - x_0)))):
        t_val = (x - x_0) / (x_84 - x_0) * 84.0
        s_p = float(np.interp(t_val, df_pembro["time"], df_pembro["survival"]))
        y_p = int(round(y_0 - s_p * (y_0 - y_100)))
        if t_val > 24.5:
            gray_clean[: min(H, y_p + 15), x] = False
        elif t_val < 18.0:
            # Placebo is >= pembro here (near 99-100% then 98% until ~15m); mask anti-aliased gray below pembro
            gray_clean[max(0, y_p - 2) : y_s70, x] = False
    df_pbo = trace_kn_os(gray_clean, 83.0, step=0.5)

    df_pembro.to_csv(OUT_DIR / "KEYNOTE522_OS_pembro_coords.csv", index=False)
    df_pbo.to_csv(OUT_DIR / "KEYNOTE522_OS_placebo_coords.csv", index=False)

    nar = pd.DataFrame({
        "time": list(range(0, 90, 6)),
        "pembro_nrisk":  [784, 777, 760, 742, 720, 712, 698, 693, 683, 677, 670, 656, 448, 176, 0],
        "placebo_nrisk": [390, 389, 385, 366, 354, 345, 336, 328, 321, 318, 313, 300, 199, 82, 0],
    })
    nar.to_csv(OUT_DIR / "KEYNOTE522_OS_nrisk.csv", index=False)

    fig, ax = plt.subplots(figsize=(8, 7), dpi=180)
    ax.imshow(img)
    ax.plot(x_0 + df_pembro["time"] / 84.0 * (x_84 - x_0), y_0 - df_pembro["survival"] * (y_0 - y_100),
            "red", lw=1.4, ls="--", label="Digitized Pembro+Chemo OS")
    ax.plot(x_0 + df_pbo["time"] / 84.0 * (x_84 - x_0), y_0 - df_pbo["survival"] * (y_0 - y_100),
            "dodgerblue", lw=1.4, ls="--", label="Digitized Placebo+Chemo OS")
    ax.legend(loc="lower left", fontsize=8)
    ax.set_title("KEYNOTE-522 FDA Fig 47 OS Digitization Overlay Check")
    fig.tight_layout()
    fig.savefig(OUT_DIR / "verify_overlay_KEYNOTE522_OS.png")
    plt.close(fig)

    for tm in (12, 24, 36, 60, 72):
        print(f"  OS {tm}m: Pembro={df_pembro.loc[df_pembro.time==tm,'survival'].values[0]:.4f}, Pbo={df_pbo.loc[df_pbo.time==tm,'survival'].values[0]:.4f}")
    return {"y_100": y_100, "y_0": y_0, "x_0": x_0, "x_84": x_84}


if __name__ == "__main__":
    m1 = digitize_impassion031()
    m2 = digitize_keynote522()
    m3 = digitize_impassion031_os()
    m4 = digitize_keynote522_os()
    with open(OUT_DIR / "digitization_calibration.json", "w") as f:
        json.dump({"IMpassion031_EFS": m1, "KEYNOTE522_EFS": m2, "IMpassion031_OS": m3, "KEYNOTE522_OS": m4}, f, indent=2)
    print("Digitization complete (EFS + OS).")
