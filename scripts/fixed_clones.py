#!/usr/bin/env python3
"""Fixed clones, Figure 5e–f. Read a separate Fiji ROI table for each image."""
import argparse
import glob
import json
import os
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import MultipleLocator
import seaborn as sns

RANDOM_SEED = 123

# Shrink both bounding-box edges by 3% of width plus 0.5 coordinate units.
INNER_FRAC = 0.03
PAD_PX = 0.5
VIOLIN_BW_ADJUST = 1.1
BAND_ALPHA = 0.2
VIOLIN_LINEWIDTH = 0

# ===== Aesthetics (global) =====
sns.set_theme(context="talk", style="whitegrid")

mpl.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
    "font.size": 14,
    "axes.titlesize": 18,
    "axes.labelsize": 16,
    "xtick.labelsize": 12,
    "ytick.labelsize": 12,
    "legend.fontsize": 14,
    "axes.linewidth": 1.3,
    "figure.dpi": 140,
    "pdf.fonttype": 42,  # editable text in Illustrator
    "ps.fonttype": 42,
})

# ===== Colors =====
GROUP_PALETTE = {
    "Control":   "#c2bfd7",   # pastel purple
    "ATF4 RNAi": "#94cac1",   # pastel blue/teal
    "ATF4 OE":   "#eb8f83",   # pastel red
}

BIN_PALETTE = {               # for rear/mid/front backgrounds & bars
    "rear":  "#5fb096",
    "mid":   "#f3b18c",
    "front": "#97bbfd",
}

# general export helper (saves PNG + PDF)


def _savefig(path_no_ext):
    plt.savefig(path_no_ext + ".png", dpi=300, bbox_inches="tight")
    plt.savefig(path_no_ext + ".pdf", bbox_inches="tight")

# ===== Helpers =====
REQUIRED_MIN_COLS = {"X","Y","Area"}
GROUP_ORDER = ["Control", "ATF4 RNAi", "ATF4 OE"]
PAIRWISE = [("Control","ATF4 RNAi"),
            ("Control","ATF4 OE"),
            ("ATF4 RNAi","ATF4 OE")]


def infer_group(path):
    raw = os.path.basename(os.path.dirname(path)).strip()
    key = raw.lower().replace("-", " ").replace("_", " ")
    if key in ("control", "ctrl", "wt", "wildtype"):
        return "Control"
    if "atf4" in key and any(k in key for k in ("rnai","kd","knockdown","sh","sirna")):
        return "ATF4 RNAi"
    if "atf4" in key and any(k in key for k in ("oe","overexpression","over expressed","overexpressed")):
        return "ATF4 OE"
    if key in ("exp 2","exp2","experimental2","mut2","mt2"):
        return "ATF4 RNAi"
    if key in ("exp 1","exp1","experimental1","mut1","mt1"):
        return "ATF4 OE"
    return raw


def read_one_csv(path):
    df = pd.read_csv(path)
    df = df.loc[:, ~df.columns.str.contains(r"^Unnamed")]
    df.columns = df.columns.str.strip()
    missing = REQUIRED_MIN_COLS - set(df.columns)
    if missing:
        raise ValueError(f"Missing columns {missing} in {path} (need at least {sorted(REQUIRED_MIN_COLS)})")
    return df


def ap_from_reference(points_xy, bounds):
    x_min, x_max = bounds
    return (points_xy[:, 0] - x_min) / (x_max - x_min + 1e-9)


def bin_thirds(ap):
    return pd.cut(ap, [-1.001, -0.33, 0.33, 1.001], labels=["rear","mid","front"])


def fisher_rear_pair(df_cells, g1, g2):
    sub = df_cells[df_cells["group"].isin([g1,g2])].copy()
    sub["rear_flag"] = bin_thirds(sub["ap_index"]) == "rear"
    tab = pd.crosstab(sub["group"], sub["rear_flag"]).reindex(
        index=[g1,g2], columns=[True, False], fill_value=0
    ).astype(int)
    # Use observed counts for Fisher's test and the half-count correction for the odds ratio.
    (a, b), (c, d) = tab.to_numpy().tolist()
    orat = ((a + 0.5) * (d + 0.5)) / ((b + 0.5) * (c + 0.5))
    _, p = stats.fisher_exact(tab.to_numpy(), alternative="two-sided")
    return orat, float(p), a, b, c, d


def _detect_lines_mask(df):
    mask = pd.Series(False, index=df.index)
    if "Length" in df.columns:
        with np.errstate(invalid="ignore"):
            mask = mask | (pd.to_numeric(df["Length"], errors="coerce") > 0)
    elif "Type" in df.columns:
        type_str = df["Type"].astype(str).str.lower()
        mask = mask | type_str.str.contains("line")
    if "Angle" in df.columns and "Length" not in df.columns:
        angle = pd.to_numeric(df["Angle"], errors="coerce").fillna(0)
        area0 = pd.to_numeric(df["Area"], errors="coerce").fillna(0) == 0
        mask = mask | (area0 & (angle.abs() > 1e-6))
    return mask


def _best_bbox_from_polygonish(df_nonlines):
    have_box = {"BX","Width"}.issubset(df_nonlines.columns)
    if have_box:
        idx = df_nonlines["Area"].astype(float).idxmax()
        bx = float(df_nonlines.loc[idx, "BX"])
        w  = float(df_nonlines.loc[idx, "Width"])
        return (bx, bx + w)
    xs = pd.to_numeric(df_nonlines["X"], errors="coerce")
    x_min = float(xs.min()) - 0.5
    x_max = float(xs.max()) + 0.5
    return (x_min, x_max)


def _bbox_inner_range(bx, width, inner_frac=0.03, pad_px=0.5):
    inner_frac = max(0.0, min(inner_frac, 0.45))
    x_min = bx + width * inner_frac + pad_px
    x_max = (bx + width) - width * inner_frac - pad_px
    if x_max <= x_min:
        x_min, x_max = bx + pad_px, bx + width - pad_px
    return (float(x_min), float(x_max))

# Wilson CI for binomial proportion


def wilson_ci(k, n, alpha=0.05):
    if n == 0:
        return (0.0, 0.0)
    z = stats.norm.ppf(1 - alpha/2)
    phat = k / n
    denom = 1 + z**2 / n
    center = (phat + z**2/(2*n)) / denom
    half = (z*np.sqrt((phat*(1-phat)/n) + (z**2/(4*n**2)))) / denom
    return (max(0.0, center - half), min(1.0, center + half))

# Mean ± 95% CI using t-based SEM (visual overlay)


def mean_ci(arr, alpha=0.05):
    x = np.asarray(arr)
    x = x[~np.isnan(x)]
    n = len(x)
    if n == 0:
        return (np.nan, np.nan, np.nan)
    m = np.mean(x)
    s = stats.sem(x) if n > 1 else 0.0
    tval = stats.t.ppf(1 - alpha/2, df=max(n-1, 1))
    lo, hi = m - tval*s, m + tval*s
    return (m, lo, hi)
# ===== IO & core computations =====


def load_all(data_dir, output_dir):
    pattern = os.path.join(data_dir, "**", "*.csv")
    files = sorted(glob.glob(pattern, recursive=True))
    if not files:
        raise FileNotFoundError(f"No CSV files found under {data_dir}/ (searched recursively)")
    rows = []
    target = Path(output_dir).resolve()
    for f in files:
        if target in Path(f).resolve().parents or "__MACOSX" in Path(f).parts:
            continue
        group = infer_group(f)
        if group not in GROUP_ORDER:
            raise ValueError(f"Unrecognized condition folder for {f}")

        # Make image_id unique across replicates (include rep + group folder, if present)
        rel = os.path.relpath(f, data_dir).split(os.sep)
        fname = os.path.splitext(os.path.basename(f))[0]
        if len(rel) >= 3:
            image_id = f"{rel[-3]}/{rel[-2]}/{fname}"
        elif len(rel) >= 2:
            image_id = f"{rel[-2]}/{fname}"
        else:
            image_id = fname

        df = read_one_csv(f)

        # Ignore line ROIs
        is_line = _detect_lines_mask(df)
        is_nonline = ~is_line
        if is_nonline.sum() == 0:
            warnings.warn(f"[{image_id}] All ROIs look like lines; skipping.")
            continue

        df_nl = df.loc[is_nonline].copy()
        areas = pd.to_numeric(df_nl["Area"], errors="coerce").fillna(0)

        if areas.max() <= 0:
            warnings.warn(f"[{image_id}] Missing polygon. Using the bounding-box fallback.")
            cells_df = df_nl.loc[:, ["X", "Y"]].copy()
            ref_for_ap = _best_bbox_from_polygonish(df_nl)
        else:
            # Identify cluster polygon
            i_cluster = areas.idxmax()
            # Cells = all non-lines except the cluster row
            cells_mask = df_nl.index != i_cluster
            if cells_mask.sum() == 0:
                warnings.warn(f"[{image_id}] No cell objects (non-line ROIs excluding cluster).")
                continue
            cells_df = df_nl.loc[cells_mask, ["X","Y","Area"]].copy()
            if {"BX", "Width"}.issubset(df.columns):
                bx = float(df.loc[i_cluster, "BX"])
                width = float(df.loc[i_cluster, "Width"])
                ref_for_ap = _bbox_inner_range(bx, width, INNER_FRAC, PAD_PX)
            else:
                warnings.warn(f"[{image_id}] Missing BX or Width. Using the X-coordinate fallback.")
                ref_for_ap = _best_bbox_from_polygonish(df_nl)
        # Compute metrics
        pts_xy = cells_df[["X","Y"]].to_numpy(dtype=float)
        ap01   = ap_from_reference(pts_xy, ref_for_ap)  # [0,1]
        ap     = np.clip(ap01 * 2.0 - 1.0, -1.0, 1.0)                 # [-1,+1]
        cells_df["image_id"] = image_id
        cells_df["group"]    = group
        cells_df["ap_index"] = ap
        rows.append(cells_df)

    if not rows:
        raise RuntimeError("No analyzable cell objects found.")
    return pd.concat(rows, ignore_index=True)

# ===== PLOTS =====


def plot_banded_violin(df_cells, order, outdir):
    fig, ax = plt.subplots(figsize=(7.2, 4.6))

    # background thirds
    ax.axhspan(-1.0,  -0.33, color=BIN_PALETTE["rear"],  alpha=BAND_ALPHA, zorder=0)
    ax.axhspan(-0.33,  0.33, color=BIN_PALETTE["mid"],   alpha=BAND_ALPHA, zorder=0)
    ax.axhspan( 0.33,  1.0,  color=BIN_PALETTE["front"], alpha=BAND_ALPHA, zorder=0)

    pal = [GROUP_PALETTE[g] for g in order]
    sns.violinplot(
        data=df_cells, x="group", y="ap_index",
        order=order, hue="group", hue_order=order, palette=pal, legend=False, dodge=False,
        inner=None, cut=0, bw_adjust=VIOLIN_BW_ADJUST,
        linewidth=VIOLIN_LINEWIDTH, ax=ax, zorder=2
    )

    # points
    sns.stripplot(
        data=df_cells, x="group", y="ap_index",
        order=order, dodge=False,
        jitter=0.09, size=2.5, alpha=0.95,
        color="gray", edgecolor="black", linewidth=0.35,
        ax=ax, zorder=5
    )

    # mean ± 95% CI
    for i, g in enumerate(order):
        vals = df_cells.loc[df_cells.group == g, "ap_index"].to_numpy()
        if len(vals) == 0:
            continue
        m, lo, hi = mean_ci(vals, alpha=0.05)
        ax.errorbar(i, m, yerr=[[m-lo],[hi-m]],
                    fmt="o", ms=5.5, mfc="black", mec="black",
                    ecolor="black", elinewidth=2.2, capsize=5, zorder=6)

    # guides & limits
    ax.axhline(-0.33, ls="--", lw=0.9, color="#7f8c8d", zorder=1)
    ax.axhline( 0.33, ls="--", lw=0.9, color="#7f8c8d", zorder=1)
    ax.set_ylim(-1.05, 1.05)

    ax.set_yticks([-0.66, 0.0, 0.66])
    ax.set_yticklabels(["back", "middle", "front"])
    ax.set_xticks(range(len(order)))
    ax.set_xticklabels(order, rotation=0)

    ax.tick_params(axis="x", which="major", length=6, width=1.8,
                   direction="out", bottom=True, top=False, colors="black")
    ax.tick_params(axis="y", which="major", length=6, width=1.8,
                   direction="out", left=True, right=False, colors="black")

    ax.grid(False)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    for sp in ["left", "bottom"]:
        ax.spines[sp].set_color("black")
        ax.spines[sp].set_linewidth(1.4)

    ax.set_xlabel("")
    ax.set_ylabel("")

    fig.subplots_adjust(left=0.20, bottom=0.18)
    _savefig(os.path.join(outdir, "ap_violin_banded"))
    plt.close(fig)


def plot_grouped_bars(df_cells, order, outdir):
    clone = df_cells.copy()
    clone["bin3"] = bin_thirds(clone["ap_index"])
    counts = (pd.crosstab(clone["group"], clone["bin3"])
              .reindex(index=order)
              .reindex(columns=["rear", "mid", "front"], fill_value=0))
    n_per_group = counts.sum(axis=1)

    bin_order = ["front", "mid", "rear"]
    bin_labels = {"front": "front", "mid": "middle", "rear": "back"}
    bin_colors = [BIN_PALETTE[b] for b in bin_order]

    tidy = []
    for g in order:
        n = int(n_per_group.loc[g]) if g in n_per_group.index else 0
        for b in bin_order:
            k = int(counts.loc[g, b]) if g in counts.index else 0
            p  = (k / n) if n > 0 else 0.0
            lo, hi = wilson_ci(k, n)
            tidy.append({"group": g, "bin": b, "prop": p,
                         "prop_pct": 100*p,
                         "err_low_pct": 100*(p - lo),
                         "err_high_pct": 100*(hi - p)})
    tidy = pd.DataFrame(tidy)
    tidy.to_csv(os.path.join(outdir, "zone_proportions.csv"), index=False)

    x = np.arange(len(order))
    width = 0.22
    gap = 0.05
    offsets = np.array([-width - gap, 0.0, width + gap])

    plt.figure(figsize=(7.8, 4.6))
    ax = plt.gca()
    for j, b in enumerate(bin_order):
        sub = tidy[tidy["bin"] == b].set_index("group").reindex(order).reset_index()
        ax.bar(x + offsets[j], sub["prop_pct"].values, width=width,
               color=bin_colors[j], edgecolor="none", label=bin_labels[b], zorder=2)
        ax.errorbar(x + offsets[j], sub["prop_pct"].values,
                    yerr=[sub["err_low_pct"].values, sub["err_high_pct"].values],
                    fmt="none", ecolor="black", elinewidth=1.1, capsize=3, zorder=3)

    ax.set_xticks(x, order, rotation=0)
    ax.set_xlim(x[0] - 0.45, x[-1] + 0.45)
    ax.set_ylim(0, 100)
    ax.set_yticks([0, 20, 40, 60, 80, 100])
    ax.set_ylabel("% cells in cluster position")
    ax.set_xlabel("")
    ax.legend(title=None, frameon=False, loc="upper left", bbox_to_anchor=(1.02, 1))

    ax.grid(False)
    for sp in ["top", "right"]:
        ax.spines[sp].set_visible(False)
    for sp in ["left", "bottom"]:
        ax.spines[sp].set_visible(True)
        ax.spines[sp].set_color("black")
        ax.spines[sp].set_linewidth(1.3)

    ax.yaxis.set_major_locator(MultipleLocator(20))
    ax.yaxis.set_minor_locator(MultipleLocator(10))
    ax.tick_params(axis="y", which="major", length=8, width=1.4, direction="out", left=True, right=False)
    ax.tick_params(axis="y", which="minor", length=4, width=1.0, direction="out", left=True, right=False)
    ax.tick_params(axis="x", which="major", length=8, width=1.4, direction="out", bottom=True, top=False)

    plt.tight_layout()
    _savefig(os.path.join(outdir, "ap_bins_grouped"))
    plt.close()

# ===== Stats =====


def run_stats(df_cells, outdir):
    os.makedirs(outdir, exist_ok=True)
    stats_out = {"per_group": {}, "pairwise": {}}

    # per-group KS vs Uniform over [-1, +1]
    for g in sorted(df_cells["group"].unique(), key=lambda x: GROUP_ORDER.index(x) if x in GROUP_ORDER else 999):
        x = df_cells.loc[df_cells.group==g, "ap_index"].to_numpy()
        if len(x) >= 3:
            ks = stats.kstest(x, 'uniform', args=(-1, 2))
            stats_out["per_group"][g] = {"N": int(len(x)), "KS_stat": float(ks.statistic), "KS_p": float(ks.pvalue)}
        else:
            stats_out["per_group"][g] = {"N": int(len(x)), "KS_stat": None, "KS_p": None}

    # pairwise MWU on continuous AP + Fisher(rear)
    for g1, g2 in PAIRWISE:
        a = df_cells.loc[df_cells.group==g1, "ap_index"].to_numpy()
        b = df_cells.loc[df_cells.group==g2, "ap_index"].to_numpy()
        if len(a) == 0 or len(b) == 0:
            stats_out["pairwise"][f"{g1}_vs_{g2}"] = {
                "MWU_stat": None, "MWU_p": None,
                "Fisher_OR": None, "Fisher_p": None, "N_g1": int(len(a)), "N_g2": int(len(b))
            }
            continue
        mwu = stats.mannwhitneyu(a, b, alternative='two-sided')
        orat, p_f, a_rear, a_not, b_rear, b_not = fisher_rear_pair(df_cells, g1, g2)
        stats_out["pairwise"][f"{g1}_vs_{g2}"] = {
            "N_g1": int(len(a)), "N_g2": int(len(b)),
            "MWU_stat": float(mwu.statistic), "MWU_p": float(mwu.pvalue),
            "Fisher_OR": float(orat), "Fisher_p": float(p_f),
            "Rear_counts": {g1: {"rear": a_rear, "nonrear": a_not}, g2: {"rear": b_rear, "nonrear": b_not}}
        }

    # write outputs
    with open(os.path.join(outdir, "stats.json"), "w") as f:
        json.dump(stats_out, f, indent=2)
    df_cells.to_csv(os.path.join(outdir, "clone_points.csv"), index=False)
    print(f"Figure 5 results written to {outdir}")

# ===== Main =====


def make_basic_plots(df_cells, outdir):
    os.makedirs(outdir, exist_ok=True)
    order = [g for g in GROUP_ORDER if g in df_cells["group"].unique()]
    plot_grouped_bars(df_cells, order, outdir)
    # Advance the generator by one draw per cell to preserve the published jitter.
    np.random.seed(RANDOM_SEED)
    for group in order:
        n = int((df_cells["group"] == group).sum())
        if n > 1:
            np.random.uniform(-0.08, 0.08, n)
    plot_banded_violin(df_cells, order, outdir)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data-dir", default="data/fixed", help="Root of Fiji ROI files")
    parser.add_argument("--out", default="results/fixed")
    args = parser.parse_args()
    if os.path.realpath(args.out) == os.path.realpath(args.data_dir):
        parser.error("Use a separate output directory.")
    df_cells = load_all(args.data_dir, args.out)
    run_stats(df_cells, args.out)
    make_basic_plots(df_cells, args.out)


if __name__ == "__main__":
    main()
