#!/usr/bin/env python3
"""Analyze TrackMate spot CSVs for Figure 6 and Supplementary Figure 3.

The unit of inference is the movie. For the supplementary matrices each
consecutive frame pair contributes once, including stays in the same zone.
"""
from __future__ import annotations

import argparse
import json
import os
import platform
import sys
from dataclasses import dataclass, field
from datetime import datetime, timezone
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import seaborn as sns


def save_figure(fig, png_path):
    """Save each figure as both 300-dpi PNG and PDF."""
    fig.savefig(png_path, dpi=300, bbox_inches="tight")

    pdf_path = os.path.splitext(png_path)[0] + ".pdf"
    fig.savefig(pdf_path, dpi=300, bbox_inches="tight")

    return png_path

# =============================================================================
# Configuration
# =============================================================================

# Coordinates are treated as microns unless
# the export's units row says otherwise or calibration.csv is supplied.
ASSUME_UNITS = "micron"           # "micron" | "pixel"

FRAME_INTERVAL_MIN = 3.0          # minutes between frames

# paper-consistent normalised AP index and zone cuts.
ZONE_CUT = 1.0 / 3.0              # back <= -CUT ; front > +CUT
ZONE_NAMES = ("Back", "Middle", "Front")

# a cluster must translate at least this far (um) for front/back to be
# assigned from its own trajectory. Below this, orientation must come from
# orientation.csv or the movie is excluded from position analysis.
MIN_NET_DISPLACEMENT_UM = 5.0

# a zone change must persist this many frames to count as a real
# transition (suppresses boundary flicker).
MIN_DWELL_FRAMES = 2

# quality gates
MIN_TRACK_FRAMES = 5              # clone tracks shorter than this are dropped
MAX_CLUSTER_CLONE_RADIUS_RATIO = 1.3   # clone radius must be < cluster/this

CONDITION_ORDER = ["mCherry", "ATF4_RNAi", "ATF4_OE"]

# explicit, strict condition mapping. Keys are matched against the
# file BASENAME first, then the parent directory name -- never the whole path.
CONDITION_PATTERNS: Dict[str, str] = {
    "mcherry": "mCherry",
    "mcherry_rnai": "mCherry",
    "control": "mCherry",
    "ctrl": "mCherry",
    "atf4_rnai": "ATF4_RNAi",
    "atf4rnai": "ATF4_RNAi",
    "crc_rnai": "ATF4_RNAi",
    "atf4_oe": "ATF4_OE",
    "atf4oe": "ATF4_OE",
    "uas_atf4": "ATF4_OE",
}

REQUIRED_COLUMNS = ("TRACK_ID", "FRAME", "POSITION_X", "POSITION_Y", "RADIUS")

PALETTE = {"mCherry": "#4C72B0", "ATF4_RNAi": "#DD8452", "ATF4_OE": "#55A868"}


@dataclass
class MovieRecord:
    """Everything derived from one movie, with its provenance."""
    path: str
    condition: str
    units: str
    pixel_size_um: float
    axis: str
    sign: int
    axis_source: str
    net_displacement_um: float
    cluster_track_id: object
    clone_track_ids: List[object]
    n_frames_cluster: int
    time_source: str = "FRAME"
    frame_interval_min: float = float("nan")
    warnings: List[str] = field(default_factory=list)
    position_reliable: bool = True


# =============================================================================
# I/O and parsing
# =============================================================================


def read_trackmate_csv(path: str) -> Tuple[pd.DataFrame, str]:
    """Read numeric spot rows and recover spatial units from TrackMate headers."""
    raw = pd.read_csv(path, dtype=str, keep_default_na=False)
    if "TRACK_ID" not in raw.columns:
        raise ValueError(f"{path}: no TRACK_ID column; is this a spot-statistics export?")

    units = "unknown"
    # Descriptive rows are those whose TRACK_ID cell is not parseable as a number.
    is_data = pd.to_numeric(raw["TRACK_ID"], errors="coerce").notna()
    header_block = raw.loc[~is_data]
    if len(header_block):
        # the units row is the one containing a parenthesised unit
        for _, row in header_block.iterrows():
            joined = " ".join(str(v) for v in row.values).lower()
            if "micron" in joined or "µm" in joined or "um)" in joined:
                units = "micron"
                break
            if "pixel" in joined:
                units = "pixel"
                break
    df = raw.loc[is_data].copy()

    for col in df.columns:
        coerced = pd.to_numeric(df[col], errors="coerce")
        # keep as numeric only if essentially all values converted
        if coerced.notna().mean() > 0.99:
            df[col] = coerced

    missing = [c for c in REQUIRED_COLUMNS if c not in df.columns]
    if missing:
        raise ValueError(f"{path}: missing required column(s) {missing}")

    df = df.dropna(subset=list(REQUIRED_COLUMNS))
    if df.empty:
        raise ValueError(f"{path}: no usable spot rows after parsing")

    # duplicate (TRACK_ID, FRAME) rows would create a cartesian
    # product in the cluster/clone merge. Collapse them.
    dup = df.duplicated(subset=["TRACK_ID", "FRAME"]).sum()
    if dup:
        df = df.groupby(["TRACK_ID", "FRAME"], as_index=False).mean(numeric_only=True)

    return df.reset_index(drop=True), units


def discover_csv_files(data_dir: str, output_dir: str) -> List[str]:
    """Skip hidden folders, auxiliary files and output directories."""
    sidecars = {"conditions.csv", "orientation.csv", "calibration.csv"}
    found: List[str] = []
    for root, dirs, files in os.walk(data_dir):
        dirs[:] = [
            d for d in dirs if not d.startswith((".", "track_analysis_output"))
            and d != "__MACOSX" and os.path.realpath(os.path.join(root, d)) != output_dir
        ]
        for fn in files:
            if not fn.lower().endswith(".csv") or fn.startswith("."):
                continue
            if fn in sidecars:
                continue
            found.append(os.path.join(root, fn))
    return sorted(set(found))


def load_sidecar(data_dir: str, name: str) -> Optional[pd.DataFrame]:
    p = os.path.join(data_dir, name)
    return pd.read_csv(p) if os.path.exists(p) else None


def infer_condition(filepath: str, table: Optional[pd.DataFrame]) -> Tuple[str, List[str]]:
    """Match sidecar rules first, then the basename and parent folder."""
    warns: List[str] = []
    if table is not None:
        base = os.path.basename(filepath)
        for _, row in table.iterrows():
            if str(row["file_pattern"]) in base:
                label = str(row["condition"])
                if label not in CONDITION_ORDER:
                    raise ValueError(f"Unsupported condition in conditions.csv: {label}")
                return label, warns

    def match(text: str) -> Optional[str]:
        t = text.lower().replace(" ", "_").replace("-", "_")
        hits = {lab for key, lab in CONDITION_PATTERNS.items() if key in t}
        if len(hits) == 1:
            return hits.pop()
        if len(hits) > 1:
            warns.append(f"ambiguous condition keywords in {text!r}: {sorted(hits)}")
        return None

    base_hit = match(os.path.basename(filepath))
    if base_hit:
        return base_hit, warns
    parent_hit = match(os.path.basename(os.path.dirname(filepath)))
    if parent_hit:
        return parent_hit, warns

    warns.append(f"UNMATCHED condition for {filepath!r} -- excluded from analysis")
    return "unknown", warns


# =============================================================================
# Geometry
# =============================================================================


def identify_cluster_and_clones(df: pd.DataFrame) -> Tuple[object, List[object], List[str]]:
    """Assign the largest median radius among eligible tracks to the cluster."""
    warns: List[str] = []
    stats = df.groupby("TRACK_ID").agg(
        radius=("RADIUS", "median"), n=("FRAME", "size")
    )
    long_enough = stats[stats["n"] >= MIN_TRACK_FRAMES]
    dropped = sorted(set(stats.index) - set(long_enough.index))
    if dropped:
        warns.append(f"dropped short tracks (<{MIN_TRACK_FRAMES} frames): {dropped}")
    if len(long_enough) < 2:
        raise ValueError("need at least one cluster and one clone track")

    cluster_id = long_enough["radius"].idxmax()
    cluster_r = long_enough.loc[cluster_id, "radius"]
    clone_ids = [t for t in long_enough.index if t != cluster_id]

    clone_r = long_enough.loc[clone_ids, "radius"]
    too_big = clone_r[clone_r > cluster_r / MAX_CLUSTER_CLONE_RADIUS_RATIO]
    if len(too_big):
        warns.append(
            f"track(s) {list(too_big.index)} have radius within "
            f"{MAX_CLUSTER_CLONE_RADIUS_RATIO}x of the putative cluster "
            f"({cluster_r:.2f}) -- cluster/clone assignment may be wrong"
        )
    if long_enough.loc[cluster_id, "n"] < long_enough["n"].max():
        warns.append("the largest-radius track is not the longest track -- "
                     "cluster track may be split by the tracker")
    return cluster_id, clone_ids, warns


def determine_migration_axis(
    cluster_df: pd.DataFrame,
    override: Optional[Tuple[str, int]] = None,
) -> Tuple[str, int, str, float, List[str]]:
    """Select the image coordinate nearest the first principal axis and orient it by net movement."""
    warns: List[str] = []
    xy = cluster_df[["POSITION_X", "POSITION_Y"]].to_numpy(float)
    net = xy[-1] - xy[0]
    net_mag = float(np.hypot(*net))

    if override is not None:
        axis, sign = override
        return axis, int(sign), "orientation.csv", net_mag, warns

    centred = xy - xy.mean(axis=0)
    # principal axis (total least squares) over the full trajectory
    _, _, vt = np.linalg.svd(centred, full_matrices=False)
    principal = vt[0]
    axis = "POSITION_X" if abs(principal[0]) >= abs(principal[1]) else "POSITION_Y"
    proj = float(np.dot(net, principal))
    sign_along_principal = 1 if proj >= 0 else -1
    comp = principal[0] if axis == "POSITION_X" else principal[1]
    sign = int(np.sign(comp) * sign_along_principal) or 1

    if net_mag < MIN_NET_DISPLACEMENT_UM:
        warns.append(
            f"net cluster displacement {net_mag:.2f} um < "
            f"{MIN_NET_DISPLACEMENT_UM} um -- front/back orientation NOT "
            f"determinable from the trajectory; supply orientation.csv"
        )
        return axis, sign, "UNRELIABLE", net_mag, warns
    return axis, sign, "trajectory_fit", net_mag, warns


def normalised_ap_position(
    clone_axis_pos: np.ndarray,
    cluster_axis_pos: np.ndarray,
    cluster_radius: np.ndarray,
    sign: int,
) -> np.ndarray:
    """Measure signed offset in units of the frame-specific cluster radius."""
    signed_offset = sign * (clone_axis_pos - cluster_axis_pos)
    with np.errstate(invalid="ignore", divide="ignore"):
        return signed_offset / cluster_radius


def classify_zone(ap_index: np.ndarray) -> np.ndarray:
    """0 = back, 1 = middle, 2 = front, using the paper's +/-1/3 cuts."""
    zones = np.full(ap_index.shape, 1, dtype=float)
    zones[ap_index <= -ZONE_CUT] = 0
    zones[ap_index > ZONE_CUT] = 2
    zones[~np.isfinite(ap_index)] = np.nan
    return zones


# =============================================================================
# Kinematics
# =============================================================================


def frame_gaps(frames: np.ndarray) -> np.ndarray:
    """Boolean mask, length n-1: True where consecutive rows are adjacent frames."""
    return np.diff(frames) == 1


def build_time_base(frames: np.ndarray,
                    pos_t_s: Optional[np.ndarray],
                    ) -> Tuple[np.ndarray, str, float, List[str]]:
    """Use elapsed POSITION_T seconds when valid, otherwise the nominal interval."""
    warns: List[str] = []
    if pos_t_s is not None and np.isfinite(pos_t_s).all() and len(pos_t_s) > 1:
        t_min = pos_t_s / 60.0
        dt = np.diff(t_min)
        df_ = np.diff(frames)
        per_frame = dt[df_ > 0] / df_[df_ > 0]
        if (dt <= 0).any():
            warns.append("POSITION_T is not strictly increasing -- "
                         "falling back to FRAME * FRAME_INTERVAL_MIN")
        elif len(per_frame) == 0:
            warns.append("POSITION_T present but frame numbering is degenerate "
                         "-- falling back to FRAME * FRAME_INTERVAL_MIN")
        else:
            med = float(np.median(per_frame))
            spread = float(np.max(np.abs(per_frame - med)))
            if med <= 0:
                warns.append("POSITION_T implies a non-positive frame interval "
                             "-- falling back to FRAME * FRAME_INTERVAL_MIN")
            else:
                if spread > 0.25 * med:
                    warns.append(
                        f"POSITION_T frame interval varies by {spread:.2f} min "
                        f"around a median of {med:.2f} min (irregular "
                        f"acquisition or drift) -- timestamps used as given")
                if abs(med - FRAME_INTERVAL_MIN) > 0.25 * FRAME_INTERVAL_MIN:
                    warns.append(
                        f"POSITION_T implies {med:.2f} min/frame but "
                        f"FRAME_INTERVAL_MIN is {FRAME_INTERVAL_MIN:.2f} -- "
                        f"using the measured value")
                return t_min - t_min[0], "POSITION_T", med, warns
    elif pos_t_s is not None:
        warns.append("POSITION_T present but non-finite -- "
                     "falling back to FRAME * FRAME_INTERVAL_MIN")
    return ((frames - frames[0]) * FRAME_INTERVAL_MIN, "FRAME",
            FRAME_INTERVAL_MIN, warns)


def speeds_2d(xy: np.ndarray, time_min: np.ndarray, adjacent: np.ndarray) -> np.ndarray:
    """Two-dimensional speed in micrometers per minute, with gaps masked."""
    d = np.linalg.norm(np.diff(xy, axis=0), axis=1)
    dt = np.diff(time_min)
    out = np.full(len(d), np.nan)
    ok = adjacent & (dt > 0)
    out[ok] = d[ok] / dt[ok]
    return out


def count_transitions(zones: np.ndarray, frames: np.ndarray) -> Tuple[int, int]:
    """Count changes between runs of at least two observations.

    Runs are defined by zone. Their boundary frames may be up to two
    frames apart. Only adjacent finite observations enter exposure time.
    """
    valid = np.isfinite(zones)
    z = zones[valid].astype(int)
    f = frames[valid]
    if len(z) < 2:
        return 0, 0

    # collapse to runs, then drop runs shorter than MIN_DWELL_FRAMES
    runs: List[Tuple[int, int, int]] = []   # (zone, start_idx, length)
    cur, start = z[0], 0
    for i in range(1, len(z)):
        if z[i] != cur:
            runs.append((cur, start, i - start))
            cur, start = z[i], i
    runs.append((cur, start, len(z) - start))
    stable = [r for r in runs if r[2] >= MIN_DWELL_FRAMES]

    n_trans = 0
    for a, b in zip(stable[:-1], stable[1:]):
        if a[0] == b[0]:
            continue
        # Preserve the two-frame tolerance between retained runs.
        if f[b[1]] - f[a[1] + a[2] - 1] <= MIN_DWELL_FRAMES:
            n_trans += 1
    n_scoreable = int(np.sum(np.diff(f) == 1))
    return n_trans, n_scoreable


def aggregate(files: Sequence[str], data_dir: str) -> Tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame, List[MovieRecord]]:
    """Return clone, movie and frame statistics plus movie-level QC."""
    cond_table = load_sidecar(data_dir, "conditions.csv")
    orient_table = load_sidecar(data_dir, "orientation.csv")
    calib_table = load_sidecar(data_dir, "calibration.csv")

    clone_rows: List[dict] = []
    frame_rows: List[pd.DataFrame] = []
    records: List[MovieRecord] = []

    for path in files:
        base = os.path.basename(path)
        condition, warns = infer_condition(path, cond_table)
        if condition == "unknown":
            records.append(MovieRecord(path, condition, "n/a", np.nan, "n/a", 0,
                                       "n/a", np.nan, None, [], 0, warnings=warns, position_reliable=False))
            continue
        try:
            df, units = read_trackmate_csv(path)
        except Exception as exc:
            records.append(MovieRecord(path, condition, "n/a", np.nan, "n/a", 0,
                                       "n/a", np.nan, None, [], 0,
                                       warnings=warns + [f"READ FAILED: {exc}"], position_reliable=False))
            continue

        # ---- calibration -------------------------------------------
        pixel_size = 1.0
        effective_units = units if units != "unknown" else ASSUME_UNITS
        if calib_table is not None:
            hit = calib_table[calib_table["file"].apply(lambda p: str(p) in base)]
            if len(hit):
                pixel_size = float(hit.iloc[0]["pixel_size_um"])
                effective_units = "pixel"
        if effective_units == "pixel" and pixel_size == 1.0:
            warns.append("export is in PIXELS but no pixel_size_um given in "
                         "calibration.csv -- distances left in pixels")
        elif effective_units == "micron":
            pixel_size = 1.0
        if units == "unknown":
            warns.append(f"Spatial units absent from header. Applied units: {effective_units}.")

        has_T = "POSITION_T" in df.columns and df["POSITION_T"].notna().any()

        try:
            cluster_id, clone_ids, cwarns = identify_cluster_and_clones(df)
        except Exception as exc:
            records.append(MovieRecord(path, condition, effective_units, pixel_size,
                                       "n/a", 0, "n/a", np.nan, None, [], 0,
                                       warnings=warns + [f"TRACK ID FAILED: {exc}"], position_reliable=False))
            continue
        warns += cwarns

        cluster_df = df[df["TRACK_ID"] == cluster_id].sort_values("FRAME").reset_index(drop=True)
        for c in ("POSITION_X", "POSITION_Y", "RADIUS"):
            cluster_df[c] = cluster_df[c] * pixel_size

        override = None
        if orient_table is not None:
            hit = orient_table[orient_table["file"].apply(lambda p: str(p) in base)]
            if len(hit):
                override = (str(hit.iloc[0]["axis"]), int(hit.iloc[0]["sign"]))
        axis, sign, axis_source, net_um, awarns = determine_migration_axis(cluster_df, override)
        warns += awarns
        reliable = axis_source != "UNRELIABLE"

        rec = MovieRecord(path, condition, effective_units, pixel_size, axis, sign,
                          axis_source, net_um, cluster_id, clone_ids,
                          len(cluster_df), "FRAME", float("nan"), warns, reliable)
        records.append(rec)
        movie_time_source = None

        for clone_id in clone_ids:
            clone_df = df[df["TRACK_ID"] == clone_id].sort_values("FRAME").reset_index(drop=True)
            for c in ("POSITION_X", "POSITION_Y", "RADIUS"):
                clone_df[c] = clone_df[c] * pixel_size

            # Match tracks before determining the time base.
            keep = ["FRAME", "POSITION_X", "POSITION_Y", "RADIUS"]
            if has_T:
                keep.append("POSITION_T")
            merged = pd.merge(
                cluster_df[keep], clone_df[keep],
                on="FRAME", suffixes=("_cluster", "_clone"), how="inner",
            ).sort_values("FRAME").reset_index(drop=True)
            if len(merged) < MIN_TRACK_FRAMES:
                continue

            frames = merged["FRAME"].to_numpy(float)
            time_min, time_source, interval_min, twarns = build_time_base(
                frames, merged["POSITION_T_cluster"].to_numpy(float) if has_T else None)
            if movie_time_source is None:
                movie_time_source = time_source
                rec.time_source = time_source
                rec.frame_interval_min = interval_min
                for w in twarns:
                    if w not in rec.warnings:
                        rec.warnings.append(w)
            adjacent = frame_gaps(frames)

            cl_xy = merged[["POSITION_X_cluster", "POSITION_Y_cluster"]].to_numpy(float)
            cn_xy = merged[["POSITION_X_clone", "POSITION_Y_clone"]].to_numpy(float)
            axis_col = "POSITION_X" if axis == "POSITION_X" else "POSITION_Y"
            cl_ax = merged[f"{axis_col}_cluster"].to_numpy(float)
            cn_ax = merged[f"{axis_col}_clone"].to_numpy(float)
            cl_r = merged["RADIUS_cluster"].to_numpy(float)

            ap = normalised_ap_position(cn_ax, cl_ax, cl_r, sign)
            zones = classify_zone(ap) if reliable else np.full(len(ap), np.nan)

            cl_speed = speeds_2d(cl_xy, time_min, adjacent)
            cn_speed = speeds_2d(cn_xy, time_min, adjacent)

            n_trans, n_scoreable = count_transitions(zones, frames)
            obs_min = n_scoreable * FRAME_INTERVAL_MIN
            trans_rate = n_trans / obs_min if obs_min > 0 else np.nan

            zvalid = np.isfinite(zones)
            nz = int(zvalid.sum())
            clone_rows.append({
                "condition": condition,
                "movie": base,
                "clone_id": clone_id,
                "position_reliable": reliable,
                "n_frames": len(merged),
                "duration_min": float(time_min[-1] - time_min[0]),
                "n_gaps": int(np.sum(~adjacent)),
                "mean_ap_index": float(np.nanmean(ap)) if reliable else np.nan,
                "median_ap_index": float(np.nanmedian(ap)) if reliable else np.nan,
                "zone_back": float(np.sum(zones[zvalid] == 0) / nz) if nz else np.nan,
                "zone_middle": float(np.sum(zones[zvalid] == 1) / nz) if nz else np.nan,
                "zone_front": float(np.sum(zones[zvalid] == 2) / nz) if nz else np.nan,
                "transitions": n_trans,
                "observed_min": obs_min,
                "transition_rate": trans_rate,
                "mean_clone_speed": float(np.nanmean(cn_speed)),
            })

            frame_rows.append(pd.DataFrame({
                "condition": condition, "movie": base, "clone_id": clone_id,
                "frame": frames.astype(int), "time_min": time_min,
                "ap_index": ap, "zone": zones,
                "cluster_speed": np.append(np.nan, cl_speed),
                "clone_speed": np.append(np.nan, cn_speed),
                "cluster_x": cl_xy[:, 0], "cluster_y": cl_xy[:, 1],
                "clone_x": cn_xy[:, 0], "clone_y": cn_xy[:, 1],
                "position_reliable": reliable,
            }))

    clone_df_out = pd.DataFrame(clone_rows)
    frames_out = pd.concat(frame_rows, ignore_index=True) if frame_rows else pd.DataFrame()

    # The original cluster-speed summary uses frames paired to the first clone.
    movie_rows: List[dict] = []
    for rec in records:
        if rec.cluster_track_id is None:
            continue
        base = os.path.basename(rec.path)
        sub = frames_out[frames_out["movie"] == base] if len(frames_out) else pd.DataFrame()
        if not len(sub):
            continue
        first_clone = sub["clone_id"].iloc[0]
        cl = sub[sub["clone_id"] == first_clone]
        movie_rows.append({
            "condition": rec.condition,
            "movie": base,
            "n_clones": int(sub["clone_id"].nunique()),
            "duration_min": float(cl["time_min"].max() - cl["time_min"].min()),
            "net_displacement_um": rec.net_displacement_um,
            "mean_cluster_speed": float(np.nanmean(cl["cluster_speed"])),
            "position_reliable": rec.position_reliable,
            "axis_source": rec.axis_source,
        })
    movie_df_out = pd.DataFrame(movie_rows)

    # movie-level means of the clone metrics = the unit for inference
    if len(clone_df_out):
        clone_metrics = ["mean_ap_index", "zone_back", "zone_middle", "zone_front",
                         "transition_rate", "mean_clone_speed"]
        per_movie = clone_df_out.groupby(["condition", "movie"])[clone_metrics].mean().reset_index()
        movie_df_out = movie_df_out.merge(per_movie, on=["condition", "movie"], how="outer")

    return clone_df_out, movie_df_out, frames_out, records


def _order(present) -> List[str]:
    return [c for c in CONDITION_ORDER if c in set(present)]


def _n_movies(n: int) -> str:
    """Format the movie count for the speed panel."""
    n = int(n)
    return f"{n} movie" if n == 1 else f"{n} movies"


def plot_speed_traces(frames_df: pd.DataFrame, output_dir: str) -> str:
    """Show each track and the condition median by frame."""
    if not len(frames_df):
        return ""
    conds = _order(frames_df["condition"])
    fig, axes = plt.subplots(1, len(conds), figsize=(4.0 * len(conds), 3.4),
                             sharey=True, squeeze=False)
    for ax, c in zip(axes[0], conds):
        sub = frames_df[frames_df["condition"] == c]
        for _, g in sub.groupby(["movie", "clone_id"]):
            ax.plot(g["time_min"], g["clone_speed"], lw=0.7, alpha=0.35,
                    color=PALETTE.get(c, "grey"))
        med = sub.groupby("frame")["clone_speed"].median()
        ax.plot(med.index * FRAME_INTERVAL_MIN, med.to_numpy(), lw=2.2, color="black")
        ax.set_title(f"{c}  ({_n_movies(sub['movie'].nunique())})")
        ax.set_xlabel("Time (min)")
        for s in ("top", "right"):
            ax.spines[s].set_visible(False)
    axes[0][0].set_ylabel("Clone speed (µm/min)")
    fig.tight_layout()
    out = os.path.join(output_dir, "speed_traces.png")
    save_figure(fig, out)
    plt.close(fig)
    return out


def plot_kymographs(frames_df: pd.DataFrame, output_dir: str) -> str:
    """Display the signed AP index on a symmetric scale centered on zero."""
    d = frames_df[frames_df["position_reliable"]]
    if not len(d):
        return ""
    conds = _order(d["condition"])
    fig, axes = plt.subplots(len(conds), 1, figsize=(7.5, 2.1 * len(conds)),
                             squeeze=False, sharex=True)
    tmax = float(d["time_min"].max())
    for ax, c in zip(axes[:, 0], conds):
        sub = d[d["condition"] == c]
        keys = sorted(sub.groupby(["movie", "clone_id"]).groups.keys())
        nbins = int(round(tmax / FRAME_INTERVAL_MIN)) + 1
        mat = np.full((len(keys), nbins), np.nan)
        for i, k in enumerate(keys):
            g = sub[(sub["movie"] == k[0]) & (sub["clone_id"] == k[1])]
            idx = np.round(g["time_min"].to_numpy() / FRAME_INTERVAL_MIN).astype(int)
            mat[i, idx] = g["ap_index"].to_numpy()
        im = ax.imshow(mat, aspect="auto", cmap="coolwarm_r", vmin=-1, vmax=1,
                       extent=[0, tmax, len(keys) - 0.5, -0.5], interpolation="nearest")
        ax.set_ylabel(f"{c}\nclone track")
        ax.set_yticks([])
        fig.colorbar(im, ax=ax, label="AP index", pad=0.01)
    axes[-1, 0].set_xlabel("Time (min)")
    fig.suptitle("Clone AP position over time (blue = front, red = back)", y=1.0)
    fig.tight_layout()
    out = os.path.join(output_dir, "kymographs.png")
    save_figure(fig, out)
    plt.close(fig)
    return out


def plot_transition_matrices(frames_df: pd.DataFrame, output_dir: str) -> str:
    """Pool successive frame pairs within tracks, then normalize each row."""
    d = frames_df[frames_df["position_reliable"]]
    conds = _order(d["condition"])
    if not conds:
        return ""
    transitions = []
    fig2, axes2 = plt.subplots(1, len(conds), figsize=(3.3 * len(conds), 3.2), squeeze=False)
    for ax, c in zip(axes2[0], conds):
        mat = np.zeros((3, 3))
        for _, g in d[d["condition"] == c].groupby(["movie", "clone_id"]):
            z = g["zone"].to_numpy(float)
            fr = g["frame"].to_numpy(int)
            ok = np.isfinite(z)
            z, fr = z[ok].astype(int), fr[ok]
            for i in range(len(z) - 1):
                if fr[i + 1] - fr[i] == 1:      # skip gap-spanning steps
                    mat[z[i], z[i + 1]] += 1
        with np.errstate(invalid="ignore", divide="ignore"):
            norm = mat / mat.sum(axis=1, keepdims=True)
        norm = np.nan_to_num(norm)
        for i, origin in enumerate(ZONE_NAMES):
            for j, target in enumerate(ZONE_NAMES):
                transitions.append({
                    "condition": c, "from": origin, "to": target,
                    "count": int(mat[i, j]), "probability": norm[i, j],
                })
        sns.heatmap(norm, annot=True, fmt=".2f", cmap="Blues", vmin=0, vmax=1,
                    cbar=False, ax=ax, xticklabels=ZONE_NAMES, yticklabels=ZONE_NAMES,
                    annot_kws={"fontsize": 9})
        ax.set_title(f"{c}\n({int(mat.sum())} steps)", fontsize=10)
        ax.set_xlabel("to")
        ax.set_ylabel("from")
    fig2.tight_layout()
    trans_out = os.path.join(output_dir, "transition_matrices.png")
    save_figure(fig2, trans_out)
    plt.close(fig2)
    pd.DataFrame(transitions).to_csv(
        os.path.join(output_dir, "transition_matrices.csv"), index=False)
    return trans_out


def main(data_dir: str, output_dir: str) -> None:
    source = os.path.realpath(data_dir)
    target = os.path.realpath(output_dir)
    if source == target:
        raise ValueError("Use a separate output directory.")
    files = discover_csv_files(data_dir, target)
    if not files:
        raise FileNotFoundError(f"No spot CSV files found under {data_dir}")
    if len(set(map(os.path.basename, files))) != len(files):
        raise ValueError("Movie CSV basenames must be unique across conditions.")
    clone_df, movie_df, frames_df, records = aggregate(files, data_dir)
    os.makedirs(output_dir, exist_ok=True)
    # ---- provenance and QC ---------------------------------------
    qc = pd.DataFrame([{
        "file": os.path.basename(r.path), "condition": r.condition,
        "units": r.units, "pixel_size_um": r.pixel_size_um,
        "time_source": r.time_source,
        "frame_interval_min": r.frame_interval_min,
        "axis": r.axis, "sign": r.sign, "axis_source": r.axis_source,
        "net_displacement_um": r.net_displacement_um,
        "cluster_track_id": r.cluster_track_id,
        "n_clone_tracks": len(r.clone_track_ids),
        "position_reliable": r.position_reliable,
        "warnings": " | ".join(r.warnings),
    } for r in records])
    qc.to_csv(os.path.join(output_dir, "qc_per_movie.csv"), index=False)
    if movie_df.empty:
        raise ValueError("No usable movies. See qc_per_movie.csv.")

    clone_df.to_csv(os.path.join(output_dir, "summary_per_clone.csv"), index=False)
    movie_df.to_csv(os.path.join(output_dir, "summary_per_movie.csv"), index=False)
    if len(frames_df):
        frames_df.to_csv(os.path.join(output_dir, "per_frame_data.csv.gz"),
                         index=False, compression="gzip")

    with open(os.path.join(output_dir, "run_provenance.json"), "w") as fh:
        json.dump({
            "run_utc": datetime.now(timezone.utc).isoformat(),
            "script": os.path.basename(__file__),
            "python": sys.version.split()[0], "platform": platform.platform(),
            "numpy": np.__version__, "pandas": pd.__version__,
            "matplotlib": matplotlib.__version__,
            "seaborn": sns.__version__,
            "config": {
                "ASSUME_UNITS": ASSUME_UNITS,
                "FRAME_INTERVAL_MIN": FRAME_INTERVAL_MIN,
                "ZONE_CUT": ZONE_CUT,
                "MIN_NET_DISPLACEMENT_UM": MIN_NET_DISPLACEMENT_UM,
                "MIN_DWELL_FRAMES": MIN_DWELL_FRAMES,
                "MIN_TRACK_FRAMES": MIN_TRACK_FRAMES,
            },
            "n_files_scanned": len(files),
            "n_movies_used": len(movie_df),
        }, fh, indent=2)

    outs = {
        "kymographs": plot_kymographs(frames_df, output_dir),
        "speed_traces": plot_speed_traces(frames_df, output_dir),
        "transition_matrices": plot_transition_matrices(frames_df, output_dir),
    }
    n_warn = int((qc["warnings"].str.len() > 0).sum()) if len(qc) else 0
    print(f"\nMovies with warnings: {n_warn}/{len(qc)} -- see qc_per_movie.csv")
    if len(qc):
        unreliable = qc[~qc["position_reliable"]]
        if len(unreliable):
            print(f"Movies EXCLUDED from position analysis: {len(unreliable)}")
            for _, r in unreliable.iterrows():
                print(f"  - {r['file']}: {r['warnings'][:110]}")
    print(f"\nOutputs in {output_dir}")
    for k, v in outs.items():
        if v:
            print(f"  {k:22s} {os.path.basename(v)}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data-dir", default="data/live", help="TrackMate input directory")
    parser.add_argument("--out", default="results/live", help="Directory for tables and panels")
    args = parser.parse_args()
    main(args.data_dir, args.out)
