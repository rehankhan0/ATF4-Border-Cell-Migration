#!/usr/bin/env python3
"""Figure 6d. One fraction per movie and zone, with two comparisons per zone."""
import argparse
import csv
import json
import math
import statistics
from collections import Counter
from pathlib import Path

GROUPS = {"mCherry": "Control", "ATF4_RNAi": "RNAi", "ATF4_OE": "OE"}
ZONES = ("Front", "Middle", "Back")


def read_fractions(path):
    data = {group: {zone: [] for zone in ZONES} for group in GROUPS.values()}
    seen = set()
    with path.open(newline="", encoding="utf-8-sig") as handle:
        for row in csv.DictReader(handle):
            if row.get("position_reliable", "true").lower() == "false":
                continue
            if "movie" in row:
                key = (row["condition"], row["movie"])
                if key in seen:
                    raise ValueError(f"Duplicate movie {key}")
                seen.add(key)
            group = GROUPS[row["condition"]]
            values = [float(row["zone_" + zone.lower()]) for zone in ZONES]
            if not all(0 <= x <= 1 for x in values) or abs(sum(values) - 1) >= 1e-7:
                raise ValueError(f"Invalid movie fractions on line {handle.line_num}")
            for zone, value in zip(ZONES, values):
                data[group][zone].append(value)
    for group, expected in zip(GROUPS.values(), (17, 13, 19)):
        count = len(data[group]["Front"])
        if count != expected:
            raise ValueError(f"{group}: expected {expected} movies, received {count}")
    return data


def stars(p):
    for threshold, label in [(0.0001, "****"), (0.001, "***"), (0.01, "**"), (0.05, "*")]:
        if p < threshold:
            return label
    return "ns"


def ranks_average(values):
    order = sorted(range(len(values)), key=values.__getitem__)
    ranks = [0.0] * len(values)
    start = 0
    while start < len(order):
        end = start + 1
        while end < len(order) and values[order[end]] == values[order[start]]:
            end += 1
        average = ((start + 1) + end) / 2.0
        for index in order[start:end]:
            ranks[index] = average
        start = end
    return ranks


def analyze_zone(data, zone):
    groups = list(data)
    values = [x for group in groups for x in data[group][zone]]
    ranks = ranks_average(values)
    n_total = len(values)
    tie_sum = sum(count**3-count for count in Counter(values).values())
    tie_correction = 1.0 - tie_sum / (n_total**3 - n_total)
    rank_means = {}
    descriptive = {}
    offset = 0
    weighted_rank_sum = 0.0
    for group in groups:
        vals = data[group][zone]
        n_group = len(vals)
        rank_sum = sum(ranks[offset:offset+n_group])
        rank_means[group] = rank_sum / n_group
        weighted_rank_sum += rank_sum**2/n_group
        offset += n_group
        descriptive[group] = {
            "n": n_group, "mean": statistics.mean(vals),
            "median": statistics.median(vals), "sd": statistics.stdev(vals),
            "mean_rank": rank_means[group],
        }
    h_raw = 12.0/(n_total*(n_total+1))*weighted_rank_sum - 3*(n_total+1)
    h = h_raw/tie_correction
    # Chi-square survival function has this exact expression when df=2.
    p_kw = math.exp(-h/2)
    variance = (n_total*(n_total+1) - tie_sum/(n_total-1))/12
    comparisons = []
    for group in groups[1:]:
        diff = rank_means["Control"] - rank_means[group]
        se = math.sqrt(variance*(1/len(data["Control"][zone])+1/len(data[group][zone])))
        z = abs(diff)/se
        raw_p = math.erfc(z/math.sqrt(2))
        adjusted = min(1.0, 2*raw_p)
        annotation = stars(adjusted)
        comparisons.append({
            "comparison": "Control vs "+group,
            "mean_rank_difference": diff,
            "SE_rank_difference": se, "z": z,
            "raw_two_sided_p": raw_p,
            "dunn_adjusted_p_two_comparisons": adjusted,
            "annotation": annotation,
        })
    return {
        "zone": zone, "n_total": n_total, "kw_H": h, "kw_df": 2,
        "kw_asymptotic_p": p_kw, "tie_correction": tie_correction,
        "descriptive": descriptive, "comparisons": comparisons,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--movies", type=Path, default=Path("results/live/summary_per_movie.csv"))
    parser.add_argument("--out", type=Path, default=Path("results/live/figure6d.json"))
    args = parser.parse_args()
    data = read_fractions(args.movies)
    results = [analyze_zone(data, zone) for zone in ZONES]
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(results, indent=2) + "\n", encoding="utf-8")
    print(args.out)


if __name__ == "__main__":
    main()
