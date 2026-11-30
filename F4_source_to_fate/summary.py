"""
The source-to-fate matrices, from data/fate_counts.nc.

For each outcome, and for each pair of a release subarea and a fate
subarea, two season means, defined as the curves of common.py (mean over
the spawning years of the rate of each cohort, then mean over the 120
spawning dates that exist in every year):

    pct_of_source    particles of that outcome released in the source and
                     found in the fate subarea, in % of the releases of
                     the source; over the fate subareas and the outcomes,
                     a source sums to 100
    domain_points    the same particles in % of the releases of the whole
                     domain; over everything, the table sums to 100

Outcome groups: the nine outcomes, the two classes of recruits together
(recruits_both_classes) and M6 with the censored particles
(M6_with_censored), as in the figures.

Outputs: data/fate_matrix.csv   one row per outcome group, source and fate
         data/retention.csv     per outcome group and source: share found
                                in the source subarea itself, and the main
                                other destination
         data/arrivals.csv      per outcome group and fate subarea: what
                                arrives there, the share released there,
                                and the main other origin

Usage:
    python summary.py
"""

from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
import xarray as xr

import common

GROUPS = {
    "recruits_both_classes": (common.RECRUIT_ON, common.RECRUIT_OFF),
    "M6_with_censored": common.CONSTRAINTS["M6"],
}


def season_mean(values, releases, has_data) -> float:
    curve, _ = common.mean_curve(values, releases, has_data)
    part = curve[:common.N_COMMON_DAYS]
    return 100 * float(np.nanmean(part)) if np.isfinite(part).any() else np.nan


def matrices(ds: xr.Dataset) -> pd.DataFrame:
    counts = ds["counts"].values           # year, day, release, fate, outcome
    has_data = ds["has_data"].values
    labels = [str(v) for v in ds["outcome"].values]
    sources = [str(v) for v in ds["release_subarea"].values]
    fates = [str(v) for v in ds["fate_subarea"].values]
    releases = counts.sum(axis=(3, 4))     # year, day, release
    domain = releases.sum(axis=2)
    groups = {label: (label,) for label in labels} | GROUPS
    rows = []
    for group, members in groups.items():
        values = sum(counts[..., labels.index(m)] for m in members)
        for s, source in enumerate(sources):
            for f, fate in enumerate(fates):
                rows.append({
                    "outcome": group, "release_subarea": source,
                    "fate_subarea": fate,
                    "particles": int(values[:, :, s, f].sum()),
                    "pct_of_source": season_mean(values[:, :, s, f],
                                                 releases[:, :, s], has_data),
                    "domain_points": season_mean(values[:, :, s, f], domain,
                                                 has_data)})
    return pd.DataFrame(rows)


def retention(table: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for (group, source), part in table.groupby(["outcome", "release_subarea"],
                                               sort=False):
        total = part["pct_of_source"].sum()
        if not total > 0:
            continue
        own = part[part["fate_subarea"] == source]["pct_of_source"].sum()
        other = part[part["fate_subarea"] != source].sort_values(
            "pct_of_source", ascending=False).iloc[0]
        rows.append({
            "outcome": group, "release_subarea": source,
            "pct_of_source": total,
            "found_in_source_pct": 100 * own / total,
            "main_other_fate": other["fate_subarea"]
            if other["pct_of_source"] > 0 else "",
            "main_other_fate_pct": 100 * other["pct_of_source"] / total})
    return pd.DataFrame(rows)


def arrivals(table: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for (group, fate), part in table.groupby(["outcome", "fate_subarea"],
                                             sort=False):
        total = part["domain_points"].sum()
        if not total > 0:
            continue
        own = part[part["release_subarea"] == fate]["domain_points"].sum()
        other = part[part["release_subarea"] != fate].sort_values(
            "domain_points", ascending=False).iloc[0]
        rows.append({
            "outcome": group, "fate_subarea": fate,
            "domain_points": total,
            "released_there_pct": 100 * own / total,
            "main_other_origin": other["release_subarea"]
            if other["domain_points"] > 0 else "",
            "main_other_origin_pct": 100 * other["domain_points"] / total})
    return pd.DataFrame(rows)


def main() -> None:
    here = Path(__file__).resolve().parent
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--counts", default=str(here / "data" / "fate_counts.nc"))
    ap.add_argument("--out-dir", default=str(here / "data"))
    args = ap.parse_args()

    with xr.open_dataset(args.counts) as ds:
        table = matrices(ds)
    kept, arrived = retention(table), arrivals(table)
    out = Path(args.out_dir)
    out.mkdir(parents=True, exist_ok=True)
    for name, frame in (("fate_matrix", table), ("retention", kept),
                        ("arrivals", arrived)):
        frame.to_csv(out / f"{name}.csv", index=False, float_format="%.4f")
    print(f"Wrote fate_matrix.csv, retention.csv and arrivals.csv in {out}")

    print(f"\nSum of domain_points over the nine outcomes: "
          f"{table[~table['outcome'].isin(GROUPS)]['domain_points'].sum():.2f}")
    for group in ("recruits_both_classes", common.RECRUIT_ON,
                  common.RECRUIT_OFF):
        print(f"\n{group}: % of the releases of the source; of which found "
              "in the source subarea; main other fate")
        for _, r in kept[kept["outcome"] == group].iterrows():
            other = (f"{r['main_other_fate']} ({r['main_other_fate_pct']:.0f}%)"
                     if r["main_other_fate"] else "-")
            print(f"  {r['release_subarea']:8s} {r['pct_of_source']:7.2f} "
                  f"{r['found_in_source_pct']:6.0f}%   {other}")
        print("  found in: domain points; of which released there; main "
              "other origin")
        for _, r in arrived[arrived["outcome"] == group].iterrows():
            other = (f"{r['main_other_origin']} "
                     f"({r['main_other_origin_pct']:.0f}%)"
                     if r["main_other_origin"] else "-")
            print(f"  {r['fate_subarea']:8s} {r['domain_points']:7.2f} "
                  f"{r['released_there_pct']:6.0f}%   {other}")


if __name__ == "__main__":
    main()
