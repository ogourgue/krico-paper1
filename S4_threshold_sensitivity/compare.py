"""
S4 comparison: what each variant of data/sweep.nc changes.

For every variant, and for the domain and each release subarea: the
season-mean recruitment potential and its raw peak with its date, for the
on-shelf/slope class alone and for both classes; the season-mean share of
each outcome; the dominant constraint; and the rank of the subarea by
recruitment potential (both classes). The definitions are those of
krico_paper1/curves.py, as in counts/summary.py.

The claim the table lets one test: the peak date, the ranking of the
subareas and the dominant constraints hold under each variant.

Input:   data/sweep.nc
Output:  data/sweep_summary.csv   one row per variant and subarea

Usage:
    python compare.py
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import pandas as pd
import xarray as xr

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from krico_paper1 import curves  # noqa: E402


def compare(ds: xr.Dataset) -> pd.DataFrame:
    has_data = ds["has_data"].values
    labels = [str(v) for v in ds["outcome"].values]
    names = [str(v) for v in ds["release_subarea"].values]
    tables = []
    for v, variant in enumerate(str(x) for x in ds["variant"].values):
        counts = ds["counts"].isel(variant=v).values
        summary, _ = curves.summarise(counts, has_data, labels, names)
        shares = curves.outcome_shares(counts, has_data, labels, names)
        table = summary.merge(shares, on="subarea")
        ranked = table[~table["subarea"].isin(["domain", "outside"])]
        table["rank_both_classes"] = ranked["both_classes_mean_pct"].rank(
            ascending=False, method="min")
        table.insert(0, "variant", variant)
        table.insert(1, "parameter", str(ds["parameter"].values[v]))
        table.insert(2, "value", str(ds["value"].values[v]))
        tables.append(table)
    return pd.concat(tables, ignore_index=True)


def main() -> None:
    here = Path(__file__).resolve().parent
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--sweep", default=str(here / "data" / "sweep.nc"))
    ap.add_argument("--out", default=str(here / "data" / "sweep_summary.csv"))
    args = ap.parse_args()

    with xr.open_dataset(args.sweep) as ds:
        table = compare(ds)
    table.to_csv(args.out, index=False, float_format="%.4f")
    print(f"Wrote {args.out}")

    domain = table[table["subarea"] == "domain"].set_index("variant")
    base = domain.loc["baseline"]
    print("\nDomain, season mean in % of releases and raw peak date "
          "(both classes); difference from the baseline in points")
    print(f"  {'variant':28s} {'on-shelf':>9s} {'both':>7s} {'diff':>7s}  "
          f"{'peak date':<12s} dominant")
    for variant, r in domain.iterrows():
        print(f"  {variant:28s} {r['on_shelf_slope_mean_pct']:9.2f} "
              f"{r['both_classes_mean_pct']:7.2f} "
              f"{r['both_classes_mean_pct'] - base['both_classes_mean_pct']:+7.2f}  "
              f"{r['both_classes_peak_date']:<12s} {r['dominant_constraint']}")

    # Do the subarea ranking and the dominant constraints hold?
    subareas_ = table[~table["subarea"].isin(["domain", "outside"])]
    reference = subareas_[subareas_["variant"] == "baseline"].set_index("subarea")
    print("\nSubareas whose rank or dominant constraint differs from the "
          "baseline:")
    any_change = False
    for variant, group in subareas_.groupby("variant", sort=False):
        group = group.set_index("subarea")
        rank = [s for s in group.index
                if group.loc[s, "rank_both_classes"]
                != reference.loc[s, "rank_both_classes"]]
        dominant = [s for s in group.index
                    if group.loc[s, "dominant_constraint"]
                    != reference.loc[s, "dominant_constraint"]]
        if rank or dominant:
            any_change = True
            print(f"  {variant:28s} rank: {', '.join(rank) or '-':24s} "
                  f"dominant: {', '.join(dominant) or '-'}")
    if not any_change:
        print("  none")


if __name__ == "__main__":
    main()
