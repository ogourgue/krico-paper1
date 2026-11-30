"""
S5 summary: what a warm limit at spawning would remove.

From data/spawning_temperature_counts.nc, for a limit (default 3 degC) and
each of the three temperatures at spawning (surface, mean of the top 100 m,
mean of the top 200 m), for the domain and each release subarea:

    share of the releases warmer than the limit (season mean);
    recruitment potential as stored, and with the recruits spawned in
    water warmer than the limit removed, for the on-shelf/slope class and
    for both classes; the releases stay in the denominator, so the
    difference is what the limit costs.

and, for the mean of the top 100 m, the share of the releases warmer than
the limit by spawning date. Definitions as in krico_paper1/curves.py.

"Warmer than the limit" is T > limit; the limit must be a bin edge of the
aggregate (a multiple of 0.25 degC). A particle with no temperature is
counted as not warmer.

Input:   data/spawning_temperature_counts.nc
Outputs: data/warm_limit_summary.csv
         data/warm_share_by_date.csv

Usage:
    python summary.py
    python summary.py --limit 4
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import xarray as xr

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from krico_paper1 import curves, season  # noqa: E402


def warm_bins(ds: xr.Dataset, limit: float) -> np.ndarray:
    lower = ds["temperature_lower"].values
    if not np.any(np.isclose(lower[np.isfinite(lower)], limit)):
        sys.exit(f"ERROR: {limit} degC is not a bin edge of the aggregate")
    with np.errstate(invalid="ignore"):
        return lower >= limit - 1e-9        # False for the missing bin (NaN)


def summarise(ds: xr.Dataset, limit: float):
    warm = warm_bins(ds, limit)
    has_data = ds["has_data"].values
    labels = [str(v) for v in ds["outcome"].values]
    names = [str(v) for v in ds["release_subarea"].values]
    on, off = labels.index(curves.ON), labels.index(curves.OFF)
    common = slice(0, season.N_COMMON_DAYS)
    rows = []
    by_date = {"spawning_day": ds["spawning_day"].values,
               "spawning_date": [str(v) for v in ds["spawning_date"].values]}
    for j, layer in enumerate(str(v) for v in ds["layer"].values):
        c = ds["counts"].isel(layer=j).values          # y, d, sub, out, bin
        releases = c.sum(axis=(3, 4))
        warm_releases = c[..., warm].sum(axis=(3, 4))
        for name, k in ([(n, i) for i, n in enumerate(names)]
                        + [("domain", None)]):
            pick = (lambda a: a.sum(axis=2)) if k is None else (lambda a: a[:, :, k])
            own = pick(releases)
            share, _ = curves.curves(pick(warm_releases), own, has_data)
            row = {"layer": layer, "limit_degC": limit, "subarea": name,
                   "warm_share_pct": 100 * float(np.nanmean(share[common]))
                   if np.isfinite(share[common]).any() else np.nan}
            for reading, codes in (("on_shelf_slope", [on]),
                                   ("both_classes", [on, off])):
                stored = pick(c[:, :, :, codes, :].sum(axis=(3, 4)))
                kept = pick(c[:, :, :, codes, :][..., ~warm].sum(axis=(3, 4)))
                for tag, values in (("stored", stored), ("with_limit", kept)):
                    curve, _ = curves.curves(values, own, has_data)
                    row[f"{reading}_{tag}_pct"] = (
                        100 * float(np.nanmean(curve[common]))
                        if np.isfinite(curve[common]).any() else np.nan)
                row[f"{reading}_cost_points"] = (
                    row[f"{reading}_stored_pct"] - row[f"{reading}_with_limit_pct"])
            rows.append(row)
            if layer == "mean_100m":
                by_date[name] = 100 * share
    return pd.DataFrame(rows), pd.DataFrame(by_date)


def main() -> None:
    here = Path(__file__).resolve().parent
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--counts", default=str(
        here / "data" / "spawning_temperature_counts.nc"))
    ap.add_argument("--limit", type=float, default=3.0, help="degC")
    ap.add_argument("--out-dir", default=str(here / "data"))
    args = ap.parse_args()

    with xr.open_dataset(args.counts) as ds:
        summary, by_date = summarise(ds, args.limit)
    out = Path(args.out_dir)
    summary.to_csv(out / "warm_limit_summary.csv", index=False, float_format="%.4f")
    by_date.to_csv(out / "warm_share_by_date.csv", index=False, float_format="%.4f")
    print(f"Wrote {out / 'warm_limit_summary.csv'} and "
          f"{out / 'warm_share_by_date.csv'}")

    part = summary[summary["layer"] == "mean_100m"]
    print(f"\nMean of the top 100 m warmer than {args.limit:g} degC at "
          "spawning; season means in % of the subarea's releases")
    print(f"  {'':8s} {'warm share':>11s} {'both classes':>13s} "
          f"{'with limit':>11s} {'cost':>7s}")
    for _, r in part.iterrows():
        if not np.isfinite(r["warm_share_pct"]):
            continue
        print(f"  {r['subarea']:8s} {r['warm_share_pct']:11.2f} "
              f"{r['both_classes_stored_pct']:13.2f} "
              f"{r['both_classes_with_limit_pct']:11.2f} "
              f"{r['both_classes_cost_points']:7.2f}")


if __name__ == "__main__":
    main()
