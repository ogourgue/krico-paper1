"""
The chlorophyll seen by the larvae, from data/chlorophyll.nc: curves by
spawning date, distributions by outcome, and the agreement of the two
products.

1. Curves by spawning date, for each index, window and release subarea,
   and for the domain. Per cohort, the arithmetic mean of the index over
   the particles with a value, and the geometric mean (over those with a
   value above zero); each curve is the mean over the spawning years of
   the cohort means, and the season mean is its mean over the 120 common
   spawning dates, as for recruitment potential (common.py). The coverage
   is the share of the particles with a non-empty window that have a
   value, averaged the same way.

       data/chlorophyll_curves.csv    one row per window, index, subarea
                                      and spawning date
       data/chlorophyll_summary.csv   one row per window, index and
                                      subarea: season means, coverage,
                                      and the dates of the highest and
                                      lowest value of the arithmetic curve

2. Distributions by outcome, over all cohorts (the histogram of the
   aggregate): number of particles, median and quartiles of the index for
   each outcome, for the two classes of recruits together and for M6 with
   the censored particles. A quantile is interpolated inside its bin, a
   tenth of a decade wide.

       data/chlorophyll_by_outcome.csv

3. The two products on the same days: for the particles whose satellite
   and matched model values cover the same days, the ratio of the
   geometric means (model over satellite) and the correlation of the
   logarithms, per release subarea and for the domain.

       data/product_agreement.csv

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
DAYS = slice(0, common.N_COMMON_DAYS)


def yearly_mean(numerator, denominator, has_data):
    """
    Per spawning day, the mean over the years of numerator / denominator
    of each cohort, over the cohorts whose denominator is above zero; and
    the number of those years.
    """
    ok = has_data & (denominator > 0)
    ratio = np.where(ok, numerator / np.maximum(denominator, 1), np.nan)
    years = ok.sum(axis=0)
    with np.errstate(invalid="ignore"):
        curve = np.where(years > 0, np.nansum(ratio, axis=0)
                         / np.maximum(years, 1), np.nan)
    return curve, years


def season(curve) -> float:
    part = curve[DAYS]
    return float(np.nanmean(part)) if np.isfinite(part).any() else np.nan


def curves(ds: xr.Dataset):
    has_data = ds["has_data"].values
    names = [str(v) for v in ds["release_subarea"].values]
    regions = [(name, k) for k, name in enumerate(names)] + [("domain", None)]
    rows, summary = [], []
    for w, window in enumerate(str(v) for v in ds["window"].values):
        n_window = ds["n_window"].isel(window=w).values
        for k, index in enumerate(str(v) for v in ds["index"].values):
            part = {name: ds[name].isel(index=k, window=w).values
                    for name in ("n", "n_positive", "sum", "sum_log10")}
            for name, s in regions:
                pick = (lambda a: a.sum(axis=2)) if s is None else \
                    (lambda a, s=s: a[:, :, s])
                mean, years = yearly_mean(pick(part["sum"]), pick(part["n"]),
                                          has_data)
                log, _ = yearly_mean(pick(part["sum_log10"]),
                                     pick(part["n_positive"]), has_data)
                geometric = 10.0 ** log
                coverage, _ = yearly_mean(pick(part["n"]), pick(n_window),
                                          has_data)
                for day in range(common.N_SPAWNING_DAYS):
                    rows.append({
                        "window": window, "index": index, "subarea": name,
                        "spawning_day": day,
                        "spawning_date": common.date_label(day),
                        "mean_mg_m3": mean[day],
                        "geometric_mean_mg_m3": geometric[day],
                        "coverage_pct": 100 * coverage[day],
                        "n_years": int(years[day])})
                row = {"window": window, "index": index, "subarea": name,
                       "particles_with_a_value": int(pick(part["n"]).sum()),
                       "mean_mg_m3": season(mean),
                       "geometric_mean_mg_m3": season(geometric),
                       "coverage_pct": 100 * season(coverage)}
                valid = mean[DAYS]
                if np.isfinite(valid).any():
                    high, low = int(np.nanargmax(valid)), int(np.nanargmin(valid))
                    row.update({
                        "highest_mg_m3": float(valid[high]),
                        "highest_date": common.date_label(high),
                        "lowest_mg_m3": float(valid[low]),
                        "lowest_date": common.date_label(low)})
                summary.append(row)
    return pd.DataFrame(rows), pd.DataFrame(summary)


def quantile(counts: np.ndarray, edges: np.ndarray, q: float) -> float:
    """
    Quantile q of a histogram, interpolated in the logarithm inside its
    bin. In the first or the last bin, which are open, the edge is given.
    """
    total = counts.sum()
    if total == 0:
        return np.nan
    cumulative = np.cumsum(counts)
    target = q * total
    b = int(np.searchsorted(cumulative, target, side="left"))
    if b == 0:
        return float(edges[0])
    if b >= edges.size:
        return float(edges[-1])
    below = cumulative[b - 1]
    fraction = (target - below) / counts[b]
    low, high = np.log10(edges[b - 1]), np.log10(edges[b])
    return float(10.0 ** (low + fraction * (high - low)))


def by_outcome(ds: xr.Dataset) -> pd.DataFrame:
    histogram = ds["histogram"].values     # index, window, day, subarea, outcome, bin
    edges = ds["bin_edges"].values
    labels = [str(v) for v in ds["outcome"].values]
    names = [str(v) for v in ds["release_subarea"].values]
    groups = {label: (label,) for label in labels} | GROUPS | {"all": tuple(labels)}
    regions = [(name, k) for k, name in enumerate(names)] + [("domain", None)]
    over_days = histogram.sum(axis=2)      # index, window, subarea, outcome, bin
    rows = []
    for w, window in enumerate(str(v) for v in ds["window"].values):
        for k, index in enumerate(str(v) for v in ds["index"].values):
            for name, s in regions:
                part = over_days[k, w].sum(axis=0) if s is None else over_days[k, w, s]
                for group, members in groups.items():
                    counts = sum(part[labels.index(m)] for m in members)
                    rows.append({
                        "window": window, "index": index, "subarea": name,
                        "outcome": group, "particles": int(counts.sum()),
                        "q25_mg_m3": quantile(counts, edges, 0.25),
                        "median_mg_m3": quantile(counts, edges, 0.50),
                        "q75_mg_m3": quantile(counts, edges, 0.75)})
    return pd.DataFrame(rows)


def agreement(ds: xr.Dataset) -> pd.DataFrame:
    moments = ds["agreement_moments"].values   # min_count, window, subarea, moment
    names = [str(v) for v in ds["release_subarea"].values]
    regions = [(name, k) for k, name in enumerate(names)] + [("domain", None)]
    rows = []
    for c, min_count in enumerate(int(v) for v in ds["min_count"].values):
        for w, window in enumerate(str(v) for v in ds["window"].values):
            for name, s in regions:
                n, sx, sy, sxx, syy, sxy = (moments[c, w].sum(axis=0) if s is None
                                            else moments[c, w, s])
                row = {"min_count": min_count, "window": window,
                       "subarea": name, "particles": int(round(n))}
                if n > 1:
                    mx, my = sx / n, sy / n
                    vx, vy = sxx / n - mx * mx, syy / n - my * my
                    row.update({
                        "satellite_geometric_mean_mg_m3": 10.0 ** mx,
                        "model_geometric_mean_mg_m3": 10.0 ** my,
                        "model_over_satellite": 10.0 ** (my - mx),
                        "correlation_of_logs": (
                            (sxy / n - mx * my) / np.sqrt(vx * vy)
                            if vx > 0 and vy > 0 else np.nan)})
                rows.append(row)
    return pd.DataFrame(rows)


def main() -> None:
    here = Path(__file__).resolve().parent
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--aggregate", default=str(here / "data" / "chlorophyll.nc"))
    ap.add_argument("--out-dir", default=str(here / "data"))
    args = ap.parse_args()

    with xr.open_dataset(args.aggregate) as ds:
        table, summary = curves(ds)
        outcomes = by_outcome(ds)
        agree = agreement(ds)
    out = Path(args.out_dir)
    out.mkdir(parents=True, exist_ok=True)
    for name, frame in (("chlorophyll_curves", table),
                        ("chlorophyll_summary", summary),
                        ("chlorophyll_by_outcome", outcomes),
                        ("product_agreement", agree)):
        frame.to_csv(out / f"{name}.csv", index=False, float_format="%.5g")
    print(f"Wrote chlorophyll_curves.csv, chlorophyll_summary.csv, "
          f"chlorophyll_by_outcome.csv and product_agreement.csv in {out}")

    domain = summary[summary["subarea"] == "domain"]
    print("\nDomain, season mean of the cohort means (mg m-3), coverage, and "
          "date of the highest value of the curve")
    for window, part in domain.groupby("window", sort=False):
        print(f"  {window}")
        for _, r in part.iterrows():
            print(f"    {r['index']:30s} mean {r['mean_mg_m3']:7.3f}  "
                  f"geometric {r['geometric_mean_mg_m3']:7.3f}  "
                  f"coverage {r['coverage_pct']:5.1f}%  highest on "
                  f"{r.get('highest_date', '-')}")

    part = outcomes[(outcomes["subarea"] == "domain")
                    & (outcomes["window"] == "calyptopis")
                    & outcomes["index"].isin(["satellite_mean",
                                              "model_surface",
                                              "model_at_depth"])]
    print("\nDomain, calyptopis window: median of the index by outcome (mg m-3)")
    wide = part.pivot(index="outcome", columns="index", values="median_mg_m3")
    order = [o for o in part["outcome"].unique()]
    print(wide.loc[order].to_string(float_format=lambda x: f"{x:8.3f}"))

    print("\nThe two products on the same days, domain")
    for _, r in agree[agree["subarea"] == "domain"].iterrows():
        if "model_over_satellite" in r and np.isfinite(r["model_over_satellite"]):
            print(f"  minimum count {r['min_count']:2d}, {r['window']:10s} "
                  f"{r['particles']:12,} particles: model over satellite "
                  f"{r['model_over_satellite']:.2f}, correlation of the "
                  f"logarithms {r['correlation_of_logs']:.2f}")


if __name__ == "__main__":
    main()
