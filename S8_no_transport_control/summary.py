"""
What transport changes, from data/control_counts.nc.

For the domain and each release subarea, the recruitment potential (both
classes of recruits together) with transport and for the larva held in
its release cell: season mean, raw peak and peak date, and the share of
each outcome, with the definitions of common.py (as
F2_phenology_curve/summary.py). A held larva cannot be in the
off-shelf/slope class nor leave the domain, so the comparison is made on
both classes together.

Outputs: data/control_summary.csv   one row per variant, run and subarea;
                                    run is "transported", "held" or, at
                                    the baseline, "held_column" (the held
                                    larva developing with the mean
                                    temperature of the upper 250 m)
         data/control_curves.csv    the curves of both classes by
                                    spawning date, at the baseline
         data/control_paired.csv    at the baseline: per subarea, each
                                    pair of an outcome with transport and
                                    an outcome of the held larva, in % of
                                    the releases (season mean)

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


def summarise(counts, has_data, labels, names) -> tuple[pd.DataFrame, pd.DataFrame]:
    summary, table = common.summarise(counts, has_data, labels, names)
    shares = common.outcome_shares(counts, has_data, labels, names)
    return summary.merge(shares, on="subarea"), table


def compare(ds: xr.Dataset):
    has_data = ds["has_data"].values
    labels = [str(v) for v in ds["outcome"].values]
    names = [str(v) for v in ds["release_subarea"].values]
    rows, curves = [], {"spawning_day": np.arange(common.N_SPAWNING_DAYS),
                        "spawning_date": [common.date_label(k) for k in
                                          range(common.N_SPAWNING_DAYS)]}
    for v, variant in enumerate(str(x) for x in ds["variant"].values):
        runs = {"transported": ds["counts_transported"].isel(variant=v).values,
                "held": ds["counts_control"].isel(variant=v).values}
        if variant == "baseline":
            runs["held_column"] = ds["counts_column"].values
        for run, counts in runs.items():
            summary, table = summarise(counts, has_data, labels, names)
            summary.insert(0, "variant", variant)
            summary.insert(1, "run", run)
            rows.append(summary)
            if variant == "baseline":
                for name in names + ["domain"]:
                    curves[f"{name}_{run}"] = table[f"{name}_both_classes"]
    summary = pd.concat(rows, ignore_index=True)

    # The paired table, as season means in % of the releases.
    paired = ds["paired"].values           # year, day, subarea, outcome, control
    releases = paired.sum(axis=(3, 4))
    pairs = []
    for name, k in [(n, i) for i, n in enumerate(names)] + [("domain", None)]:
        own = releases.sum(axis=2) if k is None else releases[:, :, k]
        for a, with_transport in enumerate(labels):
            for b, held in enumerate(labels):
                values = (paired[:, :, :, a, b].sum(axis=2) if k is None
                          else paired[:, :, k, a, b])
                if not values.any():
                    continue
                curve, _ = common.mean_curve(values, own, has_data)
                pairs.append({
                    "subarea": name, "outcome": with_transport,
                    "outcome_held": held, "particles": int(values.sum()),
                    "pct_of_releases": 100 * float(
                        np.nanmean(curve[:common.N_COMMON_DAYS]))})
    return summary, pd.DataFrame(curves), pd.DataFrame(pairs)


def main() -> None:
    here = Path(__file__).resolve().parent
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--counts", default=str(here / "data" / "control_counts.nc"))
    ap.add_argument("--out-dir", default=str(here / "data"))
    args = ap.parse_args()

    with xr.open_dataset(args.counts) as ds:
        summary, curves, pairs = compare(ds)
        no_temperature = int(ds["no_temperature"].sum())
        total = int(ds["total"].sum())
    out = Path(args.out_dir)
    out.mkdir(parents=True, exist_ok=True)
    summary.to_csv(out / "control_summary.csv", index=False, float_format="%.4f")
    curves.to_csv(out / "control_curves.csv", index=False, float_format="%.4f")
    pairs.to_csv(out / "control_paired.csv", index=False, float_format="%.4f")
    print(f"Wrote control_summary.csv, control_curves.csv and "
          f"control_paired.csv in {out}")
    print(f"{total:,} particles; {no_temperature:,} with no temperature at "
          "their cell and level")

    def table(variant):
        part = summary[summary["variant"] == variant].set_index(["run", "subarea"])
        print(f"\n{variant}: recruitment potential, both classes, season "
              "mean and raw peak, in % of the subarea's own releases")
        print(f"  {'':8s} {'with transport':>30s} {'held':>30s} {'diff':>7s}")
        for name in part.loc["transported"].index:
            cells = []
            for run in ("transported", "held"):
                r = part.loc[(run, name)]
                if not np.isfinite(r.get("both_classes_mean_pct", np.nan)):
                    break
                cells.append(f"{r['both_classes_mean_pct']:6.2f}, "
                             f"{r['both_classes_peak_pct']:6.2f} on "
                             f"{r['both_classes_peak_date']:<12s}")
            if len(cells) == 2:
                diff = (part.loc[("transported", name), "both_classes_mean_pct"]
                        - part.loc[("held", name), "both_classes_mean_pct"])
                print(f"  {name:8s} {cells[0]:>30s} {cells[1]:>30s} {diff:+7.2f}")

    table("baseline")
    domain = summary[summary["subarea"] == "domain"]
    print("\nDomain, season mean of both classes and raw peak date")
    print(f"  {'variant':24s} {'with transport':>22s} {'held':>22s}")
    for variant, part in domain.groupby("variant", sort=False):
        part = part.set_index("run")
        cells = [f"{part.loc[run, 'both_classes_mean_pct']:6.2f} on "
                 f"{part.loc[run, 'both_classes_peak_date']:<12s}"
                 for run in ("transported", "held")]
        print(f"  {variant:24s} {cells[0]:>22s} {cells[1]:>22s}")
    base = domain[domain["variant"] == "baseline"].set_index("run")
    if "held_column" in base.index:
        r = base.loc["held_column"]
        print(f"  held, temperature of the upper 250 m: "
              f"{r['both_classes_mean_pct']:.2f} on {r['both_classes_peak_date']}")
    labels = [c[:-4] for c in base.columns if c.endswith("_pct")
              and c[:-4] in ("M1_spawning_under_ice", "M3_cold_sensitivity",
                             "M4_calyptopis_starvation",
                             "M5_overwintering_stage",
                             "M6_overwintering_habitat", "censored",
                             "exited_domain", "recruit_on_shelf_slope",
                             "recruit_off_shelf_slope")]
    print("\nDomain, baseline: season-mean share of each outcome, in % of releases")
    print(f"  {'outcome':26s} {'with transport':>15s} {'held':>8s}")
    for label in labels:
        print(f"  {label:26s} {base.loc['transported', label + '_pct']:15.2f} "
              f"{base.loc['held', label + '_pct']:8.2f}")


if __name__ == "__main__":
    main()
