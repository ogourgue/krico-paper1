"""
Figure 2, summary: winter readiness by spawning date, with and without
transport, for the domain and per release subarea, from
data/recruit_counts.nc.

Winter readiness is the share of the simulated larvae that are ready for
winter: those that no rule of the classification removes. The winter under
sea ice is not simulated, so it is not recruitment. The names of files,
variables and columns keep the word `recruit` of the dataset.

Definitions:

    curve        winter readiness: the larvae ready for winter as a share
                 of the subarea's own releases, per spawning date: the mean
                 over the 32 spawning years of the rate of each cohort
    season mean  mean of the curve over the 120 spawning dates that exist
                 in every year (22 October to 18 February)
    peak         largest value of the curve over those dates, and its date
    window       the run of consecutive dates around the peak on which the
                 curve is at or above 90% of the peak

The domain is the sum over the release subareas, with the particles
released outside every subarea.

With transport there are two readings of winter readiness: the
on-shelf/slope class alone, and both classes. Without transport (every
larva held in its release cell) the larvae ready for winter are not split
in classes: a held larva stays over the sea floor of its release cell. The
run without transport compares with both classes.

Three tables are written, in % unless the name of the column says
otherwise:

    data/subarea_curves.csv     the curves, one row per spawning date:
                                on-shelf/slope class and both classes with
                                transport, and without transport
    data/subarea_summary.csv    with transport, one row per subarea and for
                                the domain: season mean, peak and window of
                                the two readings; the off-shelf/slope share
                                of the larvae ready for winter (from the
                                two season means); the contribution of the
                                subarea to the domain season mean (its
                                larvae ready for winter over the releases
                                of the whole domain), which sums to the
                                domain value
    data/transport_effect.csv   one row per subarea and for the domain:
                                season mean, peak and window with transport
                                (both classes) and without; the effect of
                                transport, in points (with minus without):
                                on the season mean, and its smallest and
                                largest value over the spawning dates; and
                                the exchange behind it, as season means in
                                % of the releases: particles ready for
                                winter in both runs, only without
                                transport, only with transport

The peak dates are raw and the 90% of the window is a convention. Both
depend on the closing date of the detection of the sea-ice advance, which
is later for the late cohorts: a peak date is not an optimum date.

Input:   data/recruit_counts.nc   (aggregate.py)
Outputs: data/subarea_curves.csv, data/subarea_summary.csv,
         data/transport_effect.csv

Usage:
    python summary.py
"""

from __future__ import annotations

import argparse
import datetime as dt
from pathlib import Path

import numpy as np
import pandas as pd
import xarray as xr

HERE = Path(__file__).resolve().parent

N_COMMON_DAYS = 120         # 22 October (day 0) to 18 February (day 119)
SHARE_OF_PEAK = 0.90

SUBAREA_NAMES = {
    "88.3": "Bellingshausen Sea",
    "48.1": "Antarctic Peninsula",
    "48.2": "South Orkney Islands",
    "48.3": "South Georgia",
    "48.4": "South Sandwich Islands",
    "48.5": "Weddell Sea",
    "48.6N": "Bouvet",
    "48.6S": "Dronning Maud Land",
    "outside": "Outside the subareas",
    "domain": "Domain",
}


def date_label(day: int) -> str:
    """'22 October' for day 0, '6 January' for day 76."""
    d = dt.date(2001, 10, 22) + dt.timedelta(days=int(day))
    return f"{d.day} {d.strftime('%B')}"


def mean_curve(recruits, releases, has_data):
    """
    Mean over the years of recruits / releases, per spawning day, as a
    fraction, over the common spawning dates. A cohort that released
    nothing in the subarea does not count. Returns (curve, years counted).

    recruits, releases : (year, spawning_day); has_data : same, bool.
    """
    ok = has_data & (releases > 0)
    rate = np.where(ok, recruits / np.maximum(releases, 1), np.nan)
    n_years = ok.sum(axis=0)
    with np.errstate(invalid="ignore"):
        curve = np.where(n_years > 0,
                         np.nansum(rate, axis=0) / np.maximum(n_years, 1), np.nan)
    return curve[:N_COMMON_DAYS], n_years[:N_COMMON_DAYS]


def describe(curve, prefix: str) -> dict:
    """Season mean, peak and window of a curve, in %, as columns."""
    if not np.isfinite(curve).any():
        return {}
    peak = int(np.nanargmax(curve))
    with np.errstate(invalid="ignore"):
        above = curve >= SHARE_OF_PEAK * curve[peak]
    first = last = peak
    while first > 0 and above[first - 1]:
        first -= 1
    while last < curve.size - 1 and above[last + 1]:
        last += 1
    return {
        f"{prefix}_mean_pct": 100 * float(np.nanmean(curve)),
        f"{prefix}_peak_pct": 100 * float(curve[peak]),
        f"{prefix}_peak_date": date_label(peak),
        f"{prefix}_window_first_date": date_label(first),
        f"{prefix}_window_last_date": date_label(last),
        f"{prefix}_window_days": last - first + 1,
    }


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--counts", default=str(HERE / "data" / "recruit_counts.nc"))
    ap.add_argument("--out-dir", default=str(HERE / "data"))
    args = ap.parse_args()

    with xr.open_dataset(args.counts) as ds:
        has_data = ds["has_data"].values
        names = [str(v) for v in ds["release_subarea"].values]
        releases = ds["releases"].values                # year, day, subarea
        on = ds["recruits_on_shelf_slope"].values
        both_classes = on + ds["recruits_off_shelf_slope"].values
        without = ds["recruits_without_transport"].values
        in_both = ds["recruits_in_both"].values
    domain_releases = releases.sum(axis=2)

    curves = {"spawning_day": np.arange(N_COMMON_DAYS),
              "spawning_date": [date_label(k) for k in range(N_COMMON_DAYS)]}
    summary, effect = [], []
    for name, k in [(n, i) for i, n in enumerate(names)] + [("domain", None)]:
        def of(counts):
            return counts.sum(axis=2) if k is None else counts[:, :, k]

        own = of(releases)
        curve = {reading: mean_curve(of(counts), own, has_data)[0]
                 for reading, counts in (("on_shelf_slope", on),
                                         ("both_classes", both_classes),
                                         ("without_transport", without))}
        for reading, values in curve.items():
            curves[f"{name}_{reading}"] = 100 * values
        if k is None:
            curves["n_years"] = mean_curve(of(releases), own, has_data)[1]
        head = {"subarea": name, "name": SUBAREA_NAMES.get(name, name)}

        # With transport: the two readings.
        row = dict(head)
        row["releases_per_cohort"] = float(own[has_data].mean())
        for reading in ("on_shelf_slope", "both_classes"):
            row.update(describe(curve[reading], reading))
            # Contribution to the domain value: over the domain's releases.
            points = mean_curve(of(on if reading == "on_shelf_slope"
                                   else both_classes),
                                domain_releases, has_data)[0]
            row[f"{reading}_domain_points"] = 100 * float(np.nanmean(points))
        mean_both = row.get("both_classes_mean_pct", np.nan)
        row["off_shelf_slope_share_pct"] = (
            100 * (1 - row["on_shelf_slope_mean_pct"] / mean_both)
            if mean_both > 0 else np.nan)
        summary.append(row)

        # With and without transport, both classes.
        row = dict(head)
        row.update(describe(curve["both_classes"], "with_transport"))
        row.update(describe(curve["without_transport"], "without_transport"))
        difference = 100 * (curve["both_classes"] - curve["without_transport"])
        if np.isfinite(difference).any():
            low, high = int(np.nanargmin(difference)), int(np.nanargmax(difference))
            row.update({
                "effect_points": float(np.nanmean(difference)),
                "effect_min_points": float(difference[low]),
                "effect_min_date": date_label(low),
                "effect_max_points": float(difference[high]),
                "effect_max_date": date_label(high)})
        for column, counts in (
                ("recruits_in_both_pct", in_both),
                ("only_without_transport_pct", without - in_both),
                ("only_with_transport_pct", both_classes - in_both)):
            share = mean_curve(of(counts), own, has_data)[0]
            row[column] = (100 * float(np.nanmean(share))
                           if np.isfinite(share).any() else np.nan)
        effect.append(row)

    summary, effect = pd.DataFrame(summary), pd.DataFrame(effect)
    out = Path(args.out_dir)
    out.mkdir(parents=True, exist_ok=True)
    for table, filename in ((pd.DataFrame(curves), "subarea_curves.csv"),
                            (summary, "subarea_summary.csv"),
                            (effect, "transport_effect.csv")):
        table.to_csv(out / filename, index=False, float_format="%.4f")
        print(f"Wrote {out / filename}")

    print(f"\n{int(has_data.sum())} cohorts. Both classes: season mean and raw "
          "peak, in % of the subarea's own releases")
    print(f"{'':8s} {'with transport':>30s} {'without transport':>30s} "
          f"{'effect':>7s}")
    for _, r in effect.iterrows():
        if not np.isfinite(r.get("with_transport_mean_pct", np.nan)):
            continue
        cells = [f"{r[f'{run}_mean_pct']:6.2f}, {r[f'{run}_peak_pct']:6.2f} on "
                 f"{r[f'{run}_peak_date']:<12s}"
                 for run in ("with_transport", "without_transport")]
        print(f"{r['subarea']:8s} {cells[0]:>30s} {cells[1]:>30s} "
              f"{r['effect_points']:+7.2f}")
    d = effect[effect["subarea"] == "domain"].iloc[0]
    print(f"\nDomain, in % of the releases: {d['recruits_in_both_pct']:.2f} "
          f"recruit in both runs, {d['only_without_transport_pct']:.2f} only "
          f"without transport, {d['only_with_transport_pct']:.2f} only with "
          "transport")


if __name__ == "__main__":
    main()
