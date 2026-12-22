"""
Figure 3, summary: the share of each outcome by spawning date, for the
domain and per release subarea, from data/outcome_counts.nc.

Definitions:

    curve         particles of one outcome as a share of the subarea's own
                  releases, per spawning date: the mean over the 32
                  spawning years of the rate of each cohort
    season mean   mean of the curve over the 120 spawning dates that exist
                  in every year (22 October to 18 February)
    recruits      the two classes of larvae ready for winter together:
                  their share of the releases is winter readiness
    window        the run of consecutive dates around the peak of the curve
                  of winter readiness on which that curve is at or above
                  90% of the peak
    before,       the spawning dates before the window, of the window and
    inside,       after it; the share of an outcome over one of them is the
    after         mean of its curve over those dates

The domain is the sum over the release subareas, with the particles
released outside every subarea.

The nine outcomes of the dataset are kept apart in the tables. Two sums
are added: the larvae ready for winter (`recruits`), and M6 with the
censored particles, which the figure draws as one outcome (a censored
particle met no sea-ice advance while it was tracked either; its sea ice
was rising at the end).

Three tables are written, in % of the releases:

    data/outcome_curves.csv        the curves, one row per spawning date
                                   and one column per subarea and outcome
    data/outcome_composition.csv   the season means, one row per subarea
                                   and for the domain
    data/window_composition.csv    one row per subarea (and the domain) and
                                   period (before, inside, after): the
                                   dates of the period and the share of
                                   each outcome over them. A period with no
                                   date has no row.

The window is a convention, and its dates depend on the closing date of
the detection of the sea-ice advance, which is later for the late cohorts.
So does the share of M6 by spawning date: an early cohort is tracked for
fewer days after 1 April, and an advance that comes later is not seen.

Input:   data/outcome_counts.nc   (aggregate.py)
Outputs: data/outcome_curves.csv, data/outcome_composition.csv,
         data/window_composition.csv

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

# The two sums added to the nine outcomes of the dataset.
SUMS = {
    "recruits": ["recruit_on_shelf_slope", "recruit_off_shelf_slope"],
    "M6_and_censored": ["M6_overwintering_habitat", "censored"],
}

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


def mean_curve(particles, releases, has_data):
    """
    Mean over the years of particles / releases, per spawning day, as a
    fraction, over the common spawning dates. A cohort that released
    nothing in the subarea does not count.

    particles, releases : (year, spawning_day); has_data : same, bool.
    """
    ok = has_data & (releases > 0)
    rate = np.where(ok, particles / np.maximum(releases, 1), np.nan)
    n_years = ok.sum(axis=0)
    with np.errstate(invalid="ignore"):
        curve = np.where(n_years > 0,
                         np.nansum(rate, axis=0) / np.maximum(n_years, 1), np.nan)
    return curve[:N_COMMON_DAYS]


def window(curve):
    """
    (first, last) spawning day of the run of consecutive dates around the
    peak of the curve on which it is at or above 90% of the peak; None if
    the curve has no value or is zero everywhere.
    """
    if not np.isfinite(curve).any() or np.nanmax(curve) <= 0:
        return None
    peak = int(np.nanargmax(curve))
    with np.errstate(invalid="ignore"):
        above = curve >= SHARE_OF_PEAK * curve[peak]
    first = last = peak
    while first > 0 and above[first - 1]:
        first -= 1
    while last < curve.size - 1 and above[last + 1]:
        last += 1
    return first, last


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--counts", default=str(HERE / "data" / "outcome_counts.nc"))
    ap.add_argument("--out-dir", default=str(HERE / "data"))
    args = ap.parse_args()

    with xr.open_dataset(args.counts) as ds:
        has_data = ds["has_data"].values
        names = [str(v) for v in ds["release_subarea"].values]
        outcomes = [str(v) for v in ds["outcome"].values]
        counts = ds["counts"].values.astype(np.int64)   # year, day, subarea, outcome
    for members in SUMS.values():
        for member in members:
            if member not in outcomes:
                raise ValueError(f"{args.counts}: no outcome {member!r}")
    columns = outcomes + list(SUMS)

    curves = {"spawning_day": np.arange(N_COMMON_DAYS),
              "spawning_date": [date_label(k) for k in range(N_COMMON_DAYS)]}
    composition, periods = [], []
    for name, k in [(n, i) for i, n in enumerate(names)] + [("domain", None)]:
        own = counts.sum(axis=2) if k is None else counts[:, :, k]   # year, day, outcome
        releases = own.sum(axis=2)
        curve = {outcome: 100 * mean_curve(own[:, :, i], releases, has_data)
                 for i, outcome in enumerate(outcomes)}
        for total, members in SUMS.items():
            particles = sum(own[:, :, outcomes.index(m)] for m in members)
            curve[total] = 100 * mean_curve(particles, releases, has_data)
        for column in columns:
            curves[f"{name}_{column}"] = curve[column]
        head = {"subarea": name, "name": SUBAREA_NAMES.get(name, name)}
        if not np.isfinite(curve["recruits"]).any():
            continue

        # Season means.
        row = dict(head)
        row["releases_per_cohort"] = float(releases[has_data].mean())
        for column in columns:
            row[f"{column}_pct"] = float(np.nanmean(curve[column]))
        composition.append(row)

        # Before, inside and after the window of winter readiness.
        found = window(curve["recruits"])
        if found is None:
            continue
        first, last = found
        for period, (start, stop) in (("before", (0, first - 1)),
                                      ("inside", (first, last)),
                                      ("after", (last + 1, N_COMMON_DAYS - 1))):
            if stop < start:
                continue
            row = dict(head)
            row.update({
                "window_first_date": date_label(first),
                "window_last_date": date_label(last),
                "period": period,
                "first_date": date_label(start),
                "last_date": date_label(stop),
                "days": stop - start + 1})
            for column in columns:
                row[f"{column}_pct"] = float(np.nanmean(curve[column][start:stop + 1]))
            periods.append(row)

    composition, periods = pd.DataFrame(composition), pd.DataFrame(periods)
    out = Path(args.out_dir)
    out.mkdir(parents=True, exist_ok=True)
    for table, filename in ((pd.DataFrame(curves), "outcome_curves.csv"),
                            (composition, "outcome_composition.csv"),
                            (periods, "window_composition.csv")):
        table.to_csv(out / filename, index=False, float_format="%.4f")
        print(f"Wrote {out / filename}")

    short = {"recruits": "recruits", "M1_spawning_under_ice": "M1",
             "M3_cold_sensitivity": "M3", "M4_calyptopis_starvation": "M4",
             "M5_overwintering_stage": "M5", "M6_and_censored": "M6+cens.",
             "exited_domain": "exited"}
    print(f"\n{int(has_data.sum())} cohorts. Season means, in % of the "
          "subarea's own releases")
    print(f"{'':8s} " + " ".join(f"{label:>9s}" for label in short.values()))
    for _, r in composition.iterrows():
        print(f"{r['subarea']:8s} "
              + " ".join(f"{r[f'{column}_pct']:9.2f}" for column in short))


if __name__ == "__main__":
    main()
