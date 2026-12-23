"""
Closing dates, summary: the window of winter readiness of each subarea
under a common closing date of the search for the sea-ice advance, for
every closing date from 3 June to 30 September, from
data/closing_date_counts.nc.

The search for the advance opens on 1 April for every cohort and ends with
its tracking: on 3 June for the first cohort and on 30 September for the
last one. An early cohort is searched for fewer days, so fewer of its
larvae meet an advance: winter readiness is underestimated for the early
spawning dates, and M6 is overestimated. With a common closing date, the
search ends on the same date for every cohort. This takes advances away
from the late cohorts and gives none to the early ones: it is a bound on
the effect, not a correction.

Definitions:

    closing date    an advance that comes after it is no advance: a larva
                    ready for winter or M5 with a later advance is counted
                    as M6. On 30 September no advance is later: the
                    outcomes are those of the dataset (as computed). On
                    3 June the search has the same length for every cohort
                    (equal search), but for the first cohorts of a season
                    by a few days (README)
    curve           particles as a share of the subarea's own releases, per
                    spawning date: the mean over the 32 spawning years of
                    the rate of each cohort
    season mean     mean of the curve over the 120 spawning dates that
                    exist in every year (22 October to 18 February)
    winter          the share of the releases that are ready for winter
    readiness       (the two outcomes of larvae ready for winter together)
    M6 and          the two outcomes with no sea-ice advance together, with
    censored        the particles whose advance comes after the closing
                    date
    reclassified    the particles whose advance comes after the closing
                    date, as a share of the releases
    window          the run of consecutive dates around the peak of the
                    curve of winter readiness on which that curve is at or
                    above 90% of the peak
    common dates    the spawning dates that are in the window under every
                    closing date
    rank            of the subarea among the eight subareas, by the season
                    mean of winter readiness; 1 is the highest

The domain is the sum over the release subareas, with the particles
released outside every subarea.

Two tables are written, in % of the releases:

    data/windows.csv           one row per subarea and for the domain: the
                               window as computed and with an equal search,
                               the earliest and latest date on which the
                               window opens and ends under all closing
                               dates, the common dates, and the rank
    data/by_closing_date.csv   one row per closing date and subarea (and
                               the domain): season mean, peak and window of
                               winter readiness, the curve on the last
                               spawning date as a share of its peak, M6
                               with the censored (season mean, first and
                               last spawning date), the reclassified
                               particles, and the rank

Input:   data/closing_date_counts.nc   (aggregate.py)
Outputs: data/windows.csv, data/by_closing_date.csv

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

READY = ["recruit_on_shelf_slope", "recruit_off_shelf_slope"]
M6_AND_CENSORED = ["M6_overwintering_habitat", "censored"]

# The subareas that are ranked: all but "outside".
NOT_RANKED = ["outside", "domain"]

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
    ap.add_argument("--counts", default=str(HERE / "data" / "closing_date_counts.nc"))
    ap.add_argument("--out-dir", default=str(HERE / "data"))
    args = ap.parse_args()

    with xr.open_dataset(args.counts) as ds:
        has_data = ds["has_data"].values
        names = [str(v) for v in ds["release_subarea"].values]
        outcomes = [str(v) for v in ds["outcome"].values]
        at_advance = [str(v) for v in ds["outcome_at_advance"].values]
        closing_dates = [str(v) for v in ds["advance_date"].values]
        counts = ds["counts"].values.astype(np.int64)    # year, day, subarea, outcome
        # year, day, subarea, outcome at advance, advance date
        advance_counts = ds["advance_counts"].values.astype(np.int64)
    for member in READY + M6_AND_CENSORED:
        if member not in outcomes:
            raise ValueError(f"{args.counts}: no outcome {member!r}")
    for member in READY:
        if member not in at_advance:
            raise ValueError(f"{args.counts}: {member!r} is not among the "
                             "outcomes decided at the advance")
    for k, member in enumerate(at_advance):
        if not np.array_equal(advance_counts[:, :, :, k].sum(axis=3),
                              counts[:, :, :, outcomes.index(member)]):
            raise ValueError(f"{args.counts}: the advance dates of {member} "
                             "do not sum to its particles")
    n_closing = len(closing_dates)
    equal_search, as_computed = 0, n_closing - 1
    ready_at_advance = [at_advance.index(m) for m in READY]
    subareas = [(n, i) for i, n in enumerate(names)] + [("domain", None)]

    # The stored outcomes, summed where the tables need a sum.
    ready = sum(counts[..., outcomes.index(m)] for m in READY)       # year, day, subarea
    m6 = sum(counts[..., outcomes.index(m)] for m in M6_AND_CENSORED)
    releases = counts.sum(axis=3)

    # ----------------------------------------------------------------------
    # One row per closing date and subarea
    # ----------------------------------------------------------------------
    rows = []
    for c, closing_date in enumerate(closing_dates):
        # The particles whose advance comes after the closing date.
        late = advance_counts[..., c + 1:].sum(axis=4)                # year, day, subarea, outcome at advance
        late_ready = late[..., ready_at_advance].sum(axis=3)
        late_all = late.sum(axis=3)
        for name, k in subareas:
            def own(x):
                return x.sum(axis=2) if k is None else x[:, :, k]
            n = own(releases)
            curve = 100 * mean_curve(own(ready) - own(late_ready), n, has_data)
            if not np.isfinite(curve).any():
                continue
            m6_curve = 100 * mean_curve(own(m6) + own(late_all), n, has_data)
            late_curve = 100 * mean_curve(own(late_all), n, has_data)
            row = {"closing_date": closing_date, "subarea": name,
                   "name": SUBAREA_NAMES.get(name, name),
                   "winter_readiness_mean_pct": float(np.nanmean(curve))}
            found = window(curve)
            if found is not None:
                first, last = found
                peak = int(np.nanargmax(curve))
                row.update({
                    "winter_readiness_peak_pct": float(curve[peak]),
                    "peak_date": date_label(peak),
                    "window_first_date": date_label(first),
                    "window_last_date": date_label(last),
                    "window_days": last - first + 1,
                    "last_date_pct_of_peak":
                        float(100 * curve[N_COMMON_DAYS - 1] / curve[peak]),
                    "_first": first, "_last": last})
            row.update({
                "M6_and_censored_mean_pct": float(np.nanmean(m6_curve)),
                "M6_and_censored_first_date_pct": float(m6_curve[0]),
                "M6_and_censored_last_date_pct": float(m6_curve[N_COMMON_DAYS - 1]),
                "reclassified_pct": float(np.nanmean(late_curve))})
            rows.append(row)
    by_closing = pd.DataFrame(rows)

    # The rank of each subarea under each closing date.
    ranked = ~by_closing["subarea"].isin(NOT_RANKED)
    by_closing["rank"] = (
        by_closing[ranked].groupby("closing_date", sort=False)
        ["winter_readiness_mean_pct"].rank(ascending=False, method="first")
        .astype("Int64"))

    # ----------------------------------------------------------------------
    # One row per subarea: the windows under all closing dates
    # ----------------------------------------------------------------------
    rows = []
    for name, _ in subareas:
        own = by_closing[by_closing["subarea"] == name].set_index("closing_date")
        if own.empty:
            continue
        computed, equal = own.loc[closing_dates[as_computed]], own.loc[closing_dates[equal_search]]
        row = {"subarea": name, "name": SUBAREA_NAMES.get(name, name),
               "winter_readiness_mean_pct": computed["winter_readiness_mean_pct"],
               "window_first_date": computed.get("window_first_date"),
               "window_last_date": computed.get("window_last_date"),
               "window_days": computed.get("window_days"),
               "equal_search_mean_pct": equal["winter_readiness_mean_pct"],
               "equal_search_window_first_date": equal.get("window_first_date"),
               "equal_search_window_last_date": equal.get("window_last_date"),
               "equal_search_window_days": equal.get("window_days")}
        # The window under every closing date, if there is one under each.
        if "_first" in own and own["_first"].notna().all() and len(own) == n_closing:
            first, last = own["_first"].astype(int), own["_last"].astype(int)
            common = max(int(last.min()) - int(first.max()) + 1, 0)
            row.update({
                "opening_earliest_date": date_label(first.min()),
                "opening_latest_date": date_label(first.max()),
                "end_earliest_date": date_label(last.min()),
                "end_latest_date": date_label(last.max()),
                "common_first_date": date_label(first.max()) if common else None,
                "common_last_date": date_label(last.min()) if common else None,
                "common_days": common})
        if name not in NOT_RANKED:
            row.update({"rank": computed["rank"], "rank_best": own["rank"].min(),
                        "rank_worst": own["rank"].max()})
        rows.append(row)
    columns = ["subarea", "name", "winter_readiness_mean_pct",
               "window_first_date", "window_last_date", "window_days",
               "equal_search_mean_pct", "equal_search_window_first_date",
               "equal_search_window_last_date", "equal_search_window_days",
               "opening_earliest_date", "opening_latest_date",
               "end_earliest_date", "end_latest_date",
               "common_first_date", "common_last_date", "common_days",
               "rank", "rank_best", "rank_worst"]
    windows = pd.DataFrame(rows).reindex(columns=columns)
    for column in ("window_days", "equal_search_window_days", "common_days",
                   "rank", "rank_best", "rank_worst"):
        windows[column] = windows[column].astype("Int64")

    columns = ["closing_date", "subarea", "name", "winter_readiness_mean_pct",
               "winter_readiness_peak_pct", "peak_date", "window_first_date",
               "window_last_date", "window_days", "last_date_pct_of_peak",
               "M6_and_censored_mean_pct", "M6_and_censored_first_date_pct",
               "M6_and_censored_last_date_pct", "reclassified_pct", "rank"]
    by_closing = by_closing.reindex(columns=columns)
    by_closing["window_days"] = by_closing["window_days"].astype("Int64")

    out = Path(args.out_dir)
    out.mkdir(parents=True, exist_ok=True)
    for table, filename in ((windows, "windows.csv"),
                            (by_closing, "by_closing_date.csv")):
        table.to_csv(out / filename, index=False, float_format="%.4f")
        print(f"Wrote {out / filename}")

    def dates(row, first, last):
        if pd.isna(row[first]):
            return "none"
        return f"{row[first]} to {row[last]}"

    print(f"\n{int(has_data.sum())} cohorts, {n_closing} closing dates from "
          f"{closing_dates[equal_search]} to {closing_dates[as_computed]}. "
          "Window of winter readiness")
    print(f"{'':8s} {'as computed':>28s} {'equal search':>28s} "
          f"{'under every closing date':>28s}")
    for _, r in windows.iterrows():
        print(f"{r['subarea']:8s} "
              f"{dates(r, 'window_first_date', 'window_last_date'):>28s} "
              f"{dates(r, 'equal_search_window_first_date', 'equal_search_window_last_date'):>28s} "
              f"{dates(r, 'common_first_date', 'common_last_date'):>28s}")


if __name__ == "__main__":
    main()
