"""
Threshold variants, summary: what one changed parameter of the
classification does to winter readiness, to the ranking of the subareas,
to the window of each subarea and to what limits it, from
data/variant_counts.nc.

Winter readiness is the share of the simulated larvae that are ready for
winter: those that no rule of the classification removes (the first two
outcomes of the dataset, whose names keep its word `recruit`). The winter
under sea ice is not simulated, so it is not recruitment.

Definitions, for each variant:

    curve         particles of one outcome as a share of the subarea's own
                  releases, per spawning date: the mean over the 32
                  spawning years of the rate of each cohort
    season mean   mean of the curve over the 120 spawning dates that exist
                  in every year (22 October to 18 February)
    winter        season mean of the curve of the larvae ready for winter,
    readiness     the two locations together
    change        winter readiness under the variant minus winter
                  readiness at the baseline, in points
    rank          place of the subarea among the eight, by winter
                  readiness (1 is the highest)
    main limit    the outcome with the largest season mean among those
                  that remove a larva: M1, M3, M4, M5, M6 with the censored
                  particles, or the exit from the domain
    window        the run of consecutive dates around the peak of the curve
                  of winter readiness on which that curve is at or above
                  90% of the peak
    shift         first (or last) date of the window under the variant
                  minus that of the baseline, in days: positive is later
    overlap       the window under the variant and that of the baseline
                  share at least one date

The domain is the sum over the release subareas, with the particles
released outside every subarea.

A window is quoted where the baseline curve peaks before the last
simulated spawning date and at 1% or more: 88.3, 48.1, 48.2, 48.4, 48.6S
and the domain. The windows of the other subareas are in the tables, but
they do not enter the two columns of data/variants.csv that sum up the
windows: the curve of 48.3 and 48.6N is still rising on the last date,
and that of 48.5 stays below 1%.

Three tables are written, in % of the releases unless the name of the
column says otherwise:

    data/variant_summary.csv     one row per variant and subarea (and the
                                 domain): winter readiness, its change,
                                 the on-shelf/slope part and the
                                 off-shelf/slope share of the larvae ready
                                 for winter, the rank, the season mean of
                                 each outcome that removes a larva, the
                                 main limit, the window, its shifts and
                                 its overlap with the baseline
    data/variants.csv            one row per variant: the domain, winter
                                 readiness of each subarea, and whether
                                 the ranking, the main limits and the
                                 quoted windows are those of the baseline
    data/parameter_summary.csv   one row per parameter and subarea (and
                                 the domain), over the variants of that
                                 parameter, and over all 29 variants
                                 (parameter "all"): the range of winter
                                 readiness and of the two shifts of the
                                 window, whether every window overlaps
                                 that of the baseline, whether the rank
                                 never changes, and the main limits met

Input:   data/variant_counts.nc   (aggregate.py)
Outputs: data/variant_summary.csv, data/variants.csv,
         data/parameter_summary.csv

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
QUOTED_PEAK_PCT = 1.0       # a window is quoted from this peak upwards

READY = ["recruit_on_shelf_slope", "recruit_off_shelf_slope"]

# The outcomes that remove a larva, M6 counted with the censored particles
# (no sea-ice advance while the particle is tracked, in both).
LIMITS = {
    "M1_spawning_under_ice": ["M1_spawning_under_ice"],
    "M3_cold_sensitivity": ["M3_cold_sensitivity"],
    "M4_calyptopis_starvation": ["M4_calyptopis_starvation"],
    "M5_overwintering_stage": ["M5_overwintering_stage"],
    "M6_and_censored": ["M6_overwintering_habitat", "censored"],
    "exited_domain": ["exited_domain"],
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
    (first, last, peak) spawning day of the run of consecutive dates around
    the peak of the curve on which it is at or above 90% of the peak; None
    if the curve has no value or is zero everywhere.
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
    return first, last, peak


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--counts", default=str(HERE / "data" / "variant_counts.nc"))
    ap.add_argument("--out-dir", default=str(HERE / "data"))
    args = ap.parse_args()

    with xr.open_dataset(args.counts) as ds:
        has_data = ds["has_data"].values
        variants = [str(v) for v in ds["variant"].values]
        parameters = [str(v) for v in ds["parameter"].values]
        values = [str(v) for v in ds["value"].values]
        baseline_values = [str(v) for v in ds["baseline_value"].values]
        names = [str(v) for v in ds["release_subarea"].values]
        outcomes = [str(v) for v in ds["outcome"].values]
        # variant, year, day, subarea, outcome
        counts = ds["counts"].values.astype(np.int64)
    if variants[0] != "baseline" or len(set(variants)) != len(variants):
        raise ValueError(f"{args.counts}: the baseline must be the first "
                         "variant, and no variant twice")
    for member in READY + [m for members in LIMITS.values() for m in members]:
        if member not in outcomes:
            raise ValueError(f"{args.counts}: no outcome {member!r}")
    subareas = [n for n in names if n in SUBAREA_NAMES]      # not "outside"
    if len(subareas) != 8:
        raise ValueError(f"{args.counts}: the eight subareas are not there")
    index = {o: i for i, o in enumerate(outcomes)}

    # Every variant and subarea: season means and the window.
    rows = []
    for v, variant in enumerate(variants):
        for name in subareas + ["domain"]:
            own = (counts[v].sum(axis=2) if name == "domain"
                   else counts[v][:, :, names.index(name)])    # year, day, outcome
            releases = own.sum(axis=2)

            def curve(members):
                particles = sum(own[:, :, index[m]] for m in members)
                return 100 * mean_curve(particles, releases, has_data)

            ready, on_shelf = curve(READY), curve(READY[:1])
            row = {"variant": variant, "parameter": parameters[v],
                   "value": values[v], "baseline_value": baseline_values[v],
                   "subarea": name, "name": SUBAREA_NAMES[name]}
            if not np.isfinite(ready).any():
                raise ValueError(f"{args.counts}: no release in {name}")
            row["winter_readiness_pct"] = float(np.nanmean(ready))
            row["on_shelf_slope_pct"] = float(np.nanmean(on_shelf))
            row["off_shelf_slope_share_pct"] = (
                100 * (1 - row["on_shelf_slope_pct"] / row["winter_readiness_pct"])
                if row["winter_readiness_pct"] > 0 else np.nan)
            limits = {limit: float(np.nanmean(curve(members)))
                      for limit, members in LIMITS.items()}
            for limit, share in limits.items():
                row[f"{limit}_pct"] = share
            row["main_limit"] = max(limits, key=limits.get)
            found = window(ready)
            row["_window"] = found
            row["_peak_pct"] = float(np.nanmax(ready))
            rows.append(row)
    table = pd.DataFrame(rows)

    # Against the baseline: change, rank, shifts of the window.
    base = table[table["variant"] == "baseline"].set_index("subarea")
    table["change_points"] = (table["winter_readiness_pct"].values
                              - base.loc[table["subarea"], "winter_readiness_pct"].values)
    table["rank"] = np.nan
    for variant in variants:
        own = (table["variant"] == variant) & (table["subarea"] != "domain")
        table.loc[own, "rank"] = table.loc[own, "winter_readiness_pct"].rank(
            ascending=False, method="min")
    for column in ("window_first_date", "window_last_date"):
        table[column] = ""
    for column in ("window_days", "window_first_shift_days",
                   "window_last_shift_days"):
        table[column] = np.nan
    table["window_overlaps_baseline"] = False
    for k, row in table.iterrows():
        found, reference = row["_window"], base.loc[row["subarea"], "_window"]
        if found is None:
            continue
        table.loc[k, "window_first_date"] = date_label(found[0])
        table.loc[k, "window_last_date"] = date_label(found[1])
        table.loc[k, "window_days"] = found[1] - found[0] + 1
        if reference is None:
            continue
        table.loc[k, "window_first_shift_days"] = found[0] - reference[0]
        table.loc[k, "window_last_shift_days"] = found[1] - reference[1]
        table.loc[k, "window_overlaps_baseline"] = not (
            found[1] < reference[0] or found[0] > reference[1])
    # Where the paper quotes a window: the baseline curve peaks before the
    # last simulated date, at 1% or more.
    quoted = [name for name in subareas + ["domain"]
              if base.loc[name, "_window"] is not None
              and base.loc[name, "_window"][2] < N_COMMON_DAYS - 1
              and base.loc[name, "_peak_pct"] >= QUOTED_PEAK_PCT]
    table["window_quoted"] = table["subarea"].isin(quoted)
    for column in ("rank", "window_days", "window_first_shift_days",
                   "window_last_shift_days"):
        table[column] = table[column].astype("Int64")
    limit_columns = [f"{limit}_pct" for limit in LIMITS]
    table = table[["variant", "parameter", "value", "baseline_value", "subarea",
                   "name", "winter_readiness_pct", "change_points",
                   "on_shelf_slope_pct", "off_shelf_slope_share_pct", "rank",
                   *limit_columns, "main_limit", "window_quoted",
                   "window_first_date", "window_last_date", "window_days",
                   "window_first_shift_days", "window_last_shift_days",
                   "window_overlaps_baseline"]]

    # One row per variant.
    base = table[table["variant"] == "baseline"].set_index("subarea")
    base_ranking = list(base.loc[subareas, "rank"])
    wide = []
    for v, variant in enumerate(variants):
        own = table[table["variant"] == variant].set_index("subarea")
        ranking = own.loc[subareas].sort_values("rank").index
        changed = [f"{name}: {own.loc[name, 'main_limit']}"
                   for name in subareas + ["domain"]
                   if own.loc[name, "main_limit"] != base.loc[name, "main_limit"]]
        shifts = own.loc[quoted, ["window_first_shift_days",
                                  "window_last_shift_days"]].abs()
        row = {"variant": variant, "parameter": parameters[v],
               "baseline_value": baseline_values[v], "value": values[v],
               "domain_winter_readiness_pct": own.loc["domain", "winter_readiness_pct"],
               "domain_change_points": own.loc["domain", "change_points"],
               "domain_off_shelf_slope_share_pct":
                   own.loc["domain", "off_shelf_slope_share_pct"]}
        for name in subareas:
            row[f"{name}_winter_readiness_pct"] = own.loc[name, "winter_readiness_pct"]
        row.update({
            "ranking": " ".join(ranking),
            "same_ranking": list(own.loc[subareas, "rank"]) == base_ranking,
            "same_main_limits": not changed,
            "main_limit_changes": "; ".join(changed),
            "quoted_windows_overlap_baseline":
                bool(own.loc[quoted, "window_overlaps_baseline"].all()),
            "largest_shift_of_a_quoted_window_days": int(shifts.values.max()),
        })
        wide.append(row)
    wide = pd.DataFrame(wide)

    # One row per parameter and subarea, over the variants of the parameter.
    groups = [(p, [variant for variant, q in zip(variants, parameters) if q == p])
              for p in dict.fromkeys(parameters[1:])]
    groups.append(("all", variants[1:]))
    known = dict(zip(parameters, baseline_values))
    ranges = []
    for parameter, members in groups:
        part = table[table["variant"].isin(members)]
        for name in subareas + ["domain"]:
            own = part[part["subarea"] == name]
            ranges.append({
                "parameter": parameter,
                "baseline_value": known.get(parameter, ""),
                "values": " ".join(own["value"]) if parameter != "all" else "",
                "variants": len(own),
                "subarea": name, "name": SUBAREA_NAMES[name],
                "baseline_winter_readiness_pct": base.loc[name, "winter_readiness_pct"],
                "winter_readiness_min_pct": own["winter_readiness_pct"].min(),
                "winter_readiness_max_pct": own["winter_readiness_pct"].max(),
                "change_min_points": own["change_points"].min(),
                "change_max_points": own["change_points"].max(),
                "same_rank": (bool((own["rank"] == base.loc[name, "rank"]).all())
                              if name != "domain" else ""),
                "main_limits": " ".join(dict.fromkeys(
                    [base.loc[name, "main_limit"], *own["main_limit"]])),
                "window_quoted": name in quoted,
                "baseline_window_first_date": base.loc[name, "window_first_date"],
                "baseline_window_last_date": base.loc[name, "window_last_date"],
                "window_first_shift_min_days": own["window_first_shift_days"].min(),
                "window_first_shift_max_days": own["window_first_shift_days"].max(),
                "window_last_shift_min_days": own["window_last_shift_days"].min(),
                "window_last_shift_max_days": own["window_last_shift_days"].max(),
                "windows_overlap_baseline":
                    bool(own["window_overlaps_baseline"].all()),
            })
    ranges = pd.DataFrame(ranges)

    out = Path(args.out_dir)
    out.mkdir(parents=True, exist_ok=True)
    for frame, filename in ((table, "variant_summary.csv"),
                            (wide, "variants.csv"),
                            (ranges, "parameter_summary.csv")):
        frame.to_csv(out / filename, index=False, float_format="%.4f")
        print(f"Wrote {out / filename}")

    print(f"\n{int(has_data.sum())} cohorts, {len(variants) - 1} variants and "
          "the baseline. Winter readiness, season means in % of the releases")
    print(f"{'':24s} {'domain':>7s} " + " ".join(f"{n:>6s}" for n in subareas)
          + "  ranking")
    for _, r in wide.iterrows():
        print(f"{r['variant']:24s} {r['domain_winter_readiness_pct']:7.2f} "
              + " ".join(f"{r[f'{n}_winter_readiness_pct']:6.2f}" for n in subareas)
              + ("  same" if r["same_ranking"] else f"  {r['ranking']}"))
    others = wide.iloc[1:]
    print(f"\nRanking of the baseline: {wide['ranking'].iloc[0]}")
    print(f"Variants with the ranking of the baseline: "
          f"{int(others['same_ranking'].sum())} of {len(others)}")
    print(f"Variants with the main limits of the baseline: "
          f"{int(others['same_main_limits'].sum())} of {len(others)}")
    for _, r in others[~others["same_main_limits"]].iterrows():
        print(f"  {r['variant']}: {r['main_limit_changes']}")
    print(f"Windows quoted: {' '.join(quoted)}")
    print(f"Variants whose quoted windows all overlap those of the baseline: "
          f"{int(others['quoted_windows_overlap_baseline'].sum())} of {len(others)}")
    print("Largest shifts of a quoted window, in days (first date, last date)")
    every = ranges[ranges["window_quoted"]]
    for parameter, _ in groups:
        own = every[every["parameter"] == parameter]
        print(f"  {parameter:18s} {own['window_first_shift_min_days'].min():+4.0f} "
              f"to {own['window_first_shift_max_days'].max():+4.0f}, "
              f"{own['window_last_shift_min_days'].min():+4.0f} "
              f"to {own['window_last_shift_max_days'].max():+4.0f}")


if __name__ == "__main__":
    main()
