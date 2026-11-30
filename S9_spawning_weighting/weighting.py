"""
S9: recruitment potential weighted by when krill spawn, from the counts of
F2_phenology_curve.

Two quantities, under two names:

    per-egg potential          recruits as a share of the eggs spawned on
                               a date: the curve of F2, which gives every
                               spawning date the same number of eggs
    spawning-weighted          that curve times the share of the season's
    contribution               eggs spawned on each date

Particles do not interact, so weighting the curve afterwards is the same
as releasing particles in proportion to spawning.

Spawning intensity. Spiridonov (1995, Polar Biology 15, 161-174) gives,
from larval stage compositions corrected with adult maturity stages, a
start and a duration of spawning per type of region, not a distribution.
TIMING below turns his abstract into a family of curves per type of
region: three starts, three durations, and two shapes (a bell, sin2 from
the start to the end, and a flat season). ASSIGNMENT gives each subarea a
type of region. Both are PROVISIONAL: they rest on the abstract alone,
which dates the start for two types only and gives no date of maximum
spawning; the dates marked "assumed" are ours. Replace them from the paper
itself.

What is not simulated. Spawning dates run from 22 October to 18 February.
Eggs spawned later have no curve to be weighted with, so three numbers are
given for each member of the family:

    coverage         share of the season's eggs spawned on simulated dates
    weighted         mean per-egg potential of those eggs
    contribution     coverage times weighted: recruits per egg of the
                     whole season if the eggs spawned after 18 February
                     gave none, a lower bound

The domain value gives every release cell the same number of eggs and
each subarea its own timing: the spawning stock is not known per subarea.

Input:   ../F2_phenology_curve/data/outcome_counts.nc
Outputs: data/spawning_weighted.csv           every subarea, reading and
                                              member of the family
         data/spawning_weighted_summary.csv   per subarea and reading: the
                                              unweighted season mean, the
                                              central member, and the
                                              range over the family
         data/spawning_curves.csv             by date, per subarea: the
                                              central spawning intensity,
                                              the per-egg potential and
                                              their product (both classes)

Usage:
    python weighting.py
"""

from __future__ import annotations

import argparse
import datetime as dt
import itertools
from pathlib import Path

import numpy as np
import pandas as pd
import xarray as xr

import common

# Start (MM-DD: early, central, late) and duration (days: short, central,
# long) of spawning per type of region, from the abstract of Spiridonov
# (1995).
TIMING = {
    # "early start (late November-early December) and usually long
    # duration (3-3.5 months)"
    "acc_southern_boundary": {"start": ("11-20", "12-01", "12-10"),
                              "duration": (90, 98, 105)},
    # "timing of start may vary by 1-1.5 months, the duration is about 3
    # months". The central start is assumed.
    "bransfield_palmer": {"start": ("12-01", "12-20", "01-10"),
                          "duration": (80, 90, 100)},
    # "late start (late December-January), long duration"; the duration is
    # taken as that of the first type.
    "bellingshausen": {"start": ("12-20", "01-01", "01-15"),
                       "duration": (90, 98, 105)},
    # "start of spawning is delayed and its duration is very short (about
    # 1.5 months)". The start is assumed.
    "weddell_lazarev": {"start": ("12-20", "01-05", "01-20"),
                        "duration": (40, 45, 50)},
}

# Type of region of each subarea: ours, to confirm with the paper.
ASSIGNMENT = {
    "88.3": "bellingshausen",
    "48.1": "bransfield_palmer",
    "48.2": "acc_southern_boundary",
    "48.3": "acc_southern_boundary",
    "48.4": "acc_southern_boundary",
    "48.5": "weddell_lazarev",
    "48.6N": "acc_southern_boundary",
    "48.6S": "weddell_lazarev",
}

SHAPES = ("bell", "flat")
CENTRAL = (1, 1, "bell")           # index of start, index of duration, shape
N_AXIS = 240                       # days from 22 October, to cover late seasons
READINGS = ("on_shelf_slope", "both_classes")


def day_of(text: str) -> int:
    """Spawning day (0 = 22 October) of a date MM-DD of the season."""
    month, day = (int(p) for p in text.split("-"))
    year = 2001 if month >= 7 else 2002
    return (dt.date(year, month, day) - dt.date(2001, *common.FIRST_SPAWNING)).days


def intensity(start: int, duration: int, shape: str) -> np.ndarray:
    """
    Share of the season's eggs spawned on each day of the axis: a season of
    `duration` days from day `start`, as a bell (sin2) or flat. Sums to 1.
    """
    t = np.arange(N_AXIS, dtype=np.float64)
    inside = (t >= start) & (t < start + duration)
    if start < 0 or start + duration > N_AXIS:
        raise ValueError("the spawning season leaves the axis")
    if shape == "bell":
        w = np.where(inside, np.sin(np.pi * (t - start + 0.5) / duration) ** 2, 0.0)
    elif shape == "flat":
        w = inside.astype(np.float64)
    else:
        raise ValueError(f"unknown shape {shape!r}")
    return w / w.sum()


def family(region: str):
    """(start index, duration index, shape, intensity) of every member."""
    timing = TIMING[region]
    for i, j, shape in itertools.product(range(3), range(3), SHAPES):
        yield i, j, shape, intensity(day_of(timing["start"][i]),
                                     timing["duration"][j], shape)


def weigh(curve: np.ndarray, w: np.ndarray) -> dict:
    """Coverage, weighted potential and contribution, in %; the peak of the product."""
    days = common.N_COMMON_DAYS
    covered = float(w[:days].sum())
    product = w[:days] * np.nan_to_num(curve[:days])
    weighted = float(product.sum() / covered) if covered > 0 else np.nan
    return {"coverage_pct": 100 * covered,
            "weighted_pct": 100 * weighted,
            "contribution_pct": 100 * float(product.sum()),
            "contribution_peak_date": (common.date_label(int(product.argmax()))
                                       if product.max() > 0 else "")}


def main() -> None:
    here = Path(__file__).resolve().parent
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--counts", default=str(
        here.parent / "F2_phenology_curve" / "data" / "outcome_counts.nc"))
    ap.add_argument("--out-dir", default=str(here / "data"))
    args = ap.parse_args()

    with xr.open_dataset(args.counts) as ds:
        counts = ds["counts"].values
        has_data = ds["has_data"].values
        labels = [str(v) for v in ds["outcome"].values]
        names = [str(v) for v in ds["release_subarea"].values]
    on, off = labels.index(common.RECRUIT_ON), labels.index(common.RECRUIT_OFF)
    recruits = {"on_shelf_slope": counts[..., on],
                "both_classes": counts[..., on] + counts[..., off]}
    releases = counts.sum(axis=3)
    domain_releases = releases.sum(axis=2)
    days = common.N_COMMON_DAYS

    # Per-egg potential of each subarea, and its share of the domain's eggs.
    potential = {}
    share = {}
    for k, name in enumerate(names):
        if name not in ASSIGNMENT:
            continue
        for reading in READINGS:
            potential[name, reading], _ = common.mean_curve(
                recruits[reading][:, :, k], releases[:, :, k], has_data)
        part, _ = common.mean_curve(releases[:, :, k], domain_releases, has_data)
        share[name] = float(np.nanmean(part[:days]))

    rows, curves = [], {"spawning_day": np.arange(N_AXIS),
                        "spawning_date": [common.date_label(k)
                                          for k in range(N_AXIS)],
                        "simulated": np.arange(N_AXIS) < days}
    domain = {reading: {} for reading in READINGS}
    for name, region in ASSIGNMENT.items():
        if (name, "both_classes") not in potential:
            continue
        for i, j, shape, w in family(region):
            for reading in READINGS:
                row = {"subarea": name, "region_type": region,
                       "reading": reading,
                       "start": TIMING[region]["start"][i],
                       "duration_days": TIMING[region]["duration"][j],
                       "shape": shape, "central": (i, j, shape) == CENTRAL,
                       **weigh(potential[name, reading], w)}
                rows.append(row)
                # Domain: every cell the same number of eggs.
                key = (i, j, shape)
                total = domain[reading].setdefault(key, np.zeros(2))
                total += share[name] * np.array([row["coverage_pct"],
                                                 row["contribution_pct"]])
            if (i, j, shape) == CENTRAL:
                curve = np.full(N_AXIS, np.nan)
                curve[:days] = 100 * potential[name, "both_classes"][:days]
                curves[f"{name}_spawning_share_pct"] = 100 * w
                curves[f"{name}_per_egg_potential_pct"] = curve
                curves[f"{name}_contribution_pct"] = curve * w
    for reading in READINGS:
        for (i, j, shape), (coverage, contribution) in domain[reading].items():
            rows.append({
                "subarea": "domain", "region_type": "each subarea its own",
                "reading": reading, "start": ("early", "central", "late")[i],
                "duration_days": ("short", "central", "long")[j],
                "shape": shape, "central": (i, j, shape) == CENTRAL,
                "coverage_pct": coverage,
                "weighted_pct": 100 * contribution / coverage if coverage > 0
                else np.nan,
                "contribution_pct": contribution,
                "contribution_peak_date": ""})
    table = pd.DataFrame(rows)

    # Summary: unweighted season mean, central member, range of the family.
    summary = []
    for (name, reading), part in table.groupby(["subarea", "reading"], sort=False):
        central = part[part["central"]].iloc[0]
        if name == "domain":
            unweighted = 100 * sum(
                share[s] * float(np.nanmean(potential[s, reading][:days]))
                for s in share) / sum(share.values())
        else:
            unweighted = 100 * float(np.nanmean(potential[name, reading][:days]))
        summary.append({
            "subarea": name, "region_type": central["region_type"],
            "reading": reading, "unweighted_season_mean_pct": unweighted,
            "weighted_central_pct": central["weighted_pct"],
            "weighted_lowest_pct": part["weighted_pct"].min(),
            "weighted_highest_pct": part["weighted_pct"].max(),
            "coverage_central_pct": central["coverage_pct"],
            "coverage_lowest_pct": part["coverage_pct"].min(),
            "coverage_highest_pct": part["coverage_pct"].max(),
            "contribution_central_pct": central["contribution_pct"],
            "contribution_peak_date_central": central["contribution_peak_date"]})
    summary = pd.DataFrame(summary)

    out = Path(args.out_dir)
    out.mkdir(parents=True, exist_ok=True)
    table.to_csv(out / "spawning_weighted.csv", index=False, float_format="%.4f")
    summary.to_csv(out / "spawning_weighted_summary.csv", index=False,
                   float_format="%.4f")
    pd.DataFrame(curves).to_csv(out / "spawning_curves.csv", index=False,
                                float_format="%.5f")
    print(f"Wrote spawning_weighted.csv, spawning_weighted_summary.csv and "
          f"spawning_curves.csv in {out}")

    for reading in READINGS:
        print(f"\n{reading.replace('_', ' ')}: per-egg potential, in % of the "
              "eggs; coverage is the share of the season's eggs spawned on "
              "simulated dates")
        print(f"  {'':8s} {'region type':22s} {'unweighted':>10s} "
              f"{'weighted (range)':>24s} {'coverage (range)':>22s} "
              f"{'contribution':>13s}")
        for _, r in summary[summary["reading"] == reading].iterrows():
            weighted = (f"{r['weighted_central_pct']:6.2f} "
                        f"({r['weighted_lowest_pct']:.2f}-"
                        f"{r['weighted_highest_pct']:.2f})")
            coverage = (f"{r['coverage_central_pct']:4.0f}% "
                        f"({r['coverage_lowest_pct']:.0f}-"
                        f"{r['coverage_highest_pct']:.0f})")
            print(f"  {r['subarea']:8s} {r['region_type']:22s} "
                  f"{r['unweighted_season_mean_pct']:10.2f} {weighted:>24s} "
                  f"{coverage:>22s} {r['contribution_central_pct']:13.2f}")


if __name__ == "__main__":
    main()
