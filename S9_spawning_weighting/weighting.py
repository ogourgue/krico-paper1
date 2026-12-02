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

Spawning intensity. Spiridonov (1995, Polar Biology 15, 161-174) dates
the start, the end and, for some seasons, the maxima of spawning from
larval stage compositions, corrected with adult maturity stages: ten
seasons from 1975/76 to 1986/87 around the Antarctic Peninsula (his
Figure 2), and single seasons elsewhere (his Figures 4 and 5, Table 4).
His Discussion groups the regions into five types by start and duration.
He gives no distribution of spawning within a season. TIMING below turns
his dates into a family of curves per type of region: three starts, three
durations, and two shapes (a bell, sin2 from the start to the end, and a
flat season). ASSIGNMENT gives each subarea a type of region. The source
of each number is given beside it; what is ours is marked "ours".

Limits to state with any result. The dates of Figure 2 are read from the
drawn bars, to within a few days, and the estimates behind them are
approximate (25 days from the egg to calyptopis I, 13 days per stage after
that, no error given). The seasons are 1975/76 to 1986/87, before the
simulated years. The start moves by one to one and a half months from year
to year, with the retreat of the sea ice: one curve per type of region is
a climatology of it. The shape is ours: where the paper dates a single
maximum, it falls 10 to 35 days after the start (five of six in the first
half of the season), and the long seasons have two or three maxima.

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
It is taken over the eight subareas; the particles released outside every
subarea have no timing.

Sensitivity to the type of region. A subarea of ALTERNATIVES is weighted
again with each other type it could take, every other subarea keeping its
own: its weighted potential, and what the domain value becomes.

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
         data/spawning_type_sensitivity.csv   the subareas of ALTERNATIVES
                                              under each type of region
                                              they could take, with the
                                              domain value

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
# long) of spawning per type of region, from Spiridonov (1995). "Category"
# is one of the five of his Discussion (p. 170); the dates of his Figure 2
# are read from the drawn bars.
TIMING = {
    # Category 1, southern boundary of the ACC: spawning starts early, from
    # late November to early December, and lasts 3 to 3.5 months as a rule.
    # Start: the category for the central date; southern Drake Passage in
    # Figure 2, eight dated starts, from 22 November (1983/84) to 25
    # December (1976/77); Scotia Sea in Figures 4 and 5, from the second third of
    # November to the first third of December. Duration: the category for
    # the central value; Drake Passage in Figure 2, 61 days (1980/81) to
    # 110 days (1981/82).
    "acc_southern_boundary": {"start": ("11-20", "12-01", "12-25"),
                              "duration": (60, 98, 110)},
    # Category 3, Bransfield Strait and Palmer Archipelago: the start moves
    # by 1 to 1.5 months between years and spawning lasts about 3 months.
    # Start: the 22 starts of the Bransfield Strait, the South Shetland
    # Islands and the Palmer Archipelago in Figure 2, from 22 November
    # (1983/84) to 16 January (1981/82), median 13 December. Duration: the
    # category for the central value; the seasons of Figure 2 with a dated
    # end, 50 days (1980/81) to 109 days (1983/84).
    "bransfield_palmer": {"start": ("11-22", "12-13", "01-16"),
                          "duration": (50, 90, 110)},
    # Category 4, Bellingshausen Sea (with the D'Urville Sea and the
    # Balleny Islands): spawning starts late, from late December to
    # January, and lasts long. Start: the five starts of the Bellingshausen
    # Sea in Figure 2, from 27 December (1978/79) to 22 January (1975/76),
    # median 8 January. Duration: no number in the category; 3-3.5 months
    # in the D'Urville Sea and off the Balleny Islands for the central
    # value; Figure 2, 79 days (1981/82) and 113 days (1985/86).
    "bellingshausen": {"start": ("12-27", "01-08", "01-22"),
                       "duration": (80, 98, 115)},
    # Category 5, Ross Sea slope and, with less certainty in the paper, the
    # Coastal Current off the Lazarev Sea shelf and the south-eastern
    # Weddell Sea: spawning starts late and lasts about 1.5 months. Start,
    # 1980/81 (Figure 4): last third of December off Kapp Norvegia and off
    # the Lazarev Sea shelf, last third of January over Maud Rise (the text
    # says early January); 1983/84 (Figure 5): first third of January near
    # 25 E, second third of January near 60 S, 2 E. Duration: the category
    # for the short value; some 2 months off the Lazarev Sea shelf in the
    # text, last third of December to first third of March in Figure 4.
    "weddell_lazarev": {"start": ("12-26", "01-05", "01-25"),
                        "duration": (45, 60, 70)},
}


# Type of region of each subarea. The paper works with its own regions, not
# with the CCAMLR subareas: where its sampling falls is given for each.
ASSIGNMENT = {
    # The Bellingshausen Sea of Figure 2.
    "88.3": "bellingshausen",
    # 48.1 holds four of the paper's regions: the southern Drake Passage
    # (category 1), the Bransfield Strait, South Shetland Islands and
    # Palmer Archipelago (category 3), the Gerlache Strait (category 2,
    # early and short) and the south-western shelf (as late as the
    # Bellingshausen Sea). One type for the subarea is ours.
    "48.1": "bransfield_palmer",
    # The Scotia Sea samples of Figures 4 and 5, 57 to 62 S, to about 34 W.
    "48.2": "acc_southern_boundary",
    # South Georgia is not placed by the paper: ours.
    "48.3": "acc_southern_boundary",
    # No sample east of about 34 W in the Scotia Sea: ours, by extension.
    "48.4": "acc_southern_boundary",
    # No sample in the subarea; the nearest, north of it (north-western
    # Weddell Sea, 1980/81), starts in the last third of December: ours.
    "48.5": "weddell_lazarev",
    # The paper says the Bouvet area may belong to category 3, with
    # spawning that can last longer there.
    "48.6N": "bransfield_palmer",
    # Kapp Norvegia, the Lazarev Sea shelf and Maud Rise (1980/81) and the
    # sample near 60 S, 2 E (1983/84) are in this subarea. The sample drawn
    # near 25 E in Figure 5 is at its eastern edge: the text names the
    # Gunnerus Plateau, which is east of 30 E.
    "48.6S": "weddell_lazarev",
}

# Other types of region a subarea could take, for the sensitivity of its
# weighted potential to ASSIGNMENT. 48.1: the southern Drake Passage is of
# category 1, and the south-western shelf starts as late as the
# Bellingshausen Sea (Figure 2).
ALTERNATIVES = {
    "48.1": ("acc_southern_boundary", "bellingshausen"),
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
    # Of the eggs of the eight subareas: the particles released outside
    # every subarea have no timing.
    eight = sum(share.values())
    share = {name: value / eight for name, value in share.items()}

    rows, curves = [], {"spawning_day": np.arange(N_AXIS),
                        "spawning_date": [common.date_label(k)
                                          for k in range(N_AXIS)],
                        "simulated": np.arange(N_AXIS) < days}
    domain = {reading: {} for reading in READINGS}
    parts = {}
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
                parts[name, reading, key] = np.array(
                    [row["coverage_pct"], row["contribution_pct"]])
                total = domain[reading].setdefault(key, np.zeros(2))
                total += share[name] * parts[name, reading, key]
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

    # Sensitivity to the type of region: a subarea under each type it could
    # take, every other subarea keeping its own.
    sensitivity = []
    for name, others in ALTERNATIVES.items():
        if (name, "both_classes") not in potential:
            continue
        for region in (ASSIGNMENT[name],) + tuple(others):
            for reading in READINGS:
                members = []
                for i, j, shape, w in family(region):
                    key = (i, j, shape)
                    found = weigh(potential[name, reading], w)
                    coverage, contribution = domain[reading][key] + share[name] * (
                        np.array([found["coverage_pct"], found["contribution_pct"]])
                        - parts[name, reading, key])
                    found["domain_weighted_pct"] = (
                        100 * contribution / coverage if coverage > 0 else np.nan)
                    found["central"] = key == CENTRAL
                    members.append(found)
                members = pd.DataFrame(members)
                central = members[members["central"]].iloc[0]
                sensitivity.append({
                    "subarea": name, "region_type": region,
                    "assigned": region == ASSIGNMENT[name], "reading": reading,
                    "unweighted_season_mean_pct":
                        100 * float(np.nanmean(potential[name, reading][:days])),
                    "weighted_central_pct": central["weighted_pct"],
                    "weighted_lowest_pct": members["weighted_pct"].min(),
                    "weighted_highest_pct": members["weighted_pct"].max(),
                    "coverage_central_pct": central["coverage_pct"],
                    "coverage_lowest_pct": members["coverage_pct"].min(),
                    "coverage_highest_pct": members["coverage_pct"].max(),
                    "contribution_central_pct": central["contribution_pct"],
                    "domain_weighted_central_pct": central["domain_weighted_pct"],
                    "domain_weighted_lowest_pct":
                        members["domain_weighted_pct"].min(),
                    "domain_weighted_highest_pct":
                        members["domain_weighted_pct"].max()})
    sensitivity = pd.DataFrame(sensitivity)

    out = Path(args.out_dir)
    out.mkdir(parents=True, exist_ok=True)
    table.to_csv(out / "spawning_weighted.csv", index=False, float_format="%.4f")
    summary.to_csv(out / "spawning_weighted_summary.csv", index=False,
                   float_format="%.4f")
    pd.DataFrame(curves).to_csv(out / "spawning_curves.csv", index=False,
                                float_format="%.5f")
    sensitivity.to_csv(out / "spawning_type_sensitivity.csv", index=False,
                       float_format="%.4f")
    print(f"Wrote spawning_weighted.csv, spawning_weighted_summary.csv, "
          f"spawning_curves.csv and spawning_type_sensitivity.csv in {out}")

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

    if len(sensitivity):
        print("\nSensitivity to the type of region, both classes (* is the "
              "type used)")
        print(f"  {'':8s} {'region type':22s} {'weighted (range)':>24s} "
              f"{'coverage':>9s} {'domain (range)':>24s}")
        for _, r in sensitivity[sensitivity["reading"]
                                == "both_classes"].iterrows():
            weighted = (f"{r['weighted_central_pct']:6.2f} "
                        f"({r['weighted_lowest_pct']:.2f}-"
                        f"{r['weighted_highest_pct']:.2f})")
            whole = (f"{r['domain_weighted_central_pct']:6.2f} "
                     f"({r['domain_weighted_lowest_pct']:.2f}-"
                     f"{r['domain_weighted_highest_pct']:.2f})")
            mark = "*" if r["assigned"] else " "
            print(f"  {r['subarea']:7s}{mark} {r['region_type']:22s} "
                  f"{weighted:>24s} {r['coverage_central_pct']:8.0f}% "
                  f"{whole:>24s}")


if __name__ == "__main__":
    main()
