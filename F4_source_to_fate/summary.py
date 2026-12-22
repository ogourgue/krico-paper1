"""
Figure 4, summary: where the particles released in a subarea are when
their outcome is decided, outcome by outcome, from data/fate_counts.nc.

Definitions:

    fate position   the position of a particle on the day its outcome is
                    decided, and fate subarea the subarea of that position.
                    The day differs between the outcomes: the sea-ice
                    advance for the larvae ready for winter and M5; the
                    day the run of days under sea ice becomes too long for
                    M4; the last day with a position for M6, the censored
                    particles and those that left the domain; the release
                    for M1 and M3
    season mean     of a number of particles over a number of releases:
                    the mean over the 32 spawning years of the rate of
                    each cohort, then the mean over the 120 spawning dates
                    that exist in every year (22 October to 18 February)
    recruits        the two classes of larvae ready for winter together:
                    their share of the releases is winter readiness

For each outcome and each pair of a release subarea and a fate subarea,
two season means:

    pct_of_subarea_releases   the particles of that outcome released in
                              the first and found in the second, in % of
                              the releases of the release subarea. Over
                              the fate subareas and the nine outcomes, a
                              release subarea sums to 100
    pct_of_domain_releases    the same particles in % of all releases.
                              Over everything, the table sums to 100

The first does not depend on how the releases are spread between the
subareas; the second does, and it can be summed along both dimensions.

The nine outcomes of the dataset are kept apart. Two sums are added: the
larvae ready for winter (`recruits`), and M6 with the censored particles,
which the figures draw as one outcome.

Three tables are written:

    data/fate_matrix.csv          one row per outcome, release subarea and
                                  fate subarea: the number of particles
                                  and the two season means
    data/by_release_subarea.csv   one row per outcome and release subarea,
                                  and for the domain: the particles of that
                                  outcome in % of the releases, the share
                                  of them found in their release subarea,
                                  and the main other fate subarea with its
                                  share
    data/by_fate_subarea.csv      one row per outcome and fate subarea: the
                                  particles of that outcome found there in
                                  % of all releases, the share of them
                                  released there, and the main other
                                  release subarea with its share

A release subarea, or a fate subarea, with no particle of an outcome has
no row for it in the last two tables. "outside" is inside the domain and
outside every subarea.

The matrices are not connectivity matrices: the fate position is taken on
a different day for each outcome, and for each particle.

Input:   data/fate_counts.nc   (aggregate.py)
Outputs: data/fate_matrix.csv, data/by_release_subarea.csv,
         data/by_fate_subarea.csv

Usage:
    python summary.py
"""

from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
import xarray as xr

HERE = Path(__file__).resolve().parent

N_COMMON_DAYS = 120         # 22 October (day 0) to 18 February (day 119)

# The two sums added to the nine outcomes of the dataset.
SUMS = {
    "recruits": ["recruit_on_shelf_slope", "recruit_off_shelf_slope"],
    "M6_and_censored": ["M6_overwintering_habitat", "censored"],
}


def season_mean(particles, releases, has_data) -> float:
    """
    Mean over the years of particles / releases, per spawning day, then
    mean over the common spawning dates, in %. A cohort that released
    nothing does not count; NaN if no cohort released anything.

    particles, releases : (year, spawning_day); has_data : same, bool.
    """
    ok = has_data & (releases > 0)
    rate = np.where(ok, particles / np.maximum(releases, 1), np.nan)
    n_years = ok.sum(axis=0)
    with np.errstate(invalid="ignore"):
        curve = np.where(n_years > 0,
                         np.nansum(rate, axis=0) / np.maximum(n_years, 1), np.nan)
    curve = curve[:N_COMMON_DAYS]
    return 100 * float(np.nanmean(curve)) if np.isfinite(curve).any() else np.nan


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--counts", default=str(HERE / "data" / "fate_counts.nc"))
    ap.add_argument("--out-dir", default=str(HERE / "data"))
    args = ap.parse_args()

    with xr.open_dataset(args.counts) as ds:
        has_data = ds["has_data"].values
        names = [str(v) for v in ds["release_subarea"].values]
        outcomes = [str(v) for v in ds["outcome"].values]
        if [str(v) for v in ds["fate_subarea"].values] != names:
            raise ValueError(f"{args.counts}: the release subareas and the "
                             "fate subareas are not the same list")
        # year, day, release subarea, fate subarea, outcome
        counts = ds["counts"].values.astype(np.int64)
    for members in SUMS.values():
        for member in members:
            if member not in outcomes:
                raise ValueError(f"{args.counts}: no outcome {member!r}")
    n = len(names)

    releases = counts.sum(axis=(3, 4))          # year, day, release subarea
    domain = releases.sum(axis=2)               # year, day

    matrix, by_release, by_fate = [], [], []
    of_subarea, of_domain = {}, {}              # per outcome: (release, fate)
    for outcome in outcomes + list(SUMS):
        members = SUMS.get(outcome, [outcome])
        particles = sum(counts[..., outcomes.index(m)] for m in members)
        a = np.full((n, n), np.nan)
        b = np.full((n, n), np.nan)
        for s in range(n):
            for f in range(n):
                a[s, f] = season_mean(particles[:, :, s, f], releases[:, :, s],
                                      has_data)
                b[s, f] = season_mean(particles[:, :, s, f], domain, has_data)
                matrix.append({
                    "outcome": outcome, "release_subarea": names[s],
                    "fate_subarea": names[f],
                    "particles": int(particles[:, :, s, f].sum()),
                    "pct_of_subarea_releases": a[s, f],
                    "pct_of_domain_releases": b[s, f]})
        of_subarea[outcome], of_domain[outcome] = a, b
        elsewhere = ~np.eye(n, dtype=bool)

        # Per release subarea: how much of it is found there, and where
        # most of the rest is.
        for s in range(n):
            total = np.nansum(a[s])
            if not total > 0:
                continue
            other = int(np.nanargmax(np.where(elsewhere[s], a[s], -1.0)))
            by_release.append({
                "outcome": outcome, "release_subarea": names[s],
                "pct_of_releases": total,
                "found_in_release_subarea_pct": 100 * a[s, s] / total,
                "main_other_fate_subarea": names[other] if a[s, other] > 0 else "",
                "main_other_fate_subarea_pct": 100 * a[s, other] / total})
        # The domain: every release, whatever its subarea.
        total = np.nansum(b)
        if total > 0:
            by_release.append({
                "outcome": outcome, "release_subarea": "domain",
                "pct_of_releases": total,
                "found_in_release_subarea_pct": 100 * np.nansum(np.diag(b)) / total,
                "main_other_fate_subarea": "",
                "main_other_fate_subarea_pct": np.nan})

        # Per fate subarea: how much of what is found there was released
        # there, and where most of the rest was released.
        for f in range(n):
            total = np.nansum(b[:, f])
            if not total > 0:
                continue
            other = int(np.nanargmax(np.where(elsewhere[:, f], b[:, f], -1.0)))
            by_fate.append({
                "outcome": outcome, "fate_subarea": names[f],
                "pct_of_domain_releases": total,
                "released_there_pct": 100 * b[f, f] / total,
                "main_other_release_subarea": names[other] if b[other, f] > 0 else "",
                "main_other_release_subarea_pct": 100 * b[other, f] / total})

    out = Path(args.out_dir)
    out.mkdir(parents=True, exist_ok=True)
    for table, filename in ((matrix, "fate_matrix.csv"),
                            (by_release, "by_release_subarea.csv"),
                            (by_fate, "by_fate_subarea.csv")):
        pd.DataFrame(table).to_csv(out / filename, index=False,
                                   float_format="%.4f")
        print(f"Wrote {out / filename}")

    total = sum(np.nansum(of_domain[outcome]) for outcome in outcomes)
    print(f"\n{int(has_data.sum())} cohorts. The nine outcomes sum to "
          f"{total:.2f}% of all releases")
    print("\nRecruits, in % of the releases of the release subarea (rows), "
          "by fate subarea (columns)")
    print(f"{'':8s} " + " ".join(f"{name:>7s}" for name in names) + "   total")
    a = of_subarea["recruits"]
    for s, name in enumerate(names):
        print(f"{name:8s} " + " ".join(f"{v:7.2f}" for v in a[s])
              + f" {np.nansum(a[s]):7.2f}")
    print("\nShare found in the release subarea, all releases together")
    domain_rows = {r["outcome"]: r for r in by_release
                   if r["release_subarea"] == "domain"}
    for outcome, r in domain_rows.items():
        print(f"  {outcome:26s} {r['pct_of_releases']:6.2f}% of all releases, "
              f"{r['found_in_release_subarea_pct']:5.1f}% of them")


if __name__ == "__main__":
    main()
