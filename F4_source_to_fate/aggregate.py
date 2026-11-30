"""
F4 aggregation: particle counts from the subarea of release to the subarea
of fate, per outcome, from dataset v3.0.0.

    counts[year, spawning_day, release_subarea, fate_subarea, outcome]

Every particle of every cohort is counted once. The table says where the
particles released in a subarea are when their outcome is decided, outcome
by outcome. It is not a connectivity matrix: the position is taken at a
different moment for each outcome.

The fate position is the one stored in the files (final_lon, final_lat),
the position at the moment the outcome is decided:

    recruits, both classes, and M5    on the day of the sea-ice advance
    M4                                on the day the run of days under ice
                                      becomes too long
    M6, censored, exited_domain       on the last day with a position
    M1, M3                            at release: the rules act before it

Both subareas follow the 0.05 degree raster rule and the axis is the
spawning date (common.py). A fate position outside every subarea, or
missing, is counted in "outside". No rule is evaluated here: the outcome
is the stored one, which read_pass1 checks against the package.

Input:   $KRICO_POST/recruitment/data_v3.0_glorys12/YYYY_MM_DD.nc
Output:  data/fate_counts.nc

Usage (about 20 minutes):
    export KRICO_POST=/path/to/krico-post-production
    python aggregate.py
    python aggregate.py --limit 40      # the first 40 cohorts, as a test
"""

from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import xarray as xr

import common


def aggregate(folder: Path, pkg, limit=None, allow_incomplete=False,
              shapefile: Path = common.SHAPEFILE) -> xr.Dataset:
    labels = pkg.outcome.OUTCOME_MEANINGS
    n_sub, n_out = common.N_SUBAREAS, len(labels)
    lookup = common.SubareaLookup(shapefile)
    files = common.find_cohorts(folder, pkg.sea_ice.SPAWNING_OFFSET_DAYS,
                                limit, allow_incomplete)
    print(f"{len(files)} cohort files in {folder}")

    counts = np.zeros((common.N_YEARS, common.N_SPAWNING_DAYS, n_sub, n_sub,
                       n_out), dtype=np.int32)
    no_position = np.zeros((common.N_YEARS, common.N_SPAWNING_DAYS),
                           dtype=np.int32)
    grid = common.SeasonGrid()
    provenance = common.Provenance(folder, pkg, "F4_source_to_fate/aggregate.py",
                                   lookup.shapefile)
    for k, cohort in enumerate(files, 1):
        loaded = common.read_pass1(cohort, pkg)
        d = loaded.d
        release = lookup(d["release_lon"], d["release_lat"])
        fate = lookup(d["final_lon"], d["final_lat"])
        counts[cohort.i_year, cohort.day] = common.tally(
            (n_sub, n_sub, n_out), release, fate, d["outcome"])
        no_position[cohort.i_year, cohort.day] = int(
            (~(np.isfinite(d["final_lon"]) & np.isfinite(d["final_lat"]))).sum())
        grid.add(cohort, loaded.n)
        provenance.add(loaded)
        common.progress(k, len(files))

    if not (counts.sum(axis=(2, 3, 4)) == grid.total).all():
        raise RuntimeError("counts do not sum to the number of particles")

    dims = ("year", "spawning_day")
    ds = xr.Dataset(
        data_vars={
            "counts": (dims + ("release_subarea", "fate_subarea", "outcome"),
                       counts, {
                "long_name": "number of particles",
                "comment": "by subarea of the release position, subarea of "
                           "the position at the moment the outcome is "
                           "decided, and outcome"}),
            "no_fate_position": (dims, no_position, {
                "long_name": "particles with no fate position, counted in "
                             "the fate subarea 'outside'"}),
            **grid.variables(),
        },
        coords={
            **common.season_coords(),
            "release_subarea": ("release_subarea", np.array(common.SUBAREAS)),
            "fate_subarea": ("fate_subarea", np.array(common.SUBAREAS)),
            "outcome": ("outcome", np.array(labels)),
        },
        attrs={**provenance.attributes(
            "KRICO Paper 1: particle counts from release subarea to fate "
            "subarea, per outcome",
            "Counts of the particles of dataset v3.0.0 (GLORYS12 sea ice) "
            "by spawning date, subarea of release, subarea of the position "
            "at the moment the outcome is decided (final_lon, final_lat) "
            "and stored outcome."),
            "fate_position": (
                "recruits and M5: day of the sea-ice advance; M4: day the "
                "run under ice becomes too long; M6, censored and "
                "exited_domain: last day with a position; M1 and M3: "
                "release")},
    )
    return ds


def main() -> None:
    here = Path(__file__).resolve().parent
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    common.add_arguments(ap)
    args = ap.parse_args()

    pkg = common.package()
    folder = common.data_dir("glorys12", args.data)
    ds = aggregate(folder, pkg, args.limit, args.allow_incomplete)
    common.write_aggregate(ds, Path(args.out) if args.out
                           else here / "data" / "fate_counts.nc")

    total = int(ds["total"].sum())
    counts = ds["counts"].sum(("year", "spawning_day")).values
    same = np.einsum("iio->o", counts)
    print(f"\n{int(ds['has_data'].sum())} cohorts, {total:,} particles; "
          f"{int(ds['no_fate_position'].sum()):,} with no fate position")
    print(f"  {'outcome':26s} {'particles':>14s} {'fate in the release subarea':>28s}")
    for j, label in enumerate(ds["outcome"].values):
        n = int(counts[:, :, j].sum())
        share = f"{same[j] / n:.2%}" if n else "-"
        print(f"  {label:26s} {n:14,} {share:>28s}")


if __name__ == "__main__":
    main()
