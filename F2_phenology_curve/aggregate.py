"""
F2 aggregation: particle counts by spawning date, release subarea and
outcome, from dataset v3.0.0.

    counts[year, spawning_day, release_subarea, outcome]

Every particle of every cohort is counted once. The table gives the
recruitment potential by spawning date for the domain (the sum over the
release subareas) and for each subarea, as a share of its own releases,
with the recruits in their two classes (codes 0 and 1 of the outcome).

The release subarea is that of the release position, by the 0.05 degree
raster rule; the axis is the spawning date (both in common.py). The
outcome is the one stored in the files, which read_pass1 checks against
the package at the baseline. No rule is evaluated here.

Input:   $KRICO_POST/recruitment/data_v3.0_glorys12/YYYY_MM_DD.nc
Output:  data/outcome_counts.nc

data/aggregated.nc, which plot.py and FS1 still read, is the aggregate of
the submitted version (dataset v2.0.0). It is no longer produced by this
script and stays until the figure is redrawn.

Usage (reads the 83 GB of the set once, about 20 minutes):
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

    counts = np.zeros((common.N_YEARS, common.N_SPAWNING_DAYS, n_sub, n_out),
                      dtype=np.int32)
    grid = common.SeasonGrid()
    provenance = common.Provenance(folder, pkg,
                                   "F2_phenology_curve/aggregate.py",
                                   lookup.shapefile)
    for k, cohort in enumerate(files, 1):
        loaded = common.read_pass1(cohort, pkg)
        d = loaded.d
        release = lookup(d["release_lon"], d["release_lat"])
        counts[cohort.i_year, cohort.day] = common.tally(
            (n_sub, n_out), release, d["outcome"])
        grid.add(cohort, loaded.n)
        provenance.add(loaded)
        common.progress(k, len(files))

    if not (counts.sum(axis=(2, 3)) == grid.total).all():
        raise RuntimeError("counts do not sum to the number of particles")

    ds = xr.Dataset(
        data_vars={
            "counts": (("year", "spawning_day", "release_subarea", "outcome"),
                       counts, {
                "long_name": "number of particles",
                "comment": "by subarea of the release position and outcome"}),
            **grid.variables(),
        },
        coords={
            **common.season_coords(),
            "release_subarea": ("release_subarea", np.array(common.SUBAREAS)),
            "outcome": ("outcome", np.array(labels)),
        },
        attrs=provenance.attributes(
            "KRICO Paper 1: particle counts by spawning date, release "
            "subarea and outcome",
            "Counts of the per-particle outcomes of dataset v3.0.0 "
            "(GLORYS12 sea ice). The domain is the sum over the release "
            "subareas. Codes 0 and 1 of the outcome are the two classes of "
            "recruits."),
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
                           else here / "data" / "outcome_counts.nc")

    total = int(ds["total"].sum())
    by_outcome = ds["counts"].sum(
        ("year", "spawning_day", "release_subarea")).values
    print(f"\n{int(ds['has_data'].sum())} cohorts, {total:,} particles")
    for label, n in zip(ds["outcome"].values, by_outcome):
        print(f"  {label:26s} {int(n):14,}  {n / total:7.2%}")
    outside = int(ds["counts"].sel(release_subarea="outside").sum())
    print(f"Released outside every subarea: {outside:,} "
          f"({outside / total:.4%})")


if __name__ == "__main__":
    main()
