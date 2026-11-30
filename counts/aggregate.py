"""
Particle counts of dataset v3.0.0 by spawning date, subarea and outcome.

One table serves the curves by spawning date (domain and per subarea), the
outcome breakdowns, the source-to-fate matrices and the two tables of
release and fate shares:

    counts[year, spawning_day, release_subarea, fate_subarea, outcome]

Every particle of every cohort is counted once. The release subarea is
that of the release position, the fate subarea that of the position at
which the fate is recorded (final_lon, final_lat): the advance for the two
classes of recruits and M5, the starvation day for M4, the end of tracking
for M6, censored and domain exit, and the release position for M1 and M3,
which act before release. Subareas follow the 0.05 degree raster rule
(krico_paper1/subareas.py); the axis is the spawning date
(krico_paper1/season.py).

The outcome is the one stored in the files, which read_pass1 checks
against the package at the baseline. No rule is evaluated here.

Input:   $KRICO_POST/recruitment/data_v3.0_glorys12/YYYY_MM_DD.nc
Output:  data/outcome_counts.nc

Usage (reads the 83 GB of the set once, about 20 minutes):
    export KRICO_POST=/path/to/krico-post-production
    python aggregate.py
    python aggregate.py --limit 40      # the first 40 cohorts, as a test
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import xarray as xr

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from krico_paper1 import cohorts, season, subareas  # noqa: E402


def aggregate(folder: Path, pkg, limit=None, allow_incomplete=False,
              shapefile: Path = subareas.SHAPEFILE) -> xr.Dataset:
    labels = pkg.outcome.OUTCOME_MEANINGS
    n_sub, n_out = subareas.N_SUBAREAS, len(labels)
    lookup = subareas.Lookup(shapefile)
    files = cohorts.find(folder, pkg.sea_ice.SPAWNING_OFFSET_DAYS, limit,
                         allow_incomplete)
    print(f"{len(files)} cohort files in {folder}")

    counts = np.zeros((season.N_YEARS, season.N_SPAWNING_DAYS,
                       n_sub, n_sub, n_out), dtype=np.int32)
    grid = cohorts.SeasonGrid()
    provenance = cohorts.Provenance(folder, pkg, "counts/aggregate.py",
                                    lookup.shapefile)
    for k, cohort in enumerate(files, 1):
        loaded = cohorts.read_pass1(cohort, pkg)
        d = loaded.d
        release = lookup(d["release_lon"], d["release_lat"])
        fate = lookup(d["final_lon"], d["final_lat"])
        counts[cohort.i_year, cohort.day] = cohorts.tally(
            (n_sub, n_sub, n_out), release, fate, d["outcome"])
        grid.add(cohort, loaded.n)
        provenance.add(loaded)
        cohorts.progress(k, len(files))

    if not (counts.sum(axis=(2, 3, 4)) == grid.total).all():
        raise RuntimeError("counts do not sum to the number of particles")

    names = np.array(subareas.SUBAREAS)
    ds = xr.Dataset(
        data_vars={
            "counts": (("year", "spawning_day", "release_subarea",
                        "fate_subarea", "outcome"), counts, {
                "long_name": "number of particles",
                "comment": "by subarea of the release position, subarea of "
                           "the position at which the fate is recorded, "
                           "and outcome"}),
            **grid.variables(),
        },
        coords={
            **cohorts.season_coords(),
            "release_subarea": ("release_subarea", names),
            "fate_subarea": ("fate_subarea", names),
            "outcome": ("outcome", np.array(labels)),
        },
        attrs=provenance.attributes(
            "KRICO Paper 1: particle counts by spawning date, release "
            "subarea, fate subarea and outcome",
            "Counts of the per-particle outcomes of dataset v3.0.0 "
            "(GLORYS12 sea ice). The domain is the sum over the release "
            "subareas. Codes 0 and 1 of the outcome are the two classes of "
            "recruits."),
    )
    return ds


def main() -> None:
    here = Path(__file__).resolve().parent
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    cohorts.add_arguments(ap)
    args = ap.parse_args()

    pkg = cohorts.package()
    folder = cohorts.data_dir("glorys12", args.data)
    ds = aggregate(folder, pkg, args.limit, args.allow_incomplete)
    cohorts.write(ds, Path(args.out) if args.out
                  else here / "data" / "outcome_counts.nc")

    total = int(ds["total"].sum())
    by_outcome = ds["counts"].sum(
        ("year", "spawning_day", "release_subarea", "fate_subarea")).values
    print(f"\n{int(ds['has_data'].sum())} cohorts, {total:,} particles")
    for label, n in zip(ds["outcome"].values, by_outcome):
        print(f"  {label:26s} {int(n):14,}  {n / total:7.2%}")
    outside = int(ds["counts"].sel(release_subarea="outside").sum())
    print(f"Released outside every subarea: {outside:,} "
          f"({outside / total:.4%})")


if __name__ == "__main__":
    main()
