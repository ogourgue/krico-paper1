"""
S5 aggregation: particle counts by temperature at spawning.

Dataset v3.0.0 stores, for every particle, the temperature at its release
cell on the spawning date: at the surface and as the mean of the top 100 m
and of the top 200 m. They serve a sensitivity to a warm limit at spawning,
which is not part of the outcome. This script counts the particles by
temperature bin, so that a limit at any bin edge, or a weighting by any
function of temperature, can be applied afterwards without the files:

    counts[layer, year, spawning_day, release_subarea, outcome,
           temperature_bin]

    layer            surface, mean_100m, mean_200m
    temperature_bin  bins of 0.25 degC from -3 to 10 degC, each open below
                     and closed above (lower < T <= upper), so that
                     "warmer than 3 degC" is the sum of the bins whose
                     lower edge is 3 or more; one bin at or below -3, one
                     above 10, and a last one for a missing temperature

No rule is evaluated here: the outcome is the stored one.

Input:   $KRICO_POST/recruitment/data_v3.0_glorys12/YYYY_MM_DD.nc
Output:  data/spawning_temperature_counts.nc

Usage (about 20 minutes):
    export KRICO_POST=/path/to/krico-post-production
    python aggregate.py
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import xarray as xr

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from krico_paper1 import cohorts, season, subareas  # noqa: E402

LAYERS = {"surface": "spawning_temperature_surface",
          "mean_100m": "spawning_temperature_mean_100m",
          "mean_200m": "spawning_temperature_mean_200m"}
# The first model level under sea ice is as cold as -2.4 degC in GLORYS12.
EDGES = np.arange(-3.0, 10.0 + 0.125, 0.25)       # 53 edges, 52 bins
N_BINS = EDGES.size + 2                           # below, 52, above, missing
MISSING = N_BINS - 1


def temperature_bin(values) -> np.ndarray:
    """Bin index of each temperature: lower < T <= upper; NaN to MISSING."""
    values = np.asarray(values, dtype=np.float64)
    index = np.searchsorted(EDGES, values, side="left")
    return np.where(np.isfinite(values), index, MISSING)


def aggregate(folder: Path, pkg, limit=None, allow_incomplete=False,
              shapefile: Path = subareas.SHAPEFILE) -> xr.Dataset:
    labels = pkg.outcome.OUTCOME_MEANINGS
    n_sub, n_out = subareas.N_SUBAREAS, len(labels)
    lookup = subareas.Lookup(shapefile)
    files = cohorts.find(folder, pkg.sea_ice.SPAWNING_OFFSET_DAYS, limit,
                         allow_incomplete)
    print(f"{len(files)} cohort files in {folder}")
    counts = np.zeros((len(LAYERS), season.N_YEARS, season.N_SPAWNING_DAYS,
                       n_sub, n_out, N_BINS), dtype=np.int32)
    grid = cohorts.SeasonGrid()
    provenance = cohorts.Provenance(folder, pkg, "S5_warm_limit/aggregate.py",
                                    lookup.shapefile)
    for k, cohort in enumerate(files, 1):
        loaded = cohorts.read_pass1(cohort, pkg)
        d = loaded.d
        release = lookup(d["release_lon"], d["release_lat"])
        for j, variable in enumerate(LAYERS.values()):
            counts[j, cohort.i_year, cohort.day] = cohorts.tally(
                (n_sub, n_out, N_BINS), release, d["outcome"],
                temperature_bin(d[variable]))
        grid.add(cohort, loaded.n)
        provenance.add(loaded)
        cohorts.progress(k, len(files))

    lower = np.concatenate(([-np.inf], EDGES, [np.nan]))
    upper = np.concatenate((EDGES, [np.inf], [np.nan]))
    ds = xr.Dataset(
        data_vars={
            "counts": (("layer", "year", "spawning_day", "release_subarea",
                        "outcome", "temperature_bin"), counts, {
                "long_name": "number of particles by temperature at the "
                             "release cell on the spawning date"}),
            "temperature_lower": (("temperature_bin",), lower, {
                "units": "degC", "long_name": "lower edge of the bin, "
                "excluded; missing for the bin of missing temperatures"}),
            "temperature_upper": (("temperature_bin",), upper, {
                "units": "degC", "long_name": "upper edge of the bin, "
                "included"}),
            **grid.variables(),
        },
        coords={
            **cohorts.season_coords(),
            "layer": ("layer", np.array(list(LAYERS))),
            "release_subarea": ("release_subarea", np.array(subareas.SUBAREAS)),
            "outcome": ("outcome", np.array(labels)),
        },
        attrs=provenance.attributes(
            "KRICO Paper 1: particle counts by temperature at spawning",
            "Counts of the particles of dataset v3.0.0 by the temperature "
            "at their release cell on the spawning date (surface, mean of "
            "the top 100 m, mean of the top 200 m), spawning date, release "
            "subarea and stored outcome."),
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
                  else here / "data" / "spawning_temperature_counts.nc")
    total = int(ds["total"].sum())
    by_bin = ds["counts"].sum(("year", "spawning_day", "release_subarea",
                               "outcome")).values
    for j, layer in enumerate(LAYERS):
        print(f"  {layer:10s} missing {by_bin[j, MISSING] / total:.4%}, "
              f"at or below {EDGES[0]:g} degC {by_bin[j, 0] / total:.4%}, "
              f"above {EDGES[-1]:g} degC {by_bin[j, MISSING - 1] / total:.4%}")


if __name__ == "__main__":
    main()
