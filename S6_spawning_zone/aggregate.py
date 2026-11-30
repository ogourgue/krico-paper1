"""
S6 aggregation: particle counts by depth band of the spawning zone.

Particles are released where the sea floor is between 1000 and 2000 m,
uniformly. This script splits the releases by the sea-floor depth at the
release position (release_bathymetry) into the shallower and the deeper
half of that range, so that recruitment potential can be compared between
the two:

    counts[band, year, spawning_day, release_subarea, outcome]

    band   1000-1500 m    1000 <= depth < 1500
           1500-2000 m    1500 <= depth < 2000
           other          shallower than 1000 m, 2000 m or deeper, or
                          missing (a few particles per cohort: the depth
                          is read at the particle, the zone is defined on
                          the grid cells)

The split depth can be changed with --split. No rule is evaluated here:
the outcome is the stored one.

Input:   $KRICO_POST/recruitment/data_v3.0_glorys12/YYYY_MM_DD.nc
Outputs: data/depth_band_counts.nc
         data/depth_band_summary.csv   recruitment potential per band, for
                                       the domain and each release subarea
                                       (definitions: krico_paper1/curves.py)

Usage (about 20 minutes):
    export KRICO_POST=/path/to/krico-post-production
    python aggregate.py
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import xarray as xr

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from krico_paper1 import cohorts, curves, season, subareas  # noqa: E402

ZONE = (1000.0, 2000.0)
OTHER = 2


def depth_band(depth, split: float) -> np.ndarray:
    depth = np.asarray(depth, dtype=np.float64)
    band = np.full(depth.shape, OTHER, dtype=np.int64)
    with np.errstate(invalid="ignore"):
        band[(depth >= ZONE[0]) & (depth < split)] = 0
        band[(depth >= split) & (depth < ZONE[1])] = 1
    return band


def aggregate(folder: Path, pkg, split=1500.0, limit=None,
              allow_incomplete=False,
              shapefile: Path = subareas.SHAPEFILE) -> xr.Dataset:
    labels = pkg.outcome.OUTCOME_MEANINGS
    n_sub, n_out = subareas.N_SUBAREAS, len(labels)
    lookup = subareas.Lookup(shapefile)
    files = cohorts.find(folder, pkg.sea_ice.SPAWNING_OFFSET_DAYS, limit,
                         allow_incomplete)
    print(f"{len(files)} cohort files in {folder}")
    counts = np.zeros((3, season.N_YEARS, season.N_SPAWNING_DAYS, n_sub,
                       n_out), dtype=np.int32)
    grid = cohorts.SeasonGrid()
    provenance = cohorts.Provenance(folder, pkg, "S6_spawning_zone/aggregate.py",
                                    lookup.shapefile)
    for k, cohort in enumerate(files, 1):
        loaded = cohorts.read_pass1(cohort, pkg)
        d = loaded.d
        release = lookup(d["release_lon"], d["release_lat"])
        band = depth_band(d["release_bathymetry"], split)
        counts[:, cohort.i_year, cohort.day] = cohorts.tally(
            (3, n_sub, n_out), band, release, d["outcome"])
        grid.add(cohort, loaded.n)
        provenance.add(loaded)
        cohorts.progress(k, len(files))

    bands = [f"{ZONE[0]:.0f}-{split:.0f} m", f"{split:.0f}-{ZONE[1]:.0f} m",
             "other"]
    ds = xr.Dataset(
        data_vars={
            "counts": (("band", "year", "spawning_day", "release_subarea",
                        "outcome"), counts, {
                "long_name": "number of particles by sea-floor depth at the "
                             "release position"}),
            **grid.variables(),
        },
        coords={
            **cohorts.season_coords(),
            "band": ("band", np.array(bands)),
            "release_subarea": ("release_subarea", np.array(subareas.SUBAREAS)),
            "outcome": ("outcome", np.array(labels)),
        },
        attrs={**provenance.attributes(
            "KRICO Paper 1: particle counts by depth band of the spawning zone",
            "Counts of the particles of dataset v3.0.0 by the sea-floor "
            "depth at their release position (release_bathymetry), "
            "spawning date, release subarea and stored outcome."),
            "split_depth_m": float(split)},
    )
    return ds


def summarise(ds: xr.Dataset) -> pd.DataFrame:
    has_data = ds["has_data"].values
    labels = [str(v) for v in ds["outcome"].values]
    names = [str(v) for v in ds["release_subarea"].values]
    tables = []
    for b, band in enumerate(str(v) for v in ds["band"].values):
        summary, _ = curves.summarise(ds["counts"].isel(band=b).values,
                                      has_data, labels, names)
        summary.insert(0, "band", band)
        tables.append(summary)
    return pd.concat(tables, ignore_index=True)


def main() -> None:
    here = Path(__file__).resolve().parent
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    cohorts.add_arguments(ap)
    ap.add_argument("--split", type=float, default=1500.0,
                    help="depth separating the two bands, m")
    args = ap.parse_args()
    if not ZONE[0] < args.split < ZONE[1]:
        sys.exit("ERROR: --split must lie between 1000 and 2000 m")
    pkg = cohorts.package()
    folder = cohorts.data_dir("glorys12", args.data)
    ds = aggregate(folder, pkg, args.split, args.limit, args.allow_incomplete)
    out = Path(args.out) if args.out else here / "data" / "depth_band_counts.nc"
    cohorts.write(ds, out)
    table = summarise(ds)
    csv = out.with_name("depth_band_summary.csv")
    table.to_csv(csv, index=False, float_format="%.4f")
    print(f"Wrote {csv}")

    total = int(ds["total"].sum())
    share = ds["counts"].sum(("year", "spawning_day", "release_subarea",
                              "outcome")).values / total
    print("\nShare of the releases: " + ", ".join(
        f"{b} {s:.2%}" for b, s in zip(ds["band"].values, share)))
    domain = table[table["subarea"] == "domain"]
    print("Domain, season mean and raw peak, in % of the band's releases")
    for _, r in domain.iterrows():
        if not np.isfinite(r.get("both_classes_mean_pct", np.nan)):
            continue
        print(f"  {r['band']:12s} on-shelf/slope {r['on_shelf_slope_mean_pct']:6.2f}, "
              f"both classes {r['both_classes_mean_pct']:6.2f}, peak "
              f"{r['both_classes_peak_pct']:6.2f} on {r['both_classes_peak_date']}")


if __name__ == "__main__":
    main()
