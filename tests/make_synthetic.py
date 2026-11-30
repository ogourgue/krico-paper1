"""
A small synthetic copy of the pass 1 set of dataset v3.0.0, to test the
scripts of this repository without the 83 GB of the real one.

    export KRICO_POST=/path/to/krico-post-production
    python tests/make_synthetic.py OUT_DIR [--particles 300] [--years 1994-2025]

One file per cohort, in the format and with the names of the real set
(OUT_DIR/YYYY_MM_DD.nc), each with a few hundred particles. Nothing in the
files is realistic, but everything is consistent: synthetic daily series
(position, temperature, sea floor, sea ice) are passed through the
functions that produced the real set (classify.trajectory_diagnostics,
classify.outcome, io.write_classification_file of krico_recruitment), so
the files are what the pipeline would write for those series.

The series are built so that every outcome occurs in every cohort, and so
do the cases the tests care about: values exactly on a threshold, missing
values, sea ice present before the opening date of the advance detection,
particles that cross subarea limits and the 2000 m isobath, particles
released outside the 1000 to 2000 m band.

The random generator is seeded by the release date: the same command
writes the same files.
"""

from __future__ import annotations

import argparse
import datetime as dt
import hashlib
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from krico_paper1 import cohorts, season  # noqa: E402

N_DAYS = 201


def series(rng, n, release: dt.date, cells: pd.DataFrame, pkg):
    """Synthetic daily series of n particles: dict of (n, N_DAYS) arrays."""
    days = np.arange(N_DAYS)
    cell = rng.integers(0, len(cells), n)
    lon0 = cells["lon"].values[cell] + rng.uniform(-0.04, 0.04, n)
    lat0 = cells["lat"].values[cell] + rng.uniform(-0.04, 0.04, n)
    # One particle in ten is released anywhere, to reach every limit
    # between subareas and the edges of the lookup raster.
    anywhere = rng.random(n) < 0.10
    lon0[anywhere] = rng.uniform(-118.0, 43.0, int(anywhere.sum()))
    lat0[anywhere] = rng.uniform(-80.0, -38.0, int(anywhere.sum()))
    # Positions: a drift to the east and a random walk.
    lon = lon0[:, None] + np.cumsum(rng.normal(0.06, 0.08, (n, N_DAYS)), axis=1)
    lat = lat0[:, None] + np.cumsum(rng.normal(0.004, 0.03, (n, N_DAYS)), axis=1)
    lon[:, 0], lat[:, 0] = lon0, lat0
    depth = np.tile(rng.uniform(50, 200, n)[:, None], (1, N_DAYS))

    # Temperature: one level per particle, cooling slowly.
    level = rng.normal(0.8, 1.6, n)
    temperature = (level[:, None] - 0.008 * days[None, :]
                   + rng.normal(0, 0.1, (n, N_DAYS)))

    # Sea floor: a random walk from the depth of the release cell; some
    # particles start outside the band, some sit exactly on a limit.
    floor0 = cells["depth_m"].values[cell].astype(float)
    odd = rng.random(n) < 0.04
    floor0[odd] = rng.choice([900.0, 999.9, 1000.0, 1500.0, 2000.0, 2600.0],
                             int(odd.sum()))
    floor = floor0[:, None] + np.cumsum(rng.normal(3.0, 60.0, (n, N_DAYS)), axis=1)
    floor[:, 0] = floor0
    exact = rng.random(n) < 0.05
    floor[exact, 1:] = rng.choice([1500.0, 2000.0, 3000.0],
                                  (int(exact.sum()), 1))

    # Sea ice: none, early ice (calyptopis starvation), an autumn advance
    # (some before 1 April, some short runs), or a rise at the very end.
    sic = np.zeros((n, N_DAYS))
    april1 = pkg.sea_ice.find_april1_day_index(release, N_DAYS)
    kind = rng.choice(5, n, p=[0.15, 0.15, 0.45, 0.15, 0.10])
    for i in range(n):
        if kind[i] == 1:                       # ice from release for a while
            length = rng.integers(3, 40)
            sic[i, :length] = rng.choice([0.25, 0.35, 0.45, 0.55, 0.65, 0.9])
        elif kind[i] in (2, 3):                # autumn advance
            start = april1 + rng.integers(-25, 60)
            start = int(np.clip(start, 1, N_DAYS - 1))
            sic[i, start:] = rng.uniform(0.16, 0.9)
            if kind[i] == 3:                   # with gaps: runs of 2 to 6 days
                t = start
                while t < N_DAYS:
                    run = rng.integers(2, 7)
                    sic[i, t + run:t + run + 2] = 0.05
                    t += run + 2
        elif kind[i] == 4:                     # rising at the end, below 0.15
            sic[i, -10:] = np.linspace(0.06, 0.14, 10)
    sic[rng.random(n) < 0.02, 60] = 0.15       # exactly on the threshold

    # Particles that leave the domain: nothing after a random day.
    gone = rng.random(n) < 0.05
    last = rng.integers(5, N_DAYS - 2, n)
    for name in (lon, lat, depth, temperature, floor, sic):
        name[gone[:, None] & (days[None, :] > last[:, None])] = np.nan
    # A missing temperature or sea floor on single days.
    temperature[rng.random((n, N_DAYS)) < 0.002] = np.nan
    floor[rng.random((n, N_DAYS)) < 0.002] = np.nan
    f4 = np.float32
    return dict(lon=lon.astype(f4), lat=lat.astype(f4), depth=depth.astype(f4),
                temperature=temperature.astype(f4), bathymetry=floor.astype(f4),
                sic=sic.astype(f4)), cell


def pre_release(rng, n):
    """Synthetic values at the release cell, in stored form."""
    f4 = np.float32
    sic = rng.choice([0.0, 0.0, 0.3, 0.69, 0.7, 0.75, 0.8, 0.85, 0.9, 0.95, 1.0], n)
    sic = np.where(rng.random(n) < 0.3, rng.uniform(0, 1, n), sic)
    sic[rng.random(n) < 0.01] = np.nan
    column = rng.normal(0.2, 1.0, (n, 2))
    descent = column + rng.normal(0, 0.2, (n, 2))
    ascent = column + rng.normal(0, 0.2, (n, 2))
    exact = rng.random(n) < 0.03
    descent[exact, 1] = -1.0
    exact = rng.random(n) < 0.03
    ascent[exact, 0] = -0.5
    descent[rng.random(n) < 0.01] = np.nan
    mean100 = rng.normal(1.5, 2.2, n)
    mean100[rng.random(n) < 0.03] = 3.0
    mean100[rng.random(n) < 0.01] = np.nan
    return {
        "sic_spawning": sic.astype(f4),
        "m3_descent_temperature": descent.astype(f4),
        "m3_ascent_temperature": ascent.astype(f4),
        "spawning_temperature_surface": (mean100 + rng.normal(0.3, 0.4, n)).astype(f4),
        "spawning_temperature_mean_100m": mean100.astype(f4),
        "spawning_temperature_mean_200m": (mean100 - rng.normal(0.2, 0.3, n)).astype(f4),
    }


def write_cohort(path: Path, release: dt.date, n: int, cells, pkg) -> None:
    classify, io, trajectory = pkg.classify, pkg.io, pkg.trajectory
    rng = np.random.default_rng(release.toordinal())
    s, cell = series(rng, n, release, cells, pkg)
    diagnostics, last_valid = classify.trajectory_diagnostics(
        s["lon"], s["lat"], s["depth"], s["temperature"], s["bathymetry"],
        s["sic"], release)
    d = {**diagnostics, **pre_release(rng, n),
         "release_cell": cell.astype(np.int32)}
    coordinates = {"hatching_depths": pkg.pre_release.HATCHING_DEPTHS,
                   "ice_thresholds": classify.M4_ICE_THRESHOLDS}
    code = classify.outcome(d, **coordinates)
    day = classify.fate_day(d, code, last_valid)
    f4 = np.float32
    variables = {
        **d,
        "release_lon": s["lon"][:, 0], "release_lat": s["lat"][:, 0],
        "release_depth": s["depth"][:, 0],
        "outcome": code,
        "final_lon": trajectory.extract_at_day(s["lon"], day).astype(f4),
        "final_lat": trajectory.extract_at_day(s["lat"], day).astype(f4),
        "final_depth": trajectory.extract_at_day(s["depth"], day).astype(f4),
        "travel_time": day.astype(np.int32),
        "trajectory_path_length": (1000.0 * day).astype(f4),
    }
    offset = pkg.sea_ice.SPAWNING_OFFSET_DAYS
    attributes = {
        "release_date": f"{release.isoformat()} 12:00:00",
        "source": "tests/make_synthetic.py of krico-paper1: SYNTHETIC, not data",
        "dataset_version": "3.0.0",
        "code_version": "synthetic",
        "m1_spawning_offset_days": np.int64(offset),
        "m1_spawning_date": (release - dt.timedelta(days=offset)).isoformat(),
        "sic_source": "GLORYS12",
    }
    io.write_classification_file(path, np.arange(n, dtype=np.int64),
                                 variables, N_DAYS, attributes)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("out_dir")
    ap.add_argument("--particles", type=int, default=300)
    ap.add_argument("--years", default="1994-2025",
                    help="spawning years to write, FIRST-LAST")
    args = ap.parse_args()

    pkg = cohorts.package()
    import importlib
    for name in ("trajectory", "pre_release"):
        importlib.import_module(f"krico_recruitment.{name}")
    cells = pd.read_csv(cohorts.post_root() / "recruitment" / "scripts"
                        / "glorys12_release_cells.csv")
    first, last = (int(v) for v in args.years.split("-"))
    out = Path(args.out_dir)
    out.mkdir(parents=True, exist_ok=True)
    offset = dt.timedelta(days=pkg.sea_ice.SPAWNING_OFFSET_DAYS)
    dates = [d for d in season.expected_release_dates()
             if first <= season.spawning_year(d - offset) <= last]
    lines = []
    for k, release in enumerate(dates, 1):
        path = out / f"{release:%Y_%m_%d}.nc"
        write_cohort(path, release, args.particles, cells, pkg)
        lines.append(f"{hashlib.sha256(path.read_bytes()).hexdigest()}  {path.name}")
        if k % 500 == 0 or k == len(dates):
            print(f"  {k} / {len(dates)} cohorts", flush=True)
    (out / "SHA256SUMS").write_text("\n".join(lines) + "\n")
    print(f"Wrote {len(dates)} synthetic cohort files in {out}")


if __name__ == "__main__":
    main()
