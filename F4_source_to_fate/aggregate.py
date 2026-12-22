"""
Figure 4, aggregation: every particle by spawning date, release subarea,
fate subarea and outcome, from dataset v3.0.0.

Every particle of every cohort is counted once, on its spawning date, in
the subarea of its release position, in the subarea of its fate position
and under its outcome:

    counts    particles, on (year, spawning_day, release_subarea,
              fate_subarea, outcome)

The outcome is the one stored in the cohort file (pass 1, with transport),
and the fate position is the one stored with it (final_lon, final_lat):
the position of the particle on the day its outcome is decided. That day
differs between the outcomes:

    ready for winter, M5           the day of the sea-ice advance
    M4                             the day the run of days under sea ice
                                   becomes too long
    M6, censored, exited_domain    the last day with a position
    M1, M3                         the release: the two rules act before it

Nothing is classified here: the script reads five variables of each file
(outcome, release_lon, release_lat, final_lon, final_lat) and counts. A
fate position outside every subarea is counted in "outside".

A particle of the first two outcomes is a larva ready for winter: no rule
removes it. The winter under sea ice is not simulated, so it is not a
recruit; the two names keep the word of the dataset.

The nine outcomes, in the order of their codes:

    recruit_on_shelf_slope      ready for winter, found over the shelf or
                                slope (sea floor shallower than 2000 m) at
                                its sea-ice advance
    recruit_off_shelf_slope     ready for winter, found beyond it
    M1_spawning_under_ice       compact sea ice at spawning
    M3_cold_sensitivity         water too cold for the embryo
    M4_calyptopis_starvation    calyptopis too long under sea ice
    M5_overwintering_stage      not at furcilia IV at its sea-ice advance
    M6_overwintering_habitat    no sea-ice advance while it is tracked
    censored                    the same, with sea ice rising at the end of
                                tracking
    exited_domain               left the model domain

Checks made on every cohort:
  - the file is of dataset v3.0.0 with GLORYS12 sea ice, its release date
    is the date in its name and its spawning date is 24 days earlier;
  - the outcome codes of the file are the nine above, in this order, and
    every particle has one of them;
  - every particle has a fate position.

Inputs:  $KRICO_POST/recruitment/data_v3.0_glorys12/YYYY_MM_DD.nc      pass 1
         ../ccamlr-data/CCAMLR_ASD_EPSG4326.shp       (bundled in the repository)
Output:  data/fate_counts.nc

Usage (one spawning year per process):
    export KRICO_POST=/path/to/krico-post-production
    python aggregate.py --jobs 4
    python aggregate.py --limit 3       # the first 3 cohorts, as a test
"""

from __future__ import annotations

import argparse
import datetime as dt
import hashlib
import os
import re
import subprocess
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import netCDF4
import numpy as np
import xarray as xr

HERE = Path(__file__).resolve().parent
REPOSITORY_ROOT = HERE.parent

# ---------------------------------------------------------------------------
# The spawning-date axis
# ---------------------------------------------------------------------------
#
# A cohort is released as calyptopis I 24 days after spawning. Spawning
# year Y runs from 22 October of Y-1 to 18 February of Y (19 February in a
# leap year); its cohorts are released from 15 November of Y-1 to 14 March
# of Y. The spawning day counts the days since 22 October: 0 to 119, and
# 120 in a leap year only.

SPAWNING_OFFSET_DAYS = 24
SPAWNING_YEARS = np.arange(1994, 2026)
FIRST_SPAWNING = (10, 22)          # month, day
N_SPAWNING_DAYS = 121
FIRST_RELEASE = (11, 15)
LAST_RELEASE = (3, 14)

# ---------------------------------------------------------------------------
# The CCAMLR subareas
# ---------------------------------------------------------------------------
#
# A position takes the subarea of the cell that holds it on a 0.05 degree
# raster of the CCAMLR shapefile, and a raster cell takes the subarea whose
# polygon contains its centre. Subarea 48.6 is split at 60 S. The raster is
# finer than the model grid (1/12 degree).

SHAPEFILE = REPOSITORY_ROOT / "ccamlr-data" / "CCAMLR_ASD_EPSG4326.shp"
SHAPE_FIELD = "GAR_Long_L"
SUBAREA_CODES = ["48.1", "48.2", "48.3", "48.4", "48.5", "48.6", "88.3"]
SPLIT_LAT_486 = -60.0

# Order of the two subarea dimensions, west to east; "outside" (inside the
# domain, outside every subarea) is last.
SUBAREAS = ["88.3", "48.1", "48.2", "48.3", "48.4", "48.5", "48.6N", "48.6S",
            "outside"]
OUTSIDE = SUBAREAS.index("outside")

# The raster covers the model domain with a small margin.
RASTER_RES = 0.05
RASTER_LON = (-116.0, 41.0)
RASTER_LAT = (-79.0, -39.0)

# ---------------------------------------------------------------------------
# The dataset
# ---------------------------------------------------------------------------

DATASET_VERSION = "3.0.0"
SIC_SOURCE = "GLORYS12"
DATA_FOLDER = "data_v3.0_glorys12"
COHORT_FILENAME = re.compile(r"^(\d{4})_(\d{2})_(\d{2})\.nc$")

# The outcomes of dataset v3.0.0, in the order of their codes (0 to 8).
OUTCOMES = [
    "recruit_on_shelf_slope",
    "recruit_off_shelf_slope",
    "M1_spawning_under_ice",
    "M3_cold_sensitivity",
    "M4_calyptopis_starvation",
    "M5_overwintering_stage",
    "M6_overwintering_habitat",
    "censored",
    "exited_domain",
]


def subarea_raster(shapefile: Path):
    """
    (labels[lat, lon], lon_edges, lat_edges): the index in SUBAREAS of the
    subarea of each raster cell.
    """
    import geopandas as gpd
    import shapely
    from shapely.ops import unary_union

    polygons = gpd.read_file(shapefile)
    lon_edges = np.arange(RASTER_LON[0], RASTER_LON[1] + RASTER_RES / 2, RASTER_RES)
    lat_edges = np.arange(RASTER_LAT[0], RASTER_LAT[1] + RASTER_RES / 2, RASTER_RES)
    lon, lat = np.meshgrid(0.5 * (lon_edges[:-1] + lon_edges[1:]),
                           0.5 * (lat_edges[:-1] + lat_edges[1:]))
    labels = np.full(lon.shape, OUTSIDE, dtype=np.int8)
    for code in SUBAREA_CODES:
        rows = polygons[polygons[SHAPE_FIELD] == code]
        if rows.empty:
            sys.exit(f"ERROR: subarea {code} is not in {shapefile}")
        inside = (shapely.contains_xy(unary_union(rows.geometry.values), lon, lat)
                  & (labels == OUTSIDE))
        if code == "48.6":
            labels[inside & (lat >= SPLIT_LAT_486)] = SUBAREAS.index("48.6N")
            labels[inside & (lat < SPLIT_LAT_486)] = SUBAREAS.index("48.6S")
        else:
            labels[inside] = SUBAREAS.index(code)
    return labels, lon_edges, lat_edges


def subarea_of(raster, lon, lat) -> np.ndarray:
    """Index in SUBAREAS of each position; OUTSIDE off the raster."""
    labels, lon_edges, lat_edges = raster
    out = np.full(np.shape(lon), OUTSIDE, dtype=np.int8)
    ok = np.isfinite(lon) & np.isfinite(lat)
    i = np.searchsorted(lat_edges, lat[ok], side="right") - 1
    j = np.searchsorted(lon_edges, lon[ok], side="right") - 1
    inside = (i >= 0) & (i < labels.shape[0]) & (j >= 0) & (j < labels.shape[1])
    found = np.full(int(ok.sum()), OUTSIDE, dtype=np.int8)
    found[inside] = labels[i[inside], j[inside]]
    out[ok] = found
    return out


def release_date(path: Path) -> dt.date:
    return dt.date(*(int(g) for g in COHORT_FILENAME.match(path.name).groups()))


def axis_position(spawning: dt.date) -> tuple[int, int]:
    """(index of the spawning year, spawning day) of a spawning date."""
    year = spawning.year + 1 if spawning.month >= 7 else spawning.year
    day = (spawning - dt.date(year - 1, *FIRST_SPAWNING)).days
    i_year = year - int(SPAWNING_YEARS[0])
    if not (0 <= i_year < SPAWNING_YEARS.size and 0 <= day < N_SPAWNING_DAYS):
        raise ValueError(f"spawning date {spawning} is outside the seasons "
                         f"{SPAWNING_YEARS[0]} to {SPAWNING_YEARS[-1]}")
    return i_year, day


def find_cohorts(folder: Path, limit, allow_incomplete) -> list[Path]:
    """
    The cohort files of the folder, in order of release. Unless limit or
    allow_incomplete is given, they must be the 3,848 of the dataset.
    """
    found = {release_date(p): p for p in sorted(folder.iterdir())
             if COHORT_FILENAME.match(p.name)}
    if not found:
        sys.exit(f"ERROR: no cohort file (YYYY_MM_DD.nc) in {folder}")
    if not (limit or allow_incomplete):
        expected = set()
        for year in SPAWNING_YEARS:
            day = dt.date(int(year) - 1, *FIRST_RELEASE)
            while day <= dt.date(int(year), *LAST_RELEASE):
                expected.add(day)
                day += dt.timedelta(days=1)
        missing, extra = expected - set(found), set(found) - expected
        if missing or extra:
            sys.exit(f"ERROR: {folder} does not hold the {len(expected)} "
                     f"cohorts of the dataset: {len(missing)} missing (first "
                     f"{sorted(missing)[:3]}), {len(extra)} unexpected (first "
                     f"{sorted(extra)[:3]}). Use --allow-incomplete for a "
                     "partial folder.")
    paths = [path for _, path in sorted(found.items())]
    return paths[:limit] if limit else paths


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with Path(path).open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def git(*args) -> str:
    try:
        done = subprocess.run(["git", "-C", str(REPOSITORY_ROOT), *args],
                              check=True, capture_output=True, text=True)
    except (FileNotFoundError, subprocess.CalledProcessError):
        return "unknown"
    return done.stdout.strip()


# ---------------------------------------------------------------------------
# One spawning year
# ---------------------------------------------------------------------------

def count_year(paths: list[str], shapefile: str) -> list[dict]:
    """
    The counts of the cohorts of one spawning year, one dict per cohort.
    Runs in a process of its own: everything it needs is opened here.
    """
    raster = subarea_raster(Path(shapefile))
    n_sub, n_out = len(SUBAREAS), len(OUTCOMES)
    offset = dt.timedelta(days=SPAWNING_OFFSET_DAYS)
    out = []

    for path in map(Path, paths):
        release = release_date(path)
        spawning = release - offset

        # The cohort file: read raw (not masked, not scaled) and checked.
        with netCDF4.Dataset(path) as nc:
            nc.set_auto_maskandscale(False)
            attrs = {name: nc.getncattr(name) for name in nc.ncattrs()}
            flags = str(nc.variables["outcome"].getncattr("flag_meanings"))
            values = np.asarray(nc.variables["outcome"].getncattr("flag_values"))
            outcome = np.asarray(nc.variables["outcome"][:])
            position = {name: np.asarray(nc.variables[name][:])
                        for name in ("release_lon", "release_lat",
                                     "final_lon", "final_lat")}

        def fail(message):
            raise ValueError(f"{path.name}: {message}")

        if str(attrs.get("dataset_version")) != DATASET_VERSION:
            fail(f"dataset_version is {attrs.get('dataset_version')!r}, "
                 f"expected {DATASET_VERSION!r}")
        if str(attrs.get("sic_source")) != SIC_SOURCE:
            fail(f"sic_source is {attrs.get('sic_source')!r}, expected "
                 f"{SIC_SOURCE!r}")
        if flags.split() != OUTCOMES or not np.array_equal(values, np.arange(n_out)):
            fail("the outcome codes are not those of dataset v3.0.0")
        if str(attrs.get("release_date"))[:10] != release.isoformat():
            fail(f"release_date is {attrs.get('release_date')!r}")
        if str(attrs.get("m1_spawning_date")) != spawning.isoformat():
            fail(f"m1_spawning_date is {attrs.get('m1_spawning_date')!r}, "
                 f"expected {spawning.isoformat()}")
        if outcome.ndim != 1 or any(array.shape != outcome.shape
                                    for array in position.values()):
            fail("outcome and the positions do not have one value per "
                 "particle")
        if outcome.size and (outcome.min() < 0 or outcome.max() >= n_out):
            fail(f"{int(((outcome < 0) | (outcome >= n_out)).sum())} particles "
                 "have no outcome code")

        missing = ~(np.isfinite(position["final_lon"])
                    & np.isfinite(position["final_lat"]))
        if missing.any():
            fail(f"{int(missing.sum())} particles have no fate position")

        # Counts by release subarea, fate subarea and outcome.
        release = subarea_of(raster, position["release_lon"],
                             position["release_lat"])
        fate = subarea_of(raster, position["final_lon"], position["final_lat"])
        cell = ((release.astype(np.int64) * n_sub + fate) * n_out
                + outcome.astype(np.int64))
        counts = np.bincount(cell, minlength=n_sub * n_sub * n_out).reshape(
            n_sub, n_sub, n_out)
        out.append({
            "name": path.name,
            "n": int(outcome.size),
            "code_version": str(attrs.get("code_version")),
            "counts": counts.astype(np.int32),
        })
    return out


# ---------------------------------------------------------------------------
# All cohorts
# ---------------------------------------------------------------------------

def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--data", default=None,
                    help="folder of the pass 1 files (default: "
                         f"$KRICO_POST/recruitment/{DATA_FOLDER})")
    ap.add_argument("--out", default=str(HERE / "data" / "fate_counts.nc"))
    ap.add_argument("--jobs", type=int, default=1,
                    help="processes, one spawning year each (default 1)")
    ap.add_argument("--limit", type=int, default=None,
                    help="read only the first N cohorts (test)")
    ap.add_argument("--allow-incomplete", action="store_true",
                    help="accept a folder that does not hold the 3,848 cohorts")
    args = ap.parse_args()

    if args.data:
        folder = Path(args.data)
    elif os.environ.get("KRICO_POST"):
        folder = Path(os.environ["KRICO_POST"]) / "recruitment" / DATA_FOLDER
    else:
        sys.exit("ERROR: give the folder of the pass 1 files with --data, or "
                 "set KRICO_POST to the clone of krico-post-production:\n"
                 "  export KRICO_POST=/path/to/krico-post-production")
    if not folder.is_dir():
        sys.exit(f"ERROR: data folder not found: {folder}")
    folder = folder.resolve()

    # The cohorts, placed on the axis and grouped by spawning year.
    offset = dt.timedelta(days=SPAWNING_OFFSET_DAYS)
    paths = find_cohorts(folder, args.limit, args.allow_incomplete)
    place = {p.name: axis_position(release_date(p) - offset) for p in paths}
    by_year: dict[int, list[str]] = {}
    for path in paths:
        by_year.setdefault(place[path.name][0], []).append(str(path))
    jobs = max(1, args.jobs)
    print(f"{len(paths)} cohort files in {folder}; {jobs} process(es)")

    shape = (SPAWNING_YEARS.size, N_SPAWNING_DAYS, len(SUBAREAS), len(SUBAREAS),
             len(OUTCOMES))
    counts = np.zeros(shape, dtype=np.int32)
    has_data = np.zeros(shape[:2], dtype=bool)
    release_dates = np.full(shape[:2], "", dtype="U10")
    versions = set()

    def store(results):
        for r in results:
            year, day = place[r["name"]]
            if has_data[year, day]:
                raise ValueError(f"{r['name']}: two cohorts on the same "
                                 "spawning date")
            has_data[year, day] = True
            release_dates[year, day] = release_date(Path(r["name"])).isoformat()
            counts[year, day] = r["counts"]
            if int(r["counts"].sum()) != r["n"]:
                raise RuntimeError(f"{r['name']}: the counts do not sum to "
                                   "the number of particles")
            versions.add(r["code_version"])

    started = time.time()
    tasks = [(group, str(SHAPEFILE)) for group in by_year.values()]

    def report(k):
        print(f"  {k} / {len(tasks)} spawning years, "
              f"{(time.time() - started) / 60:.0f} min", flush=True)

    if jobs == 1:
        for k, task in enumerate(tasks, 1):
            store(count_year(*task))
            report(k)
    else:
        with ProcessPoolExecutor(max_workers=jobs) as pool:
            for k, results in enumerate(pool.map(count_year, *zip(*tasks)), 1):
                store(results)
                report(k)

    sums = folder / "SHA256SUMS"
    sums = sha256_file(sums) if sums.is_file() else "no SHA256SUMS in the folder"
    dims = ("year", "spawning_day", "release_subarea", "fate_subarea", "outcome")
    first = dt.date(2001, *FIRST_SPAWNING)          # a year without 29 February
    dates = [first + dt.timedelta(days=k) for k in range(N_SPAWNING_DAYS)]
    ds = xr.Dataset(
        data_vars={
            "counts": (dims, counts, {
                "long_name": "number of particles",
                "comment": "by subarea of the release position, subarea of "
                           "the fate position and outcome"}),
            "has_data": (dims[:2], has_data,
                         {"long_name": "a cohort exists on this spawning date"}),
            "release_date": (dims[:2], release_dates,
                             {"long_name": "release date of the cohort"}),
        },
        coords={
            "year": ("year", SPAWNING_YEARS.astype(np.int32), {
                "long_name": "spawning year",
                "comment": "year Y: spawning from 22 October of Y-1 to 18 "
                           "February of Y (19 February in a leap year)"}),
            "spawning_day": ("spawning_day",
                             np.arange(N_SPAWNING_DAYS, dtype=np.int32), {
                "long_name": "spawning day",
                "comment": "days since 22 October; day 120 (19 February) "
                           "exists in leap years only; release is spawning "
                           "plus 24 days"}),
            "spawning_date": ("spawning_day", np.array(
                [f"{d.day} {d.strftime('%B')}" for d in dates])),
            "release_subarea": ("release_subarea", np.array(SUBAREAS), {
                "comment": "subarea of the release position; 'outside' is "
                           "inside the domain and outside every subarea"}),
            "fate_subarea": ("fate_subarea", np.array(SUBAREAS), {
                "comment": "subarea of the fate position (final_lon, "
                           "final_lat): the position of the particle on the "
                           "day its outcome is decided"}),
            "outcome": ("outcome", np.array(OUTCOMES), {
                "comment": "outcome stored in the dataset, in the order of "
                           "its codes; the first two are the recruits"}),
        },
        attrs={
            "title": "KRICO Paper 1, Figure 4: particles by spawning date, "
                     "release subarea, fate subarea and outcome",
            "description": (
                "Counts of the particles of dataset v3.0.0 (GLORYS12 sea "
                "ice) by the outcome stored for each of them and by the "
                "subareas of their release position and of their fate "
                "position."),
            "fate_position": (
                "the position stored with the outcome, on the day it is "
                "decided. Recruits and M5: day of the sea-ice advance; M4: "
                "day the run of days under sea ice becomes too long; M6, "
                "censored and exited_domain: last day with a position; M1 "
                "and M3: release"),
            "dataset_version": DATASET_VERSION,
            "dataset_code_version": " ".join(sorted(versions)),
            "source_data_dir": str(folder),
            "source_sha256sums_sha256": sums,
            "source_comment": "the files are identified by the SHA256SUMS "
                              "file of their folder; they are not hashed "
                              "again here",
            "n_cohort_files": int(has_data.sum()),
            "n_particles": int(counts.sum(dtype=np.int64)),
            "code_repository": "https://github.com/ogourgue/krico-paper1",
            "code_commit": git("rev-parse", "HEAD"),
            "code_version": git("describe", "--tags", "--always", "--dirty"),
            "script": "F4_source_to_fate/aggregate.py",
            "shapefile": SHAPEFILE.name,
            "shapefile_sha256": sha256_file(SHAPEFILE),
            "subarea_rule": "0.05 degree raster of the CCAMLR shapefile; "
                            "48.6 split at 60 S",
            "created": dt.datetime.now(dt.timezone.utc)
                         .strftime("%Y-%m-%dT%H:%M:%SZ"),
        },
    )

    # Written compressed, under a temporary name first.
    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    encoding = {name: {"zlib": True, "complevel": 5} for name in ds.data_vars
                if ds[name].dtype.kind in "iub"}
    part = out.with_name(out.name + ".part")
    ds.to_netcdf(part, encoding=encoding)
    os.replace(part, out)
    print(f"Wrote {out} ({out.stat().st_size / 1e6:.1f} MB)")

    by_pair = counts.sum(axis=(0, 1), dtype=np.int64)    # release, fate, outcome
    by_outcome = by_pair.sum(axis=(0, 1))
    same = np.einsum("iio->o", by_pair)
    total = int(by_outcome.sum())
    print(f"\n{int(has_data.sum())} cohorts, {total:,} particles")
    print(f"  {'outcome':28s} {'particles':>14s}  "
          f"{'fate position in the release subarea':>37s}")
    for name, n, kept in zip(OUTCOMES, by_outcome, same):
        share = f"{kept / n:.2%}" if n else "-"
        print(f"  {name:28s} {int(n):14,}  {share:>37s}")


if __name__ == "__main__":
    main()
