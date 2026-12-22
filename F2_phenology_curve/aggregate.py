"""
Figure 2, aggregation: the larvae ready for winter by spawning date and
release subarea, with and without transport, from dataset v3.0.0.

A larva is ready for winter when no rule of the classification removes it.
The winter under sea ice is not simulated, so it is not a recruit. The names
of the variables keep the word `recruit` of the dataset.

Every particle of every cohort is counted once, on its spawning date and
in the subarea of its release position:

    releases                     particles released
    recruits_on_shelf_slope      ready for winter with transport, found
                                 over the shelf or slope at their sea-ice
                                 advance
    recruits_off_shelf_slope     ready for winter with transport, found
                                 beyond it
    recruits_without_transport   ready for winter among the same particles
                                 held in their release cell
    recruits_in_both             particles ready for winter with transport
                                 and without

    all on (year, spawning_day, release_subarea)

With transport, the outcome is the one stored in the cohort file (pass 1).
A larva ready for winter has one of the first two outcome codes; the two
codes are its two classes.

Without transport, every particle is classified a second time as a larva
held where it was released. It stays in its release cell for the 201 days
of a trajectory, with the daily sea ice of that cell and the daily
temperature of the model level that holds its release depth, both read
from the release-cell files (pass 0). The diagnostics of the 24 days
before release (M1, M3) are those of the cohort file: they are read at the
release cell and do not depend on transport. A held larva stays over the
sea floor of its release cell, so the held larvae ready for winter are not
split in classes.

No rule of the classification is written here. The outcome of the held
larva is computed by the krico_recruitment package of krico-post-production
(no_transport.diagnostics, then classify.outcome), imported from
$KRICO_POST/recruitment: the package that produced the stored outcome.

Checks made on every cohort:
  - the file is of dataset v3.0.0 with GLORYS12 sea ice, its release date
    is the date in its name and its spawning date is 24 days earlier;
  - the package gives back the stored outcome of every particle;
  - the release cell of every particle is inside the release-cell file of
    its spawning year, and is the cell found again from its release
    position;
  - the sea ice at spawning stored in the cohort file equals that of the
    release-cell file at the particle's cell.
The last two tie the two sets of files together.

Inputs:  $KRICO_POST/recruitment/data_v3.0_glorys12/YYYY_MM_DD.nc      pass 1
         $KRICO_GLORYS12_RELEASE_CELLS/glorys12_release_cells_YYYY.nc  pass 0
         ../ccamlr-data/CCAMLR_ASD_EPSG4326.shp       (bundled in the repository)
Output:  data/recruit_counts.nc

Usage (one spawning year per process, about 3 GB each):
    export KRICO_POST=/path/to/krico-post-production
    export KRICO_GLORYS12_RELEASE_CELLS=/path/to/Pre/GLORYS12_RELEASE_CELLS
    python aggregate.py --jobs 4
    python aggregate.py --limit 3       # the first 3 cohorts, as a test
"""

from __future__ import annotations

import argparse
import datetime as dt
import hashlib
import importlib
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
# A cohort is released as calyptopis I 24 days after spawning (the constant
# of the package). Spawning year Y runs from 22 October of Y-1 to
# 18 February of Y (19 February in a leap year); its cohorts are released
# from 15 November of Y-1 to 14 March of Y. The spawning day counts the
# days since 22 October: 0 to 119, and 120 in a leap year only.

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

# Order of the subarea dimension, west to east; "outside" (inside the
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
RECRUITS = ("recruit_on_shelf_slope", "recruit_off_shelf_slope")

# Largest share of the particles of a cohort whose stored release cell may
# differ from the cell found again from the stored release position (a
# particle within rounding of the midpoint between two cells).
MAX_SHARE_OFF_CELL = 1e-4


def load_package():
    """The krico_recruitment package of $KRICO_POST, with its submodules."""
    root = os.environ.get("KRICO_POST")
    if not root:
        sys.exit("ERROR: KRICO_POST is not set. Set it to the clone of "
                 "krico-post-production:\n"
                 "  export KRICO_POST=/path/to/krico-post-production")
    path = str(Path(root) / "recruitment")
    if path not in sys.path:
        sys.path.insert(0, path)
    pkg = importlib.import_module("krico_recruitment")
    for name in ("classify", "io", "outcome", "sea_ice", "pre_release",
                 "provenance", "no_transport"):
        importlib.import_module(f"krico_recruitment.{name}")
    if Path(path).resolve() not in Path(pkg.__file__).resolve().parents:
        sys.exit(f"ERROR: krico_recruitment was imported from {pkg.__file__}, "
                 f"not from {path}. Remove the other copy from the Python path.")
    return pkg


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

def count_year(paths: list[str], cells_dir: str, shapefile: str) -> list[dict]:
    """
    The counts of the cohorts of one spawning year, one dict per cohort.
    Runs in a process of its own: everything it needs is opened here.
    """
    pkg = load_package()
    classify, pre_release, no_transport = (pkg.classify, pkg.pre_release,
                                           pkg.no_transport)
    labels = list(pkg.outcome.OUTCOME_MEANINGS)
    recruit_codes = [labels.index(name) for name in RECRUITS]
    offset = dt.timedelta(days=pkg.sea_ice.SPAWNING_OFFSET_DAYS)
    raster = subarea_raster(Path(shapefile))
    n_sub = len(SUBAREAS)
    series, out = None, []

    for k, path in enumerate(map(Path, paths), 1):
        release = release_date(path)
        spawning = release - offset
        if k % 20 == 0:
            print(f"    spawning year {SPAWNING_YEARS[axis_position(spawning)[0]]}:"
                  f" {k} / {len(paths)} cohorts", flush=True)

        # The cohort file: read and checked.
        d, coordinates = pkg.io.read_diagnostics(path)
        with netCDF4.Dataset(path) as nc:
            attrs = {name: nc.getncattr(name) for name in nc.ncattrs()}
            flags = str(nc.variables["outcome"].getncattr("flag_meanings"))

        def fail(message):
            raise ValueError(f"{path.name}: {message}")

        if str(attrs.get("dataset_version")) != DATASET_VERSION:
            fail(f"dataset_version is {attrs.get('dataset_version')!r}, "
                 f"expected {DATASET_VERSION!r}")
        if str(attrs.get("sic_source")) != SIC_SOURCE:
            fail(f"sic_source is {attrs.get('sic_source')!r}, expected "
                 f"{SIC_SOURCE!r}")
        if flags.split() != labels:
            fail("outcome labels differ from those of the package")
        if str(attrs.get("release_date"))[:10] != release.isoformat():
            fail(f"release_date is {attrs.get('release_date')!r}")
        if str(attrs.get("m1_spawning_date")) != spawning.isoformat():
            fail(f"m1_spawning_date is {attrs.get('m1_spawning_date')!r}, "
                 f"expected {spawning.isoformat()}")
        outcome = d["outcome"]
        recomputed = classify.outcome(d, **coordinates)
        if not np.array_equal(recomputed, outcome):
            fail(f"the package gives another outcome than the file for "
                 f"{int((recomputed != outcome).sum())} particles: the clone "
                 "in KRICO_POST is not consistent with the dataset")

        # The release-cell file of the spawning year, and the two checks
        # that tie it to the cohort file.
        cells_path = pre_release.release_cells_path(cells_dir, release)
        if series is None or series.static["path"] != cells_path:
            series = no_transport.Series(pre_release.open_static(cells_path))
        static = series.static
        cell = d["release_cell"].astype(np.int64)
        if cell.min() < 0 or cell.max() >= static["n_cell"]:
            fail(f"release_cell outside {cells_path.name}")
        located = pre_release.locate(static, d["release_lon"], d["release_lat"])
        n_off = int((located != cell).sum())
        if n_off > max(5, MAX_SHARE_OFF_CELL * cell.size):
            fail(f"release_cell is not the cell of the release position in "
                 f"{cells_path.name} for {n_off} particles: the two sets do "
                 "not go together")
        ice = series.ice()[pre_release.day_index(static, spawning)][cell]
        if not np.array_equal(ice, d["sic_spawning"], equal_nan=True):
            fail(f"the sea ice at spawning differs from {cells_path.name}: "
                 "the two sets do not go together")

        # The held larva. Larvae of the same cell and level are identical:
        # the diagnostics are computed once per pair and copied.
        level = no_transport.levels(static, d["release_depth"])
        pairs, inverse = np.unique(cell * 64 + (level + 1), return_inverse=True)
        found, missing = no_transport.diagnostics(
            series, release, pairs // 64, pairs % 64 - 1)
        held = dict(d)
        for name, values in found.items():
            held[name] = values[inverse]
        outcome_held = classify.outcome(held, **coordinates)

        # Counts by release subarea.
        subarea = subarea_of(raster, d["release_lon"], d["release_lat"])
        with_transport = np.isin(outcome, recruit_codes)
        without_transport = np.isin(outcome_held, recruit_codes)

        def count(mask):
            return np.bincount(subarea[mask], minlength=n_sub).astype(np.int32)

        out.append({
            "name": path.name,
            "n": int(outcome.size),
            "code_version": str(attrs.get("code_version")),
            "cells_version": str(static["code_version"]),
            "no_temperature": int(missing[inverse].sum()),
            "releases": count(np.ones(outcome.size, dtype=bool)),
            "recruits_on_shelf_slope": count(outcome == recruit_codes[0]),
            "recruits_off_shelf_slope": count(outcome == recruit_codes[1]),
            "recruits_without_transport": count(without_transport),
            "recruits_in_both": count(with_transport & without_transport),
        })
    return out


# ---------------------------------------------------------------------------
# All cohorts
# ---------------------------------------------------------------------------

COUNTS = {
    "releases": "number of particles released",
    "recruits_on_shelf_slope":
        "number of recruits with transport, found over the shelf or slope "
        "(sea floor shallower than 2000 m) at their sea-ice advance",
    "recruits_off_shelf_slope":
        "number of recruits with transport, found beyond the shelf and slope "
        "at their sea-ice advance",
    "recruits_without_transport":
        "number of recruits among the same particles held in their release "
        "cell, with the temperature of the level of their release depth",
    "recruits_in_both":
        "number of particles that recruit with transport and without",
}


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--data", default=None,
                    help="folder of the pass 1 files (default: "
                         f"$KRICO_POST/recruitment/{DATA_FOLDER})")
    ap.add_argument("--cells", default=None,
                    help="folder of the release-cell files (default: "
                         "$KRICO_GLORYS12_RELEASE_CELLS)")
    ap.add_argument("--out", default=str(HERE / "data" / "recruit_counts.nc"))
    ap.add_argument("--jobs", type=int, default=1,
                    help="processes, one spawning year each (default 1)")
    ap.add_argument("--limit", type=int, default=None,
                    help="read only the first N cohorts (test)")
    ap.add_argument("--allow-incomplete", action="store_true",
                    help="accept a folder that does not hold the 3,848 cohorts")
    args = ap.parse_args()

    pkg = load_package()
    folder = (Path(args.data) if args.data else
              Path(os.environ["KRICO_POST"]) / "recruitment" / DATA_FOLDER)
    if not folder.is_dir():
        sys.exit(f"ERROR: data folder not found: {folder}")
    folder = folder.resolve()
    cells_dir = args.cells or os.environ.get("KRICO_GLORYS12_RELEASE_CELLS")
    if not cells_dir or not Path(cells_dir).is_dir():
        sys.exit("ERROR: give the folder of the release-cell files with "
                 "--cells, or set KRICO_GLORYS12_RELEASE_CELLS")
    cells_dir = Path(cells_dir).resolve()

    # The cohorts, placed on the axis and grouped by spawning year.
    offset = dt.timedelta(days=pkg.sea_ice.SPAWNING_OFFSET_DAYS)
    paths = find_cohorts(folder, args.limit, args.allow_incomplete)
    place = {p.name: axis_position(release_date(p) - offset) for p in paths}
    by_year: dict[int, list[str]] = {}
    for path in paths:
        by_year.setdefault(place[path.name][0], []).append(str(path))
    for group in by_year.values():
        cells_path = pkg.pre_release.release_cells_path(
            cells_dir, release_date(Path(group[0])))
        if not cells_path.is_file():
            sys.exit(f"ERROR: {cells_path} is missing")
    jobs = max(1, args.jobs)
    print(f"{len(paths)} cohort files in {folder}; release cells in "
          f"{cells_dir}; {jobs} process(es)")

    shape = (SPAWNING_YEARS.size, N_SPAWNING_DAYS, len(SUBAREAS))
    counts = {name: np.zeros(shape, dtype=np.int32) for name in COUNTS}
    has_data = np.zeros(shape[:2], dtype=bool)
    no_temperature = np.zeros(shape[:2], dtype=np.int32)
    release_dates = np.full(shape[:2], "", dtype="U10")
    versions, cells_versions = set(), set()

    def store(results):
        for r in results:
            year, day = place[r["name"]]
            if has_data[year, day]:
                raise ValueError(f"{r['name']}: two cohorts on the same "
                                 "spawning date")
            has_data[year, day] = True
            no_temperature[year, day] = r["no_temperature"]
            release_dates[year, day] = release_date(Path(r["name"])).isoformat()
            for name in COUNTS:
                counts[name][year, day] = r[name]
            if int(r["releases"].sum()) != r["n"]:
                raise RuntimeError(f"{r['name']}: the releases do not sum to "
                                   "the number of particles")
            versions.add(r["code_version"])
            cells_versions.add(r["cells_version"])

    started = time.time()
    tasks = [(group, str(cells_dir), str(SHAPEFILE)) for group in by_year.values()]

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

    recruits = counts["recruits_on_shelf_slope"] + counts["recruits_off_shelf_slope"]
    if ((counts["recruits_in_both"] > recruits).any()
            or (counts["recruits_in_both"] > counts["recruits_without_transport"]).any()
            or (recruits > counts["releases"]).any()
            or (counts["recruits_without_transport"] > counts["releases"]).any()):
        raise RuntimeError("the counts are not consistent with each other")

    package = pkg.provenance.code_identity(allow_dirty=True)
    sums = {"data": folder / "SHA256SUMS", "cells": cells_dir / "SHA256SUMS"}
    sums = {k: sha256_file(p) if p.is_file() else "no SHA256SUMS in the folder"
            for k, p in sums.items()}
    dims = ("year", "spawning_day", "release_subarea")
    first = dt.date(2001, *FIRST_SPAWNING)          # a year without 29 February
    dates = [first + dt.timedelta(days=k) for k in range(N_SPAWNING_DAYS)]
    ds = xr.Dataset(
        data_vars={
            **{name: (dims, values, {"long_name": COUNTS[name]})
               for name, values in counts.items()},
            "has_data": (dims[:2], has_data,
                         {"long_name": "a cohort exists on this spawning date"}),
            "release_date": (dims[:2], release_dates,
                             {"long_name": "release date of the cohort"}),
            "no_temperature": (dims[:2], no_temperature, {
                "long_name": "particles with no temperature at their cell "
                             "and level on the release day"}),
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
        },
        attrs={
            "title": "KRICO Paper 1, Figure 2: recruits by spawning date and "
                     "release subarea, with and without transport",
            "description": (
                "Counts of the particles of dataset v3.0.0 (GLORYS12 sea "
                "ice) that recruit, as they were transported (stored "
                "outcome) and as larvae held in their release cell, which "
                "experience the daily sea ice of that cell and the daily "
                "temperature of the level of their release depth "
                "(krico_recruitment.no_transport). The domain is the sum "
                "over the release subareas."),
            "dataset_version": DATASET_VERSION,
            "dataset_code_version": " ".join(sorted(versions)),
            "source_data_dir": str(folder),
            "source_sha256sums_sha256": sums["data"],
            "release_cells_dir": str(cells_dir),
            "release_cells_sha256sums_sha256": sums["cells"],
            "release_cells_code_version": " ".join(sorted(cells_versions)),
            "source_comment": "the files are identified by the SHA256SUMS "
                              "file of their folder; they are not hashed "
                              "again here",
            "n_cohort_files": int(has_data.sum()),
            "n_particles": int(counts["releases"].sum()),
            "package_repository": package["code_repository"],
            "package_commit": package["code_commit"],
            "package_version": package["code_version"],
            "code_repository": "https://github.com/ogourgue/krico-paper1",
            "code_commit": git("rev-parse", "HEAD"),
            "code_version": git("describe", "--tags", "--always", "--dirty"),
            "script": "F2_phenology_curve/aggregate.py",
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

    total = int(counts["releases"].sum())
    print(f"\n{int(has_data.sum())} cohorts, {total:,} particles; "
          f"{int(no_temperature.sum()):,} with no temperature at their cell "
          "and level")
    print("In % of all particles")
    for label, n in (
            ("recruits with transport", recruits.sum()),
            ("  on-shelf/slope", counts["recruits_on_shelf_slope"].sum()),
            ("  off-shelf/slope", counts["recruits_off_shelf_slope"].sum()),
            ("recruits without transport", counts["recruits_without_transport"].sum()),
            ("recruits in both", counts["recruits_in_both"].sum())):
        print(f"  {label:28s} {int(n):14,}  {n / total:7.2%}")
    outside = int(counts["releases"][:, :, OUTSIDE].sum())
    print(f"Released outside every subarea: {outside:,} ({outside / total:.4%})")


if __name__ == "__main__":
    main()
