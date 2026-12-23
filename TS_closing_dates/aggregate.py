"""
Closing dates, aggregation: the outcome of every particle by spawning date
and release subarea, and the date of its sea-ice advance, from dataset
v3.0.0.

The sea-ice advance is searched along each trajectory from 1 April to the
end of tracking, 200 days after release. The search opens on the same date
for every cohort and closes later for the late ones: on 3 June for the
first cohort (spawned on 22 October, released on 15 November) and on
30 September for the last one (spawned on 18 February, released on
14 March). With a common closing date, the search ends on the same date
for every cohort: an advance that comes after that date is no advance,
and the particle has the outcome of a particle with no advance, M6.

Only three outcomes are decided at the advance: the two of the larvae
ready for winter and M5. A particle of any other outcome keeps it under
every closing date. So the outcome of every particle under any closing
date follows from two counts:

    counts            particles, on (year, spawning_day, release_subarea,
                      outcome): the outcome stored in the cohort file
    advance_counts    particles of the three outcomes decided at the
                      advance, on (year, spawning_day, release_subarea,
                      outcome_at_advance, advance_date): by the date of
                      their advance

The advance dates run from 3 June to 30 September of the spawning year.
The first one holds every advance on or before 3 June: no closing date of
summary.py is earlier. Under a closing date, the particles of
advance_counts with a later advance date are counted as M6.

Nothing is classified here: the script reads four variables of each file
(outcome, advance_day, release_lon, release_lat) and counts. The date of
the advance is the release date plus advance_day.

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
  - the advance was searched from 1 April;
  - every particle of the three outcomes decided at the advance has an
    advance, on or before 30 September, and no particle of M6, censored
    or exited_domain has one.

Inputs:  $KRICO_POST/recruitment/data_v3.0_glorys12/YYYY_MM_DD.nc      pass 1
         ../ccamlr-data/CCAMLR_ASD_EPSG4326.shp       (bundled in the repository)
Output:  data/closing_date_counts.nc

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
# The advance-date axis
# ---------------------------------------------------------------------------
#
# The dates of the sea-ice advance of spawning year Y, from 3 June to
# 30 September of Y: 120 dates. 3 June is the end of tracking of the first
# cohort and 30 September that of the last one. The first date holds every
# advance on or before 3 June.

FIRST_ADVANCE_DATE = (6, 3)        # month, day
LAST_ADVANCE_DATE = (9, 30)
N_ADVANCE_DATES = 120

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

# The outcomes decided at the sea-ice advance, and those of a particle
# with no advance.
AT_ADVANCE = ["recruit_on_shelf_slope", "recruit_off_shelf_slope",
              "M5_overwintering_stage"]
NO_ADVANCE = ["M6_overwintering_habitat", "censored", "exited_domain"]

# advance_day of the dataset: days from release, 255 where there is no
# advance; searched from this date.
ADVANCE_DAY_NONE = 255
ADVANCE_OPENING = "1 April"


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
    n_sub, n_out, n_adv = len(SUBAREAS), len(OUTCOMES), len(AT_ADVANCE)
    offset = dt.timedelta(days=SPAWNING_OFFSET_DAYS)
    out = []

    for path in map(Path, paths):
        release = release_date(path)
        spawning = release - offset
        year = int(SPAWNING_YEARS[axis_position(spawning)[0]])

        # The cohort file: read raw (not masked, not scaled) and checked.
        with netCDF4.Dataset(path) as nc:
            nc.set_auto_maskandscale(False)
            attrs = {name: nc.getncattr(name) for name in nc.ncattrs()}
            flags = str(nc.variables["outcome"].getncattr("flag_meanings"))
            values = np.asarray(nc.variables["outcome"].getncattr("flag_values"))
            outcome = np.asarray(nc.variables["outcome"][:])
            opening = str(nc.variables["advance_day"].getncattr("opening_date"))
            advance_day = np.asarray(nc.variables["advance_day"][:])
            lon = np.asarray(nc.variables["release_lon"][:])
            lat = np.asarray(nc.variables["release_lat"][:])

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
        if opening != ADVANCE_OPENING:
            fail(f"the opening_date of advance_day is {opening!r}, expected "
                 f"{ADVANCE_OPENING!r}")
        if outcome.ndim != 1 or any(x.shape != outcome.shape
                                    for x in (advance_day, lon, lat)):
            fail("outcome, advance_day, release_lon and release_lat do not "
                 "have one value per particle")
        if outcome.size and (outcome.min() < 0 or outcome.max() >= n_out):
            fail(f"{int(((outcome < 0) | (outcome >= n_out)).sum())} particles "
                 "have no outcome code")

        # An outcome decided at the advance needs one; M6, censored and
        # exited_domain are particles with none.
        has_advance = advance_day != ADVANCE_DAY_NONE
        at_advance = np.isin(outcome, [OUTCOMES.index(o) for o in AT_ADVANCE])
        no_advance = np.isin(outcome, [OUTCOMES.index(o) for o in NO_ADVANCE])
        if (at_advance & ~has_advance).any():
            fail(f"{int((at_advance & ~has_advance).sum())} particles ready "
                 "for winter or M5 have no advance_day")
        if (no_advance & has_advance).any():
            fail(f"{int((no_advance & has_advance).sum())} particles of M6, "
                 "censored or exited_domain have an advance_day")

        # The date of the advance, in days since the first advance date of
        # the spawning year; every earlier date is counted on the first.
        first = (dt.date(year, *FIRST_ADVANCE_DATE) - release).days
        advance_date = np.maximum(advance_day.astype(np.int64) - first, 0)
        if at_advance.any() and advance_date[at_advance].max() >= N_ADVANCE_DATES:
            fail("an advance comes after 30 September")

        # Counts by release subarea and outcome.
        subarea = subarea_of(raster, lon, lat).astype(np.int64)
        pair = subarea * n_out + outcome.astype(np.int64)
        counts = np.bincount(pair, minlength=n_sub * n_out).reshape(n_sub, n_out)

        # The three outcomes decided at the advance, by release subarea
        # and date of the advance.
        advance_counts = np.zeros((n_sub, n_adv, N_ADVANCE_DATES), dtype=np.int64)
        for k, name in enumerate(AT_ADVANCE):
            own = outcome == OUTCOMES.index(name)
            pair = subarea[own] * N_ADVANCE_DATES + advance_date[own]
            advance_counts[:, k] = np.bincount(
                pair, minlength=n_sub * N_ADVANCE_DATES).reshape(n_sub, N_ADVANCE_DATES)

        out.append({
            "name": path.name,
            "n": int(outcome.size),
            "code_version": str(attrs.get("code_version")),
            "counts": counts.astype(np.int32),
            "advance_counts": advance_counts.astype(np.int32),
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
    ap.add_argument("--out", default=str(HERE / "data" / "closing_date_counts.nc"))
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

    shape = (SPAWNING_YEARS.size, N_SPAWNING_DAYS, len(SUBAREAS), len(OUTCOMES))
    counts = np.zeros(shape, dtype=np.int32)
    advance_counts = np.zeros(shape[:3] + (len(AT_ADVANCE), N_ADVANCE_DATES),
                              dtype=np.int32)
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
            advance_counts[year, day] = r["advance_counts"]
            if int(r["counts"].sum()) != r["n"]:
                raise RuntimeError(f"{r['name']}: the counts do not sum to "
                                   "the number of particles")
            for k, name in enumerate(AT_ADVANCE):
                if not np.array_equal(r["advance_counts"][:, k].sum(axis=1),
                                      r["counts"][:, OUTCOMES.index(name)]):
                    raise RuntimeError(f"{r['name']}: the advance dates of "
                                       f"{name} do not sum to its particles")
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
    dims = ("year", "spawning_day", "release_subarea", "outcome")
    first = dt.date(2001, *FIRST_SPAWNING)          # a year without 29 February
    dates = [first + dt.timedelta(days=k) for k in range(N_SPAWNING_DAYS)]
    first = dt.date(2001, *FIRST_ADVANCE_DATE)
    advance_dates = [first + dt.timedelta(days=k) for k in range(N_ADVANCE_DATES)]
    if advance_dates[-1] != dt.date(2001, *LAST_ADVANCE_DATE):
        raise RuntimeError("the advance-date axis does not end on its last date")
    ds = xr.Dataset(
        data_vars={
            "counts": (dims, counts, {"long_name": "number of particles"}),
            "advance_counts": (
                dims[:3] + ("outcome_at_advance", "advance_date"), advance_counts, {
                    "long_name": "number of particles of the outcomes "
                                 "decided at the sea-ice advance, by the "
                                 "date of their advance",
                    "comment": "summed over the advance dates: counts of "
                               "the same outcome. Under a common closing "
                               "date of the search for the advance, the "
                               "particles with a later advance date are "
                               "counted as M6"}),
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
            "outcome": ("outcome", np.array(OUTCOMES), {
                "comment": "outcome stored in the dataset, in the order of "
                           "its codes; the first two are the larvae ready "
                           "for winter"}),
            "outcome_at_advance": ("outcome_at_advance", np.array(AT_ADVANCE), {
                "comment": "the outcomes decided at the sea-ice advance"}),
            "advance_date": ("advance_date", np.array(
                [f"{d.day} {d.strftime('%B')}" for d in advance_dates]), {
                "long_name": "date of the sea-ice advance",
                "comment": "the 120 dates from 3 June to 30 September of "
                           "the spawning year; the first one holds every "
                           "advance on or before 3 June"}),
        },
        attrs={
            "title": "KRICO Paper 1, closing dates of the search for the "
                     "sea-ice advance: particles by spawning date, release "
                     "subarea and outcome, and by the date of their advance",
            "description": (
                "Counts of the particles of dataset v3.0.0 (GLORYS12 sea "
                "ice) by the outcome stored for each of them, and by the "
                "date of the sea-ice advance for the outcomes decided at "
                "the advance. The domain is the sum over the release "
                "subareas."),
            "dataset_version": DATASET_VERSION,
            "dataset_code_version": " ".join(sorted(versions)),
            "source_data_dir": str(folder),
            "source_sha256sums_sha256": sums,
            "source_comment": "the files are identified by the SHA256SUMS "
                              "file of their folder; they are not hashed "
                              "again here",
            "n_cohort_files": int(has_data.sum()),
            "n_particles": int(counts.sum(dtype=np.int64)),
            "advance_opening_date": ADVANCE_OPENING,
            "code_repository": "https://github.com/ogourgue/krico-paper1",
            "code_commit": git("rev-parse", "HEAD"),
            "code_version": git("describe", "--tags", "--always", "--dirty"),
            "script": f"{HERE.name}/aggregate.py",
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

    by_outcome = counts.sum(axis=(0, 1, 2), dtype=np.int64)
    total = int(by_outcome.sum())
    print(f"\n{int(has_data.sum())} cohorts, {total:,} particles")
    print("In % of all particles")
    for name, n in zip(OUTCOMES, by_outcome):
        print(f"  {name:28s} {int(n):14,}  {n / total:7.2%}")
    later = advance_counts[..., 1:].sum(dtype=np.int64)
    print(f"Decided at an advance after 3 June: {int(later):,} "
          f"({later / total:.2%})")


if __name__ == "__main__":
    main()
