"""
Rule overlap, aggregation: every rule of the classification tested alone
on every particle of dataset v3.0.0, and the combinations counted by
spawning date and release subarea.

The classification applies its rules in a fixed order: M1, M3, M4, then
the state of the larva when sea ice advances over it, or at the end of
tracking. The outcome of a larva is the first rule that removes it, so a
larva removed by an early rule is never tested by a later one. Here each
rule is tested on every particle, whatever the other rules say, and the
particles are counted by what they meet:

    counts    particles, on (year, spawning_day, release_subarea, m1, m3,
              m4, advance_first, end_state)

    m1, m3, m4      0 or 1: the rule, tested alone, removes the particle
    end_state       what the particle is when M1, M3 and M4 remove
                    nothing: ready for winter on or off the shelf/slope,
                    M5, M6, censored, or out of the domain
    advance_first   1 for a particle that M4 removes and whose sea-ice
                    advance comes before the day its run of days under sea
                    ice becomes too long: read in time order, the advance
                    finds it first, still a calyptopis, and it is M5

A particle removed by M1 was never spawned, and one removed by M3 or M4
died early: their later tests are made on the trajectory the larva would
have followed.

No rule of the classification is written here. Each test is read from the
krico_recruitment package of krico-post-production (classify.masks),
imported from $KRICO_POST/recruitment, with the rules that come before it
switched off: M1 by a threshold no sea-ice concentration reaches, M3 by
its switch, M4 by a duration no stored run reaches. The script adds one
comparison of its own, between two days stored for each particle
(advance_day and m4_first_run_day), for advance_first.

Checks made on every cohort:
  - the file is of dataset v3.0.0 with GLORYS12 sea ice, its release date
    is the date in its name and its spawning date is 24 days earlier;
  - with M1, M3 and M4 switched off, none of the three removes a particle;
  - the tests, read in the order of the rules, give back the stored
    outcome of every particle.
Checks made on the counts:
  - every particle is counted once;
  - advance_first is met with M4 only, and every such particle is M5 at
    its advance.

Inputs:  $KRICO_POST/recruitment/data_v3.0_glorys12/YYYY_MM_DD.nc      pass 1
         ../ccamlr-data/CCAMLR_ASD_EPSG4326.shp       (bundled in the repository)
Output:  data/overlap_counts.nc

Usage (one spawning year per process):
    export KRICO_POST=/path/to/krico-post-production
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
# The tests
# ---------------------------------------------------------------------------
#
# The three rules that act before the sea-ice advance, in their order, and
# the states a particle can have when none of them removes it. All are
# labels of the dataset.

M1 = "M1_spawning_under_ice"
M3 = "M3_cold_sensitivity"
M4 = "M4_calyptopis_starvation"
M5 = "M5_overwintering_stage"
END_STATES = ["recruit_on_shelf_slope", "recruit_off_shelf_slope", M5,
              "M6_overwintering_habitat", "censored", "exited_domain"]

# The files store the longest run of days under sea ice as an unsigned
# byte: no run is longer than this, so M4 with this duration removes nothing.
NO_M4_DAYS = int(np.iinfo(np.uint8).max)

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

# Shape of the counts of one cohort: release subarea, m1, m3, m4,
# advance_first, end state.
SHAPE = (len(SUBAREAS), 2, 2, 2, 2, len(END_STATES))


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
    for name in ("classify", "io", "outcome", "sea_ice", "provenance"):
        importlib.import_module(f"krico_recruitment.{name}")
    if Path(path).resolve() not in Path(pkg.__file__).resolve().parents:
        sys.exit(f"ERROR: krico_recruitment was imported from {pkg.__file__}, "
                 f"not from {path}. Remove the other copy from the Python path.")
    missing = [label for label in (M1, M3, M4, *END_STATES)
               if label not in pkg.outcome.OUTCOME_MEANINGS]
    if missing:
        sys.exit(f"ERROR: the krico_recruitment package in KRICO_POST has no "
                 f"outcome {missing}")
    return pkg


def tests(pkg, d, coordinates):
    """
    (m1, m3, m4, advance_first, end): four boolean arrays and the index in
    END_STATES of the end state, for every particle of a cohort.
    """
    classify = pkg.classify
    Parameters = classify.Parameters
    m1 = classify.masks(d, **coordinates)[M1]
    m3 = classify.masks(d, Parameters(m1_sic=np.inf), **coordinates)[M3]
    m4 = classify.masks(d, Parameters(m1_sic=np.inf, m3_temperature=None),
                        **coordinates)[M4]
    free = classify.masks(d, Parameters(m1_sic=np.inf, m3_temperature=None,
                                        m4_days=NO_M4_DAYS), **coordinates)
    if free[M1].any() or free[M3].any() or free[M4].any():
        raise RuntimeError("M1, M3 and M4 still remove particles when they "
                           "are switched off")
    end = np.full(m1.shape, -1, dtype=np.int64)
    for k, label in enumerate(END_STATES):
        end[free[label]] = k
    if (end < 0).any():
        raise RuntimeError("a particle has no end state with M1, M3 and M4 "
                           "switched off")
    # The sea-ice advance before the day the run under sea ice becomes too
    # long: two days stored for each particle.
    advance = np.asarray(d["advance_day"]).astype(np.int64)
    starved = np.asarray(d["m4_first_run_day"]).astype(np.int64)
    none = classify.DAY_NONE
    first = m4 & (advance != none) & (starved != none) & (advance < starved)
    return m1, m3, m4, first, end


def in_order(pkg, m1, m3, m4, end) -> np.ndarray:
    """Outcome code of every particle: the first test, in the order of the
    rules, that removes it, and its end state if none does."""
    codes = pkg.outcome.OUTCOME_CODES
    code = np.array([codes[label] for label in END_STATES], dtype=np.int8)[end]
    code[m4] = codes[M4]
    code[m3] = codes[M3]
    code[m1] = codes[M1]
    return code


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
    pkg = load_package()
    labels = list(pkg.outcome.OUTCOME_MEANINGS)
    offset = dt.timedelta(days=pkg.sea_ice.SPAWNING_OFFSET_DAYS)
    raster = subarea_raster(Path(shapefile))
    out = []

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
        stored = d["outcome"]

        # Every rule tested alone; in the order of the rules, the tests
        # give back the stored outcome.
        m1, m3, m4, first, end = tests(pkg, d, coordinates)
        code = in_order(pkg, m1, m3, m4, end)
        if not np.array_equal(code, stored):
            fail(f"the tests, read in the order of the rules, give another "
                 f"outcome than the file for {int((code != stored).sum())} "
                 "particles: the clone in KRICO_POST is not consistent with "
                 "the dataset")

        # Counted by release subarea and by what the particle meets.
        subarea = subarea_of(raster, d["release_lon"], d["release_lat"])
        cell = np.ravel_multi_index(
            (subarea.astype(np.int64), m1.astype(np.int64), m3.astype(np.int64),
             m4.astype(np.int64), first.astype(np.int64), end), SHAPE)
        counts = np.bincount(cell, minlength=int(np.prod(SHAPE))).reshape(SHAPE)
        out.append({
            "name": path.name,
            "n": int(stored.size),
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
    ap.add_argument("--out", default=str(HERE / "data" / "overlap_counts.nc"))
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

    # The cohorts, placed on the axis and grouped by spawning year.
    offset = dt.timedelta(days=pkg.sea_ice.SPAWNING_OFFSET_DAYS)
    paths = find_cohorts(folder, args.limit, args.allow_incomplete)
    place = {p.name: axis_position(release_date(p) - offset) for p in paths}
    by_year: dict[int, list[str]] = {}
    for path in paths:
        by_year.setdefault(place[path.name][0], []).append(str(path))
    jobs = max(1, args.jobs)
    print(f"{len(paths)} cohort files in {folder}; {jobs} process(es)")

    shape = (SPAWNING_YEARS.size, N_SPAWNING_DAYS) + SHAPE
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
                raise RuntimeError(f"{r['name']}: not every particle is "
                                   "counted once")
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

    # A sea-ice advance before the starvation day is counted for the
    # particles M4 removes, and it finds every one of them below
    # furcilia IV: M5.
    first = counts[..., 1, :].sum(axis=(0, 1, 2, 3, 4, 5), dtype=np.int64)
    if counts[..., 0, 1, :].any() or first.sum() != first[END_STATES.index(M5)]:
        raise RuntimeError("a particle whose sea-ice advance comes before its "
                           "starvation day is not removed by M4, or is not "
                           "M5 at its advance")

    package = pkg.provenance.code_identity(allow_dirty=True)
    sums = folder / "SHA256SUMS"
    sums = sha256_file(sums) if sums.is_file() else "no SHA256SUMS in the folder"
    dims = ("year", "spawning_day", "release_subarea", "m1", "m3", "m4",
            "advance_first", "end_state")
    flag = np.array([0, 1], dtype=np.int8)
    first_date = dt.date(2001, *FIRST_SPAWNING)     # a year without 29 February
    dates = [first_date + dt.timedelta(days=k) for k in range(N_SPAWNING_DAYS)]
    ds = xr.Dataset(
        data_vars={
            "counts": (dims, counts, {
                "long_name": "number of particles by what they meet"}),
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
            "m1": ("m1", flag, {
                "long_name": "M1, tested alone, removes the particle"}),
            "m3": ("m3", flag, {
                "long_name": "M3, tested alone, removes the particle"}),
            "m4": ("m4", flag, {
                "long_name": "M4, tested alone, removes the particle"}),
            "advance_first": ("advance_first", flag, {
                "long_name": "M4 removes the particle and its sea-ice "
                             "advance comes before its starvation day",
                "comment": "advance_day below m4_first_run_day; such a "
                           "particle is M5 at its advance"}),
            "end_state": ("end_state", np.array(END_STATES), {
                "comment": "what the particle is when M1, M3 and M4 remove "
                           "nothing; the first two are the larvae ready for "
                           "winter"}),
        },
        attrs={
            "title": "KRICO Paper 1, rule overlap: particles by spawning "
                     "date, release subarea and the rules of the "
                     "classification they meet, each rule tested alone",
            "description": (
                "Every rule of the classification tested on every particle "
                "of dataset v3.0.0 (GLORYS12 sea ice), whatever the other "
                "rules say, by the krico_recruitment package. The stored "
                "outcome is the first test, in the order M1, M3, M4, end "
                "state, that removes the particle. The domain is the sum "
                "over the release subareas."),
            "dataset_version": DATASET_VERSION,
            "dataset_code_version": " ".join(sorted(versions)),
            "source_data_dir": str(folder),
            "source_sha256sums_sha256": sums,
            "source_comment": "the files are identified by the SHA256SUMS "
                              "file of their folder; they are not hashed "
                              "again here",
            "n_cohort_files": int(has_data.sum()),
            "n_particles": int(counts.sum(dtype=np.int64)),
            "package_repository": package["code_repository"],
            "package_commit": package["code_commit"],
            "package_version": package["code_version"],
            "code_repository": "https://github.com/ogourgue/krico-paper1",
            "code_commit": git("rev-parse", "HEAD"),
            "code_version": git("describe", "--tags", "--always", "--dirty"),
            "script": "TS_rule_overlap/aggregate.py",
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

    # Every particle of the domain: removed by each rule tested alone, and
    # in the order of the rules.
    c = counts.sum(axis=(0, 1, 2, 6), dtype=np.int64)      # m1, m3, m4, end
    total = int(c.sum())
    print(f"\n{int(has_data.sum())} cohorts, {total:,} particles")
    print("Particles each rule removes, in % of all particles")
    print(f"  {'':26s} {'tested alone':>13s} {'in the order':>13s}")
    for label, alone, assigned in (
            (M1, c[1].sum(), c[1].sum()),
            (M3, c[:, 1].sum(), c[0, 1].sum()),
            (M4, c[:, :, 1].sum(), c[0, 0, 1].sum()),
            *((state, c[..., k].sum(), c[0, 0, 0, k])
              for k, state in enumerate(END_STATES))):
        print(f"  {label:26s} {alone / total:13.2%} {assigned / total:13.2%}")
    late = int(counts[:, :, :, 0, 0, 1, 1].sum(dtype=np.int64))
    print(f"  M4 in the order, with the sea-ice advance before the starvation "
          f"day: {late / total:.2%}")


if __name__ == "__main__":
    main()
