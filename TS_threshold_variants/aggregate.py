"""
Threshold variants, aggregation: the outcome of every particle under one
changed parameter of the classification at a time, by spawning date and
release subarea, from dataset v3.0.0.

The outcome of every particle of every cohort is derived again from the
diagnostics stored in its cohort file, once per variant, and counted on
its spawning date, in the subarea of its release position:

    counts    particles, on (variant, year, spawning_day, release_subarea,
              outcome)

The first variant is the baseline: its outcome is the stored one. In each
of the 29 others, one parameter differs from the baseline:

    m1_sic              sea-ice concentration at spawning that excludes
                        spawning (M1; baseline 0.80)
    m3_temperature      cold limit of the descent and the ascent, in degC
                        (M3; baseline -1; "off" switches the rule off)
    m3_hatching_depth   hatching depth of the column means of M3, in m
                        (baseline 1000)
    m4_sic              sea-ice concentration that starves a calyptopis
                        (M4; baseline 0.40)
    m4_days             days under that sea ice (M4; more than 10 at the
                        baseline)
    rate                factor on the development rate of every stage
                        (baseline 1)
    stage               stage required at the sea-ice advance (M5;
                        baseline FIV)
    shelf_depth         sea-floor depth between the on-shelf/slope and the
                        off-shelf/slope locations, in m (baseline 2000);
                        it moves larvae between the first two outcomes
                        and changes no other
    advance_opening     date from which the sea-ice advance is searched,
                        as MM-DD (baseline 04-01)

No rule of the classification is written here. Every outcome is computed
by the krico_recruitment package of krico-post-production (classify.outcome,
and classify.outcome_at_opening for the opening date), imported from
$KRICO_POST/recruitment: the package that produced the stored outcome. The
script holds the list of variants and counts.

What the stored diagnostics cannot answer is not in the list: a variant
combines no two parameters, the sea-ice concentration and the number of
days that define the advance (0.15, 5 days) are not varied, and the rate
does not go below 0.65 (the stored development stops at the end of
furcilia VI, so a rate below 0.633 cannot be evaluated). The rate variants
rescale the stored development; they are not integrated again
(development.apply_rate of the package).

A particle of the first two outcomes is a larva ready for winter: no rule
removes it. The winter under sea ice is not simulated, so it is not a
recruit; the two names keep the word of the dataset.

Checks made on every cohort:
  - the file is of dataset v3.0.0 with GLORYS12 sea ice, its release date
    is the date in its name and its spawning date is 24 days earlier;
  - the package gives back the stored outcome of every particle (the
    baseline).
Checks made on the counts:
  - every variant counts every particle once;
  - the two variants of the shelf/slope depth leave the larvae ready for
    winter, and every other outcome, as at the baseline.

Inputs:  $KRICO_POST/recruitment/data_v3.0_glorys12/YYYY_MM_DD.nc      pass 1
         ../ccamlr-data/CCAMLR_ASD_EPSG4326.shp       (bundled in the repository)
Output:  data/variant_counts.nc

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
# The variants
# ---------------------------------------------------------------------------
#
# (parameter, value). The name of a variant is "parameter=value". The
# baseline comes first; in every other variant one parameter differs.

VARIANTS = [
    ("baseline", ""),
    ("m1_sic", "0.7"), ("m1_sic", "0.9"),
    ("m3_temperature", "off"), ("m3_temperature", "-1.5"),
    ("m3_temperature", "-0.5"),
    ("m3_hatching_depth", "530"),
    ("m4_sic", "0.2"), ("m4_sic", "0.3"), ("m4_sic", "0.5"), ("m4_sic", "0.6"),
    ("m4_days", "5"), ("m4_days", "15"),
    ("rate", "0.65"), ("rate", "0.70"), ("rate", "0.75"), ("rate", "0.80"),
    ("rate", "0.85"), ("rate", "0.90"), ("rate", "0.95"), ("rate", "1.05"),
    ("rate", "1.10"), ("rate", "1.15"), ("rate", "1.20"),
    ("stage", "FIII"), ("stage", "FV"),
    ("shelf_depth", "1500"), ("shelf_depth", "3000"),
    ("advance_opening", "03-15"), ("advance_opening", "04-15"),
]
BASELINE_OPENING = "04-01"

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


def variant_name(parameter: str, value: str) -> str:
    return parameter if parameter == "baseline" else f"{parameter}={value}"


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
    for name in ("classify", "development", "io", "outcome", "sea_ice",
                 "provenance"):
        importlib.import_module(f"krico_recruitment.{name}")
    if Path(path).resolve() not in Path(pkg.__file__).resolve().parents:
        sys.exit(f"ERROR: krico_recruitment was imported from {pkg.__file__}, "
                 f"not from {path}. Remove the other copy from the Python path.")
    if not hasattr(pkg.classify, "outcome_at_opening"):
        sys.exit("ERROR: the krico_recruitment package in KRICO_POST cannot "
                 "evaluate another opening date of the search for the "
                 "sea-ice advance: use the branch paper1-revision of "
                 "krico-post-production")
    return pkg


def baseline_values(pkg) -> dict:
    """The baseline value of each parameter, as the package holds it."""
    base = pkg.classify.BASELINE
    return {
        "baseline": "",
        "m1_sic": f"{base.m1_sic:g}",
        "m3_temperature": f"{base.m3_temperature:g}",
        "m3_hatching_depth": f"{base.m3_hatching_depth:g}",
        "m4_sic": f"{base.m4_sic:g}",
        "m4_days": f"{base.m4_days:d}",
        "rate": f"{base.rate:g}",
        "stage": pkg.development.STAGES[base.stage],
        "shelf_depth": f"{base.shelf_depth:g}",
        "advance_opening": BASELINE_OPENING,
    }


def check_variants(pkg) -> None:
    """Refuse a list the stored diagnostics cannot answer, before any file."""
    names = [variant_name(*v) for v in VARIANTS]
    if VARIANTS[0] != ("baseline", "") or len(set(names)) != len(names):
        sys.exit("ERROR: the baseline must come first and no variant twice")
    known = baseline_values(pkg)
    clock = np.cumsum(pkg.development.A)
    slowest = clock[pkg.classify.BASELINE.stage - 1] / clock[-1]
    for parameter, value in VARIANTS[1:]:
        if parameter not in known:
            sys.exit(f"ERROR: unknown parameter {parameter!r}")
        if parameter == "rate" and float(value) < slowest:
            sys.exit(f"ERROR: rate {value} is below {slowest:.3f}, the "
                     "slowest factor the stored development can answer")
        if parameter in ("stage", "advance_opening") or value == "off":
            same = value == known[parameter]
        else:
            same = float(value) == float(known[parameter])
        if same:
            sys.exit(f"ERROR: {variant_name(parameter, value)} is the baseline")
    opening = pkg.sea_ice.find_opening_day_index(
        dt.date(2001, 1, 1), 201, *(int(v) for v in BASELINE_OPENING.split("-")))
    if opening != pkg.sea_ice.find_april1_day_index(dt.date(2001, 1, 1), 201):
        sys.exit(f"ERROR: {BASELINE_OPENING} is not the opening date of the "
                 "package")


def evaluate(pkg, d, coordinates, release: dt.date, n_days: int,
             parameter: str, value: str) -> np.ndarray:
    """Outcome code of every particle of a cohort under one variant."""
    classify = pkg.classify
    if parameter == "baseline":
        return classify.outcome(d, **coordinates)
    if parameter == "advance_opening":
        month, day = (int(v) for v in value.split("-"))
        opening = pkg.sea_ice.find_opening_day_index(release, n_days, month, day)
        return classify.outcome_at_opening(d, opening, n_days, **coordinates)
    if parameter == "m3_temperature":
        changed = {parameter: None if value == "off" else float(value)}
    elif parameter == "stage":
        changed = {parameter: pkg.development.STAGES.index(value)}
    elif parameter == "m4_days":
        changed = {parameter: int(value)}
    else:
        changed = {parameter: float(value)}
    return classify.outcome(d, classify.Parameters(**changed), **coordinates)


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
    n_sub, n_out = len(SUBAREAS), len(labels)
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
            n_days = int(nc.variables["ice15_daily"].getncattr("n_days"))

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

        # Every variant, counted by release subarea and outcome.
        subarea = subarea_of(raster, d["release_lon"], d["release_lat"])
        counts = np.zeros((len(VARIANTS), n_sub, n_out), dtype=np.int32)
        for v, (parameter, value) in enumerate(VARIANTS):
            code = evaluate(pkg, d, coordinates, release, n_days, parameter, value)
            if parameter == "baseline" and not np.array_equal(code, stored):
                fail(f"the package gives another outcome than the file for "
                     f"{int((code != stored).sum())} particles: the clone "
                     "in KRICO_POST is not consistent with the dataset")
            pair = subarea.astype(np.int64) * n_out + code.astype(np.int64)
            counts[v] = np.bincount(pair, minlength=n_sub * n_out).reshape(
                n_sub, n_out)
        out.append({
            "name": path.name,
            "n": int(stored.size),
            "code_version": str(attrs.get("code_version")),
            "counts": counts,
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
    ap.add_argument("--out", default=str(HERE / "data" / "variant_counts.nc"))
    ap.add_argument("--jobs", type=int, default=1,
                    help="processes, one spawning year each (default 1)")
    ap.add_argument("--limit", type=int, default=None,
                    help="read only the first N cohorts (test)")
    ap.add_argument("--allow-incomplete", action="store_true",
                    help="accept a folder that does not hold the 3,848 cohorts")
    args = ap.parse_args()

    pkg = load_package()
    check_variants(pkg)
    labels = list(pkg.outcome.OUTCOME_MEANINGS)
    if labels[:2] != list(RECRUITS):
        sys.exit("ERROR: the first two outcomes of the package are not the "
                 "larvae ready for winter")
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
    names = [variant_name(*v) for v in VARIANTS]
    print(f"{len(paths)} cohort files in {folder}; {len(VARIANTS)} variants; "
          f"{jobs} process(es)")

    shape = (len(VARIANTS), SPAWNING_YEARS.size, N_SPAWNING_DAYS,
             len(SUBAREAS), len(labels))
    counts = np.zeros(shape, dtype=np.int32)
    has_data = np.zeros(shape[1:3], dtype=bool)
    release_dates = np.full(shape[1:3], "", dtype="U10")
    versions = set()

    def store(results):
        for r in results:
            year, day = place[r["name"]]
            if has_data[year, day]:
                raise ValueError(f"{r['name']}: two cohorts on the same "
                                 "spawning date")
            has_data[year, day] = True
            release_dates[year, day] = release_date(Path(r["name"])).isoformat()
            counts[:, year, day] = r["counts"]
            if not (r["counts"].sum(axis=(1, 2)) == r["n"]).all():
                raise RuntimeError(f"{r['name']}: a variant does not count "
                                   "every particle once")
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

    # The shelf/slope depth moves larvae between the first two outcomes
    # and changes no other.
    for v, (parameter, _) in enumerate(VARIANTS):
        if parameter != "shelf_depth":
            continue
        if not (np.array_equal(counts[v, ..., 2:], counts[0, ..., 2:])
                and np.array_equal(counts[v, ..., :2].sum(axis=-1),
                                   counts[0, ..., :2].sum(axis=-1))):
            raise RuntimeError(f"{names[v]} changes more than the location "
                               "of the larvae ready for winter")

    package = pkg.provenance.code_identity(allow_dirty=True)
    known = baseline_values(pkg)
    sums = folder / "SHA256SUMS"
    sums = sha256_file(sums) if sums.is_file() else "no SHA256SUMS in the folder"
    dims = ("variant", "year", "spawning_day", "release_subarea", "outcome")
    first = dt.date(2001, *FIRST_SPAWNING)          # a year without 29 February
    dates = [first + dt.timedelta(days=k) for k in range(N_SPAWNING_DAYS)]
    ds = xr.Dataset(
        data_vars={
            "counts": (dims, counts, {"long_name": "number of particles"}),
            "parameter": (dims[:1], np.array([p for p, _ in VARIANTS]), {
                "long_name": "the parameter that differs from the baseline"}),
            "value": (dims[:1], np.array([v for _, v in VARIANTS]), {
                "long_name": "its value in the variant"}),
            "baseline_value": (dims[:1], np.array(
                [known[p] for p, _ in VARIANTS]), {
                "long_name": "its value at the baseline"}),
            "has_data": (dims[1:3], has_data,
                         {"long_name": "a cohort exists on this spawning date"}),
            "release_date": (dims[1:3], release_dates,
                             {"long_name": "release date of the cohort"}),
        },
        coords={
            "variant": ("variant", np.array(names), {
                "comment": "the baseline first; in every other variant one "
                           "parameter differs from it"}),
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
            "outcome": ("outcome", np.array(labels), {
                "comment": "outcome under the variant, in the order of the "
                           "codes of the dataset; the first two are the "
                           "larvae ready for winter"}),
        },
        attrs={
            "title": "KRICO Paper 1, threshold variants: particles by "
                     "spawning date, release subarea and outcome under one "
                     "changed parameter of the classification at a time",
            "description": (
                "Outcome of every particle of dataset v3.0.0 (GLORYS12 sea "
                "ice) derived again from its stored diagnostics by the "
                "krico_recruitment package, one parameter differing from "
                "the baseline in each variant. The baseline is the stored "
                "outcome. The domain is the sum over the release subareas."),
            "dataset_version": DATASET_VERSION,
            "dataset_code_version": " ".join(sorted(versions)),
            "source_data_dir": str(folder),
            "source_sha256sums_sha256": sums,
            "source_comment": "the files are identified by the SHA256SUMS "
                              "file of their folder; they are not hashed "
                              "again here",
            "n_cohort_files": int(has_data.sum()),
            "n_particles": int(counts[0].sum(dtype=np.int64)),
            "package_repository": package["code_repository"],
            "package_commit": package["code_commit"],
            "package_version": package["code_version"],
            "code_repository": "https://github.com/ogourgue/krico-paper1",
            "code_commit": git("rev-parse", "HEAD"),
            "code_version": git("describe", "--tags", "--always", "--dirty"),
            "script": "TS_threshold_variants/aggregate.py",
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

    total = int(counts[0].sum(dtype=np.int64))
    ready = counts[..., :2].sum(axis=(1, 2, 3), dtype=np.int64)
    print(f"\n{int(has_data.sum())} cohorts, {total:,} particles")
    print("Larvae ready for winter, in % of all particles")
    print(f"  {'variant':24s} {'on-shelf/slope':>15s} {'both locations':>15s}")
    for v, name in enumerate(names):
        print(f"  {name:24s} {ready[v, 0] / total:15.2%} "
              f"{ready[v].sum() / total:15.2%}")


if __name__ == "__main__":
    main()
