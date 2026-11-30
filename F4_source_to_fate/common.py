"""
Helpers shared by the scripts written for dataset v3.0.0.

THIS FILE IS COPIED, IDENTICAL, IN EVERY FOLDER WHOSE SCRIPTS USE IT, so
that each folder can be read and run on its own. Change one copy and copy
it to the others; the copies must stay identical:

    shasum -a 256 */common.py

Four parts:

1. The spawning-date axis
2. The CCAMLR subareas: names, order, and the 0.05 degree raster rule
3. The cohort files: found, read and checked; counting; provenance
4. Recruitment potential by spawning date: curves, season mean, peak

The scripts only count particles. Every rule of the classification is
evaluated by the krico_recruitment package of krico-post-production, which
package() imports from $KRICO_POST/recruitment.
"""

from __future__ import annotations

import datetime as dt
import hashlib
import os
import re
import subprocess
import sys
from dataclasses import dataclass
from pathlib import Path

import netCDF4
import numpy as np
import pandas as pd
import xarray as xr

REPOSITORY_ROOT = Path(__file__).resolve().parents[1]
REPOSITORY_URL = "https://github.com/ogourgue/krico-paper1"

# ===========================================================================
# 1. The spawning-date axis
# ===========================================================================
#
# A cohort is released as calyptopis I a fixed number of days after spawning
# (24, the constant of krico-post-production; each cohort file gives its own
# spawning date in the attribute m1_spawning_date). The figures and tables
# are drawn against the spawning date, not the release date.
#
#     spawning year Y   spawning from 22 October of Y-1 to 18 February of Y
#                       (19 February in a leap year), released from
#                       15 November of Y-1 to 14 March of Y
#     spawning day      days since 22 October of Y-1: 0 to 119, and 120 in a
#                       leap year
#
# The index follows the calendar date of spawning. No spawning date is a
# 29 February, so every cohort has a place on the axis, including the eight
# released on a 29 February. Day 120 (19 February) exists in the eight leap
# years only: a climatology over days 0 to 119 uses 3,840 of the 3,848
# cohorts and leaves out the eight spawned on a 19 February.
#
# This differs from the release-day index of the v2.0.0 aggregations, which
# left out the 29 February releases and gave the releases of 1 to 14 March
# the same index in every year. In a leap year those releases were spawned
# one calendar day later than in the other years (6 to 19 February against
# 5 to 18 February); here they are placed on their own spawning dates.

SPAWNING_YEARS = np.arange(1994, 2026)
N_YEARS = SPAWNING_YEARS.size

FIRST_SPAWNING = (10, 22)      # month, day
N_SPAWNING_DAYS = 121          # day 120 (19 February) in leap years only
N_COMMON_DAYS = 120            # days present in every spawning year

FIRST_RELEASE = (11, 15)
LAST_RELEASE = (3, 14)


def spawning_year(spawning_date: dt.date) -> int:
    """Spawning year of a spawning date: the year in which the season ends."""
    return spawning_date.year + 1 if spawning_date.month >= 7 else spawning_date.year


def spawning_day(spawning_date: dt.date) -> int:
    """Days since 22 October of the year before the spawning year."""
    start = dt.date(spawning_year(spawning_date) - 1, *FIRST_SPAWNING)
    return (spawning_date - start).days


def axis_position(spawning_date: dt.date) -> tuple[int, int]:
    """
    (year index, spawning day) of a spawning date on the axis. Raises
    ValueError for a date outside the 32 seasons.
    """
    year = spawning_year(spawning_date)
    day = spawning_day(spawning_date)
    i_year = year - int(SPAWNING_YEARS[0])
    if not (0 <= i_year < N_YEARS and 0 <= day < N_SPAWNING_DAYS):
        raise ValueError(f"spawning date {spawning_date} is outside the "
                         f"seasons {SPAWNING_YEARS[0]} to {SPAWNING_YEARS[-1]}")
    return i_year, day


def date_of_day(day: int) -> dt.date:
    """Calendar date of a spawning day, in a year without 29 February."""
    return dt.date(2001, *FIRST_SPAWNING) + dt.timedelta(days=int(day))


def date_label(day: int) -> str:
    """'22 October' for day 0, '5 January' for day 75."""
    d = date_of_day(day)
    return f"{d.day} {d.strftime('%B')}"


def expected_release_dates() -> list[dt.date]:
    """Release dates of the 3,848 cohorts, in order."""
    dates = []
    for year in SPAWNING_YEARS:
        day = dt.date(int(year) - 1, *FIRST_RELEASE)
        last = dt.date(int(year), *LAST_RELEASE)
        while day <= last:
            dates.append(day)
            day += dt.timedelta(days=1)
    return dates


# ===========================================================================
# 2. The CCAMLR subareas
# ===========================================================================
#
# The rule is the 0.05 degree raster of the CCAMLR shapefile: a position
# takes the subarea of the raster cell that holds it, and a raster cell takes
# the subarea whose polygon contains its centre. Subarea 48.6 is split at
# 60 S. The raster is finer than the model grid (1/12 degree). It is the rule
# of the per-subarea aggregates of krico-paper2 (FS1_ice_product/aggregate.py),
# from which build_lookup and assign_subarea are taken unchanged.
#
# The names are ours: CCAMLR gives its subareas numbers and coordinates.

SHAPEFILE = REPOSITORY_ROOT / "ccamlr-data" / "CCAMLR_ASD_EPSG4326.shp"
SHAPE_FIELD = "GAR_Long_L"
SUBAREA_CODES = ["48.1", "48.2", "48.3", "48.4", "48.5", "48.6", "88.3"]
SPLIT_LAT_486 = -60.0

# Order of the subarea dimension, west to east; "outside" is last.
SUBAREAS = ["88.3", "48.1", "48.2", "48.3", "48.4", "48.5", "48.6N", "48.6S",
            "outside"]
N_SUBAREAS = len(SUBAREAS)
OUTSIDE = SUBAREAS.index("outside")

SUBAREA_NAMES = {
    "88.3": "Bellingshausen Sea",
    "48.1": "Antarctic Peninsula",
    "48.2": "South Orkney Islands",
    "48.3": "South Georgia",
    "48.4": "South Sandwich Islands",
    "48.5": "Weddell Sea",
    "48.6N": "Bouvet",
    "48.6S": "Dronning Maud Land",
    "outside": "Outside the subareas",
}

# Lookup raster: the model domain with a small margin.
LOOKUP_RES = 0.05
LON_MIN, LON_MAX = -116.0, 41.0
LAT_MIN, LAT_MAX = -79.0, -39.0


def build_lookup(shp_path: Path = SHAPEFILE):
    """
    Rasterise the subarea polygons. Returns (labels[n_lat, n_lon] int8,
    lon_edges, lat_edges). A cell holds the index of its subarea in
    SUBAREAS; OUTSIDE where no polygon contains the cell centre.
    """
    import geopandas as gpd
    import shapely
    from shapely.ops import unary_union

    ccamlr = gpd.read_file(shp_path)
    ccamlr = ccamlr[ccamlr[SHAPE_FIELD].isin(SUBAREA_CODES)]

    lon_edges = np.arange(LON_MIN, LON_MAX + LOOKUP_RES / 2, LOOKUP_RES)
    lat_edges = np.arange(LAT_MIN, LAT_MAX + LOOKUP_RES / 2, LOOKUP_RES)
    lon_c = 0.5 * (lon_edges[:-1] + lon_edges[1:])
    lat_c = 0.5 * (lat_edges[:-1] + lat_edges[1:])
    LON, LAT = np.meshgrid(lon_c, lat_c)

    labels = np.full(LON.shape, OUTSIDE, dtype=np.int8)
    for code in SUBAREA_CODES:
        rows = ccamlr[ccamlr[SHAPE_FIELD] == code]
        if rows.empty:
            print(f"WARNING: subarea {code} not in shapefile", file=sys.stderr)
            continue
        geom = unary_union(rows.geometry.values)
        inside = shapely.contains_xy(geom, LON, LAT) & (labels == OUTSIDE)
        if code == "48.6":
            labels[inside & (LAT >= SPLIT_LAT_486)] = SUBAREAS.index("48.6N")
            labels[inside & (LAT < SPLIT_LAT_486)] = SUBAREAS.index("48.6S")
        else:
            labels[inside] = SUBAREAS.index(code)
    return labels, lon_edges, lat_edges


def assign_subarea(labels, lon_edges, lat_edges, lon, lat):
    """
    Subarea index of each position; OUTSIDE for a missing position or one
    off the raster.
    """
    lon = np.asarray(lon)
    lat = np.asarray(lat)
    out = np.full(lon.shape, OUTSIDE, dtype=np.int8)
    ok = np.isfinite(lon) & np.isfinite(lat)
    i = np.searchsorted(lat_edges, lat[ok], side="right") - 1
    j = np.searchsorted(lon_edges, lon[ok], side="right") - 1
    inb = (i >= 0) & (i < labels.shape[0]) & (j >= 0) & (j < labels.shape[1])
    vals = np.full(int(ok.sum()), OUTSIDE, dtype=np.int8)
    vals[inb] = labels[i[inb], j[inb]]
    out[ok] = vals
    return out


class SubareaLookup:
    """The raster, built once: SubareaLookup()(lon, lat) gives subarea indices."""

    def __init__(self, shp_path: Path = SHAPEFILE):
        self.shapefile = Path(shp_path)
        self.labels, self.lon_edges, self.lat_edges = build_lookup(shp_path)

    def __call__(self, lon, lat):
        return assign_subarea(self.labels, self.lon_edges, self.lat_edges, lon, lat)


# ===========================================================================
# 3. The cohort files of dataset v3.0.0
# ===========================================================================
#
# Two sets of the dataset are read by krico-paper1, each named explicitly:
#
#     glorys12   $KRICO_POST/recruitment/data_v3.0_glorys12/   pass 1, outcome
#                and diagnostics, GLORYS12 sea ice
#     chl        $KRICO_POST/recruitment/data_v3.0_chl/        pass 2,
#                chlorophyll indices
#
# KRICO_POST is a clone of krico-post-production (branch paper1-revision
# until the release of v3.0.0) that holds the data folders under
# recruitment/. The krico_recruitment package is imported from that clone,
# so that the function that produced the stored outcome is the function that
# evaluates any variant here.
#
# Each pass 1 file is checked when it is read (read_pass1):
#   - dataset version, sea-ice source and outcome labels are those expected;
#   - the release date of the file is the date in its name, and its spawning
#     date is that date minus the offset of the package;
#   - the outcome recomputed by the package from the stored diagnostics, at
#     the baseline, equals the stored outcome for every particle. This fails
#     if the clone is not at a commit consistent with the files.

SETS = {"glorys12": "data_v3.0_glorys12", "chl": "data_v3.0_chl"}
DATASET_VERSION = "3.0.0"
SIC_SOURCE = {"glorys12": "GLORYS12"}

COHORT_FILENAME_RE = re.compile(r"^(\d{4})_(\d{2})_(\d{2})\.nc$")


# ---------------------------------------------------------------------------
# Where things are
# ---------------------------------------------------------------------------

def post_root() -> Path:
    root = os.environ.get("KRICO_POST")
    if not root:
        sys.exit("ERROR: KRICO_POST is not set. Set it to the clone of "
                 "krico-post-production that holds recruitment/data_v3.0_*:\n"
                 "  export KRICO_POST=/path/to/krico-post-production")
    return Path(root)


def package():
    """
    The krico_recruitment package of $KRICO_POST. Returns the package
    module; classify, io, outcome and the others are its submodules.
    """
    path = str(post_root() / "recruitment")
    if path not in sys.path:
        sys.path.insert(0, path)
    import importlib
    pkg = importlib.import_module("krico_recruitment")
    for name in ("classify", "io", "outcome", "sea_ice", "filters",
                 "development", "provenance"):
        importlib.import_module(f"krico_recruitment.{name}")
    here = Path(pkg.__file__).resolve()
    if Path(path).resolve() not in here.parents:
        sys.exit(f"ERROR: krico_recruitment was imported from {here}, not "
                 f"from {path}. Remove the other copy from the Python path.")
    return pkg


def data_dir(set_name: str, override: str | None = None) -> Path:
    """Folder of one set; override is the --data argument of a script."""
    path = (Path(override) if override
            else post_root() / "recruitment" / SETS[set_name])
    if not path.is_dir():
        sys.exit(f"ERROR: data folder not found: {path}")
    return path


# ---------------------------------------------------------------------------
# Cohort files
# ---------------------------------------------------------------------------

@dataclass(frozen=True)
class Cohort:
    path: Path
    release: dt.date
    spawning: dt.date
    i_year: int          # index along SPAWNING_YEARS
    day: int             # spawning day, 0 = 22 October

    @property
    def name(self) -> str:
        return self.path.name


def find_cohorts(folder: Path, offset_days: int, limit: int | None = None,
         allow_incomplete: bool = False) -> list[Cohort]:
    """
    The cohort files of a folder, in order of release, each placed on the
    spawning-date axis. Unless allow_incomplete or limit is given, the
    folder must hold exactly the 3,848 cohorts of the dataset.
    """
    found = {}
    for path in sorted(folder.iterdir()):
        m = COHORT_FILENAME_RE.match(path.name)
        if m:
            found[dt.date(*(int(g) for g in m.groups()))] = path
    if not found:
        sys.exit(f"ERROR: no cohort file (YYYY_MM_DD.nc) in {folder}")
    if not (allow_incomplete or limit):
        expected = set(expected_release_dates())
        missing = sorted(expected - set(found))
        extra = sorted(set(found) - expected)
        if missing or extra:
            sys.exit(f"ERROR: {folder} does not hold the {len(expected)} "
                     f"cohorts of the dataset: {len(missing)} missing "
                     f"(first {missing[:3]}), {len(extra)} unexpected "
                     f"(first {extra[:3]}). Use --allow-incomplete for a "
                     "partial folder.")
    out = []
    for release, path in sorted(found.items()):
        spawning = release - dt.timedelta(days=offset_days)
        i_year, day = axis_position(spawning)
        out.append(Cohort(path, release, spawning, i_year, day))
    return out[:limit] if limit else out


@dataclass
class Pass1:
    cohort: Cohort
    d: dict                  # raw arrays, the form classify.outcome expects
    coordinates: dict        # hatching_depths, ice_thresholds
    attrs: dict              # global attributes of the file
    n: int                   # number of particles
    n_days: int              # daily values per trajectory (201)


def read_pass1(cohort: Cohort, pkg, set_name: str = "glorys12") -> Pass1:
    """Read one pass 1 file and check it (see the module docstring)."""
    classify, io = pkg.classify, pkg.io
    d, coordinates = io.read_diagnostics(cohort.path)
    with netCDF4.Dataset(cohort.path) as nc:
        attrs = {k: nc.getncattr(k) for k in nc.ncattrs()}
        flags = str(nc.variables["outcome"].getncattr("flag_meanings"))
        n_days = int(nc.variables["ice15_daily"].getncattr("n_days"))
    name = cohort.name

    def fail(message):
        raise ValueError(f"{name}: {message}")

    if str(attrs.get("dataset_version")) != DATASET_VERSION:
        fail(f"dataset_version is {attrs.get('dataset_version')!r}, "
             f"expected {DATASET_VERSION!r}")
    if str(attrs.get("sic_source")) != SIC_SOURCE[set_name]:
        fail(f"sic_source is {attrs.get('sic_source')!r}, expected "
             f"{SIC_SOURCE[set_name]!r}: not the {set_name} set")
    if flags.split() != list(pkg.outcome.OUTCOME_MEANINGS):
        fail("outcome labels differ from those of the package")
    if str(attrs.get("release_date"))[:10] != cohort.release.isoformat():
        fail(f"release_date is {attrs.get('release_date')!r}")
    if str(attrs.get("m1_spawning_date")) != cohort.spawning.isoformat():
        fail(f"m1_spawning_date is {attrs.get('m1_spawning_date')!r}, "
             f"expected {cohort.spawning.isoformat()}")
    stored = d["outcome"]
    recomputed = classify.outcome(d, **coordinates)
    if not np.array_equal(recomputed, stored):
        fail(f"the package gives another outcome than the file for "
             f"{int((recomputed != stored).sum())} particles: the clone in "
             "KRICO_POST is not consistent with the dataset")
    return Pass1(cohort, d, coordinates, attrs, int(stored.size), n_days)


# ---------------------------------------------------------------------------
# Counting
# ---------------------------------------------------------------------------

def tally(shape: tuple[int, ...], *indices) -> np.ndarray:
    """
    Number of particles in each cell of a table: indices are one integer
    array per dimension of shape, all over the particle dimension.
    """
    flat = np.ravel_multi_index(
        tuple(np.asarray(i, dtype=np.int64) for i in indices), shape)
    return np.bincount(flat, minlength=int(np.prod(shape))).reshape(shape)


# ---------------------------------------------------------------------------
# Provenance of an aggregate
# ---------------------------------------------------------------------------

def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with Path(path).open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def _git(*args) -> str:
    try:
        done = subprocess.run(["git", "-C", str(REPOSITORY_ROOT), *args],
                              check=True, capture_output=True, text=True)
    except (FileNotFoundError, subprocess.CalledProcessError):
        return "unknown"
    return done.stdout.strip()


class Provenance:
    """
    Collects, over the files read, what identifies the dataset, and gives
    the global attributes of the aggregate.
    """

    def __init__(self, folder: Path, pkg, script: str, shapefile: Path | None):
        self.folder = Path(folder)
        self.pkg = pkg
        self.script = script
        self.shapefile = shapefile
        self.code_versions: set[str] = set()
        self.n_files = 0
        self.n_particles = 0

    def add(self, loaded: Pass1) -> None:
        self.code_versions.add(str(loaded.attrs.get("code_version")))
        self.n_files += 1
        self.n_particles += loaded.n

    def attributes(self, title: str, description: str) -> dict:
        sums = self.folder / "SHA256SUMS"
        package = self.pkg.provenance.code_identity(allow_dirty=True)
        attrs = {
            "title": title,
            "description": description,
            "dataset_version": DATASET_VERSION,
            "dataset_code_version": " ".join(sorted(self.code_versions)),
            "source_data_dir": str(self.folder),
            "source_sha256sums_sha256": (sha256_file(sums) if sums.is_file()
                                         else "no SHA256SUMS in the folder"),
            "source_comment": "the cohort files are identified by the "
                              "SHA256SUMS file of their folder; they are "
                              "not hashed again here",
            "n_cohort_files": self.n_files,
            "n_particles": self.n_particles,
            "package_repository": package["code_repository"],
            "package_commit": package["code_commit"],
            "package_version": package["code_version"],
            "code_repository": REPOSITORY_URL,
            "code_commit": _git("rev-parse", "HEAD"),
            "code_version": _git("describe", "--tags", "--always", "--dirty"),
            "script": self.script,
            "created": dt.datetime.now(dt.timezone.utc)
                         .strftime("%Y-%m-%dT%H:%M:%SZ"),
        }
        if self.shapefile is not None:
            attrs["shapefile"] = self.shapefile.name
            attrs["shapefile_sha256"] = sha256_file(self.shapefile)
            attrs["subarea_rule"] = (
                "0.05 degree raster of the CCAMLR shapefile; 48.6 split at "
                "60 S (common.py)")
        return attrs


# ---------------------------------------------------------------------------
# Coordinates shared by the aggregates
# ---------------------------------------------------------------------------

def season_coords() -> dict:
    return {
        "year": ("year", SPAWNING_YEARS.astype(np.int32), {
            "long_name": "spawning year",
            "comment": "year Y: spawning from 22 October of Y-1 to 18 "
                       "February of Y (19 February in a leap year)"}),
        "spawning_day": ("spawning_day",
                         np.arange(N_SPAWNING_DAYS, dtype=np.int32), {
            "long_name": "spawning day",
            "comment": "days since 22 October; day 120 (19 February) exists "
                       "in leap years only; release is spawning plus 24 days"}),
        "spawning_date": ("spawning_day",
                          np.array([date_label(k) for k in
                                    range(N_SPAWNING_DAYS)])),
    }


class SeasonGrid:
    """has_data, total and release_date on (year, spawning_day)."""

    def __init__(self):
        shape = (N_YEARS, N_SPAWNING_DAYS)
        self.has_data = np.zeros(shape, dtype=bool)
        self.total = np.zeros(shape, dtype=np.int64)
        self.release_date = np.full(shape, "", dtype="U10")

    def add(self, cohort: Cohort, n: int) -> None:
        if self.has_data[cohort.i_year, cohort.day]:
            raise ValueError(f"{cohort.name}: two cohorts on the same "
                             "spawning date")
        self.has_data[cohort.i_year, cohort.day] = True
        self.total[cohort.i_year, cohort.day] = n
        self.release_date[cohort.i_year, cohort.day] = cohort.release.isoformat()

    def variables(self) -> dict:
        dims = ("year", "spawning_day")
        return {
            "total": (dims, self.total,
                      {"long_name": "number of particles released"}),
            "has_data": (dims, self.has_data,
                         {"long_name": "a cohort exists on this spawning date"}),
            "release_date": (dims, self.release_date,
                             {"long_name": "release date of the cohort"}),
        }


def write_aggregate(ds: xr.Dataset, path: Path) -> None:
    """Write an aggregate, compressed, under a temporary name first."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    encoding = {v: {"zlib": True, "complevel": 5} for v in ds.data_vars
                if ds[v].dtype.kind in "iufb"}
    tmp = path.with_name(path.name + ".part")
    ds.to_netcdf(tmp, encoding=encoding)
    os.replace(tmp, path)
    print(f"Wrote {path} ({path.stat().st_size / 1e6:.1f} MB)")


def add_arguments(parser) -> None:
    """Arguments common to the scripts that read the cohort files."""
    parser.add_argument("--data", default=None,
                        help="folder of the pass 1 files (default: "
                             "$KRICO_POST/recruitment/data_v3.0_glorys12)")
    parser.add_argument("--out", default=None, help="output file")
    parser.add_argument("--limit", type=int, default=None,
                        help="read only the first N cohorts (test)")
    parser.add_argument("--allow-incomplete", action="store_true",
                        help="accept a folder that does not hold the 3,848 "
                             "cohorts")


def progress(k: int, n: int, every: int = 200) -> None:
    if k % every == 0 or k == n:
        print(f"  {k} / {n} cohorts", flush=True)


# ===========================================================================
# 4. Recruitment potential by spawning date
# ===========================================================================
#
# Definitions:
#
#     curve        recruits as a share of the subarea's own releases, per
#                  spawning date: the mean over the spawning years of the
#                  rate of each cohort
#     season mean  mean of the curve over the 120 spawning dates that exist
#                  in every year (22 October to 18 February)
#     peak         largest value of the curve over those dates, and its date
#
# for two readings of recruitment: the on-shelf/slope class alone, and both
# classes. Also the off-shelf/slope share of the recruits (from the two
# season means) and the contribution of each subarea to the domain season
# mean (its recruits over the releases of the whole domain), which sums to
# the domain value.

RECRUIT_ON = "recruit_on_shelf_slope"
RECRUIT_OFF = "recruit_off_shelf_slope"


def mean_curve(recruits: np.ndarray, releases: np.ndarray, has_data: np.ndarray):
    """
    Mean over the years of recruits / releases, per spawning day.

    recruits, releases : (year, spawning_day); has_data : same, bool.
    Returns (curve, n_years) over spawning_day; NaN where no year has data.
    A cohort that released nothing in the subarea does not count.
    """
    ok = has_data & (releases > 0)
    rate = np.where(ok, recruits / np.maximum(releases, 1), np.nan)
    n_years = ok.sum(axis=0)
    with np.errstate(invalid="ignore"):
        curve = np.where(n_years > 0, np.nansum(rate, axis=0)
                         / np.maximum(n_years, 1), np.nan)
    return curve, n_years


def summarise(counts: np.ndarray, has_data: np.ndarray, labels: list[str],
              names: list[str] = SUBAREAS):
    """
    counts : (year, spawning_day, release_subarea, outcome)
    Returns (summary, curve table) as two DataFrames.
    """
    on, off = labels.index(RECRUIT_ON), labels.index(RECRUIT_OFF)
    days = slice(0, N_COMMON_DAYS)
    releases = counts.sum(axis=3)                       # year, day, subarea
    domain_releases = releases.sum(axis=2)
    readings = {"on_shelf_slope": counts[..., on],
                "both_classes": counts[..., on] + counts[..., off]}

    rows, table = [], {"spawning_day": np.arange(N_SPAWNING_DAYS),
                       "spawning_date": [date_label(k) for k in
                                         range(N_SPAWNING_DAYS)]}
    regions = [(name, k) for k, name in enumerate(names)] + [("domain", None)]
    for name, k in regions:
        row = {"subarea": name,
               "name": "Domain" if k is None else SUBAREA_NAMES.get(name, name)}
        own = domain_releases if k is None else releases[:, :, k]
        row["releases_per_cohort"] = (float(own[has_data].mean())
                                      if has_data.any() else np.nan)
        means = {}
        for reading, values in readings.items():
            recruits = values.sum(axis=2) if k is None else values[:, :, k]
            curve, n_years = mean_curve(recruits, own, has_data)
            table[f"{name}_{reading}"] = 100 * curve
            part = curve[days]
            if np.isfinite(part).any():
                peak = int(np.nanargmax(part))
                means[reading] = float(np.nanmean(part))
                row[f"{reading}_mean_pct"] = 100 * means[reading]
                row[f"{reading}_peak_pct"] = 100 * float(part[peak])
                row[f"{reading}_peak_date"] = date_label(peak)
            else:
                means[reading] = np.nan
            # Contribution to the domain value: over the domain's releases.
            contribution, _ = mean_curve(recruits, domain_releases, has_data)
            row[f"{reading}_domain_points"] = 100 * float(
                np.nanmean(contribution[days]))
        both = means.get("both_classes", np.nan)
        row["off_shelf_slope_share_pct"] = (
            100 * (1 - means["on_shelf_slope"] / both) if both and both > 0
            else np.nan)
        rows.append(row)
        if k is None:
            table["n_years"] = n_years
    return pd.DataFrame(rows), pd.DataFrame(table)


CONSTRAINTS = {
    "M1": ("M1_spawning_under_ice",),
    "M3": ("M3_cold_sensitivity",),
    "M4": ("M4_calyptopis_starvation",),
    "M5": ("M5_overwintering_stage",),
    "M6": ("M6_overwintering_habitat", "censored"),
}


def outcome_shares(counts: np.ndarray, has_data: np.ndarray, labels: list[str],
                   names: list[str] = SUBAREAS) -> pd.DataFrame:
    """
    Season-mean share of each outcome in the releases of each subarea and
    of the domain, in %, and the dominant constraint: the largest of M1,
    M3, M4, M5 and M6, with the censored particles counted in M6 as in the
    figures. Shares are means over the years, then over the 120 common
    spawning dates, as the curves.

    counts : (year, spawning_day, release_subarea, outcome)
    """
    days = slice(0, N_COMMON_DAYS)
    releases = counts.sum(axis=3)
    rows = []
    for name, k in [(n, i) for i, n in enumerate(names)] + [("domain", None)]:
        own = releases.sum(axis=2) if k is None else releases[:, :, k]
        row = {"subarea": name}
        for j, label in enumerate(labels):
            values = counts[..., j].sum(axis=2) if k is None else counts[:, :, k, j]
            curve, _ = mean_curve(values, own, has_data)
            part = curve[days]
            row[f"{label}_pct"] = (100 * float(np.nanmean(part))
                                   if np.isfinite(part).any() else np.nan)
        grouped = {c: sum(row[f"{label}_pct"] for label in members)
                   for c, members in CONSTRAINTS.items()}
        row["dominant_constraint"] = (max(grouped, key=grouped.get)
                                      if np.isfinite(list(grouped.values())).all()
                                      else "")
        rows.append(row)
    return pd.DataFrame(rows)
