"""
The cohort files of dataset v3.0.0, found, read and checked.

Two sets of the dataset are read by krico-paper1, each named explicitly:

    glorys12   $KRICO_POST/recruitment/data_v3.0_glorys12/   pass 1, outcome
               and diagnostics, GLORYS12 sea ice
    chl        $KRICO_POST/recruitment/data_v3.0_chl/        pass 2,
               chlorophyll indices

KRICO_POST is a clone of krico-post-production (branch paper1-revision
until the release of v3.0.0) that holds the data folders under
recruitment/. The krico_recruitment package is imported from that clone,
so that the function that produced the stored outcome is the function that
evaluates any variant here.

Each pass 1 file is checked when it is read (read_pass1):
  - dataset version, sea-ice source and outcome labels are those expected;
  - the release date of the file is the date in its name, and its spawning
    date is that date minus the offset of the package;
  - the outcome recomputed by the package from the stored diagnostics, at
    the baseline, equals the stored outcome for every particle. This fails
    if the clone is not at a commit consistent with the files.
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
import xarray as xr

from krico_paper1 import season

SETS = {"glorys12": "data_v3.0_glorys12", "chl": "data_v3.0_chl"}
DATASET_VERSION = "3.0.0"
SIC_SOURCE = {"glorys12": "GLORYS12"}

COHORT_FILENAME_RE = re.compile(r"^(\d{4})_(\d{2})_(\d{2})\.nc$")
REPOSITORY_ROOT = Path(__file__).resolve().parents[1]
REPOSITORY_URL = "https://github.com/ogourgue/krico-paper1"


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
    i_year: int          # index along season.SPAWNING_YEARS
    day: int             # spawning day, 0 = 22 October

    @property
    def name(self) -> str:
        return self.path.name


def find(folder: Path, offset_days: int, limit: int | None = None,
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
        expected = set(season.expected_release_dates())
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
        i_year, day = season.position(spawning)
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
                "60 S (krico_paper1/subareas.py)")
        return attrs


# ---------------------------------------------------------------------------
# Coordinates shared by the aggregates
# ---------------------------------------------------------------------------

def season_coords() -> dict:
    return {
        "year": ("year", season.SPAWNING_YEARS.astype(np.int32), {
            "long_name": "spawning year",
            "comment": "year Y: spawning from 22 October of Y-1 to 18 "
                       "February of Y (19 February in a leap year)"}),
        "spawning_day": ("spawning_day",
                         np.arange(season.N_SPAWNING_DAYS, dtype=np.int32), {
            "long_name": "spawning day",
            "comment": "days since 22 October; day 120 (19 February) exists "
                       "in leap years only; release is spawning plus 24 days"}),
        "spawning_date": ("spawning_day",
                          np.array([season.label(k) for k in
                                    range(season.N_SPAWNING_DAYS)])),
    }


class SeasonGrid:
    """has_data, total and release_date on (year, spawning_day)."""

    def __init__(self):
        shape = (season.N_YEARS, season.N_SPAWNING_DAYS)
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


def write(ds: xr.Dataset, path: Path) -> None:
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
