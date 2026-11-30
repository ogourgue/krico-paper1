"""
S7 aggregation: the chlorophyll indices of pass 2, by spawning date,
release subarea and outcome, from dataset v3.0.0.

Chlorophyll is a diagnostic: it changes no outcome. Pass 2 stores, for
every particle and for two periods of its life (the calyptopis window and
the furcilia window), the mean chlorophyll at its positions in a satellite
climatology and in a model hindcast, under several definitions. This
script reduces every one of them, so that the choice of the index shown in
the paper needs no other pass over the files.

Indices (INDICES below), each for the two windows
    satellite_mean, satellite_median           no minimum count
    satellite_mean_min10, satellite_median_min10
                                               days resting on at least 10
                                               observations only
    model_surface, model_mean_200m             every day with a model value
    model_at_depth                             at the depth of the particle
    model_surface_matched, model_surface_matched_min10
                                               on the days counted in the
                                               satellite index only

A particle has a value of an index when at least one day of its window
holds one. Three reductions:

1. By cohort, over all particles released in a subarea, whatever their
   outcome:

       n_window[window, year, spawning_day, release_subarea]
       n, n_positive, sum, sum_log10
            [index, window, year, spawning_day, release_subarea]

   n_window counts the particles whose window holds at least one day with
   a position; n those with a value; sum the sum of their values;
   sum_log10 the sum of the decimal logarithm of the values above zero,
   which n_positive counts. Arithmetic and geometric means per cohort
   follow, and the share of particles with a value.

2. Over the years, by outcome, as a distribution:

       histogram[index, window, spawning_day, release_subarea, outcome, bin]

   in bins of a tenth of a decade from 0.001 to 100 mg m-3 (bin_edges;
   the first bin holds everything below, the last everything at or above
   100). Medians and other quantiles by outcome follow, to the width of a
   bin.

3. The two products on the same days. For the particles whose matched
   model index covers exactly the days of their satellite index, the
   satellite mean against the matched model surface value:

       agreement[min_count, window, release_subarea, satellite_bin, model_bin]
       agreement_moments[min_count, window, release_subarea, moment]

   with the moments n, sum x, sum y, sum x2, sum y2 and sum xy of
   x = log10(satellite) and y = log10(model).

Each pass 2 file is checked when it is read (read_pass2): dataset version,
release date, the same particles in the same order as the pass 1 file,
and the two bounds of the windows (calyptopis_end_day, advance_day) equal
to those of pass 1. No rule is evaluated here.

Inputs:  $KRICO_POST/recruitment/data_v3.0_glorys12/YYYY_MM_DD.nc   pass 1
         $KRICO_POST/recruitment/data_v3.0_chl/YYYY_MM_DD.nc        pass 2
Output:  data/chlorophyll.nc

Usage (reads both sets once):
    export KRICO_POST=/path/to/krico-post-production
    python aggregate.py
    python aggregate.py --limit 40      # the first 40 cohorts, as a test
"""

from __future__ import annotations

import argparse
from pathlib import Path

import netCDF4
import numpy as np
import xarray as xr

import common

# name, variable of the value, variable of its days, minimum count
# (None for a variable without the min_count dimension).
INDICES = [
    ("satellite_mean", "chl_satellite_mean", "chl_satellite_days", 1),
    ("satellite_mean_min10", "chl_satellite_mean", "chl_satellite_days", 10),
    ("satellite_median", "chl_satellite_median", "chl_satellite_days", 1),
    ("satellite_median_min10", "chl_satellite_median", "chl_satellite_days", 10),
    ("model_surface", "chl_model_surface", "chl_model_days", None),
    ("model_mean_200m", "chl_model_mean_200m", "chl_model_days", None),
    ("model_at_depth", "chl_model_at_depth", "chl_model_at_depth_days", None),
    ("model_surface_matched", "chl_model_surface_matched", "chl_matched_days", 1),
    ("model_surface_matched_min10", "chl_model_surface_matched",
     "chl_matched_days", 10),
]
MIN_COUNTS = (1, 10)

# Bin edges, mg m-3: a tenth of a decade from 0.001 to 100.
BIN_EDGES = 10.0 ** (np.arange(51) / 10.0 - 3.0)
N_BINS = BIN_EDGES.size + 1

MOMENTS = ("n", "sum_x", "sum_y", "sum_x2", "sum_y2", "sum_xy")


def bin_of(values) -> np.ndarray:
    """Bin index: 0 below the first edge, N_BINS - 1 at or above the last."""
    return np.searchsorted(BIN_EDGES, np.asarray(values, dtype=np.float64),
                           side="right")


def read_pass2(folder: Path, loaded: common.Pass1, pkg) -> dict:
    """
    The pass 2 file of a cohort as raw arrays, checked against its pass 1
    file. Raises ValueError when a check fails.
    """
    cohort = loaded.cohort
    path = Path(folder) / cohort.name

    def fail(message):
        raise ValueError(f"{path}: {message}")

    if not path.is_file():
        fail("no pass 2 file for this cohort")
    with netCDF4.Dataset(path) as nc:
        nc.set_auto_maskandscale(False)
        v = {name: np.asarray(var[:]) for name, var in nc.variables.items()}
        attrs = {k: nc.getncattr(k) for k in nc.ncattrs()}
        windows = str(nc.variables["window"].getncattr("flag_meanings")).split()
    if str(attrs.get("dataset_version")) != common.DATASET_VERSION:
        fail(f"dataset_version is {attrs.get('dataset_version')!r}, expected "
             f"{common.DATASET_VERSION!r}")
    if str(attrs.get("release_date"))[:10] != cohort.release.isoformat():
        fail(f"release_date is {attrs.get('release_date')!r}")
    if windows != list(pkg.chlorophyll.WINDOWS):
        fail(f"windows are {windows}, expected {list(pkg.chlorophyll.WINDOWS)}")
    if tuple(int(c) for c in v["min_count"]) != MIN_COUNTS:
        fail(f"minimum counts are {v['min_count'].tolist()}, expected "
             f"{list(MIN_COUNTS)}")
    if not np.array_equal(v["particle"], loaded.d["particle"]):
        fail("the particles are not those of the pass 1 file, in its order")
    for name in ("calyptopis_end_day", "advance_day"):
        if not np.array_equal(v[name], loaded.d[name]):
            fail(f"{name} differs from the pass 1 file for "
                 f"{int((v[name] != loaded.d[name]).sum())} particles")
    for _, value, days, _ in INDICES:
        if not np.array_equal(np.isfinite(v[value]), v[days] > 0):
            fail(f"{value} does not hold a value exactly where {days} "
                 "counts a day")
    v["_code_version"] = str(attrs.get("code_version"))
    return v


def index_arrays(v: dict, k: int, w: int):
    """(values, has a value) of index k over window w, per particle."""
    _, value, _, min_count = INDICES[k]
    values = v[value][:, w] if min_count is None else \
        v[value][:, w, MIN_COUNTS.index(min_count)]
    return values, np.isfinite(values)


def aggregate(folder: Path, chl_folder: Path, pkg, limit=None,
              allow_incomplete=False,
              shapefile: Path = common.SHAPEFILE) -> xr.Dataset:
    import importlib
    importlib.import_module("krico_recruitment.chlorophyll")
    labels = pkg.outcome.OUTCOME_MEANINGS
    windows = list(pkg.chlorophyll.WINDOWS)
    n_sub, n_out = common.N_SUBAREAS, len(labels)
    n_idx, n_win, n_mc = len(INDICES), len(windows), len(MIN_COUNTS)
    lookup = common.SubareaLookup(shapefile)
    files = common.find_cohorts(folder, pkg.sea_ice.SPAWNING_OFFSET_DAYS,
                                limit, allow_incomplete)
    print(f"{len(files)} cohort files in {folder}; pass 2 in {chl_folder}")

    season = (common.N_YEARS, common.N_SPAWNING_DAYS)
    n_window = np.zeros((n_win,) + season + (n_sub,), dtype=np.int32)
    n = np.zeros((n_idx, n_win) + season + (n_sub,), dtype=np.int32)
    n_positive = np.zeros_like(n)
    total = np.zeros(n.shape, dtype=np.float64)
    total_log = np.zeros(n.shape, dtype=np.float64)
    histogram = np.zeros((n_idx, n_win, common.N_SPAWNING_DAYS, n_sub, n_out,
                          N_BINS), dtype=np.int32)
    agreement = np.zeros((n_mc, n_win, n_sub, N_BINS, N_BINS), dtype=np.int32)
    moments = np.zeros((n_mc, n_win, n_sub, len(MOMENTS)), dtype=np.float64)
    grid = common.SeasonGrid()
    provenance = common.Provenance(folder, pkg, "S7_chlorophyll/aggregate.py",
                                   lookup.shapefile)
    chl_versions: set[str] = set()

    for k_file, cohort in enumerate(files, 1):
        loaded = common.read_pass1(cohort, pkg)
        d = loaded.d
        v = read_pass2(chl_folder, loaded, pkg)
        chl_versions.add(v["_code_version"])
        release = lookup(d["release_lon"], d["release_lat"]).astype(np.int64)
        outcome = d["outcome"].astype(np.int64)
        y, day = cohort.i_year, cohort.day
        for w in range(n_win):
            n_window[w, y, day] = np.bincount(
                release[v["window_days"][:, w] > 0], minlength=n_sub)
            for k in range(n_idx):
                values, has = index_arrays(v, k, w)
                x = values[has].astype(np.float64)
                sub = release[has]
                positive = x > 0
                n[k, w, y, day] = np.bincount(sub, minlength=n_sub)
                total[k, w, y, day] = np.bincount(sub, weights=x,
                                                  minlength=n_sub)
                n_positive[k, w, y, day] = np.bincount(sub[positive],
                                                       minlength=n_sub)
                total_log[k, w, y, day] = np.bincount(
                    sub[positive], weights=np.log10(x[positive]),
                    minlength=n_sub)
                histogram[k, w, day] += common.tally(
                    (n_sub, n_out, N_BINS), sub, outcome[has], bin_of(x))
            # The two products on the same days.
            for c in range(n_mc):
                satellite = v["chl_satellite_mean"][:, w, c].astype(np.float64)
                model = v["chl_model_surface_matched"][:, w, c].astype(np.float64)
                days = v["chl_satellite_days"][:, w, c]
                same = (days > 0) & (v["chl_matched_days"][:, w, c] == days)
                agreement[c, w] += common.tally(
                    (n_sub, N_BINS, N_BINS), release[same],
                    bin_of(satellite[same]), bin_of(model[same]))
                both = same & (satellite > 0) & (model > 0)
                x, yy = np.log10(satellite[both]), np.log10(model[both])
                for m, weights in enumerate((None, x, yy, x * x, yy * yy,
                                             x * yy)):
                    moments[c, w, :, m] += np.bincount(
                        release[both], weights=weights, minlength=n_sub)
        grid.add(cohort, loaded.n)
        provenance.add(loaded)
        common.progress(k_file, len(files))

    sums = chl_folder / "SHA256SUMS"
    cohort_dims = ("year", "spawning_day", "release_subarea")
    index_dims = ("index", "window") + cohort_dims
    mg = {"units": "mg m-3"}
    ds = xr.Dataset(
        data_vars={
            "n_window": (("window",) + cohort_dims, n_window, {
                "long_name": "particles whose window holds at least one "
                             "day with a position"}),
            "n": (index_dims, n, {
                "long_name": "particles with a value of the index"}),
            "n_positive": (index_dims, n_positive, {
                "long_name": "particles with a value above zero"}),
            "sum": (index_dims, total, {
                **mg, "long_name": "sum of the index over the particles "
                                   "with a value"}),
            "sum_log10": (index_dims, total_log, {
                "long_name": "sum of log10 of the index (mg m-3) over the "
                             "particles with a value above zero"}),
            "histogram": (("index", "window", "spawning_day",
                           "release_subarea", "outcome", "bin"), histogram, {
                "long_name": "particles by value of the index, over the "
                             "spawning years"}),
            "agreement": (("min_count", "window", "release_subarea",
                           "satellite_bin", "model_bin"), agreement, {
                "long_name": "particles by satellite mean and by matched "
                             "model surface value, where the two cover the "
                             "same days"}),
            "agreement_moments": (("min_count", "window", "release_subarea",
                                   "moment"), moments, {
                "long_name": "moments of x = log10(satellite mean) and "
                             "y = log10(matched model surface value) over "
                             "the particles counted in agreement with both "
                             "values above zero"}),
            "bin_edges": (("bin_edge",), BIN_EDGES, {
                **mg, "long_name": "edges of the bins",
                "comment": "bin 0 holds the values below the first edge; "
                           "bin k those from edge k - 1 (included) to edge "
                           "k (excluded); the last bin those at or above "
                           "the last edge"}),
            "index_variable": (("index",), np.array([i[1] for i in INDICES])),
            "index_days_variable": (("index",), np.array([i[2] for i in INDICES])),
            "index_min_count": (("index",), np.array(
                [0 if i[3] is None else i[3] for i in INDICES], dtype=np.int16), {
                "long_name": "minimum number of observations behind a "
                             "satellite value; 0 where it does not apply"}),
            **grid.variables(),
        },
        coords={
            **common.season_coords(),
            "index": ("index", np.array([i[0] for i in INDICES])),
            "window": ("window", np.array(windows)),
            "min_count": ("min_count", np.array(MIN_COUNTS, dtype=np.int16)),
            "release_subarea": ("release_subarea", np.array(common.SUBAREAS)),
            "outcome": ("outcome", np.array(labels)),
            "moment": ("moment", np.array(MOMENTS)),
        },
        attrs={**provenance.attributes(
            "KRICO Paper 1: chlorophyll indices by spawning date, release "
            "subarea and outcome",
            "Reductions of the per-particle chlorophyll indices of pass 2 "
            "of dataset v3.0.0, joined to the outcomes of pass 1 (GLORYS12 "
            "sea ice): sums and counts per cohort and release subarea, "
            "distributions by outcome, and the two products on the same "
            "days."),
            "chl_data_dir": str(chl_folder),
            "chl_sha256sums_sha256": (common.sha256_file(sums) if sums.is_file()
                                      else "no SHA256SUMS in the folder"),
            "chl_code_version": " ".join(sorted(chl_versions))},
    )
    return ds


def main() -> None:
    here = Path(__file__).resolve().parent
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    common.add_arguments(ap)
    ap.add_argument("--chl", default=None,
                    help="folder of the pass 2 files (default: "
                         "$KRICO_POST/recruitment/data_v3.0_chl)")
    args = ap.parse_args()

    pkg = common.package()
    folder = common.data_dir("glorys12", args.data)
    chl_folder = common.data_dir("chl", args.chl)
    ds = aggregate(folder, chl_folder, pkg, args.limit, args.allow_incomplete)
    common.write_aggregate(ds, Path(args.out) if args.out
                           else here / "data" / "chlorophyll.nc")

    released = int(ds["total"].sum())
    print(f"\n{int(ds['has_data'].sum())} cohorts, {released:,} particles")
    print(f"  {'index':30s} " + " ".join(
        f"{w + ': with a value, mean':>32s}" for w in ds["window"].values))
    for k, name in enumerate(ds["index"].values):
        cells = []
        for w in range(ds.sizes["window"]):
            count = int(ds["n"][k, w].sum())
            window = int(ds["n_window"][w].sum())
            mean = float(ds["sum"][k, w].sum()) / count if count else np.nan
            cells.append(f"{count / max(window, 1):20.1%} {mean:8.3f} mg")
        print(f"  {name:30s} " + " ".join(cells))


if __name__ == "__main__":
    main()
