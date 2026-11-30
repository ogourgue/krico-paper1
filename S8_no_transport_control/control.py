"""
S8 control: the classification without transport, beside the
classification of the trajectories, from dataset v3.0.0 and the
release-cell files.

Every particle of the dataset is classified a second time as a larva held
where it was released: it stays in its release cell and experiences the
daily sea ice of that cell and the daily temperature of the model level
that holds its release depth, for the 201 days of a trajectory. The
diagnostics and the outcome of the held larva are computed by the
krico_recruitment package (no_transport.diagnostics, which passes the two
series through the function that reads a trajectory, then
classify.outcome), with the stored diagnostics of the 24 days before
release, which do not depend on transport. This script links the particles
to their cells and counts.

It is the calculation of a static grid on the cells and dates of the
releases. The difference between the two classifications of the same
particles is what transport does.

    counts_transported[variant, year, spawning_day, release_subarea, outcome]
    counts_control    [variant, year, spawning_day, release_subarea, outcome]
    paired[year, spawning_day, release_subarea, outcome, outcome_control]
    counts_column[year, spawning_day, release_subarea, outcome]

    counts_transported   the outcome with transport: the stored outcome
                         for the baseline, derived again from the stored
                         diagnostics for the other variants
    counts_control       the outcome of the held larva under the same
                         variant
    paired               at the baseline, each particle by its two
                         outcomes
    counts_column        at the baseline, the held larva developing with
                         the mean temperature of the upper 250 m of its
                         cell, as the larvae of Thorpe et al. (2019) do,
                         in place of the temperature at its own depth

Variants (VARIANTS below): the baseline and a few of those of
S4_threshold_sensitivity, to see whether the difference depends on the
parameters the classification is most sensitive to. --add and --only
change the list.

What holds by construction: a held larva never leaves the domain, and its
sea floor is that of its cell, so its recruits are in the on-shelf/slope
class except for the few particles linked to a deeper neighbour of their
release cell (about 40 per cohort, 0.007%). Read the control on both
classes together, on M4, M5 and M6.

Checks made for every cohort: the pass 1 file (read_pass1); the cell
index of every particle inside the release-cell file of its spawning
year, and equal to the cell found again from its release position; and
the sea ice at spawning stored in the pass 1 file equal to that of the
release-cell file at the particle's cell. The last two tie the two sets
together. Particles without a temperature at their cell and level on the
release day are counted (no_temperature).

Inputs:  $KRICO_POST/recruitment/data_v3.0_glorys12/YYYY_MM_DD.nc   pass 1
         $KRICO_GLORYS12_RELEASE_CELLS/glorys12_release_cells_YYYY.nc   pass 0
Output:  data/control_counts.nc

Usage (one spawning year per process; about 3 GB per process):
    export KRICO_POST=/path/to/krico-post-production
    export KRICO_GLORYS12_RELEASE_CELLS=/path/to/Pre/GLORYS12_RELEASE_CELLS
    python control.py --jobs 4
    python control.py --limit 3         # the first 3 cohorts, as a test
"""

from __future__ import annotations

import argparse
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import xarray as xr

import common

# (parameter, value), as in S4_threshold_sensitivity/sweep.py.
VARIANTS = [
    ("baseline", ""),
    ("m1_sic", "0.7"), ("m1_sic", "0.9"),
    ("rate", "0.80"), ("rate", "1.20"),
    ("advance_opening", "03-15"), ("advance_opening", "04-15"),
]


# Largest share of the particles of a cohort whose stored release cell may
# differ from the cell found again from the stored release position. On two
# cohorts of the dataset none differs.
MAX_SHARE_OFF_CELL = 1e-4


def variant_name(parameter: str, value: str) -> str:
    return parameter if parameter == "baseline" else f"{parameter}={value}"


def parse_variant(text: str) -> tuple[str, str]:
    if text == "baseline":
        return ("baseline", "")
    parameter, _, value = text.partition("=")
    if not value:
        raise argparse.ArgumentTypeError(f"{text!r}: expected PARAMETER=VALUE")
    return (parameter, value)


def evaluate(pkg, d, coordinates, release, n_days, parameter, value):
    """
    Outcome code of every particle under one variant, from diagnostics in
    stored form: those of a pass 1 file or those of the held larvae.
    """
    classify = pkg.classify
    if parameter == "baseline":
        return classify.outcome(d, **coordinates)
    if parameter == "advance_opening":
        month, day = (int(v) for v in value.split("-"))
        opening = pkg.sea_ice.find_opening_day_index(release, n_days, month, day)
        return classify.outcome_at_opening(d, opening, n_days, **coordinates)
    if parameter == "rate":
        clock = np.cumsum(pkg.development.A)
        slowest = clock[classify.BASELINE.stage - 1] / clock[-1]
        if float(value) < slowest:
            raise ValueError(f"rate {value} is below {slowest:.3f}, the "
                             "slowest factor the stored development can "
                             "answer for the baseline stage")
    if parameter == "m3_temperature":
        kwargs = {parameter: None if value == "off" else float(value)}
    elif parameter == "stage":
        kwargs = {parameter: pkg.development.STAGES.index(value)}
    elif parameter == "m4_days":
        kwargs = {parameter: int(value)}
    elif parameter in ("m1_sic", "m3_hatching_depth", "m4_sic", "rate",
                       "shelf_depth"):
        kwargs = {parameter: float(value)}
    else:
        raise ValueError(f"unknown parameter {parameter!r}")
    return classify.outcome(d, classify.Parameters(**kwargs), **coordinates)


def no_transport_module(pkg):
    import importlib
    try:
        return importlib.import_module("krico_recruitment.no_transport")
    except ImportError:
        sys.exit("ERROR: the krico_recruitment package in KRICO_POST has no "
                 "no_transport module: git pull the branch paper1-revision "
                 "in $KRICO_POST")


def held_diagnostics(no_transport, series, release, d, cell, level):
    """
    The diagnostics of a pass 1 file with the trajectory part replaced by
    that of the held larvae: (with the temperature of the level, with the
    column mean, particles with no temperature on the release day).

    The diagnostics are computed once per distinct pair of a cell and a
    level (per distinct cell for the column mean) and copied to the
    particles: held larvae of the same cell and level are identical.
    """
    key = cell * 64 + (level + 1)
    pairs, inverse = np.unique(key, return_inverse=True)
    found, missing = no_transport.diagnostics(
        series, release, pairs // 64, pairs % 64 - 1)
    at_level = dict(d)
    for name, values in found.items():
        at_level[name] = values[inverse]
    no_temperature = int(missing[inverse].sum())

    cells, inverse = np.unique(cell, return_inverse=True)
    found, _ = no_transport.diagnostics(series, release, cells)
    column = dict(d)
    for name, values in found.items():
        column[name] = values[inverse]
    return at_level, column, no_temperature


def process(paths: list[str], cells_dir: str, variants: list[tuple[str, str]],
            shapefile: str) -> list[dict]:
    """
    The counts of the cohorts of one spawning year, one dict per cohort.
    Runs in a process of its own: everything it needs is opened here.
    """
    pkg = common.package()
    no_transport = no_transport_module(pkg)
    pre_release = pkg.pre_release
    labels = pkg.outcome.OUTCOME_MEANINGS
    n_sub, n_out = common.N_SUBAREAS, len(labels)
    lookup = common.SubareaLookup(Path(shapefile))
    offset = pkg.sea_ice.SPAWNING_OFFSET_DAYS
    cohorts = common.find_cohorts(Path(paths[0]).parent, offset,
                                  allow_incomplete=True)
    cohorts = [c for c in cohorts if str(c.path) in set(paths)]
    series, out = None, []
    for k, cohort in enumerate(cohorts, 1):
        if k % 20 == 0:
            print(f"    spawning year {int(common.SPAWNING_YEARS[cohort.i_year])}: "
                  f"{k} / {len(cohorts)} cohorts", flush=True)
        loaded = common.read_pass1(cohort, pkg)
        d, coordinates = loaded.d, loaded.coordinates
        cells_path = pre_release.release_cells_path(cells_dir, cohort.release)
        if series is None or series.static["path"] != cells_path:
            series = no_transport.Series(pre_release.open_static(cells_path))
        static = series.static

        cell = d["release_cell"].astype(np.int64)
        if cell.min() < 0 or cell.max() >= static["n_cell"]:
            raise ValueError(f"{cohort.name}: release_cell outside "
                             f"{cells_path.name}")
        # The two sets describe the same particles. The stored cell is the
        # grid point of this file nearest to the release position (a few
        # particles within rounding of a midpoint may differ), and the sea
        # ice at spawning of the pass 1 file is that of this file at the
        # particle's cell.
        located = pre_release.locate(static, d["release_lon"], d["release_lat"])
        if (located != cell).sum() > max(5, MAX_SHARE_OFF_CELL * cell.size):
            raise ValueError(
                f"{cohort.name}: release_cell is not the cell of the release "
                f"position in {cells_path.name} for "
                f"{int((located != cell).sum())} particles: the two sets do "
                "not go together")
        ice = series.ice()[pre_release.day_index(static, cohort.spawning)][cell]
        stored = d["sic_spawning"]
        if not np.array_equal(ice, stored, equal_nan=True):
            raise ValueError(
                f"{cohort.name}: the sea ice at spawning of the pass 1 file "
                f"differs from {cells_path.name} for "
                f"{int((~((ice == stored) | (np.isnan(ice) & np.isnan(stored)))).sum())}"
                " particles: the two sets do not go together")
        level = no_transport.levels(static, d["release_depth"])
        at_level, column, no_temperature = held_diagnostics(
            no_transport, series, cohort.release, d, cell, level)

        release = lookup(d["release_lon"], d["release_lat"])
        transported = np.zeros((len(variants), n_sub, n_out), dtype=np.int32)
        control = np.zeros_like(transported)
        for v, (parameter, value) in enumerate(variants):
            with_transport = evaluate(pkg, d, coordinates, cohort.release,
                                      loaded.n_days, parameter, value)
            held = evaluate(pkg, at_level, coordinates, cohort.release,
                            loaded.n_days, parameter, value)
            transported[v] = common.tally((n_sub, n_out), release, with_transport)
            control[v] = common.tally((n_sub, n_out), release, held)
            if parameter == "baseline":
                if not np.array_equal(with_transport, d["outcome"]):
                    raise RuntimeError(f"{cohort.name}: the baseline differs "
                                       "from the stored outcome")
                paired = common.tally((n_sub, n_out, n_out), release,
                                      with_transport, held)
        out.append({
            "name": cohort.name, "n": loaded.n,
            "code_version": str(loaded.attrs.get("code_version")),
            "cells_version": str(static["code_version"]),
            "transported": transported, "control": control, "paired": paired,
            "column": common.tally(
                (n_sub, n_out), release,
                evaluate(pkg, column, coordinates, cohort.release,
                         loaded.n_days, "baseline", "")),
            "no_temperature": no_temperature})
    return out


def run(folder: Path, cells_dir: Path, pkg, variants, jobs=1, limit=None,
        allow_incomplete=False,
        shapefile: Path = common.SHAPEFILE) -> xr.Dataset:
    no_transport = no_transport_module(pkg)
    labels = pkg.outcome.OUTCOME_MEANINGS
    n_sub, n_out, n_var = common.N_SUBAREAS, len(labels), len(variants)
    files = common.find_cohorts(folder, pkg.sea_ice.SPAWNING_OFFSET_DAYS,
                                limit, allow_incomplete)
    print(f"{len(files)} cohort files in {folder}; release cells in "
          f"{cells_dir}; {n_var} variants; {jobs} process(es)")
    by_year: dict[int, list[common.Cohort]] = {}
    for cohort in files:
        by_year.setdefault(cohort.i_year, []).append(cohort)
    for i_year, cohorts in by_year.items():
        path = pkg.pre_release.release_cells_path(cells_dir, cohorts[0].release)
        if not path.is_file():
            sys.exit(f"ERROR: {path} is missing")

    season = (common.N_YEARS, common.N_SPAWNING_DAYS)
    transported = np.zeros((n_var,) + season + (n_sub, n_out), dtype=np.int32)
    control = np.zeros_like(transported)
    paired = np.zeros(season + (n_sub, n_out, n_out), dtype=np.int32)
    column = np.zeros(season + (n_sub, n_out), dtype=np.int32)
    no_temperature = np.zeros(season, dtype=np.int32)
    grid = common.SeasonGrid()
    versions, cells_versions, n_particles = set(), set(), 0
    place = {c.name: c for c in files}

    def store(results):
        nonlocal n_particles
        for r in results:
            cohort = place[r["name"]]
            y, day = cohort.i_year, cohort.day
            transported[:, y, day] = r["transported"]
            control[:, y, day] = r["control"]
            paired[y, day] = r["paired"]
            column[y, day] = r["column"]
            no_temperature[y, day] = r["no_temperature"]
            grid.add(cohort, r["n"])
            versions.add(r["code_version"])
            cells_versions.add(r["cells_version"])
            n_particles += r["n"]

    started = time.time()
    tasks = [([str(c.path) for c in cohorts], str(cells_dir), variants,
              str(shapefile)) for cohorts in by_year.values()]
    if jobs == 1:
        for k, task in enumerate(tasks, 1):
            store(process(*task))
            print(f"  {k} / {len(tasks)} spawning years, "
                  f"{(time.time() - started) / 60:.0f} min", flush=True)
    else:
        with ProcessPoolExecutor(max_workers=jobs) as pool:
            for k, results in enumerate(pool.map(process, *zip(*tasks)), 1):
                store(results)
                print(f"  {k} / {len(tasks)} spawning years, "
                      f"{(time.time() - started) / 60:.0f} min", flush=True)

    for name, table in (("transported", transported), ("control", control)):
        if not (table.sum(axis=(3, 4)) == grid.total[None]).all():
            raise RuntimeError(f"counts_{name} do not sum to the number of "
                               "particles")
    if not ((paired.sum(axis=4) == transported[0]).all()
            and (paired.sum(axis=3) == control[0]).all()):
        raise RuntimeError("the paired table does not give back the two "
                           "baseline counts")

    provenance = common.Provenance(folder, pkg,
                                   "S8_no_transport_control/control.py",
                                   shapefile)
    provenance.code_versions = versions
    provenance.n_files, provenance.n_particles = len(files), n_particles
    dims = ("year", "spawning_day", "release_subarea")
    sums = Path(cells_dir) / "SHA256SUMS"
    ds = xr.Dataset(
        data_vars={
            "counts_transported": (("variant",) + dims + ("outcome",),
                                   transported, {
                "long_name": "number of particles by outcome of the "
                             "trajectory, under each variant"}),
            "counts_control": (("variant",) + dims + ("outcome",), control, {
                "long_name": "number of particles by outcome of the larva "
                             "held in its release cell, with the "
                             "temperature at its release depth, under "
                             "each variant"}),
            "paired": (dims + ("outcome", "outcome_control"), paired, {
                "long_name": "number of particles by outcome of the "
                             "trajectory and outcome of the held larva, "
                             "at the baseline"}),
            "counts_column": (dims + ("outcome",), column, {
                "long_name": "number of particles by outcome of the held "
                             "larva developing with the mean temperature "
                             "of the upper layer of its cell, at the "
                             "baseline",
                "column_depth_m": float(no_transport.COLUMN_DEPTH)}),
            "no_temperature": (("year", "spawning_day"), no_temperature, {
                "long_name": "particles with no temperature at their cell "
                             "and level on the release day"}),
            "parameter": (("variant",), np.array([p for p, _ in variants])),
            "value": (("variant",), np.array([v for _, v in variants])),
            **grid.variables(),
        },
        coords={
            **common.season_coords(),
            "variant": ("variant", np.array([variant_name(p, v)
                                             for p, v in variants])),
            "release_subarea": ("release_subarea", np.array(common.SUBAREAS)),
            "outcome": ("outcome", np.array(labels)),
            "outcome_control": ("outcome_control", np.array(labels)),
        },
        attrs={**provenance.attributes(
            "KRICO Paper 1: particle counts with and without transport",
            "Every particle of dataset v3.0.0 (GLORYS12 sea ice) by its "
            "outcome and by the outcome of a larva held in its release "
            "cell, which experiences the daily sea ice and temperature of "
            "that cell (krico_recruitment.no_transport), by spawning "
            "date and release subarea."),
            "release_cells_dir": str(cells_dir),
            "release_cells_sha256sums_sha256": (
                common.sha256_file(sums) if sums.is_file()
                else "no SHA256SUMS in the folder"),
            "release_cells_code_version": " ".join(sorted(cells_versions))},
    )
    return ds


def main() -> None:
    here = Path(__file__).resolve().parent
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    common.add_arguments(ap)
    ap.add_argument("--cells", default=None,
                    help="folder of the release-cell files (default: "
                         "$KRICO_GLORYS12_RELEASE_CELLS)")
    ap.add_argument("--jobs", type=int, default=1,
                    help="processes, one spawning year each (default 1)")
    ap.add_argument("--add", action="append", default=[], type=parse_variant,
                    metavar="PARAMETER=VALUE", help="one more variant")
    ap.add_argument("--only", default=None,
                    help="comma-separated variants to run instead of the list")
    args = ap.parse_args()

    cells_dir = args.cells or os.environ.get("KRICO_GLORYS12_RELEASE_CELLS")
    if not cells_dir or not Path(cells_dir).is_dir():
        sys.exit("ERROR: give the folder of the release-cell files with "
                 "--cells, or set KRICO_GLORYS12_RELEASE_CELLS")
    variants = ([parse_variant(t) for t in args.only.split(",")]
                if args.only else list(VARIANTS))
    variants += [v for v in args.add if v not in variants]
    if ("baseline", "") not in variants:
        variants.insert(0, ("baseline", ""))
    variants.sort(key=lambda v: v != ("baseline", ""))      # baseline first

    pkg = common.package()
    folder = common.data_dir("glorys12", args.data)
    ds = run(folder, Path(cells_dir), pkg, variants, max(1, args.jobs),
             args.limit, args.allow_incomplete)
    common.write_aggregate(ds, Path(args.out) if args.out
                           else here / "data" / "control_counts.nc")

    total = int(ds["total"].sum())
    print(f"\n{int(ds['has_data'].sum())} cohorts, {total:,} particles; "
          f"{int(ds['no_temperature'].sum()):,} with no temperature at "
          "their cell and level")
    sums = {name: ds[name].isel(variant=0).sum(
        ("year", "spawning_day", "release_subarea")).values
        for name in ("counts_transported", "counts_control")}
    column = ds["counts_column"].sum(
        ("year", "spawning_day", "release_subarea")).values
    print("Baseline, in % of all particles")
    print(f"  {'outcome':26s} {'with transport':>15s} {'held':>8s} "
          f"{'held, column':>13s}")
    for j, label in enumerate(ds["outcome"].values):
        print(f"  {label:26s} {sums['counts_transported'][j] / total:15.2%} "
              f"{sums['counts_control'][j] / total:8.2%} "
              f"{column[j] / total:13.2%}")


if __name__ == "__main__":
    main()
