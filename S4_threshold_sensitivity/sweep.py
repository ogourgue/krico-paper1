"""
S4 sweep: the classification under one changed parameter at a time.

For each cohort, the outcome of every particle is derived again from the
diagnostics stored in dataset v3.0.0, once per variant, and counted by
spawning date, release subarea and outcome:

    counts[variant, year, spawning_day, release_subarea, outcome]

Every outcome is computed by the krico_recruitment package
(classify.outcome, and classify.outcome_at_opening for the opening date of
the advance detection): this script holds the list of variants and counts.
The first variant is the baseline, whose outcome is the stored one.

Variants (VARIANTS below; one parameter differs from the baseline in each):

    m1_sic              sea ice at spawning that prevents it (baseline 0.80)
    m3_temperature      cold limit of the descent and ascent (baseline -1;
                        "off" switches M3 off)
    m3_hatching_depth   hatching depth of the M3 column means (baseline 1000)
    m4_sic              sea ice that starves a calyptopis (baseline 0.40)
    m4_days             days under that ice (baseline 10)
    rate                factor on the development rate (baseline 1)
    stage               stage required at the advance (baseline FIV); the
                        exact equivalents of two points of the rate curve
    shelf_depth         sea-floor depth separating the two classes of
                        recruits (baseline 2000)
    advance_opening     date from which the advance may be detected
                        (baseline 1 April), as MM-DD

What the dataset cannot answer is refused by the package, not here: the
rate combined with another M4 threshold, an M4 ice threshold or a hatching
depth that is not stored, and an opening date combined with another stage,
shelf/slope depth or rate. One refusal is made here, from the stage table
of the package: a rate below 0.633, which the stored development cannot
answer because it saturates at the end of furcilia VI
(development.apply_rate).

The rate variants are slightly approximate (the stored development is
rescaled, not integrated again); see development.apply_rate.

Input:   $KRICO_POST/recruitment/data_v3.0_glorys12/YYYY_MM_DD.nc
Output:  data/sweep.nc

Usage (about 2 seconds per cohort for the default list, 2 hours in all):
    export KRICO_POST=/path/to/krico-post-production
    python sweep.py
    python sweep.py --limit 40
    python sweep.py --add m1_sic=0.75 --add advance_opening=03-01
    python sweep.py --only baseline,m1_sic=0.7,m1_sic=0.9
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import xarray as xr

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from krico_paper1 import cohorts, season, subareas  # noqa: E402

# (parameter, value). The name of a variant is "parameter=value".
VARIANTS = [
    ("baseline", ""),
    ("m1_sic", "0.7"), ("m1_sic", "0.9"),
    ("m3_temperature", "off"), ("m3_temperature", "-1.5"),
    ("m3_temperature", "-0.5"),
    ("m3_hatching_depth", "530"),
    ("m4_sic", "0.2"), ("m4_sic", "0.3"), ("m4_sic", "0.5"), ("m4_sic", "0.6"),
    ("m4_days", "5"), ("m4_days", "15"),
    *[("rate", f"{r:.2f}") for r in (0.65, 0.70, 0.75, 0.80, 0.85, 0.90, 0.95,
                                     1.05, 1.10, 1.15, 1.20)],
    ("stage", "FIII"), ("stage", "FV"),
    ("shelf_depth", "1500"), ("shelf_depth", "3000"),
    ("advance_opening", "03-15"), ("advance_opening", "04-15"),
]


def variant_name(parameter: str, value: str) -> str:
    return parameter if parameter == "baseline" else f"{parameter}={value}"


def parse_variant(text: str) -> tuple[str, str]:
    if text == "baseline":
        return ("baseline", "")
    parameter, _, value = text.partition("=")
    if not value:
        raise argparse.ArgumentTypeError(f"{text!r}: expected PARAMETER=VALUE")
    return (parameter, value)


def evaluate(pkg, loaded, parameter: str, value: str) -> np.ndarray:
    """Outcome code of every particle of a cohort under one variant."""
    classify = pkg.classify
    d, coordinates = loaded.d, loaded.coordinates
    if parameter == "baseline":
        return classify.outcome(d, **coordinates)
    if parameter == "advance_opening":
        month, day = (int(v) for v in value.split("-"))
        if not hasattr(classify, "outcome_at_opening"):
            sys.exit("ERROR: the krico_recruitment package in KRICO_POST has "
                     "no outcome_at_opening: git pull the branch "
                     "paper1-revision in $KRICO_POST")
        opening = pkg.sea_ice.find_opening_day_index(
            loaded.cohort.release, loaded.n_days, month, day)
        return classify.outcome_at_opening(d, opening, loaded.n_days,
                                           **coordinates)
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


def sweep(folder: Path, pkg, variants, limit=None, allow_incomplete=False,
          shapefile: Path = subareas.SHAPEFILE) -> xr.Dataset:
    labels = pkg.outcome.OUTCOME_MEANINGS
    n_sub, n_out, n_var = subareas.N_SUBAREAS, len(labels), len(variants)
    lookup = subareas.Lookup(shapefile)
    files = cohorts.find(folder, pkg.sea_ice.SPAWNING_OFFSET_DAYS, limit,
                         allow_incomplete)
    print(f"{len(files)} cohort files in {folder}, {n_var} variants")

    counts = np.zeros((n_var, season.N_YEARS, season.N_SPAWNING_DAYS,
                       n_sub, n_out), dtype=np.int32)
    changed = np.zeros(n_var, dtype=np.int64)
    grid = cohorts.SeasonGrid()
    provenance = cohorts.Provenance(folder, pkg,
                                    "S4_threshold_sensitivity/sweep.py",
                                    lookup.shapefile)
    for k, cohort in enumerate(files, 1):
        loaded = cohorts.read_pass1(cohort, pkg)
        d = loaded.d
        release = lookup(d["release_lon"], d["release_lat"])
        for v, (parameter, value) in enumerate(variants):
            code = evaluate(pkg, loaded, parameter, value)
            counts[v, cohort.i_year, cohort.day] = cohorts.tally(
                (n_sub, n_out), release, code)
            changed[v] += int((code != d["outcome"]).sum())
        grid.add(cohort, loaded.n)
        provenance.add(loaded)
        cohorts.progress(k, len(files), every=100)

    if not (counts.sum(axis=(3, 4)) == grid.total[None]).all():
        raise RuntimeError("counts do not sum to the number of particles")
    if variants[0][0] == "baseline" and changed[0] != 0:
        raise RuntimeError("the baseline variant differs from the stored outcome")

    baseline = pkg.classify.BASELINE
    ds = xr.Dataset(
        data_vars={
            "counts": (("variant", "year", "spawning_day", "release_subarea",
                        "outcome"), counts, {
                "long_name": "number of particles under each variant"}),
            "changed": (("variant",), changed, {
                "long_name": "particles whose outcome differs from the "
                             "stored outcome"}),
            "parameter": (("variant",), np.array([p for p, _ in variants])),
            "value": (("variant",), np.array([v for _, v in variants])),
            **grid.variables(),
        },
        coords={
            **cohorts.season_coords(),
            "variant": ("variant", np.array([variant_name(p, v)
                                             for p, v in variants])),
            "release_subarea": ("release_subarea", np.array(subareas.SUBAREAS)),
            "outcome": ("outcome", np.array(labels)),
        },
        attrs={
            **provenance.attributes(
                "KRICO Paper 1: particle counts under one changed parameter "
                "at a time",
                "Outcome of every particle derived again from the stored "
                "diagnostics of dataset v3.0.0 by the krico_recruitment "
                "package, one parameter differing from the baseline in "
                "each variant, counted by spawning date, release subarea "
                "and outcome."),
            "baseline": ", ".join(
                f"{name}={getattr(baseline, name)}"
                for name in baseline.__dataclass_fields__)
                + ", stage index " + str(baseline.stage) + " is "
                + pkg.development.STAGES[baseline.stage]
                + ", advance_opening=04-01",
        },
    )
    return ds


def main() -> None:
    here = Path(__file__).resolve().parent
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    cohorts.add_arguments(ap)
    ap.add_argument("--add", action="append", default=[], type=parse_variant,
                    metavar="PARAMETER=VALUE", help="one more variant")
    ap.add_argument("--only", default=None,
                    help="comma-separated variants to run instead of the list")
    args = ap.parse_args()

    variants = ([parse_variant(t) for t in args.only.split(",")]
                if args.only else list(VARIANTS))
    variants += [v for v in args.add if v not in variants]
    if ("baseline", "") not in variants:
        variants.insert(0, ("baseline", ""))
    variants.sort(key=lambda v: v != ("baseline", ""))      # baseline first

    pkg = cohorts.package()
    folder = cohorts.data_dir("glorys12", args.data)
    ds = sweep(folder, pkg, variants, args.limit, args.allow_incomplete)
    cohorts.write(ds, Path(args.out) if args.out else here / "data" / "sweep.nc")

    total = int(ds["total"].sum())
    recruits = ds["counts"].isel(outcome=[0, 1]).sum(
        ("year", "spawning_day", "release_subarea")).values
    print(f"\n{int(ds['has_data'].sum())} cohorts, {total:,} particles; "
          "recruits in % of all particles")
    print(f"  {'variant':28s} {'on-shelf/slope':>15s} {'both classes':>13s} "
          f"{'changed':>9s}")
    for v, name in enumerate(ds["variant"].values):
        print(f"  {name:28s} {recruits[v, 0] / total:15.2%} "
              f"{recruits[v].sum() / total:13.2%} "
              f"{int(ds['changed'].values[v]) / total:9.2%}")


if __name__ == "__main__":
    main()
