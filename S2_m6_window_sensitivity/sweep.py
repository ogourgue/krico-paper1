"""
S2 sweep: the classification under a common closing date of the advance
detection (Text S2), from dataset v3.0.0.

The sea-ice advance is detected from 1 April to the end of tracking, 200
days after release. The opening date is the same for every cohort, the
closing date is not: the detection window lasts 63 days for the first
cohort (spawned on 22 October, released on 15 November, tracked to
3 June) and 182 days for the last one (spawned on 18 February, released on
14 March, tracked to 30 September). The outcomes decided at the advance
(the two classes of recruits and M5) and M6 are therefore not measured
over the same window through the season.

Here every cohort is held to the same closing date. For each cutoff, an
advance detected after that date is no advance, and the particle is M6, as
it would have been had tracking stopped there:

    counts[cutoff, year, spawning_day, release_subarea, outcome]

The outcome under a cutoff is computed by the krico_recruitment package
(classify.outcome_at_closing); this script holds the list of cutoffs and
counts. The cutoff of 30 September truncates no cohort: its counts must be
those of the stored outcome, which is checked.

What the truncation does and does not establish. It removes the advantage
of the late cohorts by taking away advances they did meet; it does not
give the early cohorts the advances they would meet after their 200 days.
The reported curve is biased low at its early end, so its peak is biased
late; a truncated curve is biased low at its late end, so its peak is
biased early. The two bracket the peak date; neither measures it
(compare.py).

Input:   $KRICO_POST/recruitment/data_v3.0_glorys12/YYYY_MM_DD.nc
Output:  data/window_sweep.nc

data/m6_window_sweep.csv and data/m6_ice_reachability.csv are the outputs
of the submitted version (dataset v2.0.0, by release date, domain only).
They are no longer produced by this script and stay until Text S2 is
rewritten.

Usage (about 25 minutes):
    export KRICO_POST=/path/to/krico-post-production
    python sweep.py
    python sweep.py --limit 40
    python sweep.py --cutoffs 06-03,07-03,08-03,09-30
"""

from __future__ import annotations

import argparse
import datetime as dt
import sys
from pathlib import Path

import numpy as np
import xarray as xr

import common

# Common closing dates, as MM-DD in the spawning year:
#   06-03  end of tracking of the first cohort: the shortest window
#   07-03  end of tracking of a release of 15 December
#   08-03  end of tracking of a release of 15 January
#   09-30  end of tracking of the last cohort: truncates nothing
DEFAULT_CUTOFFS = ("06-03", "07-03", "08-03", "09-30")
REFERENCE = "09-30"
OPENING = (4, 1)


def parse_cutoffs(text: str) -> list[str]:
    out = []
    for item in (t.strip() for t in text.split(",")):
        if not item:
            continue
        try:
            month, day = (int(p) for p in item.split("-"))
            dt.date(2001, month, day)
        except ValueError:
            sys.exit(f"ERROR: bad cutoff {item!r}: expected MM-DD, e.g. 06-03")
        if not OPENING < (month, day) <= (9, 30):
            sys.exit(f"ERROR: cutoff {item!r} must lie after 1 April, the "
                     "opening of the detection, and no later than 30 "
                     "September, the last tracked day")
        out.append(f"{month:02d}-{day:02d}")
    if not out:
        sys.exit("ERROR: no cutoff given")
    return sorted(set(out))


def closing_day(cohort: common.Cohort, cutoff: str) -> int:
    """Day index from release of the cutoff date of the cohort's season."""
    month, day = (int(p) for p in cutoff.split("-"))
    year = int(common.SPAWNING_YEARS[cohort.i_year])
    return (dt.date(year, month, day) - cohort.release).days


def sweep(folder: Path, pkg, cutoffs, limit=None, allow_incomplete=False,
          shapefile: Path = common.SHAPEFILE) -> xr.Dataset:
    classify = pkg.classify
    if not hasattr(classify, "outcome_at_closing"):
        sys.exit("ERROR: the krico_recruitment package in KRICO_POST has no "
                 "outcome_at_closing: git pull the branch paper1-revision "
                 "in $KRICO_POST")
    labels = pkg.outcome.OUTCOME_MEANINGS
    n_sub, n_out, n_cut = common.N_SUBAREAS, len(labels), len(cutoffs)
    lookup = common.SubareaLookup(shapefile)
    files = common.find_cohorts(folder, pkg.sea_ice.SPAWNING_OFFSET_DAYS,
                                limit, allow_incomplete)
    print(f"{len(files)} cohort files in {folder}, cutoffs "
          f"{', '.join(cutoffs)}")

    shape = (common.N_YEARS, common.N_SPAWNING_DAYS)
    counts = np.zeros((n_cut,) + shape + (n_sub, n_out), dtype=np.int32)
    demoted = np.zeros((n_cut,) + shape, dtype=np.int32)
    window = np.zeros((n_cut,) + shape, dtype=np.int16)
    grid = common.SeasonGrid()
    provenance = common.Provenance(folder, pkg,
                                   "S2_m6_window_sensitivity/sweep.py",
                                   lookup.shapefile)
    for k, cohort in enumerate(files, 1):
        loaded = common.read_pass1(cohort, pkg)
        d = loaded.d
        release = lookup(d["release_lon"], d["release_lat"])
        opening = pkg.sea_ice.find_april1_day_index(cohort.release,
                                                    loaded.n_days)
        for c, cutoff in enumerate(cutoffs):
            closing = closing_day(cohort, cutoff)
            code = classify.outcome_at_closing(d, closing, **loaded.coordinates)
            counts[c, cohort.i_year, cohort.day] = common.tally(
                (n_sub, n_out), release, code)
            demoted[c, cohort.i_year, cohort.day] = int(
                (code != d["outcome"]).sum())
            window[c, cohort.i_year, cohort.day] = max(
                0, min(closing, loaded.n_days - 1) - opening)
        grid.add(cohort, loaded.n)
        provenance.add(loaded)
        common.progress(k, len(files))

    if not (counts.sum(axis=(3, 4)) == grid.total[None]).all():
        raise RuntimeError("counts do not sum to the number of particles")
    if REFERENCE in cutoffs and demoted[cutoffs.index(REFERENCE)].any():
        raise RuntimeError(f"the cutoff {REFERENCE} changes some outcome: it "
                           "should truncate no cohort")

    dims = ("cutoff", "year", "spawning_day")
    ds = xr.Dataset(
        data_vars={
            "counts": (dims + ("release_subarea", "outcome"), counts, {
                "long_name": "number of particles with the advance "
                             "detection closed on the cutoff date"}),
            "demoted": (dims, demoted, {
                "long_name": "particles whose advance comes after the "
                             "cutoff date: recruits and M5 counted as M6"}),
            "window_days": (dims, window, {
                "units": "day",
                "long_name": "days from 1 April to the cutoff date or to "
                             "the end of tracking, whichever comes first"}),
            **grid.variables(),
        },
        coords={
            **common.season_coords(),
            "cutoff": ("cutoff", np.array(cutoffs), {
                "long_name": "common closing date of the advance "
                             "detection, MM-DD in the spawning year"}),
            "release_subarea": ("release_subarea", np.array(common.SUBAREAS)),
            "outcome": ("outcome", np.array(labels)),
        },
        attrs={**provenance.attributes(
            "KRICO Paper 1: particle counts under a common closing date of "
            "the advance detection",
            "Outcome of every particle of dataset v3.0.0 with the sea-ice "
            "advance detected from 1 April to a common cutoff date "
            "(krico_recruitment.classify.outcome_at_closing), counted by "
            "spawning date, release subarea and outcome."),
            "reference_cutoff": REFERENCE},
    )
    return ds


def main() -> None:
    here = Path(__file__).resolve().parent
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    common.add_arguments(ap)
    ap.add_argument("--cutoffs", default=",".join(DEFAULT_CUTOFFS),
                    help="comma-separated MM-DD closing dates (default: "
                         f"{','.join(DEFAULT_CUTOFFS)})")
    args = ap.parse_args()
    cutoffs = parse_cutoffs(args.cutoffs)

    pkg = common.package()
    folder = common.data_dir("glorys12", args.data)
    ds = sweep(folder, pkg, cutoffs, args.limit, args.allow_incomplete)
    common.write_aggregate(ds, Path(args.out) if args.out
                           else here / "data" / "window_sweep.nc")

    total = int(ds["total"].sum())
    recruits = ds["counts"].isel(outcome=[0, 1]).sum(
        ("year", "spawning_day", "release_subarea")).values
    print(f"\n{int(ds['has_data'].sum())} cohorts, {total:,} particles; "
          "in % of all particles")
    print(f"  {'cutoff':8s} {'demoted':>9s} {'on-shelf/slope':>15s} "
          f"{'both classes':>13s}")
    for c, cutoff in enumerate(cutoffs):
        print(f"  {cutoff:8s} {int(ds['demoted'][c].sum()) / total:9.2%} "
              f"{recruits[c, 0] / total:15.2%} {recruits[c].sum() / total:13.2%}")


if __name__ == "__main__":
    main()
