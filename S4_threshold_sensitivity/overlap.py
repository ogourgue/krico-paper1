"""
S4 overlap: how many particles meet more than one criterion, and what the
order of the rules hides.

The classification applies the rules in a fixed order (M1, M3, M4, then
the state at the advance or at the end of tracking), so a particle removed
by an early rule is never tested by a later one. Here each criterion is
evaluated for every particle, whatever the others say, and the
combinations are counted by spawning date and release subarea:

    counts[year, spawning_day, release_subarea,
           m1, m3, m4, advance_first, end_state]

    m1, m3, m4     0 or 1: the particle meets the criterion of the rule
    end_state      what the particle would be if M1, M3 and M4 removed
                   nothing: recruit on or off the shelf/slope, M5, M6,
                   censored or exited
    advance_first  1 for a particle that meets M4 and whose sea-ice advance
                   comes before the day its starvation run becomes too
                   long: in time the advance came first, and the particle,
                   still a calyptopis, would be M5

Each criterion is read from the package with the earlier rules switched
off (classify.masks with m1_sic infinite, m3_temperature None, m4_days
255), so no rule is written here. The stored outcome is the combination
read in the order of the rules; main() checks that the table gives back
the stored counts.

Input:   $KRICO_POST/recruitment/data_v3.0_glorys12/YYYY_MM_DD.nc
Outputs: data/criteria_overlap.nc
         data/criteria_overlap.csv   per subarea: particles meeting each
                                     criterion, assigned to it, and hidden
                                     by an earlier rule

Usage (about 20 minutes):
    export KRICO_POST=/path/to/krico-post-production
    python overlap.py
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import xarray as xr

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from krico_paper1 import cohorts, season, subareas  # noqa: E402

END_STATES = ("recruit_on_shelf_slope", "recruit_off_shelf_slope",
              "M5_overwintering_stage", "M6_overwintering_habitat",
              "censored", "exited_domain")


def criteria(pkg, loaded):
    """m1, m3, m4, advance_first (0/1) and end_state index, per particle."""
    classify = pkg.classify
    d, coordinates = loaded.d, loaded.coordinates
    P = classify.Parameters
    m1 = classify.masks(d, **coordinates)["M1_spawning_under_ice"]
    m3 = classify.masks(d, P(m1_sic=np.inf),
                        **coordinates)["M3_cold_sensitivity"]
    m4 = classify.masks(d, P(m1_sic=np.inf, m3_temperature=None),
                        **coordinates)["M4_calyptopis_starvation"]
    free = classify.masks(d, P(m1_sic=np.inf, m3_temperature=None,
                               m4_days=255), **coordinates)
    end = np.full(m1.shape, -1, dtype=np.int64)
    for k, label in enumerate(END_STATES):
        end[free[label]] = k
    if (end < 0).any():
        raise RuntimeError("a particle has no end state with M1, M3 and M4 "
                           "switched off")
    advance = np.asarray(d["advance_day"]).astype(np.int64)
    starved = np.asarray(d["m4_first_run_day"]).astype(np.int64)
    none = classify.DAY_NONE
    first = m4 & (advance != none) & (starved != none) & (advance < starved)
    return m1, m3, m4, first, end


def overlap(folder: Path, pkg, limit=None, allow_incomplete=False,
            shapefile: Path = subareas.SHAPEFILE) -> xr.Dataset:
    n_sub, n_end = subareas.N_SUBAREAS, len(END_STATES)
    shape = (n_sub, 2, 2, 2, 2, n_end)
    lookup = subareas.Lookup(shapefile)
    files = cohorts.find(folder, pkg.sea_ice.SPAWNING_OFFSET_DAYS, limit,
                         allow_incomplete)
    print(f"{len(files)} cohort files in {folder}")
    counts = np.zeros((season.N_YEARS, season.N_SPAWNING_DAYS) + shape,
                      dtype=np.int32)
    stored = np.zeros(len(pkg.outcome.OUTCOME_MEANINGS), dtype=np.int64)
    grid = cohorts.SeasonGrid()
    provenance = cohorts.Provenance(folder, pkg,
                                    "S4_threshold_sensitivity/overlap.py",
                                    lookup.shapefile)
    for k, cohort in enumerate(files, 1):
        loaded = cohorts.read_pass1(cohort, pkg)
        d = loaded.d
        release = lookup(d["release_lon"], d["release_lat"])
        m1, m3, m4, first, end = criteria(pkg, loaded)
        counts[cohort.i_year, cohort.day] = cohorts.tally(
            shape, release, m1, m3, m4, first, end)
        stored += np.bincount(d["outcome"], minlength=stored.size)
        grid.add(cohort, loaded.n)
        provenance.add(loaded)
        cohorts.progress(k, len(files))

    ds = xr.Dataset(
        data_vars={
            "counts": (("year", "spawning_day", "release_subarea", "m1",
                        "m3", "m4", "advance_first", "end_state"), counts, {
                "long_name": "number of particles by the criteria they meet"}),
            "stored_outcome_counts": (("outcome",), stored, {
                "long_name": "number of particles per stored outcome"}),
            **grid.variables(),
        },
        coords={
            **cohorts.season_coords(),
            "release_subarea": ("release_subarea", np.array(subareas.SUBAREAS)),
            "m1": ("m1", np.array([0, 1], dtype=np.int8)),
            "m3": ("m3", np.array([0, 1], dtype=np.int8)),
            "m4": ("m4", np.array([0, 1], dtype=np.int8)),
            "advance_first": ("advance_first", np.array([0, 1], dtype=np.int8)),
            "end_state": ("end_state", np.array(END_STATES)),
            "outcome": ("outcome", np.array(pkg.outcome.OUTCOME_MEANINGS)),
        },
        attrs=provenance.attributes(
            "KRICO Paper 1: particles by the criteria they meet",
            "Each criterion of the classification evaluated for every "
            "particle of dataset v3.0.0, whatever the other criteria say, "
            "with the krico_recruitment package; counts of the "
            "combinations by spawning date and release subarea."),
    )
    return ds


def table(ds: xr.Dataset) -> pd.DataFrame:
    """
    Per subarea and for the domain: particles meeting each criterion,
    assigned to it by the order of the rules, and hidden by an earlier rule.
    """
    c = ds["counts"].sum(("year", "spawning_day")).values.astype(np.int64)
    # axes: subarea, m1, m3, m4, advance_first, end_state
    names = [str(v) for v in ds["release_subarea"].values]
    states = [str(v) for v in ds["end_state"].values]
    rows = []
    for name, part in ([(n, c[k]) for k, n in enumerate(names)]
                       + [("domain", c.sum(axis=0))]):
        released = int(part.sum())

        def row(criterion, meets, assigned, **extra):
            rows.append({"subarea": name, "released": released,
                         "criterion": criterion, "meets": int(meets),
                         "assigned": int(assigned),
                         "hidden_by_earlier_rule": int(meets - assigned),
                         **extra})

        row("M1_spawning_under_ice", part[1].sum(), part[1].sum())
        row("M3_cold_sensitivity", part[:, 1].sum(), part[0, 1].sum(),
            hidden_by_M1=int(part[1, 1].sum()))
        row("M4_calyptopis_starvation", part[:, :, 1].sum(),
            part[0, 0, 1].sum(), hidden_by_M1=int(part[1, :, 1].sum()),
            hidden_by_M3=int(part[0, 1, 1].sum()),
            advance_before_starvation=int(part[0, 0, 1, 1].sum()))
        for k, state in enumerate(states):
            row(state, part[..., k].sum(), part[0, 0, 0, :, k].sum())
        multiple = (part[1, 1].sum() + part[1, 0, 1].sum()
                    + part[0, 1, 1].sum())
        rows.append({"subarea": name, "released": released,
                     "criterion": "more_than_one_of_M1_M3_M4",
                     "meets": int(multiple)})
    return pd.DataFrame(rows)


def check(ds: xr.Dataset) -> None:
    """The table, read in the order of the rules, gives the stored counts."""
    c = ds["counts"].sum(("year", "spawning_day", "release_subarea",
                          "advance_first")).values.astype(np.int64)
    states = [str(v) for v in ds["end_state"].values]
    expected = {"M1_spawning_under_ice": c[1].sum(),
                "M3_cold_sensitivity": c[0, 1].sum(),
                "M4_calyptopis_starvation": c[0, 0, 1].sum(),
                **{s: c[0, 0, 0, k] for k, s in enumerate(states)}}
    stored = dict(zip((str(v) for v in ds["outcome"].values),
                      ds["stored_outcome_counts"].values))
    wrong = {k: (int(v), int(stored[k])) for k, v in expected.items()
             if int(v) != int(stored[k])}
    if wrong:
        raise RuntimeError("the criteria read in the order of the rules do "
                           f"not give the stored outcome counts: {wrong}")
    print("Criteria read in the order of the rules give the stored outcome "
          "counts: yes")


def main() -> None:
    here = Path(__file__).resolve().parent
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    cohorts.add_arguments(ap)
    args = ap.parse_args()

    pkg = cohorts.package()
    folder = cohorts.data_dir("glorys12", args.data)
    ds = overlap(folder, pkg, args.limit, args.allow_incomplete)
    check(ds)
    out = Path(args.out) if args.out else here / "data" / "criteria_overlap.nc"
    cohorts.write(ds, out)
    t = table(ds)
    t.to_csv(out.with_suffix(".csv"), index=False)
    print(f"Wrote {out.with_suffix('.csv')}")

    d = t[t["subarea"] == "domain"].set_index("criterion")
    n = int(d["released"].iloc[0])
    print(f"\nDomain, {n:,} particles")
    print(f"  {'criterion':28s} {'meets':>14s} {'assigned':>14s} {'hidden':>14s}")
    for criterion, r in d.iterrows():
        if criterion == "more_than_one_of_M1_M3_M4":
            continue
        print(f"  {criterion:28s} {int(r['meets']):14,} "
              f"{int(r['assigned']):14,} {int(r['hidden_by_earlier_rule']):14,}")
    m3 = d.loc["M3_cold_sensitivity"]
    if m3["meets"] > 0:
        print(f"  M3 hidden by M1: {m3['hidden_by_M1'] / m3['meets']:.1%} of "
              "the particles with a cold enough column")
    m4 = d.loc["M4_calyptopis_starvation"]
    print(f"  M4 with the advance before the starvation day: "
          f"{int(m4['advance_before_starvation']):,} of {int(m4['assigned']):,} "
          "assigned")
    print(f"  More than one of M1, M3, M4: "
          f"{int(d.loc['more_than_one_of_M1_M3_M4', 'meets']):,}")


if __name__ == "__main__":
    main()
