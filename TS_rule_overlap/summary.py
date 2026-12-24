"""
Rule overlap, summary: what each rule of the classification removes in the
order of the rules and when it is tested alone, and what another order
would change, from data/overlap_counts.nc.

The outcome of a larva is the first rule that removes it, in the order M1,
M3, M4, then M5, M6 or the exit from the domain. A larva ready for winter
is removed by no rule, so the order does not change winter readiness. It
changes how the other larvae are shared between the rules.

Definitions, for each rule and each release subarea:

    season mean   particles as a share of the subarea's own releases: the
                  mean over the 32 spawning years of the rate of each
                  cohort, then the mean over the 120 spawning dates that
                  exist in every year (22 October to 18 February). Every
                  number of the tables is a season mean, in % of the
                  releases, except the one column named "share"
    assigned      the larvae whose outcome is the rule
    alone         the larvae the rule removes when it is tested alone,
                  whatever the other rules say. M5, M6 and the exit are
                  tested as if M1, M3 and M4 removed nothing: a larva
                  removed by one of these is followed on the trajectory it
                  would have had
    hidden        alone minus assigned: the larvae the rule would remove,
                  that a rule before it has removed already. They are
                  split by that rule: M1, M3 (and not M1), M4 (and neither
                  M1 nor M3)

M6 is counted with the censored particles: in both, no sea-ice advance is
met while the particle is tracked. The row "ready_for_winter" has winter
readiness as assigned and, as alone, the larvae that have reached
furcilia IV at their sea-ice advance, whatever M1, M3 and M4 say.

Two groups of rules are followed across the orders:

    too much sea ice     M1 (at spawning), M4 (over the calyptopis) and M5
                         (an advance that finds the larva too young)
    too little sea ice   M6 with the censored particles (no advance)

M3 and the exit are in neither.

For M4 and M5, time order: a larva removed by M4 whose sea-ice advance
comes before its starvation day (the day its run of days under sea ice
becomes too long) is still a calyptopis at the advance. Read in time
order, it is M5.

Two tables are written:

    data/rule_overlap.csv    one row per subarea (and the domain) and
                             rule: assigned, alone, hidden, and hidden by
                             M1, by M3 and by M4. Empty where a rule
                             cannot hide another (it comes later, or is
                             the rule itself)
    data/order_summary.csv   one row per subarea (and the domain):
                             several_rules: the larvae that more than one
                               rule removes when each is tested alone
                             too_much_sea_ice, too_little_sea_ice: the
                               group as assigned, and alone (at least one
                               of its rules, tested alone)
                             too_much_and_too_little: M1 or M4 removes the
                               larva and it meets no sea-ice advance: the
                               larvae another order of the rules would
                               move from the first group to the second
                             M4 and M5 as assigned and in time order, the
                               M4 larvae whose advance comes first, and
                               their share of the M4 larvae (in %)

The domain is the sum over the release subareas, with the particles
released outside every subarea.

Input:   data/overlap_counts.nc   (aggregate.py)
Outputs: data/rule_overlap.csv, data/order_summary.csv

Usage:
    python summary.py
"""

from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
import xarray as xr

HERE = Path(__file__).resolve().parent

N_COMMON_DAYS = 120         # 22 October (day 0) to 18 February (day 119)

DIMS = ("year", "spawning_day", "release_subarea", "m1", "m3", "m4",
        "advance_first", "end_state")

# The rules that act at the sea-ice advance or at the end of tracking, and
# the larvae ready for winter, as end states of the counts. M6 is counted
# with the censored particles (no sea-ice advance while the particle is
# tracked, in both).
M5 = "M5_overwintering_stage"
READY = ["recruit_on_shelf_slope", "recruit_off_shelf_slope"]
NO_ADVANCE = ["M6_overwintering_habitat", "censored"]
END_ROWS = {
    M5: [M5],
    "M6_and_censored": NO_ADVANCE,
    "exited_domain": ["exited_domain"],
    "ready_for_winter": READY,
}

SUBAREA_NAMES = {
    "88.3": "Bellingshausen Sea",
    "48.1": "Antarctic Peninsula",
    "48.2": "South Orkney Islands",
    "48.3": "South Georgia",
    "48.4": "South Sandwich Islands",
    "48.5": "Weddell Sea",
    "48.6N": "Bouvet",
    "48.6S": "Dronning Maud Land",
    "domain": "Domain",
}


def mean_curve(particles, releases, has_data):
    """
    Mean over the years of particles / releases, per spawning day, as a
    fraction, over the common spawning dates. A cohort that released
    nothing in the subarea does not count.

    particles, releases : (year, spawning_day); has_data : same, bool.
    """
    ok = has_data & (releases > 0)
    rate = np.where(ok, particles / np.maximum(releases, 1), np.nan)
    n_years = ok.sum(axis=0)
    with np.errstate(invalid="ignore"):
        curve = np.where(n_years > 0,
                         np.nansum(rate, axis=0) / np.maximum(n_years, 1), np.nan)
    return curve[:N_COMMON_DAYS]


def total(selection):
    """Particles per (year, spawning_day), summed over every other axis."""
    return selection.reshape(selection.shape[0], selection.shape[1], -1).sum(axis=2)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--counts", default=str(HERE / "data" / "overlap_counts.nc"))
    ap.add_argument("--out-dir", default=str(HERE / "data"))
    args = ap.parse_args()

    with xr.open_dataset(args.counts) as ds:
        has_data = ds["has_data"].values
        names = [str(v) for v in ds["release_subarea"].values]
        states = [str(v) for v in ds["end_state"].values]
        counts = ds["counts"].transpose(*DIMS).values.astype(np.int64)
    if counts.shape[3:7] != (2, 2, 2, 2):
        raise ValueError(f"{args.counts}: m1, m3, m4 and advance_first must "
                         "have two values each")
    for member in [m for members in END_ROWS.values() for m in members]:
        if member not in states:
            raise ValueError(f"{args.counts}: no end state {member!r}")
    subareas = [n for n in names if n in SUBAREA_NAMES]      # not "outside"
    if len(subareas) != 8:
        raise ValueError(f"{args.counts}: the eight subareas are not there")
    index = {s: k for k, s in enumerate(states)}
    # The time order of M4 and M5 rests on this: a sea-ice advance before
    # the starvation day is counted for the particles M4 removes, and it
    # finds every one of them below furcilia IV.
    first = counts[..., 1, :].sum(axis=(0, 1, 2, 3, 4, 5))
    if counts[..., 0, 1, :].any() or first.sum() != first[index[M5]]:
        raise ValueError(f"{args.counts}: a particle whose sea-ice advance "
                         "comes before its starvation day is not removed by "
                         "M4, or is not M5 at its advance")

    # What a particle meets, on the axes (m1, m3, m4, end_state).
    i1, i3, i4, k = np.indices((2, 2, 2, len(states)))
    m1, m3, m4 = i1 == 1, i3 == 1, i4 == 1
    is_m5 = k == index[M5]
    no_advance = np.isin(k, [index[s] for s in NO_ADVANCE])
    at_end = ~np.isin(k, [index[s] for s in READY])     # M5, M6 or the exit
    early = m1 | m3 | m4                                # removed before the end
    several = (i1 + i3 + i4 + at_end) >= 2
    too_much_alone = m1 | m4 | is_m5
    too_much_assigned = m1 | (~m3 & (m4 | is_m5))
    both_groups = (m1 | m4) & no_advance

    rules, summary = [], []
    for name in subareas + ["domain"]:
        # year, day, m1, m3, m4, advance_first, end_state
        own = (counts.sum(axis=2) if name == "domain"
               else counts[:, :, names.index(name)])
        releases = total(own)
        if not (has_data & (releases > 0)).any():
            raise ValueError(f"{args.counts}: no release in {name}")
        met = own.sum(axis=5)                   # year, day, m1, m3, m4, end

        def share(particles):
            """Season mean, in % of the releases of the subarea."""
            return 100 * float(np.nanmean(mean_curve(particles, releases, has_data)))

        def of(mask):
            return share((met * mask).sum(axis=(2, 3, 4, 5)))

        def row(rule, assigned, alone, by_m1=None, by_m3=None, by_m4=None):
            rules.append({
                "subarea": name, "name": SUBAREA_NAMES[name], "rule": rule,
                "assigned_pct": share(assigned), "alone_pct": share(alone),
                "hidden_pct": share(alone - assigned),
                "hidden_by_M1_pct": np.nan if by_m1 is None else share(by_m1),
                "hidden_by_M3_pct": np.nan if by_m3 is None else share(by_m3),
                "hidden_by_M4_pct": np.nan if by_m4 is None else share(by_m4),
            })

        # The three rules that act before the sea-ice advance.
        row("M1_spawning_under_ice", total(met[:, :, 1]), total(met[:, :, 1]))
        row("M3_cold_sensitivity", total(met[:, :, 0, 1]), total(met[:, :, :, 1]),
            by_m1=total(met[:, :, 1, 1]))
        row("M4_calyptopis_starvation", total(met[:, :, 0, 0, 1]),
            total(met[:, :, :, :, 1]), by_m1=total(met[:, :, 1, :, 1]),
            by_m3=total(met[:, :, 0, 1, 1]))
        # The end states.
        for rule, members in END_ROWS.items():
            end = sum(met[..., index[m]] for m in members)  # year, day, m1, m3, m4
            row(rule, end[:, :, 0, 0, 0], total(end), by_m1=total(end[:, :, 1]),
                by_m3=total(end[:, :, 0, 1]), by_m4=end[:, :, 0, 0, 1])

        m4_assigned = total(met[:, :, 0, 0, 1])
        m5_assigned = met[:, :, 0, 0, 0, index[M5]]
        advance_first = total(own[:, :, 0, 0, 1, 1])
        m4_share, first_share = share(m4_assigned), share(advance_first)
        summary.append({
            "subarea": name, "name": SUBAREA_NAMES[name],
            "several_rules_pct": of(several),
            "too_much_sea_ice_assigned_pct": of(too_much_assigned),
            "too_much_sea_ice_alone_pct": of(too_much_alone),
            "too_little_sea_ice_assigned_pct": of(no_advance & ~early),
            "too_little_sea_ice_alone_pct": of(no_advance),
            "too_much_and_too_little_pct": of(both_groups),
            "M4_assigned_pct": m4_share,
            "M4_advance_first_pct": first_share,
            "M4_advance_first_share_pct":
                100 * first_share / m4_share if m4_share > 0 else np.nan,
            "M4_in_time_order_pct": share(m4_assigned - advance_first),
            "M5_assigned_pct": share(m5_assigned),
            "M5_in_time_order_pct": share(m5_assigned + advance_first),
        })
    rules, summary = pd.DataFrame(rules), pd.DataFrame(summary)

    out = Path(args.out_dir)
    out.mkdir(parents=True, exist_ok=True)
    for frame, filename in ((rules, "rule_overlap.csv"),
                            (summary, "order_summary.csv")):
        frame.to_csv(out / filename, index=False, float_format="%.4f")
        print(f"Wrote {out / filename}")

    print(f"\n{int(has_data.sum())} cohorts. Season means, in % of the releases")
    domain = rules[rules["subarea"] == "domain"].set_index("rule")
    print("Domain")
    print(f"  {'rule':26s} {'assigned':>9s} {'alone':>9s} {'by M1':>9s} "
          f"{'by M3':>9s} {'by M4':>9s}")
    for rule, r in domain.iterrows():
        hidden = " ".join(f"{'':>9s}" if pd.isna(r[c]) else f"{r[c]:9.2f}"
                          for c in ("hidden_by_M1_pct", "hidden_by_M3_pct",
                                    "hidden_by_M4_pct"))
        print(f"  {rule:26s} {r['assigned_pct']:9.2f} {r['alone_pct']:9.2f} "
              f"{hidden}")
    print("\nPer subarea")
    print(f"  {'':8s} {'several':>8s} {'too much sea ice':>17s} "
          f"{'too little':>15s} {'both':>6s} {'M4':>6s} {'advance':>8s} "
          f"{'M4, M5 in':>14s}")
    print(f"  {'':8s} {'rules':>8s} {'assigned   alone':>17s} "
          f"{'assigned  alone':>15s} {'':>6s} {'':>6s} {'first':>8s} "
          f"{'time order':>14s}")
    for _, r in summary.iterrows():
        print(f"  {r['subarea']:8s} {r['several_rules_pct']:8.2f} "
              f"{r['too_much_sea_ice_assigned_pct']:8.2f} "
              f"{r['too_much_sea_ice_alone_pct']:8.2f} "
              f"{r['too_little_sea_ice_assigned_pct']:8.2f} "
              f"{r['too_little_sea_ice_alone_pct']:6.2f} "
              f"{r['too_much_and_too_little_pct']:6.2f} "
              f"{r['M4_assigned_pct']:6.2f} {r['M4_advance_first_pct']:8.2f} "
              f"{r['M4_in_time_order_pct']:7.2f} {r['M5_in_time_order_pct']:6.2f}")


if __name__ == "__main__":
    main()
