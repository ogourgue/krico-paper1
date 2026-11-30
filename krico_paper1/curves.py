"""
Recruitment potential by spawning date from a table of counts: the curves,
their season mean and their peak, for each release subarea and the domain.

Definitions (used by counts/summary.py and by the sensitivity analyses):

    curve        recruits as a share of the subarea's own releases, per
                 spawning date: the mean over the spawning years of the
                 rate of each cohort
    season mean  mean of the curve over the 120 spawning dates that exist
                 in every year (22 October to 18 February)
    peak         largest value of the curve over those dates, and its date

for two readings of recruitment: the on-shelf/slope class alone, and both
classes. Also the off-shelf/slope share of the recruits (from the two
season means) and the contribution of each subarea to the domain season
mean (its recruits over the releases of the whole domain), which sums to
the domain value.
"""

from __future__ import annotations

import numpy as np
import pandas as pd

from krico_paper1 import season, subareas

ON = "recruit_on_shelf_slope"
OFF = "recruit_off_shelf_slope"


def curves(recruits: np.ndarray, releases: np.ndarray, has_data: np.ndarray):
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
              names: list[str] = subareas.SUBAREAS):
    """
    counts : (year, spawning_day, release_subarea, outcome)
    Returns (summary, curve table) as two DataFrames.
    """
    on, off = labels.index(ON), labels.index(OFF)
    common = slice(0, season.N_COMMON_DAYS)
    releases = counts.sum(axis=3)                       # year, day, subarea
    domain_releases = releases.sum(axis=2)
    readings = {"on_shelf_slope": counts[..., on],
                "both_classes": counts[..., on] + counts[..., off]}

    rows, table = [], {"spawning_day": np.arange(season.N_SPAWNING_DAYS),
                       "spawning_date": [season.label(k) for k in
                                         range(season.N_SPAWNING_DAYS)]}
    regions = [(name, k) for k, name in enumerate(names)] + [("domain", None)]
    for name, k in regions:
        row = {"subarea": name,
               "name": "Domain" if k is None else subareas.NAMES.get(name, name)}
        own = domain_releases if k is None else releases[:, :, k]
        row["releases_per_cohort"] = (float(own[has_data].mean())
                                      if has_data.any() else np.nan)
        means = {}
        for reading, values in readings.items():
            recruits = values.sum(axis=2) if k is None else values[:, :, k]
            curve, n_years = curves(recruits, own, has_data)
            table[f"{name}_{reading}"] = 100 * curve
            part = curve[common]
            if np.isfinite(part).any():
                peak = int(np.nanargmax(part))
                means[reading] = float(np.nanmean(part))
                row[f"{reading}_mean_pct"] = 100 * means[reading]
                row[f"{reading}_peak_pct"] = 100 * float(part[peak])
                row[f"{reading}_peak_date"] = season.label(peak)
            else:
                means[reading] = np.nan
            # Contribution to the domain value: over the domain's releases.
            contribution, _ = curves(recruits, domain_releases, has_data)
            row[f"{reading}_domain_points"] = 100 * float(
                np.nanmean(contribution[common]))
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
                   names: list[str] = subareas.SUBAREAS) -> pd.DataFrame:
    """
    Season-mean share of each outcome in the releases of each subarea and
    of the domain, in %, and the dominant constraint: the largest of M1,
    M3, M4, M5 and M6, with the censored particles counted in M6 as in the
    figures. Shares are means over the years, then over the 120 common
    spawning dates, as the curves.

    counts : (year, spawning_day, release_subarea, outcome)
    """
    common = slice(0, season.N_COMMON_DAYS)
    releases = counts.sum(axis=3)
    rows = []
    for name, k in [(n, i) for i, n in enumerate(names)] + [("domain", None)]:
        own = releases.sum(axis=2) if k is None else releases[:, :, k]
        row = {"subarea": name}
        for j, label in enumerate(labels):
            values = counts[..., j].sum(axis=2) if k is None else counts[:, :, k, j]
            curve, _ = curves(values, own, has_data)
            part = curve[common]
            row[f"{label}_pct"] = (100 * float(np.nanmean(part))
                                   if np.isfinite(part).any() else np.nan)
        grouped = {c: sum(row[f"{label}_pct"] for label in members)
                   for c, members in CONSTRAINTS.items()}
        row["dominant_constraint"] = (max(grouped, key=grouped.get)
                                      if np.isfinite(list(grouped.values())).all()
                                      else "")
        rows.append(row)
    return pd.DataFrame(rows)
