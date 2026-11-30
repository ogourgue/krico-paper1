"""
S2 comparison: the bracket of the advance window, per subarea, from
data/window_sweep.nc.

The reported classification (cutoff 09-30, which truncates nothing) gives
the early cohorts a shorter detection window than the late ones, so its
curve of recruitment potential is biased low at its early end and its peak
is biased late. A common, shorter window takes advances away from the late
cohorts instead: its curve is biased low at its late end and its peak is
biased early. The peak date of each subarea is bracketed by the two.

For the domain and each release subarea, and for the two readings of
recruitment (the on-shelf/slope class alone, and both classes):

    per cutoff   season mean, peak and peak date of the curve, and the
                 first and last spawning dates of the run of dates around
                 the peak on which the curve stays at or above 90% of it
    bracket      the earliest and the latest peak date over the cutoffs,
                 and the constraint on each side of the reported window

The definitions of the curve, season mean and peak are those of common.py,
as in F2_phenology_curve/summary.py.

The constraint on each side of the window, from the reported
classification: over the spawning dates before the 90% run, and over those
after it, the constraint (M1, M3, M4, M5, or M6 with the censored
particles) with the largest share of the releases, and the one whose share
rises most from its mean inside the run. A side with no date (the run
reaches the first or the last spawning date) is left empty: the window is
cut off by the season that was simulated.

Also, for the domain, the share of M6 (with the censored particles) on the
first and the last spawning date under each cutoff, the comparison of the
submitted Text S2.

Input:   data/window_sweep.nc
Outputs: data/window_sweep_summary.csv   one row per cutoff and subarea
         data/window_bracket.csv         one row per subarea and reading

Usage:
    python compare.py
"""

from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
import xarray as xr

import common

READINGS = ("on_shelf_slope", "both_classes")
SHARE_OF_PEAK = 0.90


def run_around_peak(curve: np.ndarray, share: float = SHARE_OF_PEAK):
    """
    (peak day, first day, last day) of the run of consecutive days around
    the peak on which the curve is at or above share times the peak, over
    the common spawning dates. None if the curve holds no value.
    """
    part = np.asarray(curve[:common.N_COMMON_DAYS], dtype=np.float64)
    if not np.isfinite(part).any():
        return None
    peak = int(np.nanargmax(part))
    with np.errstate(invalid="ignore"):
        above = part >= share * part[peak]
    first = last = peak
    while first > 0 and above[first - 1]:
        first -= 1
    while last < part.size - 1 and above[last + 1]:
        last += 1
    return peak, first, last


def constraint_curves(counts, has_data, labels, k):
    """Curve of each constraint of common.CONSTRAINTS, in share of releases."""
    releases = counts.sum(axis=3)
    own = releases.sum(axis=2) if k is None else releases[:, :, k]
    out = {}
    for name, members in common.CONSTRAINTS.items():
        values = sum(counts[..., labels.index(m)] for m in members)
        values = values.sum(axis=2) if k is None else values[:, :, k]
        out[name], _ = common.mean_curve(values, own, has_data)
    return out


def side(curves: dict, days: slice, inside: slice):
    """(largest constraint, the one rising most from the run) over days."""
    if days.stop <= days.start or not all(
            np.isfinite(v[days]).any() and np.isfinite(v[inside]).any()
            for v in curves.values()):
        return "", ""
    mean = {c: float(np.nanmean(v[days])) for c, v in curves.items()}
    rise = {c: mean[c] - float(np.nanmean(v[inside])) for c, v in curves.items()}
    return max(mean, key=mean.get), max(rise, key=rise.get)


def compare(ds: xr.Dataset):
    has_data = ds["has_data"].values
    labels = [str(v) for v in ds["outcome"].values]
    names = [str(v) for v in ds["release_subarea"].values]
    cutoffs = [str(v) for v in ds["cutoff"].values]
    reference = str(ds.attrs.get("reference_cutoff", cutoffs[-1]))
    total = ds["total"].values
    regions = [(name, k) for k, name in enumerate(names)] + [("domain", None)]

    rows, runs = [], {}
    for c, cutoff in enumerate(cutoffs):
        counts = ds["counts"].isel(cutoff=c).values
        summary, table = common.summarise(counts, has_data, labels, names)
        summary = summary.set_index("subarea")
        window = ds["window_days"].isel(cutoff=c).values[has_data]
        for name, k in regions:
            row = {"cutoff": cutoff, "subarea": name,
                   "window_days_shortest": int(window.min()),
                   "window_days_longest": int(window.max()),
                   "demoted_pct": 100 * float(ds["demoted"].isel(cutoff=c).sum()
                                              / total.sum())}
            for reading in READINGS:
                found = run_around_peak(table[f"{name}_{reading}"].values)
                runs[cutoff, name, reading] = found
                if found is None:
                    continue
                peak, first, last = found
                for key in ("mean_pct", "peak_pct", "peak_date"):
                    row[f"{reading}_{key}"] = summary.loc[name, f"{reading}_{key}"]
                row[f"{reading}_peak_day"] = peak
                row[f"{reading}_run_first_date"] = common.date_label(first)
                row[f"{reading}_run_last_date"] = common.date_label(last)
                row[f"{reading}_run_days"] = last - first + 1
            m6 = constraint_curves(counts, has_data, labels, k)["M6"]
            row["M6_first_date_pct"] = 100 * float(m6[0])
            row["M6_last_date_pct"] = 100 * float(m6[common.N_COMMON_DAYS - 1])
            rows.append(row)
    per_cutoff = pd.DataFrame(rows)

    # The bracket, and the constraints around the reported window.
    stored = ds["counts"].sel(cutoff=reference).values
    bracket = []
    for name, k in regions:
        curves = constraint_curves(stored, has_data, labels, k)
        for reading in READINGS:
            found = {c: runs[c, name, reading] for c in cutoffs}
            if found[reference] is None:
                continue
            peak, first, last = found[reference]
            peaks = {c: f[0] for c, f in found.items() if f is not None}
            row = {"subarea": name,
                   "name": "Domain" if k is None
                   else common.SUBAREA_NAMES.get(name, name),
                   "reading": reading,
                   "reported_peak_date": common.date_label(peak),
                   "reported_peak_day": peak}
            for c in cutoffs:
                if c != reference and c in peaks:
                    row[f"peak_date_{c}"] = common.date_label(peaks[c])
            row["earliest_peak_date"] = common.date_label(min(peaks.values()))
            row["latest_peak_date"] = common.date_label(max(peaks.values()))
            row["bracket_days"] = max(peaks.values()) - min(peaks.values())
            row["reported_run_first_date"] = common.date_label(first)
            row["reported_run_last_date"] = common.date_label(last)
            row["reported_run_days"] = last - first + 1
            row["peak_on_first_date"] = bool(peak == 0)
            row["peak_on_last_date"] = bool(peak == common.N_COMMON_DAYS - 1)
            inside = slice(first, last + 1)
            row["largest_before"], row["rising_before"] = side(
                curves, slice(0, first), inside)
            row["largest_after"], row["rising_after"] = side(
                curves, slice(last + 1, common.N_COMMON_DAYS), inside)
            bracket.append(row)
    return per_cutoff, pd.DataFrame(bracket), cutoffs, reference


def main() -> None:
    here = Path(__file__).resolve().parent
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--sweep", default=str(here / "data" / "window_sweep.nc"))
    ap.add_argument("--out-dir", default=str(here / "data"))
    args = ap.parse_args()

    with xr.open_dataset(args.sweep) as ds:
        per_cutoff, bracket, cutoffs, reference = compare(ds)
    out = Path(args.out_dir)
    out.mkdir(parents=True, exist_ok=True)
    per_cutoff.to_csv(out / "window_sweep_summary.csv", index=False,
                      float_format="%.4f")
    bracket.to_csv(out / "window_bracket.csv", index=False)
    print(f"Wrote {out / 'window_sweep_summary.csv'} and "
          f"{out / 'window_bracket.csv'}")

    domain = per_cutoff[per_cutoff["subarea"] == "domain"].set_index("cutoff")
    print("\nDomain, both classes, and M6 with the censored particles on the "
          "first and last spawning dates, in % of releases")
    print(f"  {'cutoff':7s} {'window':>10s} {'demoted':>8s} {'mean':>7s} "
          f"{'peak':>7s}  {'peak date':<12s} {'M6 first':>9s} {'M6 last':>8s} "
          f"{'slope':>7s}")
    for cutoff, r in domain.iterrows():
        note = "  reported" if cutoff == reference else ""
        span = f"{r['window_days_shortest']}-{r['window_days_longest']} d"
        print(f"  {cutoff:7s} {span:>10s} {r['demoted_pct']:8.2f} {r['both_classes_mean_pct']:7.2f} "
              f"{r['both_classes_peak_pct']:7.2f}  "
              f"{r['both_classes_peak_date']:<12s} {r['M6_first_date_pct']:9.2f} "
              f"{r['M6_last_date_pct']:8.2f} "
              f"{r['M6_first_date_pct'] - r['M6_last_date_pct']:7.2f}{note}")

    print("\nPeak date of recruitment potential: reported, and the bracket "
          "over the cutoffs; run of dates at or above "
          f"{100 * SHARE_OF_PEAK:.0f}% of the reported peak; constraint "
          "rising most before and after it")
    for reading in READINGS:
        print(f"\n  {reading.replace('_', ' ')}")
        print(f"  {'':8s} {'reported':<12s} {'bracket':<27s} "
              f"{'run at 90% of the peak':<34s} before  after")
        for _, r in bracket[bracket["reading"] == reading].iterrows():
            span = f"{r['earliest_peak_date']} to {r['latest_peak_date']}"
            run = (f"{r['reported_run_first_date']} to "
                   f"{r['reported_run_last_date']} ({r['reported_run_days']} d)")
            edge = (" (first date)" if r["peak_on_first_date"] else
                    " (last date)" if r["peak_on_last_date"] else "")
            print(f"  {r['subarea']:8s} {r['reported_peak_date']:<12s} "
                  f"{span:<27s} {run:<34s} {r['rising_before'] or '-':7s} "
                  f"{r['rising_after'] or '-'}{edge}")


if __name__ == "__main__":
    main()
