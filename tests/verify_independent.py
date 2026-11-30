"""
Independent check of the aggregates of this repository on a synthetic set.

    python tests/verify_independent.py SYNTHETIC_DIR AGGREGATES_DIR

SYNTHETIC_DIR holds cohort files in the v3.0.0 format (make_synthetic.py);
AGGREGATES_DIR holds what the scripts wrote from them:

    outcome_counts.nc  subarea_summary.csv          counts/
    sweep.nc  sweep_summary.csv                     S4_threshold_sensitivity/
    criteria_overlap.nc                             S4_threshold_sensitivity/
    spawning_temperature_counts.nc  warm_limit_summary.csv   S5_warm_limit/
    depth_band_counts.nc                            S6_spawning_zone/

Everything is computed again here from the cohort files, without the
krico_paper1 helpers and without the krico_recruitment package:

  - the place of a cohort on the spawning-date axis, from its file name;
  - the subarea of a position, by testing the centre of its 0.05 degree
    cell against the polygons of the shapefile;
  - the outcome of each particle under each variant, one particle at a
    time, by the rules as the working notes state them;
  - the advance under another opening date, from the daily flags;
  - the counts, one particle at a time;
  - the season means, peaks and shares quoted in the CSV files.

Any difference is printed. The last line is ALL AGREE or AT LEAST ONE
DIFFERENCE, and the exit status says the same.
"""

from __future__ import annotations

import datetime as dt
import math
import re
import sys
from pathlib import Path

import geopandas as gpd
import netCDF4
import numpy as np
import pandas as pd
import shapely
import xarray as xr
from shapely.ops import unary_union

syn_dir, agg_dir = Path(sys.argv[1]), Path(sys.argv[2])
SHAPEFILE = Path(__file__).resolve().parents[1] / "ccamlr-data" / "CCAMLR_ASD_EPSG4326.shp"

LABELS = ["recruit_on_shelf_slope", "recruit_off_shelf_slope",
          "M1_spawning_under_ice", "M3_cold_sensitivity",
          "M4_calyptopis_starvation", "M5_overwintering_stage",
          "M6_overwintering_habitat", "censored", "exited_domain"]
ON, OFF, M1, M3, M4, M5, M6, CENSORED, EXITED = range(9)
SUBAREAS = ["88.3", "48.1", "48.2", "48.3", "48.4", "48.5", "48.6N", "48.6S",
            "outside"]
STAGE_INDEX = {"CI": 0, "CII": 1, "CIII": 2, "FI": 3, "FII": 4, "FIII": 5,
               "FIV": 6, "FV": 7, "FVI": 8}
# Temperature-independent factor of the duration of each stage (Table 1).
A = [2.9568, 1.9008, 2.1120, 2.5344, 2.3232, 2.7456, 2.7456, 3.1680, 2.5344]
N_YEARS, N_DAYS_AXIS, FIRST_YEAR = 32, 121, 1994
problems: list[str] = []


def report(what: str, ok: bool, detail: str = "") -> None:
    print(f"  {'agrees   ' if ok else 'DIFFERS  '} {what}{' ' + detail if detail else ''}")
    if not ok:
        problems.append(what)


# ---------------------------------------------------------------------------
# Independent pieces
# ---------------------------------------------------------------------------

def axis_position(release: dt.date) -> tuple[int, int]:
    spawning = release - dt.timedelta(days=24)
    year = spawning.year + 1 if spawning.month >= 10 else spawning.year
    return year - FIRST_YEAR, (spawning - dt.date(year - 1, 10, 22)).days


polygons = gpd.read_file(SHAPEFILE)
polygons = {code: unary_union(polygons[polygons["GAR_Long_L"] == code].geometry.values)
            for code in ["48.1", "48.2", "48.3", "48.4", "48.5", "48.6", "88.3"]}


def subarea(lon, lat) -> np.ndarray:
    """Subarea index of each position, from the centre of its 0.05 degree cell."""
    lon = np.asarray(lon, dtype=np.float64)
    lat = np.asarray(lat, dtype=np.float64)
    out = np.full(lon.shape, SUBAREAS.index("outside"))
    ok = (np.isfinite(lon) & np.isfinite(lat) & (lon >= -116.0) & (lon < 41.0)
          & (lat >= -79.0) & (lat < -39.0))
    cx = -116.0 + (np.floor((lon[ok] + 116.0) / 0.05) + 0.5) * 0.05
    cy = -79.0 + (np.floor((lat[ok] + 79.0) / 0.05) + 0.5) * 0.05
    found = np.full(cx.shape, SUBAREAS.index("outside"))
    for code, polygon in polygons.items():
        inside = shapely.contains_xy(polygon, cx, cy) & (found == SUBAREAS.index("outside"))
        if code == "48.6":
            found[inside & (cy >= -60.0)] = SUBAREAS.index("48.6N")
            found[inside & (cy < -60.0)] = SUBAREAS.index("48.6S")
        else:
            found[inside] = SUBAREAS.index(code)
    out[ok] = found
    return out


def scaled(dev: float, rate: float) -> float:
    """Development reached at rate times the stored rate, in stage units."""
    k = min(int(dev), 8)
    clock = sum(A[:k]) + (dev - k) * A[k]
    clock *= rate
    for k in range(9):
        if clock < A[k]:
            return k + clock / A[k]
        clock -= A[k]
    return 9.0


def state(v, i, m1=0.80, m3=-1.0, hatch=1000.0, m4_sic=0.40, m4_days=10,
          stage=6, shelf=2000.0, rate=1.0, advance=None):
    """
    Outcome of particle i, by the rules in their order. advance, if given,
    is (day or None, at FIV, on the shelf/slope) under another opening date.
    """
    s = float(v["sic_spawning"][i])
    if not math.isnan(s) and s >= m1:
        return M1
    if m3 is not None:
        h = [float(x) for x in v["hatching_depth"]].index(hatch)
        temps = [float(t) for t in (v["m3_descent_temperature"][i][h],
                                    v["m3_ascent_temperature"][i][h])
                 if not math.isnan(float(t))]
        if temps and min(temps) <= m3:
            return M3
    if rate == 1.0:
        k = int(np.argmin(np.abs(v["ice_threshold"].astype(float) - m4_sic)))
        starved = int(v["m4_longest_run"][i][k]) > m4_days
    else:
        run_day, run_dev = int(v["m4_first_run_day"][i]), int(v["m4_first_run_dev"][i])
        if run_day == 255:
            starved = False
        elif run_dev == 65535:
            starved = run_day < int(v["calyptopis_end_day"][i])
        else:
            starved = scaled(run_dev / 1000.0, rate) < 3.0
    if starved:
        return M4
    if advance is None:
        day = int(v["advance_day"][i])
        if day != 255:
            dev = int(v["advance_dev"][i])
            if dev == 65535:
                at_stage = False
            elif rate == 1.0:
                at_stage = dev >= stage * 1000
            else:
                at_stage = scaled(dev / 1000.0, rate) >= stage
            floor = float(v["advance_bathymetry"][i])
            on_shelf = (not math.isnan(floor)) and floor < shelf
            return M5 if not at_stage else (ON if on_shelf else OFF)
    else:
        day, at_stage, on_shelf = advance
        if day is not None:
            return M5 if not at_stage else (ON if on_shelf else OFF)
    if int(v["alive_at_end"][i]) != 1:
        return EXITED
    return CENSORED if int(v["sic_rising_at_end"][i]) == 1 else M6


def advance_from(v, release: dt.date, month: int, day: int):
    """Per particle: (advance day or None, at FIV, on the shelf/slope)."""
    n_days = v["_n_days"]
    year = release.year if release.month <= 3 else release.year + 1
    opening = (dt.date(year, month, day) - release).days
    ice = np.unpackbits(v["ice15_daily"], axis=1)[:, :n_days].astype(bool)
    shelf = np.unpackbits(v["shelf2000_daily"], axis=1)[:, :n_days].astype(bool)
    out = []
    for i in range(ice.shape[0]):
        found = None
        if 0 <= opening < n_days:
            for t in range(opening, n_days - 4):
                if ice[i, t] and ice[i, t + 1] and ice[i, t + 2] and ice[i, t + 3] and ice[i, t + 4]:
                    found = t
                    break
        if found is None:
            out.append((None, False, False))
        else:
            fiv = int(v["fiv_day"][i])
            out.append((found, fiv != 255 and fiv <= found, bool(shelf[i, found])))
    return out


def variant_arguments(parameter: str, value: str) -> dict:
    if parameter == "baseline":
        return {}
    if parameter == "m3_temperature":
        return {"m3": None if value == "off" else float(value)}
    return {"m1_sic": lambda: {"m1": float(value)},
            "m3_hatching_depth": lambda: {"hatch": float(value)},
            "m4_sic": lambda: {"m4_sic": float(value)},
            "m4_days": lambda: {"m4_days": int(value)},
            "rate": lambda: {"rate": float(value)},
            "stage": lambda: {"stage": STAGE_INDEX[value]},
            "shelf_depth": lambda: {"shelf": float(value)}}[parameter]()


def temperature_bin(t: float) -> int:
    """-3 to 10 degC in bins of 0.25, lower < T <= upper; 0 below, 53 above, 54 missing."""
    if math.isnan(t):
        return 54
    if t <= -3.0:
        return 0
    return min(int(math.ceil((t + 3.0) / 0.25)), 53)


# ---------------------------------------------------------------------------
# Read the aggregates
# ---------------------------------------------------------------------------

agg = {name: xr.open_dataset(agg_dir / f"{name}.nc") for name in (
    "outcome_counts", "sweep", "criteria_overlap",
    "spawning_temperature_counts", "depth_band_counts")}
variants = list(zip((str(x) for x in agg["sweep"]["variant"].values),
                    (str(x) for x in agg["sweep"]["parameter"].values),
                    (str(x) for x in agg["sweep"]["value"].values)))
split = float(agg["depth_band_counts"].attrs["split_depth_m"])
END = [str(x) for x in agg["criteria_overlap"]["end_state"].values]

for name, ds in agg.items():
    report(f"{name}: order of the subareas and outcomes",
           [str(x) for x in ds["release_subarea"].values] == SUBAREAS
           and [str(x) for x in ds["outcome"].values] == LABELS)

# ---------------------------------------------------------------------------
# Count again, one particle at a time
# ---------------------------------------------------------------------------

shape = (N_YEARS, N_DAYS_AXIS)
mine = {
    "outcome_counts": np.zeros(shape + (9, 9, 9), dtype=np.int64),
    "sweep": np.zeros((len(variants),) + shape + (9, 9), dtype=np.int64),
    "criteria_overlap": np.zeros(shape + (9, 2, 2, 2, 2, len(END)), dtype=np.int64),
    "spawning_temperature_counts": np.zeros((3,) + shape + (9, 9, 55), dtype=np.int64),
    "depth_band_counts": np.zeros((3,) + shape + (9, 9), dtype=np.int64),
}
has_data = np.zeros(shape, dtype=bool)
total = np.zeros(shape, dtype=np.int64)
warm = {"n": np.zeros(shape + (9,), dtype=np.int64),          # by release subarea
        "warm": np.zeros(shape + (9,), dtype=np.int64),
        "both": np.zeros(shape + (9,), dtype=np.int64),
        "both_kept": np.zeros(shape + (9,), dtype=np.int64)}

files = sorted(p for p in syn_dir.iterdir() if re.fullmatch(r"\d{4}_\d\d_\d\d\.nc", p.name))
print(f"{len(files)} cohort files in {syn_dir}; {len(variants)} variants")
for n_file, path in enumerate(files, 1):
    release = dt.date(*(int(x) for x in path.stem.split("_")))
    y, d = axis_position(release)
    with netCDF4.Dataset(path) as nc:
        nc.set_auto_maskandscale(False)
        v = {k: np.asarray(var[:]) for k, var in nc.variables.items()}
        v["_n_days"] = int(nc["ice15_daily"].n_days)
    n = v["outcome"].size
    has_data[y, d] = True
    total[y, d] = n
    rs = subarea(v["release_lon"], v["release_lat"])
    fs = subarea(v["final_lon"], v["final_lat"])
    openings = {value: advance_from(v, release, *(int(x) for x in value.split("-")))
                for _, parameter, value in variants if parameter == "advance_opening"}
    for i in range(n):
        code = int(v["outcome"][i])
        mine["outcome_counts"][y, d, rs[i], fs[i], code] += 1
        for k, (_, parameter, value) in enumerate(variants):
            if parameter == "advance_opening":
                new = state(v, i, advance=openings[value][i])
            else:
                new = state(v, i, **variant_arguments(parameter, value))
            mine["sweep"][k, y, d, rs[i], new] += 1
        # Criteria, each on its own.
        s = float(v["sic_spawning"][i])
        m1 = int(not math.isnan(s) and s >= 0.80)
        temps = [float(t) for t in (v["m3_descent_temperature"][i][1],
                                    v["m3_ascent_temperature"][i][1])
                 if not math.isnan(float(t))]
        m3 = int(bool(temps) and min(temps) <= -1.0)
        m4 = int(int(v["m4_longest_run"][i][2]) > 10)
        end = state(v, i, m1=math.inf, m3=None, m4_days=10 ** 9)
        adv, run = int(v["advance_day"][i]), int(v["m4_first_run_day"][i])
        first = int(m4 == 1 and adv != 255 and run != 255 and adv < run)
        mine["criteria_overlap"][y, d, rs[i], m1, m3, m4, first,
                                 END.index(LABELS[end])] += 1
        # Temperature at spawning.
        for j, name in enumerate(("surface", "mean_100m", "mean_200m")):
            t = float(v[f"spawning_temperature_{name}"][i])
            mine["spawning_temperature_counts"][j, y, d, rs[i], code,
                                                temperature_bin(t)] += 1
        t = float(v["spawning_temperature_mean_100m"][i])
        is_warm = (not math.isnan(t)) and t > 3.0
        warm["n"][y, d, rs[i]] += 1
        warm["warm"][y, d, rs[i]] += is_warm
        if code in (ON, OFF):
            warm["both"][y, d, rs[i]] += 1
            warm["both_kept"][y, d, rs[i]] += not is_warm
        # Depth band.
        z = float(v["release_bathymetry"][i])
        band = 0 if 1000.0 <= z < split else 1 if split <= z < 2000.0 else 2
        mine["depth_band_counts"][band, y, d, rs[i], code] += 1
    if n_file % 500 == 0 or n_file == len(files):
        print(f"  {n_file} / {len(files)} cohorts", flush=True)

print("\nCounts")
for name, ds in agg.items():
    theirs = ds["counts"].values
    same = theirs.shape == mine[name].shape and bool((theirs == mine[name]).all())
    detail = "" if same else (f"shapes {theirs.shape} {mine[name].shape}"
                              if theirs.shape != mine[name].shape else
                              f"{int((theirs != mine[name]).sum())} cells, "
                              f"{int(np.abs(theirs - mine[name]).sum() // 2)} particles")
    report(f"{name}.nc counts ({int(mine[name].sum()):,} entries)", same, detail)
    report(f"{name}.nc has_data and total",
           bool((ds["has_data"].values == has_data).all())
           and bool((ds["total"].values == total).all()))
if not bool((agg["sweep"]["counts"].values == mine["sweep"]).all()):
    for k, (name, _, _) in enumerate(variants):
        bad = int(np.abs(agg["sweep"]["counts"].values[k] - mine["sweep"][k]).sum() // 2)
        if bad:
            print(f"      variant {name}: {bad} particles differ")
report("sweep.nc baseline equals the stored outcome",
       bool((mine["sweep"][0] == mine["outcome_counts"].sum(axis=3)).all()))
report("every variant other than the baseline changes some particle",
       all(int(np.abs(mine["sweep"][k] - mine["sweep"][0]).sum()) > 0
           for k in range(1, len(variants))))
report("every outcome, subarea, depth band and criterion occurs",
       bool((mine["outcome_counts"].sum(axis=(0, 1, 2, 3)) > 0).all())
       and bool((mine["outcome_counts"].sum(axis=(0, 1, 3, 4)) > 0).all())
       and bool((mine["outcome_counts"].sum(axis=(0, 1, 2, 4)) > 0).all())
       and bool((mine["depth_band_counts"].sum(axis=(1, 2, 3, 4)) > 0).all())
       and bool((mine["criteria_overlap"].sum(axis=(0, 1, 2, 3, 4, 5, 7))[1] > 0))
       and bool((mine["criteria_overlap"].sum(axis=(0, 1, 2, 6, 7)) > 0).all()))
report("leap years: a cohort on day 120 in the eight leap years only",
       [FIRST_YEAR + y for y in range(N_YEARS) if has_data[y, 120]]
       == [y for y in range(FIRST_YEAR, FIRST_YEAR + N_YEARS)
           if y % 4 == 0 and has_data[y - FIRST_YEAR].any()])


# ---------------------------------------------------------------------------
# The numbers quoted from the CSV files
# ---------------------------------------------------------------------------

def season_mean_and_peak(recruits, releases):
    """Mean over years of the cohort rates, per day; then mean and peak over days 0..119."""
    curve = []
    for day in range(120):
        rates = [recruits[y, day] / releases[y, day] for y in range(N_YEARS)
                 if has_data[y, day] and releases[y, day] > 0]
        curve.append(sum(rates) / len(rates) if rates else float("nan"))
    valid = [c for c in curve if not math.isnan(c)]
    if not valid:
        return float("nan"), float("nan"), None
    peak = max(valid)
    return 100 * sum(valid) / len(valid), 100 * peak, curve.index(peak)


def date_label(day: int) -> str:
    date = dt.date(2001, 10, 22) + dt.timedelta(days=day)
    return f"{date.day} {date:%B}"


def close(a, b, tolerance=1.01e-4):
    return (math.isnan(a) and math.isnan(b)) or abs(a - b) <= tolerance


print("\nQuoted numbers")
by_release = mine["outcome_counts"].sum(axis=3)            # y, d, subarea, outcome
summary = pd.read_csv(agg_dir / "subarea_summary.csv").set_index("subarea")
ok = True
for name in SUBAREAS + ["domain"]:
    part = by_release.sum(axis=2) if name == "domain" else by_release[:, :, SUBAREAS.index(name)]
    releases = part.sum(axis=2)
    for reading, codes in (("on_shelf_slope", [ON]), ("both_classes", [ON, OFF])):
        mean, peak, day = season_mean_and_peak(part[:, :, codes].sum(axis=2), releases)
        row = summary.loc[name]
        if day is None:
            ok &= pd.isna(row.get(f"{reading}_mean_pct", np.nan))
            continue
        good = (close(row[f"{reading}_mean_pct"], mean)
                and close(row[f"{reading}_peak_pct"], peak)
                and row[f"{reading}_peak_date"] == date_label(day))
        if not good:
            print(f"      {name} {reading}: csv {row[f'{reading}_mean_pct']}, "
                  f"{row[f'{reading}_peak_pct']} on {row[f'{reading}_peak_date']}; "
                  f"here {mean:.4f}, {peak:.4f} on {date_label(day)}")
        ok &= good
report("subarea_summary.csv: season mean, peak and peak date, both readings", ok)
points = sum(summary.loc[s, "both_classes_domain_points"] for s in SUBAREAS)
report("subarea_summary.csv: the contributions of the subareas sum to the domain",
       close(points, summary.loc["domain", "both_classes_mean_pct"], 1e-3),
       f"({points:.4f} against {summary.loc['domain', 'both_classes_mean_pct']:.4f})")

sweep_csv = pd.read_csv(agg_dir / "sweep_summary.csv")
ok = True
for k, (name, _, _) in enumerate(variants):
    part = mine["sweep"][k].sum(axis=2)
    mean, peak, day = season_mean_and_peak(part[:, :, [ON, OFF]].sum(axis=2),
                                           part.sum(axis=2))
    row = sweep_csv[(sweep_csv["variant"] == name) & (sweep_csv["subarea"] == "domain")].iloc[0]
    good = (close(row["both_classes_mean_pct"], mean)
            and row["both_classes_peak_date"] == date_label(day))
    for label in LABELS:
        share, _, _ = season_mean_and_peak(part[:, :, LABELS.index(label)], part.sum(axis=2))
        good &= close(row[f"{label}_pct"], share)
    ok &= good
report("sweep_summary.csv: domain season mean, peak date and outcome shares, "
       "every variant", ok)

warm_csv = pd.read_csv(agg_dir / "warm_limit_summary.csv")
warm_csv = warm_csv[warm_csv["layer"] == "mean_100m"].set_index("subarea")
ok = True
for name in SUBAREAS + ["domain"]:
    pick = (lambda a: a.sum(axis=2)) if name == "domain" else (lambda a: a[:, :, SUBAREAS.index(name)])
    releases = pick(warm["n"])
    share, _, _ = season_mean_and_peak(pick(warm["warm"]), releases)
    stored, _, _ = season_mean_and_peak(pick(warm["both"]), releases)
    kept, _, _ = season_mean_and_peak(pick(warm["both_kept"]), releases)
    row = warm_csv.loc[name]
    ok &= (close(row["warm_share_pct"], share)
           and close(row["both_classes_stored_pct"], stored)
           and close(row["both_classes_with_limit_pct"], kept))
report("warm_limit_summary.csv: share warmer than 3 degC, recruitment with "
       "and without the limit", ok)

print("\nALL AGREE" if not problems else
      f"\nAT LEAST ONE DIFFERENCE ({len(problems)}): " + "; ".join(problems))
sys.exit(1 if problems else 0)
