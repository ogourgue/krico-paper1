# F2 — Phenology curve

## Revision (dataset v3.0.0)

The aggregation and the figure are rewritten for the revision.

- `aggregate.py` reads the 3,848 cohort files of `$KRICO_POST/recruitment/data_v3.0_glorys12/` and writes `data/outcome_counts.nc`: particles by spawning year, spawning day, release subarea and outcome.
- `summary.py` reads that file and writes `data/subarea_summary.csv` (season mean and raw peak of recruitment potential, for the on-shelf/slope class and for both classes, per release subarea and for the domain) and `data/subarea_curves.csv` (the curves by spawning date).
- `plot.py` reads `data/subarea_curves.csv` and `../S8_no_transport_control/data/control_curves.csv`, and writes Figure 2 twice, as `phenology_curve.pdf` for the submission and as `phenology_curve.png` (300 dpi) for the manuscript draft and this repository: (a) the domain, with the two classes of recruits stacked and the curve of the same classification without transport; (b) one curve per release subarea, both classes. It stops if the curve with transport differs between the two files.
- `common.py` holds the conventions: the axis is the spawning date; a position takes its subarea from the 0.05° raster of the CCAMLR shapefile; the outcome is the stored one, checked against the package when each file is read. An identical copy sits in each folder that uses it.

The peak dates of `summary.py` are raw: the bracket of the advance window (Text S2) has to be applied per subarea before an optimum date is quoted.

```bash
export KRICO_POST=/path/to/krico-post-production
python aggregate.py        # about 20 minutes
python summary.py
python plot.py             # needs only the two committed tables
```

`../FS1_phenology_per_year/plot.py` still reads `data/aggregated.nc`, the aggregate of the submitted version, which `aggregate.py` no longer produces. The rest of this file describes that version, whose `plot.py` and `phenology_curve.png` are replaced by the ones above.

## Submitted version (dataset v2.0.0)

Headline figure for KRICO Paper 1: 32-year climatological mean recruitment success rate as a function of release date, with 5th–95th percentile ribbon across years.

## Scope

- Aggregates over all source regions (no spatial decomposition).
- Aggregates over all 32 spawning years (1994–2025).
- Y-axis: recruitment success rate (%).
- X-axis: release date, Nov 15 → Mar 14.
- Annotations: climatological peak day, and 90% of that peak — the threshold defining the interval quoted in the Results.

Recruitment success is defined as the fraction of released particles reaching the furcilia IV (FIV) larval stage on shelf-slope (bathymetry < 2000 m) at the moment of sea-ice advance. See Gourgue et al. (2026) Methods section for the full classification.

Feb 29 cohorts are excluded from the climatology to keep the season-day grid uniformly 120 days across leap and non-leap years. The release season runs Nov 15 → Mar 14: 30 + 31 + 31 + 28 days. The season-day axis is allocated 121 slots, of which the last (Mar 15) is never populated; reporting derives the last populated day from `has_data` rather than assuming it.

## Files

- `aggregate.py` — reads recruitment cohort NetCDFs from `$KRICO_POST/recruitment/data/`, aggregates to `(year, season_day)` grid, writes `data/aggregated.nc`.
- `plot.py` — reads `data/aggregated.nc`, writes `phenology_curve.png`.

`data/aggregated.nc` is also read by `../FS1_phenology_per_year/plot.py`, which resolves the per-year curves and the distribution of per-year peak dates for Figure S1 rather than re-aggregating them.

## Run

```bash
python aggregate.py    # ~3800 cohort NetCDFs → small aggregated.nc
python plot.py         # aggregated.nc → phenology_curve.png
```

Running `aggregate.py` requires `$KRICO_POST` to be set; see the repo README.
