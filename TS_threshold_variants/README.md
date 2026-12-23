# TS — Threshold variants

A table of the Supporting Information: what the results become when one parameter of the classification changes. The classification is run again 29 times, each time with one parameter away from its value in the paper (the baseline). The folder makes the table and the numbers the text quotes with it:

- winter readiness under each variant, for the domain and per release subarea;
- whether the ranking of the subareas by winter readiness changes;
- whether the window of each subarea moves, and by how many days;
- whether the outcome that limits each subarea changes.

## What is computed

- **Variant.** The classification with one parameter changed. The outcome of every particle is derived again from the diagnostics stored for it in dataset v3.0.0 (GLORYS12 sea ice): no trajectory is read. The baseline is the stored outcome.
- **Ready for winter.** A larva that no rule of the classification removes: it has reached furcilia IV when sea ice advances over it. The winter under sea ice is not simulated, so this is not recruitment. Winter readiness is the share of the releases that are ready for winter. The outcomes that hold these larvae keep the word `recruit` of the dataset in their names.
- **Spawning date.** The axis of every curve. A cohort is released 24 days after spawning: the spawning dates run from 22 October to 18 February (19 February in a leap year).
- **Release subarea.** The subarea of the release position, on a 0.05° raster of the CCAMLR shapefile, with 48.6 split at 60°S. The domain is the sum over the subareas, with the particles released outside every subarea (0.13%).

| Parameter | Rule | Baseline | Variants |
|---|---|---|---|
| `m1_sic` | M1: sea-ice concentration at spawning that excludes spawning | 0.80 | 0.70, 0.90 |
| `m3_temperature` | M3: cold limit of the descent and the ascent | -1 °C | off, -1.5, -0.5 °C |
| `m3_hatching_depth` | M3: hatching depth of its column means | 1000 m | 530 m |
| `m4_sic` | M4: sea-ice concentration that starves a calyptopis | 0.40 | 0.20, 0.30, 0.50, 0.60 |
| `m4_days` | M4: days under that sea ice | more than 10 | more than 5, more than 15 |
| `rate` | Factor on the development rate of every stage | 1 | 0.65 to 1.20 in steps of 0.05 |
| `stage` | M5: stage required at the sea-ice advance | furcilia IV | furcilia III, furcilia V |
| `shelf_depth` | Sea-floor depth between the on-shelf/slope and the off-shelf/slope locations | 2000 m | 1500, 3000 m |
| `advance_opening` | Date from which the sea-ice advance is searched | 1 April | 15 March, 15 April |

| Quantity | Definition |
|---|---|
| Curve | Particles of one outcome as a share of the subarea's own releases, per spawning date: the mean over the 32 spawning years of the rate of each cohort |
| Season mean | Mean of the curve over the 120 spawning dates that exist in every year (22 October to 18 February) |
| Winter readiness | Season mean of the curve of the larvae ready for winter, the two locations together |
| Change | Winter readiness under the variant minus winter readiness at the baseline, in points |
| Rank | Place of the subarea among the eight, by winter readiness |
| Main limit | The outcome with the largest season mean among those that remove a larva: M1, M3, M4, M5, M6 with the censored particles, or the exit from the domain |
| Window | The run of consecutive dates around the peak of the curve of winter readiness on which that curve is at or above 90% of the peak |
| Shift | First (or last) date of the window under the variant minus that of the baseline, in days: positive is later |
| Overlap | The window under the variant and that of the baseline share at least one date |

A window is quoted where the baseline curve peaks before the last simulated spawning date and at 1% or more: 88.3, 48.1, 48.2, 48.4, 48.6S and the domain. The curve of 48.3 and 48.6N is still rising on the last date, and that of 48.5 stays below 1%: their windows are in the tables but are not read.

## What the variants can and cannot say

- **One parameter at a time.** No variant combines two parameters.
- **Not varied:** the sea-ice concentration and the number of days that define the sea-ice advance (0.15, 5 days), and the 24 days between spawning and release. The dataset stores the advance, not the daily sea ice along the trajectory.
- **The shelf/slope depth changes no winter readiness.** The two locations are not rules: the depth moves larvae ready for winter between on-shelf/slope and off-shelf/slope, and `aggregate.py` checks that it does nothing else. These two variants show in the off-shelf/slope share only.
- **The rate variants rescale the stored development.** The development is not integrated again along the temperature history, so they are slightly approximate (`development.apply_rate` of the package). The slow side stops at 0.65, because the stored development stops at the end of furcilia VI and a rate below 0.633 cannot be evaluated: the range is -35% to +20%, not symmetric.
- **The stage variants are close to two points of the rate curve.** A larva required at furcilia V is close to a larva developing at 0.85 times the rate, and one required at furcilia III to a larva at 1.20 times the rate. They are not independent tests.
- **Another opening date** is evaluated from the daily flags of the dataset, at the baseline stage, depth and rate.
- **A window depends on the end of the search for the sea-ice advance,** which ends with the tracking, later for the late cohorts. This is the same in every variant.

No rule of the classification is written in this folder. Every outcome is computed by the `krico_recruitment` package of [krico-post-production](https://github.com/ogourgue/krico-post-production), the package that produced the stored outcome.

## Files

| File | Role |
|---|---|
| `aggregate.py` | Derives the outcome of every particle under each variant and counts by spawning date, release subarea and outcome; writes `data/variant_counts.nc` |
| `job.sh` | Runs `aggregate.py` as a batch job on the ECMWF HPC |
| `data/variant_counts.nc` | Per variant, spawning year, spawning day, release subarea and outcome: number of particles |
| `summary.py` | Computes the numbers from `data/variant_counts.nc`; writes the three tables |
| `data/variant_summary.csv` | One row per variant and subarea, and for the domain: winter readiness and its change, the on-shelf/slope part and the off-shelf/slope share, the rank, the season mean of each outcome that removes a larva, the main limit, the window, its shifts and its overlap with the baseline |
| `data/variants.csv` | One row per variant: the domain, winter readiness of each subarea, and whether the ranking, the main limits and the quoted windows are those of the baseline |
| `data/parameter_summary.csv` | One row per parameter and subarea, and for the domain, over the variants of that parameter and over all 29 (`all`): the range of winter readiness and of the shifts of the window, whether the rank never changes, the main limits met |

All of these are committed. The tables are in % of the releases unless the name of the column says otherwise.

## What the folder reads

No script reads a file of another figure or analysis folder, and none imports code from the repository.

| Input | Read by | Where it comes from |
|---|---|---|
| `$KRICO_POST/recruitment/data_v3.0_glorys12/YYYY_MM_DD.nc` | `aggregate.py` | The 3,848 cohort files of dataset v3.0.0 (pass 1), in a clone of krico-post-production |
| The `krico_recruitment` package | `aggregate.py` | `$KRICO_POST/recruitment` |
| `../ccamlr-data/CCAMLR_ASD_EPSG4326.shp` | `aggregate.py` | Bundled in the repository |
| `data/variant_counts.nc` | `summary.py` | `aggregate.py` |

`aggregate.py` checks every cohort file when it reads it: the dataset version and the sea-ice source, the release and spawning dates, and that the package gives back the stored outcome of every particle. It also checks that every variant counts every particle once.

Python packages: `numpy`, `pandas`, `xarray`, `netCDF4`; `aggregate.py` also needs `geopandas` and `shapely`.

## Run

The tables need only what is committed:

```bash
python summary.py
```

To compute everything again:

```bash
export KRICO_POST=/path/to/krico-post-production
python aggregate.py --jobs 4     # one spawning year per process
python summary.py
```

`--data` names another folder of cohort files than `$KRICO_POST/recruitment/data_v3.0_glorys12`. `python aggregate.py --limit 3` reads the first three cohorts only, as a test; give it another `--out`, or it replaces `data/variant_counts.nc`.

On the ECMWF HPC, from this folder:

```bash
mkdir -p logs
sbatch job.sh
```

`job.sh` runs `aggregate.py` with one process per core it was given. A second word names the folder of the cohort files: `sbatch job.sh /path/to/data_v3.0_glorys12`.
