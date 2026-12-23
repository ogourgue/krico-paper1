# TS — Closing dates of the search for the sea-ice advance

A table of the Supporting Information: for each subarea and for the domain, the window of winter readiness as computed, and how it changes when the search for the sea-ice advance ends on the same date for every cohort.

The folder makes the table and the numbers the text quotes with it. It has no figure.

## Why

The sea-ice advance is searched along each trajectory from 1 April to the end of tracking, 200 days after release. The search opens on the same date for every cohort, and it closes later for the late ones:

| Cohort | Spawned | Released | Search ends |
|---|---|---|---|
| First of a season | 22 October | 15 November | 3 June |
| Last of a season | 18 February | 14 March | 30 September |

An early cohort is searched for fewer days, so fewer of its larvae meet an advance. Winter readiness is therefore underestimated for the early spawning dates and M6 is overestimated, and the peak and the window of winter readiness are biased late.

With a common closing date, the search ends on the same date for every cohort. An advance that comes after that date is no advance. This takes advances away from the late cohorts and gives none to the early ones, so it underestimates winter readiness for the late spawning dates and biases the window early. A closing date is a bound on the effect, not a correction: the window as computed and the window with a common closing date lie on the two sides.

## What is computed

- **Outcome.** The one stored for each particle in dataset v3.0.0 (GLORYS12 sea ice), with transport. Nothing is classified in this folder: it counts.
- **Outcome under a closing date.** Only three outcomes are decided at the advance: the two of the larvae ready for winter, and M5. A particle of one of them whose advance comes after the closing date is counted as M6, the outcome of a particle with no advance. Every other particle keeps its outcome. The package of krico-post-production gives the same outcome (`classify.outcome_at_closing`).
- **Closing dates.** Every date from 3 June to 30 September of the spawning year: 120 dates. On 30 September no advance is later, so the outcomes are those of the dataset: this is the result as computed. On 3 June the search has the same length for every cohort: this is the equal search.
- **Ready for winter.** A larva that no rule of the classification removes: it has reached furcilia IV when sea ice advances over it. The winter under sea ice is not simulated, so this is not recruitment. Winter readiness is the share of the releases that are ready for winter. The two outcomes that hold these larvae keep the word `recruit` of the dataset in their names.
- **Spawning date.** A cohort is released 24 days after spawning: the spawning dates run from 22 October to 18 February (19 February in a leap year).
- **Release subarea.** The subarea of the release position, on a 0.05° raster of the CCAMLR shapefile, with 48.6 split at 60°S. The domain is the sum over the subareas, with the particles released outside every subarea.

| Quantity | Definition |
|---|---|
| Curve | Particles as a share of the subarea's own releases, per spawning date: the mean over the 32 spawning years of the rate of each cohort |
| Season mean | Mean of the curve over the 120 spawning dates that exist in every year (22 October to 18 February) |
| Winter readiness | The share of the releases that are ready for winter: the two outcomes of larvae ready for winter together |
| M6 and censored | The two outcomes with no sea-ice advance together, with the particles whose advance comes after the closing date |
| Reclassified | The particles whose advance comes after the closing date, as a share of the releases |
| Window | The run of consecutive dates around the peak of the curve of winter readiness on which that curve is at or above 90% of the peak |
| Common dates | The spawning dates that are in the window under every closing date |
| Rank | Of the subarea among the eight subareas, by the season mean of winter readiness; 1 is the highest |

Three things to know when reading the table:

- **The 90% of the window is a convention.**
- **The equal search is equal but for the first cohorts of a season.** An advance is the first day of a run of 5 days with sea ice, and the run must be complete before the end of tracking. So the last advance of a cohort starts 4 days before the end of its tracking. With the closing date of 3 June, the search of the first four cohorts of a season (five in a leap year, when the tracking of these cohorts ends one day earlier) is shorter than that of the others by 1 to 5 days.
- **The censored particles cannot be told from M6 under a closing date.** A censored particle has no advance and its sea ice is rising at the end of tracking. Whether sea ice was rising on an earlier date is not in the dataset. The tables give the two together, as the figures of the paper do.

## Files

| File | Role |
|---|---|
| `aggregate.py` | Counts the particles of every cohort by spawning date, release subarea and outcome, and by the date of their sea-ice advance; writes `data/closing_date_counts.nc` |
| `data/closing_date_counts.nc` | Per spawning year, spawning day and release subarea: number of particles of each outcome (`counts`), and of each outcome decided at the advance by date of the advance (`advance_counts`) |
| `summary.py` | Computes the outcome under every closing date and the numbers from `data/closing_date_counts.nc`; writes the two tables |
| `data/windows.csv` | The table: one row per subarea and for the domain |
| `data/by_closing_date.csv` | What the table is made from: one row per closing date and subarea, and for the domain |

All of these are committed. The tables are in % of the releases.

Columns of `data/windows.csv`:

| Columns | Content |
|---|---|
| `winter_readiness_mean_pct`, `window_first_date`, `window_last_date`, `window_days` | As computed: season mean of winter readiness, and its window |
| `equal_search_mean_pct`, `equal_search_window_first_date`, `equal_search_window_last_date`, `equal_search_window_days` | The same with the closing date of 3 June |
| `opening_earliest_date`, `opening_latest_date` | The earliest and the latest first date of the window, under all closing dates |
| `end_earliest_date`, `end_latest_date` | The earliest and the latest last date of the window, under all closing dates |
| `common_first_date`, `common_last_date`, `common_days` | The dates that are in the window under every closing date |
| `rank`, `rank_best`, `rank_worst` | The rank as computed, and the best and the worst rank under all closing dates |

A subarea with no larva ready for winter under a closing date has no window under it, and so no value in the columns that cover all closing dates.

Columns of `data/by_closing_date.csv`:

| Columns | Content |
|---|---|
| `closing_date` | From 3 June to 30 September |
| `winter_readiness_mean_pct`, `winter_readiness_peak_pct`, `peak_date` | Season mean and peak of winter readiness |
| `window_first_date`, `window_last_date`, `window_days` | The window |
| `last_date_pct_of_peak` | Winter readiness on the last spawning date (18 February), in % of its peak |
| `M6_and_censored_mean_pct`, `M6_and_censored_first_date_pct`, `M6_and_censored_last_date_pct` | M6 with the censored: season mean, and value on the first and on the last spawning date |
| `reclassified_pct` | Season mean of the share of the releases whose advance comes after the closing date |
| `rank` | Rank of the subarea |

The date of the advance in `data/closing_date_counts.nc` runs over the same 120 dates as the closing dates. Its first date, 3 June, holds every advance on or before 3 June: no closing date is earlier.

## What the folder reads

No script reads a file of another figure or analysis folder, and none imports code from the repository.

| Input | Read by | Where it comes from |
|---|---|---|
| `$KRICO_POST/recruitment/data_v3.0_glorys12/YYYY_MM_DD.nc` | `aggregate.py` | The 3,848 cohort files of dataset v3.0.0 (pass 1), in a clone of krico-post-production |
| `../ccamlr-data/CCAMLR_ASD_EPSG4326.shp` | `aggregate.py` | Bundled in the repository |
| `data/closing_date_counts.nc` | `summary.py` | `aggregate.py` |

`aggregate.py` reads four variables of each cohort file (`outcome`, `advance_day`, `release_lon`, `release_lat`) and checks the file when it reads it:

- the dataset version and the sea-ice source, the release and spawning dates;
- that the outcome codes are the nine of the dataset, in their order;
- that the advance was searched from 1 April;
- that every particle of the three outcomes decided at the advance has an advance, on or before 30 September, and that no particle of M6, censored or exited_domain has one.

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

`python aggregate.py --limit 3` reads the first three cohorts only, as a test; give it another `--out`, or it replaces `data/closing_date_counts.nc`.
