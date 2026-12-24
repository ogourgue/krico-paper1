# TS — Rule overlap

A table of the Supporting Information: what the fixed order of the rules does to the outcomes. The classification gives each larva one outcome, the first rule that removes it, so a larva removed by an early rule is never tested by a later one. Here every rule is tested on every particle, whatever the other rules say. The folder makes the table and the numbers the text quotes with it:

- the share of the releases each rule removes in the order of the rules, and the share it removes when it is tested alone, for the domain and per release subarea;
- which earlier rule hides the difference;
- how many larvae another order would move between "too much sea ice" and "too little sea ice";
- the larvae removed by M4 that sea ice had already advanced over.

## What is computed

- **Order of the rules.** M1 (sea ice at spawning), M3 (cold water before the first feeding stage), M4 (a calyptopis too long under sea ice), then the state of the larva when sea ice advances over it: ready for winter, or M5 (not at furcilia IV). A larva that meets no sea-ice advance while it is tracked is M6, censored, or out of the domain.
- **Ready for winter.** A larva that no rule of the classification removes: it has reached furcilia IV when sea ice advances over it. The winter under sea ice is not simulated, so this is not recruitment. No rule removes such a larva, so the order of the rules does not change winter readiness, the share of the releases that are ready for winter. The outcomes that hold these larvae keep the word `recruit` of the dataset in their names.
- **Tested alone.** A rule is tested with the rules before it switched off. M5, M6 and the exit are tested as if M1, M3 and M4 removed nothing.
- **Spawning date.** A cohort is released 24 days after spawning: the spawning dates run from 22 October to 18 February (19 February in a leap year).
- **Release subarea.** The subarea of the release position, on a 0.05° raster of the CCAMLR shapefile, with 48.6 split at 60°S. The domain is the sum over the subareas, with the particles released outside every subarea (0.13%).

| Quantity | Definition |
|---|---|
| Season mean | Particles as a share of the subarea's own releases: the mean over the 32 spawning years of the rate of each cohort, then the mean over the 120 spawning dates that exist in every year (22 October to 18 February). Every number of the tables is a season mean, except the one column named `share` |
| Assigned | The larvae whose outcome is the rule |
| Alone | The larvae the rule removes when it is tested alone |
| Hidden | Alone minus assigned: the larvae the rule would remove, that a rule before it has removed already. Split by that rule: M1, M3 (and not M1), M4 (and neither M1 nor M3) |
| M6 and censored | The two outcomes with no sea-ice advance, together |
| `ready_for_winter`, alone | The larvae that have reached furcilia IV at their sea-ice advance, whatever M1, M3 and M4 say |
| Several rules | The larvae that more than one rule removes when each is tested alone: M1, M3, M4, and one of M5, M6 or the exit |
| Too much sea ice | M1, M4 and M5 together. Assigned: the outcome is one of the three. Alone: at least one of the three removes the larva |
| Too little sea ice | M6 and censored |
| Too much and too little | M1 or M4 removes the larva, and it meets no sea-ice advance: the larvae another order of the rules would move from the first group to the second |
| Advance first | A larva removed by M4 whose sea-ice advance comes before its starvation day, the day its run of days under sea ice becomes too long. It is still a calyptopis at the advance |
| In time order | M4 without the larvae of the line above, and M5 with them |

M3 and the exit from the domain are in neither group.

## What the table can and cannot say

- **The order does not change winter readiness.** It changes how the larvae that are not ready for winter are shared between the rules.
- **A rule tested alone on a larva an earlier rule removed is a test on a larva that did not exist.** A larva removed by M1 was never spawned, and one removed by M3 or M4 died early. Their later tests are made on the trajectory the larva would have followed. So "alone" says how many larvae a rule would remove if it came first, not how many it removes.
- **Under any order, the share of a rule lies between two values.** The highest is "alone" (the rule comes first). For M5, M6 and the exit, which are tested last, the lowest is "assigned".
- **Too much and too little sea ice are not exclusive.** A larva can be spawned under sea ice, or starve under it as a calyptopis, and then drift to where no sea ice advances while it is tracked. The search for the advance ends with the tracking, so M6 is overcounted for the early spawning dates: a longer search could only lower this overlap.
- **Advance first is one comparison of two stored days** (`advance_day` and `m4_first_run_day`). The advance is searched from 1 April, so a larva under sea ice since March has its advance on 1 April.
- **One classification.** The thresholds are those of the paper. The overlap under another threshold is not computed.

No rule of the classification is written in this folder. Every test is read from the `krico_recruitment` package of [krico-post-production](https://github.com/ogourgue/krico-post-production), the package that produced the stored outcome.

## Files

| File | Role |
|---|---|
| `aggregate.py` | Tests every rule alone on every particle and counts by spawning date, release subarea and what the particle meets; writes `data/overlap_counts.nc` |
| `job.sh` | Runs `aggregate.py` as a batch job on the ECMWF HPC |
| `data/overlap_counts.nc` | Per spawning year, spawning day, release subarea, M1, M3, M4 (met or not), advance first (or not) and end state: number of particles |
| `summary.py` | Computes the numbers from `data/overlap_counts.nc`; writes the two tables |
| `data/rule_overlap.csv` | One row per subarea and rule, and for the domain: assigned, alone, hidden, and hidden by M1, by M3 and by M4 (empty where a rule cannot hide another) |
| `data/order_summary.csv` | One row per subarea, and for the domain: several rules; too much and too little sea ice, assigned and alone, and both; M4 and M5 as assigned and in time order, the M4 larvae with the advance first and their share of the M4 larvae |

All of these are committed. The tables are in % of the releases, except `M4_advance_first_share_pct`, in % of the larvae removed by M4.

## What the folder reads

No script reads a file of another figure or analysis folder, and none imports code from the repository.

| Input | Read by | Where it comes from |
|---|---|---|
| `$KRICO_POST/recruitment/data_v3.0_glorys12/YYYY_MM_DD.nc` | `aggregate.py` | The 3,848 cohort files of dataset v3.0.0 (pass 1), in a clone of krico-post-production |
| The `krico_recruitment` package | `aggregate.py` | `$KRICO_POST/recruitment` |
| `../ccamlr-data/CCAMLR_ASD_EPSG4326.shp` | `aggregate.py` | Bundled in the repository |
| `data/overlap_counts.nc` | `summary.py` | `aggregate.py` |

`aggregate.py` checks every cohort file when it reads it: the dataset version and the sea-ice source, the release and spawning dates, and that the tests, read in the order of the rules, give back the stored outcome of every particle. It also checks that every particle is counted once, and that every larva with the advance first is M5 at its advance.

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

`--data` names another folder of cohort files than `$KRICO_POST/recruitment/data_v3.0_glorys12`. `python aggregate.py --limit 3` reads the first three cohorts only, as a test; give it another `--out`, or it replaces `data/overlap_counts.nc`.

On the ECMWF HPC, from this folder:

```bash
mkdir -p logs
sbatch job.sh
```

`job.sh` runs `aggregate.py` with one process per core it was given. A second word names the folder of the cohort files: `sbatch job.sh /path/to/data_v3.0_glorys12`.
