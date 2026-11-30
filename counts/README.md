# counts: particle counts of dataset v3.0.0

The table behind the curves by spawning date, the outcome breakdowns, the
source-to-fate matrices and the tables of release and fate shares.

- `aggregate.py` reads the 3,848 cohort files of
  `$KRICO_POST/recruitment/data_v3.0_glorys12/` and writes
  `data/outcome_counts.nc`: particles by spawning year, spawning day,
  release subarea, fate subarea and outcome.
- `summary.py` reads that file and writes `data/subarea_summary.csv` (season
  mean and raw peak of recruitment potential, for the on-shelf/slope class
  and for both classes, per release subarea and for the domain) and
  `data/subarea_curves.csv` (the curves by spawning date).

Conventions, in `krico_paper1/`: the axis is the spawning date
(`season.py`); a position takes its subarea from the 0.05° raster of the
CCAMLR shapefile (`subareas.py`); the outcome is the stored one, checked
against the package when each file is read (`cohorts.py`).

The peak dates of `summary.py` are raw: the bracket of the advance window
(Text S2) has to be applied per subarea before an optimum date is quoted.

```bash
export KRICO_POST=/path/to/krico-post-production
python aggregate.py        # about 20 minutes
python summary.py
```
