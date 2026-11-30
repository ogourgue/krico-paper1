# S5: a warm limit at spawning

A sensitivity, not part of the outcome: what would be removed if spawning
failed in water warmer than a limit.

- `aggregate.py` writes `data/spawning_temperature_counts.nc`: particles by
  the temperature at their release cell on the spawning date (surface,
  mean of the top 100 m, mean of the top 200 m) in bins of 0.25 °C, by
  spawning date, release subarea and stored outcome. A limit at any bin
  edge, or a weighting by a function of temperature, can then be applied
  without the cohort files.
- `summary.py` applies a limit (default 3 °C, `--limit`) and writes
  `data/warm_limit_summary.csv` (share of the releases warmer than the
  limit, recruitment potential with and without it, per subarea and
  layer) and `data/warm_share_by_date.csv` (that share by spawning date,
  for the mean of the top 100 m).

```bash
export KRICO_POST=/path/to/krico-post-production
python aggregate.py        # about 20 minutes
python summary.py
```
