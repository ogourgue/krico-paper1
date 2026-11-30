# S9: recruitment potential weighted by when krill spawn

The curves of `F2_phenology_curve/` give every spawning date the same
number of eggs: they are a per-egg potential. Here they are weighted by a
spawning intensity, the share of the season's eggs spawned on each date.
Particles do not interact, so weighting the curve afterwards is the same
as releasing particles in proportion to spawning.

`weighting.py` reads `../F2_phenology_curve/data/outcome_counts.nc` and
writes `data/spawning_weighted.csv`, `data/spawning_weighted_summary.csv`
and `data/spawning_curves.csv`. It needs no cohort file.

**The spawning curves are provisional.** Spiridonov (1995, Polar Biology
15, 161–174) gives a start and a duration of spawning per type of region.
The curves are built from his abstract alone, which dates the start for
two of the four types used here and gives no date of maximum spawning; the
other dates, and the type of region given to each subarea, are ours. They
are at the top of the script (`TIMING`, `ASSIGNMENT`), to be replaced from
the paper itself.

| Type of region | Start | Duration | Subareas |
|---|---|---|---|
| Southern boundary of the ACC | 20 November to 10 December | 90 to 105 days | 48.2, 48.3, 48.4, 48.6N |
| Bransfield Strait and Palmer Archipelago | 1 December to 10 January (central date assumed) | 80 to 100 days | 48.1 |
| Bellingshausen Sea | 20 December to 15 January | 90 to 105 days (taken as the first type) | 88.3 |
| Southeastern Weddell Sea, Lazarev Sea coast | 20 December to 20 January (assumed) | 40 to 50 days | 48.5, 48.6S |

Each type gives a family of 18 curves: three starts, three durations, and
two shapes (a bell, and a flat season). The summary gives the central
member and the range over the family.

Spawning dates are simulated from 22 October to 18 February. Eggs spawned
later have no curve to be weighted with, so each member comes with its
coverage (the share of the season's eggs spawned on simulated dates), the
weighted potential of those eggs, and their product, a lower bound for the
whole season.

```bash
python weighting.py
```
