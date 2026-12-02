# S9: recruitment potential weighted by when krill spawn

The curves of `F2_phenology_curve/` give every spawning date the same
number of eggs: they are a per-egg potential. Here they are weighted by a
spawning intensity, the share of the season's eggs spawned on each date.
Particles do not interact, so weighting the curve afterwards is the same
as releasing particles in proportion to spawning.

`weighting.py` reads `../F2_phenology_curve/data/outcome_counts.nc` and
writes `data/spawning_weighted.csv`, `data/spawning_weighted_summary.csv`
and `data/spawning_curves.csv`. It needs no cohort file.

Spawning timing is from Spiridonov (1995, Polar Biology 15, 161–174):
start, end and some maxima of spawning from larval stage compositions,
corrected with adult maturity stages, for ten seasons from 1975/76 to
1986/87 around the Antarctic Peninsula (his Figure 2) and single seasons
elsewhere (his Figures 4 and 5), grouped into five types of region in his
Discussion. `TIMING` and `ASSIGNMENT`, at the top of the script, give the
source of each number.

| Type of region | Start (early, central, late) | Duration (days) | Subareas |
|---|---|---|---|
| Southern boundary of the ACC | 20 November, 1 December, 25 December | 60, 98, 110 | 48.2; 48.3 and 48.4 (ours) |
| Bransfield Strait and Palmer Archipelago | 22 November, 13 December, 16 January | 50, 90, 110 | 48.1; 48.6N (the paper says it may belong here) |
| Bellingshausen Sea | 27 December, 8 January, 22 January | 80, 98, 115 | 88.3 |
| South-eastern Weddell Sea, Lazarev Sea coast | 26 December, 5 January, 25 January | 45, 60, 70 | 48.6S; 48.5 (ours) |

To state with any result:

- The paper works with its own regions. 48.1 holds four of them, with
  different timing; the paper has no sample in 48.4 and 48.5, and does not
  place South Georgia (48.3).
- The dates of Figure 2 are read from the drawn bars, to within a few
  days. The estimates behind them are approximate: 25 days from the egg to
  calyptopis I and 13 days per stage after that, with no error given.
- The seasons are 1975/76 to 1986/87, before the simulated years, and the
  start moves by one to one and a half months from year to year with the
  retreat of the sea ice. One curve per type of region is a climatology.
- The paper gives no distribution within a season. Where it dates a single
  maximum, it falls 10 to 35 days after the start; the long seasons have
  two or three maxima. The two shapes are ours.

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
