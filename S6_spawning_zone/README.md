# S6: the two halves of the spawning zone

Particles are released uniformly where the sea floor is between 1000 and
2000 m. `aggregate.py` splits the releases at 1500 m (`--split`) by the
sea-floor depth at the release position and writes
`data/depth_band_counts.nc` (particles by band, spawning date, release
subarea and stored outcome) and `data/depth_band_summary.csv` (season mean
and raw peak of recruitment potential per band, per subarea and for the
domain).

A few particles per cohort fall in a third band, `other`: the depth is read
at the particle, the zone is defined on the grid cells.

```bash
export KRICO_POST=/path/to/krico-post-production
python aggregate.py        # about 20 minutes
```
