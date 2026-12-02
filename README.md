# KRICO: Paper 1

Figures and analysis for KRICO Paper 1: *Timing of sea-ice retreat and advance governs the January peak and regional asymmetries in Antarctic krill larval recruitment*. Publication-ready visualizations of 32-year hindcast (1994–2025) larval dispersal outcomes and spatial connectivity across CCAMLR Areas 48 and 88.

Author: Olivier Gourgue (RBINS)

Related repositories:

* __[krico-templates](https://github.com/ogourgue/krico-templates)__ — Simulation templates (Parcels + GLORYS12v1)
* __[krico-post-production](https://github.com/ogourgue/krico-post-production)__ — Post-processing and recruitment classification pipeline

## Revision for dataset v3.0.0 (branch `paper1-revision`)

This branch is in transition from the submitted version (dataset v2.0.0) to
the revision (dataset v3.0.0). The sections below still describe the
submitted version. Written for v3.0.0 so far:

| Folder | Scripts | Content |
|---|---|---|
| `F2_phenology_curve/` | `aggregate.py`, `summary.py` | Particle counts by spawning date, release subarea and outcome; season means and peaks of recruitment potential per subarea. `plot.py` still draws the submitted figure from `data/aggregated.nc` |
| `S4_threshold_sensitivity/` | `sweep.py`, `compare.py`, `overlap.py` | The classification under one changed parameter at a time; overlap of the criteria |
| `S5_warm_limit/` | `aggregate.py`, `summary.py` | Counts by temperature at spawning; what a warm limit would remove |
| `S6_spawning_zone/` | `aggregate.py` | Counts by depth band of the spawning zone |
| `S2_m6_window_sensitivity/` | `sweep.py`, `compare.py` | The classification under a common closing date of the advance detection; the bracket of the peak date per subarea. `ice_reachability.py` is still that of the submitted version |
| `F4_source_to_fate/` | `aggregate.py`, `summary.py` | Counts from release subarea to fate subarea, per outcome; the source-to-fate matrices |
| `S7_chlorophyll/` | `aggregate.py`, `summary.py` | Every chlorophyll index of pass 2 by spawning date, release subarea and outcome; agreement of the two products |
| `S8_no_transport_control/` | `control.py`, `summary.py` | Every particle classified again as a larva held in its release cell, beside its outcome with transport. Also reads the release-cell files (`KRICO_GLORYS12_RELEASE_CELLS`) |
| `S9_spawning_weighting/` | `weighting.py` | The curves of F2 weighted by a spawning intensity, with spawning timing from Spiridonov (1995); the sensitivity of 48.1 to its type of region. Reads the counts of F2, no cohort file |

- **Each folder runs on its own.** These folders each hold a copy of
  `common.py` (the spawning-date axis, the subareas, reading and checking
  the cohort files, the definitions of the curves). The copies are
  identical and must stay so: `shasum -a 256 */common.py`.
- **Axis.** Results are drawn against the spawning date, 24 days before the
  release date: 22 October to 18 February (19 February in a leap year).
- **Subareas.** A position takes its subarea from the 0.05° raster of the
  CCAMLR shapefile, with 48.6 split at 60°S. Names: Bellingshausen Sea
  (88.3), Antarctic Peninsula (48.1), South Orkney Islands (48.2), South
  Georgia (48.3), South Sandwich Islands (48.4), Weddell Sea (48.5), Bouvet
  (48.6 north of 60°S), Dronning Maud Land (48.6 south of 60°S).
- **Rules.** No rule of the classification is written in this repository.
  The scripts count particles; any variant of the outcome is computed by
  the `krico_recruitment` package of krico-post-production.
- **Data.** `KRICO_POST` points at a clone of krico-post-production (branch
  `paper1-revision` until v3.0.0 is released) that holds
  `recruitment/data_v3.0_glorys12/` (pass 1) and `recruitment/data_v3.0_chl/`
  (pass 2). Every file is checked when it is read, including that the
  package of the clone gives back the stored outcome.

The v3.0.0 outputs (`*/data/`) are produced from the full dataset on the
laptop. Those of F2, S4, S5, S6, S2, F4, S7, S8 and S9 are committed.

## Folder naming

Four kinds of folder, distinguished by prefix:

- `F*` — main-text figures (F1–F5).
- `FS*` — Supporting Information figures (FS1, FS2). These behave like the `F*` folders: each produces a rendered figure.
- `MS*` — Supporting Information movies (MS1). The aggregation runs on the HPC and is too large to track; the frames are rendered locally.
- `S*` — supporting analyses (S1, S2, S3). These produce no figure. Their requirements differ: S1 reads the raw trajectories and imports the recruitment package rather than only its outputs, so it is heavier than any figure folder; S2 and S3 read only the recruitment outputs, like the `F*` aggregations.

Each folder maps to one or two items in the manuscript:

| Folder | Manuscript item |
|---|---|
| `F1_domain_map` | Figure 1 |
| `F2_phenology_curve` | Figure 2 |
| `F3_outcome_composition` | Figure 3 |
| `F4_source_maps` | Figure 4, Table S1 |
| `F5_destination_maps` | Figure 5, Table S2 |
| `FS1_phenology_per_year` | Figure S1 |
| `FS2_currents` | Figure S2 |
| `MS1_outcome_movie` | Movie S1 |
| `S1_m1_offset_sensitivity` | Text S1 |
| `S2_m6_window_sensitivity` | Text S2 |
| `S3_displacement` | Discussion (displacement statistic) |

AGU numbers the Text, Figure and Table series separately in the Supporting Information, so a shared number does not mean a shared item: `S1` is Text S1 and `FS1` is Figure S1, and the two are unrelated. Tables S1 and S2 are produced by `ccamlr_summary.py` in the F4 and F5 folders rather than by a folder of their own.

## Environment

Most of this repository runs locally on Python 3.14.7. Three workloads run on the ECMWF HPC instead, on Python 3.13.13: `FS2_currents/aggregate.py` and `MS1_outcome_movie/aggregate.py`, each submitted via its `job.sh`, and `S1_m1_offset_sensitivity/`, submitted via its `sweep.sh`. Neither environment requires Parcels — every folder here reads simulation output rather than producing it.

The split follows the environment variables described below: folders needing `KRICO_GLORYS12`, `KRICO_ROOT` or `KRICO_RUNS` run on the HPC, everything else runs locally. In particular `S2_m6_window_sensitivity/` and `S3_displacement/` run on a laptop despite reading the same recruitment outputs as S1.

Dependencies are `numpy`, `xarray`, `pandas`, `netCDF4`, `matplotlib`, `cartopy`, `geopandas` and `shapely`. S1 additionally imports the `krico_recruitment` package from [krico-post-production](https://github.com/ogourgue/krico-post-production), which is why its `KRICO_POST` must point at a clone of that repository rather than at a directory of outputs.

## Reproducing the figures

The aggregated NetCDF files (`F*/data/aggregated.nc`, `FS2_currents/data/aggregated.nc`) and the rendered figures (`F*/*.png`, `FS*/*.png`) are committed to the repo, so reproducing each figure requires only:

```bash
cd F1_domain_map
python plot.py
```

Repeat in `F2_phenology_curve`, `F3_outcome_composition`, `F4_source_maps`, `F5_destination_maps`, `FS1_phenology_per_year`, and `FS2_currents`. The CCAMLR Statistical Areas shapefile is bundled at `ccamlr-data/`. No environment variables or external data are needed for this workflow.

Two folders depart from that pattern:

- **`FS1_phenology_per_year`** has no `aggregate.py` and no `data/`. It needs exactly the quantities F2 already computes, so its `plot.py` reads `../F2_phenology_curve/data/aggregated.nc` directly. Duplicating the aggregation would let the two figures disagree about the same numbers.
- **`MS1_outcome_movie`** renders movie frames rather than a figure. Its `data/aggregated.nc` holds one cohort's daily positions (a few hundred MB), so it is gitignored. Regenerating it needs the raw trajectories, via `MS1_outcome_movie/job.sh` on the HPC. See `MS1_outcome_movie/README.md`.

## Re-running the aggregation from scratch

To regenerate the `aggregated.nc` files from upstream sources, three environment variables are required:

- `KRICO_POST` — path to the krico-post-production root directory (e.g., `/path/to/krico-post-production`). Used by F2, F3, F4, F5 `aggregate.py`; recruitment outcome data is read from `$KRICO_POST/recruitment/data`.
- `KRICO_GLORYS12` — path to the GLORYS12 preprocessing output directory containing `glorys12_bathymetry.nc` (e.g., `/path/to/Pre/GLORYS12`). Used by F1 `aggregate.py` only.
- `KRICO_ROOT` — path to the KRICO project root, from which `Pre/GLORYS12/` is derived. Used by FS2 `aggregate.py` only, to read the reformatted velocity fields (`glorys12_u_YYYY_MM.nc`, `glorys12_v_YYYY_MM.nc`).

The recruitment outcome data is archived on Zenodo (DOI: [10.5281/zenodo.22548763](https://doi.org/10.5281/zenodo.22548763)); see [krico-post-production](https://github.com/ogourgue/krico-post-production) for the download workflow. That is version 2.0.0 of the dataset, the M1-at-spawning classification these figures are built on; version 1.0.0 evaluated M1 at release and will not reproduce them. The GLORYS12 bathymetry and the reformatted velocity fields are produced by the preprocessing step in [krico-templates](https://github.com/ogourgue/krico-templates).

F1 additionally needs observed sea-ice concentration, which is not committed (~22 MB). Run `F1_domain_map/download_sic.sh` first; it fetches the February and September monthly files of the NOAA/NSIDC Climate Data Record (G02202 v6, DOI: [10.7265/b18j-z797](https://doi.org/10.7265/b18j-z797)) into `F1_domain_map/data/sic/` (gitignored) over anonymous HTTPS, and records DOI, source URL, access date and per-file checksums in `F1_domain_map/sic_provenance.txt` (committed).

FS2 is a batch job rather than an interactive one — ~1.5 TB of reads over 384 monthly files, ~4.5 h: submit `FS2_currents/job.sh` rather than running its `aggregate.py` on a login node. It checkpoints every 12 month-pairs and resumes, so an interrupted run does not start over.

After each aggregation run, re-run the corresponding `plot.py` to regenerate the figure.

## Supporting analyses

`S*` folders hold analyses that support a claim in the manuscript rather than producing a figure. S1 and S2 back the Supporting Information texts; S3 backs a statement in the Discussion.

- `S1_m1_offset_sensitivity/` — how much the M1 classification depends on the descent-ascent offset between spawning and calyptopis I.
- `S2_m6_window_sensitivity/` — how much the seasonal decline in M6 depends on the advance-detection window, which lengthens through the release season.
- `S3_displacement/` — how far particles travel between release and the moment their fate is determined, as displacement and as along-track path length.

They differ in what they need. In addition to `KRICO_POST` and `KRICO_GLORYS12` above, S1 requires:

- `KRICO_RUNS` — path to the raw trajectory simulations (e.g., `/path/to/KRICO/Runs`). The raw trajectories are not publicly archived; see [krico-post-production](https://github.com/ogourgue/krico-post-production).

Note that S1 uses `KRICO_POST` to import `krico_recruitment`, so it must point at a clone of the pipeline repository, not merely at a directory of recruitment outputs. It also reads the GLORYS12 monthly sea-ice files (`glorys12_ice_YYYY_MM.nc`) from `KRICO_GLORYS12`, alongside the bathymetry that F1 uses.

S2 and S3 need only `KRICO_POST`, and read recruitment outputs from `$KRICO_POST/recruitment/data` exactly as the `F*` aggregations do. S2's second test also reads the committed `F1_domain_map/data/aggregated.nc` for the sea-ice edge, so nothing is downloaded. Both run on a laptop.

See each folder's own README for what the analysis establishes and how to run it.

## Layout

```
F1_domain_map/                  # methods: domain, bathymetry zones, CCAMLR subareas, sea-ice edges
F2_phenology_curve/             # headline: 32-year mean recruitment success vs release date
F3_outcome_composition/         # 32-year mean fractional outcome breakdown vs release date
F4_source_maps/                 # release-position density per outcome (where particles came from)
F5_destination_maps/            # fate-position density per outcome (where particles ended up)
FS1_phenology_per_year/         # SI figure: per-year success curves and the distribution of peak dates
FS2_currents/                   # SI figure: 32-year mean circulation over the 50-200 m release depth band
MS1_outcome_movie/              # SI movie: one cohort followed day by day until its outcomes are decided
S1_m1_offset_sensitivity/       # SI analysis: sensitivity of M1 to the descent-ascent offset
S2_m6_window_sensitivity/       # SI analysis: sensitivity of M6 to the advance-detection window
S3_displacement/                # Discussion: distance travelled between release and fate
ccamlr-data/                    # CCAMLR Statistical Areas shapefile (bundled; see ccamlr-data/README.md)
```

Each figure folder contains its own `README.md`, `aggregate.py`, `plot.py`, `data/aggregated.nc`, and the rendered PNG(s), with one exception: FS1 has no `aggregate.py` or `data/` (it reads F2's aggregation). F1 additionally contains `download_sic.sh` and `sic_provenance.txt`; F4 and F5 additionally contain `ccamlr_summary.py` and `ccamlr_summary.csv`; FS2 additionally contains `job.sh`. MS1 is a movie folder: it contains `README.md`, `aggregate.py`, `job.sh`, `plot.py` and `make_movie.sh`, and its `data/aggregated.nc` and `frames/` are gitignored. The `S*` folders are not figure folders: S1 contains `sweep.py`, `sweep.sh`, `compare.py` and its output CSV; S2 contains `sweep.py`, `compare.py`, `ice_reachability.py` and two output CSVs; S3 contains `displacement.py` and its output CSV.
