# F1 — Domain map

Figure 1, in two panels:

- **(a) the map:** the computational domain, the assumed spawning zone and the continental shelf, the CCAMLR subareas the results are reported for, and the mean sea-ice edge in February and September for two periods.
- **(b) the diagram:** the first months of a krill larva, from spawning to the advance of sea ice, and where each rule of the classification acts.

## Content of the map, panel (a)

- **Computational domain:** 115°W to 40°E, 78°S to 40°S.
- **Assumed spawning zone:** sea floor between 1000 and 2000 m, inside the subareas.
- **Continental shelf:** sea floor shallower than 1000 m, inside the subareas.
- **CCAMLR subareas:** 48.1 to 48.6 and 88.3. Subarea 48.6 runs from the Antarctic shelf to the open Southern Ocean, and the results are reported for its two halves, split at 60°S: 48.6N and 48.6S.
- **Sea-ice edges:** the 15% contour of the mean monthly sea-ice concentration, for February and September, each for 1979-2015 and 2016-2025. The recent period ends in 2025, the last simulated spawning year.
- **Projection:** South Polar Stereographic, central longitude 37.5°W.

The continental shelf is shown for geographic context. It is not the on-shelf/slope class of the larvae ready for winter: that class takes a sea floor shallower than 2000 m, which inside the subareas is the shelf and the spawning zone of this figure together.

The sea-ice edges are context for the low sea-ice extent since 2016, not analysis: nothing in this folder derives a number from them.

- They are observations, from the NOAA/NSIDC Climate Data Record of Passive Microwave Sea Ice Concentration, G02202 Version 6 (Meier et al., 2026; [doi:10.7265/b18j-z797](https://doi.org/10.7265/b18j-z797)): one continuous record from 1978 under one DOI, with the change of sensor from SSMIS to AMSR2 in January 2025 handled inside the product. The classification uses the sea ice of GLORYS12, not this product.
- February is the ice minimum and September the maximum. September is also the northernmost the ice reaches all year, so it shows whether winter ice arrives at all in 48.3 and 48.6N, which is what the overwintering-habitat rule (M6) depends on.
- Each mean concentration field is computed on the native NSIDC grid, and the 15% contour is taken from that mean (it is not the median of yearly contours). The threshold is the one that detects the sea-ice advance of each particle.

## Content of the diagram, panel (b)

A diagram, not a data figure: it is drawn from shapes and reads no data. Time runs from left to right, from spawning in summer to the advance of sea ice, and depth from the sea surface at the top to the sea floor at the bottom. Neither is to scale.

- **Sea ice,** at both ends of the surface: it retreats before spawning (left) and advances at the end (right).
- **Sea floor:** the assumed spawning zone (1000-2000 m) under the spawning adult, the shelf and slope (shallower than 2000 m) under the winter sea ice. The bottom of the panel is the sea floor at 2000 m on both sides: the spawning zone runs off the panel there, and the shelf and slope come out of it there. Between the two the water is too deep for the sea floor to show.
- **In gray and dashed, what is not simulated:** the adult spawns near the surface, the embryo sinks and hatches at depth, and the nauplius swims back up. This takes 24 days.
- **In black, what is simulated:** the larva drifts with the currents from its first feeding stage (calyptopis I), through the calyptopis and furcilia stages, until sea ice advances over it.
- **The code of each rule of the classification is written where the rule acts,** in a box like those of the subareas of the map, once per rule. The legend says in a few words what each rule removes:

| Rule | Where its code is | In the legend | What it stands for |
|---|---|---|---|
| M1 | On the path, at spawning | Sea ice at spawning | Spawning under sea ice |
| M2 | On the sea floor, in gray | Embryo on the sea floor | The embryo reaches the sea floor before it hatches. No release can meet it: the sea floor of the assumed spawning zone is deeper than the hatching depth |
| M3 | On the ascent of the nauplius | Cold water | Cold water during the descent of the embryo or the ascent of the nauplius |
| M4 | On the drift, between calyptopis and furcilia | Starvation under sea ice | Starvation during the calyptopis stages |
| M5 | On the drift, under the edge of the winter sea ice | Sea ice before furcilia IV | Sea ice advances over a larva younger than furcilia IV |
| M6 | On the drift, short of the winter sea ice | No sea-ice advance | Sea ice never advances over the larva |

- **The larvae that no rule removes** are the furcilia IV to VI under the winter sea ice, labelled "ready for winter": the winter under sea ice is not simulated. They are drawn in two places, which are the two classes: where the sea floor is deeper than 2000 m (off-shelf/slope) and where it is shallower (on-shelf/slope). A dotted line rises between the two from the sea floor at 2000 m, which is at the bottom of the panel.

The diagram gives no threshold of a rule: they are in the text.

## Design

- **Size and type:** the full-page width of AGU, 190 mm, and as high as the two panels need (169 mm): the map keeps the size it has alone on a figure (92.5 mm with its margins), and the diagram below it is as wide as the map and 0.4 times as high as wide. Arial with 8 points as the base size; every other setting keeps matplotlib's default.
- **Panel letters:** "(a)" and "(b)" as plain text in the upper left corner of each panel.
- **Bathymetry zones:** assumed spawning zone in `C0` (blue), continental shelf in `C1` (orange), both at 50% opacity.
- **Boundaries,** all in light gray (`"0.7"`), told apart by their line style:
  - solid: outlines of the CCAMLR subareas;
  - dashed: the computational domain, an external boundary;
  - dotted: the split of 48.6 at 60°S, an internal subdivision. The line follows the parallel and stops at the edges of 48.6.
- **Sea-ice edges:** colour for the period (`C2` green for 1979-2015, `C3` red for 2016-2025) and line style for the month (solid for September, dashed for February), at 70% opacity, above the bathymetry zones and below the boundaries. The concentration is masked to the domain before contouring, so each edge stops at the domain boundary.
- **Subarea labels:** the code of each subarea in a framed, semi-transparent box at the centroid of its polygon; one label for each half of 48.6. The label of 48.1 sits on the northern boundary of the subarea, because its centroid falls on the narrow shelf of the western Peninsula, where it would hide the zones and the sea-ice edges (`CCAMLR_LABEL_ANCHORS`).
- **Three legends,** left-aligned and opaque, one per free corner:
  - upper right: the computational domain, the assumed spawning zone, the continental shelf;
  - lower right, titled "Sea-ice edge:": the four contours, ordered north to south as on the map;
  - lower left: the name of each subarea (48.1 Antarctic Peninsula, 48.2 South Orkney Islands, 48.3 South Georgia, 48.4 South Sandwich Islands, 48.5 Weddell Sea, 48.6N Bouvet, 48.6S Dronning Maud Land, 88.3 Bellingshausen Sea).
- **Land and coastline:** Natural Earth at 50 m, land in gray and coastline in black. The frame of the map is drawn above them.

Gray is kept for geography, colour for data, black for the coastline.

In the diagram:

- **Black and gray:** black for the simulated drift, the larvae on it and their names; gray (`"0.6"`) and a dashed path for what is not simulated. The sea floor takes the gray of the land of the map, and the sea ice a lighter gray. The sea surface, the sea ice and the sea floor have the same black outline.
- **The rules:** each code is in the box of the subarea labels of the map, opaque here so that the path does not show through, and takes the colour of the outcome in Figures 3 and 4 (M1 `C0`, M3 `C1`, M4 `C2`, M5 `C3`, M6 `C4`). These are also colours of the map, where they stand for other things: the two panels do not share a colour code.
- **Lines:** 1.5 points for the paths, the width of the frame for the sea surface, the outlines of the sea ice and of the sea floor and the dotted line.
- **Legend:** in two columns at the bottom of the panel, where the water is too deep for the sea floor to show: the two kinds of path, then the six rules, each with its code in its box and a few words.
- **Pictograms:** the adult, the embryo, the nauplius, the calyptopis and the furcilia are stylised shapes built in `pictograms.py`, not anatomical drawings, and not to scale with each other. They are not taken from another source.

## Files

| File | Role |
|---|---|
| `download_sic.sh` | Fetches the 94 monthly files of G02202 Version 6 (February and September, 1979 to 2025, southern hemisphere) into `data/sic/`, and writes `sic_provenance.txt` |
| `sic_provenance.txt` | DOI, source URL, access date and the sha256 of each downloaded file |
| `aggregate.py` | Masks the GLORYS12 bathymetry to the subareas and computes the four mean sea-ice concentration fields; writes `data/aggregated.nc` (about one minute) |
| `data/aggregated.nc` | The masked bathymetry and the four mean fields, each on its own grid |
| `plot.py` | Draws the figure: the map from `data/aggregated.nc` and the CCAMLR shapefile, the diagram from the shapes of `pictograms.py` |
| `pictograms.py` | The shapes of the diagram: adult krill, embryo, nauplius, calyptopis and furcilia |
| `domain_map.pdf` | Figure 1 for the submission (AGU takes no PNG) |
| `domain_map.png` | The same figure at 500 dpi, for the manuscript draft |

All of these are committed, except `data/sic/` (about 32 MB, ignored by git).

## What the folder reads

No script reads a file of another figure or analysis folder.

| Input | Read by | Where it comes from |
|---|---|---|
| `data/aggregated.nc` | `plot.py` | Committed; written by `aggregate.py` |
| `../ccamlr-data/CCAMLR_ASD_EPSG4326.shp` | `plot.py`, `aggregate.py` | Bundled in the repository |
| Natural Earth land and coastline, 50 m | `plot.py` | Fetched by cartopy on first use, then kept in its cache |
| `$KRICO_GLORYS12/glorys12_bathymetry.nc` | `aggregate.py` | Preprocessing step of [krico-templates](https://github.com/ogourgue/krico-templates) |
| `data/sic/*.nc` | `aggregate.py` | `download_sic.sh` (anonymous HTTPS, no account) |

Python packages: `numpy`, `xarray`, `netCDF4`, `matplotlib`, `cartopy`, `geopandas`, `shapely`; `aggregate.py` also needs `dask`. The Arial font must be installed, or matplotlib falls back to its default font.

## Run

The figure needs only what is committed:

```bash
python plot.py
```

The PDF carries no creation date, so a second run writes the same file.

To compute `data/aggregated.nc` again:

```bash
./download_sic.sh
export KRICO_GLORYS12=/path/to/Pre/GLORYS12
python aggregate.py
python plot.py
```

`download_sic.sh` writes `sic_provenance.txt` again, with a new access date. The checksums must be those of the committed file: `git diff sic_provenance.txt` then shows the access date alone.
