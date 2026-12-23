"""
F1 plot: the domain map and the first months of a krill larva.

Method figure in two panels, the map above the diagram.

Panel (a), the map:
  - the computational domain extent (dashed gray boundary),
  - the assumed spawning zone (bathymetry 1000-2000 m, blue fill),
  - the continental shelf (<1000 m, orange fill),
  - CCAMLR Subareas 48.1-48.6 and 88.3 (light gray outlines + framed labels),
  - mean sea-ice edges for 1979-2015 and 2016-2025, in February and September
    (coloured contours),
  - cartopy land + coastlines.

Subarea 48.6 runs from the Antarctic shelf to the open Southern Ocean, and
the results are reported for its two halves, split at 60°S: 48.6N to the
north and 48.6S to the south. The split is drawn as a dotted gray line
inside the 48.6 polygon, and each half has its own label.

Each sea-ice edge is the 15% contour of a multi-year mean monthly concentration
field (NOAA/NSIDC G02202 v6), contoured on its native grid with the same
PlateCarree transform used for the bathymetry zones. Four contours are drawn:
two months (February, the ice minimum; September, the maximum) by two periods.
The period is encoded by colour and the month by linestyle, both in the legend --
the panel reads as two nested envelopes, inner summer and outer winter.

The edges are observed, independent of the GLORYS12 sea ice that the
classification uses. They are context for the low sea-ice extent since 2016,
not analysis.

Panel (b), the diagram: what happens to a krill larva between spawning and
its first winter, and where each rule of the classification acts. It is drawn
from shapes and reads no data. Time runs from left to right, from spawning in
summer to the advance of sea ice, and depth from the sea surface at the top
to the sea floor at the bottom. Neither is to scale. The bottom of the panel
is the sea floor at 2000 m, on both sides: a deeper sea floor does not show.

  - Gray and dashed: the 24 days between spawning and the first feeding
    stage (calyptopis I), which are not simulated. The embryo sinks and
    hatches at depth, and the nauplius swims back up.
  - Black: the simulated drift with the currents, from calyptopis I to the
    advance of sea ice.
  - The code of each rule in a box like those of the subareas of the map,
    where the rule acts, in the colour of its outcome in Figures 3 and 4. The
    legend says in a few words what each rule removes. M1
    at spawning, M3 on the ascent (it acts during the descent too), M4 during
    the calyptopis stages, M6 when sea ice never advances over the larva, M5 when
    it advances over a larva younger than furcilia IV. M2 (the embryo reaches
    the sea floor before it hatches) is in gray, on the sea floor: no release
    can meet it, because the sea floor of the assumed spawning zone is deeper
    than the hatching depth.
  - The larvae that no rule removes, furcilia IV to VI under sea ice: they
    are ready for winter, which is not simulated. They are drawn in the two
    places that make the two classes: where the sea floor is deeper than
    2000 m (off-shelf/slope) and where it is shallower (on-shelf/slope).

The figure follows the AGU graphic requirements: it is the full-page width of
AGU (190 mm) and as high as the two panels need; Arial with 8 points as the
base size; matplotlib's default colours and rcParams otherwise. South Polar
Stereographic projection, light-gray boundaries ("0.7"), axis spines pushed
above land and coastlines.

Inputs:  data/aggregated.nc                       (aggregate.py)
         ../ccamlr-data/CCAMLR_ASD_EPSG4326.shp   (bundled in the repository)
         Natural Earth land and coastline, 50 m   (fetched by cartopy on
                                                   first use)
         pictograms.py                            (the shapes of panel (b))
Outputs: domain_map.pdf    for the submission (AGU takes no PNG)
         domain_map.png    the same figure at 500 dpi, for the manuscript
                           draft

Usage:
    python plot.py
"""

from __future__ import annotations

from pathlib import Path

import cartopy.crs as ccrs
import cartopy.feature as cfeature
import geopandas as gpd
import matplotlib as mpl
import matplotlib.patches as mpatches
import matplotlib.pyplot as plt
import numpy as np
import xarray as xr
from matplotlib.legend_handler import HandlerBase
from matplotlib.lines import Line2D
from matplotlib.patches import PathPatch
from matplotlib.path import Path as MplPath
from matplotlib.text import Text
from shapely import affinity
from shapely.geometry import LineString, Polygon, box
from shapely.geometry.polygon import orient
from shapely.ops import unary_union

import pictograms


# ---------------------------------------------------------------------------
# Style
# ---------------------------------------------------------------------------

mpl.rcParams.update({
    "font.family": "Arial",
    "font.size": 8,
})

# AGU full-page width, 190 mm, in inches. AGU's full page allows up to 230 mm
# of height; the two panels need less, and the figure is as high as they need.
FIGSIZE_WIDTH = 190 / 25.4
# Height over width of the map: the projected bounding box of the domain
# (115°W to 40°E, 78°S to 40°S, South Polar Stereographic, central longitude
# -37.5°), computed from the boundary of the domain: 5.66 / 11.63 × 10^6 m.
MAP_ASPECT = 0.487
# Margin around the panels, as a share of the width of the figure on the
# sides and of the height of the map with its margins above and below. Twice
# the margin separates the two panels.
MARGIN = 0.02
MAP_HEIGHT = FIGSIZE_WIDTH * MAP_ASPECT
MARGIN_X = MARGIN * FIGSIZE_WIDTH
MARGIN_Y = MARGIN * MAP_HEIGHT
PANEL_WIDTH = FIGSIZE_WIDTH - 2 * MARGIN_X
# Height over width of the diagram.
DIAGRAM_ASPECT = 0.4
DIAGRAM_HEIGHT = PANEL_WIDTH * DIAGRAM_ASPECT
FIGSIZE_HEIGHT = MAP_HEIGHT + 2 * MARGIN_Y + DIAGRAM_HEIGHT

# Distance of a panel letter from the corner of its panel, in points.
LETTER_MARGIN = 4

# Resolution of the PNG, in dots per inch. AGU takes 300 to 600 for a raster.
PNG_DPI = 500


# ---------------------------------------------------------------------------
# Configuration
# ---------------------------------------------------------------------------

# Extent of the computational domain.
LON_MIN, LON_MAX = -115.0, 40.0
LAT_MIN, LAT_MAX = -78.0, -40.0

# CCAMLR subareas covered, with the geographic names given in the legend.
# 48.6 appears as its two halves, split at 60°S.
CCAMLR_AREA_NAMES = {
    "48.1": "Antarctic Peninsula",
    "48.2": "South Orkney Islands",
    "48.3": "South Georgia",
    "48.4": "South Sandwich Islands",
    "48.5": "Weddell Sea",
    "48.6N": "Bouvet",
    "48.6S": "Dronning Maud Land",
    "88.3": "Bellingshausen Sea",
}
# Underlying CCAMLR codes in the shapefile (48.6 unsplit).
CCAMLR_AREAS = ["48.1", "48.2", "48.3", "48.4", "48.5", "48.6", "88.3"]

# Bathymetry depth thresholds for the two zones (meters).
SHELF_MAX = 1000.0
SPAWNING_MIN = 1000.0
SPAWNING_MAX = 2000.0

# Label placement per subarea. "centroid" (the default) centres the label on the
# polygon; "north" centres it on the polygon's northern boundary, at the
# centroid longitude. 48.1 uses "north": its centroid falls on the narrow
# western-Peninsula shelf, where the label would cover the bathymetry zones and
# the sea-ice edges that converge there.
CCAMLR_LABEL_ANCHORS = {
    "48.1": "north",
}

# Latitude at which 48.6 is split into 48.6N and 48.6S.
SPLIT_LAT_486 = -60.0

# Number of points used to densify the 60°S divider line so it follows the
# parallel as a smooth curve when rendered in South Polar Stereographic.
N_DIVIDER_POINTS = 200

# Sea-ice edges: 15% concentration, matching the threshold used for per-particle
# sea-ice advance detection in the classification. Drawn at the
# shared line weight (axes.linewidth) and at alpha 0.7, so four contours sit
# lightly behind the geographic scaffolding.
#
# Both dimensions are encoded, and both appear in the legend: colour for the
# period, linestyle for the month. With the month unmarked, the band between
# the contours would read as ice-free, when it is seasonally ice-covered; the
# reader has to know which line is the winter edge, because the
# overwintering-habitat rule (M6) depends on whether winter ice arrives.
#
# September is solid, February dashed. The sea-ice entries live in their own
# titled legend, ordered north to south as the contours appear on the map: the
# September edge lies furthest north, and within each month the earlier period
# lies north of the recent one.
SIC_THRESHOLD = 0.15
SIC_ALPHA = 0.7
SIC_COLORS = {
    "1979-2015": "C2",
    "2016-2025": "C3",
}
SIC_LINESTYLES = {
    "February": "--",
    "September": "-",
}
SIC_MONTH_LABELS = {"February": "Feb", "September": "Sep"}
SIC_LEGEND_TITLE = "Sea-ice edge:"
SIC_LEGEND_TITLE_WEIGHT = "normal"
SIC_LEGEND_ORDER = [
    ("September", "1979-2015"),
    ("September", "2016-2025"),
    ("February", "1979-2015"),
    ("February", "2016-2025"),
]
# The sea-ice legend takes the remaining free corner: zones sit upper right,
# subarea names lower left.
SIC_LEGEND_LOC = "lower right"

# Above the bathymetry fills (1), below the CCAMLR and domain boundaries (2).
SIC_ZORDER = 1.5


# Map projection, and the coordinate system of the data drawn on it.
PROJECTION = ccrs.SouthPolarStereo(central_longitude=-37.5)
DATA_TRANSFORM = ccrs.PlateCarree()


# ---------------------------------------------------------------------------
# Configuration of the diagram, panel (b)
# ---------------------------------------------------------------------------
#
# Lengths are in hundredths of an inch, with the origin at the top left of
# the panel and y pointing down. The panel is 718 wide and 287 high.

# Time between spawning and the first calyptopis stage, in days, which is not
# simulated: the embryo sinks and hatches at depth, and the nauplius swims
# back up.
DESCENT_ASCENT_DAYS = 24

# Depth of the sea floor that separates the two classes of larvae ready for
# winter, in
# meters.
SHELF_SLOPE_MAX = 2000

# Black for what is simulated, gray for what is not. The sea floor takes the
# gray of the land of the map.
SIMULATED = "black"
NOT_SIMULATED = "0.6"
SEA_ICE_COLOR = "0.93"
SEA_FLOOR_COLOR = "0.85"

# The rules, each in the colour of its outcome in Figures 3 and 4. No release
# can meet M2: it is in the gray of what is not simulated.
RULE_COLORS = {
    "M1": "C0",
    "M2": NOT_SIMULATED,
    "M3": "C1",
    "M4": "C2",
    "M5": "C3",
    "M6": "C4",
}
# What each rule removes, in a few words, for the legend.
RULE_NAMES = {
    "M1": "Sea ice at spawning",
    "M2": "Embryo on the sea floor",
    "M3": "Cold water",
    "M4": "Starvation under sea ice",
    "M5": "Sea ice before furcilia IV",
    "M6": "No sea-ice advance",
}

# Width of the paths, in points. The sea surface, the outlines of the sea ice
# and of the sea floor and the dotted line take axes.linewidth.
PATH_WIDTH = 1.5

# Depth of the sea surface, of the names of the stages, of the drifting
# larvae and of the row of labels below them.
SURFACE = 30
NAMES = 57
LANE = 80
ROW = 101

# Sea ice: x-range of the summer slab (left) and of the winter slab (right),
# and how far a slab reaches above and below the sea surface.
ICE_SUMMER = (-12, 100)
ICE_WINTER = (492, 730)
ICE_ABOVE, ICE_BELOW = 12, 13

# Sea floor: under the spawning adult, the assumed spawning zone; under the
# winter sea ice, the shelf and slope. The bottom of the panel is the sea
# floor at SHELF_SLOPE_MAX for both: the spawning zone runs off the panel
# there, and the shelf and slope come out of it there. Between the two the
# water is too deep for the sea floor to show.
SPAWNING_ZONE = [(-5, 190), (60, 207), (140, 229), (190, 246), (222, 266), (240, 292)]
SHELF_SLOPE = [(613, 318), (618, 287), (624, 254), (637, 222), (661, 195), (694, 178), (726, 172)]
# The point of the sea floor at SHELF_SLOPE_MAX: a point of SHELF_SLOPE, at
# the bottom of the panel.
SHELF_SLOPE_EDGE = (618, 287)

# Stages: width (or height) and centre.
ADULT = ({"w": 110}, (164, 64))
NAUPLIUS = ({"h": 24}, (246, 172))
CALYPTOPIS = ({"w": 40}, (300, LANE))
FURCILIA_EARLY = ({"w": 48}, (412, LANE))
READY_OFF = ({"w": 62}, (566, LANE))
READY_ON = ({"w": 62}, (672, LANE))
EMBRYO_WIDTH = 7
EMBRYOS = ((140, 104), (140, 158), (186, 214))

# Path of the embryo and of the nauplius, in four pieces that leave room for
# the pictograms, and the arrowheads on it (x, y, direction in degrees).
PATH = (
    [(140, 111), (140, 151)],
    [(140, 165), (142, 188), (158, 208), (178, 214)],
    [(194, 214), (222, 210), (241, 197), (246, 188)],
    [(246, 156), (247, 122), (258, 100), (274, 88)],
)
PATH_HEADS = ((140, 144, 90), (246.3, 150, -90))

# Centre of the legend, at the bottom of the panel, where the water is too
# deep for the sea floor to show.
LEGEND_X = 403

# Drift: x-range of the two arrows, between the larvae.
DRIFT = ((328, 384), (444, 524))
HEAD_WIDTH = 7
HEAD_LENGTH = 9

# Where the code of each rule is written (x, y), once per rule: M1 at
# spawning, M2 on the sea floor, M3 on the ascent (it acts on the descent
# too), M4 during the calyptopis stages, M6 short of the winter sea ice and
# M5 under its edge.
RULES = {
    "M1": [(140, 125)],
    "M2": [(186, 242)],
    "M3": [(246.5, 128)],
    "M4": [(351, LANE)],
    "M6": [(468, LANE)],
    "M5": [(497, LANE)],
}


REPO_ROOT = Path(__file__).resolve().parent.parent


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------

def display_path(path: Path) -> str:
    """Render a path repo-relative when it lies inside the repo, else absolute."""
    path = Path(path).resolve()
    try:
        return str(path.relative_to(REPO_ROOT))
    except ValueError:
        return str(path)


def resolve_legend_color(rc_key: str, axes_attr: str) -> str:
    """Resolve matplotlib's 'inherit' sentinel for legend colors."""
    val = mpl.rcParams[rc_key]
    if val == "inherit":
        return mpl.rcParams[axes_attr]
    return val


def make_label_bbox(alpha: float = 1.0):
    """
    Bbox style matching the legend frame.

    `alpha` controls the box facecolor opacity. Defaults to fully opaque.
    Pass a lower value for the in-map CCAMLR area labels, where the
    underlying polygon and bathymetry should remain visible through the
    label frame.
    """
    facecolor = resolve_legend_color("legend.facecolor", "axes.facecolor")
    return dict(
        boxstyle="round",
        facecolor=mpl.colors.to_rgba(facecolor, alpha=alpha),
        edgecolor=resolve_legend_color("legend.edgecolor", "axes.edgecolor"),
        linewidth=mpl.rcParams["axes.linewidth"],
    )


def setup_polar_axes(ax):
    """Configure a polar-stereographic axis with land + coastline.

    Zorder stack (bottom to top):
      bathymetry fills (1) < sea-ice edges (1.5) < CCAMLR + domain
      boundaries (2) < land (3) < coastlines (4) < axis spines (5) <
      CCAMLR labels (10)
    """
    land = cfeature.NaturalEarthFeature(
        "physical", "land", "50m", facecolor="0.85", edgecolor="none"
    )
    ax.add_feature(land, zorder=3)
    ax.coastlines(resolution="50m", linewidth=mpl.rcParams["axes.linewidth"], zorder=4)
    ax.set_extent([LON_MIN, LON_MAX, LAT_MIN, LAT_MAX], crs=DATA_TRANSFORM)
    for spine in ax.spines.values():
        spine.set_zorder(5)


def load_ccamlr_geometries() -> gpd.GeoDataFrame:
    """Load CCAMLR statistical area polygons for the project domain."""
    shp_path = REPO_ROOT / "ccamlr-data" / "CCAMLR_ASD_EPSG4326.shp"
    if not shp_path.exists():
        raise FileNotFoundError(f"CCAMLR shapefile not found: {shp_path}")
    ccamlr = gpd.read_file(shp_path)
    return ccamlr[ccamlr["GAR_Long_L"].isin(CCAMLR_AREAS)]


def split_486(geom_486):
    """
    Split the 48.6 polygon at 60°S into northern and southern halves.

    Returns (north_half, south_half) as shapely geometries. Either may be
    a Polygon or MultiPolygon depending on the original 48.6 shape.
    """
    minx, miny, maxx, maxy = geom_486.bounds
    pad = 1.0  # degrees
    north_box = box(minx - pad, SPLIT_LAT_486, maxx + pad, maxy + pad)
    south_box = box(minx - pad, miny - pad, maxx + pad, SPLIT_LAT_486)
    north_half = geom_486.intersection(north_box)
    south_half = geom_486.intersection(south_box)
    return north_half, south_half


def add_ccamlr_outlines(ax, ccamlr: gpd.GeoDataFrame) -> None:
    """Plot CCAMLR area boundaries (plain light-gray lines)."""
    for _, row in ccamlr.iterrows():
        ax.add_geometries(
            [row.geometry],
            crs=DATA_TRANSFORM,
            facecolor="none",
            edgecolor="0.7",
            linewidth=mpl.rcParams["axes.linewidth"],
            zorder=2,
        )


def add_486_split_line(ax, ccamlr: gpd.GeoDataFrame) -> None:
    """
    Draw a dotted gray line at 60°S inside the 48.6 polygon, marking the
    split between 48.6N and 48.6S.

    The line is densified (N_DIVIDER_POINTS along the lon span) so that
    when rendered on the South Polar Stereographic projection it follows
    the curved 60°S parallel rather than a chord. It is then clipped to
    the 48.6 polygon so it does not extend past the subarea boundary.
    Dotted style distinguishes this internal subdivision from the dashed
    style used for the external computational domain boundary.
    """
    rows = ccamlr[ccamlr["GAR_Long_L"] == "48.6"]
    if rows.empty:
        return
    geom_486 = unary_union(rows.geometry.values)

    # Build a densified horizontal line at 60°S spanning the full lon range
    # of 48.6, with a small pad so clipping by the polygon does not miss
    # the polygon boundary.
    minx, _, maxx, _ = geom_486.bounds
    pad = 1.0
    lons = np.linspace(minx - pad, maxx + pad, N_DIVIDER_POINTS)
    coords = list(zip(lons, np.full_like(lons, SPLIT_LAT_486)))
    full_line = LineString(coords)

    # Clip to the 48.6 polygon. The result may be a MultiLineString if the
    # polygon is multi-part or non-convex (the line exits and re-enters).
    clipped = full_line.intersection(geom_486)
    if clipped.is_empty:
        return

    if hasattr(clipped, "geoms"):
        segments = list(clipped.geoms)
    else:
        segments = [clipped]
    for seg in segments:
        if not isinstance(seg, LineString):
            continue
        xs, ys = seg.xy
        ax.plot(
            list(xs), list(ys),
            color="0.7",
            linestyle=":",
            linewidth=mpl.rcParams["axes.linewidth"],
            transform=DATA_TRANSFORM,
            zorder=2,
        )


def add_domain_boundary(ax) -> None:
    """Plot the model domain boundary as a dashed light-gray line."""
    n = 100
    lon_boundary = np.concatenate([
        np.linspace(LON_MIN, LON_MAX, n),
        np.full(n, LON_MAX),
        np.linspace(LON_MAX, LON_MIN, n),
        np.full(n, LON_MIN),
    ])
    lat_boundary = np.concatenate([
        np.full(n, LAT_MIN),
        np.linspace(LAT_MIN, LAT_MAX, n),
        np.full(n, LAT_MAX),
        np.linspace(LAT_MAX, LAT_MIN, n),
    ])
    ax.plot(
        lon_boundary, lat_boundary,
        color="0.7",
        linestyle="--",
        linewidth=mpl.rcParams["axes.linewidth"],
        transform=DATA_TRANSFORM,
        zorder=2,
    )


def add_sea_ice_edges(ax, ds: xr.Dataset) -> list[Line2D]:
    """
    Contour the mean sea-ice edge for each month and period.

    The G02202 grid is circumpolar, but the map extent is a rectangle in
    projected space that reaches beyond the 115W-40E domain -- so contouring the
    full grid would also draw the East Antarctic and Ross Sea ice edges, as
    spurious lines between the February and September contours. The field is
    therefore masked to the domain before contouring, and each edge terminates
    at the domain boundary.

    Contouring is done on the native NSIDC grid with its 2-D lon/lat
    coordinates; cartopy transforms the grid points, so the contour crosses the
    antimeridian without artefacts.

    Returns one proxy handle per month-period pair (four in total), ordered
    north to south, since contour sets do not provide usable legend handles.
    """
    sic_lon = ds["sic_lon"].values
    sic_lat = ds["sic_lat"].values
    linewidth = mpl.rcParams["axes.linewidth"]

    in_domain = (
        (sic_lon >= LON_MIN) & (sic_lon <= LON_MAX)
        & (sic_lat >= LAT_MIN) & (sic_lat <= LAT_MAX)
    )

    handles = {}
    for month in [str(m) for m in ds["month"].values]:
        linestyle = SIC_LINESTYLES.get(month, "-")
        month_label = SIC_MONTH_LABELS.get(month, month)
        for period in [str(p) for p in ds["period"].values]:
            color = SIC_COLORS.get(period, "C2")
            field = ds["sic_climatology"].sel(month=month, period=period).values
            field = np.where(in_domain, field, np.nan)
            ax.contour(
                sic_lon, sic_lat, field,
                levels=[SIC_THRESHOLD],
                colors=[color],
                linestyles=[linestyle],
                linewidths=linewidth,
                alpha=SIC_ALPHA,
                transform=DATA_TRANSFORM,
                zorder=SIC_ZORDER,
            )
            handles[(month, period)] = Line2D(
                [], [],
                color=color,
                linestyle=linestyle,
                linewidth=linewidth,
                alpha=SIC_ALPHA,
                label=f"{month_label} {period}",
            )

    # Emit in the configured north-to-south order, then anything left over, so
    # an added month or period still reaches the legend.
    ordered = [handles.pop(key) for key in SIC_LEGEND_ORDER if key in handles]
    ordered.extend(handles.values())
    return ordered


def add_ccamlr_labels(ax, ccamlr: gpd.GeoDataFrame) -> None:
    """Plot CCAMLR area code labels at polygon centroids, in semi-transparent
    framed boxes (so the underlying polygon and bathymetry remain visible).

    Subarea 48.6 gets two labels (48.6N, 48.6S) at the centroids of its
    two halves split at 60°S. CCAMLR_LABEL_ANCHORS overrides placement where a
    centroid falls somewhere the label would obscure the data.
    """
    bbox = make_label_bbox(alpha=0.7)

    def place(geom, label: str) -> None:
        if geom.is_empty:
            return
        centroid = geom.centroid
        anchor = CCAMLR_LABEL_ANCHORS.get(label, "centroid")
        # bounds = (minx, miny, maxx, maxy); maxy is the northern boundary.
        lat = geom.bounds[3] if anchor == "north" else centroid.y
        ax.text(
            centroid.x, lat, label,
            transform=DATA_TRANSFORM,
            ha="center", va="center",
            bbox=bbox,
            zorder=10,
        )

    for _, row in ccamlr.iterrows():
        code = row["GAR_Long_L"]
        if code == "48.6":
            north_half, south_half = split_486(row.geometry)
            place(north_half, "48.6N")
            place(south_half, "48.6S")
        else:
            place(row.geometry, code)


def panel_letter(ax, letter: str) -> None:
    """
    The letter of a panel, as plain text in its upper left corner. The
    corner of both panels is empty, so the letter needs no patch behind it.
    """
    ax.annotate(letter, xy=(0, 1), xycoords="axes fraction",
                xytext=(LETTER_MARGIN, -LETTER_MARGIN),
                textcoords="offset points", ha="left", va="top", zorder=10)


# ---------------------------------------------------------------------------
# Helpers of the diagram, panel (b)
# ---------------------------------------------------------------------------

def fit(geom, w=None, h=None):
    """Scale geom to width w or height h (to the smaller scale if both)."""
    x0, y0, x1, y1 = geom.bounds
    s = min(
        w / (x1 - x0) if w else np.inf,
        h / (y1 - y0) if h else np.inf,
    )
    return affinity.scale(geom, s, s, origin=(x0, y0))


def put(geom, cx, cy):
    """Move geom so that its centre is at (cx, cy)."""
    x0, y0, x1, y1 = geom.bounds
    return affinity.translate(geom, cx - (x0 + x1) / 2, cy - (y0 + y1) / 2)


def place(pictogram, spec):
    """Scale and move a pictogram: spec is (size, centre)."""
    size, centre = spec
    return put(fit(pictogram, **size), *centre)


def drift_arrow(x_start, x_end, y):
    """Horizontal arrow at depth y, pointing right, as wide as the paths."""
    half = PATH_WIDTH / 72 * 100 / 2
    x_base = x_end - HEAD_LENGTH
    shaft = Polygon([
        (x_start, y - half),
        (x_base + 1, y - half),
        (x_base + 1, y + half),
        (x_start, y + half),
    ])
    head = Polygon([
        (x_end, y),
        (x_base, y - HEAD_WIDTH / 2),
        (x_base, y + HEAD_WIDTH / 2),
    ])
    return unary_union([shaft, head])


def arrowhead(x, y, angle, size=5):
    """Small arrowhead at (x, y), pointing in the direction `angle`."""
    tri = Polygon([(size, 0), (-0.5 * size, -0.6 * size), (-0.5 * size, 0.6 * size)])
    return affinity.translate(affinity.rotate(tri, angle, origin=(0, 0)), x, y)


def sea_ice(x0, x1, seed):
    """Slab of sea ice between x0 and x1, floating at the surface, with a
    slightly uneven outline."""
    rng = np.random.default_rng(seed)
    xs = np.linspace(x0, x1, 9)
    top = [(x, SURFACE - ICE_ABOVE + rng.uniform(-1.5, 1.5)) for x in xs]
    bottom = [(x, SURFACE + ICE_BELOW + rng.uniform(-2, 2)) for x in xs[::-1]]
    return pictograms.blob(top + bottom)


def sea_floor(profile, height):
    """Sea floor below a profile, down to well under the panel."""
    curve = [tuple(p) for p in pictograms.open_curve(profile)]
    floor = height + 40
    return Polygon([(curve[0][0], floor), *curve, (curve[-1][0], floor)])


def to_patch(geom, **kwargs):
    """Patch of a polygon or multipolygon, holes included."""
    polygons = [geom] if geom.geom_type == "Polygon" else list(geom.geoms)
    vertices, codes = [], []
    for polygon in polygons:
        # Exterior and holes wound in opposite directions, so that the holes
        # are left empty.
        polygon = orient(polygon, 1.0)
        for ring in [polygon.exterior, *polygon.interiors]:
            xy = np.asarray(ring.coords)
            vertices.append(xy)
            codes.append(
                [MplPath.MOVETO]
                + [MplPath.LINETO] * (len(xy) - 2)
                + [MplPath.CLOSEPOLY]
            )
    return PathPatch(
        MplPath(np.vstack(vertices), np.concatenate(codes)), **kwargs
    )


class RuleKey:
    """Legend entry of a rule."""

    def __init__(self, rule: str):
        self.rule = rule


class RuleKeyHandler(HandlerBase):
    """Legend handle of a rule: its code in its box, as on the diagram, with
    less padding, so that the box fits in a line of the legend."""

    def create_artists(self, legend, orig_handle, xdescent, ydescent, width,
                       height, fontsize, trans):
        return [Text(width / 2 - xdescent, height / 2 - ydescent,
                     orig_handle.rule, color=RULE_COLORS[orig_handle.rule],
                     ha="center", va="center_baseline", fontsize=fontsize,
                     bbox={**make_label_bbox(), "boxstyle": "round,pad=0.15"},
                     transform=trans)]


# ---------------------------------------------------------------------------
# Panel (b): the diagram
# ---------------------------------------------------------------------------

def draw_life_cycle(ax) -> None:
    """Draw the first months of a krill larva and the rules where they act."""
    width, height = 100 * PANEL_WIDTH, 100 * DIAGRAM_HEIGHT
    ax.set_xlim(0, width)
    ax.set_ylim(height, 0)
    ax.set_xticks([])
    ax.set_yticks([])
    for spine in ax.spines.values():
        spine.set_zorder(5)
    frame_width = mpl.rcParams["axes.linewidth"]

    def draw(geom, color, **kwargs):
        ax.add_patch(to_patch(geom, facecolor=color,
                              **{"edgecolor": "none", **kwargs}))

    def text(x, y, s, color=SIMULATED, ha="center"):
        ax.text(x, y, s, color=color, ha=ha, va="center")

    # Sea floor, sea ice and the sea surface between the two slabs.
    for profile in (SPAWNING_ZONE, SHELF_SLOPE):
        draw(sea_floor(profile, height), SEA_FLOOR_COLOR)
        curve = pictograms.open_curve(profile)
        ax.plot(curve[:, 0], curve[:, 1], color=SIMULATED,
                linewidth=frame_width)
    for x_range, seed in ((ICE_SUMMER, 3), (ICE_WINTER, 5)):
        draw(sea_ice(*x_range, seed=seed), SEA_ICE_COLOR,
             edgecolor=SIMULATED, linewidth=frame_width)
    xs = np.linspace(ICE_SUMMER[1], ICE_WINTER[0], 200)
    waves = 2 * np.pi * 7 * (xs - xs[0]) / (xs[-1] - xs[0])
    ax.plot(xs, SURFACE + 1.6 * np.sin(waves), color=SIMULATED,
            linewidth=frame_width, zorder=0.5)

    # The sea floor at 2000 m, and the line that separates the two classes
    # of larvae ready for winter above it.
    edge_x, edge_y = SHELF_SLOPE_EDGE
    ax.plot([edge_x, edge_x], [NAMES + 10, edge_y], color="0.7",
            linestyle=":", linewidth=frame_width)

    # Before the simulation: adult, embryos, nauplius and their path.
    draw(place(pictograms.krill(), ADULT), NOT_SIMULATED)
    draw(place(pictograms.nauplius(), NAUPLIUS), NOT_SIMULATED)
    for centre in EMBRYOS:
        draw(place(pictograms.embryo(), ({"w": EMBRYO_WIDTH}, centre)),
             NOT_SIMULATED)
    for piece in PATH:
        curve = pictograms.open_curve(piece)
        ax.plot(curve[:, 0], curve[:, 1], color=NOT_SIMULATED,
                linewidth=PATH_WIDTH, dashes=(3, 2.5), solid_capstyle="butt")
    for x, y, angle in PATH_HEADS:
        draw(arrowhead(x, y, angle), NOT_SIMULATED)

    # The simulation: the larvae and their drift.
    draw(place(pictograms.calyptopis(), CALYPTOPIS), SIMULATED)
    draw(place(pictograms.furcilia(pleopods=2), FURCILIA_EARLY), SIMULATED)
    for ready in (READY_OFF, READY_ON):
        draw(place(pictograms.furcilia(pleopods=5), ready), SIMULATED)
    for x_start, x_end in DRIFT:
        draw(drift_arrow(x_start, x_end, LANE), SIMULATED)

    # The rules, where they act: their codes in boxes like those of the
    # subareas of the map, but opaque, so that the path does not show
    # through the code.
    for rule, points in RULES.items():
        for x, y in points:
            ax.text(x, y, rule, color=RULE_COLORS[rule], ha="center",
                    va="center", bbox=make_label_bbox(), zorder=3)

    # Labels.
    text(44, SURFACE, "Sea ice retreats")
    text(611, SURFACE, "Sea ice advances")
    text(131, 104, "Spawning", NOT_SIMULATED, ha="right")
    text(131, 158, "Embryo", NOT_SIMULATED, ha="right")
    text(264, 172, "Nauplius", NOT_SIMULATED, ha="left")
    text(193, 154, f"{DESCENT_ASCENT_DAYS} days", NOT_SIMULATED)
    text(CALYPTOPIS[1][0], NAMES, "Calyptopis I-III")
    text(FURCILIA_EARLY[1][0], NAMES, "Furcilia I-III")
    text(edge_x, NAMES, "Furcilia IV-VI, ready for winter")
    text(READY_OFF[1][0], ROW, "off-shelf/slope")
    text(READY_ON[1][0], ROW, "on-shelf/slope")
    text(8, 254, "Assumed spawning zone", ha="left")
    text(8, 266.5, "(1000-2000 m)", ha="left")
    text(width - 8, 254, "Shelf and slope", ha="right")
    text(width - 8, 266.5, f"(<{SHELF_SLOPE_MAX} m)", ha="right")
    text(edge_x - 5, edge_y - 14, f"{SHELF_SLOPE_MAX} m", ha="right")

    # Legend, in two columns: the two parts of the path, then the rules. The
    # lines are a little further apart than by default, to keep the boxes of
    # the rules apart.
    ax.legend(
        [
            Line2D([], [], color=NOT_SIMULATED, linewidth=PATH_WIDTH,
                   dashes=(3, 2.5)),
            Line2D([], [], color=SIMULATED, linewidth=PATH_WIDTH),
            *[RuleKey(rule) for rule in RULE_NAMES],
        ],
        ["Not simulated", "Simulated drift", *RULE_NAMES.values()],
        handler_map={RuleKey: RuleKeyHandler()},
        ncols=2,
        labelspacing=0.65,
        loc="lower center",
        bbox_to_anchor=(LEGEND_X / width, 0),
        alignment="left",
        framealpha=1.0,
    )


# ---------------------------------------------------------------------------
# Plot
# ---------------------------------------------------------------------------

def plot(aggregated_path: Path, out_path: Path) -> None:
    ds = xr.open_dataset(aggregated_path)
    hdept = ds["bathymetry_masked"].values
    nav_lon = ds["nav_lon"].values
    nav_lat = ds["nav_lat"].values

    # Build the two bathymetry zones from the masked field.
    shelf = np.where((hdept > 0) & (hdept < SHELF_MAX), hdept, np.nan)
    spawning = np.where(
        (hdept >= SPAWNING_MIN) & (hdept <= SPAWNING_MAX), hdept, np.nan
    )

    # ------------------------------------------------------------------
    # Figure
    # ------------------------------------------------------------------
    # The map keeps the size and the margins it has alone on a figure; the
    # diagram takes the same width below it.
    fig = plt.figure(figsize=(FIGSIZE_WIDTH, FIGSIZE_HEIGHT))
    map_height = MAP_HEIGHT - 2 * MARGIN_Y
    ax = fig.add_axes(
        [
            MARGIN_X / FIGSIZE_WIDTH,
            1 - (MARGIN_Y + map_height) / FIGSIZE_HEIGHT,
            PANEL_WIDTH / FIGSIZE_WIDTH,
            map_height / FIGSIZE_HEIGHT,
        ],
        projection=PROJECTION,
    )
    ax_diagram = fig.add_axes(
        [
            MARGIN_X / FIGSIZE_WIDTH,
            MARGIN_Y / FIGSIZE_HEIGHT,
            PANEL_WIDTH / FIGSIZE_WIDTH,
            DIAGRAM_HEIGHT / FIGSIZE_HEIGHT,
        ]
    )
    setup_polar_axes(ax)

    # Bathymetry zones at zorder=1 (below boundaries and land).
    # Spawning zone in C0 (blue), continental shelf in C1 (orange).
    ax.contourf(
        nav_lon, nav_lat, spawning,
        levels=[SPAWNING_MIN, SPAWNING_MAX],
        colors=["C0"],
        alpha=0.5,
        transform=DATA_TRANSFORM,
        zorder=1,
    )
    ax.contourf(
        nav_lon, nav_lat, shelf,
        levels=[0, SHELF_MAX],
        colors=["C1"],
        alpha=0.5,
        transform=DATA_TRANSFORM,
        zorder=1,
    )

    # Boundaries.
    ccamlr = load_ccamlr_geometries()
    add_ccamlr_outlines(ax, ccamlr)
    add_486_split_line(ax, ccamlr)
    add_domain_boundary(ax)

    # Sea-ice edges (above the bathymetry fills, below the boundaries).
    sic_handles = add_sea_ice_edges(ax, ds)

    # CCAMLR labels (above land, above coastlines).
    add_ccamlr_labels(ax, ccamlr)

    # ------------------------------------------------------------------
    # Legends
    # ------------------------------------------------------------------
    # Legend 1 (upper right): the domain and the two bathymetry zones.
    domain_patch = mpatches.Patch(
        facecolor="none", edgecolor="0.7", linestyle="--",
        label="Computational domain",
    )
    spawning_patch = mpatches.Patch(
        facecolor="C0", alpha=0.5, edgecolor="none",
        label="Assumed spawning zone (1000-2000 m)",
    )
    shelf_patch = mpatches.Patch(
        facecolor="C1", alpha=0.5, edgecolor="none",
        label="Continental shelf (<1000 m)",
    )
    legend_zones = ax.legend(
        handles=[domain_patch, spawning_patch, shelf_patch],
        loc="upper right",
        alignment="left",
        framealpha=1.0,
    )

    # Legend 2 (lower right): sea-ice edges, in their own titled box so the
    # month and period encodings read as one key rather than four loose
    # entries.
    legend_sic = ax.legend(
        handles=sic_handles,
        title=SIC_LEGEND_TITLE,
        title_fontproperties={"weight": SIC_LEGEND_TITLE_WEIGHT},
        alignment="left",
        loc=SIC_LEGEND_LOC,
        framealpha=1.0,
    )

    # Legend 3 (lower left): CCAMLR subarea code -> geographic name.
    # The entries have no handle, so the legend reads as a plain list of
    # "code: name" lines.
    area_handles = [
        mpatches.Patch(facecolor="none", edgecolor="none",
                       label=f"{code}: {name}")
        for code, name in CCAMLR_AREA_NAMES.items()
    ]
    legend_areas = ax.legend(
        handles=area_handles,
        loc="lower left",
        alignment="left",
        handlelength=0,
        handletextpad=0,
        framealpha=1.0,
    )
    # Re-add the earlier legends (matplotlib keeps only the most recent).
    ax.add_artist(legend_zones)
    ax.add_artist(legend_sic)
    panel_letter(ax, "(a)")

    # ------------------------------------------------------------------
    # Panel (b)
    # ------------------------------------------------------------------
    draw_life_cycle(ax_diagram)
    panel_letter(ax_diagram, "(b)")

    # No creation date in the PDF: two runs then write the same file, and
    # git shows a change only when the figure changes.
    for path, options in (
            (out_path.with_suffix(".pdf"), {"metadata": {"CreationDate": None}}),
            (out_path.with_suffix(".png"), {"dpi": PNG_DPI})):
        fig.savefig(path, **options)
        print(f"Wrote {display_path(path)}")
    plt.close(fig)


def main():
    here = Path(__file__).resolve().parent
    aggregated_path = here / "data" / "aggregated.nc"
    out_path = here / "domain_map"

    if not aggregated_path.exists():
        raise FileNotFoundError(
            f"Aggregated file not found: {aggregated_path}\n"
            f"Run aggregate.py first."
        )

    plot(aggregated_path, out_path)


if __name__ == "__main__":
    main()