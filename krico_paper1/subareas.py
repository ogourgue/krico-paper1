"""
CCAMLR subareas: names, order, and the rule that assigns a position to one.

The rule is the 0.05 degree raster of the CCAMLR shapefile: a position
takes the subarea of the raster cell that holds it, and a raster cell takes
the subarea whose polygon contains its centre. Subarea 48.6 is split at
60 S. The raster is finer than the model grid (1/12 degree). It is the rule
of the per-subarea aggregates of krico-paper2 (FS1_ice_product/aggregate.py),
from which build_lookup and assign are taken unchanged.

The names are ours: CCAMLR gives its subareas numbers and coordinates.
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np

SHAPEFILE = (Path(__file__).resolve().parents[1] / "ccamlr-data"
             / "CCAMLR_ASD_EPSG4326.shp")
SHAPE_FIELD = "GAR_Long_L"
SUBAREA_CODES = ["48.1", "48.2", "48.3", "48.4", "48.5", "48.6", "88.3"]
SPLIT_LAT_486 = -60.0

# Order of the subarea dimension, west to east; "outside" is last.
SUBAREAS = ["88.3", "48.1", "48.2", "48.3", "48.4", "48.5", "48.6N", "48.6S",
            "outside"]
N_SUBAREAS = len(SUBAREAS)
OUTSIDE = SUBAREAS.index("outside")

NAMES = {
    "88.3": "Bellingshausen Sea",
    "48.1": "Antarctic Peninsula",
    "48.2": "South Orkney Islands",
    "48.3": "South Georgia",
    "48.4": "South Sandwich Islands",
    "48.5": "Weddell Sea",
    "48.6N": "Bouvet",
    "48.6S": "Dronning Maud Land",
    "outside": "Outside the subareas",
}

# Lookup raster: the model domain with a small margin.
LOOKUP_RES = 0.05
LON_MIN, LON_MAX = -116.0, 41.0
LAT_MIN, LAT_MAX = -79.0, -39.0


def build_lookup(shp_path: Path = SHAPEFILE):
    """
    Rasterise the subarea polygons. Returns (labels[n_lat, n_lon] int8,
    lon_edges, lat_edges). A cell holds the index of its subarea in
    SUBAREAS; OUTSIDE where no polygon contains the cell centre.
    """
    import geopandas as gpd
    import shapely
    from shapely.ops import unary_union

    ccamlr = gpd.read_file(shp_path)
    ccamlr = ccamlr[ccamlr[SHAPE_FIELD].isin(SUBAREA_CODES)]

    lon_edges = np.arange(LON_MIN, LON_MAX + LOOKUP_RES / 2, LOOKUP_RES)
    lat_edges = np.arange(LAT_MIN, LAT_MAX + LOOKUP_RES / 2, LOOKUP_RES)
    lon_c = 0.5 * (lon_edges[:-1] + lon_edges[1:])
    lat_c = 0.5 * (lat_edges[:-1] + lat_edges[1:])
    LON, LAT = np.meshgrid(lon_c, lat_c)

    labels = np.full(LON.shape, OUTSIDE, dtype=np.int8)
    for code in SUBAREA_CODES:
        rows = ccamlr[ccamlr[SHAPE_FIELD] == code]
        if rows.empty:
            print(f"WARNING: subarea {code} not in shapefile", file=sys.stderr)
            continue
        geom = unary_union(rows.geometry.values)
        inside = shapely.contains_xy(geom, LON, LAT) & (labels == OUTSIDE)
        if code == "48.6":
            labels[inside & (LAT >= SPLIT_LAT_486)] = SUBAREAS.index("48.6N")
            labels[inside & (LAT < SPLIT_LAT_486)] = SUBAREAS.index("48.6S")
        else:
            labels[inside] = SUBAREAS.index(code)
    return labels, lon_edges, lat_edges


def assign(labels, lon_edges, lat_edges, lon, lat):
    """
    Subarea index of each position; OUTSIDE for a missing position or one
    off the raster.
    """
    lon = np.asarray(lon)
    lat = np.asarray(lat)
    out = np.full(lon.shape, OUTSIDE, dtype=np.int8)
    ok = np.isfinite(lon) & np.isfinite(lat)
    i = np.searchsorted(lat_edges, lat[ok], side="right") - 1
    j = np.searchsorted(lon_edges, lon[ok], side="right") - 1
    inb = (i >= 0) & (i < labels.shape[0]) & (j >= 0) & (j < labels.shape[1])
    vals = np.full(int(ok.sum()), OUTSIDE, dtype=np.int8)
    vals[inb] = labels[i[inb], j[inb]]
    out[ok] = vals
    return out


class Lookup:
    """The raster, built once: Lookup()(lon, lat) gives subarea indices."""

    def __init__(self, shp_path: Path = SHAPEFILE):
        self.shapefile = Path(shp_path)
        self.labels, self.lon_edges, self.lat_edges = build_lookup(shp_path)

    def __call__(self, lon, lat):
        return assign(self.labels, self.lon_edges, self.lat_edges, lon, lat)
