"""Polygon masks from shapefiles, for the maskregion operator.

Plain longitude/latitude .shp files are read with a small built-in reader, so no GIS
packages are needed. Projected shapefiles (a .prj starting with PROJCS), GeoJSON and
GeoPackage need geopandas, which also reprojects them to longitude/latitude.

A "feature" is a list of rings (N x 2 arrays of lon, lat). Inside-ness is decided per
feature with the even-odd rule, so holes work; a point is inside when it is in any feature.
"""
from __future__ import annotations

import os
import struct
from pathlib import Path

import numpy as np

from pvcdo_io import ToolError

_SHP_TYPES = {0: "null", 1: "point", 3: "polyline", 5: "polygon", 8: "multipoint", 11: "pointz",
              13: "polylinez", 15: "polygonz", 18: "multipointz", 21: "pointm", 23: "polylinem",
              25: "polygonm", 28: "multipointm", 31: "multipatch"}
_POLYGONS = (5, 15, 25)


# ------------------------------------------------------------------- reading --
def read_polygons(path) -> list:
    p = Path(os.path.expanduser(str(path)))
    if not p.exists():
        raise ToolError(f"{path}: no such file")
    if p.suffix.lower() == ".shp":
        prj = p.with_suffix(".prj")
        projected = False
        for q in (prj, p.with_suffix(".PRJ")):
            if q.exists():
                projected = q.read_text(errors="ignore").lstrip().upper().startswith(("PROJCS", "PROJCRS"))
                break
        if not projected:
            return _read_shp(p)
    return _read_with_geopandas(p)


def _read_shp(p: Path) -> list:
    raw = p.read_bytes()
    if len(raw) < 100 or struct.unpack(">i", raw[:4])[0] != 9994:
        raise ToolError(f"{p.name}: not a valid .shp file")
    kind = struct.unpack("<i", raw[32:36])[0]
    if kind not in _POLYGONS:
        raise ToolError(f"{p.name}: holds {_SHP_TYPES.get(kind, 'unknown')} shapes, not polygons")
    features, pos = [], 100
    while pos + 8 <= len(raw):
        words = struct.unpack(">i", raw[pos + 4:pos + 8])[0]
        body = raw[pos + 8:pos + 8 + 2 * words]
        pos += 8 + 2 * words
        if len(body) < 44 or struct.unpack("<i", body[:4])[0] not in _POLYGONS:
            continue                                         # null shape
        nparts, npoints = struct.unpack("<2i", body[36:44])
        parts = np.frombuffer(body, "<i4", nparts, 44)
        xy = np.frombuffer(body, "<f8", 2 * npoints, 44 + 4 * nparts).reshape(npoints, 2)
        bounds = [*parts, npoints]
        rings = [xy[a:b] for a, b in zip(bounds[:-1], bounds[1:]) if b - a >= 3]
        if rings:
            features.append([r.astype(float) for r in rings])
    if not features:
        raise ToolError(f"{p.name}: no polygons found")
    return features


def _read_with_geopandas(p: Path) -> list:
    try:
        import geopandas as gpd
    except ImportError as exc:
        raise ToolError(f"{p.name}: this file needs geopandas (pip install geopandas pyogrio); "
                        "plain lon/lat .shp files work without it") from exc
    gdf = gpd.read_file(p)
    if gdf.crs is not None and not gdf.crs.is_geographic:
        gdf = gdf.to_crs(4326)
    features = []
    for geom in gdf.geometry:
        if geom is None or geom.is_empty:
            continue
        rings = []
        for poly in getattr(geom, "geoms", [geom]):
            if poly.geom_type != "Polygon":
                continue
            rings.append(np.asarray(poly.exterior.coords, float)[:, :2])
            rings.extend(np.asarray(r.coords, float)[:, :2] for r in poly.interiors)
        if rings:
            features.append(rings)
    if not features:
        raise ToolError(f"{p.name}: no polygons found")
    return features


# ------------------------------------------------------------------- testing --
def _edges(rings):
    x1, y1, x2, y2 = [], [], [], []
    for r in rings:
        nxt = np.roll(r, -1, axis=0)
        x1.append(r[:, 0]); y1.append(r[:, 1]); x2.append(nxt[:, 0]); y2.append(nxt[:, 1])
    return tuple(np.concatenate(a) for a in (x1, y1, x2, y2))


def _relevant(edges, xmin, ymin, ymax):
    """Drop edges that cannot be crossed by a ray to the east from any of the points."""
    x1, y1, x2, y2 = edges
    keep = ~(((y1 > ymax) & (y2 > ymax)) | ((y1 <= ymin) & (y2 <= ymin)) | (np.maximum(x1, x2) < xmin))
    keep &= y1 != y2
    return tuple(a[keep] for a in edges)


def _grid_one(x, y, edges, shift):
    """Scan-line fill for a regular grid: x (nx,), y (ny,) -> bool (ny, nx)."""
    out = np.zeros((y.size, x.size), bool)
    xs = x + shift
    x1, y1, x2, y2 = _relevant(edges, xs.min(), y.min(), y.max())
    if x1.size == 0:
        return out
    slope = (x2 - x1) / (y2 - y1)
    for j, yy in enumerate(y):
        cross = (y1 > yy) != (y2 > yy)
        if not cross.any():
            continue
        hits = np.sort(x1[cross] + (yy - y1[cross]) * slope[cross])
        right = hits.size - np.searchsorted(hits, xs, side="right")   # crossings east of each cell
        out[j] = right % 2 == 1
    return out


def _points_one(px, py, edges, shift):
    """General case (curvilinear grids): flat px, py -> bool."""
    inside = np.zeros(px.shape, bool)
    xs = px + shift
    x1, y1, x2, y2 = _relevant(edges, xs.min(), py.min(), py.max())
    for a, b, c, d in zip(x1, y1, x2, y2):
        cond = (b > py) != (d > py)
        if not cond.any():
            continue
        xi = a + (py[cond] - b) * (c - a) / (d - b)
        inside[cond] ^= xs[cond] < xi
    return inside


def _shifts(features, lo, hi):
    """Multiples of 360 deg that bring a feature's longitude range over [lo, hi]."""
    for rings in features:
        xs = np.concatenate([r[:, 0] for r in rings])
        for k in (-360.0, 0.0, 360.0):
            if xs.max() + k >= lo and xs.min() + k <= hi:
                yield rings, k


def mask_grid(lon, lat, features) -> np.ndarray:
    """Regular grid (1-D lon, 1-D lat) -> bool (nlat, nlon), True inside."""
    lon, lat = np.asarray(lon, float), np.asarray(lat, float)
    out = np.zeros((lat.size, lon.size), bool)
    for rings, k in _shifts(features, lon.min(), lon.max()):
        # the polygon shifted by +k is the same as the grid shifted by -k
        out |= _grid_one(lon, lat, _edges(rings), -k)
    return out


def mask_points(lon, lat, features) -> np.ndarray:
    """Any shape of lon/lat arrays (same shape) -> bool of that shape, True inside."""
    lon, lat = np.asarray(lon, float), np.asarray(lat, float)
    px, py = lon.ravel(), lat.ravel()
    out = np.zeros(px.shape, bool)
    ok = np.isfinite(px) & np.isfinite(py)
    for rings, k in _shifts(features, np.nanmin(px), np.nanmax(px)):
        edges = _edges(rings)
        xmin, ymin = min(r[:, 0].min() for r in rings), min(r[:, 1].min() for r in rings)
        xmax, ymax = max(r[:, 0].max() for r in rings), max(r[:, 1].max() for r in rings)
        near = ok & (px >= xmin + k) & (px <= xmax + k) & (py >= ymin) & (py <= ymax)
        if near.any():
            out[near] |= _points_one(px[near], py[near], edges, -k)
    return out.reshape(lon.shape)
