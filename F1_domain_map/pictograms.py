"""
Pictograms for panel (b) of Figure 1: Antarctic krill and its early life
stages.

  krill()       adult, facing right
  embryo()      embryo
  nauplius()    nauplius, head up, as it swims towards the surface
  calyptopis()  calyptopis, facing right
  furcilia()    furcilia, facing right

Each function returns one pictogram as a shapely geometry, in its own
arbitrary units, with y pointing down. A pictogram is a union of smooth
outlines, from which thin shapes are removed to draw the details (eye, body
segments). The holes are part of the geometry, so a pictogram is filled in a
single colour and whatever lies behind it shows through the details.

The shapes are stylised, not anatomical drawings, and are not taken from
another source. plot.py scales and places them.
"""

from __future__ import annotations

import numpy as np
from shapely.geometry import LineString, Point, Polygon
from shapely.ops import unary_union


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------

def _catmull(p0, p1, p2, p3, n):
    """n points of the Catmull-Rom segment from p1 to p2."""
    t = np.linspace(0, 1, n, endpoint=False)[:, None]
    return 0.5 * (
        2 * p1
        + (-p0 + p2) * t
        + (2 * p0 - 5 * p1 + 4 * p2 - p3) * t**2
        + (-p0 + 3 * p1 - 3 * p2 + p3) * t**3
    )


def open_curve(pts, n=20):
    """Smooth open curve through pts."""
    p = np.array(pts, float)
    if len(p) == 2:
        return p
    ext = np.vstack([2 * p[0] - p[1], p, 2 * p[-1] - p[-2]])
    out = [
        _catmull(ext[i], ext[i + 1], ext[i + 2], ext[i + 3], n)
        for i in range(len(p) - 1)
    ]
    return np.vstack(out + [p[-1:]])


def blob(pts, n=20):
    """Closed shape through pts. A point given as (x, y, 'c') is a sharp corner."""
    corners = [i for i, q in enumerate(pts) if len(q) == 3]
    xy = [(q[0], q[1]) for q in pts]
    if not corners:
        p = np.array(xy, float)
        m = len(p)
        out = [
            _catmull(p[(i - 1) % m], p[i], p[(i + 1) % m], p[(i + 2) % m], n)
            for i in range(m)
        ]
        return Polygon(np.vstack(out)).buffer(0)
    # Rotate so that the list starts at a corner, then smooth each run.
    k = corners[0]
    xy = xy[k:] + xy[:k]
    corners = [c - k for c in corners] + [len(xy)]
    xy = xy + [xy[0]]
    out = []
    for a, b in zip(corners[:-1], corners[1:]):
        out.append(open_curve(xy[a : b + 1], n)[:-1])
    return Polygon(np.vstack(out)).buffer(0)


def stroke(pts, w, smooth=True, cap="round"):
    """Line of width w through pts, as a polygon."""
    c = open_curve(pts) if smooth else np.array(pts, float)
    return LineString(c).buffer(w / 2, cap_style=cap, join_style="round")


def circle(x, y, r):
    return Point(x, y).buffer(r, 48)


def soften(g, r):
    """Round convex and concave corners by radius r."""
    return g.buffer(r).buffer(-2 * r).buffer(r)


# ---------------------------------------------------------------------------
# Adult
# ---------------------------------------------------------------------------

def krill():
    """Antarctic krill: six thoracic legs, five pairs of swimming legs."""
    body = blob(
        [
            (322, 80, "c"),
            (300, 68),
            (268, 62),
            (236, 62),
            (204, 64),
            (170, 68),
            (136, 76),
            (104, 90),
            (78, 108),
            (58, 126),
            (34, 138),
            (10, 142, "c"),
            (30, 150),
            (52, 148),
            (72, 138),
            (92, 124),
            (116, 110),
            (144, 100),
            (174, 96),
            (204, 96),
            (240, 100),
            (276, 102),
            (304, 98),
            (318, 90),
        ]
    )
    eye = circle(330, 92, 10.5)
    ant = [
        stroke([(318, 82), (346, 66), (372, 42), (392, 14)], 3.2),
        stroke([(322, 86), (352, 80), (378, 66), (398, 46)], 3.2),
    ]
    # Thoracic legs (feeding basket), pointing forward and down.
    legs = []
    for i, x in enumerate(np.linspace(304, 236, 6)):
        ln = 30 + 2.5 * i
        legs.append(stroke([(x, 98), (x + 4, 98 + 0.55 * ln), (x + 16, 98 + ln)], 3.0))
    # Pleopods (swimming legs) under the abdomen.
    top = [(204, 64), (170, 68), (136, 76), (104, 90), (78, 108)]
    bot = [(204, 96), (174, 96), (144, 100), (116, 110), (92, 124)]
    pleo, gaps = [], []
    for i, ((xt, yt), (xb, yb)) in enumerate(zip(top, bot)):
        gaps.append(stroke([(xt + 2, yt - 4), (xb + 2, yb + 4)], 2.6, smooth=False))
        mx, my = xb - 14, yb + (1.5 if i < 2 else 4 + 2.2 * (i - 1))
        pleo.append(
            blob(
                [
                    (mx + 5, my - 2, "c"),
                    (mx + 2, my + 12),
                    (mx - 10, my + 24, "c"),
                    (mx - 6, my + 8),
                    (mx - 5, my - 2, "c"),
                ]
            )
        )
    tail_gap = stroke([(60, 120), (72, 142)], 2.6, smooth=False)
    g = soften(unary_union([body, *ant, *legs, *pleo]), 0.8)
    g = g - unary_union([*gaps, tail_gap])
    ring = eye.buffer(2.6) - eye
    return (g - ring).union(eye) - circle(333, 89, 2.6)


# ---------------------------------------------------------------------------
# Early life stages
# ---------------------------------------------------------------------------

def embryo():
    return circle(0, 0, 10)


def nauplius():
    """Nauplius: oval body and three pairs of limbs."""
    body = blob(
        [(50, 6), (70, 20), (78, 48), (68, 80), (50, 96), (32, 80), (22, 48), (30, 20)]
    )
    limbs = []
    for sign in (-1, 1):
        for pts in (
            [(18, 26), (32, 8), (38, -10)],
            [(24, 46), (44, 36), (56, 18)],
            [(20, 64), (38, 66), (50, 56)],
        ):
            limbs.append(stroke([(50 + sign * dx, y) for dx, y in pts], 6))
    return soften(unary_union([body, *limbs]), 1.0)


def calyptopis():
    """Calyptopis: rounded carapace over the eyes, slender forked abdomen."""
    carapace = blob(
        [
            (206, 52),
            (194, 28),
            (164, 16),
            (130, 20),
            (108, 38),
            (102, 58),
            (116, 76),
            (150, 84),
            (184, 78),
            (202, 66),
        ]
    )
    abdomen = stroke([(112, 56), (72, 59), (34, 62)], 17, cap="flat")
    fork = [
        stroke([(38, 62), (16, 52), (2, 42)], 7),
        stroke([(38, 62), (16, 72), (2, 82)], 7),
    ]
    limbs = [
        stroke([(170, 78), (176, 96), (188, 108)], 6),
        stroke([(150, 82), (153, 102), (162, 116)], 6),
        stroke([(130, 80), (130, 98), (136, 112)], 6),
    ]
    antennae = [
        stroke([(202, 50), (220, 40), (236, 26)], 6),
        stroke([(204, 60), (224, 60), (242, 52)], 6),
    ]
    g = soften(unary_union([carapace, abdomen, *fork, *limbs, *antennae]), 1.0)
    gaps = [stroke([(x, 44), (x, 74)], 4, smooth=False) for x in (94, 76, 58)]
    eye = circle(180, 50, 9) - circle(180, 50, 4)
    return g - unary_union([*gaps, eye])


def furcilia(pleopods=5):
    """Furcilia: a small krill with large stalked eyes. The swimming legs
    appear through the furcilia stages; `pleopods` is the number of pairs
    drawn (0 to 5)."""
    body = blob(
        [
            (322, 80, "c"),
            (300, 66),
            (268, 58),
            (236, 58),
            (204, 62),
            (170, 68),
            (136, 76),
            (104, 90),
            (78, 108),
            (58, 126),
            (34, 138),
            (10, 142, "c"),
            (30, 150),
            (52, 148),
            (72, 138),
            (92, 124),
            (116, 110),
            (144, 102),
            (174, 100),
            (204, 102),
            (240, 106),
            (276, 106),
            (304, 100),
            (318, 90),
        ]
    )
    eye = circle(334, 94, 15)
    ant = [
        stroke([(318, 80), (344, 64), (366, 44)], 5),
        stroke([(322, 84), (350, 78), (374, 68)], 5),
    ]
    legs = []
    for i, x in enumerate(np.linspace(300, 248, 3)):
        ln = 26 + 3 * i
        legs.append(
            stroke([(x, 102), (x + 4, 102 + 0.55 * ln), (x + 14, 102 + ln)], 5)
        )
    top = [(204, 62), (170, 68), (136, 76), (104, 90), (78, 108)]
    bot = [(204, 102), (174, 100), (144, 102), (116, 110), (92, 124)]
    pleo, gaps = [], []
    for i, ((xt, yt), (xb, yb)) in enumerate(zip(top, bot)):
        gaps.append(stroke([(xt + 2, yt - 4), (xb + 2, yb + 4)], 4, smooth=False))
        if i >= pleopods:
            continue
        mx, my = xb - 14, yb + (1.5 if i < 2 else 4 + 2.2 * (i - 1))
        pleo.append(
            blob(
                [
                    (mx + 6, my - 2, "c"),
                    (mx + 3, my + 12),
                    (mx - 10, my + 24, "c"),
                    (mx - 7, my + 8),
                    (mx - 6, my - 2, "c"),
                ]
            )
        )
    tail_gap = stroke([(60, 120), (72, 142)], 4, smooth=False)
    g = soften(unary_union([body, *ant, *legs, *pleo]), 0.8)
    g = g - unary_union([*gaps, tail_gap])
    ring = eye.buffer(4) - eye
    return (g - ring).union(eye) - circle(338, 90, 4)
