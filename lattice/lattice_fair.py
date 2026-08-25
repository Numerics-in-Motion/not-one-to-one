"""The same three lattices, made 1:1.

A viewer said the loading on the hexagon was not 1:1 with the others. He was
right, and measuring the shipped model found he had spotted the smallest of
THREE unequal things:

    1. the load was a point at midspan for the triangle and the square, and
       two nodes 0.308 L apart for the hexagon -- same resultant, gentler
       bending diagram                                      <- what he noticed
    2. the hexagon's supported span was 0.846 L, 15.4% SHORTER
    3. the hexagon's roller sat 0.12 m ABOVE its pin -- one fifth of the
       depth -- because the shared rule "roller = nearest node to (W, 0)"
       found an off-chord node closer than any bottom-chord node

None of that was aimed at the hexagon. One generic rule, written once and
applied to all three, quietly gave one of them a different specimen. That is
the interesting part and it is our own bug.

WHAT THIS MODULE DOES NOT DO

It does not touch `geometry.py`. The published study stays reproducible
exactly as it shipped; this builds a second, corrected specimen beside it so
the two can be run against each other.

HOW THE SPECIMENS ARE MADE EQUAL

Held identical across all three, and gated:

    supported span         both supports at (0, 0) and (W, 0)
    support elevation      both at y = 0, on the bottom chord
    restraint directions   pin (x, y) and roller (y), as before
    depth                  H
    material volume        the shared target, uniform area per structure
    load resultant         exactly midspan
    load model             the same rule for all three, whichever is chosen

WHY THE HEXAGON IS RESCALED BY ITS BOTTOM CHORD, NOT ITS BOUNDING BOX

No honeycomb has a bottom vertex at its own horizontal extreme: a flat-top
cell puts its widest points at mid-height and its bottom pair inboard of them.
So "rescale the bounding box to W" -- what the published study does -- can
never put a bottom node at the support. Rescaling by the BOTTOM CHORD can, and
the price is that the widest cells overhang the supports slightly.

That overhang is kept, and it is a real cost: it consumes part of the shared
material volume without spanning anything. It is the honeycomb's own price for
being tileable, not a thumb on the scale.

WHY THE COLUMN COUNT CHANGES FROM 4 TO 5

An even column count makes the honeycomb left-right ASYMMETRIC -- the shipped
one has bottom nodes at 0.077, 0.231, 0.538 and 0.692, whose centre is 0.385,
not 0.5. Odd counts are symmetric. Five is the nearest odd number to the
shipped four, so it is the smallest change that removes the asymmetry.
"""
from __future__ import annotations

import numpy as np

from geometry import (assign_matched_area, generate_hexagon, generate_square,
                      generate_triangle)

BOTTOM_TOL = 1e-9
FAIR_HEX_COLS = 5      # odd -> left-right symmetric. See the module docstring.


def bottom_chord(s):
    """Indices of the nodes on the lowest horizontal line, left to right."""
    ymin = s.nodes[:, 1].min()
    idx = np.where(np.abs(s.nodes[:, 1] - ymin) <= BOTTOM_TOL)[0]
    return idx[np.argsort(s.nodes[idx, 0])]


def top_chord(s):
    """Indices of the nodes on the highest horizontal line, left to right."""
    ymax = s.nodes[:, 1].max()
    idx = np.where(np.abs(s.nodes[:, 1] - ymax) <= BOTTOM_TOL)[0]
    return idx[np.argsort(s.nodes[idx, 0])]


def align_span(s, W):
    """Slide and stretch in x so the outermost BOTTOM-chord nodes are 0 and W.

    Returns the overhang beyond each support as a fraction of the span. For the
    triangle and the square that is 0 and nothing moves; the honeycomb is the
    only one this does anything to.
    """
    b = bottom_chord(s)
    x0, x1 = s.nodes[b[0], 0], s.nodes[b[-1], 0]
    if x1 - x0 <= 0:
        raise ValueError("%s has no bottom chord to span with" % s.name)
    s.nodes = s.nodes.copy()
    s.nodes[:, 0] = (s.nodes[:, 0] - x0) / (x1 - x0) * W
    lo, hi = s.nodes[:, 0].min(), s.nodes[:, 0].max()
    return (-lo / W, (hi - W) / W)


def set_fair_supports(s, W):
    """Pin at (0, 0), roller at (W, 0). Both ON the bottom chord, same height.

    The published rule was "nearest node to the corner", which is what put one
    roller a fifth of the depth up in the air. This one cannot: it takes the
    ends of the bottom chord, and `align_span` has already put them at 0 and W.
    """
    b = bottom_chord(s)
    s.pin_node, s.roller_node = int(b[0]), int(b[-1])
    y = s.nodes[s.pin_node, 1]
    if abs(s.nodes[s.roller_node, 1] - y) > BOTTOM_TOL:
        raise ValueError("%s: supports at different heights" % s.name)


def load_point(s, W):
    """The published rule: one node at midspan, or the two straddling it,
    weighted so the resultant is exactly midspan."""
    t = top_chord(s)
    xs = s.nodes[t, 0]
    exact = t[np.isclose(xs, 0.5 * W, atol=1e-6)]
    if len(exact):
        return [int(exact[0])], [1.0]
    left, right = t[xs < 0.5 * W], t[xs >= 0.5 * W]
    if not len(left) or not len(right):
        return [int(t[np.argmin(np.abs(xs - 0.5 * W))])], [1.0]
    li = int(left[np.argmax(s.nodes[left, 0])])
    ri = int(right[np.argmin(s.nodes[right, 0])])
    xl, xr = s.nodes[li, 0], s.nodes[ri, 0]
    wr = (0.5 * W - xl) / (xr - xl)
    return [li, ri], [1.0 - wr, wr]


def load_line(s, W):
    """A uniform line load along the top chord, shared by tributary width.

    This is the rule that is actually the same for every topology: a hexagon
    has no node at midspan and never will, so a point load can only ever be
    approximated for it. A line load asks nothing of the node positions.

    The weights are then corrected by one rigid-body shift so the resultant is
    exactly midspan -- tributary widths alone leave it off-centre whenever the
    top chord is not symmetric about the span's centre.
    """
    t = top_chord(s)
    xs = s.nodes[t, 0].astype(float)
    edges = np.concatenate([[xs[0]], 0.5 * (xs[1:] + xs[:-1]), [xs[-1]]])
    w = np.diff(edges)
    w = w / w.sum()
    # one linear tilt about the top chord's midpoint, chosen so that
    # sum(w_i x_i) == W/2 exactly; keeps every weight positive for these shapes
    mid = 0.5 * (xs[0] + xs[-1])
    d = xs - mid
    var = float((w * d * d).sum())
    if var > 0:
        w = w + (0.5 * W - float((w * xs).sum())) * w * d / var
    if (w < 0).any():
        raise ValueError("%s: line load needs a negative weight" % s.name)
    return [int(i) for i in t], [float(v) for v in w]


LOAD_RULES = {"point": load_point, "line": load_line}


def build_fair_structures(config, load_rule="line", hex_cols=FAIR_HEX_COLS):
    """The three lattices, made comparable, with one load rule for all three."""
    g = config["geometry"]
    W, H = float(g["width_m"]), float(g["height_m"])
    nx, ny = int(g["cell_count_x"]), int(g["cell_count_y"])
    hr = int(g.get("hex_rows", 2))
    target_v = float(g["target_material_volume_m3"])
    rule = LOAD_RULES[load_rule]

    out = []
    for s in (generate_triangle(nx, ny, W, H), generate_square(nx, ny, W, H),
              generate_hexagon(hex_cols, hr, W, H)):
        s.overhang = align_span(s, W)
        set_fair_supports(s, W)
        s.load_nodes, s.load_weights = rule(s, W)
        assign_matched_area(s, target_v)
        out.append(s)
    return out


def fairness_report(structures, W):
    """Every invariant the video claims, measured on the built specimens."""
    rows = []
    for s in structures:
        n, ln, lw = s.nodes, s.load_nodes, s.load_weights
        xs = np.array([n[i, 0] for i in ln], dtype=float)
        w = np.array(lw, dtype=float)
        t = top_chord(s)
        rows.append(dict(
            name=s.name,
            # how much of the span the load can enter through at all: the
            # honeycomb's top row of nodes stops well short of its supports,
            # and no load rule can put load where there is no node
            top_extent=float(n[t[-1], 0] - n[t[0], 0]),
            span=float(n[s.roller_node, 0] - n[s.pin_node, 0]),
            support_dy=float(abs(n[s.roller_node, 1] - n[s.pin_node, 1])),
            depth=float(n[:, 1].max() - n[:, 1].min()),
            volume=float(s.total_length() * s.area),
            resultant=float((w * xs).sum()),
            weight_sum=float(w.sum()),
            footprint=float(xs.max() - xs.min()) if len(xs) > 1 else 0.0,
            overhang=tuple(round(float(v), 4) for v in getattr(s, "overhang", (0.0, 0.0))),
            n_load_nodes=len(ln),
            n_nodes=len(n), n_members=len(s.members)))
    return rows
