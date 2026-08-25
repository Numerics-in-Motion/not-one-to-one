"""A viewer said the test wasn't 1:1. He was right, and it was three things.

    python -m pip install -r requirements.txt
    python reproduce.py                 # a couple of seconds
    python reproduce.py --no-check      # run without the release gate

THE COMMENT

Under a video comparing three lattices -- triangular, square and hexagonal, all
holding the same volume of steel over the same depth, loaded until each
collapsed -- a viewer wrote:

    "I don't think the loading on the hexagon one is 1:1 to the others"

He was right. Measuring the shipped model found he had spotted the SMALLEST of
three unequal things.

WHAT WAS UNEQUAL

Boundary conditions were assigned by one generic rule for all three: pin =
nearest node to (0, 0), roller = nearest node to (W, 0), load = the top node
nearest midspan or, when two straddle it, both, weighted so the RESULTANT is
exactly midspan. Nothing in it points at the hexagon. On a honeycomb it
produced a different specimen anyway:

                 supported span   roller above pin   load applied at
    triangle         1.000              0            1 node,  x = 0.500
    square           1.000              0            1 node,  x = 0.500
    hexagon      0.846  (-15.4%)     0.12 m          2 nodes, 0.462 / 0.769

The 0.12 m is a fifth of the depth. And the honeycomb is not even left-right
symmetric: its bottom chord runs 0.077, 0.231, 0.538, 0.692, whose centre is
0.385, not 0.5. That asymmetry is the root cause -- an EVEN column count does
not tile a rectangle symmetrically, and "nearest node to the corner" then
reached for a node off the bottom chord.

WHAT THIS SCRIPT RUNS

A 2x2. Geometry as shipped or corrected, load as a point at midspan or as a
line along the top chord:

    A  shipped   point      the published test, reproduced
    B  shipped   line
    C  corrected point      the correction, same load rule as published
    D  corrected line

and the answer is two-sided:

    correcting the geometry costs the hexagon 19.3% and moves NOBODY
    changing the load rule DOES move second place
    the triangle wins all four

WHAT CANNOT BE MADE 1:1

No load rule is identical for all three topologies. A honeycomb has no node at
midspan and none near its supports -- its top chord reaches only 57% of the
span -- so a "spread" load on it is still bunched in the middle. That is part
of why it gains 5% where the square gains 53%. Both rules are reported here
rather than one being declared the fair one.

WHY THE SOLVER IS SHIPPED RATHER THAN REWRITTEN

`lattice/` holds the study's own modules, byte for byte. A rewrite that agrees
on most cases is not validated, and byte identity is a guarantee a rewrite
cannot offer. `reference/reference_canonical.json` was frozen from those
modules BEFORE they were copied here, and carries a SHA-256 of each one -- so
the gate below is not this package marking its own homework: it checks that
what you are running is what produced the reference, and then that it still
produces the same numbers on your machine.
"""
from __future__ import annotations

import argparse
import json
import hashlib
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "lattice"))

import numpy as np

import lattice_fair as F
from geometry import build_all_structures
from materials import Material
from simulation import run_all
from utils import load_config

NAMES = ["triangle", "square", "hexagon"]
LABEL = dict(triangle="TRIANGLE", square="SQUARE", hexagon="HEXAGON")
REF = os.path.join(HERE, "reference", "reference_canonical.json")
TOL = 1e-9


def sha(path):
    with open(path, "rb") as f:
        return hashlib.sha256(f.read()).hexdigest()


def gate(label, ok, detail=""):
    print("   [%s] %s%s" % ("PASS" if ok else "FAIL", label,
                            ("   %s" % detail) if detail else ""))
    return bool(ok)


def check_sources(ref):
    """The release gate: are these the files that made the reference?"""
    ok = True
    for mod, want in sorted(ref["source_sha256"].items()):
        got = sha(os.path.join(HERE, "lattice", mod + ".py"))
        same = got == want
        ok &= same
        if not same:
            print("       %s.py differs: %s != %s" % (mod, got[:12], want[:12]))
    ok &= sha(os.path.join(HERE, "config.json")) == ref["config_sha256"]
    return gate("the shipped solver is byte-identical to the one that "
                "produced the reference", ok,
                "%d files" % (len(ref["source_sha256"]) + 1))


def ranking(loads, tie=0.03):
    order = sorted(NAMES, key=lambda k: -loads[k])
    groups, cur = [], [order[0]]
    for k in order[1:]:
        if abs(loads[k] - loads[cur[-1]]) / max(loads[cur[-1]], 1e-30) <= tie:
            cur.append(k)
        else:
            groups.append(cur)
            cur = [k]
    groups.append(cur)
    return " > ".join(" = ".join(LABEL[k] for k in g) for g in groups)


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--no-check", action="store_true",
                    help="run without comparing to the frozen reference")
    a = ap.parse_args(argv)
    t0 = time.time()

    ref = json.load(open(REF, encoding="utf-8"))
    cfg = load_config(os.path.join(HERE, "config.json"))
    W = float(cfg["geometry"]["width_m"])
    m = cfg["material"]
    mat = Material(m["name"], m["youngs_modulus_pa"], m["poisson_ratio"],
                   m["density_kg_m3"], m["failure_stress_pa"])
    d = np.array(cfg["loading"]["direction"], dtype=float)
    step = float(cfg["loading"]["load_step_n"])

    print('Three lattices, and a viewer who said the test was not 1:1')
    print()
    ok = True
    if not a.no_check:
        ok &= check_sources(ref)
        print()

    def run(structures):
        res, _rank = run_all(structures, mat, cfg["failure"], d, step)
        return {r.structure.name: float(r.collapse_load) for r in res}

    shipped_line = build_all_structures(cfg)
    for s in shipped_line:
        s.load_nodes, s.load_weights = F.load_line(s, W)

    cells = dict(
        A=run(build_all_structures(cfg)),
        B=run(shipped_line),
        C=run(F.build_fair_structures(cfg, load_rule="point")),
        D=run(F.build_fair_structures(cfg, load_rule="line")))

    print("   what the shipped specimen actually was")
    for s in build_all_structures(cfg):
        n = s.nodes
        xs = np.array([n[i, 0] for i in s.load_nodes], float)
        w = np.array(s.load_weights, float)
        print("      %-9s span %.4f   roller above pin %.4f m   "
              "load at %d node(s), resultant %.6f"
              % (LABEL[s.name], n[s.roller_node, 0] - n[s.pin_node, 0],
                 abs(n[s.roller_node, 1] - n[s.pin_node, 1]),
                 len(s.load_nodes), float((w * xs).sum())))
    print()

    print("   the corrected specimen, every invariant measured")
    rows = F.fairness_report(F.build_fair_structures(cfg, "point"), W)
    print("      %-9s %8s %11s %8s %11s %11s %8s"
          % ("", "span", "support dy", "depth", "volume", "resultant", "top %"))
    for r in rows:
        print("      %-9s %8.4f %11.1e %8.4f %11.4e %11.6f %7.1f%%"
              % (r["name"], r["span"], r["support_dy"], r["depth"],
                 r["volume"], r["resultant"],
                 100.0 * r["top_extent"] / r["span"]))
    ok &= gate("same span", max(r["span"] for r in rows)
               - min(r["span"] for r in rows) < 1e-12)
    ok &= gate("both supports level, in all three",
               max(r["support_dy"] for r in rows) < 1e-12)
    ok &= gate("same material volume",
               (max(r["volume"] for r in rows) - min(r["volume"] for r in rows))
               / rows[0]["volume"] < 1e-9)
    ok &= gate("load resultant exactly at midspan",
               max(abs(r["resultant"] - 0.5 * W) for r in rows) < 1e-12)
    print()

    print("   the 2x2")
    print("      %-2s %-11s %-6s %10s %10s %10s   %s"
          % ("", "geometry", "load", "TRIANGLE", "SQUARE", "HEXAGON", "ranking"))
    for tag, geom, rule in (("A", "as shipped", "point"),
                            ("B", "as shipped", "line"),
                            ("C", "corrected", "point"),
                            ("D", "corrected", "line")):
        L = cells[tag]
        print("      %-2s %-11s %-6s %10.1f %10.1f %10.1f   %s"
              % (tag, geom, rule, L["triangle"], L["square"], L["hexagon"],
                 ranking(L)))
    print()

    if not a.no_check:
        worst, where = 0.0, ""
        for tag, want in ref["cells"].items():
            for n in NAMES:
                rel = abs(cells[tag][n] - want[n]) / want[n]
                if rel > worst:
                    worst, where = rel, "%s/%s" % (tag, n)
        ok &= gate("every load matches the frozen reference",
                   worst < TOL, "worst %.2e at %s" % (worst, where))

    cost = 100.0 * (cells["C"]["hexagon"] - cells["A"]["hexagon"]) / cells["A"]["hexagon"]
    print()
    print("   what moved")
    print("      correcting the geometry costs the hexagon %+.1f%%" % cost)
    print("      and second place does not change:  %s" % ranking(cells["C"]))
    for n in NAMES:
        print("      spreading the load moves %-9s %+6.1f%%"
              % (LABEL[n], 100.0 * (cells["D"][n] - cells["C"][n]) / cells["C"][n]))
    print("      and second place DOES change:      %s" % ranking(cells["D"]))
    print()
    print("   NOT claimable: no load rule is identical for all three -- the "
          "honeycomb's top")
    print("   chord reaches %.0f%% of the span, so both rules are reported."
          % (100.0 * [r for r in rows if r["name"] == "hexagon"][0]["top_extent"]
             / W))
    print("   The corrected honeycomb also overhangs each support by 7.1% of "
          "the span,")
    print("   which consumes part of the shared material volume.")

    odir = os.path.join(HERE, "results")
    os.makedirs(odir, exist_ok=True)
    json.dump(dict(cells=cells,
                   rankings={t: ranking(cells[t]) for t in cells},
                   hexagon_cost_pct=cost,
                   line_gain_pct={n: 100.0 * (cells["D"][n] - cells["C"][n])
                                  / cells["C"][n] for n in NAMES},
                   fairness=rows, verified=bool(ok),
                   runtime_s=time.time() - t0),
              open(os.path.join(odir, "results.json"), "w", encoding="utf-8"),
              indent=1)
    print()
    print("   wrote results/results.json   (%.1f s)" % (time.time() - t0))
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
