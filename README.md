# Not One To One

A viewer told me the loading on my hexagonal lattice was not 1:1 with the other
two. He was right — and he had spotted the **smallest of three** unequal things.

```bash
python -m pip install -r requirements.txt
python reproduce.py
```

Runs in about a second and prints every number in the video.

---

## The test that was disputed

Three 2D pin-jointed lattices — triangular, square, hexagonal — over a 1.0 m ×
0.6 m domain, each holding **600 cm³** of steel in members of one uniform area,
loaded downward until each collapsed. The published ranking was **triangle >
hexagon > square**.

## What was actually unequal

Boundary conditions came from one generic rule applied to all three: pin =
nearest node to `(0, 0)`, roller = nearest node to `(W, 0)`, load = the top node
nearest midspan, or the two straddling it weighted so the **resultant** is
exactly midspan. Nothing in that rule points at the hexagon. On a honeycomb it
produced a different specimen anyway:

| | supported span | roller above pin | load applied at |
|---|---|---|---|
| triangle | 1.000 | 0 | 1 node, x = 0.500 |
| square | 1.000 | 0 | 1 node, x = 0.500 |
| **hexagon** | **0.846 — 15.4 % short** | **0.12 m — a fifth of the depth** | **2 nodes**, 0.462 and 0.769 |

The resultant *was* at midspan in all three; the shipped code already weights
the split. What differs is that the hexagon's load is spread over 0.308 of the
span, which is a gentler bending diagram than a point.

Underneath all of it is one thing: an **even column count** does not tile a
rectangle symmetrically. The shipped honeycomb's bottom chord runs 0.077, 0.231,
0.538, 0.692 — centre **0.385**, not 0.5 — and "nearest node to the corner" then
reached for a node off the bottom chord.

## The corrected specimen

Held identical across all three, and checked by `reproduce.py`:

* supported span **1.0000 m**, supports at `(0, 0)` and `(W, 0)`
* both supports **at the same height**, on the bottom chord
* depth **0.6000 m**, material volume **600 cm³**
* load resultant **exactly at midspan**

The honeycomb is rescaled by its **bottom chord** rather than its bounding box,
because no honeycomb has a bottom vertex at its own horizontal extreme, and it
is regenerated with **5 columns** — the nearest odd number — so it is symmetric.

The correction is checked to move the hexagon and **nothing else**: the triangle
and the square come out bit-identical before and after.

## The answer, in a 2×2

| | geometry | load | TRIANGLE | SQUARE | HEXAGON | ranking |
|---|---|---|---|---|---|---|
| **A** | as shipped | point | 12,049.5 | 1,298.0 | **1,926.3** | triangle > **hexagon** > square |
| **B** | as shipped | line | 20,030.9 | 1,991.7 | 1,932.6 | triangle > square = hexagon |
| **C** | corrected | point | 12,049.5 | 1,298.0 | **1,554.5** | triangle > **hexagon** > square |
| **D** | corrected | line | 20,030.9 | **1,991.7** | 1,635.4 | triangle > **square** > hexagon |

**Correcting the geometry costs the hexagon 19.3 % and moves nobody.** It is
still second.

**Changing how the load is applied moves second place.** Spread the same total
along the top chord and the square gains **+53.4 %** while the hexagon gains
**+5.2 %**, and the square passes it.

The triangle wins all four.

## What cannot be made 1:1, and is reported rather than hidden

* **No load rule is identical for all three topologies.** A honeycomb has no
  node at midspan and none near its supports — its top chord reaches only
  **57 % of the span** — so a "spread" load on it is still bunched in the
  middle. Part of that +5.2 % is this residual rather than the shape's own
  behaviour. Both rules are reported; neither is called the fair one.
* The corrected honeycomb **overhangs each support by 7.1 % of the span**, and
  that overhang consumes part of the shared material volume without spanning
  anything.
* 5 columns instead of 4 changes cell size as well as symmetry.
* One depth, one material, one load direction, pin-jointed members with Euler
  buckling as the original study defined them.

## How this package is checked

`lattice/` holds the study's own modules, **byte for byte** — not a rewrite. A
re-implementation that agrees on most cases is not validated, and byte identity
is a guarantee a rewrite cannot offer.

`reference/reference_canonical.json` was frozen from those modules **before they
were copied here**, and carries a SHA-256 of each one. So `reproduce.py` first
checks that what you are running is what produced the reference, and only then
that it still produces the same numbers on your machine. If you edit anything in
`lattice/`, the gate fails and says which file.

```
python reproduce.py --no-check    # run without the gate
```

## Layout

```
reproduce.py                        the driver, and the whole argument
lattice/                            the study's modules, byte-identical
config.json                         every parameter, loaded at run time
reference/reference_canonical.json  frozen first, with hashes
results/results.json                written by reproduce.py
```

## Licence

MIT.
