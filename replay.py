"""Regenerate the 192 points of Figure 10 (page 12) with NumPy and compare them with the plot.

The published values are the positions of the 192 markers in the article PDF (page points, read
out by extract_markers.py), and the same positions converted to axis values with the plot's own
tick marks. The generator output is converted to page points the same way and compared.
PDF coordinates are stored with a resolution of 0.001 pt, so a coordinate counts as reproduced
when it is within TOL_PT = 0.002 pt of the generated one (the axis calibration from the tick
marks adds up to about 0.001 pt more).
Writes compare.csv. Exits non-zero unless every coordinate of every marker is reproduced.
"""
import csv
import sys

import numpy as np

NAME = "Frontiers-in-Genetics-2025-PMC12006133-10.3389--fgene.2025.1560841-hyperedge-weights-scatter"
XCOL = "Correlation-Based Hyperedge Weight"
YCOL = "Mutual Information-Based Hyperedge Weight"
TOL_PT = 0.002

# --- the generating program -------------------------------------------------------------------
np.random.seed(42)
n = 192
x = np.random.uniform(-0.06, 0.2, n)                # correlation-based hyperedge weight
y = 0.5 + 0.8 * x + 0.07 * np.random.randn(n)       # mutual-information-based hyperedge weight
# ----------------------------------------------------------------------------------------------

with open(NAME + ".csv", newline="") as f:
    rows = list(csv.DictReader(f))
with open("axis_ticks.csv", newline="") as f:
    ticks = [r for r in csv.DictReader(f) if r["axis"] in ("x", "y")]
assert len(rows) == n

# page position = a * axis value + b, a straight line through the tick marks of each axis
ax = np.polyfit([float(t["value"]) for t in ticks if t["axis"] == "x"],
                [float(t["page_pt"]) for t in ticks if t["axis"] == "x"], 1)
ay = np.polyfit([float(t["value"]) for t in ticks if t["axis"] == "y"],
                [float(t["page_pt"]) for t in ticks if t["axis"] == "y"], 1)
x_pt = ax[0] * x + ax[1]
y_pt = ay[0] * y + ay[1]

header = ["marker"]
for c in (XCOL, YCOL):
    header += [f"{c}_published", f"{c}_generated", f"{c}_diff"]
for c in ("page_x_pt", "page_y_pt"):
    header += [f"{c}_published", f"{c}_generated", f"{c}_diff"]


def fmt(d):
    return "0" if d == 0 else f"{d:.2e}"


ok_x = ok_y = ok_both = 0
worst = 0.0
with open("compare.csv", "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(header)
    for i, r in enumerate(rows):
        pub = [float(r[XCOL]), float(r[YCOL]), float(r["page_x_pt"]), float(r["page_y_pt"])]
        gen = [x[i], y[i], x_pt[i], y_pt[i]]
        out = [r["marker"]]
        for p, g in zip(pub, gen):
            out += [repr(p), repr(float(g)), fmt(p - float(g))]
        w.writerow(out)
        dx, dy = abs(pub[2] - x_pt[i]), abs(pub[3] - y_pt[i])
        ok_x += dx <= TOL_PT
        ok_y += dy <= TOL_PT
        ok_both += (dx <= TOL_PT) and (dy <= TOL_PT)
        worst = max(worst, dx, dy)

print(f"{ok_x} of {n} x coordinates and {ok_y} of {n} y coordinates within {TOL_PT} pt of the generated values")
print(f"largest difference {worst:.2e} pt")
total = ok_x + ok_y
print(f"{total} of {2 * n} coordinates reproduced ({ok_both} of {n} markers in both coordinates)")
sys.exit(0 if total == 2 * n else 1)
