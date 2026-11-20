"""Checks on the Figure 10 reproduction that need no replay of the generator beyond the recipe itself.
NumPy only. Run after replay.py (it reads the same files)."""
import csv

import numpy as np

NAME = "Frontiers-in-Genetics-2025-PMC12006133-10.3389--fgene.2025.1560841-hyperedge-weights-scatter"
XCOL = "Correlation-Based Hyperedge Weight"
YCOL = "Mutual Information-Based Hyperedge Weight"

with open(NAME + ".csv", newline="") as f:
    rows = list(csv.DictReader(f))
with open("axis_ticks.csv", newline="") as f:
    ticks = list(csv.DictReader(f))
n = len(rows)
px = np.array([float(r["page_x_pt"]) for r in rows])
py = np.array([float(r["page_y_pt"]) for r in rows])
pub_x = np.array([float(r[XCOL]) for r in rows])
pub_y = np.array([float(r[YCOL]) for r in rows])
frame = {t["value"]: float(t["page_pt"]) for t in ticks if t["axis"] == "frame"}
ax = np.polyfit([float(t["value"]) for t in ticks if t["axis"] == "x"],
                [float(t["page_pt"]) for t in ticks if t["axis"] == "x"], 1)
ay = np.polyfit([float(t["value"]) for t in ticks if t["axis"] == "y"],
                [float(t["page_pt"]) for t in ticks if t["axis"] == "y"], 1)

# the recipe (same as replay.py)
np.random.seed(42)
x = np.random.uniform(-0.06, 0.2, n)
z = np.random.randn(n)
y = 0.5 + 0.8 * x + 0.07 * z


def ranks(a):
    r = np.empty(len(a))
    r[np.argsort(a, kind="stable")] = np.arange(len(a))
    return r


def spearman(a, b):
    return float(np.corrcoef(ranks(a), ranks(b))[0, 1])


print("1. Number of points")
print(f"   markers read from the PDF page: {n}; the paper's Table 1 gives 192 samples for the 5xFAD dataset,")
print("   one hyperedge per sample, and the text says the figure shows 192 hyperedges")
fill_edge = sum(r["drawn_as"] == "fill+edge" for r in rows)
print(f"   {n - fill_edge} markers are drawn as a fill and a separate edge path, {fill_edge} as one fill+edge path")

print("2. Marker order")
xg, yg = ax[0] * x + ax[1], ay[0] * y + ay[1]
d = np.hypot(px[:, None] - xg[None, :], py[:, None] - yg[None, :])
print(f"   the nearest generated point to marker i is draw i for {int((d.argmin(1) == np.arange(n)).sum())} of {n} markers;")
print(f"   no other draw is closer than {np.sort(d, axis=1)[:, 1].min():.2f} pt to any marker, "
      f"the matching draw is at most {d.diagonal().max():.4f} pt")

print("3. Constants recovered from the plotted values (least squares on the draws, no rounding)")
A = np.c_[np.ones(n), x, z]
coef, *_ = np.linalg.lstsq(A, pub_y, rcond=None)
print(f"   y = {coef[0]:.4f} + {coef[1]:.4f} * x + {coef[2]:.4f} * z   (recipe: 0.5, 0.8, 0.07)")
np.random.seed(42)
x_again = np.random.uniform(-0.06, 0.2, n)
y_normal = 0.5 + 0.8 * x_again + np.random.normal(0, 0.07, n)
print(f"   np.random.normal(0, 0.07, n) instead of 0.07 * randn(n): largest difference {np.abs(y_normal - y).max():.1e}")
cx = np.polyfit(np.random.RandomState(42).random_sample(n), pub_x, 1)
print(f"   x = {cx[1]:.5f} + {cx[0]:.5f} * u   (recipe: -0.06 + 0.26 * u)")

print("4. Spearman correlation stated in the plot title and text: 0.69, p = 0.000")
r_all = spearman(pub_x, pub_y)
t = r_all * np.sqrt((n - 2) / (1 - r_all ** 2))
print(f"   Spearman of the {n} plotted points: {r_all:.4f}; of the generated points: {spearman(x, y):.4f}")
print(f"   t = {t:.2f} on {n - 2} degrees of freedom, far beyond the 3.4 that gives p = 0.001, so p prints as 0.000")
sub = np.array([r["drawn_as"] == "fill" for r in rows])
print(f"   Spearman of only the {int(sub.sum())} markers drawn as plain fills: {spearman(pub_x[sub], pub_y[sub]):.4f}")

print("5. Size of the match")
res = np.concatenate([px - xg, py - yg])
print(f"   coordinate differences: mean |d| {np.abs(res).mean():.1e} pt, max {np.abs(res).max():.1e} pt (PDF resolution 0.001 pt)")
width = ax[0] * 0.2 + ax[1] - (ax[0] * -0.06 + ax[1])
p = 2 * 0.002 / width
print(f"   a random x position lies within 0.002 pt of a given point with probability about {p:.1e} "
      f"(x range {width:.1f} pt); for {n} x values: 10^{n * np.log10(p):.0f}, before counting the y values")
print("   (a naive estimate that treats the values as independent; the screen searched 26,489 streams from 1,104 seeds)")

print("6. Axis limits of the plot frame")
lo, hi = (frame["x_left_pt"] - ax[1]) / ax[0], (frame["x_right_pt"] - ax[1]) / ax[0]
print(f"   x axis: left edge at {lo:.4f}, right edge at {hi:.4f}")
m = 0.05 * (pub_x.max() - pub_x.min())
print(f"   matplotlib-style automatic limits of the plotted x values: {pub_x.min() - m:.4f} to {pub_x.max() + m:.4f}")
ylo, yhi = (frame["y_bottom_pt"] - ay[1]) / ay[0], (frame["y_top_pt"] - ay[1]) / ay[0]
m = 0.05 * (pub_y.max() - pub_y.min())
print(f"   y axis: bottom edge at {ylo:.4f}, top edge at {yhi:.4f}; automatic limits of the plotted y values: "
      f"{pub_y.min() - m:.4f} to {pub_y.max() + m:.4f}")
