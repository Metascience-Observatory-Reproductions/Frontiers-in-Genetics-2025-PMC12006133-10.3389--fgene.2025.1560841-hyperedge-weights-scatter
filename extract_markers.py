"""Read the Figure 10 scatter plot out of the article PDF (page 12): the page position of every
marker (in drawing order) and of the axis tick marks. Needs PyMuPDF and the PDF in sources/
(sources/PMC12006133.pdf, the open-access PDF from the PMC Open Access bucket). Not needed to run
replay.py: its output is committed (see FILE_NAMES below).

    pip install pymupdf
    python extract_markers.py
"""
import csv
import sys

import fitz  # PyMuPDF
import numpy as np

PDF = sys.argv[1] if len(sys.argv) > 1 else "sources/PMC12006133.pdf"
PAGE = 11                       # page 12, zero-based
MARKERS_CSV = "Frontiers-in-Genetics-2025-PMC12006133-10.3389--fgene.2025.1560841-hyperedge-weights-scatter.csv"
TICKS_CSV = "axis_ticks.csv"
X_TICKS = [-0.05, 0.0, 0.05, 0.10, 0.15, 0.20]
Y_TICKS = [0.4, 0.5, 0.6, 0.7, 0.8]

page = fitz.open(PDF)[PAGE]
markers, xt, yt = [], [], []
for d in page.get_cdrawings(extended=True):
    if d.get("type") not in ("f", "fs"):
        continue
    x0, y0, x1, y1 = d["rect"]
    if 4.0 < x1 - x0 < 4.3 and 4.0 < y1 - y0 < 4.3 and len(d["items"]) == 8 and 150 < x0 < 470 and 340 < y0 < 590:
        markers.append(((x0 + x1) / 2, (y0 + y1) / 2, d["type"]))
    # tick marks: short black strokes on the axis frame (below / left of the plot area)
    elif d.get("type") == "fs" and x1 - x0 < 1e-6 and 2.0 < y1 - y0 < 3.0 and 570 < y0 < 580:
        xt.append(x0)
    elif d.get("type") == "fs" and y1 - y0 < 1e-6 and 2.0 < x1 - x0 < 3.0 and 150 < x0 < 155:
        yt.append(y0)
xt.sort()
yt.sort(reverse=True)           # page y grows downwards: the lowest value has the largest page y
assert len(markers) == 192 and len(xt) == 6 and len(yt) == 5, (len(markers), len(xt), len(yt))

# the plot frame (axes area), from the grid lines: they run from the left to the right edge of the axes
frame = {}
for d in page.get_cdrawings():
    x0, y0, x1, y1 = d["rect"]
    if d.get("type") == "s" and 340 < y0 < 580 and y1 - y0 > 200 and x1 - x0 < 1e-6:     # vertical grid line
        frame["y_top_pt"], frame["y_bottom_pt"] = y0, y1
    if d.get("type") == "s" and x1 - x0 > 200 and y1 - y0 < 1e-6:                         # horizontal grid line
        frame["x_left_pt"], frame["x_right_pt"] = x0, x1

with open(TICKS_CSV, "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["axis", "value", "page_pt"])
    for v, p in zip(X_TICKS, xt):
        w.writerow(["x", v, round(p, 4)])
    for v, p in zip(Y_TICKS, yt):
        w.writerow(["y", v, round(p, 4)])
    for k, v in frame.items():
        w.writerow(["frame", k, round(v, 4)])

# axis values of each marker: a straight line through the tick marks (page position = a * value + b)
ax = np.polyfit(X_TICKS, xt, 1)
ay = np.polyfit(Y_TICKS, yt, 1)
with open(MARKERS_CSV, "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["marker", "Correlation-Based Hyperedge Weight", "Mutual Information-Based Hyperedge Weight",
                "page_x_pt", "page_y_pt", "drawn_as"])
    for i, (x, y, t) in enumerate(markers):
        w.writerow([i, round((x - ax[1]) / ax[0], 7), round((y - ay[1]) / ay[0], 7), round(x, 4), round(y, 4),
                    "fill+edge" if t == "fs" else "fill"])
print(len(markers), "markers;", len(xt), "x ticks;", len(yt), "y ticks;", frame)
