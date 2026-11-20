"""Overlay the generated values on Figure 10 (page 12) of the article PDF.

Left: the figure as published. Right: the same figure with
  - every marker that replay.py reproduces (both coordinates within 0.002 pt) circled in red,
  - the generated value (NumPy, np.random.seed(42): x uniform, y = 0.5 + 0.8 x + 0.07 z) drawn as a
    black cross at its page position (compare.csv, page_x_pt_generated / page_y_pt_generated),
  - markers that are not reproduced circled in grey (there are none),
  - the stream positions and constants of the two coordinates as a label.
Writes overlays/figure_10_overlay.png and overlays/figure_10_zoom_dense.png.
Needs PyMuPDF, NumPy and matplotlib. Run replay.py first: it writes compare.csv.
"""
import csv
from pathlib import Path

import fitz
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402

HERE = Path(__file__).resolve().parent
PDF = HERE / "sources" / "PMC12006133.pdf"
POINTS = HERE / "Frontiers-in-Genetics-2025-PMC12006133-10.3389--fgene.2025.1560841-hyperedge-weights-scatter.csv"
COMPARE = HERE / "compare.csv"
OUT = HERE / "overlays"
PAGE = 11            # page 12, zero-based
FIGURE = "10"
ZOOM = 6             # render scale (pixels per pt)
TOL_PT = 0.002       # replay.py's tolerance
YCOL = "Mutual Information-Based Hyperedge Weight"
RED = "#d62728"
LABEL = ("x: draws 0-191 (words 0-383)\n-0.06 + 0.26 u\n"
         "y: draws 192-383 (normals)\n0.5 + 0.8 x + 0.07 z")


def render(page, clip):
    pix = page.get_pixmap(matrix=fitz.Matrix(ZOOM, ZOOM), clip=clip)
    return np.frombuffer(pix.samples, np.uint8).reshape(pix.h, pix.w, pix.n)[..., :3]


def main():
    OUT.mkdir(exist_ok=True)
    cmp_ = {r["marker"]: r for r in csv.DictReader(open(COMPARE))}
    pts = []
    for r in csv.DictReader(open(POINTS)):
        c = cmp_[r["marker"]]
        dx = abs(float(c["page_x_pt_diff"]))
        dy = abs(float(c["page_y_pt_diff"]))
        pts.append({"x": float(r["page_x_pt"]), "y": float(r["page_y_pt"]),
                    "xg": float(c["page_x_pt_generated"]), "yg": float(c["page_y_pt_generated"]),
                    "ok": dx <= TOL_PT and dy <= TOL_PT, "d": max(dx, dy),
                    "dv": max(abs(float(c[YCOL + "_diff"])), 0.0)})
    sim = [p for p in pts if p["ok"]]
    other = [p for p in pts if not p["ok"]]
    col = lambda rows, k: [p[k] for p in rows]
    worst_pt = max(p["d"] for p in sim)

    doc = fitz.open(PDF)
    page = doc[PAGE]
    clip = fitz.Rect(118, 328, 482, 606)    # whole plot: title, axes, tick labels, axis labels
    img = render(page, clip)
    ext = [clip.x0, clip.x1, clip.y1, clip.y0]

    w_in = 7.0
    h_in = w_in * clip.height / clip.width + 1.0
    fig, axes = plt.subplots(1, 2, figsize=(2 * w_in, h_in), dpi=110)
    for ax in axes:
        ax.imshow(img, extent=ext, interpolation="lanczos")
        ax.set_xlim(clip.x0, clip.x1)
        ax.set_ylim(clip.y1, clip.y0)
        ax.axis("off")
    axes[0].set_title(f"Figure {FIGURE} as published", fontsize=11)
    axes[1].set_title(f"Figure {FIGURE}: {len(sim)} of {len(pts)} dots reproduced by "
                      "NumPy np.random.seed(42); uniform(), randn()", fontsize=10)
    ax = axes[1]
    if other:
        ax.scatter(col(other, "x"), col(other, "y"), s=40, facecolors="none", edgecolors="0.55", linewidths=0.8)
    ax.scatter(col(sim, "x"), col(sim, "y"), s=62, facecolors="none", edgecolors=RED, linewidths=0.9)
    ax.scatter(col(sim, "xg"), col(sim, "yg"), s=16, marker="+", color="black", linewidths=0.7)
    ax.text(clip.x0 + 112, clip.y0 + 58, LABEL, ha="left", va="top", fontsize=7, color=RED,
            bbox=dict(boxstyle="round,pad=0.25", fc="white", ec=RED, lw=0.5, alpha=0.95))
    handles = [
        Line2D([], [], ls="", marker="o", mfc="none", mec=RED, label="published dot, reproduced"),
        Line2D([], [], ls="", marker="+", color="black", label="generated value"),
        Line2D([], [], ls="", marker="o", mfc="none", mec="0.55", label="published dot, not reproduced"),
    ]
    fig.legend(handles=handles, loc="lower center", ncol=3, fontsize=9, frameon=False)
    fig.text(0.5, 0.045, f"max |published - generated| in this figure: {worst_pt:.4f} pt "
             f"(page position, both axes; {max(p['dv'] for p in sim):.1e} in y units)",
             ha="center", fontsize=8, color="0.3")
    fig.subplots_adjust(left=0.01, right=0.99, top=0.93, bottom=0.1, wspace=0.03)
    fig.savefig(OUT / f"figure_{FIGURE}_overlay.png")
    plt.close(fig)

    # close-up of a dense region, to show the crosses sit on the dots
    zc = fitz.Rect(330, 420, 400, 480)
    zimg = render(page, zc)
    inside = [p for p in sim if zc.x0 < p["x"] < zc.x1 and zc.y0 < p["y"] < zc.y1]
    fz, axz = plt.subplots(figsize=(6, 6 * zc.height / zc.width + 0.6), dpi=130)
    axz.imshow(zimg, extent=[zc.x0, zc.x1, zc.y1, zc.y0], interpolation="lanczos")
    axz.scatter(col(inside, "x"), col(inside, "y"), s=520, facecolors="none", edgecolors=RED, linewidths=1.2)
    axz.scatter(col(inside, "xg"), col(inside, "yg"), s=110, marker="+", color="black", linewidths=0.9)
    axz.set_xlim(zc.x0, zc.x1)
    axz.set_ylim(zc.y1, zc.y0)
    axz.axis("off")
    axz.set_title(f"Figure {FIGURE}, close-up ({len(inside)} dots)\n"
                  "red ring = published dot, black + = generated value", fontsize=8)
    fz.tight_layout()
    fz.savefig(OUT / f"figure_{FIGURE}_zoom_dense.png")
    plt.close(fz)
    print("wrote", sorted(p.name for p in OUT.glob("*.png")))


if __name__ == "__main__":
    main()
