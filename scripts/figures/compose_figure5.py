#!/usr/bin/env python3
# ==============================================================================
# Project:      T2D Islet Regulatory Genomics: donor-level beta-cell transcriptomics in type 2 diabetes
# Script:       scripts/figures/compose_figure5.py
# Description:  Compose Figure 5 as a 2x2 composite (A,B top; C,D bottom) with uniform panel labels.
#
# Author:       Md Tariqul Islam
# Affiliation:  Northeastern University, Toronto, ON, Canada
# ORCID:        https://orcid.org/0009-0009-6545-8040
# Repository:   https://github.com/mtariqi/t2d-islet-regulatory-genomics
# License:      See LICENSE in the repository root
# Citation:     See CITATION.cff in the repository root
# Version:      Tracked in git; cite the tagged release used for analysis
# ==============================================================================
#
# Run from the repository root, after make_figs.py and make_manuscript_figures.R:
#   python3 scripts/figures/compose_figure5.py
#
# Inputs (figures/manuscript/):
#   Figure5A_proteasome_module_summary.png      two panels side by side -> cells A and B
#   Figure5B_proteasome_per_gene_heatmap.png    29-gene heatmap          -> cell C
#   Figure5C_proteasome_module_score_by_donor.png donor module score     -> cell D
#
# Output:
#   figures/manuscript/Figure5_composite.png  (300 dpi, ~180 mm wide)
#
# Layout: top row 40% of height (A, B), bottom row 60% (C, D), so the 29 gene
# symbols in C stay legible at journal column width. Existing panel letters are
# cropped from the sources and redrawn identically in every cell.

import sys
from pathlib import Path
from PIL import Image, ImageDraw, ImageFont
import numpy as np

FIG = Path("figures/manuscript")
OUT = FIG / "Figure5_composite.png"
DPI = 300
WIDTH_MM = 180
WIDTH_PX = int(round(WIDTH_MM / 25.4 * DPI))   # 2126 px
TOP_FRAC = 0.40                                 # top row share of plot height
LABEL_PX = 74                                   # label band height per cell
GAP = 28                                        # gap between cells
FONT = "/usr/share/fonts/truetype/liberation/LiberationSans-Bold.ttf"


def load(name):
    p = FIG / name
    if not p.exists():
        sys.exit(f"Missing input: {p}")
    im = Image.open(p)
    if im.mode in ("RGBA", "LA", "P"):
        im = im.convert("RGBA")
        im = Image.alpha_composite(Image.new("RGBA", im.size, (255, 255, 255, 255)), im)
    return im.convert("RGB")


def content_box(im, tol=740):
    """Bounding box of non-white content."""
    a = np.array(im)
    mask = a.sum(axis=2) < tol
    if not mask.any():
        return (0, 0, im.width, im.height)
    cols = np.where(mask.any(axis=0))[0]
    rows = np.where(mask.any(axis=1))[0]
    return (int(cols.min()), int(rows.min()), int(cols.max()) + 1, int(rows.max()) + 1)


def strip_label(im, band_w=0.14, band_h=0.20):
    """Remove an existing panel letter in the top-left corner.

    The letter is the first contiguous block of rows containing content in the
    corner; detection stops at the first empty row so that nearby axis or gene
    labels further down are never touched.
    """
    a = np.array(im)
    mask = a.sum(axis=2) < 740
    h, w = mask.shape
    cw, ch = int(w * band_w), int(h * band_h)
    corner = mask[:ch, :cw]
    if not corner.any():
        return im
    rows_with = corner.any(axis=1)
    first = int(np.argmax(rows_with))
    cut = first
    while cut < ch and rows_with[cut]:
        cut += 1
    if cut >= ch:          # block runs past the corner: not an isolated letter
        return im
    cleaned = im.copy()
    ImageDraw.Draw(cleaned).rectangle([0, 0, cw, cut + 1], fill="white")
    return cleaned.crop(content_box(cleaned))


def split_two(im):
    """Split a two-panel image at its widest internal white column band."""
    a = np.array(im)
    mask = a.sum(axis=2) < 740
    colsum = mask.sum(axis=0)
    lo, hi = int(im.width * 0.30), int(im.width * 0.70)
    empty = np.where(colsum[lo:hi] == 0)[0] + lo
    if empty.size == 0:
        sys.exit("Could not find a gap between the two panels of Figure 5A")
    # widest contiguous run of empty columns
    runs, start = [], empty[0]
    for a_, b_ in zip(empty, empty[1:]):
        if b_ != a_ + 1:
            runs.append((start, a_)); start = b_
    runs.append((start, empty[-1]))
    s, e = max(runs, key=lambda r: r[1] - r[0])
    cut = (s + e) // 2
    left, right = im.crop((0, 0, cut, im.height)), im.crop((cut, 0, im.width, im.height))
    return left.crop(content_box(left)), right.crop(content_box(right))


def fit(im, box_w, box_h):
    """Scale to fit a cell, keeping aspect ratio."""
    sc = min(box_w / im.width, box_h / im.height)
    return im.resize((max(1, int(im.width * sc)), max(1, int(im.height * sc))), Image.LANCZOS)


def main():
    a_b = load("Figure5A_proteasome_module_summary.png")
    panel_a, panel_b = split_two(a_b)
    panel_a, panel_b = strip_label(panel_a), strip_label(panel_b)
    panel_c = strip_label(load("Figure5B_proteasome_per_gene_heatmap.png"))
    panel_d = strip_label(load("Figure5C_proteasome_module_score_by_donor.png"))

    cell_w = (WIDTH_PX - GAP) // 2
    # choose total height so the bottom row holds the tall heatmap at full width
    bottom_h = int(round(panel_c.height * (cell_w / panel_c.width)))
    bottom_h = min(bottom_h, int(cell_w * 1.5))
    top_h = int(round(bottom_h * TOP_FRAC / (1 - TOP_FRAC)))
    total_h = top_h + bottom_h + 2 * LABEL_PX + GAP

    canvas = Image.new("RGB", (WIDTH_PX, total_h), "white")
    draw = ImageDraw.Draw(canvas)
    font = ImageFont.truetype(FONT, 64)

    cells = [("A", panel_a, 0, 0, top_h), ("B", panel_b, cell_w + GAP, 0, top_h),
             ("C", panel_c, 0, top_h + LABEL_PX + GAP, bottom_h),
             ("D", panel_d, cell_w + GAP, top_h + LABEL_PX + GAP, bottom_h)]
    for letter, im, x, y, box_h in cells:
        draw.text((x + 6, y + 2), letter, fill="black", font=font)
        im2 = fit(im, cell_w, box_h)
        canvas.paste(im2, (x + (cell_w - im2.width) // 2, y + LABEL_PX))

    OUT.parent.mkdir(parents=True, exist_ok=True)
    canvas.save(OUT, dpi=(DPI, DPI))
    canvas.save(OUT.with_suffix(".tiff"), dpi=(DPI, DPI), compression="tiff_lzw")
    print(f"Wrote {OUT} and .tiff  ({canvas.width} x {canvas.height} px, {WIDTH_MM} mm at {DPI} dpi)")


if __name__ == "__main__":
    main()
