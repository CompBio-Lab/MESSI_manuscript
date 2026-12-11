"""Render every figure PDF in results/figures/{main,supp} to a PNG with the same name.

PNGs are 4200 px wide (600 dpi for the 7-inch figures), rendered with PyMuPDF (RGB, no alpha),
as for the submitted files. Needs PyMuPDF (pip install pymupdf).
Usage: python scripts/pdf_to_png.py [--width 4200]
"""
import argparse
from pathlib import Path

import fitz

ROOT = Path(__file__).resolve().parents[1]

ap = argparse.ArgumentParser()
ap.add_argument("--width", type=int, default=4200, help="PNG width in pixels")
width = ap.parse_args().width
for pdf in sorted((ROOT / "results/figures").glob("*/*.pdf")):
    doc = fitz.open(pdf)
    if len(doc) != 1:
        raise SystemExit(f"{pdf} has {len(doc)} pages; expected 1")
    zoom = width / doc[0].rect.width
    doc[0].get_pixmap(matrix=fitz.Matrix(zoom, zoom), alpha=False).save(str(pdf.with_suffix(".png")))
    print(f"{pdf.relative_to(ROOT)} -> {pdf.with_suffix('.png').name}")
