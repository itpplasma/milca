"""Page rendering and source identification.

Regions are given in PDF points with the origin at the top-left corner of the
page, ``(x0, top, x1, bottom)``, as in pdfplumber. Pixel coordinates ``(u, v)``
are array indices of the rendered crop: pixel ``(0, 0)`` is the top-left pixel
and its centre is at ``u = v = 0``.
"""

from __future__ import annotations

import hashlib
import math
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np
from PIL import Image


def sha256(path: str | Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


@dataclass
class Raster:
    """An RGB raster with the record of where it came from."""

    rgb: np.ndarray
    source: dict = field(default_factory=dict)

    @property
    def shape(self) -> tuple[int, int]:
        return self.rgb.shape[0], self.rgb.shape[1]

    def pixel_to_point(self, u: float, v: float) -> tuple[float, float]:
        """Pixel indices of the crop to PDF points (top-left origin)."""
        s = self.source.get("scale")
        if s is None:
            raise ValueError("raster does not come from a PDF page")
        u0, v0 = self.source["pixel_origin"]
        return (u + u0 + 0.5) / s, (v + v0 + 0.5) / s

    def save(self, path: str | Path) -> None:
        Image.fromarray(self.rgb).save(path)


def render_region(pdf: str | Path, page: int, region=None, dpi: float = 300.0) -> Raster:
    """Render ``page`` (1-based) of ``pdf`` at ``dpi`` and crop ``region``.

    The crop is taken at whole-pixel bounds that contain the region, and the
    pixel origin of the crop on the full page is recorded, so pixel and point
    coordinates map exactly.
    """
    import pypdfium2 as pdfium

    doc = pdfium.PdfDocument(str(pdf))
    try:
        pg = doc[page - 1]
        width, height = pg.get_size()
        scale = dpi / 72.0
        img = pg.render(scale=scale, draw_annots=True).to_pil().convert("RGB")
    finally:
        doc.close()
    full = np.asarray(img)
    if region is None:
        u0, v0, u1, v1 = 0, 0, full.shape[1], full.shape[0]
    else:
        x0, top, x1, bottom = (float(r) for r in region)
        u0 = max(int(math.floor(x0 * scale)), 0)
        v0 = max(int(math.floor(top * scale)), 0)
        u1 = min(int(math.ceil(x1 * scale)), full.shape[1])
        v1 = min(int(math.ceil(bottom * scale)), full.shape[0])
    source = {
        "kind": "pdf",
        "path": str(pdf),
        "sha256": sha256(pdf),
        "page": int(page),
        "page_size_pt": [width, height],
        "region_pt": None if region is None else [float(r) for r in region],
        "dpi": float(dpi),
        "scale": scale,
        "pixel_origin": [u0, v0],
        "renderer": "pypdfium2",
    }
    return Raster(np.ascontiguousarray(full[v0:v1, u0:u1]), source)


def load_image(path: str | Path, region=None) -> Raster:
    """Load a raster image (scan, screenshot), optionally cropped to the pixel
    box ``(u0, v0, u1, v1)``."""
    full = np.asarray(Image.open(path).convert("RGB"))
    u0, v0, u1, v1 = (0, 0, full.shape[1], full.shape[0]) if region is None else (
        int(r) for r in region)
    source = {"kind": "image", "path": str(path), "sha256": sha256(path),
              "region_px": None if region is None else [u0, v0, u1, v1],
              "pixel_origin": [u0, v0]}
    return Raster(np.ascontiguousarray(full[v0:v1, u0:u1]), source)
