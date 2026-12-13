"""CSV, JSON provenance and overlay output."""

from __future__ import annotations

import csv
import json
import platform
from importlib import metadata
from pathlib import Path

import numpy as np
from PIL import Image, ImageDraw

from . import __version__

DEPENDENCIES = ("numpy", "scipy", "pillow", "pypdfium2", "pdfplumber", "pdfminer.six")
OVERLAY_COLOURS = [(255, 0, 255), (0, 200, 255), (255, 140, 0), (0, 160, 0),
                   (200, 0, 0), (0, 0, 220)]


def environment() -> dict:
    versions = {}
    for d in DEPENDENCIES:
        try:
            versions[d] = metadata.version(d)
        except metadata.PackageNotFoundError:
            versions[d] = None
    return {"tool": "figure_data", "version": __version__,
            "python": platform.python_version(), "dependencies": versions}


def write_json(path: str | Path, record: dict) -> None:
    Path(path).write_text(json.dumps(record, indent=2, default=_jsonable) + "\n")


def _jsonable(o):
    if isinstance(o, np.ndarray):
        return o.tolist()
    if isinstance(o, np.generic):
        return o.item()
    if isinstance(o, Path):
        return str(o)
    raise TypeError(f"not serialisable: {type(o)}")


POINT_COLUMNS = ["curve", "method", "x", "y", "sigma_x", "sigma_y",
                 "u_px", "v_px", "sigma_u_px", "sigma_v_px"]


def write_points_csv(path: str | Path, rows: list[dict]) -> None:
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=POINT_COLUMNS)
        w.writeheader()
        for r in rows:
            w.writerow({k: (f"{r[k]:.10g}" if isinstance(r[k], float) else r[k])
                        for k in POINT_COLUMNS})


def write_overlay(path: str | Path, rgb: np.ndarray, curves, calibration=None,
                  plot_area=None, zoom: int = 2) -> None:
    """Redraw extracted points on the raster: a cross per point in one colour
    per curve, calibration reference positions as short bars on the plot-area
    edges, and the plot area as a thin grey box."""
    img = Image.fromarray(rgb).convert("RGB")
    img = img.resize((img.width * zoom, img.height * zoom), Image.NEAREST)
    draw = ImageDraw.Draw(img)

    def z(p):
        return (p + 0.5) * zoom

    if plot_area is not None:
        u0, v0, u1, v1 = plot_area
        draw.rectangle([u0 * zoom, v0 * zoom, u1 * zoom, v1 * zoom], outline=(150, 150, 150))
    if calibration is not None:
        h, w = rgb.shape[:2]
        for p, _ in calibration.x.refs:
            draw.line([z(p), (h - 1) * zoom, z(p), (h - 1) * zoom - 6 * zoom],
                      fill=(255, 0, 0), width=1)
        for p, _ in calibration.y.refs:
            draw.line([0, z(p), 6 * zoom, z(p)], fill=(255, 0, 0), width=1)
    r = 2 * zoom
    for k, c in enumerate(curves):
        col = OVERLAY_COLOURS[k % len(OVERLAY_COLOURS)]
        for u, v in zip(c.u, c.v):
            x, y = z(u), z(v)
            draw.line([x - r, y, x + r, y], fill=col, width=1)
            draw.line([x, y - r, x, y + r], fill=col, width=1)
    img.save(path)
