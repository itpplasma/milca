"""Pixel-space extraction: plot frame, tick marks, curves, markers.

All positions are pixel indices ``(u, v)`` of the raster (column, row), with
pixel centres at integers. Every extracted point carries standard pixel
uncertainties ``sigma_u``, ``sigma_v`` that the calibration propagates.
"""

from __future__ import annotations

import math
import re
import shutil
import subprocess
import tempfile
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np
from PIL import Image

QUANT = 1.0 / math.sqrt(12.0)  # standard deviation of a uniform pixel


@dataclass
class PixelCurve:
    name: str
    method: str
    u: np.ndarray
    v: np.ndarray
    sigma_u: np.ndarray
    sigma_v: np.ndarray
    params: dict = field(default_factory=dict)
    rejected: list = field(default_factory=list)


def parse_colour(colour) -> tuple[int, int, int]:
    if isinstance(colour, str):
        s = colour.lstrip("#")
        if len(s) != 6:
            raise ValueError(f"colour {colour!r} is not #rrggbb")
        return tuple(int(s[i:i + 2], 16) for i in (0, 2, 4))
    r, g, b = colour
    return int(r), int(g), int(b)


def colour_mask(rgb: np.ndarray, colour, tol: float = 60.0) -> np.ndarray:
    """Pixels within Euclidean RGB distance ``tol`` (0-255 scale) of ``colour``."""
    c = np.array(parse_colour(colour), float)
    d = np.sqrt(((rgb[..., :3].astype(float) - c) ** 2).sum(axis=-1))
    return d <= tol


def restrict(mask: np.ndarray, area=None, inset: int = 0, exclude=()) -> np.ndarray:
    """Keep ``mask`` inside the pixel box ``area`` = (u0, v0, u1, v1), shrunk
    by ``inset``, and outside every box in ``exclude`` (legends, labels)."""
    out = np.zeros_like(mask)
    h, w = mask.shape
    u0, v0, u1, v1 = (0, 0, w, h) if area is None else (int(a) for a in area)
    u0, v0, u1, v1 = u0 + inset, v0 + inset, u1 - inset, v1 - inset
    out[max(v0, 0):max(v1, 0), max(u0, 0):max(u1, 0)] = mask[max(v0, 0):max(v1, 0),
                                                             max(u0, 0):max(u1, 0)]
    for box in exclude:
        a0, b0, a1, b1 = (int(a) for a in box)
        out[b0:b1, a0:a1] = False
    return out


def _groups(idx: np.ndarray) -> list[np.ndarray]:
    if idx.size == 0:
        return []
    return np.split(idx, np.where(np.diff(idx) > 1)[0] + 1)


def _runs(col: np.ndarray) -> list[tuple[int, int]]:
    """Runs of True as (start, stop) index pairs."""
    d = np.diff(np.concatenate(([0], col.astype(np.int8), [0])))
    return list(zip(np.where(d == 1)[0], np.where(d == -1)[0]))


@dataclass
class Frame:
    """Axis lines found in the raster. Line positions are pixel indices of
    the line centres, ``None`` where the frame side is open."""

    bottom: float
    left: float
    top: float | None
    right: float | None
    plot_area: tuple[int, int, int, int]
    line_width: tuple[int, int]

    def record(self) -> dict:
        return {"bottom": self.bottom, "left": self.left, "top": self.top,
                "right": self.right, "plot_area": list(self.plot_area),
                "line_width_px": list(self.line_width)}


def detect_frame(rgb: np.ndarray, dark: float = 110.0, fraction: float = 0.6) -> Frame:
    """Find the axis lines as the longest dark rows and columns.

    Rows (columns) whose dark-pixel count is at least ``fraction`` of the
    largest count are line candidates. The lowest group is the x axis, the
    leftmost the y axis; a second group far from it is the opposite frame side.
    """
    grey = rgb[..., :3].mean(axis=-1)
    m = grey < dark
    rows, cols = m.sum(axis=1), m.sum(axis=0)
    hg = _groups(np.where(rows >= fraction * rows.max())[0])
    vg = _groups(np.where(cols >= fraction * cols.max())[0])
    if not hg or not vg:
        raise ValueError("no axis lines found")
    bottom_g, left_g = hg[-1], vg[0]
    top_g = hg[0] if len(hg) > 1 and bottom_g[0] - hg[0][-1] > 10 else None
    right_g = vg[-1] if len(vg) > 1 and vg[-1][0] - left_g[-1] > 10 else None
    on_x = np.where(m[bottom_g[0]])[0]
    on_y = np.where(m[:, left_g[-1]])[0]
    u0 = int(left_g[-1]) + 1
    u1 = int(right_g[0]) if right_g is not None else int(on_x.max()) + 1
    v0 = int(top_g[-1]) + 1 if top_g is not None else int(on_y.min())
    v1 = int(bottom_g[0])
    return Frame(bottom=float(bottom_g.mean()), left=float(left_g.mean()),
                 top=None if top_g is None else float(top_g.mean()),
                 right=None if right_g is None else float(right_g.mean()),
                 plot_area=(u0, v0, u1, v1),
                 line_width=(len(bottom_g), len(left_g)))


@dataclass
class Tick:
    pixel: float
    length: int
    label: str | None = None


def detect_ticks(rgb: np.ndarray, axis: str, frame: Frame | None = None,
                 dark: float = 110.0, min_length: int = 2, max_length: int = 40,
                 side: str = "out") -> list[Tick]:
    """Tick marks along the x axis (``axis="x"``) or y axis (``"y"``).

    A tick is a run of dark pixels perpendicular to the axis line, starting
    next to it, on the ``"out"`` side (away from the plot) or ``"in"`` side.
    Its position is the darkness-weighted centre across the tick width, its
    length the longest run, so major and minor ticks can be told apart.
    """
    frame = frame or detect_frame(rgb, dark)
    grey = rgb[..., :3].mean(axis=-1)
    if axis == "y":
        grey = grey.T
        bottom_g = np.arange(int(round(frame.left - (frame.line_width[1] - 1) / 2)),
                             int(round(frame.left + (frame.line_width[1] - 1) / 2)) + 1)
        start, stop = frame.plot_area[1], frame.plot_area[3]
        outward = -1
    else:
        bottom_g = np.arange(int(round(frame.bottom - (frame.line_width[0] - 1) / 2)),
                             int(round(frame.bottom + (frame.line_width[0] - 1) / 2)) + 1)
        start, stop = frame.plot_area[0], frame.plot_area[2]
        outward = 1
    step = outward if side == "out" else -outward
    first = bottom_g[-1] + 1 if step > 0 else bottom_g[0] - 1
    band = [first + step * k for k in range(max_length)]
    band = [r for r in band if 0 <= r < grey.shape[0]]
    dark_band = grey[band][:, start - 2:stop + 2] < dark
    length = np.zeros(dark_band.shape[1], int)
    alive = np.ones(dark_band.shape[1], bool)
    for row in dark_band:
        alive &= row
        length += alive
    ticks = []
    for g in _groups(np.where(length >= min_length)[0]):
        w = 255.0 - grey[band[:min_length]][:, start - 2 + g].mean(axis=0)
        centre = float((w * (start - 2 + g)).sum() / w.sum())
        ticks.append(Tick(pixel=centre, length=int(length[g].max())))
    if axis == "y":
        ticks.sort(key=lambda t: -t.pixel)
    return ticks


def major(ticks: list[Tick], fraction: float = 0.75) -> list[Tick]:
    longest = max(t.length for t in ticks)
    return [t for t in ticks if t.length >= fraction * longest]


def ocr_tick_labels(rgb: np.ndarray, ticks: list[Tick], axis: str, frame: Frame,
                    gap: int = 2, size: int = 40) -> list[Tick]:
    """Read tick labels with the external ``tesseract`` program (optional).

    The label box is next to the tick, outside the plot. The raw OCR text is
    kept in ``Tick.label``; parse and check it before use.
    """
    exe = shutil.which("tesseract")
    if exe is None:
        raise RuntimeError("tesseract is not installed; give tick values instead")
    out = []
    spacing = np.median(np.abs(np.diff([t.pixel for t in ticks]))) if len(ticks) > 1 else size
    half = int(max(spacing / 2 - 1, 4))
    with tempfile.TemporaryDirectory() as tmp:
        for k, t in enumerate(ticks):
            p = int(round(t.pixel))
            if axis == "x":
                v0 = int(frame.bottom) + t.length + gap
                box = rgb[v0:v0 + size, max(p - half, 0):p + half]
            else:
                u1 = int(frame.left) - t.length - gap
                box = rgb[max(p - size // 2, 0):p + size // 2, max(u1 - 3 * size, 0):u1]
            img = Image.fromarray(box).resize((box.shape[1] * 3, box.shape[0] * 3))
            path = Path(tmp) / f"tick{k}.png"
            img.save(path)
            res = subprocess.run([exe, str(path), "stdout", "--psm", "7"],
                                 capture_output=True, text=True, check=False)
            out.append(Tick(t.pixel, t.length, re.sub(r"\s+", " ", res.stdout).strip()))
    return out


def trace_line(mask: np.ndarray, name: str = "curve", step: int = 1,
               max_jump: float = 15.0, trim: int = 3,
               params: dict | None = None) -> PixelCurve:
    """Trace a curve y(x) column by column through ``mask``.

    In each column the run of mask pixels nearest to the previous centre is
    taken (the longest run in the first column). Its centre is the curve
    position. The run length ``w`` covers the stroke width and the vertical
    extent of steep segments, and enters as a uniform distribution:
    ``sigma_v = sqrt((1 + w^2) / 12)``. Columns without a run within
    ``max_jump`` pixels of the previous centre are gaps. ``trim`` columns are
    dropped at both ends of every contiguous segment, where the stroke cap
    covers only part of the column. Every ``step``-th remaining column is kept.
    """
    us, vs, ws = [], [], []
    prev = None
    for u in range(mask.shape[1]):
        runs = _runs(mask[:, u])
        if not runs:
            continue
        centres = [(a + b - 1) / 2.0 for a, b in runs]
        if prev is None:
            k = int(np.argmax([b - a for a, b in runs]))
        else:
            k = int(np.argmin([abs(c - prev) for c in centres]))
            if abs(centres[k] - prev) > max_jump:
                continue
        prev = centres[k]
        us.append(u)
        vs.append(centres[k])
        ws.append(runs[k][1] - runs[k][0])
    u, v, w = (np.array(a, float) for a in (us, vs, ws))
    keep = np.zeros(len(u), bool)
    starts = np.r_[0, np.where(np.diff(u) > 1)[0] + 1] if len(u) else np.zeros(0, int)
    stops = np.r_[starts[1:], len(u)] if len(u) else np.zeros(0, int)
    for a, b in zip(starts, stops):
        seg = np.arange(a + trim, b - trim)
        keep[seg[(u[seg] - u[a]) % step == 0]] = True
    p = {"step_px": step, "max_jump_px": max_jump, "trim_px": trim,
         "segments": int(len(starts))}
    p.update(params or {})
    u, v, w = u[keep], v[keep], w[keep]
    return PixelCurve(name, "line", u, v, np.full(u.shape, QUANT),
                      np.sqrt((1.0 + w ** 2) / 12.0), p)


def find_markers(mask: np.ndarray, name: str = "markers", min_area: int = 4,
                 max_area: int | None = None, sigma_px: float = 0.5,
                 params: dict | None = None) -> PixelCurve:
    """Marker centroids from connected components (8-connected) of ``mask``.

    Components outside ``[min_area, max_area]`` are rejected and listed; with
    ``max_area=None`` the bound is 1.6 times the median area, which rejects
    overlapping markers and line pieces. ``sigma_px`` is the standard
    uncertainty of a centroid (threshold edge of an anti-aliased marker).
    """
    from scipy import ndimage

    lab, n = ndimage.label(mask, structure=np.ones((3, 3), bool))
    if n == 0:
        return PixelCurve(name, "markers", *(np.zeros(0),) * 4, params or {})
    idx = np.arange(1, n + 1)
    area = ndimage.sum(mask, lab, idx)
    cen = np.array(ndimage.center_of_mass(mask, lab, idx))
    big = max_area if max_area is not None else 1.6 * float(np.median(area[area >= min_area]))
    keep = (area >= min_area) & (area <= big)
    rejected = [{"u": float(c[1]), "v": float(c[0]), "area_px": int(a),
                 "reason": "small" if a < min_area else "large"}
                for c, a, k in zip(cen, area, keep) if not k]
    order = np.argsort(cen[keep][:, 1])
    c = cen[keep][order]
    p = {"min_area_px": min_area, "max_area_px": float(big), "sigma_px": sigma_px,
         "areas_px": [int(a) for a in area[keep][order]]}
    p.update(params or {})
    s = np.full(len(c), float(sigma_px))
    return PixelCurve(name, "markers", c[:, 1].copy(), c[:, 0].copy(), s, s.copy(), p,
                      rejected)


def manual_points(pixels, name: str = "manual", sigma_px: float = 1.0) -> PixelCurve:
    """Points read by eye as pixel positions, with standard uncertainty
    ``sigma_px`` in each direction."""
    a = np.asarray(pixels, float).reshape(-1, 2)
    s = np.full(len(a), float(sigma_px))
    return PixelCurve(name, "manual", a[:, 0].copy(), a[:, 1].copy(), s, s.copy(),
                      {"sigma_px": sigma_px})
