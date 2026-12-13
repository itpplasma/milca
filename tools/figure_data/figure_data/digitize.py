"""One figure panel from a JSON specification to points, provenance and overlay.

Specification (paths relative to the specification file)::

    {
      "source": {"pdf": "paper.pdf", "page": 3,
                 "region": [x0, top, x1, bottom], "dpi": 300},
      "citation": "A. Author et al., J. Plasma Phys. 1 (2000) 1, Fig. 2b",
      "doi": "10.xxxx/yyyy",
      "plot_area": "auto",
      "axes": {
        "x": {"scale": "linear", "refs": [[u, value], [u, value]]},
        "y": {"scale": "log", "ticks": {"values": [1e-3, 1e-2, 1e-1, 1]}}
      },
      "curves": [
        {"name": "ne", "method": "line", "colour": "#1f77b4", "tol": 60},
        {"name": "data", "method": "markers", "colour": "#000000"},
        {"name": "peak", "method": "manual", "pixels": [[u, v]], "sigma_px": 1}
      ]
    }

``source`` may instead be ``{"image": "scan.png", "region": [u0, v0, u1, v1]}``.
"""

from __future__ import annotations

import copy
from pathlib import Path

import numpy as np

from . import extract
from .calibrate import Axis, Calibration
from .output import environment, write_json, write_overlay, write_points_csv
from .raster import load_image, render_region


def _source(spec: dict, base: Path):
    src = spec["source"]
    if "pdf" in src:
        return render_region(base / src["pdf"], int(src.get("page", 1)),
                             src.get("region"), float(src.get("dpi", 300)))
    if "image" in src:
        return load_image(base / src["image"], src.get("region"))
    raise ValueError("source needs 'pdf' or 'image'")


def _axis(name: str, a: dict, rgb, frame, record: dict) -> Axis:
    scale = a.get("scale", "linear")
    sigma = float(a.get("sigma_ref_px", 0.5))
    if "refs" in a:
        return Axis([tuple(r) for r in a["refs"]], scale, sigma)
    t = a.get("ticks")
    if t is None:
        raise ValueError(f"axis {name} needs 'refs' or 'ticks'")
    if frame is None:
        frame = extract.detect_frame(rgb)
    ticks = extract.detect_ticks(rgb, name, frame, side=t.get("side", "out"),
                                 min_length=int(t.get("min_length", 2)))
    if not ticks:
        raise ValueError(f"no tick marks found on axis {name}")
    if t.get("major_only", True):
        ticks = extract.major(ticks)
    if t.get("ocr"):
        ticks = extract.ocr_tick_labels(rgb, ticks, name, frame)
    values = t.get("values")
    if values is None:
        if not t.get("ocr"):
            raise ValueError(f"axis {name}: give tick 'values' or set 'ocr'")
        from .numbers import parse_number
        parsed = [parse_number(k.label or "") for k in ticks]
        pairs = [(k.pixel, p.value) for k, p in zip(ticks, parsed) if p is not None]
    else:
        if len(values) != len(ticks):
            raise ValueError(f"axis {name}: {len(values)} values for {len(ticks)} ticks "
                             f"at pixels {[round(k.pixel, 1) for k in ticks]}")
        pairs = list(zip([k.pixel for k in ticks], values))
    record[name] = [{"pixel": k.pixel, "length_px": k.length, "label": k.label}
                    for k in ticks]
    return Axis(pairs, scale, sigma)


def _curve(c: dict, rgb, area) -> extract.PixelCurve:
    method = c.get("method", "line")
    name = c.get("name", method)
    if method == "manual":
        return extract.manual_points(c["pixels"], name, float(c.get("sigma_px", 1.0)))
    mask = extract.colour_mask(rgb, c["colour"], float(c.get("tol", 60)))
    mask = extract.restrict(mask, area, int(c.get("inset", 3)), c.get("exclude", ()))
    params = {"colour": c["colour"], "tol": float(c.get("tol", 60)),
              "inset_px": int(c.get("inset", 3)), "exclude": c.get("exclude", []),
              "mask_pixels": int(mask.sum())}
    if method == "line":
        return extract.trace_line(mask, name, int(c.get("step", 1)),
                                  float(c.get("max_jump", 15)),
                                  int(c.get("trim", 3)), params)
    if method == "markers":
        return extract.find_markers(mask, name, int(c.get("min_area", 4)),
                                    c.get("max_area"), float(c.get("sigma_px", 0.5)), params)
    raise ValueError(f"unknown curve method {method!r}")


def digitize(spec: dict, base: str | Path = ".", out_dir: str | Path | None = None) -> dict:
    """Run a specification. With ``out_dir``, write ``points.csv``,
    ``provenance.json`` and ``overlay.png`` there. Returns the points, the
    provenance record and the intermediate objects."""
    base = Path(base)
    raster = _source(spec, base)
    rgb = raster.rgb
    frame = None
    area = spec.get("plot_area", "auto")
    if area == "auto":
        frame = extract.detect_frame(rgb)
        area = frame.plot_area
    ticks: dict = {}
    cal = Calibration(_axis("x", spec["axes"]["x"], rgb, frame, ticks),
                      _axis("y", spec["axes"]["y"], rgb, frame, ticks))
    curves = [_curve(c, rgb, area) for c in spec["curves"]]
    rows = []
    for c in curves:
        x, y, sx, sy = cal.to_data(c.u, c.v, c.sigma_u, c.sigma_v)
        for k in range(len(c.u)):
            rows.append({"curve": c.name, "method": c.method,
                         "x": float(x[k]), "y": float(y[k]),
                         "sigma_x": float(sx[k]), "sigma_y": float(sy[k]),
                         "u_px": float(c.u[k]), "v_px": float(c.v[k]),
                         "sigma_u_px": float(c.sigma_u[k]),
                         "sigma_v_px": float(c.sigma_v[k])})
    record = {
        "citation": spec.get("citation"),
        "doi": spec.get("doi"),
        "source": raster.source,
        "plot_area_px": [int(a) for a in area],
        "frame": None if frame is None else frame.record(),
        "ticks": ticks,
        "calibration": cal.record(),
        "curves": [{"name": c.name, "method": c.method, "points": int(len(c.u)),
                    "params": c.params, "rejected": c.rejected} for c in curves],
        "uncertainty": "standard (1 sigma): pixel uncertainty of each point combined "
                       "with the fitted-line uncertainty of the axis calibration",
        "spec": copy.deepcopy(spec),
        "environment": environment(),
    }
    if out_dir is not None:
        out = Path(out_dir)
        out.mkdir(parents=True, exist_ok=True)
        write_points_csv(out / "points.csv", rows)
        write_json(out / "provenance.json", record)
        write_overlay(out / "overlay.png", rgb, curves, cal, area)
    return {"points": rows, "provenance": record, "raster": raster,
            "calibration": cal, "curves": curves}


def points_array(rows: list[dict], curve: str) -> np.ndarray:
    """Columns x, y, sigma_x, sigma_y of one curve."""
    return np.array([[r["x"], r["y"], r["sigma_x"], r["sigma_y"]]
                     for r in rows if r["curve"] == curve])
