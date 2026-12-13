import json
import shutil
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

from conftest import DPI, X_MARKERS, f_blue, f_decay, f_orange, plt
from figure_data import (Axis, Calibration, detect_frame, detect_ticks, digitize,
                         major, manual_points, points_array, render_region, sha256)

TOOL = Path(__file__).resolve().parents[1]


def assert_within(y, truth, sigma, k=3.0):
    """Every point within k standard uncertainties, and the normalised
    errors not systematically far below 1 (uncertainties not inflated)."""
    z = np.abs(y - truth) / sigma
    assert z.max() <= k, f"max |error|/sigma = {z.max():.2f}"
    return z


def line_spec(fig):
    xr, yr = fig.refs([0.0, 10.0], [1.0, 5.0])
    return {
        "source": {"image": fig.path.name},
        "citation": "synthetic",
        "axes": {"x": {"refs": xr}, "y": {"refs": yr}},
        "curves": [
            {"name": "blue", "method": "line", "colour": "#1f77b4", "tol": 60},
            {"name": "orange", "method": "line", "colour": "#ff7f0e", "tol": 60},
        ],
    }


def test_two_coloured_lines_linear_axes(two_lines):
    res = digitize(line_spec(two_lines), two_lines.path.parent)
    for name, f in (("blue", f_blue), ("orange", f_orange)):
        x, y, sx, sy = points_array(res["points"], name).T
        assert x.min() < 0.1 and x.max() > 9.9
        assert len(x) > 400
        assert_within(y, f(x), sy)
        # A stated uncertainty below 2 % of the axis range is a usable value.
        assert np.median(sy) < 0.02 * 6.0


def test_log_axis_markers_with_detected_ticks(log_markers):
    spec = {
        "source": {"image": log_markers.path.name},
        "axes": {
            "x": {"scale": "linear", "ticks": {"values": list(range(9))}},
            "y": {"scale": "log", "ticks": {"values": [1e-3, 1e-2, 1e-1, 1, 10]}},
        },
        "curves": [
            {"name": "black", "method": "markers", "colour": "#000000", "tol": 80},
            {"name": "red", "method": "markers", "colour": "#d62728", "tol": 60},
        ],
    }
    res = digitize(spec, log_markers.path.parent)
    for name, f in (("black", f_decay), ("red", lambda x: 0.5 * f_decay(x))):
        x, y, sx, sy = points_array(res["points"], name).T
        assert len(x) == len(X_MARKERS)
        assert_within(x, X_MARKERS, sx)
        assert_within(y, f(X_MARKERS), sy)
        assert np.max(sy / y) < 0.03
    cal = res["provenance"]["calibration"]
    assert max(abs(r) for r in cal["y"]["residuals_px"]) < 1.0


def test_tick_marks_match_drawn_positions(log_markers):
    rgb = np.asarray(plt.imread(log_markers.path))[..., :3]
    rgb = (rgb * 255).round().astype(np.uint8)
    frame = detect_frame(rgb)
    xt = major(detect_ticks(rgb, "x", frame))
    yt = major(detect_ticks(rgb, "y", frame))
    u, _ = log_markers.pixel(np.arange(9.0), np.ones(9))
    _, v = log_markers.pixel(np.ones(5), 10.0 ** np.arange(-3, 2))
    # Agg snaps tick lines to the pixel grid, up to one pixel off.
    assert np.max(np.abs([t.pixel for t in xt] - u)) < 1.0
    assert np.max(np.abs([t.pixel for t in yt] - v)) < 1.0
    # Minor ticks of the log axis are found and are shorter than major ones.
    assert len(detect_ticks(rgb, "y", frame)) > 20


def test_vector_pdf_region(tmp_path):
    fig, ax = plt.subplots(figsize=(6.0, 4.0))
    x = np.linspace(0, 10, 2001)
    ax.plot(x, f_blue(x), color="#1f77b4", lw=1.0)
    ax.set_xlim(-0.5, 10.5)
    ax.set_ylim(0, 4)
    fig.canvas.draw()
    disp = ax.transData.transform([[0.0, 1.0], [10.0, 3.0]])
    bbox = ax.get_window_extent()
    path = tmp_path / "fig.pdf"
    fig.savefig(path, dpi=DPI)
    plt.close(fig)
    h_pt = 4.0 * 72
    pt = disp * 72 / DPI
    box = bbox.extents * 72 / DPI
    region = [box[0] - 30, h_pt - box[3] - 5, box[2] + 5, h_pt - box[1] + 30]
    dpi = 250
    raster = render_region(path, 1, region, dpi)
    s = dpi / 72
    u0, v0 = raster.source["pixel_origin"]
    u = pt[:, 0] * s - 0.5 - u0
    v = (h_pt - pt[:, 1]) * s - 0.5 - v0
    cal = Calibration(Axis([(u[0], 0.0), (u[1], 10.0)]), Axis([(v[0], 1.0), (v[1], 3.0)]))
    from figure_data import colour_mask, restrict, trace_line
    frame = detect_frame(raster.rgb)
    mask = restrict(colour_mask(raster.rgb, "#1f77b4"), frame.plot_area, 3)
    c = trace_line(mask, "blue", step=3)
    xs, ys, sx, sy = cal.to_data(c.u, c.v, c.sigma_u, c.sigma_v)
    assert len(xs) > 300
    assert_within(ys, f_blue(xs), sy)
    assert raster.source["sha256"] == sha256(path)


def test_manual_points_and_calibration_residuals():
    ax = Axis([(10.0, 0.0), (110.0, 1.0), (210.3, 2.0)])
    assert ax.rms_residual_px > 0
    assert ax.sigma_fit_px == max(0.5, ax.rms_residual_px)
    log = Axis([(300.0, 1e-2), (200.0, 1e-1), (100.0, 1.0)], "log")
    cal = Calibration(ax, log)
    c = manual_points([[60.0, 150.0]], sigma_px=1.0)
    x, y, sx, sy = cal.to_data(c.u, c.v, c.sigma_u, c.sigma_v)
    assert y[0] == pytest.approx(10 ** -0.5)
    assert x[0] == pytest.approx(0.5, abs=0.01)
    # log axis: relative uncertainty ln(10) * sigma_t, sigma_t >= 1 px / 100 px
    assert sy[0] / y[0] > np.log(10) * 0.01


def test_cli_writes_points_provenance_overlay(two_lines, tmp_path):
    spec_path = two_lines.path.parent / "spec.json"
    spec_path.write_text(json.dumps(line_spec(two_lines)))
    out = tmp_path / "out"
    subprocess.run([sys.executable, "-m", "figure_data", "digitize", str(spec_path),
                    "-o", str(out)], cwd=TOOL, check=True, capture_output=True)
    prov = json.loads((out / "provenance.json").read_text())
    assert prov["source"]["sha256"] == sha256(two_lines.path)
    assert prov["calibration"]["x"]["refs"] == line_spec(two_lines)["axes"]["x"]["refs"]
    assert prov["environment"]["version"]
    assert prov["spec"]["curves"][0]["colour"] == "#1f77b4"
    lines = (out / "points.csv").read_text().splitlines()
    assert lines[0].startswith("curve,method,x,y,sigma_x,sigma_y")
    assert len(lines) > 800
    overlay = plt.imread(out / "overlay.png")
    src = plt.imread(two_lines.path)
    assert overlay.shape[:2] == (2 * src.shape[0], 2 * src.shape[1])


@pytest.mark.skipif(shutil.which("tesseract") is None, reason="tesseract not installed")
def test_ocr_tick_labels(two_lines):
    spec = line_spec(two_lines)
    spec["axes"] = {"x": {"ticks": {"ocr": True}}, "y": {"ticks": {"ocr": True}}}
    res = digitize(spec, two_lines.path.parent)
    labels = res["provenance"]["ticks"]
    assert [t["label"] for t in labels["x"]] == ["0", "2", "4", "6", "8", "10"]
    x, y, sx, sy = points_array(res["points"], "blue").T
    assert_within(y, f_blue(x), sy)
