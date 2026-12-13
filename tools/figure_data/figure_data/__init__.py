"""Quantitative data from published tables and figures, with provenance."""

__version__ = "0.1.0"

from .calibrate import Axis, Calibration  # noqa: E402
from .digitize import digitize, points_array  # noqa: E402
from .extract import (colour_mask, detect_frame, detect_ticks, find_markers,  # noqa: E402
                      major, manual_points, ocr_tick_labels, restrict, trace_line)
from .numbers import parse_header, parse_number  # noqa: E402
from .raster import load_image, render_region, sha256  # noqa: E402
from .tables import extract_table  # noqa: E402

__all__ = ["Axis", "Calibration", "colour_mask", "detect_frame", "detect_ticks",
           "digitize", "extract_table", "find_markers", "load_image", "major",
           "manual_points", "ocr_tick_labels", "parse_header", "parse_number",
           "points_array", "render_region", "restrict", "sha256", "trace_line"]
