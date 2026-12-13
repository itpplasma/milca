"""Command line: python -m figure_data {render,ticks,digitize,table} ..."""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

from . import extract
from .digitize import digitize
from .output import write_json
from .raster import load_image, render_region
from .tables import extract_table, write_cells_csv


def _box(text: str | None):
    return None if text is None else [float(t) for t in text.split(",")]


def _raster(a):
    if a.pdf:
        return render_region(a.pdf, a.page, _box(a.region), a.dpi)
    return load_image(a.image, _box(a.region))


def main(argv=None) -> int:
    p = argparse.ArgumentParser(prog="figure_data", description=__doc__)
    sub = p.add_subparsers(dest="cmd", required=True)

    def source_args(s):
        g = s.add_mutually_exclusive_group(required=True)
        g.add_argument("--pdf")
        g.add_argument("--image")
        s.add_argument("--page", type=int, default=1, help="1-based page")
        s.add_argument("--region", help="x0,top,x1,bottom in points (PDF) or pixels (image)")
        s.add_argument("--dpi", type=float, default=300.0)

    r = sub.add_parser("render", help="render a page region to PNG")
    source_args(r)
    r.add_argument("-o", "--out", required=True)

    t = sub.add_parser("ticks", help="print the plot frame and tick marks as JSON")
    source_args(t)
    t.add_argument("--side", default="out", choices=["out", "in"])
    t.add_argument("--ocr", action="store_true", help="read labels with tesseract")

    d = sub.add_parser("digitize", help="run a JSON specification")
    d.add_argument("spec")
    d.add_argument("-o", "--out", default="figure_data_out")

    tb = sub.add_parser("table", help="extract a table to CSV and JSON")
    tb.add_argument("--pdf", required=True)
    tb.add_argument("--page", type=int, default=1)
    tb.add_argument("--region", help="x0,top,x1,bottom in points")
    tb.add_argument("--strategy", default="lines", choices=["lines", "text"])
    tb.add_argument("--header-rows", type=int, default=1)
    tb.add_argument("--index", type=int, default=0)
    tb.add_argument("--factor", action="append", default=[],
                    help="COLUMN=FACTOR, column index or header name")
    tb.add_argument("--citation")
    tb.add_argument("--doi")
    tb.add_argument("-o", "--out", default="figure_data_out")

    a = p.parse_args(argv)
    if a.cmd == "render":
        raster = _raster(a)
        raster.save(a.out)
        write_json(Path(a.out).with_suffix(".json"), raster.source)
    elif a.cmd == "ticks":
        rgb = _raster(a).rgb
        frame = extract.detect_frame(rgb)
        res = {"frame": frame.record()}
        for axis in ("x", "y"):
            ticks = extract.detect_ticks(rgb, axis, frame, side=a.side)
            if a.ocr and ticks:
                ticks = extract.ocr_tick_labels(rgb, extract.major(ticks), axis, frame)
            res[axis] = [t.__dict__ for t in ticks]
        json.dump(res, sys.stdout, indent=2)
        print()
    elif a.cmd == "digitize":
        spec_path = Path(a.spec)
        spec = json.loads(spec_path.read_text())
        res = digitize(spec, spec_path.parent, a.out)
        print(f"{len(res['points'])} points -> {a.out}")
    elif a.cmd == "table":
        factors = {}
        for f in a.factor:
            k, v = f.split("=", 1)
            factors[int(k) if k.isdigit() else k] = float(v)
        res = extract_table(a.pdf, a.page, _box(a.region), a.strategy, a.header_rows,
                            a.index, factors, a.citation, a.doi)
        out = Path(a.out)
        out.mkdir(parents=True, exist_ok=True)
        write_cells_csv(out / "cells.csv", res["cells"])
        write_json(out / "provenance.json", res["provenance"])
        print(f"{len(res['cells'])} cells -> {a.out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
