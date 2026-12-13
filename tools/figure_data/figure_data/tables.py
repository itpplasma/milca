"""Tables from the text layer of a PDF page (pdfplumber)."""

from __future__ import annotations

import csv
from pathlib import Path

from .numbers import parse_header, parse_number
from .output import environment
from .raster import sha256

CELL_COLUMNS = ["row", "col", "header", "unit", "factor", "raw", "value",
                "significant_digits", "decimals", "resolution", "uncertainty",
                "x0", "top", "x1", "bottom"]


def extract_table(pdf: str | Path, page: int, region=None, strategy: str = "lines",
                  header_rows: int = 1, index: int = 0, factors: dict | None = None,
                  citation: str | None = None, doi: str | None = None) -> dict:
    """Extract one table from ``page`` (1-based), inside ``region`` given as
    ``(x0, top, x1, bottom)`` in points.

    ``strategy`` is ``"lines"`` for ruled tables and ``"text"`` for tables
    aligned by whitespace. The first ``header_rows`` rows are joined per
    column into the header, whose unit and power-of-ten prefix are parsed.
    ``factors`` maps a column index or header name to an explicit factor that
    replaces the parsed one. Every cell keeps its raw text, its bounding box
    and the precision it was printed with.
    """
    import pdfplumber

    factors = factors or {}
    settings = {"vertical_strategy": strategy, "horizontal_strategy": strategy}
    with pdfplumber.open(str(pdf)) as doc:
        pg = doc.pages[page - 1]
        area = pg.crop(tuple(region)) if region is not None else pg
        tables = area.find_tables(settings)
        if len(tables) <= index:
            raise ValueError(f"found {len(tables)} tables on page {page}")
        table = tables[index]
        texts = table.extract()
        boxes = [row.cells for row in table.rows]
        bbox = list(table.bbox)
    ncol = max(len(r) for r in texts)
    head = []
    for j in range(ncol):
        parts = [texts[i][j] for i in range(min(header_rows, len(texts)))
                 if j < len(texts[i]) and texts[i][j]]
        head.append(parse_header(" ".join(" ".join(p.split()) for p in parts)))
    cells = []
    for i in range(header_rows, len(texts)):
        for j, raw in enumerate(texts[i]):
            if raw is None:
                continue  # merged cell
            h = head[j]
            factor = factors.get(j, factors.get(h.name, h.factor))
            num = parse_number(raw)
            if num is not None:
                num = num.scaled(factor)
            box = boxes[i][j]
            cells.append({
                "row": i - header_rows, "col": j, "header": h.name, "unit": h.unit,
                "factor": factor, "raw": raw,
                "value": None if num is None else num.value,
                "significant_digits": None if num is None else num.significant_digits,
                "decimals": None if num is None else num.decimals,
                "resolution": None if num is None else num.resolution,
                "uncertainty": None if num is None else num.uncertainty,
                "x0": box[0], "top": box[1], "x1": box[2], "bottom": box[3],
            })
    record = {
        "citation": citation, "doi": doi,
        "source": {"kind": "pdf", "path": str(pdf), "sha256": sha256(pdf),
                   "page": page, "region_pt": None if region is None else list(region)},
        "table_bbox_pt": bbox,
        "strategy": strategy, "header_rows": header_rows, "index": index,
        "headers": [h.__dict__ for h in head],
        "factors": {str(k): v for k, v in factors.items()},
        "uncertainty": "resolution is half a unit of the last printed digit; "
                       "uncertainty is the one printed with the number",
        "environment": environment(),
    }
    return {"cells": cells, "provenance": record}


def write_cells_csv(path: str | Path, cells: list[dict]) -> None:
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=CELL_COLUMNS)
        w.writeheader()
        for c in cells:
            w.writerow({k: ("" if c[k] is None else c[k]) for k in CELL_COLUMNS})
