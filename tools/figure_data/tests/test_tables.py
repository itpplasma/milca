import json
import subprocess
import sys
from pathlib import Path

import pytest

from conftest import plt
from figure_data import extract_table, parse_header, parse_number

TOOL = Path(__file__).resolve().parents[1]

HEADER = ["case", "n (10^19 m^-3)", "T_e [keV]", "chi (m^2/s)"]
ROWS = [
    ["A", "1.23", "4.560", "7.8(2)"],
    ["B", "0.0450", "12.0", "2.5e-3"],
    ["C", "3.1 × 10^-2", "0.85", "1.2 ± 0.3"],
]


@pytest.fixture
def table_pdf(tmp_path):
    plt.rcParams["pdf.fonttype"] = 42  # TrueType keeps the text layer
    fig, ax = plt.subplots(figsize=(6, 2))
    ax.axis("off")
    ax.table(cellText=ROWS, colLabels=HEADER, loc="center")
    path = tmp_path / "table.pdf"
    fig.savefig(path)
    plt.close(fig)
    return path


def test_table_values_digits_and_boxes(table_pdf):
    res = extract_table(table_pdf, 1)
    cells = {(c["row"], c["col"]): c for c in res["cells"]}
    assert [cells[(i, j)]["raw"] for i in range(3) for j in range(4)] == \
        [t for r in ROWS for t in r]
    n = cells[(0, 1)]
    assert n["value"] == pytest.approx(1.23e19)
    assert n["unit"] == "m^-3" and n["resolution"] == pytest.approx(0.005e19)
    small = cells[(1, 1)]
    assert small["significant_digits"] == 3 and small["decimals"] == 4
    assert cells[(2, 1)]["value"] == pytest.approx(3.1e17)
    assert cells[(0, 2)]["significant_digits"] == 4
    assert cells[(0, 3)]["uncertainty"] == pytest.approx(0.2)
    assert cells[(1, 3)]["value"] == pytest.approx(2.5e-3)
    assert cells[(2, 3)]["uncertainty"] == pytest.approx(0.3)
    assert cells[(0, 0)]["value"] is None
    # Cells are ordered left to right inside the table box (points, top-left origin).
    x0s = [cells[(0, j)]["x0"] for j in range(4)]
    assert x0s == sorted(x0s)
    tb = res["provenance"]["table_bbox_pt"]
    for c in res["cells"]:
        assert tb[0] - 0.5 <= c["x0"] < c["x1"] <= tb[2] + 0.5
        assert tb[1] - 0.5 <= c["top"] < c["bottom"] <= tb[3] + 0.5


def test_table_cli_explicit_factor(table_pdf, tmp_path):
    out = tmp_path / "out"
    subprocess.run([sys.executable, "-m", "figure_data", "table", "--pdf", str(table_pdf),
                    "--factor", "T_e=1000", "--doi", "10.0000/test", "-o", str(out)],
                   cwd=TOOL, check=True, capture_output=True)
    prov = json.loads((out / "provenance.json").read_text())
    assert prov["doi"] == "10.0000/test" and prov["factors"] == {"T_e": 1000.0}
    rows = (out / "cells.csv").read_text().splitlines()
    assert any(r.startswith("0,2,T_e,keV,1000.0,4.560,4560.0,4,3,") for r in rows)


@pytest.mark.parametrize("text,value,sig,res,unc", [
    ("1.23e-4", 1.23e-4, 3, 5e-7, None),
    ("1.23 × 10⁻⁴", 1.23e-4, 3, 5e-7, None),
    ("−0.0450", -0.045, 3, 5e-5, None),
    ("1.234(5)", 1.234, 4, 5e-4, 0.005),
    ("2.1 ± 0.3", 2.1, 2, 0.05, 0.3),
    ("6.0(12)×10^3", 6.0e3, 2, 50.0, 1200.0),
])
def test_printed_numbers(text, value, sig, res, unc):
    p = parse_number(text)
    assert p.value == pytest.approx(value)
    assert p.significant_digits == sig
    assert p.resolution == pytest.approx(res)
    assert (p.uncertainty is None) if unc is None else p.uncertainty == pytest.approx(unc)


def test_headers():
    h = parse_header("τ (10⁻³ s)")
    assert (h.name, h.unit, h.factor) == ("τ", "s", 1e-3)
    amb = parse_header("10³ × σ")
    assert amb.factor == 1.0 and amb.note
    assert parse_number("text") is None
