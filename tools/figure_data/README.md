# figure_data

Reads numbers from published tables and figures in PDF files and records where
each number came from and how uncertain it is. The workflow and the rules for
using such values in benchmarks are in
[docs/published-data.md](../../docs/published-data.md).

## Installation

```sh
python3 -m pip install -r tools/figure_data/requirements.txt ./tools/figure_data
```

`requirements.txt` pins the tested versions (Python 3.12 or newer). Without
it, `pip install ./tools/figure_data` takes the version ranges of
`pyproject.toml`, and `.[test]` adds matplotlib and pytest. The OCR of tick
labels calls the external `tesseract` program if it is installed.

| Dependency | Use | Licence |
|---|---|---|
| pypdfium2 (PDFium) | page rendering | Apache-2.0 or BSD-3-Clause |
| pdfplumber, pdfminer.six | text layer, tables | MIT |
| numpy, scipy | arrays, connected components | BSD-3-Clause |
| Pillow | images, overlays | MIT-CMU |
| matplotlib, pytest (tests only) | synthetic figures, tests | Matplotlib (PSF-based), MIT |

All dependencies are permissive, so the tool is MIT-licensed like MILCA. The
Fortran code of MILCA neither imports nor links it.

## Coordinates

| Quantity | Convention |
|---|---|
| PDF region | `x0,top,x1,bottom` in points (1/72 in), origin at the top-left page corner |
| Pixel `(u, v)` | column and row index of the rendered crop, pixel centres at integers |
| Page | 1-based |

`python -m figure_data render` writes the crop and a JSON file with its pixel
origin on the page, so pixel positions read off the crop in an image viewer
can be used directly in a specification.

## Figures

```sh
python -m figure_data render --pdf paper.pdf --page 4 --region 60,90,300,260 --dpi 400 -o fig.png
python -m figure_data ticks  --pdf paper.pdf --page 4 --region 60,90,300,260 --dpi 400 [--ocr]
python -m figure_data digitize spec.json -o out/
```

A specification for one panel (paths relative to the specification):

```json
{
  "source": {"pdf": "paper.pdf", "page": 4, "region": [60, 90, 300, 260], "dpi": 400},
  "citation": "Author et al., Journal 1 (2000) 1, Fig. 3b",
  "doi": "10.xxxx/yyyy",
  "plot_area": "auto",
  "axes": {
    "x": {"scale": "linear", "refs": [[112.0, 0.0], [1270.5, 1.0]]},
    "y": {"scale": "log", "ticks": {"values": [1e-3, 1e-2, 1e-1, 1]}}
  },
  "curves": [
    {"name": "model", "method": "line", "colour": "#1f77b4", "tol": 60, "step": 5},
    {"name": "measured", "method": "markers", "colour": "#000000", "tol": 80},
    {"name": "peak", "method": "manual", "pixels": [[640, 210]], "sigma_px": 1.5}
  ]
}
```

Axes are calibrated either from reference points `refs` = `[pixel, value]`
or from detected tick marks with given `values` (in order left to right and
bottom to top, major ticks only) or OCR-read labels (`"ocr": true`). The
calibration fits `p = a + b t` with `t = value` or `t = log10(value)`, so
three or more references give a residual. Axes must be parallel to the pixel
grid.

| Method | Pixel position | Pixel uncertainty (1 sigma) |
|---|---|---|
| `line` | centre of the mask run in each column, nearest to the previous column | `sqrt((1 + w^2)/12)`, `w` the run length |
| `markers` | centroid of each connected mask component | `sigma_px`, default 0.5 |
| `manual` | given | `sigma_px`, default 1 |

The mask holds the pixels within RGB distance `tol` of `colour`, inside the
plot area shrunk by `inset` pixels and outside the `exclude` boxes (legends,
labels). Each value uncertainty combines the pixel uncertainty with the
uncertainty of the fitted calibration line at that point, `sigma_fit^2
(1/n + (t - tbar)^2/S_tt)` with `sigma_fit = max(sigma_ref_px, rms residual)`.
For log axes the uncertainty is the first-order `y ln(10) sigma_t`.

Output in `out/`:

- `points.csv`: `curve, method, x, y, sigma_x, sigma_y, u_px, v_px, sigma_u_px, sigma_v_px`;
- `provenance.json`: citation, DOI, source path and SHA-256, page, region,
  DPI, pixel origin, plot area, ticks, calibration references and residuals,
  method parameters, rejected marker components, the specification itself,
  tool and dependency versions;
- `overlay.png`: the crop at twice its size with one cross per point and the
  calibration references as red bars.

## Tables

```sh
python -m figure_data table --pdf paper.pdf --page 7 --region 50,400,550,520 \
    --strategy lines --header-rows 1 --factor "T_e=1000" --doi 10.xxxx/yyyy -o out/
```

`cells.csv` holds one line per cell: row, column, header name and unit, the
applied factor, the raw text, the value, the significant digits and decimals
as printed, the resolution (half a unit of the last digit), a printed
uncertainty (`1.234(5)`, `2.1 ± 0.3`) and the cell box in points. Numbers in
`1.2e-3`, `1.2 × 10⁻³` and `1.2×10^-3` notation are read. A power of ten in the
unit brackets of a header (`n (10^19 m^-3)`) is applied as a factor. One
outside brackets (`10^3 × σ`) is ambiguous and is not applied. The header
note says so, and `--factor` sets it. Use `--strategy text` for tables
without rules.

## Python

```python
from figure_data import Axis, Calibration, render_region, colour_mask, restrict, trace_line

raster = render_region("paper.pdf", 4, (60, 90, 300, 260), dpi=400)
cal = Calibration(Axis([(112.0, 0.0), (1270.5, 1.0)]),
                  Axis([(830.0, 1e-3), (95.0, 1.0)], "log"))
curve = trace_line(restrict(colour_mask(raster.rgb, "#1f77b4"), inset=3))
x, y, sx, sy = cal.to_data(curve.u, curve.v, curve.sigma_u, curve.sigma_v)
```

`digitize(spec, base, out_dir)` and `extract_table(pdf, page, region)` run the
full pipelines.

## Tests

```sh
cd tools/figure_data && python -m pytest -q tests
```

CTest registers them as `figure_data_tool` (label `apps`) when the Python
interpreter found by CMake has the dependencies. The tests draw figures with
known curves and a table PDF with matplotlib into a temporary directory:
two coloured lines on linear axes, two marker series on a log axis
calibrated from detected ticks, a vector PDF rendered at 250 dpi, tick
positions against the drawing transform, OCR of tick labels (skipped without
tesseract), printed-number parsing and table cells with their boxes. Every
recovered value lies within three stated standard uncertainties of the drawn
one.

## Limitations

- Axes parallel to the pixel grid only; rotated or skewed scans need a
  deskewed crop.
- Line tracing follows one branch per column: curves that cross, overlap or
  share a colour with other elements need `exclude` boxes or separate passes.
  Mixed colours at crossings leave gaps.
- Markers touching each other or a line of the same colour merge and are
  rejected (listed in the provenance), not split.
- Tick detection assumes a dark frame and ticks attached to it; OCR of
  exponent labels such as `10⁻³` is unreliable, so log axes need tick values.
- Tables need a text layer; scanned tables need OCR outside this tool.
