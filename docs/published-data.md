# Published values as benchmark references

A benchmark may compare with a number printed in a paper, read from a table
or digitised from a figure, when the data behind the paper are not available.
Such a value is a reference with an uncertainty, not exact data.
[tools/figure_data](../tools/figure_data/README.md) produces these values
reproducibly.

## Rules

1. A published value enters a benchmark with its standard uncertainty `σ`.
   Table values carry at least the resolution of the printed digits (half a
   unit of the last digit) and any uncertainty printed with them. Digitised
   values carry the pixel and calibration uncertainty from the tool.
2. Every value carries its provenance record: citation and DOI, SHA-256 of
   the PDF, page, region, render resolution, calibration references and
   residuals, method, parameters and tool version. The PDF itself stays
   outside the repository.
3. The overlay of the extracted points on the original raster is checked by
   eye before a digitised value enters a benchmark. Missing points, points on
   the wrong curve, on a legend or on a grid line are fixed in the
   specification, not in the CSV.
4. A comparison passes when `|q_MILCA - q_pub| ≤ k sqrt(σ_pub^2 + σ_MILCA^2)`
   with `k` stated in the benchmark (`k = 3` unless the case says otherwise),
   where `σ_MILCA` is MILCA's own error estimate.
5. The specification JSON, the CSV and the provenance record are text and may
   be committed with the benchmark. Rendered crops, overlays and the paper's
   PDF are not committed.

## Workflow

1. Render the figure region and read approximate pixel positions:
   `python -m figure_data render --pdf paper.pdf --page 4 --region x0,top,x1,bottom --dpi 400 -o fig.png`.
2. Find the frame and the ticks: `python -m figure_data ticks ...`.
3. Write the specification: axes from tick values or reference points,
   one entry per curve (`line`, `markers` or `manual`).
4. Run `python -m figure_data digitize spec.json -o out/` and inspect
   `out/overlay.png`.
5. Commit `spec.json`, `out/points.csv` and `out/provenance.json` with the
   benchmark that uses them.

Excerpt of the output for the synthetic log-axis test figure, with black
markers at `y = 3 exp(-0.8 x)` and the y axis calibrated from five detected
ticks (numbers rounded):

```json
{
  "citation": "synthetic test figure",
  "source": {"kind": "image", "sha256": "89af6d9c…", "pixel_origin": [0, 0]},
  "calibration": {"y": {"scale": "log",
                        "refs": [[427.0, 0.001], [335.0, 0.01], [242.0, 0.1], [150.0, 1.0], [58.0, 10.0]],
                        "residuals_px": [0.0, 0.3, -0.4, -0.1, 0.2], "sigma_fit_px": 0.5}},
  "curves": [{"name": "black", "method": "markers", "points": 15}]
}
```

```text
curve,method,x,y,sigma_x,sigma_y,u_px,v_px,sigma_u_px,sigma_v_px
black,markers,0.5,2.015774917,0.009248835521,0.02943141756,111,122,0.5,0.5
```

The drawn value at `x = 0.5` is `3 exp(-0.4) = 2.0110`, 0.16 `sigma_y` below
the digitised one.
