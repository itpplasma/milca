"""Logarithmic ion temperature gradient of the critical gradient law against JET measurements.

    uv run --no-project --with numpy python -I jet_stiffness.py DATA_DIR

Normalised ion heat flux and R/L_Ti of JET L-mode discharges from the vector graphics of Fig. 1 of
Citrin et al., Nucl. Fusion 54, 023008 (2014), arXiv:1303.2217, after Mantica et al., Phys. Rev.
Lett. 107, 135004 (2011). The source of the preprint is downloaded and not stored in the repository.
Shear, q and T_e/T_i are the means of Table 2 there. The coefficients are the defaults of
profile_transport. The model gives R/L_Ti at the measured flux q_i/q_GB,

    q_i/q_GB = q^1.5 (stiffness (R/L - limit) + residual) R/L,
    limit = 4/3 (1 + T_i/T_e)(1 + 2 s/q).
"""

import io
import pathlib
import re
import sys
import tarfile
import urllib.request

import numpy as np

STIFFNESS, RESIDUAL = 1.2, 0.14
# Panel: origin and ends of the axes in the units of the figure, R/L from 0 to 10, flux at the top
PANELS = {
    0.33: dict(left=886, right=3167, bottom=3031, top=255, flux=50, s=0.63, q=1.70, te_ti=1.23),
    0.64: dict(left=3887, right=6168, bottom=3031, top=255, flux=180, s=1.40, q=3.13, te_ti=1.17),
}
SQUARE = re.compile(r"0 -48 -48 0 0 48 48 0 (\d+) (\d+) 5 MP")


def figure(data):
    target = data / "figure1.eps"
    if not target.exists():
        data.mkdir(parents=True, exist_ok=True)
        with urllib.request.urlopen("https://arxiv.org/e-print/1303.2217", timeout=60) as reply:
            archive = tarfile.open(fileobj=io.BytesIO(reply.read()))
        target.write_bytes(archive.extractfile("figure1.eps").read())
    return target.read_text(errors="replace").splitlines()


def points(lines):
    """{(rho, colour): {(R/L, flux)}}. c8 is blue, low rotation, c9 red, high rotation."""
    found, colour, square = {}, None, None

    def keep():
        if square is None:
            return
        for rho, p in PANELS.items():
            gradient = 10 * (square[0] - p["left"]) / (p["right"] - p["left"])
            flux = p["flux"] * (p["bottom"] - square[1]) / (p["bottom"] - p["top"])
            # The legend lies at small gradients
            if 2 < gradient < 10:
                found.setdefault((rho, colour), set()).add((round(gradient, 3), round(flux, 2)))

    # The colour of a marker stands behind its outline
    for line in lines:
        match = SQUARE.search(line)
        if match:
            keep()
            square = [int(v) + 24 for v in match.groups()]
        elif line.strip() in ("c8", "c9"):
            colour = line.strip()
    keep()
    return found


def model(flux, s, q, te_ti):
    limit = 4 / 3 * (1 + 1 / te_ti) * (1 + 2 * s / q)
    scaled = flux / q**1.5
    half = (limit - RESIDUAL / STIFFNESS) / 2
    # Below the threshold only the residual conducts
    above = half + np.sqrt(half**2 + scaled / STIFFNESS)
    return limit, np.where(above > limit, above, np.minimum(limit, scaled / RESIDUAL))


def main():
    found = points(figure(pathlib.Path(sys.argv[1])))
    print("rho   rotation  points  limit   measured R/L_Ti      model/measured")
    print("                                median  range        median  range")
    pooled = []
    for (rho, colour), values in sorted(found.items()):
        values = np.array(sorted(values))
        p = PANELS[rho]
        limit, ours = model(values[:, 1], p["s"], p["q"], p["te_ti"])
        ratio = ours / values[:, 0]
        pooled.extend(ratio)
        print(f"{rho}  {'low ' if colour == 'c8' else 'high'}      {len(values):3}     {limit:.2f}"
              f"    {np.median(values[:, 0]):.2f}    {values[:, 0].min():.2f}-{values[:, 0].max():.2f}"
              f"    {np.median(ratio):.2f}    {ratio.min():.2f}-{ratio.max():.2f}")
    print(f"all: median {np.median(pooled):.2f}, root mean square of the logarithm "
          f"{np.sqrt(np.mean(np.log(pooled) ** 2)):.2f}, {len(pooled)} points")


if __name__ == "__main__":
    main()
