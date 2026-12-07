#!/usr/bin/env python3
"""Figures of docs/resonant-boundary-certificate.md from the benchmark outputs."""
import argparse
import csv
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

BLUE, ORANGE, GREEN, GREY = "#1f5fa8", "#d1670b", "#2f8f4e", "#666666"


def table(path):
    with open(path) as stream:
        rows = list(csv.DictReader(stream))

    def column(name):
        values = []
        for r in rows:
            text = r[name].strip()
            values.append({"T": 1.0, "F": 0.0}.get(text, float(text) if text else np.nan))
        return np.array(values)

    return column


def positive(a):
    return np.where(a > 0, a, np.nan)


def single_harmonic(path, output):
    col = table(path)
    h = col("h")
    fig, ax = plt.subplots(figsize=(5.6, 3.8), constrained_layout=True)
    ax.loglog(h, col("residual"), "-", color=GREY, label=r"residual $\|F(0)\|$")
    ax.loglog(h, positive(col("error")), "o-", color=BLUE, label="exact displacement")
    ax.loglog(h, positive(col("radius")), "s--", color=GREEN, mfc="none", label=r"proved radius, $h\leq 1/4$")
    ax.loglog(h, positive(col("classical_radius")), "^:", color=ORANGE, mfc="none",
              label=r"Kantorovich radius, $h\leq 1/2$")
    ax.axvspan(np.pi**2 / 16, h.max() * 1.3, color="0.88", lw=0)
    ax.text(0.72, 2.2e-3, "no surface", rotation=90, va="center", fontsize=9)
    ax.set_xlim(h.min() / 1.3, h.max() * 1.3)
    ax.set_xlabel(r"$h=m^2\iota'\varepsilon/(m\iota_0-n)^2$")
    ax.set_ylabel(r"Wiener norm (flux units)")
    ax.legend(frameon=False, fontsize=8)
    fig.savefig(output, dpi=200)


def several_harmonics(path, output):
    col = table(path)
    delta = col("delta")
    fig, ax = plt.subplots(figsize=(5.6, 3.8), constrained_layout=True)
    ax.loglog(delta, col("residual"), "-", color=GREY, label="residual on the fine mode set")
    surface = col("trace_defect") < 1e-4
    ax.loglog(delta[surface], col("error")[surface], "o-", color=BLUE, label="displacement from the traced surface")
    ax.loglog(delta, col("eta"), "x", color=ORANGE, label=r"Newton correction $\eta$")
    ax.loglog(delta, col("radius"), "s--", color=GREEN, mfc="none", label=r"proved radius, $h\leq 1/4$")
    ax.axvspan(delta.min() / 1.2, delta[~surface].max() * 1.15, color="0.88", lw=0)
    ax.text(delta.min(), 2.5e-3, "no surface found", fontsize=9)
    ax.set_ylim(3e-4, 3e-2)
    ax.set_xlim(delta.min() / 1.2, delta.max() * 1.2)
    ax.set_xlabel(r"$|5\iota_0-2|$")
    ax.set_ylabel("Wiener norm (flux units)")
    ax.legend(frameon=False, fontsize=8, loc="upper right")
    fig.savefig(output, dpi=200)


def boundary(path, output):
    data = np.load(path)
    cases = sorted({key.rsplit(":", 1)[0] for key in data.files}, key=lambda c: (len(c), c))
    fig, (left, right) = plt.subplots(1, 2, figsize=(8.2, 3.8), constrained_layout=True)
    rms = lambda a: np.sqrt((a**2).mean())
    labels, normal_field, measured, estimated = [], [], [], []
    for case, color in zip(cases, (BLUE, ORANGE, GREEN)):
        d, w = 1e3 * data[case + ":distance"], 1e3 * data[case + ":w"]
        label = Path(case).stem
        left.plot(d.ravel()[::7], w.ravel()[::7], ".", ms=2, color=color, label=label)
        labels.append(label)
        normal_field.append(rms(data[case + ":normal_field"]))
        measured.append(rms(d))
        estimated.append(rms(w))
    span = [-3.5, 3.5]
    left.plot(span, span, "-", color="0.5", lw=0.8)
    left.set_xlabel("measured normal distance to the traced surface (mm)")
    left.set_ylabel("estimate from the coil field (mm)")
    left.legend(frameon=False, fontsize=8, markerscale=4)
    x = np.arange(len(cases))
    right.bar(x - 0.27, measured, 0.27, color=BLUE, label="measured distance, rms (mm)")
    right.bar(x, estimated, 0.27, color=GREEN, label="estimate, rms (mm)")
    right.bar(x + 0.27, 1e3 * np.array(normal_field), 0.27, color=GREY, label=r"$10^3\,|B\cdot n|/|B|$, rms")
    right.set_xticks(x, labels, fontsize=8)
    right.legend(frameon=False, fontsize=8)
    fig.savefig(output, dpi=200)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--single", help="CSV of test_resonant_surface_certificate")
    parser.add_argument("--several", help="CSV of field_line_toy.py")
    parser.add_argument("--boundary", help="npz of displacement_estimate.py")
    parser.add_argument("--output", type=Path, default=Path("."))
    args = parser.parse_args()
    if args.single:
        single_harmonic(args.single, args.output / "resonant-single-harmonic.png")
    if args.several:
        several_harmonics(args.several, args.output / "resonant-several-harmonics.png")
    if args.boundary:
        boundary(args.boundary, args.output / "resonant-boundary-estimate.png")


if __name__ == "__main__":
    main()
