"""Synthetic figures with known curves; their pixel geometry comes from the
matplotlib transforms that drew them."""

import os
import sys
from pathlib import Path

import numpy as np
import pytest

os.environ.setdefault("MPLBACKEND", "Agg")
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

matplotlib = pytest.importorskip("matplotlib")
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

DPI = 100


class Figure:
    """A saved synthetic figure and the map from data to raster pixels."""

    def __init__(self, fig, ax, path):
        fig.canvas.draw()
        self.height = fig.canvas.get_width_height()[1]
        self.trans = ax.transData
        self.path = path
        fig.savefig(path, dpi=DPI)
        plt.close(fig)

    def pixel(self, x, y):
        # Display coordinates have pixel edges at integers and y upwards.
        d = self.trans.transform(np.column_stack([np.ravel(x), np.ravel(y)]))
        return d[:, 0] - 0.5, self.height - d[:, 1] - 0.5

    def refs(self, xs, ys):
        u, _ = self.pixel(xs, np.full(len(xs), ys[0]))
        _, v = self.pixel(np.full(len(ys), xs[0]), ys)
        return [[float(a), float(b)] for a, b in zip(u, xs)], \
               [[float(a), float(b)] for a, b in zip(v, ys)]


def f_blue(x):
    return 2.0 + np.sin(x)


def f_orange(x):
    return 0.05 * x ** 2 + 0.3


@pytest.fixture
def two_lines(tmp_path):
    fig, ax = plt.subplots(figsize=(6.4, 4.8))
    x = np.linspace(0, 10, 2001)
    ax.plot(x, f_blue(x), color="#1f77b4", lw=1.5)
    ax.plot(x, f_orange(x), color="#ff7f0e", lw=1.5)
    ax.set_xlim(-0.5, 10.5)
    ax.set_ylim(0, 6)
    return Figure(fig, ax, tmp_path / "lines.png")


def f_decay(x):
    return 3.0 * np.exp(-0.8 * x)


X_MARKERS = np.arange(0.5, 8.0, 0.5)


@pytest.fixture
def log_markers(tmp_path):
    fig, ax = plt.subplots(figsize=(6.4, 4.8))
    ax.semilogy(X_MARKERS, f_decay(X_MARKERS), "o", color="black", ms=5)
    ax.semilogy(X_MARKERS, 0.5 * f_decay(X_MARKERS), "s", color="#d62728", ms=5)
    ax.set_xlim(0, 8)
    ax.set_ylim(1e-3, 10)
    return Figure(fig, ax, tmp_path / "log.png")
