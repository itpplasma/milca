"""Axis calibration from reference points (pixel, value).

Each axis is a straight line in pixel space, ``p = a + b t`` with ``t = value``
(linear axis) or ``t = log10(value)`` (log axis). Values are exact and pixel
positions are noisy, so ``p`` is regressed on ``t``. The axes are assumed to
be aligned with the pixel grid: x depends only on ``u``, y only on ``v``.
"""

from __future__ import annotations

import math
from dataclasses import dataclass

import numpy as np


@dataclass
class Axis:
    """Calibrated axis.

    ``sigma_ref_px`` is the standard uncertainty of a reference pixel
    position (0.5 px for tick marks snapped to the pixel grid).
    """

    refs: list[tuple[float, float]]
    scale: str = "linear"
    sigma_ref_px: float = 0.5

    def __post_init__(self):
        if self.scale not in ("linear", "log"):
            raise ValueError(f"unknown axis scale {self.scale!r}")
        if len(self.refs) < 2:
            raise ValueError("an axis needs at least two reference points")
        p = np.array([r[0] for r in self.refs], float)
        v = np.array([r[1] for r in self.refs], float)
        if self.scale == "log" and np.any(v <= 0):
            raise ValueError("log axis reference values must be positive")
        t = np.log10(v) if self.scale == "log" else v
        if np.ptp(t) == 0:
            raise ValueError("axis reference values must differ")
        n = len(t)
        self._tbar = float(t.mean())
        self._stt = float(((t - self._tbar) ** 2).sum())
        b = float(((t - self._tbar) * (p - p.mean())).sum() / self._stt)
        a = float(p.mean() - b * self._tbar)
        self.a, self.b, self.n = a, b, n
        self.residuals_px = (p - (a + b * t)).tolist()
        self.rms_residual_px = (float(math.sqrt(sum(r * r for r in self.residuals_px) / (n - 2)))
                                if n > 2 else 0.0)
        self.sigma_fit_px = max(self.sigma_ref_px, self.rms_residual_px)

    def _t(self, value):
        value = np.asarray(value, float)
        return np.log10(value) if self.scale == "log" else value

    def to_pixel(self, value):
        return self.a + self.b * self._t(value)

    def to_value(self, pixel, sigma_px=0.0):
        """Value and standard uncertainty at ``pixel`` with pixel uncertainty
        ``sigma_px``. The calibration contributes the uncertainty of the fitted
        line at that point."""
        pixel = np.asarray(pixel, float)
        t = (pixel - self.a) / self.b
        line = self.sigma_fit_px ** 2 * (1.0 / self.n + (t - self._tbar) ** 2 / self._stt)
        sigma_t = np.sqrt(np.asarray(sigma_px, float) ** 2 + line) / abs(self.b)
        if self.scale == "log":
            value = 10.0 ** t
            return value, value * math.log(10.0) * sigma_t
        return t, sigma_t

    def record(self) -> dict:
        return {
            "scale": self.scale,
            "refs": [[float(p), float(v)] for p, v in self.refs],
            "pixel_of_t": {"a": self.a, "b": self.b,
                           "t": "log10(value)" if self.scale == "log" else "value"},
            "residuals_px": self.residuals_px,
            "rms_residual_px": self.rms_residual_px,
            "sigma_ref_px": self.sigma_ref_px,
            "sigma_fit_px": self.sigma_fit_px,
        }


@dataclass
class Calibration:
    x: Axis
    y: Axis

    def to_data(self, u, v, sigma_u=0.0, sigma_v=0.0):
        x, sx = self.x.to_value(u, sigma_u)
        y, sy = self.y.to_value(v, sigma_v)
        return x, y, sx, sy

    def to_pixels(self, x, y):
        return self.x.to_pixel(x), self.y.to_pixel(y)

    def record(self) -> dict:
        return {"x": self.x.record(), "y": self.y.record()}
