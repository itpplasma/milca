"""Printed numbers and column headers as they appear in published tables."""

from __future__ import annotations

import re
from dataclasses import asdict, dataclass

_TRANSLATE = str.maketrans({
    "\u2212": "-", "\u2013": "-", "\u2012": "-", "\u2010": "-", "\u2011": "-",
    "\u00d7": "x", "\u22c5": "x", "\u00b7": "x",
    "\u00a0": " ", "\u2009": " ", "\u202f": " ",
})
_SUPERSCRIPTS = "\u2070\u00b9\u00b2\u00b3\u2074\u2075\u2076\u2077\u2078\u2079"
_SUPER = str.maketrans(_SUPERSCRIPTS + "\u207b\u207a", "0123456789-+")
_SUPER_RUN = re.compile(f"[\u207b\u207a]?[{_SUPERSCRIPTS}]+")

_MANT = r"[+-]?(?:\d+(?:\.\d*)?|\.\d+)"
_NUMBER = re.compile(
    rf"^\s*(?P<mant>{_MANT})"
    r"(?:\((?P<concise>\d+)\))?"
    rf"(?:\s*(?:±|\+/-|\+-)\s*(?P<pm>{_MANT}))?"
    r"(?:\s*(?:[eE](?P<e>[+-]?\d+)"
    r"|x\s*10\s*\^?\s*\{?\s*(?P<p>[+-]?\s*\d+)\s*\}?))?"
    r"\s*(?P<rest>.*?)\s*$"
)
_POW10 = re.compile(r"(?:^|\s|x)\s*10\s*\^\s*\{?\s*([+-]?\s*\d+)\s*\}?")


def _normalise(text: str) -> str:
    s = _SUPER_RUN.sub(lambda m: "^" + m.group(0).translate(_SUPER), text)
    return s.translate(_TRANSLATE).strip()


@dataclass
class PrintedNumber:
    """A number with the precision it was printed with.

    ``resolution`` is half a unit of the last printed digit, ``uncertainty``
    an uncertainty printed with the number (``1.23(4)`` or ``1.23 +- 0.04``).
    Both are in the units of ``value``.
    """

    raw: str
    value: float
    significant_digits: int
    decimals: int
    exponent: int
    resolution: float
    uncertainty: float | None
    suffix: str

    def scaled(self, factor: float) -> "PrintedNumber":
        unc = None if self.uncertainty is None else self.uncertainty * abs(factor)
        return PrintedNumber(self.raw, self.value * factor, self.significant_digits,
                             self.decimals, self.exponent,
                             self.resolution * abs(factor), unc, self.suffix)

    def as_dict(self) -> dict:
        return asdict(self)


def _digits(mant: str) -> tuple[int, int]:
    m = mant.lstrip("+-")
    decimals = len(m.split(".", 1)[1]) if "." in m else 0
    sig = m.replace(".", "").lstrip("0")
    return max(len(sig), 1), decimals


def parse_number(text: str) -> PrintedNumber | None:
    """Parse ``1.23e-4``, ``1.23 x 10^-4``, ``1.234(5)``, ``2.1 +- 0.3``.

    Returns ``None`` when the text does not start with a number. Text after
    the number (a unit, a footnote mark) is kept in ``suffix``.
    """
    s = _normalise(text)
    m = _NUMBER.match(s)
    if not m:
        return None
    mant = m.group("mant")
    sig, decimals = _digits(mant)
    exp_txt = m.group("e") or m.group("p")
    exponent = int(exp_txt.replace(" ", "")) if exp_txt else 0
    scale = 10.0 ** exponent
    unit_last = 10.0 ** (-decimals) * scale
    unc = None
    if m.group("concise"):
        unc = int(m.group("concise")) * unit_last
    elif m.group("pm"):
        unc = abs(float(m.group("pm"))) * scale
    return PrintedNumber(raw=text, value=float(mant) * scale,
                         significant_digits=sig, decimals=decimals,
                         exponent=exponent, resolution=0.5 * unit_last,
                         uncertainty=unc, suffix=m.group("rest"))


@dataclass
class Header:
    """A column header split into name, unit and the factor that turns
    printed cell values into values in ``unit``."""

    raw: str
    name: str
    unit: str
    factor: float
    note: str


def parse_header(text: str) -> Header:
    """Split ``n (10^19 m^-3)`` into name ``n``, unit ``m^-3`` and factor 1e19.

    A power of ten inside the unit brackets is a unit prefix and is applied.
    A power of ten outside brackets (``10^3 x sigma``) is ambiguous between
    "values multiplied by" and "in units of"; it is reported in ``note`` and
    not applied, so the caller must set the factor explicitly.
    """
    s = _normalise(" ".join(text.split()))
    name, unit, factor, note = s, "", 1.0, ""
    m = re.match(r"^(.*?)\s*[\(\[](.*)[\)\]]\s*$", s)
    if m:
        name, unit = m.group(1).strip(), m.group(2).strip()
        p = _POW10.search(" " + unit)
        if p:
            factor = 10.0 ** int(p.group(1).replace(" ", ""))
            unit = _POW10.sub(" ", " " + unit).strip(" x")
    if _POW10.search(" " + name):
        note = "power of ten outside unit brackets: factor not applied"
    return Header(raw=text, name=name, unit=unit, factor=factor, note=note)
