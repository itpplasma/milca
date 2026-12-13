#!/usr/bin/env python3
"""G-EQDSK with F^2 -> F^2 + C, so that q(axis) becomes Q0.

F F' and p' are unchanged, so the flux map is still a Grad-Shafranov
solution, and q(psi) = F(psi)/(2 pi) oint dl/(R^2 B_p) scales with F on every
surface: q_new = q sqrt(1 + C/F^2), C = F_axis^2 ((Q0/q_axis)^2 - 1).
q_axis is read from the file's q profile, or given as a third argument.

Usage: bateman_geqdsk.py in.geqdsk Q0 out.geqdsk [q_axis]
"""
import math
import sys


def read_numbers(lines, start, count):
    vals, i = [], start
    while len(vals) < count:
        line = lines[i].rstrip("\n")
        vals += [float(line[k:k + 16]) for k in range(0, len(line), 16) if line[k:k + 16].strip()]
        i += 1
    return vals, i


def main():
    src, q0new, dst = sys.argv[1], float(sys.argv[2]), sys.argv[3]
    lines = open(src).read().splitlines(True)
    nw = int(lines[0][52:56])
    nh = int(lines[0][56:60])
    _, i = read_numbers(lines, 1, 20)
    first = i
    fpol, i = read_numbers(lines, i, nw)
    pres, i = read_numbers(lines, i, nw)
    ffp, i = read_numbers(lines, i, nw)
    pp, i = read_numbers(lines, i, nw)
    psi, i = read_numbers(lines, i, nw * nh)
    qpsi, i = read_numbers(lines, i, nw)
    q_axis = float(sys.argv[4]) if len(sys.argv) > 4 else abs(qpsi[0])
    c = fpol[0] ** 2 * ((q0new / q_axis) ** 2 - 1)
    if any(f * f + c <= 0 for f in fpol):
        sys.exit("F^2 + C <= 0")
    fnew = [math.copysign(math.sqrt(f * f + c), f) for f in fpol]
    qnew = [q * math.sqrt(1 + c / (f * f)) for q, f in zip(qpsi, fpol)]

    def block(values):
        return "".join(
            "".join(f"{v:16.9e}" for v in values[k:k + 5]) + "\n" for k in range(0, len(values), 5))

    out = lines[:first] + [block(fnew), block(pres), block(ffp), block(pp), block(psi),
                           block(qnew)] + lines[i:]
    open(dst, "w").write("".join(out))


if __name__ == "__main__":
    main()
