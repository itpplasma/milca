"""Rewrite a six-column Boozer .bc file whose surfaces list different
(m, n) sets with the union of the modes on every surface, missing
harmonics set to zero, as the MILCA reader requires.

Usage: python uniform_bc.py IN.bc OUT.bc
"""
import sys


def is_surface_header(line):
    return line.split()[0:1] == ["s"]


def read(lines):
    i = 0
    while not is_surface_header(lines[i]):
        i += 1
    head, surfaces = lines[:i], []
    while i < len(lines):
        block = lines[i:i + 4]
        i += 4
        modes = {}
        while i < len(lines) and not is_surface_header(lines[i]):
            f = lines[i].split()
            if len(f) == 6:
                modes[(int(f[0]), int(f[1]))] = f[2:]
            i += 1
        surfaces.append((block, modes))
    return head, surfaces


def main(src, dst):
    with open(src) as fh:
        head, surfaces = read(fh.read().splitlines())
    union = sorted({k for _, modes in surfaces for k in modes})
    zero = ["0.0"] * 4
    with open(dst, "w") as fh:
        fh.writelines(line + "\n" for line in head)
        for block, modes in surfaces:
            fh.writelines(line + "\n" for line in block)
            for m, n in union:
                values = "  ".join(modes.get((m, n), zero))
                fh.write(f"{m:5d}{n:5d}  {values}\n")


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
