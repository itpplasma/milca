"""Reader of the ASCII files of the ITPA profile database PR08."""

import re

import numpy as np

NUMBER = re.compile(r"[-+]?\d+\.\d*(?:[EeDd][-+]?\d+)?")


def read_2d(path):
    """Signals {name: (rho, time, values[time, rho])} of a file ..._2d.dat."""
    signals = {}
    lines = path.read_text(errors="replace").splitlines()
    starts = [i for i, line in enumerate(lines) if "-SHOT #-" in line] + [len(lines) + 1]
    for begin, end in zip(starts, starts[1:]):
        block = lines[begin : end - 1]
        at = {key: i for i, line in enumerate(block) for key in ("DEPENDENT VARIABLE LABEL",
              "OF X PTS", "OF Y PTS") if key in line and "IN" + key not in line}
        name = block[at["DEPENDENT VARIABLE LABEL"]].split()[0]
        nx, ny = (int(block[at[key]].split()[0]) for key in ("OF X PTS", "OF Y PTS"))
        numbers = [float(x.replace("D", "E")) for line in block[at["OF Y PTS"] + 1 :]
                   for x in NUMBER.findall(line)]
        if len(numbers) < nx + ny + nx * ny:
            continue
        x, y = np.array(numbers[:nx]), np.array(numbers[nx : nx + ny])
        signals[name] = x, y, np.array(numbers[nx + ny : nx + ny + nx * ny]).reshape(ny, nx)
    return signals
