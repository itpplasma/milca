"""Heat flux of the tubes in both codes, <Q.grad x> over n T v_t (rho/a)^2.

usage: python3 -I heat_flux.py TUBES.csv RUN_FOLDER T_AVERAGE

Mean of <|grad x|> Q_i of TUBE.q.dat over t >= T_AVERAGE with its standard error from the integrated autocorrelation
time, and the share of the free energy made over that time that its parts in TUBE.balance.dat leave open.
"""
import csv
import math
import pathlib
import sys


def rows(path):
    table = []
    for line in path.read_text().splitlines():
        try:
            table.append([float(x) for x in line.split()])
        except ValueError:
            continue  # the input at the head of the file
    return [r for r in table if len(r) > 3]


def mean_and_error(x):
    n, mean = len(x), sum(x) / len(x)
    d = [v - mean for v in x]
    variance, tau = sum(v * v for v in d) / n, 0.5
    for lag in range(1, n // 2):
        tau += sum(d[i] * d[i + lag] for i in range(n - lag)) / (n - lag) / variance
        if lag > 5 * tau:
            break
    return mean, math.sqrt(2 * tau * variance / n)


folder, start = pathlib.Path(sys.argv[2]), float(sys.argv[3])
print("tube,class,tprim,fprim,Q_gx,Q,error,ratio,open_share")
squares = []
for t in csv.DictReader(open(sys.argv[1])):
    path = folder / f"{t['tube']}.q.dat"
    if not path.exists():
        continue
    q, error = mean_and_error([float(t["mean_grad_x"]) * r[2] for r in rows(path) if r[0] >= start])
    b = [r for r in rows(folder / f"{t['tube']}.balance.dat") if r[0] >= start]
    made = sum((x[0] - y[0]) * (x[2] + y[2]) / 2 for x, y in zip(b[1:], b))
    put_in = sum((x[0] - y[0]) * (x[3] + y[3]) / 2 for x, y in zip(b[1:], b))
    share = (b[-1][1] - b[0][1] - made) / put_in
    ratio = q / float(t["Q_gx"])
    squares.append(math.log(ratio) ** 2)
    print(f"{t['tube']},{t['class']},{t['tprim']},{t['fprim']},{t['Q_gx']},{q:.4g},{error:.2g},{ratio:.3f},{share:.1e}")
if squares:
    print(f"# rms factor {math.exp(math.sqrt(sum(squares) / len(squares))):.3f} over {len(squares)} tubes")
