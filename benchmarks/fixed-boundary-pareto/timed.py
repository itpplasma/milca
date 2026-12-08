"""Run a command, record wall time, exit status and peak resident memory.

A run that ends successfully in less than REPEAT_BELOW seconds (environment,
default 60) is repeated twice more, because short runs on shared nodes
scatter by up to a factor of five, and the minimum wall time is kept. The
peak is the largest resident set of any process of the command tree
(getrusage of the waited children), not a polled sample.

Usage: python timed.py RESULT.json LOG -- CMD [ARGS...]"""
import json
import os
import resource
import subprocess
import sys
import time

result, log = sys.argv[1], sys.argv[2]
cmd = sys.argv[sys.argv.index("--") + 1:]
repeat_below = float(os.environ.get("REPEAT_BELOW", "60"))
walls, code = [], None
for attempt in range(3):
    t0 = time.perf_counter()
    with open(log, "w") as f:
        code = subprocess.call(cmd, stdout=f, stderr=subprocess.STDOUT)
    walls.append(time.perf_counter() - t0)
    if code != 0 or walls[-1] >= repeat_below:
        break
peak_kib = resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss
record = {"exit": code, "walls_s": walls, "wall_s": min(walls), "peak_rss_MiB": peak_kib / 1024,
          "command": cmd, "host": os.uname().nodename,
          "threads": int(os.environ.get("OMP_NUM_THREADS", "0"))}
with open(result, "w") as f:
    json.dump(record, f, indent=1)
sys.exit(code)
