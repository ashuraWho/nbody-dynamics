"""Strong scaling on a fixed problem. Redirect standard output to a new CSV."""

import csv
import os
from pathlib import Path
import subprocess
import sys
import time

import numpy as np


def measure():
    root = Path(__file__).resolve().parent
    exe = root / "build/nbody-omp"
    if not exe.exists():
        raise SystemExit("Build the OpenMP executable first")
    rng = np.random.default_rng(2026)
    count = 768
    x = rng.uniform(-1, 1, (count, 3))
    v = rng.normal(0, 0.15, (count, 3))
    path = root / "build/cloud.dat"
    np.savetxt(path, np.column_stack([np.full(count, 1 / count), x, v]))
    first = None
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow(["repeat", "threads", "seconds"])
    for repeat in range(6):
        for threads in rng.permutation([1, 2, 4]):
            env = dict(os.environ, OMP_NUM_THREADS=str(threads), OMP_DYNAMIC="FALSE")
            start = time.perf_counter()
            result = subprocess.check_output(
                [exe, path, "0.0005", "128", "0.02", "128"], env=env
            )
            elapsed = time.perf_counter() - start
            if first is None:
                first = result
            if first != result:
                raise RuntimeError("Thread count changed the output")
            if repeat:
                out.writerow([repeat, threads, f"{elapsed:.6f}"])


if __name__ == "__main__":
    measure()
