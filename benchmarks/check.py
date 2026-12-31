"""Time QS on 16 overlapping AirPassengers windows replicated 512 times."""
import hashlib
import io
import json
import platform
import statistics
import subprocess
import time
from pathlib import Path

import numpy as np
import scipy
from scipy.special import chdtrc

here = Path(__file__).resolve().parent
data = (here / "air.csv").read_bytes()
air = np.loadtxt(io.BytesIO(data))
assert air.shape == (144,)
rows = np.tile(np.lib.stride_tricks.sliding_window_view(np.diff(air), 128), (512, 1))
n = rows.shape[1]


def compute():
    y = rows - rows.mean(axis=1, keepdims=True)
    energy = np.einsum("ij,ij->i", y, y)

    def rho(k):
        return np.einsum("ij,ij->i", y[:, k:], y[:, :-k]) / energy

    a, b = rho(12), np.maximum(0, rho(24))
    q = np.where(a < 0, 0, n * (n + 2) * (a*a/(n-12) + b*b/(n-24)))
    return q, chdtrc(2, q)


def receipt(times, q, p):
    np.testing.assert_array_equal(q, expected)
    np.testing.assert_allclose(p, probability, rtol=1e-12, atol=0)
    return dict(ns=times, median_ns=statistics.median(times),
                qs_sum=float(q.sum()), qs_sha256=hashlib.sha256(q.astype("<f8").tobytes()).hexdigest())


def native(name):
    lines = subprocess.check_output(["target/release/" + name], input=data).splitlines()
    times = list(map(int, lines[:9]))
    q, p = np.loadtxt(lines[9:]).T
    return receipt(times, q, p)


def version(*args):
    return subprocess.check_output(args, text=True).splitlines()[0]


times = []
for i in range(12):
    t = time.perf_counter_ns()
    expected, probability = compute()
    elapsed = time.perf_counter_ns() - t
    if i >= 3:
        times.append(elapsed)
runs = {"rust": native("bench"), "clang": native("reference"),
        "numpy_scipy": receipt(times, expected, probability)}
for run in runs.values():
    run["speedup_rust"] = run["median_ns"] / runs["rust"]["median_ns"]
fits = {}
for line in subprocess.check_output(["target/release/bench", "fit"], text=True).splitlines():
    method, ns, checksum = line.split()
    entry = fits.setdefault(method, dict(ns=[], adjusted_sum=float(checksum)))
    assert entry["adjusted_sum"] == float(checksum)
    entry["ns"].append(int(ns))
assert set(fits) == {"X11", "Seats"}
for fit in fits.values():
    assert len(fit["ns"]) == 9
    fit["median_ns"] = statistics.median(fit["ns"])
    print("Rust fit", fit["median_ns"], fit["adjusted_sum"])
report = dict(rust_fits=fits, kernel="QS and chi-square(2) survival", rows=len(rows), length=n,
              unique_windows=16, warmups=3, runs=runs, host=platform.platform(),
              cpu=version("sysctl", "-n", "machdep.cpu.brand_string") if platform.system()=="Darwin" else platform.machine(),
              rustc=version("rustc","-V"), clang=version("clang","--version"),
              python=platform.python_version(), numpy=np.__version__, scipy=scipy.__version__,
              input_sha256=hashlib.sha256(data).hexdigest())
(here / "results.json").write_text(json.dumps(report, indent=2) + "\n")
for key, run in runs.items():
    print(key, run["median_ns"], run["speedup_rust"], run["qs_sum"])
