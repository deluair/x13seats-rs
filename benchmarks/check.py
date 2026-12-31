"""Same-host STL panel timings and independent numerical checks."""

import argparse
import csv
import gzip
import hashlib
import io
import json
import math
import os
import platform
import shutil
import statistics
import subprocess
import tempfile
import time
from datetime import UTC, datetime
from pathlib import Path

import numpy as np
import scipy
import statsmodels
from statsmodels.api import OLS
from statsmodels.tsa.seasonal import STL

HERE = Path(__file__).resolve().parent
FED = Path("data/FEDFUNDS.csv")
PANEL = Path("data/ff49_daily_2000_2026.csv.gz")
CLI = "target/release/x13seats"
TOL = 1e-10
WARMUPS = 2
RUNS = 9


def sha(data):
    return hashlib.sha256(data).hexdigest()


def compare(actual, expected):
    if actual.shape != expected.shape or not np.isfinite(actual).all():
        raise ValueError("shape mismatch or nonfinite output")
    error = float(np.abs(actual - expected).max())
    if not error <= TOL:
        raise ValueError(f"absolute difference {error} exceeds {TOL}")
    return error


def inputs():
    raw = gzip.decompress(PANEL.read_bytes())
    hashes = {p.name: sha(p.read_bytes()) for p in (FED, PANEL)}
    hashes[PANEL.stem] = sha(raw)
    manifest = Path("data/MANIFEST.md").read_text()
    if not all(digest in manifest for digest in hashes.values()):
        raise ValueError("input hash missing from manifest")
    panel = np.loadtxt(io.BytesIO(raw), delimiter=",", skiprows=1)
    if panel.shape != (6748, 50) or not np.all(np.diff(panel[:, 0]) > 0):
        raise ValueError("unexpected portfolio dimensions or dates")
    x = np.ascontiguousarray(panel[:, 1:].T, dtype="<f8")
    if not np.isfinite(x).all() or np.isin(x, [-0.9999, -9.99]).any():
        raise ValueError("portfolio missing value")
    return x, hashes


def native(name, data):
    result = subprocess.check_output(["target/release/" + name], input=data)
    ns = np.frombuffer(result, "<u8", count=RUNS).tolist()
    return ns, np.frombuffer(result, "<f8", offset=8 * RUNS).reshape(49, 3, 6748)


def python_panel(panel):
    times = []
    for run in range(WARMUPS + RUNS):
        t = time.perf_counter_ns()
        fits = [
            STL(y, period=5, seasonal=7, robust=False).fit(inner_iter=5, outer_iter=0)
            for y in panel
        ]
        elapsed = time.perf_counter_ns() - t
        if run >= WARMUPS:
            times.append(elapsed)
        if run < WARMUPS + RUNS - 1:
            del fits
    return times, np.array([(f.seasonal, f.trend, f.resid) for f in fits])


def timing(ns):
    if len(ns) != RUNS or min(ns) <= 0:
        raise ValueError("invalid timing sample")
    return {"ns": ns, "median_ms": statistics.median(ns) / 1e6}


def panel_results(panel):
    data = panel.tobytes()
    rust_ns, rust = native("bench", data)
    results = {}
    sums = np.array([math.fsum(z.flat) for z in rust.transpose(1, 0, 2)])
    for name, (ns, values) in [
        ("Rust", (rust_ns, rust)),
        ("Clang C", native("reference", data)),
        ("Python statsmodels", python_panel(panel)),
    ]:
        checksum = np.array([math.fsum(z.flat) for z in values.transpose(1, 0, 2)])
        results[name] = dict(
            **timing(ns),
            speedup_rust=statistics.median(ns) / statistics.median(rust_ns),
            component_sums=checksum.tolist(),
            output_sha256=sha(values.astype("<f8").tobytes()),
            max_abs_sum_diff=compare(checksum, sums),
            max_abs_diff=compare(values, rust),
            reconstruction=compare(values.sum(axis=1), panel),
        )
        print(
            name,
            results[name]["median_ms"],
            "ms",
            results[name]["max_abs_diff"],
            flush=True,
        )
    compare(
        np.array(results["Clang C"]["component_sums"]),
        np.array(results["Python statsmodels"]["component_sums"]),
    )
    return results


def cli(method, *opts, path=FED):
    return subprocess.check_output(
        [
            CLI,
            method,
            "12",
            "1954",
            "7",
            "--input",
            path,
            "FEDFUNDS",
            "--date",
            "observation_date",
            *opts,
        ]
    )


def rank_check(y, years):
    # The second lag column duplicates the first to exercise minimum-norm fits.
    x = np.column_stack([np.ones(len(y) - 1), y[:-1], y[:-1]])
    pinv = np.linalg.pinv(x)
    beta = pinv @ y[1:]
    residuals = y[1:] - x @ beta
    observed = np.loadtxt(
        io.BytesIO(subprocess.check_output(["target/release/bench", "rank"]))
    )
    errors = {}
    groups = np.unique(years[1:])
    for row, exponent in zip(observed, (-0.5, -1.0), strict=True):
        if row[0] != np.linalg.matrix_rank(x):
            raise ValueError("rank mismatch")
        cov = np.zeros((3, 3))
        for group in groups:
            mask = years[1:] == group
            a = pinv[:, mask]
            w, v = np.linalg.eigh(np.eye(mask.sum()) - x[mask] @ a)
            score = a @ v @ ((w**exponent) * (v.T @ residuals[mask]))
            cov += np.outer(score, score)
        if exponent == -1.0:
            cov *= (len(groups) - 1) / len(groups)
        expected = np.r_[beta, cov[0, 0], cov[0, 1], cov[1, 1]]
        errors["crv2" if exponent == -0.5 else "crv3"] = compare(row[1:], expected)
    return errors


def monthly():
    with FED.open() as f:
        records = list(csv.DictReader(f))
    y = np.array([float(row["FEDFUNDS"]) for row in records])
    dates = [row["observation_date"] for row in records]
    if len(y) != 869 or dates[-1] != "2026-11-01":
        raise ValueError("unexpected FEDFUNDS sample")
    rust = cli("stl", "--robust")
    z = np.loadtxt(io.BytesIO(rust), delimiter=",", skiprows=1, usecols=(2, 3, 4, 5)).T
    ref = STL(y, period=12, robust=True).fit()
    errors = compare(z, np.array([ref.seasonal, ref.trend, ref.resid, ref.weights]))
    with tempfile.TemporaryDirectory() as folder:
        path = Path(folder, "series.json")
        path.write_text(
            json.dumps(
                [
                    {"observation_date": d, "FEDFUNDS": float(v)}
                    for d, v in zip(dates, y)
                ]
            )
        )
        if cli("stl", "--robust", path=path) != rust:
            raise ValueError("CSV and JSON disagree")
    indices = np.array([int(d[5:7]) - 1 for d in dates])
    years = np.array([int(d[:4]) for d in dates])
    model = OLS(y, np.eye(12)[indices]).fit()
    se_errors = {}
    for kind in (
        "classical",
        "hc0",
        "hc1",
        "hc2",
        "hc3",
        "hac:12",
        "crv1",
        "crv2",
        "crv3",
        "bootstrap",
    ):
        means, se = np.loadtxt(
            io.BytesIO(cli("means", "--se", kind)),
            delimiter=",",
            skiprows=1,
            usecols=(1, 2),
        ).T
        compare(means, model.params)
        if kind == "classical":
            expected = model.bse
        elif kind.startswith("hc"):
            expected = model.get_robustcov_results(cov_type=kind.upper()).bse
        elif kind.startswith("hac"):
            expected = model.get_robustcov_results(cov_type="HAC", maxlags=12).bse
        elif kind == "crv1":
            expected = model.get_robustcov_results(cov_type="cluster", groups=years).bse
        elif kind in ("crv2", "crv3"):
            # At most one observation per month per year makes H_gg diagonal.
            expected = getattr(model, "HC" + kind[-1] + "_se")
            if kind == "crv3":
                groups = len(set(years))
                expected = expected * math.sqrt((groups - 1) / groups)
        else:
            if not np.all(np.isfinite(se) & (se > 0)):
                raise ValueError("invalid bootstrap standard errors")
            continue
        se_errors[kind] = compare(se, expected)
    return {
        "months": len(y),
        "first": dates[0],
        "last": dates[-1],
        "mean": math.fsum(y) / len(y),
        "minimum": float(y.min()),
        "min_date": dates[y.argmin()],
        "maximum": float(y.max()),
        "max_date": dates[y.argmax()],
        "last_rate": float(y[-1]),
        "last_robust_adjusted": float(y[-1] - z[0, -1]),
        "robust_stl_max_abs_diff": errors,
        "standard_error_max_abs_diff": se_errors,
        "aliased_regression_max_abs_diff": rank_check(y, years),
    }


def adjustments():
    fits = {}
    output = subprocess.check_output(["target/release/bench", "fit"], text=True)
    for line in output.splitlines():
        name, ns, total, outliers, warnings, last, q = line.split()
        values = {
            "adjusted_sum": float(total),
            "last_adjusted": float(last),
            "outliers": int(outliers),
            "warnings": int(warnings),
            "q": None if q == "NA" else float(q),
        }
        fit = fits.setdefault(name, dict(ns=[], **values))
        if any(fit[k] != v for k, v in values.items()):
            raise ValueError("inconsistent fit across repetitions")
        fit["ns"].append(int(ns))
    if set(fits) != {"X11", "Seats"}:
        raise ValueError("missing adjustment")
    for fit in fits.values():
        fit.update(timing(fit["ns"]))
    return fits


def version(*cmd):
    return subprocess.check_output(cmd, text=True).splitlines()[0]


def host():
    info = {
        "platform": platform.platform(),
        "logical_cpus": os.cpu_count(),
        "cpu": platform.processor() or platform.machine(),
        "rustc": version("rustc", "-V"),
        "clang": version("clang", "--version"),
        "cflags": os.environ["CFLAGS"],
        "rustflags": os.environ["RUSTFLAGS"],
        "python": platform.python_version(),
        "numpy": np.__version__,
        "scipy": scipy.__version__,
        "statsmodels": statsmodels.__version__,
        "Rscript": version("Rscript", "--version") if shutil.which("Rscript") else None,
    }
    if platform.system() == "Darwin":
        info.update(
            cpu=version("sysctl", "-n", "machdep.cpu.brand_string"),
            memory_bytes=int(version("sysctl", "-n", "hw.memsize")),
        )
    return info


def tables(report):
    fed = report["fedfunds"]
    rows = [
        "| FEDFUNDS, monthly | Result |",
        "|---|---:|",
        f"| Mean of {fed['months']} observations | {fed['mean']:.6f}% |",
        f"| Minimum, first reached {fed['min_date'][:7]} | {fed['minimum']:.2f}% |",
        f"| Maximum, first reached {fed['max_date'][:7]} | {fed['maximum']:.2f}% |",
        f"| Observed, {fed['last'][:7]} | {fed['last_rate']:.2f}% |",
        f"| Robust STL adjusted, {fed['last'][:7]} | {fed['last_robust_adjusted']:.6f}% |",
        "",
        "| Rust, last 720 months | Median ms | Outliers | Warnings | Last adjusted rate | Q |",
        "|---|---:|---:|---:|---:|---:|",
    ]
    for name, r in report["rust_fits"].items():
        q = "n/a" if r["q"] is None else f"{r['q']:.6f}"
        label = {"X11": "X-11", "Seats": "SEATS"}[name]
        rows.append(
            f"| {label} | {r['median_ms']:.6f} | {r['outliers']} | {r['warnings']} | "
            f"{r['last_adjusted']:.6f}% | {q} |"
        )
    rows += [
        "",
        "| Full STL panel | Median ms | Time / Rust | Max absolute error vs Rust | Max component sum error |",
        "|---|---:|---:|---:|---:|",
    ]
    for name, r in report["runs"].items():
        rows.append(
            f"| {name} | {r['median_ms']:.6f} | {r['speedup_rust']:.2f}× | "
            f"{r['max_abs_diff']:.4g} | {r['max_abs_sum_diff']:.4g} |"
        )
    return "\n".join(rows)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    panel, hashes = inputs()
    report = {
        "measured_utc": datetime.now(UTC).isoformat(),
        "host": host(),
        "inputs_sha256": hashes,
        "panel_f64_le_sha256": sha(panel.tobytes()),
        "kernel": "single-thread additive STL, local linear, no jumps",
        "period": 5,
        "seasonal": 7,
        "trend": 11,
        "low_pass": 7,
        "inner": 5,
        "outer": 0,
        "series": panel.shape[0],
        "sessions": panel.shape[1],
        "observations": panel.size,
        "components": ["seasonal", "trend", "remainder"],
        "warmups": WARMUPS,
        "repetitions": RUNS,
        "absolute_tolerance": TOL,
        "runs": panel_results(panel),
        "fedfunds": monthly(),
        "fit_sample": "1966-12 through 2026-11, automatic, no calendar",
        "rust_fits": adjustments(),
    }
    path = HERE / "results.json"
    readme = Path("README.md")
    begin, end = "<!-- measurements -->", "<!-- /measurements -->"
    prefix, rest = readme.read_text().split(begin)
    current, suffix = rest.split(end)
    if args.record:
        text = json.dumps(report, indent=2, allow_nan=False) + "\n"
        path.write_text(text)
        readme.write_text(
            prefix + begin + "\n" + tables(json.loads(text)) + "\n" + end + suffix
        )
    else:
        saved = json.loads(path.read_text())
        if current.strip() != tables(saved) or saved["inputs_sha256"] != hashes:
            raise ValueError("README, recorded measurements or source hashes disagree")
        for key in (
            "panel_f64_le_sha256",
            "observations",
            "series",
            "sessions",
            "period",
            "seasonal",
            "trend",
            "low_pass",
            "inner",
            "outer",
        ):
            if report[key] != saved[key]:
                raise ValueError(f"recorded workload mismatch for {key}")
        if set(saved["runs"]) != set(report["runs"]):
            raise ValueError("inconsistent engine set")
        for key in ("mean", "minimum", "maximum", "last_rate", "last_robust_adjusted"):
            if abs(report["fedfunds"][key] - saved["fedfunds"][key]) > TOL:
                raise ValueError(f"recorded monthly finding mismatch for {key}")
        for name, fit in saved["rust_fits"].items():
            if timing(fit["ns"])["median_ms"] != fit["median_ms"]:
                raise ValueError("inconsistent adjustment median")
            for key in ("adjusted_sum", "last_adjusted", "outliers", "warnings", "q"):
                actual = report["rust_fits"][name][key]
                if actual != fit[key] and not math.isclose(
                    actual, fit[key], rel_tol=0, abs_tol=TOL
                ):
                    raise ValueError(f"recorded adjustment mismatch for {name} {key}")
        for name, run in saved["runs"].items():
            if run["speedup_rust"] != statistics.median(run["ns"]) / statistics.median(
                saved["runs"]["Rust"]["ns"]
            ):
                raise ValueError("inconsistent recorded speedup")
            if not all(
                0 <= run[key] <= TOL
                for key in ("max_abs_diff", "max_abs_sum_diff", "reconstruction")
            ):
                raise ValueError("recorded error exceeds tolerance")
            compare(
                np.array(report["runs"][name]["component_sums"]),
                np.array(run["component_sums"]),
            )
            if timing(run["ns"])["median_ms"] != run["median_ms"]:
                raise ValueError("inconsistent stored median")
    print(tables(report))


if __name__ == "__main__":
    main()
