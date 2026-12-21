"""Shared helpers of sweep.py and plots.py: paths, CSV reading, root errors."""
import csv
import math
import os

HERE = os.path.dirname(os.path.abspath(__file__))
BENCH_DIR = os.path.dirname(HERE)
REPO = os.path.dirname(BENCH_DIR)
RUNNER = os.path.join(REPO, "build", "bench", "benchmark", "bench_run")
RESULTS = os.path.join(BENCH_DIR, "results")
FIGURES = os.path.join(RESULTS, "figures")
REFERENCE = os.path.join(BENCH_DIR, "reference")

BACKENDS = ("daskr", "ddaskr", "ida")

# exact root times of the problem `linear` (see benchmark/problems/linear.c)
LINEAR_ROOTS = {0: 0.6931471805599453094, 1: 1.0009109663803995317}

NUMERIC = {
    "n", "neq", "precond", "matched", "roots", "constraints", "rtol", "atol", "status",
    "solver_code", "t_reached", "time_min", "time_median", "nst", "nre", "nre_ls", "nje",
    "nsetups", "netf", "ncfn", "nni", "nli", "ncfl", "nps", "nrte", "last_order",
    "last_h", "scd", "mescd", "max_abs_err", "mescd_out", "deterministic", "thread_ok",
    "nroots_found", "ic_perturb", "threads", "wall_s",
}


def parse_roots(s):
    """'idx:dir:t;...' -> list of (idx, dir, t)."""
    out = []
    for item in (s or "").split(";"):
        if item.count(":") == 2:
            i, d, t = item.split(":")
            out.append((int(i), int(d), float(t)))
    return out


def root_errors(row):
    """Absolute errors of the first root found of each index of `linear` (else {})."""
    if row.get("problem") != "linear":
        return {}
    err = {}
    for i, _, t in parse_roots(row.get("roots_found", "")):
        if i in LINEAR_ROOTS and i not in err:
            err[i] = abs(t - LINEAR_ROOTS[i])
    return err


def to_num(k, v):
    if k in NUMERIC:
        if v is None or v == "":
            return None
        try:
            return float(v)
        except ValueError:
            return None
    return v


def read_csv(path):
    """Rows as dicts; numeric columns are floats (None if empty); status may be a string
    ('timeout', 'crash') -> kept in `status_str`, numeric status None."""
    rows = []
    if not os.path.exists(path):
        return rows
    with open(path, newline="") as f:
        for r in csv.DictReader(f):
            d = {k: to_num(k, v) for k, v in r.items()}
            d["status_str"] = r.get("status", "")
            rows.append(d)
    return rows


def mescd_best(r):
    """Accuracy used in the work-precision diagrams: mescd_out if present, else mescd."""
    v = r.get("mescd_out")
    if v is None:
        v = r.get("mescd")
    return v


def ok(r):
    return r.get("status") == 0


def finite(x):
    return x is not None and isinstance(x, float) and math.isfinite(x)
