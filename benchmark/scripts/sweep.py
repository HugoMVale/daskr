"""Benchmark sweeps: runs bench_run for many configurations and writes
benchmark/results/<experiment>.csv (+ .meta.json).

  python -I sweep.py [--quick] [--jobs N] [--jobs-counters N] [--cpu C] [--timeout S]
                     EXPERIMENT...   (workprecision pde matched roots ic constraints
                                      threads identity reference | all)
"""
import argparse
import concurrent.futures as cf
import csv
import datetime
import io
import json
import math
import os
import platform
import re
import subprocess
import sys
import tempfile
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import common as C  # noqa: E402

EXTRA = ["experiment", "ic_perturb", "threads", "force_threads", "ref", "wall_s",
         "root_err0", "root_err1"]
ALL = ["workprecision", "pde", "matched", "roots", "ic", "constraints", "threads",
       "identity"]
OPTS = {"rtol": "--rtol", "atol": "--atol", "linsol": "--linsol", "jac": "--jac",
        "precond": "--precond", "n": "--n", "matched": "--matched", "ic": "--ic",
        "ic_perturb": "--ic-perturb", "roots": "--roots", "constraints": "--constraints",
        "repeat": "--repeat", "threads": "--threads", "ref": "--ref", "ref_out": "--ref-out"}

STATE = {"keep_problems": None, "cpu": None, "timeout": 600, "header": None, "pin": True}


# ----------------------------------------------------------------------------- running
def header():
    if STATE["header"] is None:
        out = subprocess.run([C.RUNNER, "--header"], capture_output=True, text=True,
                             check=True).stdout.strip()
        cols = out.split(",")
        # the runner's header has two columns `roots` (option, list of roots found)
        seen = set()
        for i, c in enumerate(cols):
            if c in seen:
                cols[i] = "roots_found" if c == "roots" else c + "_2"
            seen.add(c)
        STATE["header"] = cols
    return STATE["header"]


def tol(x):
    return "%.6e" % x


def cfg(problem, backend, experiment, timing=True, **kw):
    return {"problem": problem, "backend": backend, "experiment": experiment,
            "timing": timing, "opts": kw}


def command(c, pin):
    cmd = [C.RUNNER, "--problem", c["problem"], "--backend", c["backend"]]
    for k, v in c["opts"].items():
        if k == "force_threads":
            if v:
                cmd.append("--force-threads")
        elif v is not None:
            cmd += [OPTS[k], str(v)]
    if pin and STATE["cpu"] is not None:
        cmd = ["taskset", "-c", str(STATE["cpu"])] + cmd
    return cmd


def run_one(c):
    """Returns a dict with the columns of the CSV (header + EXTRA)."""
    o = c["opts"]
    pin = c["timing"] and STATE["pin"] and "threads" not in o
    cmd = command(c, pin)
    t0 = time.time()
    status, text, msg = None, "", ""
    try:
        p = subprocess.run(cmd, capture_output=True, text=True, timeout=STATE["timeout"])
        text, msg = p.stdout, p.stderr.strip()[-200:]
        if p.returncode != 0 and "RESULT," not in text:
            status = "crash"
            msg = "rc=%d: %s" % (p.returncode, msg)
    except subprocess.TimeoutExpired:
        status, msg = "timeout", "timeout after %d s" % STATE["timeout"]
    wall = time.time() - t0
    row = {k: "" for k in header() + EXTRA}
    line = next((ln for ln in text.splitlines() if ln.startswith("RESULT,")), None)
    if line and status is None:
        vals = next(csv.reader(io.StringIO(line[len("RESULT,"):])))
        row.update(dict(zip(header(), vals)))
    else:
        row.update(problem=c["problem"], backend=c["backend"], linsol=o.get("linsol", "dense"),
                   jac=o.get("jac", "analytic"), rtol=o.get("rtol", ""),
                   atol=o.get("atol", o.get("rtol", "")), n=o.get("n", "") or "",
                   matched=o.get("matched", 0), ic=o.get("ic", "none"),
                   roots=o.get("roots", 0), constraints=o.get("constraints", 0),
                   precond=o.get("precond", 0) if o.get("linsol") == "krylov" else 0,
                   status=status or "crash", message=msg)
    row.update(experiment=c["experiment"], ic_perturb=o.get("ic_perturb", ""),
               threads=o.get("threads", ""), force_threads=int(bool(o.get("force_threads"))),
               ref=os.path.basename(o["ref"]) if o.get("ref") else "",
               wall_s="%.3f" % wall)
    if c["problem"] == "linear" and o.get("roots"):
        for i, e in C.root_errors({"problem": "linear", "roots_found": row["roots_found"]}).items():
            row["root_err%d" % i] = "%.6e" % e
    return row


def run_experiment(name, configs, jobs):
    t0 = time.time()
    print("[%s] %d runs, %d jobs" % (name, len(configs), jobs), flush=True)
    rows = []
    with cf.ThreadPoolExecutor(max_workers=jobs) as ex:
        for i, r in enumerate(ex.map(run_one, configs)):
            rows.append(r)
            if (i + 1) % 100 == 0:
                print("  %d/%d" % (i + 1, len(configs)), flush=True)
    path = os.path.join(C.RESULTS, name + ".csv")
    if STATE["keep_problems"] and os.path.exists(path):  # merge: replace only these problems
        with open(path, newline="") as f:
            old = [r for r in csv.DictReader(f)
                   if r["problem"] not in STATE["keep_problems"]]
        rows = [{k: r.get(k, "") for k in header() + EXTRA} for r in old] + rows
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=header() + EXTRA)
        w.writeheader()
        w.writerows(rows)
    elapsed = time.time() - t0
    nfail = sum(1 for r in rows if r["status"] != "0")
    write_meta(name, {"runs": len(rows), "nonzero_status_rows": nfail,
                      "elapsed_s": round(elapsed, 1), "jobs": jobs,
                      "pinned_cpu": STATE["cpu"] if STATE["pin"] and jobs == 1 else None})
    print("[%s] done: %d rows, %d with status != 0, %.0f s" % (name, len(rows), nfail,
                                                              elapsed), flush=True)
    return rows


# --------------------------------------------------------------------------------- meta
def sh(cmd):
    try:
        return subprocess.run(cmd, capture_output=True, text=True, timeout=20).stdout.strip()
    except Exception:
        return ""


def machine_info():
    cpu = ""
    try:
        with open("/proc/cpuinfo") as f:
            for ln in f:
                if ln.startswith("model name"):
                    cpu = ln.split(":", 1)[1].strip()
                    break
    except OSError:
        pass
    sund = ""
    try:
        with open(os.path.join(C.REPO, "build/sundials/install/include/sundials/"
                               "sundials_config.h")) as f:
            m = re.search(r'#define SUNDIALS_VERSION "([^"]+)"', f.read())
            sund = m.group(1) if m else ""
    except OSError:
        pass
    first = lambda s: s.splitlines()[0] if s else ""
    return {"cpu": cpu, "ncpu": os.cpu_count(), "platform": platform.platform(),
            "python": platform.python_version(),
            "gfortran": first(sh(["gfortran", "--version"])),
            "gcc": first(sh(["gcc", "--version"])),
            "cc": first(sh(["cc", "--version"])), "sundials": sund}


def write_meta(name, extra):
    commit = sh(["git", "-C", C.REPO, "rev-parse", "HEAD"])
    dirty = bool(sh(["git", "-C", C.REPO, "status", "--porcelain", "--", "src", "benchmark"]))
    meta = {"experiment": name, "date": datetime.datetime.now().isoformat(timespec="seconds"),
            "git_commit": commit, "git_dirty_src_or_benchmark": dirty,
            "runner": C.RUNNER, "machine": machine_info()}
    meta.update(extra)
    with open(os.path.join(C.RESULTS, name + ".meta.json"), "w") as f:
        json.dump(meta, f, indent=2)


# --------------------------------------------------------------------- foodweb reference
def ref_path(n):
    return os.path.join(C.REFERENCE, "foodweb_n%d.txt" % n)


def refout_path(n):
    return os.path.join(C.REFERENCE, "foodweb_n%d_out.txt" % n)


def read_rows(path):
    with open(path) as f:
        return [[float(x) for x in ln.split()] for ln in f if ln.strip()]


def read_vec(path):
    with open(path) as f:
        return [float(x) for x in f.read().split()]


def make_reference(n):
    """daskr and ida, band, rtol = atol = 1e-12 and 1e-13, --dump-y."""
    runs, vecs, outs = {}, {}, {}
    with tempfile.TemporaryDirectory() as tmp:
        for be in ("daskr", "ida"):
            for t in (1e-12, 1e-13):
                key = "%s_%g" % (be, t)
                dump = os.path.join(tmp, key + ".txt")
                cmd = [C.RUNNER, "--problem", "foodweb", "--backend", be, "--n", str(n),
                       "--linsol", "band", "--rtol", tol(t), "--atol", tol(t),
                       "--dump-y", dump, "--dump-out", dump + ".out"]
                for _attempt in range(3):  # the runner may be rebuilt meanwhile
                    p = subprocess.run(cmd, capture_output=True, text=True, timeout=3600)
                    line = next((l for l in p.stdout.splitlines()
                                 if l.startswith("RESULT,")), "")
                    if line and os.path.exists(dump) and read_vec(dump):
                        break
                    time.sleep(10)
                r = dict(zip(header(), next(csv.reader(io.StringIO(line[7:])))) ) if line else {}
                runs[key] = {k: r.get(k) for k in ("status", "nst", "nre", "time_median",
                                                   "message")}
                if r.get("status") == "0" and os.path.exists(dump):
                    vecs[key] = read_vec(dump)
                    if os.path.exists(dump + ".out"):
                        outs[key] = read_rows(dump + ".out")
        best = "daskr_1e-13"
        if best not in vecs:
            raise RuntimeError("reference run daskr 1e-13 failed for n=%d: %s" % (n, runs))
        ref = vecs[best]
        scale = max(abs(x) for x in ref)
        mrel = mnorm = 0.0
        pair = {}
        for k, v in vecs.items():
            rel = max((abs(a - b) / abs(b) for a, b in zip(v, ref) if abs(b) > 1e-12 * scale),
                      default=0.0)
            nrm = max(abs(a - b) for a, b in zip(v, ref)) / scale
            pair[k] = {"max_rel_diff_vs_ref": rel, "max_abs_diff_over_max_ref": nrm}
            mrel, mnorm = max(mrel, rel), max(mnorm, nrm)
        # the largest difference between any two of the four runs
        keys = list(vecs)
        mrel_all = 0.0
        for i, a in enumerate(keys):
            for b in keys[i + 1:]:
                mrel_all = max(mrel_all, max(
                    (abs(x - y) / abs(y) for x, y in zip(vecs[a], vecs[b])
                     if abs(y) > 1e-12 * scale), default=0.0))
        out_info = {}
        if best in outs:
            ro = outs[best]
            oscale = max(abs(x) for row in ro for x in row)
            for k, v in outs.items():
                out_info[k] = max(
                    (abs(a - b) / abs(b) for ra, rb in zip(v, ro) for a, b in zip(ra, rb)
                     if abs(b) > 1e-12 * oscale), default=0.0)
            with open(refout_path(n), "w") as f:
                f.write("".join(" ".join("%.17e" % x for x in row) + "\n" for row in ro))
        with open(ref_path(n), "w") as f:
            f.write("".join("%.17e\n" % x for x in ref))
        info = {"n": n, "neq": len(ref), "reference": "daskr band rtol=atol=1e-13",
                "max_rel_diff_over_four_runs": mrel_all,
                "max_rel_diff_vs_ref": mrel, "max_abs_diff_over_max_ref": mnorm,
                "per_run": pair, "runs": runs,
                "outputs_max_rel_diff_vs_ref": out_info,
                "outputs_max_rel_diff_ida_1e-13": out_info.get("ida_1e-13"),
                "outputs_max_rel_diff_daskr_1e-12": out_info.get("daskr_1e-12"), "max_abs_ref": scale}
        with open(os.path.join(C.REFERENCE, "foodweb_n%d.json" % n), "w") as f:
            json.dump(info, f, indent=2)
        print("[reference] foodweb n=%d: neq=%d, max rel diff of the four runs %.2e" %
              (n, len(ref), mrel_all), flush=True)


def ensure_reference(n):
    if not (os.path.exists(ref_path(n)) and os.path.exists(refout_path(n))):
        make_reference(n)
    return ref_path(n)


def fw(n=20):
    ensure_reference(n)
    return {"n": n, "ref": ref_path(n), "ref_out": refout_path(n)}


# ------------------------------------------------------------------------- experiments
def problems():
    out = subprocess.run([C.RUNNER, "--list"], capture_output=True, text=True,
                         check=True).stdout
    return [ln.split("\t")[0] for ln in out.splitlines() if ln]


def lin(p):
    return "band" if p in ("heat", "foodweb", "medakzo") else "dense"


def prob_opts(p, **kw):
    o = {"linsol": lin(p)}
    if p == "foodweb":
        o.update(fw(20))
    o.update(kw)
    return o


# Expensive problems: smallest tolerance and number of repetitions of the work-precision
# runs (tba_raw does not get through at smaller tolerances, see benchmark/problems/tba.c).
LIMITS = {"tba": (1e-6, 1), "tba_raw": (1e-5, 1)}


def exp_workprecision(quick):
    probs = ["linear", "robertson", "heat"] if quick else problems()
    ks = (4, 12) if quick else range(4, 21)
    rep = 1 if quick else 5
    cs = []
    for p in probs:
        tmin, prep = LIMITS.get(p, (0.0, rep))
        for k in ks:
            t = 10.0 ** (-k / 2.0)
            if t < 0.99 * tmin:
                continue
            for be in C.BACKENDS:
                cs.append(cfg(p, be, "workprecision", rtol=tol(t), atol=tol(t),
                              jac="analytic", repeat=min(rep, prep), **prob_opts(p)))
        for t in ((1e-4,) if quick else (1e-4, 1e-6, 1e-8)):
            if t < 0.99 * tmin:
                continue
            for be in C.BACKENDS:
                cs.append(cfg(p, be, "workprecision", rtol=tol(t), atol=tol(t), jac="fd",
                              repeat=min(rep, prep), **prob_opts(p)))
    return cs, 1


def exp_pde(quick):
    rep = 1 if quick else 3
    cs = []
    sizes = {"heat": (10, 20) if quick else (10, 20, 40, 80),
             "foodweb": (10,) if quick else (10, 20, 40)}
    default = {"heat": 10, "foodweb": 20}
    for p, ns in sizes.items():
        for n in ns:
            for ls in ("band", "krylov"):
                for be in C.BACKENDS:
                    o = {"n": n, "linsol": ls, "precond": 1, "rtol": tol(1e-5),
                         "atol": tol(1e-5), "repeat": rep, "jac": "analytic"}
                    if p == "foodweb":
                        o.update(fw(n))
                    cs.append(cfg(p, be, "pde", **o))
        n = default[p] if not quick else ns[0]
        for t in ((1e-3, 1e-6) if quick else [10.0 ** (-j) for j in range(3, 10)]):
            for ls in ("band", "krylov"):
                for be in C.BACKENDS:
                    o = {"n": n, "linsol": ls, "precond": 1, "rtol": tol(t),
                         "atol": tol(t), "repeat": rep, "jac": "analytic"}
                    if p == "foodweb":
                        o.update(fw(n))
                    cs.append(cfg(p, be, "pde", **o))
    return cs, 1


def exp_matched(quick):
    rep = 1 if quick else 3
    cs = []
    cases = [("robertson", "dense"), ("akzo", "dense"), ("transistor", "dense"),
             ("pendulum_i1", "dense"), ("heat", "band"), ("heat", "krylov")]
    if quick:
        cases = [("robertson", "dense"), ("heat", "krylov")]
    for p, ls in cases:
        for t in ((1e-4,) if quick else (1e-4, 1e-6, 1e-8)):
            for m in (0, 1):
                for be in C.BACKENDS:
                    o = {"linsol": ls, "rtol": tol(t), "atol": tol(t), "matched": m,
                         "repeat": rep, "jac": "analytic"}
                    if ls == "krylov":
                        o["precond"] = 1
                    cs.append(cfg(p, be, "matched", **o))
    return cs, 1


def exp_roots(quick):
    cs = []
    for p in ("linear", "robertson"):
        for j in ((4, 8) if quick else range(4, 11)):
            for be in C.BACKENDS:
                cs.append(cfg(p, be, "roots", timing=False, rtol=tol(10.0 ** -j),
                              atol=tol(10.0 ** -j), roots=1, linsol="dense"))
    return cs, "counters"


def exp_ic(quick):
    cases = [("linear", {}), ("robertson", {}), ("akzo", {}), ("heat", {"linsol": "band"}),
             ("foodweb", {"linsol": "band"}), ("pendulum_i1", {})]
    if quick:
        cases = cases[:2]
    cs = []
    for p, o in cases:
        if p == "foodweb":
            o = dict(o, **fw(20))
        for ic in ("alg", "y"):
            for pert in ((0, 0.1) if quick else (0, 0.1, 0.5)):
                for be in C.BACKENDS:
                    oo = {"linsol": "dense", "rtol": tol(1e-6), "atol": tol(1e-6),
                          "ic": ic, "ic_perturb": pert}
                    oo.update(o)
                    cs.append(cfg(p, be, "ic", timing=False, **oo))
    return cs, "counters"


def exp_constraints(quick):
    cs = []
    for p in ("robertson", "linear"):
        for j in ((2, 4) if quick else range(2, 7)):
            for c in (0, 1):
                for be in C.BACKENDS:
                    cs.append(cfg(p, be, "constraints", timing=False, constraints=c,
                                  rtol=tol(10.0 ** -j), atol=tol(10.0 ** -j),
                                  linsol="dense"))
    return cs, "counters"


def exp_threads(quick):
    cases = [("robertson", {"linsol": "dense"}), ("heat", {"linsol": "band", "n": 40}),
             ("heat", {"linsol": "krylov", "precond": 1, "n": 40}),
             ("akzo", {"linsol": "dense"})]
    if quick:
        cases = cases[:1]
    cs = []
    for p, o in cases:
        for be in C.BACKENDS:
            oo = {"rtol": tol(1e-6), "atol": tol(1e-6), "threads": 8, "repeat": 2}
            oo.update(o)
            if be == "ddaskr":
                oo["force_threads"] = True
            cs.append(cfg(p, be, "threads", timing=False, **oo))
    return cs, 1


EXPERIMENTS = {"workprecision": exp_workprecision, "pde": exp_pde, "matched": exp_matched,
               "roots": exp_roots, "ic": exp_ic, "constraints": exp_constraints,
               "threads": exp_threads}


# ------------------------------------------------------------------------------ identity
CONFIG_COLS = ["experiment", "problem", "n", "neq", "linsol", "jac", "precond", "matched",
               "ic", "ic_perturb", "roots", "constraints", "rtol", "atol", "threads"]
COUNT_COLS = ["status", "nst", "nre", "nje", "netf", "ncfn", "nni", "nli", "ncfl", "nps",
              "nrte"]
OTHER_COLS = ["solver_code", "nre_ls", "t_reached", "last_order", "last_h", "nroots_found",
              "roots_found", "scd", "mescd", "max_abs_err", "mescd_out"]


def identity(quick):
    pairs, missing, diffs = 0, 0, []
    rows = []
    for name in ALL:
        if name in ("identity", "threads"):
            continue
        p = os.path.join(C.RESULTS, name + ".csv")
        if os.path.exists(p):
            with open(p, newline="") as f:
                rows += list(csv.DictReader(f))
    groups = {}
    for r in rows:
        key = tuple(r.get(c, "") for c in CONFIG_COLS)
        groups.setdefault(key, {}).setdefault(r["backend"], []).append(r)
    for key, g in groups.items():
        if "daskr" not in g and "ddaskr" not in g:
            continue
        if "daskr" not in g or "ddaskr" not in g:
            missing += 1
            continue
        for a, b in zip(g["daskr"], g["ddaskr"]):
            pairs += 1
            d = [c for c in COUNT_COLS + OTHER_COLS if a.get(c, "") != b.get(c, "")
                 and not (c == "nre_ls" and a.get(c) == "-1")]  # daskr has no such counter
            if d:
                diffs.append(dict(zip(CONFIG_COLS, key),
                                  differing_columns=" ".join(d),
                                  count_columns_differ=int(any(c in COUNT_COLS for c in d)),
                                  daskr=" | ".join("%s=%s" % (c, a[c]) for c in d),
                                  ddaskr=" | ".join("%s=%s" % (c, b[c]) for c in d)))
    path = os.path.join(C.RESULTS, "identity.csv")
    fields = CONFIG_COLS + ["differing_columns", "count_columns_differ", "daskr", "ddaskr"]
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields)
        w.writeheader()
        w.writerows(diffs)
    write_meta("identity", {"pairs_compared": pairs, "pairs_unmatched": missing,
                            "configurations_with_difference": len(diffs),
                            "of_which_counter_or_status_differ":
                            sum(d["count_columns_differ"] for d in diffs)})
    print("[identity] %d daskr/ddaskr pairs compared, %d differ (%d in counters/status), "
          "%d unmatched" % (pairs, len(diffs), sum(d["count_columns_differ"] for d in diffs),
                            missing), flush=True)


# ------------------------------------------------------------------------------- main
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("experiments", nargs="+")
    ap.add_argument("--problems", default=None, help="comma-separated problem filter")
    ap.add_argument("--quick", action="store_true")
    ap.add_argument("--jobs", type=int, default=1)
    ap.add_argument("--jobs-counters", type=int, default=4)
    ap.add_argument("--cpu", type=int, default=None)
    ap.add_argument("--no-pin", action="store_true")
    ap.add_argument("--timeout", type=int, default=600)
    a = ap.parse_args()
    os.makedirs(C.RESULTS, exist_ok=True)
    os.makedirs(C.REFERENCE, exist_ok=True)
    STATE["timeout"] = a.timeout
    cpus = sorted(os.sched_getaffinity(0))
    STATE["cpu"] = a.cpu if a.cpu is not None else cpus[-1]
    STATE["pin"] = not a.no_pin and subprocess.run(["which", "taskset"],
                                                   capture_output=True).returncode == 0
    names = a.experiments
    if "all" in names:
        names = ["reference"] + ALL
    t0 = time.time()
    for name in names:
        if name == "reference":
            for n in ((10,) if a.quick else (10, 20, 40)):
                make_reference(n)
        elif name == "identity":
            identity(a.quick)
        elif name in EXPERIMENTS:
            cs, j = EXPERIMENTS[name](a.quick)
            if a.problems:
                keep = a.problems.split(",")
                STATE["keep_problems"] = keep
                cs = [c for c in cs if c["problem"] in keep]
            jobs = a.jobs_counters if j == "counters" else j * a.jobs
            run_experiment(name, cs, jobs)
        else:
            sys.exit("unknown experiment: " + name)
    print("total %.0f s" % (time.time() - t0))


if __name__ == "__main__":
    main()
