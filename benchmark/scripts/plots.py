"""Figures and summary.md from benchmark/results/*.csv.   python -I plots.py"""
import json
import math
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import matplotlib  # noqa: E402

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

import common as C  # noqa: E402

STYLE = {  # color, linestyle, marker, markersize, hollow
    "daskr": ("#1f77b4", "-", "o", 7, False),
    "ddaskr": ("#d95f02", "--", "s", 11, True),
    "ida": ("#2ca02c", "-", "^", 7, False),
}


def sty(be):
    c, ls, m, ms, hollow = STYLE[be]
    d = dict(color=c, ls=ls, marker=m, ms=ms, lw=1.4, label=be)
    if hollow:
        d["mfc"] = "none"
    return d


def load(name):
    return C.read_csv(os.path.join(C.RESULTS, name + ".csv"))


def save(fig, name):
    os.makedirs(C.FIGURES, exist_ok=True)
    try:
        fig.tight_layout()
        fig.savefig(os.path.join(C.FIGURES, name + ".png"), dpi=110)
    except ValueError as e:  # e.g. a log axis without positive data
        print("figure %s skipped: %s" % (name, e))
    plt.close(fig)


def sel(rows, **kw):
    return [r for r in rows if all(r.get(k) == v for k, v in kw.items())]


def good(r, *cols):
    return C.ok(r) and all(C.finite(r.get(c)) for c in cols)


def config_label(r):
    s = r["linsol"]
    if r.get("n") is not None:
        s += ", n=%d" % r["n"]
    return s


# ---------------------------------------------------------------- work-precision
def fig_workprecision(rows):
    wp = [r for r in rows if r["jac"] == "analytic"]
    for prob in sorted({r["problem"] for r in wp}):
        pr = [r for r in wp if r["problem"] == prob]
        lab = config_label(pr[0])
        fig, ax = plt.subplots(1, 3, figsize=(16, 4.6))
        for be in C.BACKENDS:
            b = sorted([r for r in pr if r["backend"] == be and good(r, "time_median")
                        and C.finite(C.mescd_best(r))], key=lambda r: -r["rtol"])
            if not b:
                continue
            m = [C.mescd_best(r) for r in b]
            ax[0].plot(m, [r["time_median"] for r in b], **sty(be))
            ax[1].plot(m, [r["nre"] for r in b], **sty(be))
            bb = [r for r in b if C.finite(C.mescd_best(r))]
            ax[2].plot([-math.log10(r["rtol"]) for r in bb], [C.mescd_best(r) for r in bb],
                       **sty(be))
        ax[0].set(xlabel="mescd (digits, mixed error at outputs if available)",
                  ylabel="median time (s)", yscale="log", title="time")
        ax[1].set(xlabel="mescd", ylabel="residual calls (nre)", yscale="log",
                  title="work")
        lim = [1, 11]
        ax[2].plot(lim, lim, "k:", lw=1, label="mescd = -log10(tol)")
        ax[2].set(xlabel="-log10(rtol)", ylabel="mescd",
                  title="accuracy achieved vs requested")
        nf = len([r for r in pr if not C.ok(r)])
        fig.suptitle("%s (%s, analytic Jacobian)%s" % (prob, lab, "  [%d failed runs not shown]"
                                                       % nf if nf else ""))
        for a in ax:
            a.grid(alpha=0.3, which="both")
            a.legend(fontsize=8)
        save(fig, "wp_%s" % prob)

        # counters vs tolerance
        fig, ax = plt.subplots(1, 3, figsize=(16, 4.2))
        for be in C.BACKENDS:
            b = sorted([r for r in pr if r["backend"] == be and C.ok(r)],
                       key=lambda r: r["rtol"])
            for a, k in zip(ax, ("nst", "netf", "ncfn")):
                a.plot([r["rtol"] for r in b], [r[k] for r in b], **sty(be))
        for a, k in zip(ax, ("nst", "netf", "ncfn")):
            a.set(xscale="log", xlabel="rtol = atol", ylabel=k, title=k)
            if k == "nst":
                a.set_yscale("log")
            a.grid(alpha=0.3, which="both")
            a.legend(fontsize=8)
        fig.suptitle("%s (%s): step and failure counters" % (prob, lab))
        save(fig, "counts_%s" % prob)


# ---------------------------------------------------------------------------- pde
def fig_pde(rows):
    for prob in sorted({r["problem"] for r in rows}):
        pr = [r for r in rows if r["problem"] == prob and C.finite(r["rtol"])]
        sizes = [r for r in pr if abs(r["rtol"] - 1e-5) < 1e-12]
        fig, ax = plt.subplots(2, 2, figsize=(11, 8))
        for j, ls in enumerate(("band", "krylov")):
            for be in C.BACKENDS:
                b = sorted([r for r in sizes if r["backend"] == be and r["linsol"] == ls
                            and good(r, "time_median") and r["nst"] > 0],
                           key=lambda r: r["neq"])
                ax[0][j].plot([r["neq"] for r in b], [r["time_median"] / r["nst"] for r in b],
                              **sty(be))
                ax[1][j].plot([r["neq"] for r in b], [r["time_median"] for r in b],
                              **sty(be))
            ax[0][j].set(title="%s: time per step" % ls, ylabel="s / step")
            ax[1][j].set(title="%s: total time" % ls, ylabel="s")
            for i in (0, 1):
                ax[i][j].set(xscale="log", yscale="log", xlabel="neq")
                ax[i][j].grid(alpha=0.3, which="both")
                ax[i][j].legend(fontsize=8)
        fig.suptitle("%s: rtol = atol = 1e-5" % prob)
        save(fig, "pde_%s" % prob)
        # tolerance sweep at the default n
        ns = sorted({r["n"] for r in pr})
        nd = 10 if prob == "heat" else 20
        if nd not in ns:
            nd = ns[0]
        sw = [r for r in pr if r["n"] == nd]
        fig, ax = plt.subplots(1, 3, figsize=(16, 4.5))
        for ls, ax_ in zip(("band", "krylov"), ax[:2]):
            for be in C.BACKENDS:
                b = sorted([r for r in sw if r["backend"] == be and r["linsol"] == ls
                            and good(r, "time_median") and C.finite(C.mescd_best(r))],
                           key=lambda r: -r["rtol"])
                ax_.plot([C.mescd_best(r) for r in b], [r["time_median"] for r in b],
                         **sty(be))
            ax_.set(title="%s, n=%d" % (ls, nd), xlabel="mescd", ylabel="time (s)",
                    yscale="log")
            ax_.grid(alpha=0.3, which="both")
            ax_.legend(fontsize=8)
        for be in C.BACKENDS:
            for ls, st in (("band", "-"), ("krylov", ":")):
                b = sorted([r for r in sw if r["backend"] == be and r["linsol"] == ls
                            and C.ok(r)], key=lambda r: r["rtol"])
                d = sty(be)
                d["ls"] = st if be != "ddaskr" else "--"
                d["label"] = "%s %s" % (be, ls)
                ax[2].plot([r["rtol"] for r in b], [r["nli"] if ls == "krylov" else r["nst"]
                                                    for r in b], **d)
        ax[2].set(xscale="log", yscale="log", xlabel="rtol", ylabel="nst (band) / nli (krylov)",
                  title="steps / linear iterations")
        ax[2].grid(alpha=0.3, which="both")
        ax[2].legend(fontsize=7)
        fig.suptitle("%s: tolerance sweep" % prob)
        save(fig, "pde_tol_%s" % prob)


# ------------------------------------------------------------------------ matched
def fig_matched(rows):
    keys = sorted({(r["problem"], r["linsol"], r["rtol"]) for r in rows})
    labels, data = [], {0: ([], []), 1: ([], [])}
    for (p, ls, t) in keys:
        v = {}
        for m in (0, 1):
            for be in ("daskr", "ida"):
                r = [x for x in rows if (x["problem"], x["linsol"], x["rtol"]) == (p, ls, t)
                     and x["matched"] == m and x["backend"] == be and C.ok(x)]
                v[(m, be)] = r[0] if r else None
        if not all(v.values()):
            continue
        labels.append("%s/%s\n%.0e" % (p, ls, t))
        for m in (0, 1):
            data[m][0].append(v[(m, "ida")]["nst"] / v[(m, "daskr")]["nst"])
            data[m][1].append(v[(m, "ida")]["nre"] / v[(m, "daskr")]["nre"])
    if not labels:
        return
    fig, ax = plt.subplots(2, 1, figsize=(max(10, 0.55 * len(labels)), 8), sharex=True)
    x = np.arange(len(labels))
    for a, i, name in zip(ax, (0, 1), ("nst", "nre")):
        a.bar(x - 0.2, data[0][i], 0.4, label="defaults (matched=0)", color="#9ecae1")
        a.bar(x + 0.2, data[1][i], 0.4, label="matched=1", color="#08519c")
        a.axhline(1, color="k", lw=1)
        a.set(yscale="log", ylabel="IDA / daskr  (%s)" % name)
        a.grid(alpha=0.3, axis="y", which="both")
        a.legend(fontsize=8)
    ax[1].set_xticks(x)
    ax[1].set_xticklabels(labels, rotation=90, fontsize=7)
    fig.suptitle("Ratio IDA / daskr of step and residual-call counts (>1: IDA does more)")
    save(fig, "matched_ratio")


# -------------------------------------------------------------------- summary ratio
def matched_accuracy_ratio(rows, prob, key):
    """Geometric mean over the common accuracy range of key(daskr)/key(ida) at the same
    mescd (log key interpolated linearly in mescd). None if no overlap."""
    curves = {}
    for be in ("daskr", "ida"):
        b = [r for r in rows if r["problem"] == prob and r["backend"] == be
             and r["jac"] == "analytic" and good(r, key) and C.finite(C.mescd_best(r))]
        if len(b) < 2:
            return None
        b.sort(key=lambda r: C.mescd_best(r))
        x = np.array([C.mescd_best(r) for r in b])
        y = np.log(np.array([r[key] for r in b]))
        # collapse equal x
        ux, idx = np.unique(x, return_index=True)
        curves[be] = (ux, y[idx])
    lo = max(curves["daskr"][0][0], curves["ida"][0][0])
    hi = min(curves["daskr"][0][-1], curves["ida"][0][-1])
    if hi - lo < 0.3:
        return None
    g = np.linspace(lo, hi, 15)
    d = np.interp(g, *curves["daskr"])
    i = np.interp(g, *curves["ida"])
    return math.exp(float(np.mean(d - i))), (lo, hi)


def fig_summary(rows):
    probs, rt, rn, rng = [], [], [], []
    for prob in sorted({r["problem"] for r in rows}):
        a = matched_accuracy_ratio(rows, prob, "time_median")
        b = matched_accuracy_ratio(rows, prob, "nre")
        if a and b:
            probs.append(prob)
            rt.append(a[0])
            rn.append(b[0])
            rng.append(a[1])
    if not probs:
        return [], [], []
    fig, ax = plt.subplots(figsize=(max(8, 0.9 * len(probs)), 5))
    x = np.arange(len(probs))
    ax.bar(x - 0.2, rt, 0.4, label="time", color=STYLE["daskr"][0])
    ax.bar(x + 0.2, rn, 0.4, label="residual calls (nre)", color="#7fb3d5")
    ax.axhline(1, color="k", lw=1)
    ax.set_xticks(x)
    ax.set_xticklabels(probs, rotation=45, ha="right")
    ax.set(yscale="log", ylabel="daskr / IDA at equal accuracy (<1: daskr cheaper)",
           title="daskr relative to IDA at matched accuracy (geometric mean over the "
                 "common mescd range; analytic Jacobian)")
    ax.legend()
    ax.grid(alpha=0.3, axis="y", which="both")
    save(fig, "summary_ratio")
    return probs, rt, rn


# ------------------------------------------------------------------- summary.md
def fnum(v, fmt="%.3g"):
    if isinstance(v, str):
        return v
    if v is None or (isinstance(v, float) and not math.isfinite(v)):
        return ""
    return fmt % v


def md_table(header, rows):
    out = ["| " + " | ".join(header) + " |", "|" + "---|" * len(header)]
    for r in rows:
        out.append("| " + " | ".join(str(c) for c in r) + " |")
    return "\n".join(out) + "\n"


def stat(r):
    return "ok" if C.ok(r) else (r["status_str"] if r["status"] is None else
                                 "fail(%d)" % r["status"])


def count_row(r):
    return [stat(r), fnum(r["nst"], "%d"), fnum(r["nre"], "%d"), fnum(r["nje"], "%d"),
            fnum(r["netf"], "%d"), fnum(r["ncfn"], "%d"),
            fnum(1e3 * r["time_median"] if r["time_median"] is not None else None, "%.3g"),
            fnum(C.mescd_best(r), "%.2f")]


CH = ["status", "nst", "nre", "nje", "netf", "ncfn", "time ms", "mescd"]


def write_summary(data, ratios):
    L = ["# daskr vs ddaskr vs SUNDIALS IDA: benchmark summary\n",
         "Generated by `benchmark/scripts/plots.py` from `benchmark/results/*.csv`. "
         "mescd = `mescd_out` if present, else `mescd` (digits of the mixed error; "
         "an error equal to the tolerance gives mescd = -log10(tol)). "
         "`nje` counts Jacobian evaluations (daskr/ddaskr) or setups (IDA).\n"]
    for name in data:
        mp = os.path.join(C.RESULTS, name + ".meta.json")
        if os.path.exists(mp):
            m = json.load(open(mp))
            L.append("- `%s`: %s, commit `%s`%s, %s runs, %.0f s\n" % (
                name, m["date"], m["git_commit"][:9],
                " (dirty)" if m.get("git_dirty_src_or_benchmark") else "",
                m.get("runs", m.get("pairs_compared", "")), m.get("elapsed_s", 0) or 0))
    mp = os.path.join(C.RESULTS, "workprecision.meta.json")
    if os.path.exists(mp):
        mm = json.load(open(mp))["machine"]
        L.append("\nMachine: %s (%s cpus); %s; %s; SUNDIALS %s.\n" % (
            mm["cpu"], mm["ncpu"], mm["gfortran"], mm["cc"], mm["sundials"]))

    # summary ratio
    if ratios[0]:
        L.append("\n## Summary: daskr / IDA at equal accuracy\n")
        L.append(md_table(["problem", "time ratio", "nre ratio"],
                          [[p, "%.2f" % a, "%.2f" % b] for p, a, b in zip(*ratios)]))
        L.append("![summary](figures/summary_ratio.png)\n")

    # failures
    L.append("\n## Failures (status != 0, timeout, crash), all experiments\n")
    fl = []
    for name, rows in data.items():
        if name == "identity":
            continue
        for r in rows:
            if not C.ok(r):
                fl.append([name, r["problem"], fnum(r["n"], "%d"), r["backend"], r["linsol"],
                           r["jac"], "%.0e" % r["rtol"] if r["rtol"] else "",
                           "m%d ic=%s c%d r%d" % (r["matched"] or 0, r["ic"],
                                                  r["constraints"] or 0, r["roots"] or 0),
                           stat(r), (r["message"] or "")[:90]])
    L.append("%d failed runs.\n" % len(fl))
    if fl:
        L.append(md_table(["exp", "problem", "n", "backend", "linsol", "jac", "rtol",
                           "options", "status", "message"], fl))

    # work-precision tables
    wp = [r for r in data.get("workprecision", []) if r["jac"] == "analytic"]
    if wp:
        L.append("\n## E1 work-precision (analytic Jacobian; tolerances 1e-2, 1e-4, "
                 "1e-6, 1e-8, 1e-10; all in the CSV)\n")
        for prob in dict.fromkeys(r["problem"] for r in wp):
            pr = [r for r in wp if r["problem"] == prob]
            L.append("\n### %s (%s)\n" % (prob, config_label(pr[0])))
            rows = []
            for t in (1e-2, 1e-4, 1e-6, 1e-8, 1e-10):
                for be in C.BACKENDS:
                    r = [x for x in pr if x["backend"] == be and abs(x["rtol"] / t - 1) < 1e-6]
                    if r:
                        rows.append(["%.0e" % t, be] + count_row(r[0]))
            L.append(md_table(["tol", "backend"] + CH, rows))
        fd = [r for r in data["workprecision"] if r["jac"] == "fd"]
        if fd:
            L.append("\n### Finite-difference Jacobian (1e-4, 1e-6, 1e-8)\n")
            rows = [[r["problem"], "%.0e" % r["rtol"], r["backend"]] + count_row(r)
                    for r in sorted(fd, key=lambda r: (r["problem"], r["rtol"], r["backend"]))]
            L.append(md_table(["problem", "tol", "backend"] + CH, rows))

        # tolerance proportionality
        L.append("\n### Tolerance proportionality: mescd + log10(rtol) "
                 "(0 = error equals the tolerance; <0: error above the tolerance)\n")
        rows = []
        for prob in dict.fromkeys(r["problem"] for r in wp):
            for be in C.BACKENDS:
                v = [C.mescd_best(r) + math.log10(r["rtol"]) for r in wp
                     if r["problem"] == prob and r["backend"] == be and good(r)
                     and C.finite(C.mescd_best(r))]
                if v:
                    rows.append([prob, be, len(v), "%.2f" % min(v), "%.2f" % np.median(v),
                                 "%.2f" % max(v)])
        L.append(md_table(["problem", "backend", "runs", "min", "median", "max"], rows))
        bad = [[r["problem"], r["backend"], "%.1e" % r["rtol"],
                "%.2f" % (C.mescd_best(r) + math.log10(r["rtol"]))] for r in wp
               if good(r) and C.finite(C.mescd_best(r))
               and C.mescd_best(r) + math.log10(r["rtol"]) < -1.0]
        L.append("\nRuns with error above 10x the tolerance (offset < -1): %d\n" % len(bad))
        if bad:
            L.append(md_table(["problem", "backend", "rtol", "offset"], bad[:60]))

    # PDE
    pde = data.get("pde", [])
    if pde:
        L.append("\n## E2 PDE problems (rtol = atol = 1e-5; krylov with preconditioner)\n")
        rows = []
        for r in sorted([r for r in pde if abs(r["rtol"] - 1e-5) < 1e-12],
                        key=lambda r: (r["problem"], r["linsol"], r["neq"], r["backend"])):
            rows.append([r["problem"], fnum(r["n"], "%d"), fnum(r["neq"], "%d"), r["linsol"],
                         r["backend"]] + count_row(r) + [fnum(r["nli"], "%d"),
                                                         fnum(r["nps"], "%d")])
        L.append(md_table(["problem", "n", "neq", "linsol", "backend"] + CH + ["nli", "nps"],
                          rows))
        for p in ("foodweb",):
            for n in (10, 20, 40):
                jp = os.path.join(C.REFERENCE, "%s_n%d.json" % (p, n))
                if os.path.exists(jp):
                    j = json.load(open(jp))
                    L.append("Reference foodweb n=%d: max rel. difference of the four runs "
                             "(daskr/IDA, 1e-12/1e-13) %.2e; at all 18 outputs, daskr 1e-12 / IDA 1e-13 vs "
                             "the daskr 1e-13 reference: %.2e / %.2e.\n"
                             % (n, j["max_rel_diff_over_four_runs"],
                                j.get("outputs_max_rel_diff_daskr_1e-12") or float("nan"),
                                j.get("outputs_max_rel_diff_ida_1e-13") or float("nan")))

    # matched
    mt = data.get("matched", [])
    if mt:
        L.append("\n## E3 defaults vs matched options\n")
        rows = []
        for r in sorted(mt, key=lambda r: (r["problem"], r["linsol"], r["rtol"], r["matched"],
                                           r["backend"])):
            rows.append([r["problem"], r["linsol"], "%.0e" % r["rtol"], int(r["matched"]),
                         r["backend"]] + count_row(r))
        L.append(md_table(["problem", "linsol", "tol", "matched", "backend"] + CH, rows))
        L.append("![matched](figures/matched_ratio.png)\n")

    # roots
    rt = data.get("roots", [])
    if rt:
        L.append("\n## E4 root finding\n")
        L.append("Linear: exact roots ln 2 and 1.0009109663803995. Errors are |t_found - "
                 "t_exact| of the first root of each index.\n")
        rows = []
        for r in sorted(rt, key=lambda r: (r["problem"], r["rtol"], r["backend"])):
            e = C.root_errors(r)
            ts = C.parse_roots(r["roots_found"] or "")
            rows.append([r["problem"], "%.0e" % r["rtol"], r["backend"], stat(r),
                         fnum(r["nroots_found"], "%d"), fnum(r["nrte"], "%d"),
                         fnum(e.get(0), "%.2e"), fnum(e.get(1), "%.2e"),
                         " ".join("%d:%+d:%.9g" % x for x in ts[:4])])
        L.append(md_table(["problem", "tol", "backend", "status", "nroots", "nrte",
                           "err root0", "err root1", "roots (idx:dir:t)"], rows))

    # ic
    ic = data.get("ic", [])
    if ic:
        L.append("\n## E5 initial-condition calculation (rtol = atol = 1e-6)\n")
        rows = []
        for r in sorted(ic, key=lambda r: (r["problem"], r["ic"], r["ic_perturb"] or 0,
                                           r["backend"])):
            rows.append([r["problem"], r["ic"], fnum(r["ic_perturb"], "%g"), r["backend"],
                         stat(r), fnum(r["nst"], "%d"), fnum(r["nre"], "%d"),
                         fnum(r["nje"], "%d"), fnum(r["netf"], "%d"), fnum(r["ncfn"], "%d"),
                         fnum(C.mescd_best(r), "%.2f"), (r["message"] or "")[:70]])
        L.append(md_table(["problem", "ic", "perturb", "backend", "status", "nst", "nre",
                           "nje", "netf", "ncfn", "mescd", "message"], rows))

    # constraints
    cn = data.get("constraints", [])
    if cn:
        L.append("\n## E6 constraints y >= 0\n")
        rows = []
        for r in sorted(cn, key=lambda r: (r["problem"], r["rtol"], r["constraints"],
                                           r["backend"])):
            rows.append([r["problem"], "%.0e" % r["rtol"], int(r["constraints"]),
                         r["backend"]] + count_row(r))
        L.append(md_table(["problem", "tol", "constraints", "backend"] + CH, rows))

    # threads
    th = data.get("threads", [])
    if th:
        L.append("\n## E7 threads (8 threads, 2 serial repeats; ddaskr forced)\n")
        rows = [[r["problem"], config_label(r), r["backend"], stat(r),
                 fnum(r["thread_ok"], "%d"), fnum(r["deterministic"], "%d"),
                 (r["message"] or "")[:80]] for r in th]
        L.append(md_table(["problem", "config", "backend", "status", "thread_ok",
                           "deterministic", "message"], rows))

    # identity
    mp = os.path.join(C.RESULTS, "identity.meta.json")
    if os.path.exists(mp):
        m = json.load(open(mp))
        L.append("\n## E8 daskr vs ddaskr identity\n")
        L.append("%d daskr/ddaskr pairs compared (counters nst nre nje netf ncfn nni nli "
                 "ncfl nps nrte, status, errors, roots, last_order, last_h, t_reached; "
                 "`nre_ls` skipped when daskr reports -1): **%d configurations differ**, "
                 "%d of them in counters/status; %d unmatched.\n" % (
                     m["pairs_compared"], m["configurations_with_difference"],
                     m["of_which_counter_or_status_differ"], m["pairs_unmatched"]))
        idn = data.get("identity", [])
        if idn:
            rows = [[r["experiment"], r["problem"], fnum(r["n"], "%d"), r["linsol"],
                     r["rtol"], r["differing_columns"],
                     r["daskr"][:60], r["ddaskr"][:60]] for r in idn[:80]]
            L.append(md_table(["exp", "problem", "n", "linsol", "tol", "columns", "daskr",
                               "ddaskr"], rows))
    with open(os.path.join(C.RESULTS, "summary.md"), "w") as f:
        f.write("\n".join(L))


def main():
    names = ["workprecision", "pde", "matched", "roots", "ic", "constraints", "threads"]
    data = {n: load(n) for n in names}
    data["identity"] = []
    ip = os.path.join(C.RESULTS, "identity.csv")
    if os.path.exists(ip):
        import csv
        with open(ip, newline="") as f:
            data["identity"] = list(csv.DictReader(f))
    data = {k: v for k, v in data.items() if v or k == "identity"}
    if data.get("workprecision"):
        fig_workprecision(data["workprecision"])
    if data.get("pde"):
        fig_pde(data["pde"])
    if data.get("matched"):
        fig_matched(data["matched"])
    ratios = ([], [], [])
    if data.get("workprecision"):
        ratios = fig_summary(data["workprecision"])
    write_summary(data, ratios)
    print("figures:", len(os.listdir(C.FIGURES)))


if __name__ == "__main__":
    main()
