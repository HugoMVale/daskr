"""Builds and runs the benchmark of the linear solvers, and writes its tables.

One command, from the root of the repository, about 5 minutes:

    python benchmark/linear_solvers/run.py

It needs meson, a Fortran and a C compiler, LAPACK (OpenBLAS; Accelerate on macOS) and KLU
(SuiteSparse), and only the standard library of Python. SuperLU is optional: `--no-superlu` is
the default on Windows, where conda-forge does not have it. With conda:

    conda install -c conda-forge gfortran gcc meson pkg-config openblas suitesparse superlu

The results go to benchmark/linear_solvers/results/<name>.csv and <name>.md; `--name` sets the
name, and `--limit` the time in seconds after which a solver is not tried with larger sizes.
LAPACK uses one thread, unless `--threads` is given.
"""

import argparse
import csv
import os
import platform
import subprocess
import sys
from datetime import date
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent.parent

TITLES = {
    "full": ("Full matrix, with `jac`", "Equations", "neq"),
    "fullfd": ("Full matrix, finite differences", "Equations", "neq"),
    "band": ("Full band, 2000 equations, with `jac`", "Half-bandwidth", "half_bandwidth"),
    "heat2d": ("Heat equation in 2D, finite differences", "Equations", "neq"),
    "heat3d": ("Heat equation in 3D, finite differences", "Equations", "neq"),
    "web": ("Food web in 2D, finite differences", "Equations", "neq"),
}


def cpu_name():
    try:
        if sys.platform == "darwin":
            command = ["sysctl", "-n", "machdep.cpu.brand_string"]
            return subprocess.run(command, capture_output=True, text=True).stdout.strip()
        if sys.platform.startswith("linux"):
            for line in Path("/proc/cpuinfo").read_text().splitlines():
                if line.startswith("model name"):
                    return line.split(":", 1)[1].strip()
    except OSError:
        pass
    return platform.processor() or platform.machine()


def build(builddir, superlu):
    if not (builddir / "build.ninja").exists():
        setup = ["meson", "setup", str(builddir), "--buildtype=release"]
        setup += ["-Dlapack=enabled", "-Dklu=enabled"]
        setup += [f"-Dsuperlu={'enabled' if superlu else 'disabled'}"]
        subprocess.run(setup, cwd=ROOT, check=True)
    target = ["meson", "compile", "-C", str(builddir), "bench-linear-solvers"]
    subprocess.run(target, cwd=ROOT, check=True)
    suffix = ".exe" if os.name == "nt" else ""
    return builddir / "extras" / f"bench-linear-solvers{suffix}"


def milliseconds(text):
    if text.startswith("failed"):
        return text
    value = 1000 * float(text)
    digits = 2 if value < 10 else 1 if value < 100 else 0
    return f"{value:.{digits}f}"


def report(rows, header):
    lines = [header, "", "Times in ms; the fastest solver in bold. -: not run, too slow.", ""]
    for problem, (title, size_title, size_key) in TITLES.items():
        part = [r for r in rows if r["problem"] == problem]
        if not part:
            continue
        solvers = list(dict.fromkeys(r["solver"] for r in part))
        sizes = list(dict.fromkeys(r[size_key] for r in part))
        lines += [f"## {title}", ""]
        lines.append("| " + " | ".join([size_title, *solvers]) + " |")
        lines.append("| " + " | ".join(["---:"] * (1 + len(solvers))) + " |")
        for size in sizes:
            times = {r["solver"]: r["seconds"] for r in part if r[size_key] == size}
            valid = [float(t) for t in times.values() if not t.startswith("failed")]
            cells = [size]
            for solver in solvers:
                text = times.get(solver)
                if text is None:
                    cells.append("-")
                elif not text.startswith("failed") and float(text) == min(valid):
                    cells.append(f"**{milliseconds(text)}**")
                else:
                    cells.append(milliseconds(text))
            lines.append("| " + " | ".join(cells) + " |")
        lines.append("")
    return "\n".join(lines)


def main():
    parser = argparse.ArgumentParser(description="Benchmark of the linear solvers of daskr")
    parser.add_argument("--name", default=platform.node() or "results")
    parser.add_argument("--limit", default="3")
    parser.add_argument("--threads", default="1")
    parser.add_argument("--builddir", type=Path, default=ROOT / "build" / "bench-solvers")
    parser.add_argument(
        "--superlu", action=argparse.BooleanOptionalAction, default=os.name != "nt"
    )
    args = parser.parse_args()

    program = build(args.builddir.resolve(), args.superlu)
    env = dict(os.environ)
    for variable in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
        env[variable] = args.threads

    results = HERE / "results"
    results.mkdir(exist_ok=True)
    path = results / f"{args.name}.csv"
    lines = []
    with subprocess.Popen(
        [str(program), args.limit], stdout=subprocess.PIPE, env=env, text=True
    ) as process:
        for line in process.stdout:
            print(line, end="", flush=True)
            lines.append(line)
    if process.returncode != 0:
        code = process.returncode & 0xFFFFFFFF
        sys.exit(f"The benchmark failed on {cpu_name()}: exit code {code:#x}.")
    path.write_text("".join(lines))

    header = f"# {args.name}\n\n{cpu_name()}, {platform.system()}, {date.today()}; "
    header += f"threads of LAPACK: {args.threads}."
    text = report(list(csv.DictReader(lines)), header)
    path.with_suffix(".md").write_text(text + "\n", encoding="utf-8")
    print(f"\n{text}\nWritten: {path} and {path.with_suffix('.md').name}")


if __name__ == "__main__":
    main()
