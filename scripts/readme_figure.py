"""Generate the image of the README, `media/overview.svg`.

Two problems, solved with `daskr`:

* Left: the 2D heat equation, a system of 1764 equations, solved with the Krylov method
  (GMRES) and a banded preconditioner. The dashed contour is where the maximum of the
  solution crosses 0.5 (a root function: the solver stops there, and continues).
* Right: Robertson's chemical kinetics, a stiff DAE of index 1 (the third equation is
  algebraic), solved with the dense direct method. The solver finds the roots y1 = 0.5 and
  y2 = 2e-5 (vertical lines), and adapts the step size, over 11 decades of time, to the
  dynamics of the solution.

The data are computed by `scripts/readme_figure.f90`, which this script compiles and runs;
it needs `meson`, `gfortran` and `matplotlib` (the conda environment `fortran` has them).

Usage:

    python scripts/readme_figure.py
"""

import subprocess
import tempfile
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LinearSegmentedColormap, PowerNorm

ROOT = Path(__file__).parents[1]
OUTPUT = ROOT / "media" / "overview.svg"
M = 40  # Interior mesh points of the heat problem (as in readme_figure.f90)

INK = "#222222"
GRID = "#d5d5d5"
COLORS = {"y1": "#1f3f5f", "y2": "#a63d2f", "y3": "#6b8f3c"}
HEAT = LinearSegmentedColormap.from_list(
    "heat", ["#f4f3ef", "#f2c27b", "#d9653b", "#8c2d2a", "#2a1a3a"]
)


def run_fortran(workdir: Path) -> None:
    """Build the library, compile `readme_figure.f90` and run it in `workdir`."""
    build = ROOT / "build" / "figure"
    if not (build / "build.ninja").exists():
        subprocess.run(
            ["meson", "setup", str(build), "--buildtype=release", "-Dblas_option=refblas"],
            cwd=ROOT,
            check=True,
        )
    subprocess.run(["meson", "compile", "-C", str(build)], cwd=ROOT, check=True)
    exe = workdir / "readme_figure"
    subprocess.run(
        [
            "gfortran", "-O2", "-std=f2018",
            f"-I{build / 'libdaskr.a.p'}",
            str(ROOT / "scripts" / "readme_figure.f90"),
            str(build / "libdaskr.a"),
            "-o", str(exe),
        ],
        check=True,
    )  # fmt: skip
    subprocess.run([str(exe), str(workdir)], check=True)


def read_heat(path: Path):
    """Return the times, step counts and fields (index x, index y) of the file."""
    lines = path.read_text().split()
    n = (M + 2) ** 2
    times, steps, fields = [], [], []
    pos = 0
    while pos < len(lines):
        times.append(float(lines[pos]))
        steps.append(int(lines[pos + 1]))
        fields.append(np.array(lines[pos + 2 : pos + 2 + n], float).reshape(M + 2, M + 2, order="F"))
        pos += 2 + n
    return times, steps, fields


def style(ax):
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    for side in ("left", "bottom"):
        ax.spines[side].set_color(INK)
    ax.tick_params(colors=INK, labelsize=8)
    ax.grid(color=GRID, linewidth=0.5)
    ax.set_axisbelow(True)


def main():
    with tempfile.TemporaryDirectory() as tmp:
        run_fortran(Path(tmp))
        rob = np.loadtxt(Path(tmp) / "robertson.txt")
        times, steps, fields = read_heat(Path(tmp) / "heat.txt")

    plt.rcParams.update({"font.family": "DejaVu Sans", "svg.fonttype": "none"})
    fig = plt.figure(figsize=(11, 5.2))
    outer = fig.add_gridspec(1, 2, width_ratios=[1, 1.15], wspace=0.22, left=0.03, right=0.98,
                             top=0.88, bottom=0.14)  # fmt: skip
    left = outer[0].subgridspec(2, 2, wspace=0.06, hspace=0.22)
    right = outer[1].subgridspec(2, 1, height_ratios=[2.2, 1], hspace=0.12)

    # Heat equation: four snapshots
    x = np.linspace(0, 1, M + 2)
    image = None
    for i, (t, n, u) in enumerate(zip(times, steps, fields)):
        ax = fig.add_subplot(left[i // 2, i % 2])
        image = ax.pcolormesh(x, x, u.T, cmap=HEAT, norm=PowerNorm(0.5, vmin=0, vmax=1), shading="gouraud",
                              rasterized=True)  # fmt: skip
        if u.max() > 0.5:
            ax.contour(x, x, u.T, levels=[0.5], colors="white", linewidths=1, linestyles="--")
        ax.set_aspect("equal")
        ax.set_xticks([])
        ax.set_yticks([])
        for s in ax.spines.values():
            s.set_color(GRID)
        ax.set_title(f"$t = {t:g}$   ({n} steps)", fontsize=9, color=INK, pad=3)
    fig.text(0.03, 0.965, "Heat equation, 1764 unknowns: Krylov method",
             fontsize=10.5, color=INK, weight="bold", va="center")  # fmt: skip
    cax = fig.add_axes([0.06, 0.075, 0.34, 0.016])
    cb = fig.colorbar(image, cax=cax, orientation="horizontal")
    cb.set_label("$u$ (colour scale: square root)", fontsize=8, color=INK)
    cb.outline.set_visible(False)
    cb.ax.tick_params(labelsize=8, colors=INK)

    # Robertson
    t, y1, y2, y3, ev = rob.T
    ax = fig.add_subplot(right[0])
    ax.plot(t, y1, color=COLORS["y1"], lw=1.8, label="$y_1$")
    ax.plot(t, y2 * 1e4, color=COLORS["y2"], lw=1.8, label=r"$y_2 \times 10^4$")
    ax.plot(t, y3, color=COLORS["y3"], lw=1.8, label="$y_3$")
    for k, name in ((1, "$y_1 = 0.5$"), (2, "$y_2 = 2 \\cdot 10^{-5}$")):
        for j, te in enumerate(t[ev == k]):
            ax.axvline(te, color=INK, lw=0.8, ls=":" if k == 1 else "--")
            ax.annotate(name, (te, 0.99), fontsize=8, color=INK, rotation=90,
                        xytext=(-3, 0), textcoords="offset points", va="top",
                        ha="right")  # fmt: skip
    ax.set_xscale("log")
    ax.set_xlim(1e-5, 1e11)
    ax.set_ylim(-0.03, 1.03)
    ax.tick_params(labelbottom=False)
    ax.legend(frameon=True, fontsize=9, loc="center right", bbox_to_anchor=(1.0, 0.5),
              facecolor="white", framealpha=0.9, edgecolor="none")
    style(ax)
    fig.text(0.51, 0.965, "Robertson's stiff DAE: roots and adaptive steps", fontsize=10.5,
             color=INK, weight="bold", va="center")  # fmt: skip

    ax = fig.add_subplot(right[1], sharex=ax)
    ts = t[1:]
    h = np.diff(t)
    ax.plot(ts, h, ".", color=INK, ms=2.5)
    ax.set_yscale("log")
    ax.set_xlabel("$t$", fontsize=9, color=INK)
    ax.set_ylabel("step size", fontsize=9, color=INK)
    ax.text(0.02, 0.9, f"{len(h)} steps, variable size and order", transform=ax.transAxes,
            fontsize=8.5, color=INK, va="top")  # fmt: skip
    style(ax)

    OUTPUT.parent.mkdir(exist_ok=True)
    fig.savefig(OUTPUT, facecolor="white")
    print("written", OUTPUT)


if __name__ == "__main__":
    main()
