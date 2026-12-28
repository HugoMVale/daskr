# Benchmark: daskr vs SUNDIALS IDA vs the original DASKR

Results and conclusions: [REPORT.md](REPORT.md); tables: [results/summary.md](results/summary.md).

The benchmark of the linear solvers of daskr is another one, without SUNDIALS:
[`linear_solvers/run.py`](linear_solvers/run.py).

## Reproduce

It needs cmake, ninja, and Python with numpy and matplotlib. The sweep writes over the files in
`results/` and `reference/`. The first line adds the compilers to the path: adapt it, or leave it out.

```sh
export PATH="$HOME/.local/share/mamba/envs/fortran/bin:$PATH"
benchmark/scripts/build_sundials.sh          # SUNDIALS 7.9.0 (IDA) into build/sundials
meson setup build/bench --buildtype=release -Dbuild_benchmark=true
meson compile -C build/bench
meson test -C build/bench --suite benchmark  # validation of problems and backends
python -I benchmark/scripts/sweep.py reference all   # about 15 minutes
python -I benchmark/scripts/plots.py
```

`sweep.py --quick all` is a short version; `--problems a,b` restricts the experiments to
some problems. One run by hand:

```sh
build/bench/benchmark/bench_run --list
build/bench/benchmark/bench_run --header
build/bench/benchmark/bench_run --problem robertson --backend daskr --rtol 1e-6 --linsol dense
```

## Problems

The benchmark contains all 22 problems of the
[Test Set for IVP Solvers](https://archimede.uniba.it/~testset/testsetivpsolvers/)
(INdAM-Bari, release 2.4). The equations, data and reference solutions are taken from it, and
deliberately follow it as closely as possible:

> F. Mazzia and C. Magherini, *Test Set for Initial Value Problem Solvers, release 2.4*,
> Department of Mathematics, University of Bari and INdAM, February 2008.

| Test Set problem | Type | Equations | Index | Name here |
|---|---|---|---|---|
| HIRES | ODE | 8 | | `hires` |
| Pollution | ODE | 20 | | `pollu` |
| Ring modulator | ODE | 15 | | `ringmod` |
| Medical Akzo Nobel | ODE | 400 | | `medakzo` |
| EMEP | ODE | 66 | | `emep` |
| Pleiades | ODE | 28 | | `plei` |
| Beam | ODE | 80 | | `beam` |
| Van der Pol (ε = 1e-6) | ODE | 2 | | `vdpol` |
| Oregonator | ODE | 3 | | `orego` |
| Robertson | ODE | 3 | | `robertson` (as index-1 DAE) |
| E5 | ODE | 4 | | `e5` |
| Chemical Akzo Nobel | DAE | 6 | 1 | `akzo` |
| Andrews' squeezing mechanism | DAE | 27 | 3 | `andrews`, `andrews_raw`, `andrews_i2` |
| Transistor amplifier | DAE | 8 | 1 | `transistor` |
| Charge pump | DAE | 9 | 2 | `pump` |
| Two-bit adding unit | DAE | 350 | 1 | `tba` |
| Car axis | DAE | 10 | 3 | `caraxis` |
| Fekete | DAE | 160 | 2 | `fekete` |
| Slider crank | DAE | 24 | 2 | `crank` |
| Water tube system | DAE | 49 | 2 | `water` |
| NAND gate | IDE | 14 | 0 | `nand` |
| Wheelset | IDE | 17 | 2 | `wheel` |

The other problems are not from the Test Set: `linear`, `pendulum_*`, `heat`, `foodweb`.

Differences from the Test Set are described in the header of each problem file. In
general, the Test Set driver restarts the integration at the discontinuities of `medakzo`,
`emep`, `pump`, `tba` and `nand`; this benchmark integrates across them.

The committed results (`results/`, `REPORT.md`) are those of the version just before 0.2.0. They lack
`hires` ... `wheel` (the last 17 names of `bench_run --list`), and the times have changed since then.
[Reproduce](#reproduce) says how to compute all of them again.

## Layout

| Path | Content |
|---|---|
| `include/` | interfaces of the problems and of the solver backends |
| `src/` | backends (`daskr`, `ddaskr` = original F77, `ida`), runner `bench_run`, tests |
| `problems/` | problems, registry, solver-independent checks |
| `scripts/` | SUNDIALS build, sweep, plots, offline reference computation |
| `reference/` | reference solutions computed by tight-tolerance runs (food web) |
| `results/` | CSV data, figures, summary of the last sweep |

The original DASKR (`original/solver/ddaskr.f`) is compiled unmodified, with its own
`dlinpk.f`, except `ddot`, `dnrm2` and the norm `ddwnrm` (`../scripts/without_sums.py`): these use the
sums of the library (`../scripts/reference_sums.f90`), so that the two codes can be compared bit for bit.
