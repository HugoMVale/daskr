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
python -I benchmark/scripts/sweep.py reference all   # about 4 minutes
python -I benchmark/scripts/plots.py
```

`sweep.py --quick all` is a short version; `--problems a,b` restricts the experiments to
some problems. One run by hand:

```sh
build/bench/benchmark/bench_run --list
build/bench/benchmark/bench_run --header
build/bench/benchmark/bench_run --problem robertson --backend daskr --rtol 1e-6 --linsol dense
```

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
