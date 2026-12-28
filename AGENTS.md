# AGENTS.md — Project instructions for AI agents

`daskr` is a Fortran library for solving systems of differential-algebraic equations,
`G(t, y, ydot) = 0`, with variable-order BDF methods, direct or Krylov linear solvers, and
root finding. It is a modernization of the FORTRAN 77 code DASKR.

## Environment

Activate the environment before running any command; it provides `gfortran`, `flang`, `fpm`,
`meson`, `ford`, `gcovr` and `python` with `matplotlib` (for `scripts/readme_figure.py`).
`micromamba create -f environment.yml` creates it, on Linux.

```sh
export PATH="$HOME/.local/share/mamba/envs/fortran/bin:$PATH"   # or: micromamba activate fortran
```

## Source layout

```
src/        — library source files, with the C entry points (daskr_capi.f90)
c/          — C header, and the tests and examples of the C API
test/       — tests (test_*.f90)
example/    — example programs
extras/     — linear solvers that need other libraries (LAPACK, KLU, SuperLU), each one a library of its own
export/     — lists of the symbols that the shared library exports
doc/        — guides, pages of the FORD site
media/      — figure of the README
benchmark/  — comparison with SUNDIALS IDA and the original DASKR (CI does not build it)
scripts/    — installation and development scripts
original/   — untouched DASKR distribution: the reference for the numerical behavior
```

## Building and testing

```sh
meson setup builddir --buildtype=debug -Dbuild_tests=true -Dbuild_examples=true
meson compile -C builddir
meson test -C builddir
```

`scripts/check.sh` does this for four configurations at the same time (gfortran debug with strict
comparison, gfortran release, flang debug, gfortran shared library). Run it before reporting a
task as finished.

With fpm, `fpm test` runs the Fortran tests (not the C ones);
`fpm test --flag "-std=f2018 -Wno-unused-dummy-argument"` uses the flags of meson, as CI does.

- Run slow commands that do not depend on each other at the same time, in separate build
  directories. Agents that work in parallel must not share a build directory.
- Both `gfortran` and `flang` must compile the library and pass the tests.

## Rules

- **Preserve the numerical behavior.** Refactoring must not change results, step counts or
  evaluation counts. A change of behavior needs its own commit, with the reason.
- **`original/solver/ddaskr.f` decides what is correct**, not the current code: parts of `src/`
  were translated without sufficient tests, and errors have been found. If you find a difference,
  report it; do not adapt a test to it.
- Do not change reference data to make a test pass. `scripts/make_reference.sh` generates
  `test/reference/` and `test/*_expected.txt` with the original DASKR; run it after a change of
  their cases or tests.
- Stay within the files that your task names. Report other problems instead of fixing them.
- Do not edit `original/` or generated directories (`_site/`, `build*/`).
- Unless you are the orchestrator, do not commit, push, or switch branches.
- Report failures and skipped steps as they are, with the output.

## Code conventions

These apply to new and modified code; not all existing code complies yet.

- **Standard**: Fortran 2018, free form, lower case, at most 90 columns, 3-space indentation.
- **Modules**: all procedures are in modules named `daskr` or `daskr_*`, with `implicit none`,
  `private` by default, and `use ..., only:`.
- **End statements**: name the unit: `end module daskr_x`, `end type t`, `end subroutine s`,
  `end function f`, `end program p`, also for interface bodies and internal procedures. Only
  the end of an unnamed interface block stays `end interface`.
- **Control flow**: no `goto`, labels or `data`. Prefer early returns and small procedures to
  flags that only replace a `goto`.
- **Operators**: `<`, `==`, `/=`, not `.lt.`, `.eq.`, `.ne.`.
- **Arguments**: `intent` on all of them. Beware of `intent(out)` on an array that is only read
  or partly set. Use `logical` for flags in internal code.
- **Precision**: in `src/`, kinds and constants from `daskr_kinds`. Tests and examples do
  not import them (from `daskr_kinds` or `daskr`): they define their own, as a user program
  does (`integer, parameter :: dp = real64`, with `use iso_fortran_env, only: real64`).
- **Intrinsic modules**: `use iso_c_binding, only: ...`, not `use, intrinsic :: ...`.
- **BLAS**: not used. Vector operations from `daskr_vector`, or array syntax. The strict tests
  depend on the order of their operations. `axpy` keeps that of the reference BLAS; `dot`, `norm`
  and `weighted_rms_norm` have their own, and the original DASKR is linked with them (`scripts/reference_sums.f90`)
  to generate the reference data.
- **Names**: `ydot` for the derivative, `neq` for the problem size, `ierr` for error flags. The
  suffix `_t` is for abstract interfaces of procedures (`res_t`), not for derived types.
- **Purity**: every function and subroutine, interface bodies included, says `pure` or
  `impure` (`pure elemental` for elemental ones). Prefer `pure`: `impure` only where the
  compiler requires it, such as procedures that call user callbacks, the C entry points
  (`c_f_pointer`), functions that modify their arguments, and the interfaces of user
  callbacks. A small helper that only modifies its arguments is a `pure subroutine`, not
  an impure function.
- **Type-bound procedures**: `procedure :: binding => typename_binding`.
- **Thread safety**: no `save`, no module variables that change, no `common`. No Fortran I/O in
  `src/`, not even an internal `write`, and no functions with a `character(len=:), allocatable`
  result: both have data races in gfortran.
- **Errors**: the library never stops the program; it returns a status.
- **Documentation**: FORD syntax (`!!` after the entity). `[[name]]` links only resolve to public
  entities; use backticks for others.
