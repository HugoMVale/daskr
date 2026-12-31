---
title: Use from C
---

The header
[`daskr/daskr.h`](https://github.com/HugoMVale/daskr/blob/main/c/include/daskr/daskr.h) declares
the whole C API around an opaque handle, `daskr_solver *`. It is meant to be used directly from C
or C++, and as the base of bindings for other languages through their C foreign-function interface
(for example, Python's `ctypes`). Its comments describe every function, option and status code.

The numbers it produces are those of the Fortran API. With the direct methods they are those of
the original DASKR, too; with the Krylov method they agree up to rounding errors. How to change a
program that used version 0.2.0 or DASKR: [Migration](migration.html).

A complete, minimal program:

```c
#include <daskr/daskr.h>
#include <stdio.h>

/* y' = -y, written as G = ydot + y = 0 */
static int res(int neq, double t, const double *y, const double *ydot, double cj,
               double *delta, void *data)
{
    (void)neq; (void)t; (void)cj; (void)data;
    delta[0] = ydot[0] + y[0];
    return 0;
}

int main(void)
{
    const double rtol = 1e-8, atol = 1e-10;
    double y[1] = {1.0}, ydot[1] = {-1.0}, t;
    daskr_config config;
    daskr_solver *s = daskr_create();
    int code;

    if (s == NULL) return 1;
    daskr_config_defaults(&config, sizeof config);
    config.ntol = 1;
    config.rtol = &rtol;
    config.atol = &atol;

    code = daskr_initialize(s, res, 1, &config, NULL, 0, NULL, NULL);
    if (code >= 0) code = daskr_start(s, 0.0, y, ydot);
    if (code >= 0) code = daskr_solve(s, 1.0, NULL, &t, y, ydot, NULL);
    if (code < 0)
        fprintf(stderr, "error: %s\n", daskr_message(s));
    else
        printf("y(%g) = %.6f\n", t, y[0]);
    daskr_destroy(s);
    return code < 0;
}
```

It prints `y(1) = 0.367879`.

Complete programs are in [`c/example/`](https://github.com/HugoMVale/daskr/blob/main/c/example):

| File | What it shows |
|------|---------------|
| [`robertson.c`](https://github.com/HugoMVale/daskr/blob/main/c/example/robertson.c) | Robertson's problem (index 1): dense direct method with an analytic Jacobian, vector tolerances, consistent initial values (`DASKR_IC_ALGEBRAIC`), root finding and continuation after `DASKR_ROOT_FOUND`, statistics. |
| [`heat.c`](https://github.com/HugoMVale/daskr/blob/main/c/example/heat.c) | 2D heat equation: Krylov method with the banded preconditioner of the library, root functions. |
| [`heat_ilu.c`](https://github.com/HugoMVale/daskr/blob/main/c/example/heat_ilu.c) | The same problem with the incomplete LU preconditioner and its options. |
| [`tridiagonal.c`](https://github.com/HugoMVale/daskr/blob/main/c/example/tridiagonal.c) | 1D heat equation with a linear solver written in C. |

Each example checks its result and returns a nonzero exit status if it is wrong.

## Building and linking

With meson, the library, the header and the Fortran modules are installed by
`meson install`. The header is included as `<daskr/daskr.h>`, with the `include` directory of
the installation (or `c/include` of the source tree) on the include path. The examples and
tests of the repository are built by `meson setup builddir -Dbuild_examples=true
-Dbuild_tests=true`, and meson links them as in the snippet below.

The library is written in Fortran, so a program that is linked with the static library needs
the Fortran runtime:

**With meson**, and the library installed or in `subprojects/daskr`. `link_language: 'fortran'`
makes the Fortran compiler the linker:

```meson
daskr_dep = dependency('daskr', fallback: ['daskr', 'daskr_dep'])
executable('myprog', 'myprog.c', dependencies: daskr_dep, link_language: 'fortran')
```

**With `pkg-config`** (see [Building and installing](building.html)):

```sh
gcc -std=c99 myprog.c $(pkg-config --cflags --libs daskr) -o myprog
```

**By hand**, use `gfortran` as the linker, or add the runtime library. The library directory is
`<prefix>/lib`, `<prefix>/lib64`, or `<prefix>/lib/x86_64-linux-gnu` on Debian and Ubuntu:

```sh
gcc -std=c99 -c myprog.c -I<prefix>/include
gfortran myprog.o -L<library directory> -ldaskr -lm -o myprog   # or: gcc ... -lgfortran -lm
```

The library needs no BLAS.

**The shared library** (`-Dbuild_shared=true`) carries its dependencies, so a plain C linker and
`-ldaskr` are enough, provided that the runtime library is found at load time. It is the C ABI: it
exports only the functions of `daskr.h` (the Fortran module procedures stay hidden, so they cannot
clash with another library). Fortran programs use the static library.

The examples compile without warnings with `-std=c99 -Wall -Wextra -pedantic`.

## Life cycle of a handle

All the state of a problem is in an opaque handle, `daskr_solver *`.

```c
#include <daskr/daskr.h>

daskr_solver *s = daskr_create();                  /* NULL only if memory runs out */

daskr_config config;
daskr_config_defaults(&config, sizeof config);                   /* then set what differs */
config.ntol = 1; config.rtol = &rtol; config.atol = &atol;

daskr_linear_solver *ls = daskr_banded_solver(ml, mu, jac);     /* NULL: out of memory */

int code = daskr_initialize(s, res, neq, &config, roots, nroots, ls, &data);
daskr_linear_solver_destroy(ls);                  /* the solver has its own copy */
code = daskr_start(s, t0, y0, ydot0);             /* the initial point */
code = daskr_correct_initial(s, tout, NULL, y, ydot);   /* optional */
code = daskr_solve(s, tout, NULL, &t, y, ydot, NULL);   /* as often as needed */
daskr_destroy(s);
```

1. `daskr_create` allocates the handle.
2. `daskr_initialize` checks the configuration, allocates all the memory of the solver and
   copies the linear solver, the configuration and the arrays it points to (the tolerances,
   `constraints`, `algebraic`). Afterwards the caller can release or change them.
   `roots, nroots` are `NULL, 0` without root functions; the linear solver can be `NULL` (a
   dense matrix by finite differences), and `data` too. Calling it again
   re-initializes the handle (new size, new options). After a failure the handle is not
   initialized.
3. `daskr_start` sets the initial point `t0`, `y0`, `ydot0` (copied) and resets the counters.
   It can be called again to begin a new integration of the same problem.
4. `daskr_correct_initial` (optional) computes consistent initial values. It needs
   `config.initial_conditions` to be `DASKR_IC_ALGEBRAIC` (compute the algebraic components
   of `y` and the differential ones of `ydot`; it needs `config.algebraic`) or `DASKR_IC_Y`
   (compute `y` from `ydot`), and it must be called before the first step. If `config.initial_conditions`
   is set but this function is not called, `daskr_solve` and `daskr_step` do the calculation
   at the first call. It returns `DASKR_INITIAL_CONDITIONS`.
5. `daskr_solve` integrates to `tout` and returns `DASKR_TOUT_REACHED`, or `DASKR_ROOT_FOUND`
   (see below). The optional `tstop` is a point that the solver must not pass, not even
   internally: use it if the equations change there. Give it from the first call on; without it,
   the solver can already be after `tstop` when a later call brings it (reason 15). It must not be before `tout`. If both are the
   same, the function returns `DASKR_TSTOP_REACHED`; to go on, give a later `tstop`, or `NULL`. `daskr_step` does the same, but returns after every step with
   `DASKR_STEP_TAKEN`. The solution is `y` and `ydot` at the returned `t`. To go on, call it
   again, with a new `tout` after a `tout` or `tstop` return.
6. `daskr_get_statistics` and `daskr_get_tolerances` can be called at any time;
   `daskr_set_max_step` and `daskr_set_max_order` change the two limits between calls.
7. `daskr_destroy` releases everything. `NULL` is ignored.

Between steps 5 and 7 the handle can be re-started (step 3) or re-initialized (step 2) any
number of times.

## Status codes and messages

Every function that takes a handle returns an `int`: a value of `enum daskr_status_code`.
**A negative value is an error; zero or positive is success.** The positive values of
`daskr_solve` are the information about why it returned (`DASKR_TOUT_REACHED`,
`DASKR_TSTOP_REACHED`, `DASKR_ROOT_FOUND`); the codes are those of `idid` of the original
DASKR.

- `daskr_message(s)` is a text that describes the last status of the handle. The string
  belongs to the handle and is valid until the next call with it; copy it if you need it
  longer. With `s == NULL` it returns a static text.
- `daskr_status_string(code)` is the static name of a code (`"DASKR_TOUT_REACHED"`).
- `DASKR_ILLEGAL_INPUT` (-33) means that an argument or option is wrong. Then
  `daskr_status_detail(s)` gives the reason, a value of `enum daskr_illegal_reason`
  (`DASKR_ILLEGAL_RTOL`, `DASKR_ILLEGAL_PRECONDITIONER`, ...), and `daskr_message(s)` describes it
  (for an option of a preconditioner it names the option). For any other status it returns 0.
- The getters (`daskr_get_*`) store a status only if they fail.
- Running out of memory is a status, `DASKR_OUT_OF_MEMORY` (-20); `daskr_create` returns
  `NULL`. After it from `daskr_initialize` the handle is not initialized; after it from
  `daskr_start` no integration is started. The handle stays valid: call `daskr_initialize`
  or `daskr_start` again (for example with a smaller problem), or `daskr_destroy`. A size
  that would need an array of more than `INT_MAX` elements (a dense matrix with
  `neq >= 46341`, for example) gives the same status.

```c
if (code < 0) {
    fprintf(stderr, "daskr: %s (%d), reason %d: %s\n", daskr_status_string(code), code,
            daskr_status_detail(s), daskr_message(s));
}
```

After `DASKR_TOO_MANY_STEPS` (`config.max_steps`, default 500, steps were taken in the call) and
`DASKR_TOO_MUCH_ACCURACY` (the solver increased the tolerances; see `daskr_get_tolerances`),
the integration can be continued by calling `daskr_solve` again. After
`DASKR_ILLEGAL_INPUT` nothing has changed: correct the argument and call again. After the other
negative codes the integration has failed: fix the cause and call `daskr_start`. Until then,
the calls are refused with the reason `DASKR_ILLEGAL_AFTER_FAILURE`.

## Conventions

- **Indices** start at 0. Arrays of the solution have `neq` elements.
- **Matrices** are stored by columns (column-major). The element `(i, j)` of the dense
  iteration matrix passed to `jac` is `pd[i + j*ldpd]`, with `ldpd = neq`. For
  a banded matrix, with half-bandwidths `ml` and `mu`, `ldpd = 2*ml + mu + 1` and the element
  of the band (`-mu <= i - j <= ml`) is `pd[(i - j + ml + mu) + j*ldpd]`: the band storage of
  LINPACK, whose first `ml` rows are work space. `pd` is zero on entry; set only the nonzero
  elements. The matrix is `dG/dy + cj*dG/dydot`, with `cj`, about `1/h`, given to the callback.
- **`cj` in `res`**: most residuals ignore it. It serves to rescale the constraints of a problem of index 2, whose
  matrix is badly conditioned if the steps are small: return `cj*g(y)` instead of `g(y)`. This can save
  some steps. The rows of `jac` then have the same factor, a constant. While the values of
  `DASKR_IC_Y` are calculated, `cj` is 0, and the constraint would vanish: use the factor 1.
- **Booleans** are `int`: 0 is false, any other value true.
- **Copies.** The solver copies the configuration, with the arrays that it points to, the
  linear solver, and the initial values. The arrays passed to a callback are valid only during that call.
- **Defaults.** `daskr_config_defaults` sets every member; only `ntol`, `rtol` and `atol`
  (scalar tolerances if `ntol == 1`, otherwise `ntol == neq`) are required. For most numerical controls
  0 means "let the solver choose". `daskr_krylov_options` and `daskr_ilu_options`
  have their own functions for the defaults, which must be called, too. The ILU options `ml`, `mu`, `lenpfac` and
  `lenplufac` have no default: they are required.
- **Callbacks.** The return value of `res` and `jac` is 0 for success; a
  positive value means that the evaluation failed or the input is illegal in a way that a
  smaller step may cure (for example `y` outside the domain of `G`: the solver retries, and
  after repeated failures returns `DASKR_CALLBACK_RECOVERABLE`); a negative value stops the
  integration (`DASKR_CALLBACK_STOP`). For
  `roots`, a positive value stops, too (`DASKR_ROOTS_FAILED`): the step is already accepted. The pointer `data`
  given to `daskr_initialize` is passed to every callback.
- **Callbacks must not call the library on their own handle.** Such a call is refused with
  `DASKR_ILLEGAL_INPUT` and the reason `DASKR_ILLEGAL_REENTRANT_CALL`. They must not let an
  exception or `longjmp` leave through the library. Other handles can be used.
- **Thread safety.** The library has no global state. Different handles can be used at the
  same time from different threads; one handle must not be used by two threads at the
  same time. (`daskr_destroy` of a handle whose solver is running is ignored.)
- **Roots.** If `nroots > 0` (given to `daskr_initialize`), `roots` is required. When
  `daskr_solve` returns `DASKR_ROOT_FOUND`, `t`, `y` and `ydot` are at the root, and the
  optional `roots` array (`nroots` elements) tells which function has a zero: 1 if it
  increases in the direction of integration, -1 if it decreases, 0 if it has no zero. To continue towards the same
  `tout`, call `daskr_solve` again, also if the root is exactly at `tout`: then it returns
  `DASKR_TOUT_REACHED` (or `DASKR_TSTOP_REACHED`) with the same `t`. A root is reported once; a function that stays zero after it has
  no more roots until it is nonzero and changes its sign again. The
  [Fortran guide](fortran.html) says what the search finds and what it can miss.
- **Versions.** `DASKR_ABI_VERSION` changes when a program or a binding made for the old version
  would not work any more. Bindings that mirror the declarations should compare it with
  `daskr_abi_version()`. The shared library has the number in its name (`libdaskr.so.3`), so that
  a program never loads one that does not fit. New options, functions and results are added at the
  end of `daskr_config`, `daskr_krylov_options`, `daskr_ilu_options`, the tables of functions
  (`daskr_user_*_functions`) and `daskr_statistics`. The sizes that the program gives (to the
  functions for the default values, in the tables, and to `daskr_get_statistics`) tell the library
  which members it knows.
  `DASKR_VERSION` and `daskr_version()` give the version of the package, such as `"0.4.0"`, for the
  header and for the library.
- **Counters** have the type `int64_t`. To print one: `printf("%ld", (long)stats.nst)`, or `PRId64` of
  `<inttypes.h>`.

## Linear solvers and preconditioners

[Choosing a linear solver](linear-solvers.html) says
which method suits which problem.

The method for the linear systems of the Newton iteration is an object, which a constructor
creates and `daskr_initialize` receives:

| Constructor | Method |
|-------------|--------|
| (`NULL`) | `daskr_dense_solver(NULL)` |
| `daskr_dense_solver(jac)` | direct, dense matrix |
| `daskr_banded_solver(ml, mu, jac)` | direct, banded matrix with half-bandwidths `ml` and `mu` |
| `daskr_krylov_solver(preconditioner, &options)` | preconditioned GMRES |
| `daskr_lapack_dense_solver(jac)`, `daskr_lapack_banded_solver(ml, mu, jac)` | as above, with LAPACK, in the separate library `daskr_lapack` |
| `daskr_user_dense_solver(jac, &functions, data)`, `daskr_user_banded_solver(ml, mu, jac, &functions, data)` | as above, with the factorization of another library: see [below](#lapack-and-other-libraries) |
| `daskr_user_sparse_solver(neq, colptr, rowind, jac, &functions, data)` | direct, sparse matrix, with the factorization of another library: see [below](#sparse-solvers) |
| `daskr_klu_solver(neq, colptr, rowind, jac)` | the same with KLU, in the separate library `daskr_klu` |
| `daskr_superlu_solver(neq, colptr, rowind, jac)` | the same with SuperLU, in the separate library `daskr_superlu` |
| `daskr_user_solver(&functions, data)` | your own, see [below](#writing-a-linear-solver) |

`jac` evaluates the matrix; if it is `NULL`, the matrix is approximated by finite differences.
The options of the Krylov method are a `daskr_krylov_options` (`max_dimension`,
`orthogonalization`, `max_restarts`, `tolerance`), or `NULL` for the default values. The
preconditioner is an object too, or `NULL` for none:

| Constructor | Preconditioner |
|-------------|----------------|
| `daskr_banded_preconditioner(ml, mu)` | banded approximation of the matrix, by finite differences of `res`; `0 <= ml, mu < neq` |
| `daskr_ilu_preconditioner(&options)` | sparse approximation, by finite differences of `res`, with an incomplete LU factorization (SPARSKIT) |
| `daskr_user_preconditioner(&functions, data)` | your own, see [below](#writing-a-preconditioner) |

The [options](linear-solvers.html) of the incomplete LU
preconditioner: `ml`, `mu`, `lenpfac` and `lenplufac` are required.

```c
daskr_ilu_options ilu;
daskr_ilu_options_defaults(&ilu, sizeof ilu);
ilu.ml = ilu.mu = mx;        /* half-bandwidths: here, a 2D grid with mx points in a row */
ilu.lenpfac = 6;             /* space for the matrix, elements per row */
ilu.lenplufac = 12;          /* space for the factors */

daskr_preconditioner *p = daskr_ilu_preconditioner(&ilu);
daskr_linear_solver *ls = daskr_krylov_solver(p, NULL);
if (p == NULL || ls == NULL) { /* out of memory */ }

code = daskr_initialize(s, res, neq, &config, NULL, 0, ls, &data);
daskr_linear_solver_destroy(ls);
daskr_preconditioner_destroy(p);
```

- **Ownership.** Whoever creates an object releases it. The functions that receive an object
  copy it, so it can be released at once, or used for several solvers.
- **Errors.** A constructor returns `NULL` only if memory runs out. Check it, because `NULL`
  is also a legal argument (no preconditioner, the default linear solver). The options are
  checked by `daskr_initialize`, which knows the size of the problem. A wrong option of a
  preconditioner is reported as `DASKR_ILLEGAL_PRECONDITIONER`, and the message names it.
- The calls of `res` made by a preconditioner are counted separately, in `nre_precond` of
  `daskr_statistics`; the total is `nre + nre_precond`.

## LAPACK and other libraries

The dense and banded solvers use LINPACK, which is part of daskr. For full matrices from about
100 equations, an optimized LAPACK is faster. `daskr_lapack`, a separate library, uses it. It is
built with `-Dlapack=enabled`, as a static library.

```c
#include <daskr/daskr_lapack.h>

daskr_linear_solver *ls = daskr_lapack_dense_solver(jac);   /* or NULL: finite differences */
```

For another library, `daskr_user_dense_solver` and `daskr_user_banded_solver` receive a
table of functions, `daskr_user_matrix_functions`, with its `size`, `factorize` and `solve`, and
optionally `initialize` and `destroy`. daskr evaluates the matrix, and the functions receive it as a
`daskr_matrix`, in the storage of LAPACK. `factorize` can write the factors over the matrix.

## Sparse solvers

If the matrix has few nonzero elements in each row, but not in a narrow band, as for a
partial differential equation in two or three dimensions, a sparse solver is the fastest
direct method. The program gives the pattern, by columns, and daskr evaluates the elements,
with `jac` or by finite differences (a few residuals for each matrix, whatever the size).

The library itself has no sparse factorization. `daskr_klu`, a separate library, uses KLU of
SuiteSparse (license LGPL). It is built with `-Dklu=enabled`, as a static library.

```c
#include <daskr/daskr_klu.h>

/* | x x . |
   | x x x |
   | . x x |   the elements by columns; indices from 0 */
const int colptr[] = {0, 2, 5, 7};
const int rowind[] = {0, 1, 0, 1, 2, 1, 2};

daskr_linear_solver *ls = daskr_klu_solver(3, colptr, rowind, NULL);
```

- **The pattern** must have every element that can be nonzero in `dG/dy` or `dG/dydot`. The
  rows of each column are in increasing order. `daskr_initialize` checks it, and the reason of
  an illegal one is `DASKR_ILLEGAL_LINEAR_SOLVER`. It cannot see that an element is missing.
- **`jac`** is a `daskr_sparse_jac_fn`: it sets `values[k]` for each element `k` of the pattern.
- **Another library:** `daskr_user_sparse_solver` receives a table of functions,
  `daskr_user_sparse_functions`, with its `size`, `initialize`, `factorize`, `solve` and `destroy`. They
  receive the matrix as a `daskr_sparse_matrix`. The end of
  [`daskr_klu.c`](https://github.com/HugoMVale/daskr/blob/main/extras/klu/daskr_klu.c) is an example.
- **SuperLU:** `daskr_superlu_solver`, in the library `daskr_superlu` (`-Dsuperlu=enabled`), has the
  same arguments. It is faster than KLU for large grids only. If memory runs out, it can stop the
  program.
- **Speed.** With KLU instead of the banded solver, the heat equation on 80 x 80 points takes a
  quarter of the time, and the food web problem on 40 x 40 points less than half (gfortran,
  x86-64).

[`example_klu.c`](https://github.com/HugoMVale/daskr/blob/main/extras/klu/example_klu.c) is a complete example.

## Writing a preconditioner

A preconditioner is a matrix `P`, an approximation of the iteration matrix
`dG/dy + cj*dG/dydot`, with which linear systems are cheap to solve. In C it is a table of
functions, `daskr_user_preconditioner_functions`, of which only `size` and `solve` are required:

| Member | What it does |
|--------|--------------|
| `size` | `sizeof` of the table, so that a later version of daskr can add members |
| `initialize(neq, data, &memory)` | allocates the memory |
| `setup(system, memory)` | updates `P` for the current point; not needed if `P` is constant |
| `solve(system, b, memory)` | replaces `b` by the solution of `P x = b` |
| `destroy(memory)` | releases the memory |

This one is the diagonal of the matrix, for `G = ydot + y*y`:

```c
typedef struct { double *d; } diagonal;

static int setup(daskr_newton_system *system, void *memory)
{
    diagonal *m = memory;
    for (int i = 0; i < system->neq; i++) m->d[i] = system->cj + 2.0 * system->y[i];
    return 0;
}

static int solve(daskr_newton_system *system, double *b, void *memory)
{
    const diagonal *m = memory;
    for (int i = 0; i < system->neq; i++) b[i] /= m->d[i];
    return 0;
}

daskr_user_preconditioner_functions f = {0};
f.size = sizeof f;
f.setup = setup;
f.solve = solve;
daskr_preconditioner *p = daskr_user_preconditioner(&f, &my_diagonal);
```

- **The system.** `daskr_newton_system` holds the current point (`t`, `y`, `ydot`, `cj`, `h`),
  the residual, the error weights and the user `data` of `daskr_initialize`.
  `daskr_eval_residual(system, y, ydot, r)` evaluates the residual at other points, for finite
  differences.
- **Memory.** Without `initialize`, `memory` is the `data` of the constructor, as above. It
  belongs to the program, and only one solver can use it at a time. With `initialize` and
  `destroy`, each copy of the object has its own memory. daskr makes a copy in
  `daskr_initialize` and a new one in each `daskr_start`.
- **Return values.** 0 for success; a positive value if a new `setup` or a smaller step may
  help (a singular matrix); a negative value to stop the integration. If `daskr_eval_residual`
  returns another value than 0, return it.

## Writing a linear solver

A solver that uses the structure of the matrix, or another library, can be written in C too.
Its table, `daskr_user_solver_functions`, has the same members, with the iteration matrix
`J` instead of `P`, and `daskr_user_solver(&f, data)` creates the object. There are three
more members:

- `iterative`: set it to 1 for an iterative method. Then `solve` has to reach only
  `system->tolerance`, and the Newton iteration uses the convergence test of the Krylov
  method. Add the iterations to `system->iterations`.
- `tolerance`: only for an iterative method, as in `daskr_krylov_options`.
- `precondition(system, b, memory)`: only for the calculation of the initial values; without
  it, `solve` is called.

[`tridiagonal.c`](https://github.com/HugoMVale/daskr/blob/main/c/example/tridiagonal.c) is a complete example, with its own memory.
