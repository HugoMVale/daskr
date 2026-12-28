---
title: Choosing a linear solver
---

At each step, daskr solves linear systems with the iteration matrix `dG/dy + cj*dG/dydot`. For
large systems, this takes most of the time, and the choice of the linear solver can change it by
a factor of 10, or of 100 in 3D. With direct solvers, the accuracy of the solution does not depend
on it. With the Krylov method it does if the preconditioner is weak (see below).

## Short answer

| Your problem | Linear solver |
| ------------ | ------------- |
| Up to about 100 equations, nearly all coupled | the default, dense |
| More equations, nearly all coupled | dense, with LAPACK |
| 1D (each equation coupled with its neighbors) | banded |
| 2D, up to about 10 000 equations | sparse, with KLU |
| 2D, larger | Krylov with a good preconditioner, or KLU; SuperLU from about 25 000 equations |
| 3D | Krylov; KLU for small grids, SuperLU from about 5000 equations |
| Each equation coupled with a few others, without a grid (networks, circuits) | sparse, with KLU |
| No KLU, and no preconditioner that works | banded, if the bandwidth is small |

| Linear solver | Fortran | C | Library |
| ------------- | ------- | - | ------- |
| dense | `dense_solver()` | `daskr_dense_solver` | `daskr` |
| dense, LAPACK | `lapack_dense_solver()` | `daskr_lapack_dense_solver` | `daskr_lapack` |
| banded | `banded_solver(ml, mu)` | `daskr_banded_solver` | `daskr` |
| banded, LAPACK | `lapack_banded_solver(ml, mu)` | `daskr_lapack_banded_solver` | `daskr_lapack` |
| sparse, KLU | `klu_solver(colptr, rowind)` | `daskr_klu_solver` | `daskr_klu` |
| sparse, SuperLU | `superlu_solver(colptr, rowind)` | `daskr_superlu_solver` | `daskr_superlu` |
| Krylov | `krylov_solver(preconditioner)` | `daskr_krylov_solver` | `daskr` |

`daskr_lapack`, `daskr_klu` and `daskr_superlu` are optional: see [Building and installing](building.html).

## Direct solvers

A direct solver factorizes the matrix. It needs no tuning, and it is the first choice as long as
the factorization is affordable.

- **Dense.** For full matrices, LAPACK is faster from about 100 equations: with 800 equations, 4 to
  13 times. Below that, there is no reason to use it, nor for matrices with many zeros, which the
  default solver skips. If the matrix is approximated by finite differences, each
  one needs a residual for each equation. That often costs more than the factorization, so that a
  routine `jac` helps more than LAPACK.
- **Banded.** Number the unknowns so that the half-bandwidths `ml` and `mu` are small: for
  several unknowns on a line of points, all the unknowns of a point together. LAPACK is worth it
  only for half-bandwidths above 50 to 100; with Accelerate (macOS), hardly ever.
- **Sparse.** On a 2D or 3D grid the band is wide, but nearly empty. KLU uses only the nonzero
  elements, and finite differences need only a few residuals for each matrix, whatever the size.
  You must give the pattern of the matrix. A Krylov method with a good preconditioner can be
  faster, as for the food web below, but KLU needs no tuning. For networks, such as electrical
  circuits, KLU was already 2 to 4 times faster than the dense solver with 50 to 100 equations.
- **Sparse, SuperLU.** It is used as KLU, with the same pattern, and gives the same results. It works
  with dense blocks of the factors, which pays off only if they fill up: for large grids. For the
  others, and for networks, KLU is faster (see the [times](#klu-and-superlu)). It chooses the order of
  the elimination by itself: one for nearly symmetric patterns, or COLAMD if the pattern is not
  symmetric, or if many pivots are not on the diagonal, as in problems of index 2. **If memory runs
  out, SuperLU can stop the program**; the other solvers return a status.

## Krylov

The Krylov method (GMRES) needs no matrix, and little memory. It pays off for large systems, and
in 3D, where the factors of a direct solver fill up. But it depends on the preconditioner:

- **None** works only if the problem is mildly stiff, as the 3D heat equation below. With fast
  reactions, as in the food web, it needs very many steps.
- **Banded** (`banded_preconditioner`) with small half-bandwidths is cheap. It works if the
  strong couplings are close to the diagonal.
- **Incomplete LU** (`ilu_preconditioner`) is more robust, and was the best one for the large 2D
  problems. It has options to choose, see below. It calculates its matrix by finite differences
  within a band: each time, that costs `ml + mu + 1` residuals. So the unknowns need a numbering with
  a small bandwidth; for a network without one, use KLU.
- **Your own**, from the structure of the problem, can be the best of all. For
  reaction-transport systems, start with `rbd_preconditioner` (Fortran).

**Check the preconditioner.** With a weak one, the integration can succeed, and the error be much
larger than the tolerance. In one test (1D transport with 10 species that react fast, 300 points,
tolerance 1e-5), the error was 1e-3 with a banded preconditioner, and 2e-5 with the banded solver. Signs of a weak
preconditioner in the statistics:

- many convergence failures (`ncfn`, `ncfl`);
- many more steps than with a direct solver;
- many linear iterations for each Newton iteration (`nli/nni`). With a good preconditioner they
  are 1 to 3. If the problem is mildly stiff, 5 to 10 without a preconditioner are normal, too.

To be sure, compare a smaller case with a direct solver, or repeat the integration with a smaller
`tolerance` of the Krylov method (0.005 instead of 0.05). If the solutions differ by more than your
tolerance, improve the preconditioner, increase the maximum dimension, or use KLU.

### Options of the incomplete LU preconditioner

Start with these values:

| Option | Start with | Meaning |
| ------ | ---------- | ------- |
| `ml`, `mu` | the half-bandwidths of the matrix | outside of this band, elements are not calculated |
| `lenpfac` | nonzero elements in a row, + 1: 6 in 2D, 8 in 3D | space for the matrix |
| `lenplufac` | 12 | space for the factors |
| `lfil` | 0 (default): `(lenpfac + lenplufac)/2` | largest number of elements in each row of the factors: `lfil` in L, `lfil - 1` in U, and the diagonal |
| `tolilut` | 0.001 (default) | elements below this relative size are dropped |
| `row_norm` | true (default) | scales the rows of the matrix by their norms |

`lfil` counts all the elements of a row, not only the fill-in. If it is smaller than the number of
nonzero elements that the matrix has in a row on one side of the diagonal, some of these are dropped,
too. The default uses the space that `lenpfac` and `lenplufac` reserve, so that the factors always
fit. The measurements below used `lfil = 5`; the default takes about the same time.

Keep `row_norm` if you use `tolilut`. In a DAE, the rows of the differential equations are often much
larger than those of the algebraic ones. Without the scaling, couplings that matter can look small and be
dropped, and the integration can need very many steps.

With several unknowns at each point, add the couplings between them to `lenpfac`. If the space is
too small, the integration ends with `DASKR_PRECONDITIONER_SPACE`, possibly late: increase `lenpfac`
(or `lenplufac`, if you set `lfil`). A larger `lfil` or `lenplufac` and a smaller `tolilut` make the
preconditioner better, but more expensive.

## Measured times

Times in ms, for one integration with `rtol = atol = 1e-5`. Finite differences for the matrix,
except where the table says `jac`. Linux (Xeon Platinum 8573C), gfortran 14, OpenBLAS with one
thread. The fastest solver is in bold.

**Full matrix, with `jac`**

| Equations | dense | dense, LAPACK |
| ---: | ---: | ---: |
| 20 | **0.17** | 0.20 |
| 100 | 3.28 | **2.23** |
| 400 | 148 | **49.5** |
| 800 | 1314 | **280** |

**Full band, 2000 equations, with `jac`**

| Half-bandwidth | banded | banded, LAPACK | KLU |
| ---: | ---: | ---: | ---: |
| 1 | 12.7 | 15.5 | **11.7** |
| 10 | **18.8** | 21.3 | 24.2 |
| 50 | 77.0 | **65.5** | 148 |
| 100 | 213 | **140** | 442 |

**Heat equation in 2D**

| Equations | banded | banded, LAPACK | KLU | Krylov, none | Krylov, banded | Krylov, ILU |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 400 | 4.66 | 5.15 | **2.68** | 2.73 | 3.94 | 3.78 |
| 6400 | 384 | 330 | **100** | 298 | 334 | 156 |
| 25600 | 5183 | 3151 | **759** | 3972 | 10990 | 1115 |

**Heat equation in 3D**

| Equations | banded | banded, LAPACK | KLU | Krylov, none | Krylov, banded | Krylov, ILU |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 512 | 13.7 | 16.1 | 3.51 | **1.71** | 2.46 | 8.76 |
| 4096 | 1152 | 728 | 247 | **27.0** | 43.1 | 244 |
| 13824 | 21640 | 8091 | 5825 | **151** | 193 | 1774 |

**Food web in 2D: diffusion and fast reactions**

| Equations | banded | banded, LAPACK | KLU | Krylov, none | Krylov, banded | Krylov, ILU |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 800 | 25.7 | 25.9 | 17.5 | 168 | 12.3 | **9.52** |
| 3200 | 264 | 233 | 130 | 703 | 112 | **56.2** |
| 12800 | 4247 | 2528 | 1104 | 3030 | 1996 | **384** |

### KLU and SuperLU

Times in ms, as above, but from another machine (Intel Xeon, 2.10 GHz), so that they cannot be
compared with those of the other tables.

| Problem | Equations | KLU | SuperLU |
| ------- | ---: | ---: | ---: |
| Heat equation in 2D | 6400 | **83** | 124 |
| | 25600 | **631** | 667 |
| | 102400 | 9687 | **5479** |
| Heat equation in 3D | 1728 | **33** | 49 |
| | 4096 | **243** | 252 |
| | 8000 | 2196 | **806** |
| | 21952 | 22915 | **6475** |
| Food web in 2D | 3200 | **120** | 144 |
| | 12800 | **1062** | 1094 |
| | 28800 | 4693 | **3030** |

The residuals of these problems are cheap. If yours is expensive, the solvers that call it less
often gain more: for the 2D heat equation with 6400 equations, KLU called it 184 times, the
banded solver 2340 times, and the Krylov method with ILU 2145 times.

The [complete results](https://github.com/HugoMVale/daskr/tree/main/benchmark/linear_solvers/results),
for Linux, macOS and Windows, lead to the same choices. To run the benchmark on your machine
(about 5 minutes):

```sh
python benchmark/linear_solvers/run.py
```
