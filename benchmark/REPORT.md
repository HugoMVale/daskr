# daskr vs SUNDIALS IDA: benchmark report

Date: 2026-12-21. Machine: Intel i5-8400 (6 cores), WSL2; gfortran 15.3, gcc 15.2;
SUNDIALS 7.9.0 built from source with the flags of daskr (`-O3`, double precision,
32-bit indices). Detailed tables: [results/summary.md](results/summary.md); raw data:
`results/*.csv`; figures: `results/figures/`. How to reproduce: [README.md](README.md).

## Setup

Three solvers integrate the same problems through the same C callbacks
(`include/bench_problem.h`, `include/bench_solver.h`):

| Backend | Code |
|---|---|
| `daskr` | the modernized library, through its C API |
| `ddaskr` | the original FORTRAN 77 `ddaskr.f`, linked with the same BLAS |
| `ida` | SUNDIALS IDA 7.9 (dense, band, SPGMR) |

The comparison of `daskr` with `ddaskr` separates regressions of the modernization
from properties of the DASKR algorithm. The error is the mixed error of the Test Set for
IVP solvers, measured at every output point where a reference exists (`mescd_out`):
closed forms (linear, pendulum, semi-discrete heat), Test Set references (Robertson,
Akzo, transistor, Andrews, car axis), tight-tolerance runs of both codes (food web, to
about 1e-12).

Problems: linear (closed form), Robertson, Akzo Nobel, transistor amplifier, pendulum
(index 1, 2, GGL, 3), Andrews (index 3 scaled, index 3 raw, index 2), car axis, 2D heat
(n = 10..80, neq up to 6400), food web (n = 10..40, neq up to 3200). 1296 runs in total
(218 s).

## Main results

1. **The modernization preserves the numerical behavior exactly.** In 428 configurations
   (every problem, tolerance, linear solver, Jacobian type, initial-condition mode,
   roots, constraints, matched options), `daskr` and `ddaskr` have identical counters
   (steps, residual calls, Jacobians, error-test and convergence failures, Newton and
   Krylov iterations, preconditioner solves, root evaluations), identical errors, root
   times, final order and step, and identical failure points. Timings are equal within
   noise.

2. **daskr is as efficient as IDA.** At equal accuracy (geometric mean over the common
   accuracy range, analytic Jacobian):

   | problem | time daskr/IDA | residual calls daskr/IDA |
   |---|---|---|
   | robertson | 0.81 | 0.89 |
   | akzo | 0.82 | 0.92 |
   | linear | 0.85 | 0.97 |
   | pendulum (i1, i2, GGL, i3) | 0.90–0.95 | 0.99–1.03 |
   | caraxis | 0.92 | 0.99 |
   | foodweb (band) | 0.97 | 1.00 |
   | andrews_i2 | 1.09 | 1.01 |
   | transistor | 1.09 | 1.09 |
   | andrews | 1.18 | 1.05 |
   | heat (band, n = 10) | 1.23 | 1.01 |

   The work (residual calls) is within 10% of IDA on every problem. The two codes share
   the BDF step, order and error-test logic (verified in the source: same formulas in
   `DDSTP` and in IDA), and often take the same number of steps. Time differences come
   from the per-step overhead: daskr is faster on small dense problems, slightly slower on
   small band problems (heat n = 10: about 1.5 µs per step more), and equal or faster
   for large band problems (heat n = 80: 0.63 s vs 0.67 s).

3. **Krylov (SPIGMR vs SPGMR)**: equivalent at matched settings, with one caveat. With a
   weak preconditioner (the diagonal one of heat) and the default linear tolerance
   `eplin = 0.05`, both codes are sensitive to the inexact linear solves; heat n = 80 is
   an outlier for daskr (351 steps vs 180 for IDA, 2.7× the time), while food web n = 20
   favors daskr (814 steps vs 1838). With `eplin` ≤ 0.01 the two codes agree within 1–2%
   (heat n = 80: 129 vs 132 steps). The linear tolerance tests are equivalent (the
   `sqrt(N)` norm factor of SUNDIALS is accounted for). One small systematic difference
   remains unexplained: at equal steps and Newton iterations, daskr uses 14–19% more
   Krylov iterations on heat n = 90, 100.

4. **Features** (all three codes):
   - root finding: same roots, error 1e-6 at rtol 1e-6 and 4e-11 at 1e-10 on the linear
     problem; root-function evaluations within 20% of IDA;
   - initial conditions (`DASKR_IC_ALGEBRAIC`): converges for perturbations up to 10%
     on all problems tried, fails at 50% on the food web (IDA too);
   - constraints y ≥ 0: same behavior;
   - threads: 8 concurrent integrations give results bitwise equal to serial runs, for
     daskr and IDA (the original also passed here, because its `SAVE` variables get the
     same values in every thread; its root finder keeps state in `SAVE` variables and is
     not safe, which this test, without roots, does not show);
   - runs are deterministic.

## Limitations found (shared by DASKR and IDA unless stated)

1. **Index 3 needs scaled tolerances.** Andrews' mechanism with a scalar `atol` fails at
   t = 0 in all three codes: excluding the index-2/3 variables from the error test does
   not exclude them from the Newton convergence test, and their increments (rounding
   noise / h²) prevent convergence. Per-component `atol` (1 for positions, 1e3, 1e5, 30
   for velocities, accelerations, multipliers) fixes it; the index-2 form needs no
   scaling. Pendulum and car axis at index 3 work, with errors well above the tolerance
   in the excluded variables.

2. **Transistor amplifier: very many error-test failures** (up to 88% of the steps at
   rtol 1e-8; counts erratic in the tolerance, 78 063 steps for daskr and 122 783 for IDA
   at 1e-8). Cause: an algebraic combination of components (y7 + y8) amplifies the
   local error of y6 by up to 345, and it cannot be excluded from the error test because
   no single component is algebraic. After a change of variables and the exclusion of
   that combination, the step count drops from 78 063 to 3541 (daskr) and from 122 783 to
   3601 (IDA). The Test Set reports the same behavior for DDASSL (about 40% rejected steps).
   Step counts on this problem are chaotic (a 5e-4 change of ydot0 changes them 3×) and
   unsuitable for a one-to-one comparison.

3. **Finite-difference Jacobian near the domain boundary.** Akzo with the
   finite-difference Jacobian at rtol 1e-4 fails in daskr and ddaskr (IDID = -10, the
   residual refuses y2 < 0 at a perturbed point), not in IDA, which chooses its
   increments differently. pendulum_i3 with the finite-difference Jacobian fails at 1e-4
   (all) and 1e-6 (daskr, ddaskr).

4. **`DASKR_IC_Y` (y from ydot)** needs a nonsingular dG/dy: it fails on Robertson, Akzo
   and pendulum_i1 in all codes. Expected, but the documentation could say so.

5. **Constraints act only on all components during the integration.** In daskr (as in
   the original) the per-component `constraints` array applies to the initial-condition
   calculation and the check of y0; during the integration only `nonnegative` (all
   components) exists. IDA applies per-component constraints during the integration.
   The C header documents `constraints` as "sign constraints" without saying that they
   do not act during the integration.

6. IDA-only: pendulum_i1 at rtol 1e-2 fails with IDA (convergence), not with DASKR.

## Defects found

No defect in the library. The benchmark found and fixed defects in its own code (backend
mappings, error measures). Suggestions for the library:

- document the scope of `constraints` (limitation 5) and the requirement of
  `DASKR_IC_Y` (limitation 4);
- document, for index-2/3 problems, that excluding variables from the error test needs
  scaled tolerances for the Newton test (limitation 1);
- for Krylov with a weak preconditioner, recommend a smaller `eplin` (0.01–0.02) or a
  larger `maxl` (result 3);
- in release builds, gfortran warns that `rho`, `snormw`, `terkm1`, `est`, `knew`,
  `erkm1` "may be used uninitialized" in `src/`: worth checking that each is set on
  every path.
