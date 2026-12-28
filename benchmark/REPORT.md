# daskr vs SUNDIALS IDA: benchmark report

Date: 2026-12-21. Machine: Intel i5-8400 (6 cores), WSL2; gfortran 15.3, gcc 15.2;
SUNDIALS 7.9.0 built from source with the flags of daskr (`-O3`, double precision,
32-bit indices). Detailed tables: [results/summary.md](results/summary.md); raw data:
`results/*.csv`; figures: `results/figures/`. How to reproduce: [README.md](README.md).

**Status of this report.** The measurements are those of the version just before 0.2.0. An
independent check on 24 December 2026, with the current code on another machine (Xeon, gfortran 13),
repeated all 1296 runs: with the direct solvers, the numbers of steps, residuals and matrices are the
same. What is different now is marked with "now" in the text.

## Setup

Three solvers integrate the same problems through the same C callbacks
(`include/bench_problem.h`, `include/bench_solver.h`):

| Backend | Code |
|---|---|
| `daskr` | the modernized library, through its C API |
| `ddaskr` | the original FORTRAN 77 `ddaskr.f`, with the same vector operations as `daskr` (now those of the library, which needs no BLAS) |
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
   accuracy range, analytic Jacobian). Now, on the other machine, the ratios of the small dense
   problems are 0.9 to 1.2:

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

   The work (residual calls) is within about 10% of IDA on these problems. (`andrews_raw` is not in
   the table: almost all its runs fail in all the codes.) The two codes share
   the BDF step, order and error-test logic (verified in the source: same formulas in
   `DDSTP` and in IDA), except in the first steps: DASKR raises the order and doubles h
   after the first step, IDA after the second. They often take the same number of steps.
   Time differences come from the per-step overhead: daskr is faster on small dense
   problems, slightly slower on small band problems (heat n = 10: about 1.5 µs per step
   more), and equal or faster for large band problems (heat n = 80: 0.63 s vs 0.67 s).

3. **Krylov (SPIGMR vs SPGMR)**: equivalent at matched settings, with one caveat. With a
   weak preconditioner (the diagonal one of heat), the numbers of steps of both codes change
   strongly with small changes of the tolerance, or even of the rounding: a single run says
   little. Geometric means over 17 tolerances between 3e-5 and 3e-6, now, with matched settings:
   heat n = 80, 206 steps for daskr and 205 for IDA; food web n = 20, 868 and 1170. With the
   default settings, which differ (IDA does no restarts), the food web takes 868 and 1877 steps.
   The linear tolerance tests are equivalent (the
   `sqrt(N)` norm factor of SUNDIALS is accounted for).

   The Krylov solvers themselves are identical. The remaining difference lies in how a
   solve that needs no iteration is passed to the Newton iteration. At matched settings
   on heat, daskr uses 13% more Krylov iterations than IDA (geometric mean over 153
   configurations, n = 50..100, rtol = atol = 3e-6..1e-4; 95% interval 1.05–1.22), and
   7% more per Newton iteration. The analysis (scratch code, not in the repository):
   - The same linear systems were solved with both solvers: the 318 systems of a daskr
     run and the 314 of an IDA run (heat n = 100, rtol 1e-5). `DSPIGM` and SUNDIALS SPGMR,
     configured as IDA uses it, take the same number of iterations on every system, with
     the same restarts and failures. Both counters count Arnoldi steps, restarts
     included.
   - The two runs solve different systems because their step sequences differ from step
     2 on. DASKR raises the order and doubles h after the first step, IDA after the second
     (`IDACompleteStep` in `ida.c`). The equal step counts at n = 90, 100 are therefore a
     coincidence of totals.
   - The cause is the solve whose preconditioned residual already meets the tolerance
     before any iteration. This happens in most second Newton iterations (89 of 90 at
     n = 100). `DSPIGM` then returns a zero correction; IDA returns P⁻¹b and applies it.
     With IDA's choice in a copy of `ddaskr.f`, the gap disappears: 0.97× IDA (interval
     0.91–1.04) and 1.01× per Newton iteration. Linear convergence failures drop from 391
     to 237. IDA's rule for the first steps, applied instead, changes nothing measurable.
   - The same choice makes daskr better on the food web. With P⁻¹b applied, daskr needs
     52% more Krylov iterations and 25% more steps there, about as many as IDA (36
     configurations). The accuracy is the same in all variants on both problems. Without
     a preconditioner there is no difference (0.99×).

   DASKR's choice is therefore not a defect: its effect depends on the problem, and this
   benchmark gives no reason to change it.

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
   for velocities, accelerations, multipliers) fixes it, except at relative tolerances below about
   3e-9, where all three codes still fail; the index-2 form needs no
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
   and pendulum_i1 in all codes, as expected. The documentation says so now.

5. **Constraints act only on all components during the integration.** In daskr (as in
   the original) the per-component `constraints` array applies to the initial-condition
   calculation and the check of y0; during the integration only `nonnegative` (all
   components) exists. IDA applies per-component constraints during the integration.
   The documentation says so now.

6. IDA-only: pendulum_i1 at rtol 1e-2 fails with IDA (convergence), not with DASKR.

7. **The convergence failures of IDA in the tables are too high.** They include the retries with a
   new Jacobian, which daskr does not count. The code of the benchmark is corrected now; the tables
   are not.
