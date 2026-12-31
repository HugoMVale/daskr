# daskr vs SUNDIALS IDA: benchmark report

Date: 2026-12-30 (commit 590383e). Machine: Intel i5-8400 (6 cores), WSL2; gfortran 15.3, gcc 15.2;
SUNDIALS 7.9.0 built from source with the flags of daskr (`-O3`, double precision,
32-bit indices). Detailed tables: [results/summary.md](results/summary.md); raw data:
`results/*.csv`; figures: `results/figures/`. How to reproduce: [README.md](README.md).

**Status of this report.** All the results were computed again on 30 December 2026, on the same
machine as those of 21 December (the version just before 0.2.0), with the 17 problems that were
missing from the Test Set. The analyses marked "21 December" (Krylov, and the change of variables of
the transistor amplifier, with the figures `transistor_*.png`) were not repeated.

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
closed forms (linear, pendulum, semi-discrete heat), Test Set references (its 22 problems),
tight-tolerance runs of both codes (food web).

Problems: the 22 problems of the Test Set for IVP Solvers (table in [README.md](README.md)), with
Andrews in three forms (index 3 scaled, index 3 raw, index 2). Besides them: linear (closed form),
pendulum (index 1, 2, GGL, 3), 2D heat (n = 10..80, neq up to 6400), food web (n = 10..40, neq up to
3200). 2289 runs in total (about 8 minutes).

## Main results

1. **The modernization preserves the numerical behavior exactly.** In 759 configurations (every
   problem, tolerance, linear solver, Jacobian type, initial-condition mode, roots, constraints,
   matched options), `daskr` and `ddaskr` have identical counters (steps, residual calls, Jacobians,
   error-test and convergence failures, Newton and Krylov iterations, preconditioner solves, root
   evaluations), identical errors, root times, final order and step, and identical failure points.
   The time of `daskr` is 0.98 times that of `ddaskr` (geometric mean over all the work-precision
   runs). By problem, it is between 0.81 (water) and 1.23 (linear, runs of less than 0.1 ms).

   The step counts of both codes are not those of 21 December, because the norm and the dot products
   of the library, which both use, round differently now. The unmodified original code changed in
   the same way, and the steps of IDA did not change. By problem, the difference is less than 1.5%
   on average (up to 15% in single runs), except for the transistor amplifier, whose counts are
   chaotic (see below).

2. **daskr is as efficient as IDA, and faster on most problems.** At equal accuracy (geometric mean over
   the common accuracy range, analytic Jacobian):

   | problem | time daskr/IDA | residual calls daskr/IDA |
   |---|---|---|
   | robertson | 0.74 | 0.91 |
   | water | 0.74 | 0.87 |
   | orego | 0.76 | 0.95 |
   | linear | 0.78 | 0.97 |
   | akzo | 0.80 | 0.92 |
   | e5 | 0.80 | 0.98 |
   | vdpol | 0.80 | 1.00 |
   | caraxis | 0.81 | 0.99 |
   | ringmod | 0.81 | 0.94 |
   | pendulum_ggl | 0.82 | 1.01 |
   | hires | 0.83 | 1.01 |
   | pendulum_i1 | 0.84 | 1.02 |
   | pollu | 0.87 | 1.01 |
   | pendulum_i2 | 0.87 | 1.03 |
   | pendulum_i3 | 0.88 | 1.02 |
   | pump | 0.91 | 1.08 |
   | nand | 0.92 | 1.04 |
   | emep | 0.93 | 0.98 |
   | tba | 0.93 | 0.93 |
   | fekete | 0.95 | 1.00 |
   | transistor | 0.96 | 1.04 |
   | andrews_i2 | 0.97 | 1.01 |
   | crank | 0.97 | 1.01 |
   | foodweb (band) | 0.97 | 0.96 |
   | plei | 0.97 | 1.04 |
   | andrews | 1.00 | 1.05 |
   | heat (band, n = 10) | 1.01 | 1.01 |
   | wheel | 1.07 | 1.14 |
   | medakzo (band) | 1.12 | 1.16 |
   | beam | 1.13 | 1.22 |

   The time ratio is below 1 for 25 of the 30 problems; its geometric mean is 0.89. The work
   (residual calls) is within about 10% of IDA, except for beam, medakzo and wheel (more) and water
   (less). (`andrews_raw` is not in the table: almost all its runs fail in all the codes.) Two of
   the ratios say little. For beam, the error of the runs with loose tolerances is erratic, and at
   more than 3 digits the curves of the two codes are close. For pump, the error hardly depends on
   the tolerance. The two codes share the BDF step, order and error-test logic (verified in the
   source: same formulas in `DDSTP` and in IDA), except in the first steps: DASKR raises the order
   and doubles h after the first step, IDA after the second. They often take the same number of
   steps. Time differences come from the per-step overhead: daskr is faster on small dense problems,
   and about equal on heat and the food web (heat n = 10: about 6 µs per step in both; heat n = 80:
   0.62 s vs 0.65 s).

3. **Krylov (SPIGMR vs SPGMR)**: equivalent at matched settings, with one caveat. With a
   weak preconditioner (the diagonal one of heat), the numbers of steps of both codes change
   strongly with small changes of the tolerance, or even of the rounding: a single run says
   little. Geometric means over 17 tolerances between 3e-5 and 3e-6, with matched settings:
   heat n = 80, 217 steps for daskr and 213 for IDA; food web n = 20, 857 and 1158. With the
   default settings, which differ (IDA does no restarts), 217 and 306 steps for heat, 857 and 1884 for
   the food web. The linear tolerance tests are equivalent (the
   `sqrt(N)` norm factor of SUNDIALS is accounted for).

   The Krylov solvers themselves are identical. (This analysis is of 21 December.) The remaining difference lies in how a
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
   - root finding: same roots; errors of the two roots of the linear problem 4e-7 and 4e-6 at rtol 1e-6,
     4e-11 and 2e-9 at 1e-10; root-function evaluations within about 20% of IDA;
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

2. **Transistor amplifier: very many error-test failures** (up to 97% of the steps; counts erratic
   in the tolerance, 302 249 steps for daskr and 122 783 for IDA at 1e-8; on 21 December, with
   another rounding of the norm, 78 063 for daskr). Cause: an algebraic combination of components
   (y7 + y8) amplifies the local error of y6 by up to 345, and it cannot be excluded from the error
   test because no single component is algebraic. After a change of variables and the exclusion of
   that combination, the step count dropped (21 December) from 78 063 to 3541 (daskr) and from 122
   783 to 3601 (IDA). The Test Set reports the same behavior for DDASSL (about 40% rejected steps).
   Step counts on this problem are chaotic (a 5e-4 change of ydot0 changes them 3×) and unsuitable
   for a one-to-one comparison.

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

7. **Failures in the 17 new problems.** `fekete` and `crank` fail at tolerances of about 3e-9 and below
   in all three codes. `ringmod` fails at 1e-2 in all three. `plei` fails at 1e-2 in daskr and ddaskr
   (repeated error-test failures); IDA ends that run, but with a useless result (error above 1e6).

8. **Points about the new problems.** `tba` was run only down to 1e-6, and once per configuration,
   because it is expensive (2 s per run at 1e-6). The integration runs across the discontinuities of
   `medakzo`, `emep`, `pump`, `tba` and `nand`, where the driver of the Test Set restarts.