!-----------------------------------------------------------------------------------------
! Adapted from original Fortran code in `original/solver/ddaskr.f`
!-----------------------------------------------------------------------------------------

module daskr_driver
!! The legacy driver [[ddaskr]], with the calling sequence of the original DASKR.

   use daskr_kinds, only: dp, zero, one
   use daskr_legacy, only: legacy_init, legacy_problem, legacy_set_jac, legacy_set_jack
   use daskr_problem, only: ddaskr_psol_t, ddaskr_res_t, ddaskr_rt_t
   use daskr_statistics, only: solver_statistics
   use daskr_status_codes, only: idid_illegal_input, illegal_atol, illegal_hmax, &
      illegal_icnstr, illegal_ic_controls, illegal_id, illegal_epli, illegal_info, &
      illegal_kmp, illegal_liw, illegal_lrw, illegal_maxl, illegal_maxord, illegal_ml, &
      illegal_mu, illegal_neq, illegal_nrmax, illegal_nrt, illegal_rtol, &
      illegal_tol_zero, illegal_tout_equal_t, illegal_y_constraints
   use daskr_workspace, only: iwloc_icns, iwloc_ierr, iwloc_irfnd, iwloc_jcalc, iwloc_k, &
      iwloc_kmp, iwloc_kold, iwloc_leniw, iwloc_leniwp, iwloc_lenrw, iwloc_lenwp, &
      iwloc_lid, iwloc_liwp, iwloc_lrwp, iwloc_lsoff, iwloc_maxl, iwloc_miter, iwloc_ml, &
      iwloc_mtype, iwloc_mu, iwloc_mxnh, iwloc_mxnit, iwloc_mxnj, iwloc_mxord, &
      iwloc_ncfl, iwloc_ncfn, iwloc_ncphi, iwloc_netf, iwloc_nje, iwloc_nli, iwloc_nni, &
      iwloc_nonneg, iwloc_npd, iwloc_nps, iwloc_nre, iwloc_nrmax, iwloc_nrtfn, iwloc_ns, &
      iwloc_nst, iwloc_nstl, iwloc_phase, rwloc_alpha, rwloc_beta, rwloc_cj, &
      rwloc_cjold, rwloc_delta, rwloc_epcon, rwloc_epin, rwloc_epli, rwloc_gamma, &
      rwloc_h, rwloc_hmax, rwloc_hold, rwloc_psi, rwloc_round, rwloc_rsqrn, rwloc_s, &
      rwloc_sigma, rwloc_sqrn, rwloc_stol, rwloc_t0, rwloc_tlast, rwloc_tn, rwloc_tstop
   use daskr_norms, only: dcnst0
   use daskr_bdf, only: bdf_state
   use daskr_nonlinear, only: newton_state
   use daskr_linear_solver, only: direct_solver
   use daskr_roots, only: root_state
   use daskr_state, only: solver_state
   implicit none
   private

   public :: ddaskr

   type :: workspace_map
   !! Quantities of the layout of `rwork` and `iwork`, which are computed on the first
   !! call and kept in `iwork`, or computed on every call from them.
      integer :: lid = 0
         !! position of the `id` array in `iwork`
      integer :: ncphi = 0
         !! number of columns of `phi`
      integer :: nonneg = 0
         !! non-negativity flag (`info(10) = 2` or `3`)
      integer :: icnflg = 0
         !! constraint checking flag in the initial condition calculation
      integer :: iindex = 1
         !! `0` if all variables are differential (`id`), `1` otherwise
      integer :: lsavr = 0, le = 0, lwt = 0, lvt = 0, lphi = 0
         !! positions in `rwork` of `savr`, `e`, `wt`, `vt` and `phi`
      integer :: lr0 = 0, lr1 = 0, lrx = 0, lwm = 0
         !! positions in `rwork` of the values of the root functions (`r0`, `r1`, `rx`)
         !! and of `wm`
   end type workspace_map

contains

   subroutine ddaskr(res, neq, t, y, yprime, tout, info, rtol, atol, idid, rwork, lrw, &
                    iwork, liw, rpar, ipar, jac, psol, rt, nrt, jroot)
   !! This code solves a system of differential/algebraic equations of the form
   !!
   !! $$ G(t,y,\dot{y}) = 0 $$
   !!
   !! using a combination of Backward Differentiation Formula (BDF) methods and a choice
   !! of two linear system solution methods: direct (dense or band) or Krylov (iterative).
   !! This version is in double precision.
   !!
   !! Authors: Linda R. Petzold, Peter N. Brown, Alan C. Hindmarsh, and Clement W. Ulrich,
   !! Center for Computational Sciences & Engineering, L-316, Lawrence Livermore National
   !! Laboratory, P.O. Box 808, Livermore, CA 94551.
   !!
   !! ## Usage
   !!
   !! ```fortran
   !! call ddaskr(res, neq, t, y, yprime, tout, info, rtol, atol, idid, rwork, lrw, iwork,
   !! &
   !!            liw, rpar, ipar, jac, psol, rt, nrt, jroot)
   !! ```
   !!
   !! Quantities which may be altered by the code are: `t`, `y(*)`, `yprime(*)`,
   !! `info(1)`, `rtol`, `atol`, `idid`, `rwork(*)`, `iwork(*)`.
   !!
   !! ## Overview
   !!
   !! The DASKR solver uses the backward differentiation formulas of orders one through
   !! five to solve a system of the form \(G(t,y,\dot{y}) = 0\) for `y` and `yprime`.
   !! Values for `y` and `yprime` at the initial time must be given as input. These values
   !! should be consistent, that is, if `t`, `y`, `yprime` are the given initial values,
   !! they should satisfy \(G(t,y,\dot{y}) = 0\). However, if consistent values are not
   !! known, in many cases you can have DASKR solve for them -- see `info(11)`. (This and
   !! other options are described in detail below.)
   !!
   !! Normally, DASKR solves the system from `t` to `tout`. It is easy to continue the
   !! solution to get results at additional `tout`. This is the interval mode of
   !! operation. Intermediate results can also be obtained easily by specifying `info(3)`.
   !!
   !! On each step taken by DASKR, a sequence of nonlinear algebraic systems arises. These
   !! are solved by one of two types of methods:
   !!
   !! * a Newton iteration with a direct method for the linear systems involved
   !!   (`info(12) = 0`), or
   !! * a Newton iteration with a preconditioned Krylov iterative method for the linear
   !!   systems involved (`info(12) = 1`).
   !!
   !! The direct method choices are dense and band matrix solvers, with either a
   !! user-supplied or an internal difference quotient Jacobian matrix, as specified by
   !! `info(5)` and `info(6)`. In the band case, `info(6) = 1`, you must supply
   !! half-bandwidths in `iwork(1)` and `iwork(2)`.
   !!
   !! The Krylov method is the Generalized Minimum Residual (GMRES) method, in either
   !! complete or incomplete form, and with scaling and preconditioning. The method is
   !! implemented in an algorithm called SPIGMR. Certain options in the Krylov method case
   !! are specified by `info(13)` and `info(15)`.
   !!
   !! If the Krylov method is chosen, you may supply a pair of routines, `jac` and `psol`,
   !! to apply preconditioning to the linear system. If the system is \(A x = b\), the
   !! matrix is \(A = \partial G/\partial y + c_j \, \partial G/\partial \dot{y}\) (of
   !! order `neq`). This system can then be preconditioned in the form \(P^{-1} A x =
   !! P^{-1} b\), with left preconditioner \(P\). (DASKR does not allow right
   !! preconditioning.) Then the Krylov method is applied to this altered, but equivalent,
   !! linear system, hopefully with much better performance than without preconditioning.
   !! (In addition, a diagonal scaling matrix based on the tolerances is also introduced
   !! into the altered system.)
   !!
   !! The `jac` routine evaluates any data needed for solving systems with coefficient
   !! matrix \(P\), and `psol` carries out that solution. In any case, in order to improve
   !! convergence, you should try to make \(P\) approximate the matrix \(A\) as much as
   !! possible, while keeping the system \(P x = b\) reasonably easy and inexpensive to
   !! solve for \(x\), given a vector \(b\).
   !!
   !! While integrating the given DAE system, DASKR also searches for roots of the given
   !! constraint functions \(R_i(t,y,\dot{y})\) given by `rt`. If DASKR detects a sign
   !! change in any \(R_i(t,y,\dot{y})\), it will return the intermediate value of `t` and
   !! `y` for which \(R_i(t,y,\dot{y}) = 0\). Caution: if some \(R_i\) has a root at or
   !! very near the initial time, DASKR may fail to find it, or may find extraneous roots
   !! there, because it does not yet have a sufficient history of the solution.
   !!
   !! ## Input: what to do on the first call
   !!
   !! The first call of the code is defined to be the start of each new problem. Read
   !! through the descriptions of all the following items, provide sufficient storage
   !! space for designated arrays, set appropriate variables for the initialization of the
   !! problem, and give information about how you want the problem to be solved. The
   !! arguments `res`, `neq`, `t`, `y`, `yprime`, `tout`, `jac`, `psol`, `rt`, `nrt` and
   !! `jroot` are described with the declarations of the arguments. The remaining items
   !! are described here.
   !!
   !! ### `info`
   !!
   !! Use the `info` array to give the code more details about how you want your problem
   !! solved. The simplest use of DASKR corresponds to setting all entries of `info` to 0.
   !!
   !! | Entry | Meaning | Values |
   !! |:-----:|---------|--------|
   !! | `info(1)` | Enables the code to initialize itself; you must set it to indicate the start of every new problem. | `0`: first call for this problem (continuation calls: see below), `1` after an interrupted task, once you have taken the appropriate action |
   !! | `info(2)` | Type of the error tolerances `rtol`, `atol`. | `0`: both scalars; `1`: both arrays of length `neq` |
   !! | `info(3)` | Output mode. | `0`: solution only at `tout` (interval-output mode); `1`: also at the next intermediate step (intermediate-output mode) |
   !! | `info(4)` | Stop condition `tstop`. | `0`: no restriction on `t`; `1`: define the stopping point by setting `rwork(1) = tstop` |
   !! | `info(5)` | Used only when `info(12) = 0` (direct methods). Evaluation of the matrix of partial derivatives. | `0`: by numerical differences; `1`: provide subroutine `jac` |
   !! | `info(6)` | Used only when `info(12) = 0` (direct methods). Structure of the matrix of partial derivatives. | `0`: full (dense) matrix; `1`: banded matrix, with `iwork(1) = ml` and `iwork(2) = mu` |
   !! | `info(7)` | Maximum step size. | `0`: code decides; `1`: define `hmax` by setting `rwork(2) = hmax` |
   !! | `info(8)` | Initial step size. | `0`: code defines its own; `1`: define `h0` by setting `rwork(3) = h0` |
   !! | `info(9)` | Maximum method order `maxord`. | `0`: default 5; `1`: define it by setting `iwork(3) = maxord` (`1 <= maxord <= 5`) |
   !! | `info(10)` | Inequality constraints on the solution. | `0`: none; `1`: constraint checking in the initial condition calculation; `2`: non-negativity of `y` enforced during the integration; `3`: both `1` and `2` |
   !! | `info(11)` | Consistency of the initial `t`, `y`, `yprime`. | `0`: consistent; `1`: calculate option 1 (given \(y_d\), find \(y_a\) and \(\dot{y}_d\)); `2`: calculate option 2 (given \(\dot{y}\), find \(y\)) |
   !! | `info(12)` | Linear system solver. | `0`: direct methods (dense or band); `1`: Krylov method, and check the settings of `info(13)` and `info(15)` |
   !! | `info(13)` | Used when `info(12) = 1`. Krylov parameters `maxl`, `kmp`, `nrmax`, `epli`. | `0`: default values; `1`: set `iwork(24) = maxl`, `iwork(25) = kmp`, `iwork(26) = nrmax`, `rwork(10) = epli` |
   !! | `info(14)` | Used with `info(11) > 0`. Return after the initial condition calculation. | `0`: proceed to the integration; `1`: return with `idid = 4` |
   !! | `info(15)` | Used when `info(12) = 1`. Whether `psol` needs prior preparation. | `0`: `psol` operates with no prior preparation (no `jac` routine); `1`: supply a `jac` routine to evaluate and preprocess any required Jacobian data |
   !! | `info(16)` | Exclusion of algebraic variables from the error test. | `0`: control errors locally on all the variables; `1`: exclude the algebraic variables (requires `id`, see below) |
   !! | `info(17)` | Used when `info(11) > 0`. Heuristic controls of the initial condition calculation. | `0`: default values; `1`: set `iwork(32:35)`, `rwork(14:15)` (see below) |
   !! | `info(18)` | Printing in the initial condition calculation. It has no effect: the code does no printing. | `0`, `1` or `2` (checked, then ignored) |
   !!
   !! Details of each entry follow.
   !!
   !! * **`info(1)`.** This parameter enables the code to initialize itself. You must set
   !!   it to indicate the start of every new problem.
   !!
   !! * **`info(2)`.** How much accuracy you want of your solution is specified by the
   !!   error tolerances `rtol` and `atol`. The simplest use is to take them both to be
   !!   scalars. To obtain more flexibility, they can both be arrays. The code must be
   !!   told your choice.
   !!
   !! * **`info(3)`.** The code integrates from `t` in the direction of `tout` by steps.
   !!   If you wish, it will return the computed solution and derivative at the next
   !!   intermediate step (the intermediate-output mode) or `tout`, whichever comes first.
   !!   This is a good way to proceed if you want to see the behavior of the solution. If
   !!   you must have solutions at a great many specific `tout` points, this code will
   !!   compute them efficiently.
   !!
   !! * **`info(4)`.** To handle solutions at a great many specific values `tout`
   !!   efficiently, this code may integrate past `tout` and interpolate to obtain the
   !!   result at `tout`. Sometimes it is not possible to integrate beyond some point
   !!   `tstop` because the equation changes there or it is not defined past `tstop`. Then
   !!   you must tell the code this stop condition, by setting `info(4) = 1` and `rwork(1)
   !!   = tstop`.
   !!
   !! * **`info(5)`.** Used only when `info(12) = 0` (direct methods). To solve
   !!   differential/algebraic systems you may wish to use a matrix of partial derivatives
   !!   of the system of differential equations. If you do not provide a subroutine to
   !!   evaluate it analytically (see the description of `jac`), it will be approximated
   !!   by numerical differencing in this code. Although it is less trouble for you to
   !!   have the code compute partial derivatives by numerical differencing, the solution
   !!   will be more reliable if you provide the derivatives via `jac`. Usually numerical
   !!   differencing is more costly than evaluating derivatives in `jac`, but sometimes it
   !!   is not - this depends on your problem.
   !!
   !! * **`info(6)`.** Used only when `info(12) = 0` (direct methods). DASKR will perform
   !!   much better if the matrix of partial derivatives,
   !!   \(\partial G/\partial y + c_j \, \partial G/\partial \dot{y}\) (here \(c_j\) is a
   !!   scalar determined by DASKR), is banded and the code is told this. In this case,
   !!   the storage needed will be greatly reduced, numerical differencing will be
   !!   performed much cheaper, and a number of important algorithms will execute much
   !!   faster. The differential equation is said to have half-bandwidths `ml` (lower) and
   !!   `mu` (upper) if equation `i` involves only unknowns `y(j)` with `i-ml <= j <=
   !!   i+mu`, for all `i = 1, 2, ..., neq`. Thus, `ml` and `mu` are the widths of the
   !!   lower and upper parts of the band, respectively, with the main diagonal being
   !!   excluded. If you do not indicate that the equation has a banded matrix of partial
   !!   derivatives the code works with a full matrix of `neq**2` elements (stored in the
   !!   conventional way). Computations with banded matrices cost less time and storage
   !!   than with full matrices if `2*ml+mu < neq`. If you tell the code that the matrix
   !!   of partial derivatives has a banded structure and you want to provide subroutine
   !!   `jac` to compute the partial derivatives, then you must be careful to store the
   !!   elements of the matrix in the special form indicated in the description of `jac`.
   !!
   !! * **`info(7)`.** You can specify a maximum (absolute value of) stepsize, so that the
   !!   code will avoid passing over very large regions.
   !!
   !! * **`info(8)`.** Differential/algebraic problems may occasionally suffer from severe
   !!   scaling difficulties on the first step. If you know a great deal about the scaling
   !!   of your problem, you can help to alleviate this problem by specifying an initial
   !!   stepsize `h0`.
   !!
   !! * **`info(9)`.** If storage is a severe problem, you can save some storage by
   !!   restricting the maximum method order `maxord`. The default value is 5. For each
   !!   order decrease below 5, the code requires `neq` fewer locations, but it is likely
   !!   to be slower. In any case, you must have `1 <= maxord <= 5`.
   !!
   !! * **`info(10)`.** If you know that certain components of the solutions to your
   !!   equations are always nonnegative (or nonpositive), it may help to set this
   !!   parameter. There are three options that are available:
   !!
   !!     1. To have constraint checking only in the initial condition calculation.
   !!     2. To enforce nonnegativity in `y` during the integration.
   !!     3. To enforce both options 1 and 2.
   !!
   !!   When selecting option 2 or 3, it is probably best to try the code without using
   !!   this option first, and only use this option if that does not work very well. If
   !!   you have specified `info(10) = 1` or `3`, then you will also need to identify how
   !!   each component of `y` in the initial condition calculation is constrained. You
   !!   must set:
   !!
   !!     | Value | Constraint on `y(i)` |
   !!     |:-----:|----------------------|
   !!     | `iwork(40+i) = +1` | `y(i) >= 0` |
   !!     | `iwork(40+i) = +2` | `y(i) > 0` |
   !!     | `iwork(40+i) = -1` | `y(i) <= 0` |
   !!     | `iwork(40+i) = -2` | `y(i) < 0` |
   !!     | `iwork(40+i) = 0` | `y(i)` is not constrained |
   !!
   !! * **`info(11)`.** DASKR normally requires the initial `t`, `y`, and `yprime` to be
   !!   consistent. That is, you must have \(G(t,y,\dot{y}) = 0\) at the initial `t`. If
   !!   you do not know the initial conditions precisely, in some cases DASKR may be able
   !!   to compute it. Denoting the differential variables in `y` by \(y_d\) and the
   !!   algebraic variables by \(y_a\), DASKR can solve one of two initialization
   !!   problems:
   !!
   !!     1. Given \(y_d\), calculate \(y_a\) and \(\dot{y}_d\), or
   !!     2. Given \(\dot{y}\), calculate \(y\).
   !!
   !!   In either case, initial values for the given components are input, and initial
   !!   guesses for the unknown components must also be provided as input. If you have
   !!   specified `info(11) = 1`, then you will also need to identify which are the
   !!   differential and which are the algebraic components (algebraic components are
   !!   components whose derivatives do not appear explicitly in the function
   !!   \(G(t,y,\dot{y})\)). You must set:
   !!
   !!     | Value | Meaning |
   !!     |:-----:|---------|
   !!     | `iwork(lid+i) = +1` | `y(i)` is a differential variable |
   !!     | `iwork(lid+i) = -1` | `y(i)` is an algebraic variable |
   !!
   !!   where `lid = 40` if `info(10) = 0` or `2`, and `lid = 40+neq` if `info(10) = 1` or
   !!   `3`.
   !!
   !! * **`info(12)`.** Except for the addition of the `res` argument `cj`, DASKR by
   !!   default is downward-compatible with DDASSL, which uses only direct (dense or band)
   !!   methods to solve the linear systems involved. You must set `info(12)` to indicate
   !!   whether you want the direct methods or the Krylov iterative method.
   !!
   !! * **`info(13)`.** Used when `info(12) = 1` (Krylov methods). DASKR uses scalars
   !!   `maxl`, `kmp`, `nrmax`, and `epli` for the iterative solution of linear systems.
   !!   `info(13)` allows you to override the default values of these parameters. These
   !!   parameters and their defaults are as follows:
   !!
   !!     | Parameter | Meaning | Default | Input when `info(13) = 1` |
   !!     |-----------|---------|---------|---------------------------|
   !!     | `maxl` | maximum number of iterations in the SPIGMR algorithm (`maxl <= neq`) | `min(5, neq)` | `iwork(24)`, `1 <= maxl <= neq` |
   !!     | `kmp` | number of vectors on which orthogonalization is done in the SPIGMR algorithm | `maxl`, which corresponds to complete GMRES iteration, as opposed to the incomplete form | `iwork(25)`, `1 <= kmp <= maxl` |
   !!     | `nrmax` | maximum number of restarts of the SPIGMR algorithm per nonlinear iteration | 5 | `iwork(26)`, `nrmax >= 0` |
   !!     | `epli` | convergence test constant in SPIGMR algorithm | 0.05 | `rwork(10)`, `0 < epli < 1` |
   !!
   !!   Note that the length of `rwork` depends on both `maxl` and `kmp`. See the
   !!   definition of `lrw`.
   !!
   !! * **`info(14)`.** Used with `info(11) > 0` (initial condition calculation is
   !!   requested). In this case, you may request control to be returned to the calling
   !!   program immediately after the initial condition calculation, before proceeding to
   !!   the integration of the system (e.g. to examine the computed `y` and `yprime`). If
   !!   this is done, and if the initialization succeeded (`idid = 4`), you should reset
   !!   `info(11)` to 0 for the next call, to prevent the solver from repeating the
   !!   initialization (and to avoid an infinite loop).
   !!
   !! * **`info(15)`.** Used when `info(12) = 1` (Krylov methods). When using
   !!   preconditioning in the Krylov method, you must supply a subroutine, `psol`, which
   !!   solves the associated linear systems using \(P\). The usage of DASKR is simpler if
   !!   `psol` can carry out the solution without any prior calculation of data. However,
   !!   if some partial derivative data is to be calculated in advance and used repeatedly
   !!   in `psol`, then you must supply a `jac` routine to do this, and set `info(15)` to
   !!   indicate that `jac` is to be called for this purpose. For example, \(P\) might be
   !!   an approximation to a part of the matrix \(A\) which can be calculated and
   !!   LU-factored for repeated solutions of the preconditioner system. The arrays `wp`
   !!   and `iwp` (described under `jac` and `psol`) can be used to communicate data
   !!   between `jac` and `psol`.
   !!
   !! * **`info(16)`.** Option to exclude algebraic variables from the error test. If you
   !!   have specified `info(16) = 1`, then you will also need to identify which are the
   !!   differential and which are the algebraic components (algebraic components are
   !!   components whose derivatives do not appear explicitly in the function
   !!   \(G(t,y,\dot{y})\)). You must set `iwork(lid+i) = +1` if `y(i)` is a differential
   !!   variable, and `iwork(lid+i) = -1` if `y(i)` is an algebraic variable, where `lid =
   !!   40` if `info(10) = 0` or `2`, and `lid = 40 + neq` if `info(10) = 1` or `3`.
   !!
   !! * **`info(17)`.** Used when `info(11) > 0` (DASKR is to do an initial condition
   !!   calculation). DASKR uses several heuristic control quantities in the initial
   !!   condition calculation. They have default values, but can also be set by the user
   !!   using `info(17)`. These parameters and their defaults are as follows:
   !!
   !!     | Parameter | Meaning | Default | Input when `info(17) = 1` |
   !!     |-----------|---------|---------|---------------------------|
   !!     | `mxnit` | maximum number of Newton iterations per Jacobian or preconditioner evaluation | 5 in the direct case (`info(12) = 0`), 15 in the Krylov case (`info(12) = 1`) | `iwork(32)`, `> 0` |
   !!     | `mxnj` | maximum number of Jacobian or preconditioner evaluations | 6 in the direct case, 2 in the Krylov case | `iwork(33)`, `> 0` |
   !!     | `mxnh` | maximum number of values of the artificial stepsize parameter `h` to be tried if `info(11) = 1` | 5 | `iwork(34)`, `> 0` |
   !!     | `lsoff` | flag to turn off the linesearch algorithm (`0`: linesearch is on, `1`: it is turned off) | 0 | `iwork(35)`, `0` or `1` |
   !!     | `stptol` | minimum scaled step in linesearch algorithm | (unit roundoff)\(^{2/3}\) | `rwork(14)`, `> 0` |
   !!     | `epinit` | swing factor in the Newton iteration convergence test | 0.01 | `rwork(15)`, `> 0` |
   !!
   !!   Note: the maximum number of Newton iterations allowed in all is `mxnit*mxnj*mxnh`
   !!   if `info(11) = 1`, and `mxnit*mxnj` if `info(11) = 2`. The convergence test for
   !!   `epinit` is applied to the residual vector, premultiplied by the approximate
   !!   Jacobian (in the direct case) or the preconditioner (in the Krylov case). For
   !!   convergence, the weighted RMS norm of this vector (scaled by the error weights)
   !!   must be less than `epinit*epcon`, where `epcon = 0.33` is the analogous test
   !!   constant used in the time steps. If `info(17) = 1`, you must set all of the
   !!   parameters of the table.
   !!
   !! * **`info(18)`.** In the original DASKR, option to get extra printing in the initial
   !!   condition calculation. The code does no printing any more: the value is accepted,
   !!   if it is `0`, `1` or `2`, and has no effect.
   !!
   !! ### `rtol`, `atol`
   !!
   !! You must assign relative (`rtol`) and absolute (`atol`) error tolerances to tell the
   !! code how accurately you want the solution to be computed. They must be defined as
   !! variables because the code may change them. You have two choices: both `rtol` and
   !! `atol` are scalars (`info(2) = 0`), or both `rtol` and `atol` are vectors
   !! (`info(2) = 1`). In either case all components must be non-negative.
   !!
   !! The tolerances are used by the code in a local error test at each step which
   !! requires roughly that
   !!
   !! $$ |\text{local error in } y_i| \le ewt_i, $$
   !!
   !! where \(ewt_i = rtol \, |y_i| + atol\) is an error weight quantity, for each vector
   !! component. (More specifically, a root-mean-square norm is used to measure the size
   !! of vectors, and the error test uses the magnitude of the solution at the beginning
   !! of the step.)
   !!
   !! The true (global) error is the difference between the true solution of the initial
   !! value problem and the computed approximation. Practically all present day codes,
   !! including this one, control the local error at each step and do not even attempt to
   !! control the global error directly.
   !!
   !! Usually, but not always, the true accuracy of the computed `y` is comparable to the
   !! error tolerances. This code will usually, but not always, deliver a more accurate
   !! solution if you reduce the tolerances and integrate again. By comparing two such
   !! solutions you can get a fairly reliable idea of the true error in the solution at
   !! the larger tolerances.
   !!
   !! Setting `atol = 0` results in a pure relative error test on that component. Setting
   !! `rtol = 0` results in a pure absolute error test on that component. A mixed test
   !! with non-zero `rtol` and `atol` corresponds roughly to a relative error test when
   !! the solution component is much bigger than `atol` and to an absolute error test when
   !! the solution component is smaller than the threshold `atol`.
   !!
   !! The code will not attempt to compute a solution at an accuracy unreasonable for the
   !! machine being used. It will advise you if you ask for too much accuracy and inform
   !! you as to the maximum accuracy it believes possible.
   !!
   !! ### `rwork`, `lrw`
   !!
   !! `rwork` is a real work array, which should be dimensioned in your calling program
   !! with a length equal to the value of `lrw` (or greater). Set `lrw` to the declared
   !! length of the `rwork` array. The minimum length depends on the options you have
   !! selected, given by a base value plus additional storage as described below.
   !!
   !! If `info(12) = 0` (standard direct method), the base value is
   !! `base = 60 + max(maxord+4,7)*neq + 3*nrt`. The default value is `maxord = 5` (see
   !! `info(9)`). With the default `maxord`, `base = 60 + 9*neq + 3*nrt`. Additional
   !! storage must be added to the base value for any or all of the following options:
   !!
   !! | Option | Additional storage |
   !! |--------|--------------------|
   !! | `info(6) = 0` (dense matrix) | `neq**2` |
   !! | `info(6) = 1` (banded matrix), `info(5) = 0` | `(2*ml+mu+1)*neq + 2*(neq/(ml+mu+1) + 1)` |
   !! | `info(6) = 1` (banded matrix), `info(5) = 1` | `(2*ml+mu+1)*neq` |
   !! | `info(16) = 1` | `neq` |
   !!
   !! If `info(12) = 1` (Krylov method), the base value is
   !!
   !! ```
   !! base = 60 + (maxord+5)*neq + 3*nrt + (maxl + 3 + min(1,maxl-kmp))*neq
   !!        + (maxl+3)*maxl + 1 + lenwp.
   !! ```
   !!
   !! See `psol` for description of `lenwp`. The default values are: `maxord = 5` (see
   !! `info(9)`), `maxl = min(5,neq)` and `kmp = maxl` (see `info(13)`). With these
   !! default values, `base = 101 + 18*neq + 3*nrt + lenwp`. Additional storage must be
   !! added to the base value for the following option: if `info(16) = 1`, add `neq`.
   !!
   !! ### `iwork`, `liw`
   !!
   !! `iwork` is an integer work array, which should be dimensioned in your calling
   !! program with a length equal to the value of `liw` (or greater). Set `liw` to the
   !! declared length of the `iwork` array. The minimum length depends on the options you
   !! have selected, given by a base value plus additions as described below.
   !!
   !! If `info(12) = 0` (standard direct method), the base value is `base = 40 + neq`. If
   !! `info(12) = 1` (Krylov method), the base value is `base = 40 + leniwp`. See `psol`
   !! for description of `leniwp`. In both cases: if `info(10) = 1` or `3`, add `neq` to
   !! the base value; if `info(11) = 1` or `info(16) = 1`, add `neq` to the base value.
   !!
   !! ### Optionally replaceable subroutine
   !!
   !! DASKR uses a weighted root-mean-square norm to measure the size of various error
   !! vectors. The weights used in this norm are set in the following subroutine:
   !!
   !! ```fortran
   !! subroutine ddawts(neq, iwt, rtol, atol, y, ewt, rpar, ipar)
   !! ```
   !!
   !! A `ddawts` routine has been included with DASKR which sets the weights according to
   !! `ewt(i) = rtol*abs(y(i)) + atol` in the case of scalar tolerances (`iwt = 0`) or
   !! `ewt(i) = rtol(i)*abs(y(i)) + atol(i)` in the case of array tolerances (`iwt = 1`).
   !! (`iwt` is `info(2)`.) In some special cases, it may be appropriate for you to define
   !! your own error weights by writing a subroutine `ddawts` to be called instead of the
   !! version supplied. However, this should be attempted only after careful thought and
   !! consideration. If you supply this routine, you may use the tolerances and `y` as
   !! appropriate, but do not overwrite these variables. You may also use `rpar` and
   !! `ipar` to communicate data as appropriate.
   !!
   !! Note: aside from the values of the weights, the choice of norm used in DASKR
   !! (weighted root-mean-square) is not subject to replacement by the user. In this
   !! respect, DASKR is not downward-compatible with the original DDASSL solver (in which
   !! the norm routine was optionally user-replaceable).
   !!
   !! ## Output: after any return from `ddaskr`
   !!
   !! The principal aim of the code is to return a computed solution at `t = tout`,
   !! although it is also possible to obtain intermediate results along the way. To find
   !! out whether the code achieved its goal or if the integration process was interrupted
   !! before the task
   !! was completed, you must check the `idid` parameter.
   !!
   !! The output value of `t` is the point to which the solution was successfully
   !! advanced; `y` contains the computed solution approximation at `t`, and `yprime` the
   !! computed derivative approximation at `t`.
   !!
   !! ### `idid`
   !!
   !! `idid` reports what the code did, described as follows.
   !!
   !! | `idid` | Meaning |
   !! |:------:|---------|
   !! | | **Task completed** (positive values) |
   !! | 1 | A step was successfully taken in the interval-output mode. The code has not yet reached `tout`. |
   !! | 2 | The integration to `tstop` was successfully completed (`t = tstop`) by stepping exactly to `tstop`. |
   !! | 3 | The integration to `tout` was successfully completed (`t = tout`) by stepping past `tout`. `y` and `yprime` are obtained by interpolation. |
   !! | 4 | The initial condition calculation, with `info(11) > 0`, was successful, and `info(14) = 1`. No integration steps were taken, and the solution is not considered to have been started. |
   !! | 5 | The integration was successfully completed by finding one or more roots of \(R(t,y,\dot{y})\) at `t`. |
   !! | | **Task interrupted** (negative values) |
   !! | -1 | A large amount of work has been expended (about 500 steps). |
   !! | -2 | The error tolerances are too stringent. |
   !! | -3 | The local error test cannot be satisfied because you specified a zero component in `atol` and the corresponding computed solution component is zero. Thus, a pure relative error test is impossible for this component. |
   !! | -5 | There were repeated failures in the evaluation or processing of the preconditioner (in `jac`). |
   !! | -6 | DASKR had repeated error test failures on the last attempted step. |
   !! | -7 | The nonlinear system solver in the time integration could not converge. |
   !! | -8 | The matrix of partial derivatives appears to be singular (direct method). |
   !! | -9 | The nonlinear system solver in the integration failed to achieve convergence, and there were repeated error test failures in this step. |
   !! | -10 | The nonlinear system solver in the integration failed to achieve convergence because `ires` was equal to -1. |
   !! | -11 | `ires = -2` was encountered and control is being returned to the calling program. |
   !! | -12 | DASKR failed to compute the initial `y`, `yprime`. |
   !! | -13 | An unrecoverable error was encountered inside the user's `psol` routine, and control is being returned to the calling program. |
   !! | -14 | The Krylov linear system solver could not achieve convergence. |
   !! | -15, ..., -32 | Not applicable for this code. (-4 cannot occur either.) |
   !! | | **Task terminated** |
   !! | -33 | The code has encountered trouble from which it cannot recover, namely invalid input. No message is printed: the cause is the code in `iwork(31)` (see below), and control is returned to the calling program. |
   !!
   !! ### `rtol`, `atol`
   !!
   !! These quantities remain unchanged except when `idid = -2`. In this case, the error
   !! tolerances have been increased by the code to values which are estimated to be
   !! appropriate for continuing the integration. However, the reported solution at `t`
   !! was obtained using the input values of `rtol` and `atol`.
   !!
   !! ### `rwork`, `iwork`
   !!
   !! They contain information which is usually of no interest to the user but necessary
   !! for subsequent calls. However, you may be interested in the performance data listed
   !! below. These quantities are accessed in `rwork` and `iwork` but have internal
   !! mnemonic names, as follows (the entries for use on input are those described above).
   !!
   !! | Entry | Name | Contents |
   !! |:-----:|------|----------|
   !! | `rwork(1)` | `tstop` | Input: the stopping point (`info(4) = 1`). |
   !! | `rwork(2)` | `hmax` | Input: maximum step size (`info(7) = 1`). |
   !! | `rwork(3)` | `h` | Input: initial step size (`info(8) = 1`). Output: the step size `h` to be attempted on the next step. |
   !! | `rwork(4)` | `tn` | The current value of the independent variable, i.e. the farthest point integration has reached. This will differ from `t` if interpolation has been performed (`idid = 3`). |
   !! | `rwork(7)` | `hold` | The stepsize used on the last successful step. If `info(11) = info(14) = 1`, this contains the value of `h` used in the initial condition calculation. |
   !! | `rwork(10)` | `epli` | Input: Krylov convergence test constant (`info(13) = 1`). |
   !! | `rwork(14)` | `stptol` | Input: minimum scaled step in the linesearch (`info(17) = 1`). |
   !! | `rwork(15)` | `epinit` | Input: swing factor in the Newton convergence test (`info(17) = 1`). |
   !!
   !! | Entry | Name | Contents |
   !! |:-----:|------|----------|
   !! | `iwork(1)` | `ml` | Input: lower half-bandwidth (`info(6) = 1`). |
   !! | `iwork(2)` | `mu` | Input: upper half-bandwidth (`info(6) = 1`). |
   !! | `iwork(3)` | `maxord` | Input: maximum order (`info(9) = 1`). |
   !! | `iwork(7)` | `k` | The order of the method to be attempted on the next step. |
   !! | `iwork(8)` | `kold` | The order of the method used on the last step. |
   !! | `iwork(11)` | `nst` | The number of steps (in `t`) taken so far. |
   !! | `iwork(12)` | `nre` | The number of calls to `res` so far. |
   !! | `iwork(13)` | `nje` | The number of calls to `jac` so far (Jacobian or preconditioner evaluations). |
   !! | `iwork(14)` | `netf` | The total number of error test failures so far. |
   !! | `iwork(15)` | `ncfn` | The total number of nonlinear convergence failures so far (includes counts of singular iteration matrix or singular preconditioners). |
   !! | `iwork(16)` | `ncfl` | The number of convergence failures of the linear iteration so far. |
   !! | `iwork(17)` | `leniw` | The length of `iwork` actually required. This is defined on normal returns and on an illegal input return for insufficient storage. |
   !! | `iwork(18)` | `lenrw` | The length of `rwork` actually required. This is defined on normal returns and on an illegal input return for insufficient storage. |
   !! | `iwork(19)` | `nni` | The total number of nonlinear iterations so far (each of which calls a linear solver). |
   !! | `iwork(20)` | `nli` | The total number of linear (Krylov) iterations so far. |
   !! | `iwork(21)` | `nps` | The number of `psol` calls so far, for preconditioning solve operations or for solutions with the user-supplied method. |
   !! | `iwork(24)` | `maxl` | Input: maximum number of Krylov iterations (`info(13) = 1`). |
   !! | `iwork(25)` | `kmp` | Input: number of vectors for the orthogonalization (`info(13) = 1`). |
   !! | `iwork(26)` | `nrmax` | Input: maximum number of restarts (`info(13) = 1`). |
   !! | `iwork(27)` | `lenwp` | Input: length of the real work space `wp` of `jac` and `psol`. |
   !! | `iwork(28)` | `leniwp` | Input: length of the integer work space `iwp` of `jac` and `psol`. |
   !! | `iwork(32:35)` | `mxnit`, `mxnj`, `mxnh`, `lsoff` | Input: heuristic controls of the initial condition calculation (`info(17) = 1`). |
   !! | `iwork(31)` | `ierr` | Output: the code of the illegal input, when `idid = -33`; 0 after any other return, except one with `info(1) = -1` on entry, which leaves it as it was (`info(18)` of the original is not used any more). The codes are the message numbers of the original DASKR, and are named constants of `daskr_status_codes` (see the table below). |
   !! | `iwork(36)` | `nrte` | The total number of calls to the constraint function routine `rt` so far. |
   !! | `iwork(38:40)` | | Internal: position of the `id` array, number of columns of the history array, and the non-negativity flag, which are kept between calls. |
   !! | `iwork(41:)` | | Input: constraint types (`info(10) = 1` or `3`) and the `id` array (`info(11) = 1` or `info(16) = 1`), see above. |
   !!
   !! Note: the various counters in `iwork` do not include counts during a prior call made
   !! with `info(11) > 0` and `info(14) = 1`.
   !!
   !! Codes of `iwork(31)`, when `idid = -33` (not stored if `liw < 31`). The same codes apply to illegal input
   !! detected on a continuation call. If several inputs are illegal, the first check that
   !! fails decides.
   !!
   !! | Code | Name | Cause |
   !! |:----:|------|-------|
   !! | 1 | `illegal_info` | an element of `info` is out of range, or `info(1)` is not 0, 1 or -1 |
   !! | 2 | `illegal_neq` | `neq <= 0` |
   !! | 3 | `illegal_maxord` | `iwork(3)` not in `1:5` |
   !! | 4 | `illegal_lrw` | `lrw` too small |
   !! | 5 | `illegal_liw` | `liw` too small |
   !! | 6 | `illegal_rtol` | some element of `rtol` is negative |
   !! | 7 | `illegal_atol` | some element of `atol` is negative |
   !! | 8 | `illegal_tol_zero` | all elements of `rtol` and `atol` are zero |
   !! | 9 | `illegal_tstop_behind_tout` | `tstop` is behind `tout` |
   !! | 10 | `illegal_hmax` | `rwork(2) <= 0` with `info(7) = 1` |
   !! | 11 | `illegal_tout_behind_t` | `tout` behind `t`, or `h0` of the wrong sign |
   !! | 12 | `illegal_h0` | `rwork(3) = 0` with `info(8) = 1` |
   !! | 13 | `illegal_weight` | an error weight is not positive at the start |
   !! | 14 | `illegal_tout_too_close` | `tout` too close to `t` to start |
   !! | 15 | `illegal_tstop_behind_t` | `tstop` is behind `t` |
   !! | 17 | `illegal_ml` | `iwork(1)` not in `0:neq-1` |
   !! | 18 | `illegal_mu` | `iwork(2)` not in `0:neq-1` |
   !! | 19 | `illegal_tout_equal_t` | `tout = t` |
   !! | 20 | `illegal_maxl` | `iwork(24)` not in `1:neq` |
   !! | 21 | `illegal_kmp` | `iwork(25)` not in `1:maxl` |
   !! | 22 | `illegal_nrmax` | `iwork(26) < 0` |
   !! | 23 | `illegal_epli` | `rwork(10)` not in `(0, 1)` |
   !! | 24 | `illegal_id` | an element of `id` is not +1 or -1 |
   !! | 25 | `illegal_ic_controls` | an input for `info(17) = 1` is illegal |
   !! | 26 | `illegal_icnstr` | a constraint type is not in `-2:2` |
   !! | 27 | `illegal_y_constraints` | `y` violates its constraints |
   !! | 30 | `illegal_nrt` | `nrt < 0` |
   !! | 31 | `illegal_roots_too_close` | zeros of the root functions at two very close `t` |
   !!
   !! ## Input: what to do to continue the integration (calls after the first)
   !!
   !! This code is organized so that subsequent calls to continue the integration involve
   !! little (if any) additional effort on your part. You must monitor the `idid`
   !! parameter in order to determine what to do next.
   !!
   !! Recalling that the principal task of the code is to integrate from `t` to `tout`
   !! (the interval mode), usually all you will need to do is specify a new `tout` upon
   !! reaching the current `tout`.
   !!
   !! Do not alter any quantity not specifically permitted below. In particular do not
   !! alter `neq`, `t`, `y(*)`, `yprime(*)`, `rwork(*)`, `iwork(*)`, or the differential
   !! equation in subroutine `res`. Any such alteration constitutes a new problem and must
   !! be treated as such, i.e. you must start afresh.
   !!
   !! You cannot change from array to scalar error control or vice versa (`info(2)`), but
   !! you can change the size of the entries of `rtol` or `atol`. Increasing a tolerance
   !! makes the equation easier to integrate. Decreasing a tolerance will make the
   !! equation harder to integrate and should generally be avoided.
   !!
   !! You can switch from the intermediate-output mode to the interval mode (`info(3)`) or
   !! vice versa at any time.
   !!
   !! If it has been necessary to prevent the integration from going past a point `tstop`
   !! (`info(4)`, `rwork(1)`), keep in mind that the code will not integrate to any `tout`
   !! beyond the currently specified `tstop`. Once `tstop` has been reached, you must
   !! change the value of `tstop` or set `info(4) = 0`. You may change `info(4)` or
   !! `tstop` at any time but you must supply the value of `tstop` in `rwork(1)` whenever
   !! you set `info(4) = 1`.
   !!
   !! Do not change `info(5)`, `info(6)`, `info(12:17)` or their associated
   !! `iwork`/`rwork` locations unless you are going to restart the code. The value of
   !! `info(12)` is used on every call. The maximum order, `iwork(3)`, can be lowered
   !! between calls, but not below the current order, `iwork(7)`, and it cannot be raised:
   !! this is not checked, and violates the bounds of the work arrays.
   !!
   !! ### Following a completed task
   !!
   !! | `idid` | Action |
   !! |:------:|--------|
   !! | 1 | Call the code again to continue the integration another step in the direction of `tout`. |
   !! | 2 or 3 | Define a new `tout` and call the code again. `tout` must be different from `t`. You cannot change the direction of integration without restarting. |
   !! | 4 | Reset `info(11) = 0` and call the code again to begin the integration. (If you leave `info(11) > 0` and `info(14) = 1`, you may generate an infinite loop.) In this situation, the next call to DASKR is considered to be the first call for the problem, in that all initializations are done. |
   !! | 5 | Call the code again to continue the integration in the direction of `tout`. You may change the functions \(R_i\) defined by `rt` after a return with `idid = 5`, but the number of constraint functions `nrt` must remain the same. If you wish to change the functions in `res` or in `rt`, then you must restart the code. |
   !!
   !! ### Following an interrupted task
   !!
   !! To show the code that you realize the task was interrupted and that you want to
   !! continue, you must take appropriate action and set `info(1) = 1`.
   !!
   !! | `idid` | Action |
   !! |:------:|--------|
   !! | -1 | The code has taken about 500 steps. If you want to continue, set `info(1) = 1` and call the code again. An additional 500 steps will be allowed. |
   !! | -2 | The error tolerances `rtol`, `atol` have been increased to values the code estimates appropriate for continuing. You may want to change them yourself. If you are sure you want to continue with relaxed error tolerances, set `info(1) = 1` and call the code again. |
   !! | -3 | A solution component is zero and you set the corresponding component of `atol` to zero. If you are sure you want to continue, you must first alter the error criterion to use positive values of `atol` for those components corresponding to zero solution components, then set `info(1) = 1` and call the code again. |
   !! | -4 | Cannot occur with this code. |
   !! | -5 | Your `jac` routine failed with the Krylov method. Check for errors in `jac` and restart the integration. |
   !! | -6 | Repeated error test failures occurred on the last attempted step in DASKR. A singularity in the solution may be present. If you are absolutely certain you want to continue, you should restart the integration. (Provide initial values of `y` and `yprime` which are consistent.) |
   !! | -7 | Repeated convergence test failures occurred on the last attempted step in DASKR. An inaccurate or ill-conditioned Jacobian or preconditioner may be the problem. If you are absolutely certain you want to continue, you should restart the integration. |
   !! | -8 | The matrix of partial derivatives is singular, with the use of direct methods. Some of your equations may be redundant. DASKR cannot solve the problem as stated. It is possible that the redundant equations could be removed, and then DASKR could solve the problem. It is also possible that a solution to your problem either does not exist or is not unique. |
   !! | -9 | DASKR had multiple convergence test failures, preceded by multiple error test failures, on the last attempted step. It is possible that your problem is ill-posed and cannot be solved using this code. Or, there may be a discontinuity or a singularity in the solution. If you are absolutely certain you want to continue, you should restart the integration. |
   !! | -10 | DASKR had multiple convergence test failures because `ires` was equal to -1. If you are absolutely certain you want to continue, you should restart the integration. |
   !! | -11 | There was an unrecoverable error (`ires = -2`) from `res` inside the nonlinear system solver. Determine the cause before trying again. |
   !! | -12 | DASKR failed to compute the initial `y` and `yprime` vectors. This could happen because the initial approximation to `y` or `yprime` was not very good, or because no consistent values of these vectors exist. The problem could also be caused by an inaccurate or singular iteration matrix, or a poor preconditioner. |
   !! | -13 | There was an unrecoverable error encountered inside your `psol` routine. Determine the cause before trying again. |
   !! | -14 | The Krylov linear system solver failed to achieve convergence. This may be due to ill-conditioning in the iteration matrix, or a singularity in the preconditioner (if one is being used). Another possibility is that there is a better choice of Krylov parameters (see `info(13)`). Possibly the failure is caused by redundant equations in the system, or by inconsistent equations. In that case, reformulate the system to make it consistent and non-redundant. |
   !! | -15, ..., -32 | Cannot occur with this code. |
   !!
   !! ### Following a terminated task
   !!
   !! If `idid = -33`, you cannot continue the solution of this problem. The code sets
   !! `info(1) = -1` and stores the cause in `iwork(31)` (if `liw >= 31`). Correct the input and call the
   !! code again with `info(1) = 0` or `1`, as appropriate (see the table of `iwork(31)`).
   !! If you call it again with `info(1) = -1`, it returns at once, with nothing changed
   !! (neither `idid` nor `iwork(31)`). The calling program must therefore test `idid`.
   !! (The original DASKR terminated the run in this case.)
   !!
   !! ## References
   !!
   !! 1. L. R. Petzold, A Description of DASSL: A Differential/Algebraic System Solver, in
   !!    Scientific Computing, R. S. Stepleman et al. (Eds.), North-Holland, Amsterdam,
   !!    1983, pp. 65-68.
   !! 2. K. E. Brenan, S. L. Campbell, and L. R. Petzold, Numerical Solution of
   !!    Initial-Value Problems in Differential-Algebraic Equations, Elsevier, New York,
   !!    1989.
   !! 3. P. N. Brown and A. C. Hindmarsh, Reduced Storage Matrix Methods in Stiff ODE
   !!    Systems, J. Applied Mathematics and Computation, 31 (1989), pp. 40-91.
   !! 4. P. N. Brown, A. C. Hindmarsh, and L. R. Petzold, Using Krylov Methods in the
   !!    Solution of Large-Scale Differential-Algebraic Systems, SIAM J. Sci. Comp., 15
   !!    (1994), pp. 1467-1488.
   !! 5. P. N. Brown, A. C. Hindmarsh, and L. R. Petzold, Consistent Initial Condition
   !!    Calculation for Differential-Algebraic Systems, SIAM J. Sci. Comp. 19 (1998),
   !!    pp. 1495-1512.
   !!
   !! ## Subordinate routines
   !!
   !! The following are all the subordinate routines used by DASKR.
   !!
   !! | Routine | Purpose |
   !! |---------|---------|
   !! | `drchek` | Does preliminary checking for roots, and serves as an interface between `ddaskr` and `droots`. |
   !! | `droots` | Finds the leftmost root of a set of functions. |
   !! | `ddasic` | Computes consistent initial conditions. |
   !! | `dyypnw` | Updates `y` and `yprime` in linesearch for initial condition calculation. |
   !! | `ddstp` | Carries out one step of the integration. |
   !! | `dcnstr`, `dcnst0` | Check the current solution for constraint violations. |
   !! | `ddawts` | Sets error weight quantities. |
   !! | `dinvwt` | Tests and inverts the error weights. |
   !! | `ddatrp` | Performs interpolation to get an output solution. |
   !! | `ddwnrm` | Computes the weighted root-mean-square norm of a vector. |
   !! | `ddasid` | Nonlinear equation driver to initialize `y` and `yprime` using direct linear system solver methods. Interfaces to Newton solver (direct case). |
   !! | `dnsid` | Solves the nonlinear system for unknown initial values by modified Newton iteration and direct linear system methods. |
   !! | `dlinsd` | Carries out linesearch algorithm for initial condition calculation (direct case). |
   !! | `dfnrmd` | Calculates weighted norm of preconditioned residual in initial condition calculation (direct case). |
   !! | `dnedd` | Nonlinear equation driver for direct linear system solver methods. Interfaces to Newton solver (direct case). |
   !! | `dmatd` | Assembles the iteration matrix (direct case). |
   !! | `dnsd` | Solves the associated nonlinear system by modified Newton iteration and direct linear system methods. |
   !! | `dslvd` | Interfaces to linear system solver (direct case). |
   !! | `ddasik` | Nonlinear equation driver to initialize `y` and `yprime` using Krylov iterative linear system methods. Interfaces to Newton solver (Krylov case). |
   !! | `dnsik` | Solves the nonlinear system for unknown initial values by Newton iteration and Krylov iterative linear system methods. |
   !! | `dlinsk` | Carries out linesearch algorithm for initial condition calculation (Krylov case). |
   !! | `dfnrmk` | Calculates weighted norm of preconditioned residual in initial condition calculation (Krylov case). |
   !! | `dnedk` | Nonlinear equation driver for iterative linear system solver methods. Interfaces to Newton solver (Krylov case). |
   !! | `dnsk` | Solves the associated nonlinear system by Inexact Newton iteration and (linear) Krylov iteration. |
   !! | `dslvk` | Interfaces to linear system solver (Krylov case). |
   !! | `dspigm` | Solves a linear system by SPIGMR algorithm. |
   !! | `datv` | Computes matrix-vector product in Krylov algorithm. |
   !! | `dorth` | Performs orthogonalization of Krylov basis vectors. |
   !! | `dheqr` | Performs QR factorization of Hessenberg matrix. |
   !! | `dhels` | Finds least-squares solution of Hessenberg linear system. |
   !! | `dgefa`, `dgesl`, `dgbfa`, `dgbsl` | LINPACK routines for solving linear systems (dense or band direct methods). |
   !! | `daxpy`, `dcopy`, `ddot`, `dnrm2`, `dscal` | Basic Linear Algebra (BLAS) routines. |
   !!
   !! The routines called directly by `ddaskr` are: `dcnst0`, `ddawts`, `dinvwt`,
   !! `ddwnrm`, `ddasic`, `ddatrp`, `ddstp`, `drchek`. The unit roundoff is
   !! `epsilon(1.0_dp)` (the former `d1mach`).
   !!
   !! ## Revision history
   !!
   !! | Date (yymmdd) | Change |
   !! |:-------------:|--------|
   !! | 020815 | Date written. |
   !! | 021105 | Changed `yprime` argument in `drchek` calls to `yprime`. |
   !! | 021217 | Modified error return for zeros found too close together. |
   !! | 021217 | Added root direction output in `jroot`. |
   !! | 040518 | Changed adjustment to `x2` in `droots`. |
   !! | 050511 | Revised stopping tests (the original statements 530 - 580); reordered to test for `tn` at `tstop` before testing for `tn` past `tout`. |
   !! | 060712 | In `dmatd`, changed minimum D.Q. increment to `1/ewt(j)`. |
   !! | 071003 | In `drchek`, fixed bug in `temp2` (`hminr`). |
   !! | 110608 | In `drchek`, fixed bug in setting of `t1`. |


      procedure(ddaskr_res_t) :: res
         !! User-defined subroutine that defines the residual function
         !! \(G(t,y,\dot{y})\) of the differential/algebraic system. It must have the form
         !!
         !! ```fortran
         !! subroutine res(t, y, yprime, cj, delta, ires, rpar, ipar)
         !! ```
         !!
         !! For the given values of `t`, `y` and `yprime`, the subroutine must return the
         !! residual of the differential/algebraic system, `delta = G(t, y, yprime)`.
         !! `delta` is a vector of length `neq` which is output from `res`.
         !!
         !! Subroutine `res` must not alter `t`, `y`, `yprime`, or `cj`. It must match the
         !! interface [[ddaskr_res_t]], with assumed-size arrays.
         !!
         !! The input argument `cj` can be ignored, or used to rescale constraint
         !! equations in the system (see Ref. 2, p. 145). Note: In this respect, DASKR is
         !! not downward-compatible with DDASSL, which does not have the `res` argument
         !! `cj`.
         !!
         !! `ires` is an integer flag which is always equal to zero on input. Subroutine
         !! `res` should alter `ires` only if it encounters an illegal value of `y` or a
         !! stop condition. Set `ires = -1` if an input value is illegal, and `ddaskr`
         !! will try to solve the problem without getting `ires = -1`. If `ires = -2`,
         !! `ddaskr` will return
         !! control to the calling program with `idid = -11`.
         !!
         !! `rpar` and `ipar` are real and integer parameter arrays which you can use for
         !! communication between your calling program and subroutine `res`. They are not
         !! altered by `ddaskr`. If you do not need `rpar` or `ipar`, ignore these
         !! parameters by treating them as dummy arguments. If you do choose to use them,
         !! dimension them in your calling program and in `res` as arrays of appropriate
         !! length.
      integer, intent(in) :: neq
         !! Number of equations in the system (`neq >= 1`).
      real(dp), intent(inout) :: t
         !! Independent variable. On the first call, set it to the initial point of the
         !! integration (it must be a variable). On return, it is the point to which the
         !! solution was successfully advanced.
      real(dp), intent(inout) :: y(*)
         !! Solution components at `t`. On the first call, set this array to the initial
         !! values of the `neq` solution components at the initial point; you must
         !! dimension `y` of length at least `neq` in your calling program. On return, it
         !! contains the computed solution approximation at `t`.
      real(dp), intent(inout) :: yprime(*)
         !! Derivatives of the solution components at `t`. On the first call, set this
         !! array to the initial values of the `neq` first derivatives of the solution
         !! components at the initial point; you must dimension `yprime` at least `neq` in
         !! your calling program. On return, it contains the computed derivative
         !! approximation at `t`.
      real(dp), intent(in) :: tout
         !! Point at which a solution is desired. On the first call, set it to the first
         !! point at which a solution is desired. You cannot take `tout = t`. Integration
         !! either forward in `t` (`tout > t`) or backward in `t` (`tout < t`) is
         !! permitted.
         !!
         !! The code advances the solution from `t` to `tout` using step sizes which are
         !! automatically selected so as to achieve the desired accuracy. If you wish, the
         !! code will return with the solution and its derivative at intermediate steps
         !! (the intermediate-output mode) so that you can monitor them, but you still
         !! must provide `tout` in accord with the basic aim of the code.
         !!
         !! The first step taken by the code is a critical one because it must reflect how
         !! fast the solution changes near the initial point. The code automatically
         !! selects an initial step size which is practically always suitable for the
         !! problem. By using the fact that the code will not step past `tout` in the
         !! first step, you could, if necessary, restrict the length of the initial step.
         !!
         !! For some problems it may not be permissible to integrate past a point `tstop`,
         !! because a discontinuity occurs there or the solution or its derivative is not
         !! defined beyond `tstop`. When you have declared a `tstop` point (see `info(4)`
         !! and `rwork(1)`), you have told the code not to integrate past `tstop`. In this
         !! case any `tout` beyond `tstop` is invalid input.
      integer, intent(inout) :: info(20)
         !! Integer array used to communicate details of how the solution is to be carried
         !! out, such as tolerance type, matrix structure, step size and order limits, and
         !! choice of nonlinear system method. It should be dimensioned of length 20,
         !! though DASKR uses only the first 18 entries. You must respond to all of the
         !! items described in the table of `info` above. The simplest use of DASKR
         !! corresponds to setting all entries of `info` to 0. `info(1)` may be altered by
         !! the code.
      real(dp), intent(inout) :: rtol(*)
         !! Relative error tolerance (scalar if `info(2) = 0`, array of length `neq` if
         !! `info(2) = 1`). See the description of the tolerances above. It is changed by
         !! the code only when `idid = -2`.
      real(dp), intent(inout) :: atol(*)
         !! Absolute error tolerance (scalar if `info(2) = 0`, array of length `neq` if
         !! `info(2) = 1`). See the description of the tolerances above. It is changed by
         !! the code only when `idid = -2`.
      integer, intent(inout) :: idid
         !! Integer scalar indicator reporting what the code did. You must monitor this
         !! variable to decide what action to take next. See the table of `idid` values
         !! above.
      integer, intent(in) :: lrw
         !! Declared length of the `rwork` array. The minimum length depends on the
         !! options you have selected, given by a base value plus additional storage as
         !! described above.
      integer, intent(in) :: liw
         !! Declared length of the `iwork` array. The minimum length depends on the
         !! options you have selected, given by a base value plus additions as described
         !! above.
      real(dp), intent(inout) :: rwork(lrw)
         !! Real work array, which should be dimensioned in your calling program with a
         !! length equal to the value of `lrw` (or greater), which provides the code with
         !! needed storage space. See the table of `rwork` above.
      integer, intent(inout) :: iwork(liw)
         !! Integer work array, which should be dimensioned in your calling program with a
         !! length equal to the value of `liw` (or greater), which provides the code with
         !! needed storage space. See the table of `iwork` above.
      real(dp), intent(inout) :: rpar(*)
         !! Real parameter array which is available for you to use for communication
         !! between your program that calls `ddaskr` and the `res` subroutine (and the
         !! `jac`, `psol` and `rt` subroutines). It is not altered by `ddaskr`. If you do
         !! not need `rpar`, ignore this parameter by treating it as a dummy argument. If
         !! you do choose to use it, dimension it in your calling program and in `res`
         !! (and in `jac`, `psol` and `rt`) as an array of appropriate length.
      integer, intent(inout) :: ipar(*)
         !! Integer parameter array, used like `rpar`.
      ! `jac` has two possible interfaces, depending on the method: [[ddaskr_jac_t]]
      ! if direct (`info(12) = 0`), [[ddaskr_jack_t]] if Krylov (`info(12) = 1`). It
      ! remains an `external` dummy argument until the legacy driver is removed.
      external :: jac
         !! Optional user-defined routine that relates to the Jacobian matrix of the
         !! nonlinear system that the code must solve at each `t` step. The role of `jac`
         !! (and its call sequence) depends on whether a direct (`info(12) = 0`) or Krylov
         !! (`info(12) = 1`) method is selected. Regardless of the method type, subroutine
         !! `jac` must not alter `t`, `y`, `yprime`, `h`, `cj`, or `rewt`.
         !!
         !! **`info(12) = 0` (direct methods).** If you are letting the code generate
         !! partial derivatives numerically (`info(5) = 0`), then `jac` can be absent (or
         !! perhaps a dummy routine to satisfy the loader). Otherwise you must supply a
         !! `jac` routine to compute the matrix \(A = \partial G/\partial y + c_j \,
         !! \partial G/\partial \dot{y}\). It must have the form
         !!
         !! ```fortran
         !! subroutine jac(t, y, yprime, pd, cj, rpar, ipar)
         !! ```
         !!
         !! The `jac` routine must dimension `y`, `yprime`, and `pd` (and `rpar` and
         !! `ipar` if used). `cj` is a scalar which is input to `jac`. For the given
         !! values of `t`, `y`, and `yprime`, the `jac` routine must evaluate the nonzero
         !! elements of the matrix \(A\), and store these values in the array `pd`. The
         !! elements of `pd` are set to zero before each call to `jac`, so that only
         !! nonzero elements need to be defined. The way you store the elements into the
         !! `pd` array depends on the structure of the matrix indicated by `info(6)`.
         !!
         !! * `info(6) = 0` (full or dense matrix): give `pd` a first dimension of `neq`.
         !!   When you evaluate the nonzero partial derivatives of equation `i` (i.e. of
         !!   `G(i)`) with respect to component `j` (of `y` and `yprime`), you must store
         !!   the element in `pd` according to `pd(i,j) = dG(i)/dy(j) +
         !!   cj*dG(i)/dyprime(j)`.
         !! * `info(6) = 1` (banded matrix with half-bandwidths `ml`, `mu` as described
         !!   under `info(6)`): give `pd` a first dimension of `2*ml+mu+1`. When you
         !!   evaluate the nonzero partial derivatives of equation `i` (i.e. of `G(i)`)
         !!   with respect to component `j` (of `y` and `yprime`), you must store the
         !!   element in `pd` according to `irow = i - j + ml + mu + 1` and `pd(irow,j) =
         !!   dG(i)/dy(j) + cj*dG(i)/dyprime(j)`.
         !!
         !! **`info(12) = 1` (Krylov method).** If you are not calculating Jacobian data
         !! in advance for use in `psol` (`info(15) = 0`), `jac` can be absent (or perhaps
         !! a dummy routine to satisfy the loader). Otherwise, you may supply a `jac`
         !! routine to compute and preprocess any parts of the Jacobian matrix \(A =
         !! \partial G/\partial y + c_j \, \partial G/\partial \dot{y}\) that are involved
         !! in the preconditioner matrix \(P\). It is to have the form
         !!
         !! ```fortran
         !! subroutine jac(res, ires, neq, t, y, yprime, rewt, savr, wk, h, cj, wp, iwp,
         !! ier, &
         !!                rpar, ipar)
         !! ```
         !!
         !! The `jac` routine must dimension `y`, `yprime`, `rewt`, `savr`, `wk`, and (if
         !! used) `wp`, `iwp`, `rpar`, and `ipar`. The `y`, `yprime`, and `savr` arrays
         !! contain the current values of `y`, `yprime`, and the residual \(G\),
         !! respectively. The array `wk` is work space of length `neq`. `h` is the step
         !! size. `cj` is a scalar, input to `jac`, that is normally proportional to
         !! `1/h`. `rewt` is an array of reciprocal error weights, `1/ewt(i)`, where
         !! `ewt(i)` is `rtol*abs(y(i)) + atol` (unless you supplied routine `ddawts`
         !! instead), for use in `jac` if needed. For example, if `jac` computes
         !! difference quotient approximations to partial derivatives, the `rewt` array
         !! may be useful in setting the increments used. The `jac` routine should do any
         !! factorization operations called for, in preparation for solving linear systems
         !! in `psol`. The matrix \(P\) should be an approximation to the Jacobian, \(A =
         !! \partial G/\partial y + c_j \, \partial G/\partial \dot{y}\).
         !!
         !! `wp` and `iwp` are real and integer work arrays which you may use for
         !! communication between your `jac` routine and your `psol` routine. These may be
         !! used to store elements of the preconditioner \(P\), or related matrix data
         !! (such as factored forms). They are not altered by `ddaskr`. If you do not need
         !! `wp` or `iwp`, ignore these parameters by treating them as dummy arguments. If
         !! you do use them, dimension them appropriately in your `jac` and `psol`
         !! routines. See the `psol` description for instructions on setting the lengths
         !! of `wp` and `iwp`.
         !!
         !! On return, `jac` should set the error flag `ier` as follows: `ier = 0` if
         !! `jac` was successful, `ier /= 0` if `jac` was unsuccessful (e.g. if `y` or
         !! `yprime` was illegal, or a singular matrix is found). (If `ier /= 0`, a
         !! smaller stepsize will be tried.) `ier = 0` on entry to `jac`, so need be reset
         !! only on a failure. If `res` is used within `jac`, then a nonzero value of
         !! `ires` will override any nonzero value of `ier` (see the `res` description).
      procedure(ddaskr_psol_t) :: psol
         !! User-defined routine that you must supply if you have selected a Krylov method
         !! (`info(12) = 1`) with preconditioning. In the direct case (`info(12) = 0`),
         !! `psol` can be absent (a dummy routine may have to be supplied to satisfy the
         !! loader). Otherwise, you must provide a `psol` routine to solve linear systems
         !! arising from preconditioning. When supplied with `info(12) = 1`, the `psol`
         !! routine is to have the form
         !!
         !! ```fortran
         !! subroutine psol(neq, t, y, yprime, savr, wk, cj, wght, wp, iwp, b, eplin, ier,
         !! &
         !!                 rpar, ipar)
         !! ```
         !!
         !! The `psol` routine must solve linear systems of the form \(P x = b\) where
         !! \(P\) is the left preconditioner matrix. The right-hand side vector \(b\) is
         !! in the `b` array on input, and `psol` must return the solution vector \(x\) in
         !! `b`. The `y`, `yprime`, and `savr` arrays contain the current values of `y`,
         !! `yprime`, and the residual \(G\), respectively.
         !!
         !! Work space required by `jac` and/or `psol`, and space for data to be
         !! communicated from `jac` to `psol` is made available in the form of arrays `wp`
         !! and `iwp`, which
         !! are parts of the `rwork` and `iwork` arrays, respectively. The lengths of
         !! these real and integer work spaces `wp` and `iwp` must be supplied in `lenwp`
         !! and `leniwp`, respectively, as follows: `iwork(27) = lenwp` is the length of
         !! the real work space `wp`, and `iwork(28) = leniwp` is the length of the
         !! integer work space `iwp`.
         !!
         !! `wk` is a work array of length `neq` for use by `psol`. `cj` is a scalar,
         !! input to `psol`, that is normally proportional to `1/h` (`h` = stepsize). If
         !! the old value of `cj` (at the time of the last `jac` call) is needed, it must
         !! have been saved by `jac` in `wp`.
         !!
         !! `wght` is an array of weights, to be used if `psol` uses an iterative method
         !! and performs a convergence test. (In terms of the argument `rewt` to `jac`,
         !! `wght` is `rewt/sqrt(neq)`.) If `psol` uses an iterative method, it should use
         !! `eplin` (a heuristic parameter) as the bound on the weighted norm of the
         !! residual for the computed solution. Specifically, the residual vector `r`
         !! should satisfy `sqrt(sum((r(i)*wght(i))**2)) <= eplin`.
         !!
         !! `psol` must not alter `neq`, `t`, `y`, `yprime`, `savr`, `cj`, `wght`,
         !! `eplin`.
         !!
         !! On return, `psol` should set the error flag `ier` as follows: `ier = 0` if
         !! `psol` was successful; `ier < 0` if an unrecoverable error occurred, meaning
         !! control will be passed to the calling routine; `ier > 0` if a recoverable
         !! error occurred, meaning that the step will be retried with the same step size
         !! but with a call to `jac` to update necessary data, unless the Jacobian data is
         !! current, in which case the step will be retried with a smaller step size. `ier
         !! = 0` on entry to `psol`, so need be reset only on a failure.
         !!
         !! It must match the interface [[ddaskr_psol_t]].
      procedure(ddaskr_rt_t) :: rt
         !! User-defined subroutine for defining the vector \(R(t,y,\dot{y})\) of
         !! constraint functions \(R_i(t,y,\dot{y})\), whose roots are desired during the
         !! integration. It must match the interface [[ddaskr_rt_t]], and have the
         !! form
         !!
         !! ```fortran
         !! subroutine rt(neq, t, y, yp, nrt, rval, rpar, ipar)
         !! ```
         !!
         !! where `neq`, `t`, `y` and `nrt` are input, and the array `rval` is output (of
         !! length `nrt`); `y`, `yp` and `rval` are to be dimensioned `neq`, `neq` and
         !! `nrt`. `neq`, `t`, `y`, and `yp` have the same meaning as in the `res`
         !! routine. For `i = 1,...,nrt`, this routine is to load into `rval(i)` the value
         !! at \((t,y,\dot{y})\) of the i-th constraint function \(R_i(t,y,\dot{y})\).
         !! DASKR will find roots of the \(R_i\) of odd multiplicity (that is, sign
         !! changes) as they occur during the integration.
         !!
         !! **Caution:** because of numerical errors in the functions \(R_i\) due to
         !! roundoff and integration error, DASKR may return false roots, or return the
         !! same root at two or more nearly equal values of `t`. If such false roots are
         !! suspected, the user should consider smaller error tolerances and/or higher
         !! precision in the evaluation of the \(R_i\).
         !!
         !! If a root of some \(R_i\) defines the end of the problem, the input to
         !! `ddaskr` should nevertheless allow integration to a point slightly past that
         !! root, so that `ddaskr` can locate the root by interpolation.
      integer, intent(in) :: nrt
         !! Number of constraint functions \(R_i(t,y,\dot{y})\). If there are no
         !! constraints, set `nrt = 0` and pass a dummy name for `rt`.
      integer, intent(inout) :: jroot(*)
         !! Integer array of length `nrt`, used only for output of root information. On a
         !! return where one or more roots were found (`idid = 5`), `jroot(i) = 1` or `-1`
         !! if \(R_i(t,y,\dot{y})\) has a root at `t`, and `jroot(i) = 0` if not. If
         !! nonzero, `jroot(i)` shows the direction of the sign change in \(R_i\) in the
         !! direction of integration: `jroot(i) = 1` means \(R_i\) changed from negative
         !! to positive, and `jroot(i) = -1` means \(R_i\) changed from positive to
         !! negative.



      type(workspace_map) :: map
      integer :: ierr

      ! After a failure, or after illegal input, the caller must set `info(1) = 1`
      ! (if possible) or restart. Without it, nothing is done, and nothing is changed.
      if (info(1) == -1) return

      if (liw >= iwloc_ierr) iwork(iwloc_ierr) = 0

      ! Check the inputs that depend on the type of the call: first call or continuation
      if (info(1) == 0) then
         call check_first_call(neq, nrt, t, tout, y, info, lrw, liw, idid, rwork, &
                               iwork, map, ierr)
      else if (info(1) == 1) then
         call recall_map(iwork, map)
         ierr = 0
      else
         ierr = illegal_info
      end if
      if (ierr == 0) then
         iwork(iwloc_nstl) = iwork(iwloc_nst)
         call check_tolerances(neq, info(2), rtol, atol, ierr)
      end if
      if (ierr /= 0) then
         call reject_input(ierr, liw, info, idid, iwork)
         return
      end if

      call set_offsets(neq, nrt, info, map)

      call run_call(res, jac, psol, rt, neq, nrt, t, tout, y, yprime, info, rtol, atol, &
                    idid, rwork, liw, iwork, rpar, ipar, jroot, map)

   end subroutine ddaskr

   subroutine run_call(res, jac, psol, rt, neq, nrt, t, tout, y, yprime, info, rtol, &
                       atol, idid, rwork, liw, iwork, rpar, ipar, jroot, map)
   !! The part of [[ddaskr]] after the checks of the input: copies the state from `rwork`
   !! and `iwork`, integrates with [[solver_state]], and copies the state back. `rpar`,
   !! `ipar`, `rwork` and `iwork` have the `target` attribute here, because the problem
   !! points to them.
      procedure(ddaskr_res_t) :: res
      external :: jac
      procedure(ddaskr_psol_t) :: psol
      procedure(ddaskr_rt_t) :: rt
      integer, intent(in) :: neq, nrt, liw
      real(dp), intent(inout) :: t
      real(dp), intent(in) :: tout
      real(dp), intent(inout) :: y(*), yprime(*)
      integer, intent(inout) :: info(20)
      real(dp), intent(inout) :: rtol(*), atol(*)
      integer, intent(inout) :: idid
      real(dp), intent(inout), target :: rwork(*)
      integer, intent(inout), target :: iwork(*)
      real(dp), intent(inout), target :: rpar(*)
      integer, intent(inout), target :: ipar(*)
      integer, intent(inout) :: jroot(*)
      type(workspace_map), intent(in) :: map

      type(legacy_problem) :: problem
      type(solver_state) :: state
      integer :: ierr, ntol

      ! The problem with the callbacks of DASKR
      call init_problem(problem, neq, nrt, res, psol, rt, jac, info(12), rpar, ipar, &
                        rwork, iwork, map)

      call load_state(neq, nrt, info, rwork, iwork, map, state)
      ntol = 1
      if (info(2) /= 0) ntol = neq
      call state%run(problem, t, tout, y(1:neq), yprime(1:neq), rtol(1:ntol), &
                     atol(1:ntol), jroot(1:nrt), idid, ierr)
      call store_state(state, info, rwork, iwork, map)
      if (ierr /= 0) call reject_input(ierr, liw, info, idid, iwork)

   end subroutine run_call

   !--------------------------------------------------------------------------------------
   ! Checks of the input
   !--------------------------------------------------------------------------------------

   subroutine check_first_call(neq, nrt, t, tout, y, info, lrw, liw, idid, rwork, iwork, &
                               map, ierr)
   !! Checks the input of the first call, and initializes the counters. It also sets
   !! `idid = 1` and saves in `iwork` the values that the continuation calls need.
      integer, intent(in) :: neq, nrt, info(20), lrw, liw
      real(dp), intent(in) :: t, tout, y(*)
      integer, intent(inout) :: idid
      real(dp), intent(inout) :: rwork(*)
      integer, intent(inout) :: iwork(*)
      type(workspace_map), intent(out) :: map
      integer, intent(out) :: ierr

      integer :: lenic, lenid

      call check_info(info, ierr)
      if (ierr /= 0) return

      ! Minimum lengths for any options: the next checks already write to the first
      ! elements of `rwork` and `iwork`.
      if (lrw < 60) then
         ierr = illegal_lrw
         return
      end if
      if (liw < 40) then
         ierr = illegal_liw
         return
      end if

      call check_options(neq, info, rwork, iwork, ierr)
      if (ierr /= 0) return

      ! Flags and location of the `id` array, which depend on the constraints
      call set_constraint_layout(neq, info(10), map)
      lenic = 0
      if (info(10) == 1 .or. info(10) == 3) lenic = neq
      lenid = 0
      if (info(11) == 1 .or. info(16) == 1) lenid = neq

      call check_lengths(neq, nrt, info, lrw, liw, lenic, lenid, iwork, map%ncphi, ierr)
      if (ierr /= 0) return

      ! Save the values that are needed in the calls that follow.
      iwork(iwloc_lid) = map%lid
      iwork(iwloc_liwp) = map%lid + lenid
      iwork(iwloc_ncphi) = map%ncphi
      iwork(iwloc_nonneg) = map%nonneg

      call check_constraints(neq, y, lenic, iwork, ierr)
      if (ierr /= 0) return

      call check_id(neq, lenid, map%lid, iwork, map%iindex, ierr)
      if (ierr /= 0) return

      if (tout == t) then
         ierr = illegal_tout_equal_t
         return
      end if
      if (nrt < 0) then
         ierr = illegal_nrt
         return
      end if
      if (info(7) /= 0) then
         if (rwork(rwloc_hmax) <= zero) then
            ierr = illegal_hmax
            return
         end if
      end if

      ! Initialize counters and other flags.
      iwork(iwloc_nst) = 0
      iwork(iwloc_nre) = 0
      iwork(iwloc_nje) = 0
      iwork(iwloc_netf) = 0
      iwork(iwloc_ncfn) = 0
      iwork(iwloc_nni) = 0
      iwork(iwloc_nli) = 0
      iwork(iwloc_nps) = 0
      iwork(iwloc_ncfl) = 0
      iwork(iwloc_nrtfn) = 0
      ! No step taken yet (see `take_step`).
      iwork(iwloc_k) = 0
      idid = 1
   end subroutine check_first_call

   subroutine check_info(info, ierr)
   !! Checks that all elements of `info` are in the proper range. `info(1)` is checked
   !! elsewhere, because it must be tested on every call. `info(18)` has no effect.
      integer, intent(in) :: info(20)
      integer, intent(out) :: ierr

      ierr = 0
      if (any(info(2:9) < 0 .or. info(2:9) > 1) &
          .or. info(10) < 0 .or. info(10) > 3 &
          .or. info(11) < 0 .or. info(11) > 2 &
          .or. any(info(12:17) < 0 .or. info(12:17) > 1) &
          .or. info(18) < 0 .or. info(18) > 2) ierr = illegal_info
   end subroutine check_info

   subroutine check_options(neq, info, rwork, iwork, ierr)
   !! Checks `neq`, the maximum order, and the inputs of the Krylov solver and of the
   !! initial condition calculation. It sets the default values of the latter two, if
   !! indicated, and `iwork(iwloc_mxord)`.
      integer, intent(in) :: neq, info(20)
      real(dp), intent(inout) :: rwork(*)
      integer, intent(inout) :: iwork(*)
      integer, intent(out) :: ierr

      integer :: mxord

      ierr = 0
      if (neq <= 0) then
         ierr = illegal_neq
         return
      end if

      ! Check and set the maximum order.
      mxord = 5
      if (info(9) /= 0) then
         mxord = iwork(iwloc_mxord)
         if (mxord < 1 .or. mxord > 5) then
            ierr = illegal_maxord
            return
         end if
      end if
      iwork(iwloc_mxord) = mxord

      ! Krylov solver: set the default values of `maxl`, `kmp`, `nrmax` and `epli`, or
      ! verify the inputs.
      if (info(12) /= 0) then
         iwork(iwloc_miter) = info(12)
         if (info(13) == 0) then
            iwork(iwloc_maxl) = min(5, neq)
            iwork(iwloc_kmp) = iwork(iwloc_maxl)
            iwork(iwloc_nrmax) = 5
            rwork(rwloc_epli) = 0.05_dp
         else
            if (iwork(iwloc_maxl) < 1 .or. iwork(iwloc_maxl) > neq) then
               ierr = illegal_maxl
            else if (iwork(iwloc_kmp) < 1 .or. iwork(iwloc_kmp) > iwork(iwloc_maxl)) then
               ierr = illegal_kmp
            else if (iwork(iwloc_nrmax) < 0) then
               ierr = illegal_nrmax
            else if (rwork(rwloc_epli) <= zero .or. rwork(rwloc_epli) >= one) then
               ierr = illegal_epli
            end if
            if (ierr /= 0) return
         end if
      end if

      ! Initial condition calculation: set the default values of the controls, or verify
      ! the inputs.
      if (info(11) /= 0) then
         if (info(17) == 0) then
            iwork(iwloc_mxnit) = 5
            if (info(12) > 0) iwork(iwloc_mxnit) = 15
            iwork(iwloc_mxnj) = 6
            if (info(12) > 0) iwork(iwloc_mxnj) = 2
            iwork(iwloc_mxnh) = 5
            iwork(iwloc_lsoff) = 0
            rwork(rwloc_epin) = 0.01_dp
         else
            if (iwork(iwloc_mxnit) <= 0 .or. iwork(iwloc_mxnj) <= 0 &
                .or. iwork(iwloc_mxnh) <= 0 &
                .or. iwork(iwloc_lsoff) < 0 .or. iwork(iwloc_lsoff) > 1 &
                .or. rwork(rwloc_epin) <= zero) ierr = illegal_ic_controls
         end if
      end if
   end subroutine check_options

   subroutine set_constraint_layout(neq, info10, map)
   !! Sets the flags of the constraints (`info(10)`) and the location of the `id` array.
      integer, intent(in) :: neq, info10
      type(workspace_map), intent(inout) :: map

      map%icnflg = 0
      map%nonneg = 0
      map%lid = iwloc_icns
      select case (info10)
      case (0)
         continue
      case (1)
         map%icnflg = 1
         map%lid = iwloc_icns + neq
      case (2)
         map%nonneg = 1
      case default
         map%icnflg = 1
         map%nonneg = 1
         map%lid = iwloc_icns + neq
      end select
   end subroutine set_constraint_layout

   subroutine check_lengths(neq, nrt, info, lrw, liw, lenic, lenid, iwork, ncphi, ierr)
   !! Computes the type of the iteration matrix, the number of columns of `phi` and the
   !! lengths of the work arrays, that direct (`info(12) = 0`) or Krylov (`info(12) = 1`)
   !! methods need, stores them in `iwork`, and checks them against `lrw` and `liw`.
      integer, intent(in) :: neq, nrt, info(20), lrw, liw, lenic, lenid
      integer, intent(inout) :: iwork(*)
      integer, intent(out) :: ncphi, ierr

      integer :: leniw, leniwp, lenpd, lenrw, lenwp, maxl, mband, msave, mxord

      ierr = 0
      mxord = iwork(iwloc_mxord)
      if (info(12) == 0) then

         ! Compute `mtype`, etc. Check `ml` and `mu`.
         ncphi = max(mxord + 1, 4)
         if (info(6) == 0) then
            lenpd = neq**2
            lenrw = 60 + 3*nrt + (ncphi + 3)*neq + lenpd
            if (info(5) == 0) then
               iwork(iwloc_mtype) = 2
            else
               iwork(iwloc_mtype) = 1
            end if
         else
            if (iwork(iwloc_ml) < 0 .or. iwork(iwloc_ml) >= neq) then
               ierr = illegal_ml
               return
            end if
            if (iwork(iwloc_mu) < 0 .or. iwork(iwloc_mu) >= neq) then
               ierr = illegal_mu
               return
            end if
            lenpd = (2*iwork(iwloc_ml) + iwork(iwloc_mu) + 1)*neq
            if (info(5) == 0) then
               iwork(iwloc_mtype) = 5
               mband = iwork(iwloc_ml) + iwork(iwloc_mu) + 1
               msave = (neq/mband) + 1
               lenrw = 60 + 3*nrt + (ncphi + 3)*neq + lenpd + 2*msave
            else
               iwork(iwloc_mtype) = 4
               lenrw = 60 + 3*nrt + (ncphi + 3)*neq + lenpd
            end if
         end if

         ! Compute `leniw`, `lenwp`, `leniwp`.
         leniw = 40 + lenic + lenid + neq
         lenwp = 0
         leniwp = 0

      else
         ncphi = mxord + 1
         maxl = iwork(iwloc_maxl)
         lenwp = iwork(iwloc_lenwp)
         leniwp = iwork(iwloc_leniwp)
         lenpd = (maxl + 3 + min(1, maxl - iwork(iwloc_kmp)))*neq &
                 + (maxl + 3)*maxl + 1 + lenwp
         lenrw = 60 + 3*nrt + (mxord + 5)*neq + lenpd
         leniw = 40 + lenic + lenid + leniwp
      end if
      if (info(16) /= 0) lenrw = lenrw + neq

      iwork(iwloc_leniw) = leniw
      iwork(iwloc_lenrw) = lenrw
      iwork(iwloc_npd) = lenpd
      iwork(iwloc_lrwp) = lenpd - lenwp + 1
      if (lrw < lenrw) then
         ierr = illegal_lrw
      else if (liw < leniw) then
         ierr = illegal_liw
      end if
   end subroutine check_lengths

   subroutine check_constraints(neq, y, lenic, iwork, ierr)
   !! Checks the constraint types for legality, and `y` for consistency with them.
      integer, intent(in) :: neq, lenic
      real(dp), intent(in) :: y(*)
      integer, intent(in) :: iwork(*)
      integer, intent(out) :: ierr

      integer :: i, ici, iret

      ierr = 0
      if (lenic <= 0) return
      do i = 1, neq
         ici = iwork(iwloc_icns - 1 + i)
         if (ici < -2 .or. ici > 2) then
            ierr = illegal_icnstr
            return
         end if
      end do
      call dcnst0(neq, y, iwork(iwloc_icns), iret)
      if (iret /= 0) ierr = illegal_y_constraints
   end subroutine check_constraints

   subroutine check_id(neq, lenid, lid, iwork, iindex, ierr)
   !! Checks the `id` array for legality, and sets `iindex = 0` if there is no algebraic
   !! variable, `1` otherwise (also when `id` is not used).
      integer, intent(in) :: neq, lenid, lid
      integer, intent(in) :: iwork(*)
      integer, intent(out) :: iindex, ierr

      integer :: i

      ierr = 0
      iindex = 1
      if (lenid <= 0) return
      iindex = 0
      do i = 1, neq
         if (iwork(lid - 1 + i) /= 1 .and. iwork(lid - 1 + i) /= -1) then
            ierr = illegal_id
            return
         end if
         if (iwork(lid - 1 + i) == -1) iindex = 1
      end do
   end subroutine check_id

   subroutine check_tolerances(neq, iwt, rtol, atol, ierr)
   !! Checks `rtol` and `atol`: no negative element, and not all zero.
      integer, intent(in) :: neq, iwt
      real(dp), intent(in) :: rtol(*), atol(*)
      integer, intent(out) :: ierr

      integer :: i
      logical :: nonzero
      real(dp) :: atoli, rtoli

      ierr = 0
      nonzero = .false.
      rtoli = rtol(1)
      atoli = atol(1)
      do i = 1, neq
         if (iwt == 1) rtoli = rtol(i)
         if (iwt == 1) atoli = atol(i)
         if (rtoli > zero .or. atoli > zero) nonzero = .true.
         if (rtoli < zero) then
            ierr = illegal_rtol
            return
         end if
         if (atoli < zero) then
            ierr = illegal_atol
            return
         end if
      end do
      if (.not. nonzero) ierr = illegal_tol_zero
   end subroutine check_tolerances

   subroutine reject_input(ierr, liw, info, idid, iwork)
   !! The only exit for illegal input: stores the code in `iwork`, and sets `info(1) = -1`
   !! and `idid = -33`.
      integer, intent(in) :: ierr, liw
      integer, intent(inout) :: info(20), idid, iwork(*)

      if (liw >= iwloc_ierr) iwork(iwloc_ierr) = ierr
      info(1) = -1
      idid = idid_illegal_input
   end subroutine reject_input

   !--------------------------------------------------------------------------------------
   ! The problem and the counters
   !--------------------------------------------------------------------------------------

   subroutine init_problem(problem, neq, nrt, res, psol, rt, jac, info12, rpar, ipar, &
                           rwork, iwork, map)
   !! Builds the problem of this call: the callbacks, and the user's arrays `rpar` and
   !! `ipar`, and the parts `wp` and `iwp` of `rwork` and `iwork` that belong to the
   !! preconditioner (empty for the direct methods).
      type(legacy_problem), intent(out) :: problem
      integer, intent(in) :: neq, nrt, info12
      procedure(ddaskr_res_t) :: res
      procedure(ddaskr_psol_t) :: psol
      procedure(ddaskr_rt_t) :: rt
      external :: jac
      real(dp), intent(inout), target :: rpar(*)
      integer, intent(inout), target :: ipar(*)
      real(dp), intent(inout), target :: rwork(*)
      integer, intent(inout), target :: iwork(*)
      type(workspace_map), intent(in) :: map

      integer :: lrwp, liwp

      if (info12 == 0) then
         call legacy_init(problem, neq, nrt, res, psol, rt, rpar, ipar, &
                          rwork(map%lwm:map%lwm - 1), iwork(1:0))
         call legacy_set_jac(problem, jac)
      else
         lrwp = map%lwm + iwork(iwloc_lrwp) - 1
         liwp = iwork(iwloc_liwp)
         call legacy_init(problem, neq, nrt, res, psol, rt, rpar, ipar, &
                          rwork(lrwp:lrwp + iwork(iwloc_lenwp) - 1), &
                          iwork(liwp:liwp + iwork(iwloc_leniwp) - 1))
         call legacy_set_jack(problem, jac)
      end if
   end subroutine init_problem

   subroutine load_state(neq, nrt, info, rwork, iwork, map, state)
   !! Builds the state of the integration from `info`, `rwork` and `iwork`: the options,
   !! the counters, the state of the BDF method, of the Newton iteration, of the root
   !! search and of the linear solver, the weights and the scalars.
      integer, intent(in) :: neq, nrt, info(20)
      real(dp), intent(in) :: rwork(*)
      integer, intent(in) :: iwork(*)
      type(workspace_map), intent(in) :: map
      type(solver_state), intent(inout) :: state

      integer :: mtype

      call state%init(neq, nrt, map%ncphi, info(16) /= 0)

      associate (c => state%config)
         c%tolerance_kind = info(2)
         c%intermediate_output = info(3) /= 0
         c%intermediate_at_start = info(3) == 1
         c%use_tstop = info(4) /= 0
         c%tstop_at_start = info(4) == 1
         c%tstop = rwork(rwloc_tstop)
         mtype = iwork(iwloc_mtype)
         c%banded = mtype >= 4
         c%analytic_jacobian = mtype == 1 .or. mtype == 4
         c%ml = iwork(iwloc_ml)
         c%mu = iwork(iwloc_mu)
         c%use_hmax = info(7) /= 0
         c%hmax = rwork(rwloc_hmax)
         c%h0_given = info(8) /= 0
         c%h0 = rwork(rwloc_h)
         c%max_order = iwork(iwloc_mxord)
         c%nonneg = map%nonneg
         c%icnflg = map%icnflg
         if (map%icnflg == 1) c%icnstr = iwork(iwloc_icns:iwloc_icns + neq - 1)
         c%ic_mode = info(11)
         if (info(11) == 1 .or. info(16) == 1) then
            c%id = iwork(map%lid:map%lid + neq - 1)
         end if
         c%all_differential = map%iindex == 0
         c%stop_after_ic = info(14) == 1
         c%exclude_algebraic = info(16) /= 0
         c%ic_controls_given = info(17) /= 0
         c%mxnit = iwork(iwloc_mxnit)
         c%mxnj = iwork(iwloc_mxnj)
         c%mxnh = iwork(iwloc_mxnh)
         c%lsoff = iwork(iwloc_lsoff) == 1
         c%epin = rwork(rwloc_epin)
         c%stptol = rwork(rwloc_stol)
         c%krylov = info(12) /= 0
         c%has_psetup = info(15) == 1
         c%maxl = iwork(iwloc_maxl)
         c%kmp = iwork(iwloc_kmp)
         c%nrmax = iwork(iwloc_nrmax)
         c%epli = rwork(rwloc_epli)
      end associate

      call load_statistics(iwork, state%stats)
      call load_bdf(neq, rwork, iwork, map, state%bdf)
      call load_newton(neq, rwork, iwork, map, state%newton)
      call load_root(nrt, rwork, iwork, map, state%roots)

      ! The matrix and the pivots of a direct method, and the value of `cj` at the last
      ! setup, are kept in `rwork` and `iwork` between the calls; the arrays of a Krylov
      ! method are only work arrays.
      if (info(12) == 0) then
         call load_direct_solver(neq, rwork, iwork, map, state%direct)
         state%direct%cj_setup = rwork(rwloc_cjold)
         ! The initial condition calculation uses the columns 3 and 4 of `phi` as work
         ! arrays, and does not always set all elements.
         state%yic = state%bdf%phi(:, 3)
         state%ypic = state%bdf%phi(:, 4)
      else
         call state%krylov%init(neq, iwork(iwloc_maxl), iwork(iwloc_kmp), &
                                iwork(iwloc_nrmax), info(15) == 1)
         state%krylov%cj_setup = rwork(rwloc_cjold)
      end if

      state%wt = rwork(map%lwt:map%lwt + neq - 1)
      if (allocated(state%vt)) state%vt = rwork(map%lvt:map%lvt + neq - 1)
      state%tn = rwork(rwloc_tn)
      state%h = rwork(rwloc_h)
      state%uround = rwork(rwloc_round)
      state%epcon = rwork(rwloc_epcon)
      state%sqrtn = rwork(rwloc_sqrn)
      state%rsqrtn = rwork(rwloc_rsqrn)
      state%nstl = iwork(iwloc_nstl)
      state%jstart = info(1)
   end subroutine load_state

   subroutine store_state(state, info, rwork, iwork, map)
   !! Copies the state of the integration to `info`, `rwork` and `iwork`. The options
   !! are not copied, except `stptol`, which the first call can set.
      type(solver_state), intent(in) :: state
      integer, intent(inout) :: info(20)
      real(dp), intent(inout) :: rwork(*)
      integer, intent(inout) :: iwork(*)
      type(workspace_map), intent(in) :: map

      integer :: neq

      neq = state%neq
      rwork(rwloc_stol) = state%config%stptol
      call store_statistics(state%stats, iwork)
      call store_bdf(neq, state%bdf, rwork, iwork, map)
      call store_newton(neq, state%newton, rwork, iwork, map)
      call store_root(state%nrt, state%roots, rwork, iwork, map)
      if (state%config%krylov) then
         rwork(rwloc_cjold) = state%krylov%cj_setup
      else
         call store_direct_solver(neq, state%direct, rwork, iwork, map)
         rwork(rwloc_cjold) = state%direct%cj_setup
      end if
      rwork(map%lwt:map%lwt + neq - 1) = state%wt
      if (allocated(state%vt)) rwork(map%lvt:map%lvt + neq - 1) = state%vt
      rwork(rwloc_tn) = state%tn
      rwork(rwloc_h) = state%h
      rwork(rwloc_round) = state%uround
      rwork(rwloc_epcon) = state%epcon
      rwork(rwloc_sqrn) = state%sqrtn
      rwork(rwloc_rsqrn) = state%rsqrtn
      info(1) = state%jstart
   end subroutine store_state

   subroutine load_statistics(iwork, stats)
   !! Copies the counters from `iwork`.
      integer, intent(in) :: iwork(*)
      type(solver_statistics), intent(out) :: stats

      stats%nst = iwork(iwloc_nst)
      stats%nre = iwork(iwloc_nre)
      stats%nje = iwork(iwloc_nje)
      stats%netf = iwork(iwloc_netf)
      stats%ncfn = iwork(iwloc_ncfn)
      stats%ncfl = iwork(iwloc_ncfl)
      stats%nni = iwork(iwloc_nni)
      stats%nli = iwork(iwloc_nli)
      stats%nps = iwork(iwloc_nps)
      stats%nrte = iwork(iwloc_nrtfn)
   end subroutine load_statistics

   subroutine store_statistics(stats, iwork)
   !! Copies the counters to `iwork`.
      type(solver_statistics), intent(in) :: stats
      integer, intent(inout) :: iwork(*)

      iwork(iwloc_nst) = stats%nst
      iwork(iwloc_nre) = stats%nre
      iwork(iwloc_nje) = stats%nje
      iwork(iwloc_netf) = stats%netf
      iwork(iwloc_ncfn) = stats%ncfn
      iwork(iwloc_ncfl) = stats%ncfl
      iwork(iwloc_nni) = stats%nni
      iwork(iwloc_nli) = stats%nli
      iwork(iwloc_nps) = stats%nps
      iwork(iwloc_nrtfn) = stats%nrte
   end subroutine store_statistics

   subroutine load_direct_solver(neq, rwork, iwork, map, direct)
   !! Sets up the direct solver with the method of `iwork(mtype)`, and copies the
   !! iteration matrix and the pivots from `rwork` and `iwork`.
      integer, intent(in) :: neq
      real(dp), intent(in) :: rwork(*)
      integer, intent(in) :: iwork(*)
      type(workspace_map), intent(in) :: map
      type(direct_solver), intent(inout) :: direct

      integer :: lenpd, lipvt, mtype

      mtype = iwork(iwloc_mtype)
      call direct%init(neq, mtype >= 4, mtype == 1 .or. mtype == 4, iwork(iwloc_ml), &
                       iwork(iwloc_mu))
      lenpd = size(direct%matrix)
      lipvt = iwork(iwloc_liwp)
      direct%matrix = rwork(map%lwm:map%lwm + lenpd - 1)
      direct%pivots = iwork(lipvt:lipvt + neq - 1)
   end subroutine load_direct_solver

   subroutine store_direct_solver(neq, direct, rwork, iwork, map)
   !! Copies the iteration matrix and the pivots of the direct solver to `rwork` and
   !! `iwork`.
      integer, intent(in) :: neq
      type(direct_solver), intent(in) :: direct
      real(dp), intent(inout) :: rwork(*)
      integer, intent(inout) :: iwork(*)
      type(workspace_map), intent(in) :: map

      integer :: lenpd, lipvt

      lenpd = size(direct%matrix)
      lipvt = iwork(iwloc_liwp)
      rwork(map%lwm:map%lwm + lenpd - 1) = direct%matrix
      iwork(lipvt:lipvt + neq - 1) = direct%pivots
   end subroutine store_direct_solver

   subroutine load_bdf(neq, rwork, iwork, map, bdf)
   !! Copies the state of the BDF method from `rwork` and `iwork`.
      integer, intent(in) :: neq
      real(dp), intent(in) :: rwork(*)
      integer, intent(in) :: iwork(*)
      type(workspace_map), intent(in) :: map
      type(bdf_state), intent(inout) :: bdf

      integer :: j

      do j = 1, size(bdf%phi, 2)
         bdf%phi(:, j) = rwork(map%lphi + (j - 1)*neq:map%lphi + j*neq - 1)
      end do
      bdf%alpha = rwork(rwloc_alpha:rwloc_alpha + 5)
      bdf%beta = rwork(rwloc_beta:rwloc_beta + 5)
      bdf%gamma = rwork(rwloc_gamma:rwloc_gamma + 5)
      bdf%psi = rwork(rwloc_psi:rwloc_psi + 5)
      bdf%sigma = rwork(rwloc_sigma:rwloc_sigma + 5)
      bdf%cj = rwork(rwloc_cj)
      bdf%hold = rwork(rwloc_hold)
      bdf%k = iwork(iwloc_k)
      bdf%kold = iwork(iwloc_kold)
      bdf%ns = iwork(iwloc_ns)
      bdf%iphase = iwork(iwloc_phase)
      bdf%maxord = iwork(iwloc_mxord)
   end subroutine load_bdf

   subroutine store_bdf(neq, bdf, rwork, iwork, map)
   !! Copies the state of the BDF method to `rwork` and `iwork`.
      integer, intent(in) :: neq
      type(bdf_state), intent(in) :: bdf
      real(dp), intent(inout) :: rwork(*)
      integer, intent(inout) :: iwork(*)
      type(workspace_map), intent(in) :: map

      integer :: j

      do j = 1, size(bdf%phi, 2)
         rwork(map%lphi + (j - 1)*neq:map%lphi + j*neq - 1) = bdf%phi(:, j)
      end do
      rwork(rwloc_alpha:rwloc_alpha + 5) = bdf%alpha
      rwork(rwloc_beta:rwloc_beta + 5) = bdf%beta
      rwork(rwloc_gamma:rwloc_gamma + 5) = bdf%gamma
      rwork(rwloc_psi:rwloc_psi + 5) = bdf%psi
      rwork(rwloc_sigma:rwloc_sigma + 5) = bdf%sigma
      rwork(rwloc_cj) = bdf%cj
      rwork(rwloc_hold) = bdf%hold
      iwork(iwloc_k) = bdf%k
      iwork(iwloc_kold) = bdf%kold
      iwork(iwloc_ns) = bdf%ns
      iwork(iwloc_phase) = bdf%iphase
   end subroutine store_bdf

   subroutine load_newton(neq, rwork, iwork, map, newton)
   !! Copies the state of the Newton iteration from `rwork` and `iwork`.
      integer, intent(in) :: neq
      real(dp), intent(in) :: rwork(*)
      integer, intent(in) :: iwork(*)
      type(workspace_map), intent(in) :: map
      type(newton_state), intent(inout) :: newton

      newton%s = rwork(rwloc_s)
      newton%jcalc = iwork(iwloc_jcalc)
      newton%savr = rwork(map%lsavr:map%lsavr + neq - 1)
      newton%delta = rwork(rwloc_delta:rwloc_delta + neq - 1)
      newton%e = rwork(map%le:map%le + neq - 1)
   end subroutine load_newton

   subroutine store_newton(neq, newton, rwork, iwork, map)
   !! Copies the state of the Newton iteration to `rwork` and `iwork`. With a direct
   !! method, `savr` and `delta` are the same location in `rwork`: `delta` is stored
   !! last, so that it prevails.
      integer, intent(in) :: neq
      type(newton_state), intent(in) :: newton
      real(dp), intent(inout) :: rwork(*)
      integer, intent(inout) :: iwork(*)
      type(workspace_map), intent(in) :: map

      rwork(rwloc_s) = newton%s
      iwork(iwloc_jcalc) = newton%jcalc
      rwork(map%lsavr:map%lsavr + neq - 1) = newton%savr
      rwork(rwloc_delta:rwloc_delta + neq - 1) = newton%delta
      rwork(map%le:map%le + neq - 1) = newton%e
   end subroutine store_newton

   subroutine load_root(nrt, rwork, iwork, map, root)
   !! Copies the state of the root search from `rwork` and `iwork`.
      integer, intent(in) :: nrt
      real(dp), intent(in) :: rwork(*)
      integer, intent(in) :: iwork(*)
      type(workspace_map), intent(in) :: map
      type(root_state), intent(inout) :: root

      root%r0 = rwork(map%lr0:map%lr0 + nrt - 1)
      root%r1 = rwork(map%lr1:map%lr1 + nrt - 1)
      root%rx = rwork(map%lrx:map%lrx + nrt - 1)
      root%t0 = rwork(rwloc_t0)
      root%tlast = rwork(rwloc_tlast)
      root%irfnd = iwork(iwloc_irfnd)
   end subroutine load_root

   subroutine store_root(nrt, root, rwork, iwork, map)
   !! Copies the state of the root search to `rwork` and `iwork`.
      integer, intent(in) :: nrt
      type(root_state), intent(in) :: root
      real(dp), intent(inout) :: rwork(*)
      integer, intent(inout) :: iwork(*)
      type(workspace_map), intent(in) :: map

      rwork(map%lr0:map%lr0 + nrt - 1) = root%r0
      rwork(map%lr1:map%lr1 + nrt - 1) = root%r1
      rwork(map%lrx:map%lrx + nrt - 1) = root%rx
      rwork(rwloc_t0) = root%t0
      rwork(rwloc_tlast) = root%tlast
      iwork(iwloc_irfnd) = root%irfnd
   end subroutine store_root

   !--------------------------------------------------------------------------------------
   ! Layout of the work arrays
   !--------------------------------------------------------------------------------------

   subroutine recall_map(iwork, map)
   !! Recovers the values kept from the first call. `ncphi` must not be recomputed: it
   !! sets the layout of `rwork`, and the caller can lower the maximum order between
   !! calls.
      integer, intent(in) :: iwork(*)
      type(workspace_map), intent(out) :: map

      map%lid = iwork(iwloc_lid)
      map%ncphi = iwork(iwloc_ncphi)
      map%nonneg = iwork(iwloc_nonneg)
   end subroutine recall_map

   subroutine set_offsets(neq, nrt, info, map)
   !! Sets the positions of the segments of `rwork`. For direct methods, `savr` is not
   !! used.
      integer, intent(in) :: neq, nrt, info(20)
      type(workspace_map), intent(inout) :: map

      map%lsavr = rwloc_delta
      if (info(12) /= 0) map%lsavr = rwloc_delta + neq
      map%le = map%lsavr + neq
      map%lwt = map%le + neq
      map%lvt = map%lwt
      if (info(16) /= 0) map%lvt = map%lwt + neq
      map%lphi = map%lvt + neq
      map%lr0 = map%lphi + map%ncphi*neq
      map%lr1 = map%lr0 + nrt
      map%lrx = map%lr1 + nrt
      map%lwm = map%lrx + nrt
   end subroutine set_offsets

end module daskr_driver
