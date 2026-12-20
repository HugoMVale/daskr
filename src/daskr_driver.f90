!-----------------------------------------------------------------------------------------
! Adapted from original Fortran code in `original/solver/ddaskr.f`
!-----------------------------------------------------------------------------------------

module daskr_driver
!! The legacy driver [[ddaskr]], with the calling sequence of the original DASKR.

   use daskr_kinds, only: dp, zero, one
   use daskr_problem, only: psol_t, res_t, rt_t
   use daskr_workspace, only: iwloc_icns, iwloc_irfnd, iwloc_jcalc, iwloc_k, &
          iwloc_kmp, iwloc_kold, iwloc_kprint, iwloc_leniw, iwloc_leniwp, &
          iwloc_lenrw, iwloc_lenwp, iwloc_lid, iwloc_liwp, iwloc_lrwp, iwloc_lsoff, &
          iwloc_maxl, iwloc_miter, iwloc_ml, iwloc_mtype, iwloc_mu, iwloc_mxnh, &
          iwloc_mxnit, iwloc_mxnj, iwloc_mxord, iwloc_ncfl, iwloc_ncfn, iwloc_netf, &
          iwloc_ncphi, iwloc_nje, iwloc_nli, iwloc_nni, iwloc_nonneg, iwloc_npd, iwloc_nps, &
          iwloc_nre, iwloc_nrmax, iwloc_nrtfn, iwloc_ns, iwloc_nst, iwloc_nstl, &
          iwloc_phase, rwloc_alpha, rwloc_beta, rwloc_cj, rwloc_cjold, rwloc_delta, &
          rwloc_epcon, rwloc_epin, rwloc_epli, rwloc_gamma, rwloc_h, rwloc_hmax, &
          rwloc_hold, rwloc_psi, rwloc_round, rwloc_rsqrn, rwloc_s, rwloc_sigma, &
          rwloc_sqrn, rwloc_stol, rwloc_t0, rwloc_tlast, rwloc_tn, rwloc_tstop
   use daskr_norms, only: dcnst0, ddawts, ddwnrm, dinvwt
   use daskr_bdf, only: ddatrp, ddstp
   use daskr_nonlinear, only: dnedd, dnedk
   use daskr_initial, only: ddasic, ddasid, ddasik
   use daskr_roots, only: drchek
   use daskr_messages, only: xerrwd
   implicit none
   private

   public :: ddaskr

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
   !! | `info(18)` | Extra printing in the initial condition calculation. | `0`: none; `1`: minimal printing; `2`: full printing |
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
   !! * **`info(18)`.** Option to get extra printing in initial condition calculation. If
   !!   you have specified `info(18) >= 1`, data will be printed with the error handler
   !!   routines. To print to a non-default unit number `l`, include the line `call
   !!   xsetun(l)` in your program.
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
   !! | -33 | The code has encountered trouble from which it cannot recover. A message is printed explaining the trouble and control is returned to the calling program. For example, this occurs when invalid input is detected. |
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
   !! | `iwork(36)` | `nrte` | The total number of calls to the constraint function routine `rt` so far. |
   !! | `iwork(38:40)` | | Internal: position of the `id` array, number of columns of the history array, and the non-negativity flag, which are kept between calls. |
   !! | `iwork(41:)` | | Input: constraint types (`info(10) = 1` or `3`) and the `id` array (`info(11) = 1` or `info(16) = 1`), see above. |
   !!
   !! Note: the various counters in `iwork` do not include counts during a prior call made
   !! with `info(11) > 0` and `info(14) = 1`.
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
   !! If `idid = -33`, you cannot continue the solution of this problem. An attempt to do
   !! so will result in your run being terminated.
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
   !! | `xerrwd`, `xsetf`, `xsetun`, `ixsav` | Package to handle error messages. |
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
   !! `ddwnrm`, `ddasic`, `ddatrp`, `ddstp`, `drchek`, `xerrwd`. The unit roundoff is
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


      procedure(res_t) :: res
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
         !! interface [[res_t]], with assumed-size arrays.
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
      ! `jac` has two possible interfaces, depending on the method: [[jac_t]] if direct
      ! (`info(12) = 0`), [[jack_t]] if Krylov (`info(12) = 1`). It remains an `external`
      ! dummy argument until wave 3.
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
      procedure(psol_t) :: psol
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
         !! It must match the interface [[psol_t]].
      procedure(rt_t) :: rt
         !! User-defined subroutine for defining the vector \(R(t,y,\dot{y})\) of
         !! constraint functions \(R_i(t,y,\dot{y})\), whose roots are desired during the
         !! integration. It must match the interface [[rt_t]], and have the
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



      integer :: i, ici, icnflg, ier, iindex, irt, iret, itemp, lenic, lenid, lenpd, lenwp
      integer :: leniwp
      integer :: leniw, lenrw, lid, maxl, mband, msave, mxord, ncphi, nonneg, nzflg
      integer :: lsavr, le, lwt, lvt, lphi, lr0, lr1, lrx, lwm, lyic, lypic, lpwk
      integer :: nli0, nni0, ncfn0, ncfl0, nwarn, nwt, nstd, nnid, lsoff
      real(dp) :: atoli, avlin, epconi, floatn, fmaxl, h, h0, hmax, hmin, r, rcfl, rcfn, &
                  rh
      real(dp) :: rtoli, tdist, tn, tnext, tscale, tstop, uround, ypnorm
      logical :: done, lavl, lcfl, lcfn, lwarn
      character(len=80) :: msg

      tstop = zero
      hmax = zero
      h0 = zero
      r = zero
      mband = 0
      h = zero

      if (info(1) == 0) then

         !--------------------------------------------------------------------------------
         ! This block is executed for the initial call only. It contains checking of
         ! inputs and initializations.
         !--------------------------------------------------------------------------------

         ! First check INFO array to make sure all elements of INFO are within the proper
         ! range. (INFO(1) is checked later, because it must be tested on every call.)
         ! ITEMP holds the location within INFO which may be out of range.
         do i = 2, 9
            itemp = i
            if (info(i) /= 0 .and. info(i) /= 1) goto 701
         end do
         itemp = 10
         if (info(10) < 0 .or. info(10) > 3) goto 701
         itemp = 11
         if (info(11) < 0 .or. info(11) > 2) goto 701
         do i = 12, 17
            itemp = i
            if (info(i) /= 0 .and. info(i) /= 1) goto 701
         end do
         itemp = 18
         if (info(18) < 0 .or. info(18) > 2) goto 701

         ! Check NEQ to see if it is positive.
         if (neq <= 0) goto 702

         ! Check and compute maximum order.
         mxord = 5
         if (info(9) /= 0) then
            mxord = iwork(iwloc_mxord)
            if (mxord < 1 .or. mxord > 5) goto 703
         end if
         iwork(iwloc_mxord) = mxord

         ! Set and/or check inputs for constraint checking (INFO(10) .NE. 0).
         ! Set values for ICNFLG, NONNEG, and pointer LID.
         icnflg = 0
         nonneg = 0
         lid = iwloc_icns
         select case (info(10))
         case (0)
            continue
         case (1)
            icnflg = 1
            nonneg = 0
            lid = iwloc_icns + neq
         case (2)
            icnflg = 0
            nonneg = 1
         case default
            icnflg = 1
            nonneg = 1
            lid = iwloc_icns + neq
         end select

         ! Set and/or check inputs for Krylov solver (INFO(12) .NE. 0).
         ! If indicated, set default values for MAXL, KMP, NRMAX, and EPLI.
         ! Otherwise, verify inputs required for iterative solver.
         if (info(12) /= 0) then
            iwork(iwloc_miter) = info(12)
            if (info(13) == 0) then
               iwork(iwloc_maxl) = min(5, neq)
               iwork(iwloc_kmp) = iwork(iwloc_maxl)
               iwork(iwloc_nrmax) = 5
               rwork(rwloc_epli) = 0.05_dp
            else
               if (iwork(iwloc_maxl) < 1 .or. iwork(iwloc_maxl) > neq) goto 720
               if (iwork(iwloc_kmp) < 1 .or. iwork(iwloc_kmp) > iwork(iwloc_maxl)) &
                  goto 721
               if (iwork(iwloc_nrmax) < 0) goto 722
               if (rwork(rwloc_epli) <= zero .or. rwork(rwloc_epli) >= one) goto 723
            end if
         end if

         ! Set and/or check controls for the initial condition calculation
         ! (INFO(11) .GT. 0). If indicated, set default values.
         ! Otherwise, verify inputs required for iterative solver.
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
               if (iwork(iwloc_mxnit) <= 0) goto 725
               if (iwork(iwloc_mxnj) <= 0) goto 725
               if (iwork(iwloc_mxnh) <= 0) goto 725
               lsoff = iwork(iwloc_lsoff)
               if (lsoff < 0 .or. lsoff > 1) goto 725
               if (rwork(rwloc_epin) <= zero) goto 725
            end if
         end if

         ! Below is the computation and checking of the work array lengths LENIW and LENRW,
         ! using direct methods (INFO(12) = 0) or the Krylov methods (INFO(12) = 1).
         lenic = 0
         if (info(10) == 1 .or. info(10) == 3) lenic = neq
         lenid = 0
         if (info(11) == 1 .or. info(16) == 1) lenid = neq
         if (info(12) == 0) then

            ! Compute MTYPE, etc. Check ML and MU.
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
               if (iwork(iwloc_ml) < 0 .or. iwork(iwloc_ml) >= neq) goto 717
               if (iwork(iwloc_mu) < 0 .or. iwork(iwloc_mu) >= neq) goto 718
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

            ! Compute LENIW, LENWP, LENIWP.
            leniw = 40 + lenic + lenid + neq
            lenwp = 0
            leniwp = 0

         else if (info(12) == 1) then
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

         ! Check lengths of RWORK and IWORK.
         iwork(iwloc_leniw) = leniw
         iwork(iwloc_lenrw) = lenrw
         iwork(iwloc_npd) = lenpd
         iwork(iwloc_lrwp) = lenpd - lenwp + 1
         if (lrw < lenrw) goto 704
         if (liw < leniw) goto 705

         ! Save the values that are needed in the calls that follow.
         iwork(iwloc_lid) = lid
         iwork(iwloc_liwp) = lid + lenid
         iwork(iwloc_ncphi) = ncphi
         iwork(iwloc_nonneg) = nonneg

         ! Check ICNSTR for legality.
         if (lenic > 0) then
            do i = 1, neq
               ici = iwork(iwloc_icns - 1 + i)
               if (ici < -2 .or. ici > 2) goto 726
            end do
         end if

         ! Check Y for consistency with constraints.
         if (lenic > 0) then
            call dcnst0(neq, y, iwork(iwloc_icns), iret)
            if (iret /= 0) goto 727
         end if

         ! Check ID for legality and set INDEX = 0 or 1.
         iindex = 1
         if (lenid > 0) then
            iindex = 0
            do i = 1, neq
               if (iwork(lid - 1 + i) /= 1 .and. iwork(lid - 1 + i) /= -1) goto 724
               if (iwork(lid - 1 + i) == -1) iindex = 1
            end do
         end if

         ! Check to see that TOUT is different from T, and NRT .ge. 0.
         if (tout == t) goto 719
         if (nrt < 0) goto 730

         ! Check HMAX.
         if (info(7) /= 0) then
            hmax = rwork(rwloc_hmax)
            if (hmax <= zero) goto 710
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
         iwork(iwloc_kprint) = info(18)
         idid = 1

      else

         !--------------------------------------------------------------------------------
         ! This block is for continuation calls only. Here we check INFO(1), and if the last
         ! step was interrupted, we check whether appropriate action was taken.
         !--------------------------------------------------------------------------------

         if (info(1) /= 1) then
            itemp = 1
            if (info(1) /= -1) goto 701

            ! If we are here, the last step was interrupted by an error condition from
            ! DDSTP, and appropriate action was not taken. This is a fatal error.
            msg = 'DASKR--  THE LAST STEP TERMINATED WITH A NEGATIVE'
            call xerrwd(msg, 49, 201, 0, 0, 0, 0, 0, zero, zero)
            msg = 'DASKR--  VALUE (=I1) OF IDID AND NO APPROPRIATE'
            call xerrwd(msg, 47, 202, 0, 1, idid, 0, 0, zero, zero)
            msg = 'DASKR--  ACTION WAS TAKEN. RUN TERMINATED'
            call xerrwd(msg, 41, 203, 1, 0, 0, 0, 0, zero, zero)
            return
         end if

         ! Recover the values kept from the initial call. `ncphi` must not be
         ! recomputed: it sets the layout of RWORK, and the caller can lower the maximum
         ! order between calls.
         lid = iwork(iwloc_lid)
         ncphi = iwork(iwloc_ncphi)
         nonneg = iwork(iwloc_nonneg)

      end if

      !-----------------------------------------------------------------------------------
      ! This block is executed on all calls.
      !
      ! Counters are saved for later checks of performance. Then the error tolerance
      ! parameters are checked, and the work array pointers are set.
      !-----------------------------------------------------------------------------------

      ! Save counters for use later.
      iwork(iwloc_nstl) = iwork(iwloc_nst)
      nli0 = iwork(iwloc_nli)
      nni0 = iwork(iwloc_nni)
      ncfn0 = iwork(iwloc_ncfn)
      ncfl0 = iwork(iwloc_ncfl)
      nwarn = 0

      ! Check RTOL and ATOL.
      nzflg = 0
      rtoli = rtol(1)
      atoli = atol(1)
      do i = 1, neq
         if (info(2) == 1) rtoli = rtol(i)
         if (info(2) == 1) atoli = atol(i)
         if (rtoli > zero .or. atoli > zero) nzflg = 1
         if (rtoli < zero) goto 706
         if (atoli < zero) goto 707
      end do
      if (nzflg == 0) goto 708

      ! Set pointers to RWORK and IWORK segments. For direct methods, SAVR is not used.
      lsavr = rwloc_delta
      if (info(12) /= 0) lsavr = rwloc_delta + neq
      le = lsavr + neq
      lwt = le + neq
      lvt = lwt
      if (info(16) /= 0) lvt = lwt + neq
      lphi = lvt + neq
      lr0 = lphi + ncphi*neq
      lr1 = lr0 + nrt
      lrx = lr1 + nrt
      lwm = lrx + nrt

      if (info(1) == 0) then

         !--------------------------------------------------------------------------------
         ! This block is executed on the initial call only. Set the initial step size, the
         ! error weight vector, and PHI. Compute unknown initial components of Y and YPRIME,
         ! if requested.
         !--------------------------------------------------------------------------------

         tn = t
         idid = 1

         ! Set error weight array WT and altered weight array VT.
         call ddawts(neq, info(2), rtol, atol, y, rwork(lwt), rpar, ipar)
         call dinvwt(neq, rwork(lwt), ier)
         if (ier /= 0) goto 713
         if (info(16) /= 0) then
            do i = 1, neq
               rwork(lvt + i - 1) = max(iwork(lid + i - 1), 0)*rwork(lwt + i - 1)
            end do
         end if

         ! Compute unit roundoff and HMIN.
         uround = epsilon(one)
         rwork(rwloc_round) = uround
         hmin = 4.0_dp*uround*max(abs(t), abs(tout))

         ! Set/check STPTOL control for initial condition calculation.
         if (info(11) /= 0) then
            if (info(17) == 0) then
               rwork(rwloc_stol) = uround**0.6667_dp
            else
               if (rwork(rwloc_stol) <= zero) goto 725
            end if
         end if

         ! Compute EPCON and square root of NEQ and its reciprocal, used inside iterative
         ! solver.
         rwork(rwloc_epcon) = 0.33_dp
         floatn = neq
         rwork(rwloc_sqrn) = sqrt(floatn)
         rwork(rwloc_rsqrn) = 1.0_dp/rwork(rwloc_sqrn)

         ! Check initial interval to see that it is long enough.
         tdist = abs(tout - t)
         if (tdist < hmin) goto 714

         ! Check H0, if this was input.
         if (info(8) /= 0) then
            h0 = rwork(rwloc_h)
            if ((tout - t)*h0 < zero) goto 711
            if (h0 == zero) goto 712
         else
            ! Compute initial stepsize, to be used by either DDSTP or DDASIC, depending on
            ! INFO(11).
            h0 = 0.001_dp*tdist
            ypnorm = ddwnrm(neq, yprime, rwork(lvt), rpar, ipar)
            if (ypnorm > 0.5_dp/h0) h0 = 0.5_dp/ypnorm
            h0 = sign(h0, tout - t)
         end if

         ! Adjust H0 if necessary to meet HMAX bound.
         if (info(7) /= 0) then
            rh = abs(h0)/rwork(rwloc_hmax)
            if (rh > one) h0 = h0/rh
         end if

         ! Check against TSTOP, if applicable.
         if (info(4) /= 0) then
            tstop = rwork(rwloc_tstop)
            if ((tstop - t)*h0 < zero) goto 715
            if ((t + h0 - tstop)*h0 > zero) h0 = tstop - t
            if ((tstop - tout)*h0 < zero) goto 709
         end if

         if (info(11) /= 0) then

            ! Compute unknown components of initial Y and YPRIME, depending on INFO(11) and
            ! INFO(12). INFO(12) represents the nonlinear solver type (direct/Krylov). Pass
            ! the name of the specific nonlinear solver, depending on INFO(12). The location
            ! of the work arrays SAVR, YIC, YPIC, PWK also differ in the two cases.
            ! For use in stopping tests, pass TSCALE = TDIST if INDEX = 0.
            nwt = 1
            epconi = rwork(rwloc_epin)*rwork(rwloc_epcon)
            tscale = zero
            if (iindex == 0) tscale = tdist
            do
               if (info(12) == 0) then
                  lyic = lphi + 2*neq
                  lypic = lyic + neq
                  lpwk = lypic
                  call ddasic(tn, y, yprime, neq, info(11), iwork(lid), &
                              res, jac, psol, h0, tscale, rwork(lwt), nwt, idid, rpar, &
                              ipar, &
                              rwork(lphi), rwork(lsavr), rwork(rwloc_delta), rwork(le), &
                              rwork(lyic), rwork(lypic), rwork(lpwk), rwork(lwm), iwork, &
                              rwork(rwloc_round), rwork(rwloc_epli), rwork(rwloc_sqrn), &
                              rwork(rwloc_rsqrn), epconi, rwork(rwloc_stol), info(15), &
                              icnflg, iwork(iwloc_icns), ddasid)
               else
                  lyic = lwm
                  lypic = lyic + neq
                  lpwk = lypic + neq
                  call ddasic(tn, y, yprime, neq, info(11), iwork(lid), &
                              res, jac, psol, h0, tscale, rwork(lwt), nwt, idid, rpar, &
                              ipar, &
                              rwork(lphi), rwork(lsavr), rwork(rwloc_delta), rwork(le), &
                              rwork(lyic), rwork(lypic), rwork(lpwk), rwork(lwm), iwork, &
                              rwork(rwloc_round), rwork(rwloc_epli), rwork(rwloc_sqrn), &
                              rwork(rwloc_rsqrn), epconi, rwork(rwloc_stol), info(15), &
                              icnflg, iwork(iwloc_icns), ddasik)
               end if

               if (idid < 0) goto 600

               ! DDASIC was successful. If this was the first call to DDASIC, update the WT
               ! array (with the current Y) and call it again.
               if (nwt == 2) exit
               nwt = 2
               call ddawts(neq, info(2), rtol, atol, y, rwork(lwt), rpar, ipar)
               call dinvwt(neq, rwork(lwt), ier)
               if (ier /= 0) goto 713
            end do

            ! If INFO(14) = 1, return now with IDID = 4.
            if (info(14) == 1) then
               idid = 4
               h = h0
               if (info(11) == 1) rwork(rwloc_hold) = h0
               goto 590
            end if

            ! Update the WT and VT arrays one more time, with the new Y.
            call ddawts(neq, info(2), rtol, atol, y, rwork(lwt), rpar, ipar)
            call dinvwt(neq, rwork(lwt), ier)
            if (ier /= 0) goto 713
            if (info(16) /= 0) then
               do i = 1, neq
                  rwork(lvt + i - 1) = max(iwork(lid + i - 1), 0)*rwork(lwt + i - 1)
               end do
            end if

            ! Reset the initial stepsize to be used by DDSTP. Use H0, if this was input.
            ! Otherwise, recompute H0, and adjust it if necessary to meet HMAX bound.
            if (info(8) /= 0) then
               h0 = rwork(rwloc_h)
            else
               h0 = 0.001_dp*tdist
               ypnorm = ddwnrm(neq, yprime, rwork(lvt), rpar, ipar)
               if (ypnorm > 0.5_dp/h0) h0 = 0.5_dp/ypnorm
               h0 = sign(h0, tout - t)
            end if

            if (info(7) /= 0) then
               rh = abs(h0)/rwork(rwloc_hmax)
               if (rh > one) h0 = h0/rh
            end if

            ! Check against TSTOP, if applicable.
            if (info(4) /= 0) then
               tstop = rwork(rwloc_tstop)
               if ((t + h0 - tstop)*h0 > zero) h0 = tstop - t
            end if

         end if

         ! Load H and RWORK(LH) with H0.
         h = h0
         rwork(rwloc_h) = h

         ! Load Y and H*YPRIME into PHI(*,1) and PHI(*,2).
         itemp = lphi + neq
         do i = 1, neq
            rwork(lphi + i - 1) = y(i)
            rwork(itemp + i - 1) = h*yprime(i)
         end do

         ! Initialize T0 in RWORK; check for a zero of R near initial T.
         rwork(rwloc_t0) = t
         iwork(iwloc_irfnd) = 0
         rwork(rwloc_psi) = h
         rwork(rwloc_psi + 1) = 2.0_dp*h
         iwork(iwloc_kold) = 1
         if (nrt /= 0) then
            call drchek(1, rt, nrt, neq, t, tout, y, yprime, rwork(lphi), &
                        rwork(rwloc_psi), iwork(iwloc_kold), rwork(lr0), rwork(lr1), &
                        rwork(lrx), jroot, irt, rwork(rwloc_round), info(3), &
                        rwork, iwork, rpar, ipar)
            if (irt < 0) goto 731
         end if

      else

         !--------------------------------------------------------------------------------
         ! This block is for continuation calls only. Its purpose is to check stop
         ! conditions before taking a step. Adjust H if necessary to meet HMAX bound.
         !--------------------------------------------------------------------------------

         uround = rwork(rwloc_round)
         done = .false.
         tn = rwork(rwloc_tn)
         h = rwork(rwloc_h)
         if (nrt /= 0) then
            ! Check for a zero of R near TN.
            call drchek(2, rt, nrt, neq, tn, tout, y, yprime, rwork(lphi), &
                        rwork(rwloc_psi), iwork(iwloc_kold), rwork(lr0), rwork(lr1), &
                        rwork(lrx), jroot, irt, rwork(rwloc_round), info(3), &
                        rwork, iwork, rpar, ipar)
            if (irt < 0) goto 731
            if (irt == 1) then
               iwork(iwloc_irfnd) = 1
               idid = 5
               t = rwork(rwloc_t0)
               goto 590
            end if
         end if

         if (info(7) /= 0) then
            rh = abs(h)/rwork(rwloc_hmax)
            if (rh > one) h = h/rh
         end if
         if (t == tout) goto 719
         if ((t - tout)*h > zero) goto 711

         if (info(4) /= 1) then

            ! No TSTOP.
            if (info(3) /= 1) then
               ! Interval-output mode.
               if ((tn - tout)*h >= zero) then
                  call ddatrp(tn, tout, y, yprime, neq, iwork(iwloc_kold), rwork(lphi), &
                              rwork(rwloc_psi))
                  t = tout
                  idid = 3
                  done = .true.
               end if
            else if ((tn - t)*h > zero) then
               ! Intermediate-output mode.
               if ((tn - tout)*h >= zero) then
                  call ddatrp(tn, tout, y, yprime, neq, iwork(iwloc_kold), rwork(lphi), &
                              rwork(rwloc_psi))
                  t = tout
                  idid = 3
               else
                  call ddatrp(tn, tn, y, yprime, neq, iwork(iwloc_kold), rwork(lphi), &
                              rwork(rwloc_psi))
                  t = tn
                  idid = 1
               end if
               done = .true.
            end if

         else

            ! TSTOP.
            tstop = rwork(rwloc_tstop)
            if ((tn - tstop)*h > zero) goto 715
            if ((tstop - tout)*h < zero) goto 709
            if (info(3) /= 1) then
               ! Interval-output mode.
               if ((tn - tout)*h >= zero) then
                  call ddatrp(tn, tout, y, yprime, neq, iwork(iwloc_kold), rwork(lphi), &
                              rwork(rwloc_psi))
                  t = tout
                  idid = 3
                  done = .true.
               end if
            else if ((tn - t)*h > zero) then
               ! Intermediate-output mode.
               if ((tn - tout)*h >= zero) then
                  call ddatrp(tn, tout, y, yprime, neq, iwork(iwloc_kold), rwork(lphi), &
                              rwork(rwloc_psi))
                  t = tout
                  idid = 3
               else
                  call ddatrp(tn, tn, y, yprime, neq, iwork(iwloc_kold), rwork(lphi), &
                              rwork(rwloc_psi))
                  t = tn
                  idid = 1
               end if
               done = .true.
            end if

            if (.not. done) then
               ! Check whether we are within roundoff of TSTOP.
               if (abs(tn - tstop) > 100.0_dp*uround*(abs(tn) + abs(h))) then
                  tnext = tn + h
                  if ((tnext - tstop)*h > zero) then
                     h = tstop - tn
                     rwork(rwloc_h) = h
                  end if
               else
                  call ddatrp(tn, tstop, y, yprime, neq, iwork(iwloc_kold), rwork(lphi), &
                              rwork(rwloc_psi))
                  idid = 2
                  t = tstop
                  done = .true.
               end if
            end if

         end if

         if (done) goto 590

      end if

      !-----------------------------------------------------------------------------------
      ! The next block contains the call to the one-step integrator DDSTP. This is a looping
      ! point for the integration steps. Check for too many steps. Check for poor
      ! Newton/Krylov performance. Update WT. Check for too much accuracy requested.
      ! Compute minimum stepsize.
      !-----------------------------------------------------------------------------------

      do

         ! Check for too many steps.
         if ((iwork(iwloc_nst) - iwork(iwloc_nstl)) >= 500) then
            idid = -1
            goto 600
         end if

         ! Check for poor Newton/Krylov performance.
         if (info(12) /= 0) then
            nstd = iwork(iwloc_nst) - iwork(iwloc_nstl)
            nnid = iwork(iwloc_nni) - nni0
            if (nstd >= 10 .and. nnid /= 0) then
               avlin = real(iwork(iwloc_nli) - nli0, dp)/real(nnid, dp)
               rcfn = real(iwork(iwloc_ncfn) - ncfn0, dp)/real(nstd, dp)
               rcfl = real(iwork(iwloc_ncfl) - ncfl0, dp)/real(nnid, dp)
               fmaxl = iwork(iwloc_maxl)
               lavl = avlin > fmaxl
               lcfn = rcfn > 0.9_dp
               lcfl = rcfl > 0.9_dp
               lwarn = lavl .or. lcfn .or. lcfl
               if (lwarn) then
                  nwarn = nwarn + 1
                  if (nwarn <= 10) then
                     if (lavl) then
                        msg = 'DASKR-- Warning. Poor iterative algorithm performance   '
                        call xerrwd(msg, 56, 501, 0, 0, 0, 0, 0, zero, zero)
                        msg = '      at T = R1. Average no. of linear iterations = R2  '
                        call xerrwd(msg, 56, 501, 0, 0, 0, 0, 2, tn, avlin)
                     end if
                     if (lcfn) then
                        msg = 'DASKR-- Warning. Poor iterative algorithm performance   '
                        call xerrwd(msg, 56, 502, 0, 0, 0, 0, 0, zero, zero)
                        msg = '      at T = R1. Nonlinear convergence failure rate = R2'
                        call xerrwd(msg, 56, 502, 0, 0, 0, 0, 2, tn, rcfn)
                     end if
                     if (lcfl) then
                        msg = 'DASKR-- Warning. Poor iterative algorithm performance   '
                        call xerrwd(msg, 56, 503, 0, 0, 0, 0, 0, zero, zero)
                        msg = '      at T = R1. Linear convergence failure rate = R2   '
                        call xerrwd(msg, 56, 503, 0, 0, 0, 0, 2, tn, rcfl)
                     end if
                  end if
               end if
            end if
         end if

         ! Update WT and VT, if this is not the first call.
         call ddawts(neq, info(2), rtol, atol, rwork(lphi), rwork(lwt), rpar, ipar)
         call dinvwt(neq, rwork(lwt), ier)
         if (ier /= 0) then
            idid = -3
            goto 600
         end if
         if (info(16) /= 0) then
            do i = 1, neq
               rwork(lvt + i - 1) = max(iwork(lid + i - 1), 0)*rwork(lwt + i - 1)
            end do
         end if

         ! Test for too much accuracy requested.
         r = ddwnrm(neq, rwork(lphi), rwork(lwt), rpar, ipar)*100.0_dp*uround
         if (.not. (r <= one)) then
            ! Multiply RTOL and ATOL by R and return.
            if (info(2) == 1) then
               do i = 1, neq
                  rtol(i) = r*rtol(i)
                  atol(i) = r*atol(i)
               end do
            else
               rtol(1) = r*rtol(1)
               atol(1) = r*atol(1)
            end if
            idid = -2
            goto 600
         end if

         ! Compute minimum stepsize.
         hmin = 4.0_dp*uround*max(abs(tn), abs(tout))

         ! Test H vs. HMAX
         if (info(7) /= 0) then
            rh = abs(h)/rwork(rwloc_hmax)
            if (rh > one) h = h/rh
         end if

         ! Call the one-step integrator. Note that INFO(12) represents the nonlinear solver
         ! type. Pass the required nonlinear solver, depending upon INFO(12).
         if (info(12) == 0) then
            call ddstp(tn, y, yprime, neq, &
                       res, jac, psol, h, rwork(lwt), rwork(lvt), info(1), idid, rpar, &
                       ipar, &
                       rwork(lphi), rwork(lsavr), rwork(rwloc_delta), rwork(le), &
                       rwork(lwm), iwork, &
                       rwork(rwloc_alpha), rwork(rwloc_beta), rwork(rwloc_gamma), &
                       rwork(rwloc_psi), rwork(rwloc_sigma), &
                       rwork(rwloc_cj), rwork(rwloc_cjold), rwork(rwloc_hold), &
                       rwork(rwloc_s), hmin, &
                       rwork(rwloc_round), rwork(rwloc_epli), rwork(rwloc_sqrn), &
                       rwork(rwloc_rsqrn), &
                       rwork(rwloc_epcon), iwork(iwloc_phase), iwork(iwloc_jcalc), &
                       info(15), iwork(iwloc_k), iwork(iwloc_kold), iwork(iwloc_ns), &
                       nonneg, &
                       info(12), &
                       dnedd)
         else
            call ddstp(tn, y, yprime, neq, &
                       res, jac, psol, h, rwork(lwt), rwork(lvt), info(1), idid, rpar, &
                       ipar, &
                       rwork(lphi), rwork(lsavr), rwork(rwloc_delta), rwork(le), &
                       rwork(lwm), iwork, &
                       rwork(rwloc_alpha), rwork(rwloc_beta), rwork(rwloc_gamma), &
                       rwork(rwloc_psi), rwork(rwloc_sigma), &
                       rwork(rwloc_cj), rwork(rwloc_cjold), rwork(rwloc_hold), &
                       rwork(rwloc_s), hmin, &
                       rwork(rwloc_round), rwork(rwloc_epli), rwork(rwloc_sqrn), &
                       rwork(rwloc_rsqrn), &
                       rwork(rwloc_epcon), iwork(iwloc_phase), iwork(iwloc_jcalc), &
                       info(15), iwork(iwloc_k), iwork(iwloc_kold), iwork(iwloc_ns), &
                       nonneg, &
                       info(12), &
                       dnedk)
         end if

         if (idid < 0) goto 600

         !--------------------------------------------------------------------------------
         ! This block handles the case of a successful return from DDSTP (IDID=1). Test for
         ! stop conditions.
         !--------------------------------------------------------------------------------

         if (nrt /= 0) then
            ! Check for a zero of R near TN.
            call drchek(3, rt, nrt, neq, tn, tout, y, yprime, rwork(lphi), &
                        rwork(rwloc_psi), iwork(iwloc_kold), rwork(lr0), rwork(lr1), &
                        rwork(lrx), jroot, irt, rwork(rwloc_round), info(3), &
                        rwork, iwork, rpar, ipar)
            if (irt == 1) then
               iwork(iwloc_irfnd) = 1
               idid = 5
               t = rwork(rwloc_t0)
               goto 590
            end if
         end if

         if (info(4) == 0) then

            ! Stopping tests for the case of no TSTOP.
            if ((tn - tout)*h >= zero) then
               call ddatrp(tn, tout, y, yprime, neq, iwork(iwloc_kold), rwork(lphi), &
                           rwork(rwloc_psi))
               t = tout
               idid = 3
               goto 590
            end if
            if (info(3) == 0) cycle
            t = tn
            idid = 1
            goto 590

         end if

         if (info(3) == 0) then

            ! Stopping tests for the TSTOP case, interval-output mode.
            if (abs(tn - tstop) <= 100.0_dp*uround*(abs(tn) + abs(h))) then
               call ddatrp(tn, tstop, y, yprime, neq, iwork(iwloc_kold), rwork(lphi), &
                           rwork(rwloc_psi))
               t = tstop
               idid = 2
               goto 590
            end if
            if ((tn - tout)*h >= zero) then
               call ddatrp(tn, tout, y, yprime, neq, iwork(iwloc_kold), rwork(lphi), &
                           rwork(rwloc_psi))
               t = tout
               idid = 3
               goto 590
            end if
            tnext = tn + h
            if ((tnext - tstop)*h > zero) h = tstop - tn
            cycle

         end if

         ! Stopping tests for the TSTOP case, intermediate-output mode.
         if (abs(tn - tstop) <= 100.0_dp*uround*(abs(tn) + abs(h))) then
            call ddatrp(tn, tstop, y, yprime, neq, iwork(iwloc_kold), rwork(lphi), &
                        rwork(rwloc_psi))
            t = tstop
            idid = 2
            goto 590
         end if
         if ((tn - tout)*h >= zero) then
            call ddatrp(tn, tout, y, yprime, neq, iwork(iwloc_kold), rwork(lphi), &
                        rwork(rwloc_psi))
            t = tout
            idid = 3
            goto 590
         end if
         t = tn
         idid = 1
         goto 590

      end do

      !-----------------------------------------------------------------------------------
      ! All successful returns from DASKR are made from this block.
      !-----------------------------------------------------------------------------------

   590 continue
      rwork(rwloc_tn) = tn
      rwork(rwloc_tlast) = t
      rwork(rwloc_h) = h
      return

      !-----------------------------------------------------------------------------------
      ! This block handles all unsuccessful returns other than for illegal input.
      !-----------------------------------------------------------------------------------

   600 continue
      select case (-idid)

      case (4)
         continue

      case (2)
         ! Too much accuracy for machine precision.
         msg = 'DASKR--  AT T (=R1) TOO MUCH ACCURACY REQUESTED'
         call xerrwd(msg, 47, 620, 0, 0, 0, 0, 1, tn, zero)
         msg = 'DASKR--  FOR PRECISION OF MACHINE. RTOL AND ATOL'
         call xerrwd(msg, 48, 621, 0, 0, 0, 0, 0, zero, zero)
         msg = 'DASKR--  WERE INCREASED BY A FACTOR R (=R1)'
         call xerrwd(msg, 43, 622, 0, 0, 0, 0, 1, r, zero)

      case (3)
         ! WT(I) .LE. 0.0D0 for some I (not at start of problem).
         msg = 'DASKR--  AT T (=R1) SOME ELEMENT OF WT'
         call xerrwd(msg, 38, 630, 0, 0, 0, 0, 1, tn, zero)
         msg = 'DASKR--  HAS BECOME .LE. 0.0'
         call xerrwd(msg, 28, 631, 0, 0, 0, 0, 0, zero, zero)

      case (5)
         ! The preconditioner had repeated failures.
         msg = 'DASKR--  AT T (=R1) AND STEPSIZE H (=R2) THE'
         call xerrwd(msg, 44, 655, 0, 0, 0, 0, 2, tn, h)
         msg = 'DASKR--  PRECONDITIONER HAD REPEATED FAILURES.'
         call xerrwd(msg, 46, 656, 0, 0, 0, 0, 0, zero, zero)

      case (6)
         ! Error test failed repeatedly or with H=HMIN.
         msg = 'DASKR--  AT T (=R1) AND STEPSIZE H (=R2) THE'
         call xerrwd(msg, 44, 640, 0, 0, 0, 0, 2, tn, h)
         msg = 'DASKR--  ERROR TEST FAILED REPEATEDLY OR WITH ABS(H)=HMIN'
         call xerrwd(msg, 57, 641, 0, 0, 0, 0, 0, zero, zero)

      case (7)
         ! Nonlinear solver failed to converge repeatedly or with H=HMIN.
         msg = 'DASKR--  AT T (=R1) AND STEPSIZE H (=R2) THE'
         call xerrwd(msg, 44, 650, 0, 0, 0, 0, 2, tn, h)
         msg = 'DASKR--  NONLINEAR SOLVER FAILED TO CONVERGE'
         call xerrwd(msg, 44, 651, 0, 0, 0, 0, 0, zero, zero)
         msg = 'DASKR--  REPEATEDLY OR WITH ABS(H)=HMIN'
         call xerrwd(msg, 40, 652, 0, 0, 0, 0, 0, zero, zero)

      case (8)
         ! The iteration matrix is singular.
         msg = 'DASKR--  AT T (=R1) AND STEPSIZE H (=R2) THE'
         call xerrwd(msg, 44, 660, 0, 0, 0, 0, 2, tn, h)
         msg = 'DASKR--  ITERATION MATRIX IS SINGULAR.'
         call xerrwd(msg, 38, 661, 0, 0, 0, 0, 0, zero, zero)

      case (9)
         ! Nonlinear system failure preceded by error test failures.
         msg = 'DASKR--  AT T (=R1) AND STEPSIZE H (=R2) THE'
         call xerrwd(msg, 44, 670, 0, 0, 0, 0, 2, tn, h)
         msg = 'DASKR--  NONLINEAR SOLVER COULD NOT CONVERGE.'
         call xerrwd(msg, 45, 671, 0, 0, 0, 0, 0, zero, zero)
         msg = 'DASKR--  ALSO, THE ERROR TEST FAILED REPEATEDLY.'
         call xerrwd(msg, 49, 672, 0, 0, 0, 0, 0, zero, zero)

      case (10)
         ! Nonlinear system failure because IRES = -1.
         msg = 'DASKR--  AT T (=R1) AND STEPSIZE H (=R2) THE'
         call xerrwd(msg, 44, 675, 0, 0, 0, 0, 2, tn, h)
         msg = 'DASKR--  NONLINEAR SYSTEM SOLVER COULD NOT CONVERGE'
         call xerrwd(msg, 51, 676, 0, 0, 0, 0, 0, zero, zero)
         msg = 'DASKR--  BECAUSE IRES WAS EQUAL TO MINUS ONE'
         call xerrwd(msg, 44, 677, 0, 0, 0, 0, 0, zero, zero)

      case (11)
         ! Failure because IRES = -2.
         msg = 'DASKR--  AT T (=R1) AND STEPSIZE H (=R2)'
         call xerrwd(msg, 40, 680, 0, 0, 0, 0, 2, tn, h)
         msg = 'DASKR--  IRES WAS EQUAL TO MINUS TWO'
         call xerrwd(msg, 36, 681, 0, 0, 0, 0, 0, zero, zero)

      case (12)
         ! Failed to compute initial YPRIME.
         msg = 'DASKR--  AT T (=R1) AND STEPSIZE H (=R2) THE'
         call xerrwd(msg, 44, 685, 0, 0, 0, 0, 0, zero, zero)
         msg = 'DASKR--  INITIAL (Y,YPRIME) COULD NOT BE COMPUTED'
         call xerrwd(msg, 49, 686, 0, 0, 0, 0, 2, tn, h0)

      case (13)
         ! Failure because IER was negative from PSOL.
         msg = 'DASKR--  AT T (=R1) AND STEPSIZE H (=R2)'
         call xerrwd(msg, 40, 690, 0, 0, 0, 0, 2, tn, h)
         msg = 'DASKR--  IER WAS NEGATIVE FROM PSOL'
         call xerrwd(msg, 35, 691, 0, 0, 0, 0, 0, zero, zero)

      case (14)
         ! Failure because the linear system solver could not converge.
         msg = 'DASKR--  AT T (=R1) AND STEPSIZE H (=R2) THE'
         call xerrwd(msg, 44, 695, 0, 0, 0, 0, 2, tn, h)
         msg = 'DASKR--  LINEAR SYSTEM SOLVER COULD NOT CONVERGE.'
         call xerrwd(msg, 50, 696, 0, 0, 0, 0, 0, zero, zero)

      case default
         ! The maximum number of steps was taken before reaching tout.
         msg = 'DASKR--  AT CURRENT T (=R1)  500 STEPS'
         call xerrwd(msg, 38, 610, 0, 0, 0, 0, 1, tn, zero)
         msg = 'DASKR--  TAKEN ON THIS CALL BEFORE REACHING TOUT'
         call xerrwd(msg, 48, 611, 0, 0, 0, 0, 0, zero, zero)

      end select

      info(1) = -1
      t = tn
      rwork(rwloc_tn) = tn
      rwork(rwloc_h) = h
      return

      !-----------------------------------------------------------------------------------
      ! This block handles all error returns due to illegal input, as detected before
      ! calling DDSTP. First the error message routine is called. If this happens twice in
      ! succession, execution is terminated.
      !-----------------------------------------------------------------------------------

   701 msg = 'DASKR--  ELEMENT (=I1) OF INFO VECTOR IS NOT VALID'
      call xerrwd(msg, 50, 1, 0, 1, itemp, 0, 0, zero, zero)
      goto 750
   702 msg = 'DASKR--  NEQ (=I1) .LE. 0'
      call xerrwd(msg, 25, 2, 0, 1, neq, 0, 0, zero, zero)
      goto 750
   703 msg = 'DASKR--  MAXORD (=I1) NOT IN RANGE'
      call xerrwd(msg, 34, 3, 0, 1, mxord, 0, 0, zero, zero)
      goto 750
   704 msg = 'DASKR--  RWORK LENGTH NEEDED, LENRW (=I1), EXCEEDS LRW (=I2)'
      call xerrwd(msg, 60, 4, 0, 2, lenrw, lrw, 0, zero, zero)
      goto 750
   705 msg = 'DASKR--  IWORK LENGTH NEEDED, LENIW (=I1), EXCEEDS LIW (=I2)'
      call xerrwd(msg, 60, 5, 0, 2, leniw, liw, 0, zero, zero)
      goto 750
   706 msg = 'DASKR--  SOME ELEMENT OF RTOL IS .LT. 0'
      call xerrwd(msg, 39, 6, 0, 0, 0, 0, 0, zero, zero)
      goto 750
   707 msg = 'DASKR--  SOME ELEMENT OF ATOL IS .LT. 0'
      call xerrwd(msg, 39, 7, 0, 0, 0, 0, 0, zero, zero)
      goto 750
   708 msg = 'DASKR--  ALL ELEMENTS OF RTOL AND ATOL ARE ZERO'
      call xerrwd(msg, 47, 8, 0, 0, 0, 0, 0, zero, zero)
      goto 750
   709 msg = 'DASKR--  INFO(4) = 1 AND TSTOP (=R1) BEHIND TOUT (=R2)'
      call xerrwd(msg, 54, 9, 0, 0, 0, 0, 2, tstop, tout)
      goto 750
   710 msg = 'DASKR--  HMAX (=R1) .LT. 0.0'
      call xerrwd(msg, 28, 10, 0, 0, 0, 0, 1, hmax, zero)
      goto 750
   711 msg = 'DASKR--  TOUT (=R1) BEHIND T (=R2)'
      call xerrwd(msg, 34, 11, 0, 0, 0, 0, 2, tout, t)
      goto 750
   712 msg = 'DASKR--  INFO(8)=1 AND H0=0.0'
      call xerrwd(msg, 29, 12, 0, 0, 0, 0, 0, zero, zero)
      goto 750
   713 msg = 'DASKR--  SOME ELEMENT OF WT IS .LE. 0.0'
      call xerrwd(msg, 39, 13, 0, 0, 0, 0, 0, zero, zero)
      goto 750
   714 msg = 'DASKR-- TOUT (=R1) TOO CLOSE TO T (=R2) TO START INTEGRATION'
      call xerrwd(msg, 60, 14, 0, 0, 0, 0, 2, tout, t)
      goto 750
   715 msg = 'DASKR--  INFO(4)=1 AND TSTOP (=R1) BEHIND T (=R2)'
      call xerrwd(msg, 49, 15, 0, 0, 0, 0, 2, tstop, t)
      goto 750
   717 msg = 'DASKR--  ML (=I1) ILLEGAL. EITHER .LT. 0 OR .GT. NEQ'
      call xerrwd(msg, 52, 17, 0, 1, iwork(iwloc_ml), 0, 0, zero, zero)
      goto 750
   718 msg = 'DASKR--  MU (=I1) ILLEGAL. EITHER .LT. 0 OR .GT. NEQ'
      call xerrwd(msg, 52, 18, 0, 1, iwork(iwloc_mu), 0, 0, zero, zero)
      goto 750
   719 msg = 'DASKR--  TOUT (=R1) IS EQUAL TO T (=R2)'
      call xerrwd(msg, 39, 19, 0, 0, 0, 0, 2, tout, t)
      goto 750
   720 msg = 'DASKR--  MAXL (=I1) ILLEGAL. EITHER .LT. 1 OR .GT. NEQ'
      call xerrwd(msg, 54, 20, 0, 1, iwork(iwloc_maxl), 0, 0, zero, zero)
      goto 750
   721 msg = 'DASKR--  KMP (=I1) ILLEGAL. EITHER .LT. 1 OR .GT. MAXL'
      call xerrwd(msg, 54, 21, 0, 1, iwork(iwloc_kmp), 0, 0, zero, zero)
      goto 750
   722 msg = 'DASKR--  NRMAX (=I1) ILLEGAL. .LT. 0'
      call xerrwd(msg, 36, 22, 0, 1, iwork(iwloc_nrmax), 0, 0, zero, zero)
      goto 750
   723 msg = 'DASKR--  EPLI (=R1) ILLEGAL. EITHER .LE. 0.D0 OR .GE. 1.D0'
      call xerrwd(msg, 58, 23, 0, 0, 0, 0, 1, rwork(rwloc_epli), zero)
      goto 750
   724 msg = 'DASKR--  ILLEGAL IWORK VALUE FOR INFO(11) .NE. 0'
      call xerrwd(msg, 48, 24, 0, 0, 0, 0, 0, zero, zero)
      goto 750
   725 msg = 'DASKR--  ONE OF THE INPUTS FOR INFO(17) = 1 IS ILLEGAL'
      call xerrwd(msg, 54, 25, 0, 0, 0, 0, 0, zero, zero)
      goto 750
   726 msg = 'DASKR--  ILLEGAL IWORK VALUE FOR INFO(10) .NE. 0'
      call xerrwd(msg, 48, 26, 0, 0, 0, 0, 0, zero, zero)
      goto 750
   727 msg = 'DASKR--  Y(I) AND IWORK(40+I) (I=I1) INCONSISTENT'
      call xerrwd(msg, 49, 27, 0, 1, iret, 0, 0, zero, zero)
      goto 750
   730 msg = 'DASKR--  NRT (=I1) .LT. 0'
      call xerrwd(msg, 25, 30, 1, 1, nrt, 0, 0, zero, zero)
      goto 750
   731 msg = 'DASKR--  R IS ILL-DEFINED.  ZERO VALUES WERE FOUND AT TWO'
      call xerrwd(msg, 57, 31, 1, 0, 0, 0, 0, zero, zero)
      msg = '         VERY CLOSE T VALUES, AT T = R1'
      call xerrwd(msg, 39, 31, 1, 0, 0, 0, 1, rwork(rwloc_t0), zero)

   750 continue
      if (info(1) /= -1) then
         info(1) = -1
         idid = -33
         return
      end if
      msg = 'DASKR--  REPEATED OCCURRENCES OF ILLEGAL INPUT'
      call xerrwd(msg, 46, 701, 0, 0, 0, 0, 0, zero, zero)
      msg = 'DASKR--  RUN TERMINATED. APPARENT INFINITE LOOP'
      call xerrwd(msg, 47, 702, 1, 0, 0, 0, 0, zero, zero)

   end subroutine ddaskr

end module daskr_driver
