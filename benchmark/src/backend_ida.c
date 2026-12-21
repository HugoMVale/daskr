/* Backend of the benchmark: SUNDIALS IDA 7.x.
 *
 * Mapping of the options (bench_solver.h) and fairness notes:
 *  - One SUNContext, N_Vector (serial), matrix and linear solver per run; everything is
 *    created and freed inside run(), as in the daskr backend (creation is timed for
 *    both).
 *  - Tolerances: IDASStolerances if the problem has no atol_scale, else IDASVtolerances
 *    with atol*atol_scale[i].
 *  - Direct: SUNDenseMatrix + SUNLinSol_Dense, SUNBandMatrix(N, mu, ml) + SUNLinSol_Band
 *    (SUNBandMatrix allocates the extra storage for pivoting itself). Without
 *    analytic_jac IDA's own difference-quotient Jacobian is used (dense or band). The
 *    analytic band Jacobian is copied from the canonical compact band into the SUNMatrix
 *    (O(nnz)); a dense solve of a band problem expands the band to dense. Half-bandwidths
 *    are read with bench_bandwidth().
 *  - Krylov: SUNLinSol_SPGMR (left preconditioning if precond, else none); IDA's own
 *    difference-quotient J*v.
 *  - Exclude algebraic: IDASetId + IDASetSuppressAlg(true).
 *  - Constraints: IDASetConstraints with 1.0 (y_i >= 0).
 *  - IC: IDACalcIC(IDA_YA_YDP_INIT, needs IDASetId) or IDA_Y_INIT, with tout1 = first
 *    output point; the result is read with IDAGetConsistentIC.
 *  - Roots: IDARootInit; each root is recorded, then IDASolve continues to the same tout.
 *  - tstop: IDASetStopTime(tend); outputs are with IDA_NORMAL.
 *  - Counters: nre = IDAGetNumResEvals + IDAGetNumLinResEvals (the latter are the
 *    residual
 *    calls of the difference-quotient Jacobian / Jv), nre_ls = IDAGetNumLinResEvals,
 *    nje = Jacobian evaluations (direct) or preconditioner setups (Krylov).
 *  - Matched mode: IDASetMaxOrd(5), IDASetMaxNonlinIters(4), SPGMR maxl = 5 and 5
 *    restarts, IDASetEpsLin(0.05), IDASetMaxStep(0) (these are partly IDA's defaults); IC
 *    controls: max iterations and Jacobians as daskr's defaults (direct: 5 / 6, Krylov:
 *    15 / 2), max steps 5. Not alignable: IDA's Newton convergence coefficient (fixed
 *    0.33 of the stopping test) and DASKR's, the step-size/order selection details, the
 *    initial step heuristic, the IC convergence factor (IDA 0.01*0.33), and DASKR's
 *    Krylov restarts default (5; IDA's default is 0, used in defaults mode).
 */
#include "bench_solver.h"
#include "bench_util.h"

#include <ida/ida.h>
#include <ida/ida_ls.h>
#include <nvector/nvector_serial.h>
#include <sundials/sundials_context.h>
#include <sunlinsol/sunlinsol_band.h>
#include <sunlinsol/sunlinsol_dense.h>
#include <sunlinsol/sunlinsol_spgmr.h>
#include <sunmatrix/sunmatrix_band.h>
#include <sunmatrix/sunmatrix_dense.h>

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

typedef struct {
   const bench_problem *p;
   void *ctx;
   int neq;
   int linsol;
   int ml, mu;
   double *scratch;   /* canonical band */
} ida_data;

static int ida_res(sunrealtype t, N_Vector y, N_Vector yp, N_Vector rr, void *ud)
{
   ida_data *d = (ida_data *)ud;
   return d->p->res(d->ctx, t, N_VGetArrayPointer(y), N_VGetArrayPointer(yp),
                    N_VGetArrayPointer(rr));
}

static int ida_jac(sunrealtype t, sunrealtype cj, N_Vector y, N_Vector yp, N_Vector rr,
                   SUNMatrix J, void *ud, N_Vector t1, N_Vector t2, N_Vector t3)
{
   ida_data *d = (ida_data *)ud;
   const bench_problem *p = d->p;
   const double *yv = N_VGetArrayPointer(y), *ypv = N_VGetArrayPointer(yp);
   int ierr;
   (void)rr; (void)t1; (void)t2; (void)t3;
   /* IDA zeroes J before the call. */
   if (d->ml < 0) return p->jac(d->ctx, t, yv, ypv, cj, SUNDenseMatrix_Data(J));
   memset(d->scratch, 0, sizeof(double) * (size_t)(d->ml + d->mu + 1) * d->neq);
   ierr = p->jac(d->ctx, t, yv, ypv, cj, d->scratch);
   if (ierr != 0) return ierr;
   if (d->linsol == BENCH_DENSE) {
      bench_band_to_dense(d->neq, d->ml, d->mu, d->scratch, SUNDenseMatrix_Data(J));
   } else {
      const int ld = d->ml + d->mu + 1;
      for (int j = 0; j < d->neq; j++) {
         const int i0 = j - d->mu > 0 ? j - d->mu : 0;
         const int i1 = j + d->ml < d->neq - 1 ? j + d->ml : d->neq - 1;
         for (int i = i0; i <= i1; i++)
            SM_ELEMENT_B(J, i, j) = d->scratch[(i - j + d->mu) + (long)j * ld];
      }
   }
   return 0;
}

static int ida_psetup(sunrealtype t, N_Vector y, N_Vector yp, N_Vector rr, sunrealtype cj,
                      void *ud)
{
   ida_data *d = (ida_data *)ud;
   return d->p->psetup(d->ctx, t, N_VGetArrayPointer(y), N_VGetArrayPointer(yp),
                       N_VGetArrayPointer(rr), cj);
}

static int ida_psolve(sunrealtype t, N_Vector y, N_Vector yp, N_Vector rr, N_Vector rvec,
                      N_Vector zvec, sunrealtype cj, sunrealtype delta, void *ud)
{
   ida_data *d = (ida_data *)ud;
   double *z = N_VGetArrayPointer(zvec);
   (void)delta;
   memcpy(z, N_VGetArrayPointer(rvec), sizeof(double) * (size_t)d->neq);
   return d->p->psolve(d->ctx, t, N_VGetArrayPointer(y), N_VGetArrayPointer(yp),
                       N_VGetArrayPointer(rr), cj, z);
}

static int ida_roots(sunrealtype t, N_Vector y, N_Vector yp, sunrealtype *g, void *ud)
{
   ida_data *d = (ida_data *)ud;
   d->p->roots(d->ctx, t, N_VGetArrayPointer(y), N_VGetArrayPointer(yp), g);
   return 0;
}



static int ida_error(bench_result *r, int flag, const char *what, const char *detail)
{
   r->status = 1;
   r->solver_code = flag;
   snprintf(r->message, sizeof r->message, "%s: %s (%d)%s%s", what,
            flag < 0 || flag > 0 ? IDAGetReturnFlagName(flag) : "", flag,
            detail ? ": " : "", detail ? detail : "");
   return r->status;
}

static int ida_run(const bench_problem *p, void *ctx, int neq, const bench_options *o,
                   bench_result *r)
{
   SUNContext sunctx = NULL;
   void *mem = NULL;
   N_Vector y = NULL, yp = NULL, idv = NULL, cons = NULL, atolv = NULL;
   SUNMatrix A = NULL;
   SUNLinearSolver LS = NULL;
   ida_data d;
   double *yv, *ypv, *tmp = NULL;
   int *alg = NULL, *jroot = NULL;
   const int nroots = (o->roots && p->roots) ? p->nroots : 0;
   const int nout = p->nout > 0 ? p->nout : 1;
   int flag = 0, rc = 0, k, i;
   sunrealtype t = p->t0;

   r->status = 0; r->solver_code = 0; r->message[0] = '\0';
   r->nroots_found = 0; r->t_reached = p->t0;
   d.p = p; d.ctx = ctx; d.neq = neq; d.linsol = o->linsol; d.scratch = NULL;
   bench_bandwidth(p, ctx, &d.ml, &d.mu);

   if (SUNContext_Create(SUN_COMM_NULL, &sunctx) != SUN_SUCCESS)
      return ida_error(r, -1, "SUNContext_Create", NULL);
   if (!o->verbose) SUNContext_ClearErrHandlers(sunctx);

   y = N_VNew_Serial(neq, sunctx); yp = N_VNew_Serial(neq, sunctx);
   alg = calloc((size_t)neq, sizeof(int));
   tmp = malloc(sizeof(double) * (size_t)neq);
   jroot = calloc((size_t)(nroots > 0 ? nroots : 1), sizeof(int));
   if (!y || !yp || !alg || !tmp || !jroot) {
      rc = ida_error(r, -1, "allocation", "out of memory"); goto done;
   }
   yv = N_VGetArrayPointer(y); ypv = N_VGetArrayPointer(yp);
   if (p->algebraic) p->algebraic(ctx, alg);
   if (o->ic == BENCH_IC_ALGEBRAIC && !p->algebraic) {
      rc = ida_error(r, -1, "setup", "IC algebraic needs problem->algebraic"); goto done;
   }
   p->initial(ctx, yv, ypv);
   bench_perturb_ic(neq, o->ic, alg, o->ic_perturb, yv, ypv);

   mem = IDACreate(sunctx);
   if (!mem) { rc = ida_error(r, -1, "IDACreate", "failed"); goto done; }
   flag = IDAInit(mem, ida_res, p->t0, y, yp);
   if (flag < 0) { rc = ida_error(r, flag, "IDAInit", NULL); goto done; }
   IDASetUserData(mem, &d);

   /* Tolerances */
   if (p->atol_scale) {
      atolv = N_VNew_Serial(neq, sunctx);
      if (!atolv) { rc = ida_error(r, -1, "allocation", "out of memory"); goto done; }
      p->atol_scale(ctx, N_VGetArrayPointer(atolv));
      for (i = 0; i < neq; i++) NV_Ith_S(atolv, i) *= o->atol;
      flag = IDASVtolerances(mem, o->rtol, atolv);
   } else {
      flag = IDASStolerances(mem, o->rtol, o->atol);
   }
   if (flag < 0) { rc = ida_error(r, flag, "IDA tolerances", NULL); goto done; }

   IDASetMaxNumSteps(mem, o->max_steps > 0 ? o->max_steps : 100000000);
   if (o->h0 > 0.0) IDASetInitStep(mem, o->h0);
   if (o->tstop) IDASetStopTime(mem, p->tend);

   /* Id: needed by IDA_YA_YDP_INIT and by the exclusion of algebraic components */
   if (p->exclude_algebraic || o->ic == BENCH_IC_ALGEBRAIC) {
      idv = N_VNew_Serial(neq, sunctx);
      if (!idv) { rc = ida_error(r, -1, "allocation", "out of memory"); goto done; }
      for (i = 0; i < neq; i++) NV_Ith_S(idv, i) = alg[i] ? 0.0 : 1.0;
      IDASetId(mem, idv);
      if (p->exclude_algebraic) IDASetSuppressAlg(mem, SUNTRUE);
   }
   if (o->constraints && p->nonnegative) {
      int *nn = calloc((size_t)neq, sizeof(int));
      cons = N_VNew_Serial(neq, sunctx);
      if (!nn || !cons) {
         free(nn);
         rc = ida_error(r, -1, "allocation", "oom");
         goto done;
      }
      p->nonnegative(ctx, nn);
      for (i = 0; i < neq; i++) NV_Ith_S(cons, i) = nn[i] ? 1.0 : 0.0;
      free(nn);
      flag = IDASetConstraints(mem, cons);
      if (flag < 0) { rc = ida_error(r, flag, "IDASetConstraints", NULL); goto done; }
   }

   /* Linear solver */
   switch (o->linsol) {
   case BENCH_DENSE:
      A = SUNDenseMatrix(neq, neq, sunctx);
      LS = A ? SUNLinSol_Dense(y, A, sunctx) : NULL;
      break;
   case BENCH_BAND:
      if (d.ml < 0) { rc = ida_error(r, -1, "setup", "band solver needs a band problem");
                      goto done; }
      A = SUNBandMatrix(neq, d.mu, d.ml, sunctx);
      LS = A ? SUNLinSol_Band(y, A, sunctx) : NULL;
      break;
   default:
      LS = SUNLinSol_SPGMR(y, (o->precond && p->psolve) ? SUN_PREC_LEFT : SUN_PREC_NONE,
                           o->matched ? 5 : 0, sunctx);
      if (LS && o->matched) SUNLinSol_SPGMRSetMaxRestarts(LS, 5);
      break;
   }
   if (!LS) { rc = ida_error(r, -1, "linear solver", "creation failed"); goto done; }
   flag = IDASetLinearSolver(mem, LS, A);
   if (flag < 0) { rc = ida_error(r, flag, "IDASetLinearSolver", NULL); goto done; }
   if (o->linsol != BENCH_KRYLOV && o->analytic_jac) {
      if (!p->jac) { rc = ida_error(r, -1, "setup", "no analytic Jacobian"); goto done; }
      if (d.ml >= 0) {
         d.scratch = malloc(sizeof(double) * (size_t)(d.ml + d.mu + 1) * neq);
         if (!d.scratch) { rc = ida_error(r, -1, "allocation", "oom"); goto done; }
      }
      IDASetJacFn(mem, ida_jac);
   }
   if (o->linsol == BENCH_KRYLOV && o->precond && p->psolve)
      IDASetPreconditioner(mem, p->psetup ? ida_psetup : NULL, ida_psolve);
   if (o->matched) {
      IDASetMaxOrd(mem, 5);
      IDASetMaxNonlinIters(mem, 4);
      IDASetMaxStep(mem, 0.0);
      if (o->linsol == BENCH_KRYLOV) IDASetEpsLin(mem, 0.05);
      IDASetMaxNumStepsIC(mem, 5);
      IDASetMaxNumItersIC(mem, o->linsol == BENCH_KRYLOV ? 15 : 5);
      IDASetMaxNumJacsIC(mem, o->linsol == BENCH_KRYLOV ? 2 : 6);
   }
   if (nroots > 0) {
      flag = IDARootInit(mem, nroots, ida_roots);
      if (flag < 0) { rc = ida_error(r, flag, "IDARootInit", NULL); goto done; }
   }

   if (o->ic != BENCH_IC_NONE) {
      const double tout1 = p->nout > 0 ? p->output(ctx, 0) : p->tend;
      flag = IDACalcIC(mem, o->ic == BENCH_IC_ALGEBRAIC ? IDA_YA_YDP_INIT : IDA_Y_INIT,
                       tout1);
      if (flag < 0) { rc = ida_error(r, flag, "IDACalcIC", NULL); goto done; }
      flag = IDAGetConsistentIC(mem, y, yp);
      if (flag < 0) { rc = ida_error(r, flag, "IDAGetConsistentIC", NULL); goto done; }
   }
   memcpy(r->y0_ic, yv, sizeof(double) * (size_t)neq);
   memcpy(r->yp0_ic, ypv, sizeof(double) * (size_t)neq);

   for (k = 0; k < nout; k++) {
      const double tout = p->nout > 0 ? p->output(ctx, k) : p->tend;
      do {
         flag = IDASolve(mem, tout, &t, y, yp, IDA_NORMAL);
         if (flag < 0) { rc = ida_error(r, flag, "IDASolve", NULL); goto done; }
         r->t_reached = t;
         if (flag == IDA_ROOT_RETURN) {
            IDAGetRootInfo(mem, jroot);
            for (i = 0; i < nroots; i++) {
               if (jroot[i] == 0) continue;
               if (r->nroots_found < BENCH_MAX_ROOTS) {
                  r->root_t[r->nroots_found] = t;
                  r->root_index[r->nroots_found] = i;
                  r->root_dir[r->nroots_found] = jroot[i] > 0 ? 1 : -1;
               }
               r->nroots_found++;
            }
         }
      } while (flag == IDA_ROOT_RETURN);
      if (r->y_out) memcpy(r->y_out + (size_t)k * neq, yv, sizeof(double) * (size_t)neq);
   }
   memcpy(r->y_end, yv, sizeof(double) * (size_t)neq);

done:
   if (mem) {
      long nst = 0, nre = 0, nrels = 0, nje = 0, nsetups = 0, netf = 0, ncfn = 0, nni = 0;
      long nli = 0, ncfl = 0, nps = 0, nprec = 0, nrte = 0;
      int order = 0;
      sunrealtype h = 0.0;
      IDAGetNumSteps(mem, &nst); IDAGetNumResEvals(mem, &nre);
      IDAGetNumLinResEvals(mem, &nrels); IDAGetNumJacEvals(mem, &nje);
      IDAGetNumLinSolvSetups(mem, &nsetups); IDAGetNumErrTestFails(mem, &netf);
      IDAGetNumNonlinSolvConvFails(mem, &ncfn); IDAGetNumNonlinSolvIters(mem, &nni);
      IDAGetNumLinIters(mem, &nli); IDAGetNumLinConvFails(mem, &ncfl);
      IDAGetNumPrecSolves(mem, &nps); IDAGetNumPrecEvals(mem, &nprec);
      IDAGetNumGEvals(mem, &nrte);
      IDAGetLastOrder(mem, &order); IDAGetLastStep(mem, &h);
      r->nst = nst; r->nre = nre + nrels; r->nre_ls = nrels;
      r->nje = o->linsol == BENCH_KRYLOV ? nprec : nje;
      r->nsetups = nsetups; r->netf = netf; r->ncfn = ncfn; r->nni = nni; r->nli = nli;
      r->ncfl = ncfl; r->nps = nps; r->nrte = nrte; r->last_order = order; r->last_h = h;
   }
   if (mem) IDAFree(&mem);
   if (LS) SUNLinSolFree(LS);
   if (A) SUNMatDestroy(A);
   if (y) N_VDestroy(y);
   if (yp) N_VDestroy(yp);
   if (idv) N_VDestroy(idv);
   if (cons) N_VDestroy(cons);
   if (atolv) N_VDestroy(atolv);
   free(d.scratch); free(alg); free(tmp); free(jroot);
   if (sunctx) SUNContext_Free(&sunctx);
   return rc;
}

const bench_backend bench_backend_ida = {"ida", ida_run, 1};
