/* Backend of the benchmark: daskr (C API of the modern library, c/include/daskr/daskr.h).
 *
 * Mapping of the options (bench_solver.h) and fairness notes:
 *  - Tolerances: scalar rtol; atol is a vector atol*atol_scale[i] if the problem has an
 *    atol_scale, else a scalar.
 *  - max_steps: daskr's limit is per call of daskr_solve() (default 500); we set 1e8.
 *  - Jacobian: dense, band (LINPACK storage built from the canonical band by an O(nnz)
 *    copy) or Krylov (matrix-free by finite differences, always). Without `analytic_jac`
 *    the callback is NULL and daskr differences the residual.
 *  - A dense solve of a problem that declares a band (ml >= 0) expands the band to dense.
 *  - The half-bandwidths are read with bench_bandwidth().
 *  - Preconditioner: user psetup/psolve of the problem; none if precond = 0.
 *  - IC: DASKR_IC_ALGEBRAIC or DASKR_IC_Y through daskr_correct_initial(); the first
 *    output
 *    point gives the direction (and tstop, if used, the bound of the first step).
 *  - Roots: every root is recorded and the integration continues to the same tout.
 *  - Matched mode: max_order 5, Krylov dimension min(5, neq), 5 restarts, tolerance 0.05
 *    (these are daskr's own defaults, set explicitly). Not alignable through the API: the
 *    maximum number of Newton iterations (fixed at 4 in DASKR), the step-size selection
 *    and the initial-step heuristics (differ from IDA), the Newton convergence tests.
 */
#include "bench_solver.h"
#include "bench_util.h"

#include <daskr/daskr.h>

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

typedef struct {
   const bench_problem *p;
   void *ctx;
   int neq;
   int linsol;
   int ml, mu;        /* bench_bandwidth() */
   double *scratch;   /* canonical band, ld * neq, when a band is converted */
} dk_data;

static int dk_res(int neq, double t, const double *y, const double *ydot, double cj,
                  double *delta, void *data)
{
   dk_data *d = (dk_data *)data;
   (void)neq; (void)cj;
   return d->p->res(d->ctx, t, y, ydot, delta);
}

static int dk_jac(int neq, double t, const double *y, const double *ydot, double cj,
                  int ldpd, double *pd, void *data)
{
   dk_data *d = (dk_data *)data;
   const bench_problem *p = d->p;
   int ierr;
   (void)ldpd;
   if (d->ml < 0) return p->jac(d->ctx, t, y, ydot, cj, pd);   /* dense, ldpd = neq */
   memset(d->scratch, 0, sizeof(double) * (size_t)(d->ml + d->mu + 1) * neq);
   ierr = p->jac(d->ctx, t, y, ydot, cj, d->scratch);
   if (ierr != 0) return ierr;
   if (d->linsol == BENCH_BAND) bench_band_to_linpack(neq, d->ml, d->mu, d->scratch, pd);
   else bench_band_to_dense(neq, d->ml, d->mu, d->scratch, pd);
   return 0;
}

static int dk_psetup(int neq, double t, const double *y, const double *ydot,
                     const double *savr, const double *rwt, double h, double cj,
                     void *data)
{
   dk_data *d = (dk_data *)data;
   (void)neq; (void)rwt; (void)h;
   return d->p->psetup(d->ctx, t, y, ydot, savr, cj);
}

static int dk_psolve(int neq, double t, const double *y, const double *ydot,
                     const double *savr, const double *rwt, double cj, double epslin,
                     double *b, void *data)
{
   dk_data *d = (dk_data *)data;
   (void)neq; (void)rwt; (void)epslin;
   return d->p->psolve(d->ctx, t, y, ydot, savr, cj, b);
}

static void dk_roots(int neq, double t, const double *y, const double *ydot, int nroots,
                     double *rval, void *data)
{
   dk_data *d = (dk_data *)data;
   (void)neq; (void)nroots;
   d->p->roots(d->ctx, t, y, ydot, rval);
}

static int dk_fail(bench_result *r, int code, const char *what, daskr_solver *s)
{
   r->status = 1;
   r->solver_code = code;
   snprintf(r->message, sizeof r->message, "%s: %s (%d): %s", what,
            daskr_status_string(code), code, s ? daskr_message(s) : "");
   return r->status;
}

static int dk_error(bench_result *r, const char *msg)
{
   r->status = 1;
   r->solver_code = -1000;
   snprintf(r->message, sizeof r->message, "%s", msg);
   return r->status;
}

static int daskr_run(const bench_problem *p, void *ctx, int neq, const bench_options *o,
                     bench_result *r)
{
   daskr_solver *s = NULL;
   daskr_config cfg;
   daskr_linear_solver *ls = NULL;
   daskr_preconditioner *pre = NULL;
   daskr_krylov_options krylov;
   daskr_jac_fn jac = NULL;
   daskr_statistics st;
   dk_data d;
   double *rtolv = NULL, *atolv = NULL, *scale = NULL, *y = NULL, *yp = NULL;
   int *alg = NULL, *cons = NULL, *jroot = NULL;
   double rtol = o->rtol, atol = o->atol, tstop = p->tend, t = p->t0;
   const int nroots = (o->roots && p->roots) ? p->nroots : 0;
   const int nout = p->nout > 0 ? p->nout : 1;
   int code = 0, k, i, rc = 0;

   r->status = 0; r->solver_code = 0; r->message[0] = '\0';
   r->nroots_found = 0;
   r->t_reached = p->t0;
   d.p = p; d.ctx = ctx; d.neq = neq; d.linsol = o->linsol; d.scratch = NULL;
   bench_bandwidth(p, ctx, &d.ml, &d.mu);

   y = malloc(sizeof(double) * (size_t)neq * 2);
   alg = calloc((size_t)neq, sizeof(int));
   jroot = calloc((size_t)(nroots > 0 ? nroots : 1), sizeof(int));
   if (!y || !alg || !jroot) { rc = dk_error(r, "out of memory"); goto done; }
   yp = y + neq;

   if (p->algebraic) p->algebraic(ctx, alg);
   if (o->ic == BENCH_IC_ALGEBRAIC && !p->algebraic) {
      rc = dk_error(r, "IC algebraic needs problem->algebraic"); goto done;
   }

   daskr_config_defaults(&cfg);
   if (p->atol_scale) {
      scale = malloc(sizeof(double) * (size_t)neq);
      atolv = malloc(sizeof(double) * (size_t)neq);
      rtolv = malloc(sizeof(double) * (size_t)neq);
      if (!scale || !atolv || !rtolv) { rc = dk_error(r, "out of memory"); goto done; }
      p->atol_scale(ctx, scale);
      for (i = 0; i < neq; i++) { atolv[i] = o->atol * scale[i]; rtolv[i] = o->rtol; }
      cfg.ntol = neq; cfg.rtol = rtolv; cfg.atol = atolv;
   } else {
      cfg.ntol = 1; cfg.rtol = &rtol; cfg.atol = &atol;
   }

   cfg.max_steps = o->max_steps > 0 ? o->max_steps : 100000000;
   cfg.h0 = o->h0;
   cfg.exclude_algebraic = p->exclude_algebraic;
   if (p->exclude_algebraic || o->ic == BENCH_IC_ALGEBRAIC) cfg.algebraic = alg;
   cfg.initial_conditions = (int)o->ic;   /* same numbering as enum
                                             daskr_initial_conditions */
   if (o->constraints && p->nonnegative) {
      cons = calloc((size_t)neq, sizeof(int));
      if (!cons) { rc = dk_error(r, "out of memory"); goto done; }
      p->nonnegative(ctx, cons);
      cfg.constraints = cons;   /* sign constraints: IC calculation and check of y0
                                   only */
      /* Non-negativity during the integration exists only for all components at once
         (`nonnegative`, INFO(10) = 2/3 of the original); IDASetConstraints is per
         component. Set it when every component is constrained, as in the ddaskr
         backend. */
      {
         int all = 1;
         for (int i = 0; i < neq; i++) all = all && cons[i] == 1;
         cfg.nonnegative = all;
      }
   }

   if (o->linsol != BENCH_KRYLOV && o->analytic_jac) {
      if (!p->jac) { rc = dk_error(r, "no analytic Jacobian"); goto done; }
      jac = dk_jac;
      if (d.ml >= 0) {
         d.scratch = malloc(sizeof(double) * (size_t)(d.ml + d.mu + 1) * neq);
         if (!d.scratch) { rc = dk_error(r, "out of memory"); goto done; }
      }
   }
   if (o->matched) cfg.max_order = 5;
   switch (o->linsol) {
   case BENCH_DENSE:
      ls = daskr_dense_solver(jac);
      break;
   case BENCH_BAND:
      if (d.ml < 0) { rc = dk_error(r, "band solver needs a band problem"); goto done; }
      ls = daskr_banded_solver(d.ml, d.mu, jac);
      break;
   default:
      daskr_krylov_options_defaults(&krylov);
      if (o->matched) {
         krylov.max_dimension = neq < 5 ? neq : 5;
         krylov.max_restarts = 5;
         krylov.tolerance = 0.05;
      }
      if (o->precond && p->psolve) {
         pre = daskr_user_preconditioner(p->psetup ? dk_psetup : NULL, dk_psolve);
         if (!pre) { rc = dk_error(r, "out of memory"); goto done; }
      }
      ls = daskr_krylov_solver(pre, &krylov);
      break;
   }
   if (!ls) { rc = dk_error(r, "out of memory"); goto done; }

   s = daskr_create();
   if (!s) { rc = dk_error(r, "daskr_create failed"); goto done; }
   code = daskr_initialize(s, dk_res, neq, &cfg, nroots > 0 ? dk_roots : NULL, nroots, ls, &d);
   if (code < 0) { rc = dk_fail(r, code, "daskr_initialize", s); goto done; }

   p->initial(ctx, y, yp);
   bench_perturb_ic(neq, o->ic, alg, o->ic_perturb, y, yp);
   code = daskr_start(s, p->t0, y, yp);
   if (code < 0) { rc = dk_fail(r, code, "daskr_start", s); goto done; }

   if (o->ic != BENCH_IC_NONE) {
      const double tout1 = p->nout > 0 ? p->output(ctx, 0) : p->tend;
      code = daskr_correct_initial(s, tout1, o->tstop ? &tstop : NULL, y, yp);
      if (code < 0) { rc = dk_fail(r, code, "daskr_correct_initial", s); goto done; }
   }
   memcpy(r->y0_ic, y, sizeof(double) * (size_t)neq);
   memcpy(r->yp0_ic, yp, sizeof(double) * (size_t)neq);

   for (k = 0; k < nout; k++) {
      const double tout = p->nout > 0 ? p->output(ctx, k) : p->tend;
      do {
         code = daskr_solve(s, tout, o->tstop ? &tstop : NULL, &t, y, yp, jroot);
         /* t is the point reached, also after a failure (except an illegal input) */
         if (code != DASKR_ILLEGAL_INPUT) r->t_reached = t;
         if (code < 0) { rc = dk_fail(r, code, "daskr_solve", s); goto done; }
         if (code == DASKR_ROOT_FOUND) {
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
      } while (code == DASKR_ROOT_FOUND);
      if (r->y_out) memcpy(r->y_out + (size_t)k * neq, y, sizeof(double) * (size_t)neq);
   }
   memcpy(r->y_end, y, sizeof(double) * (size_t)neq);

done:
   daskr_linear_solver_destroy(ls);
   daskr_preconditioner_destroy(pre);
   if (s) {
      if (daskr_get_statistics(s, &st) >= 0) {
         r->nst = st.nst; r->nre = st.nre;
         r->nre_ls = -1;       /* FD Jacobian / Jv calls are included in nre, not split */
         r->nje = st.nje; r->nsetups = -1; r->netf = st.netf; r->ncfn = st.ncfn;
         r->nni = st.nni; r->nli = st.nli; r->ncfl = st.ncfl; r->nps = st.nps;
         r->nrte = st.nrte; r->last_order = st.order_last; r->last_h = st.h_last;
      }
      daskr_destroy(s);
   }
   free(d.scratch); free(y); free(alg); free(jroot); free(cons);
   free(scale); free(atolv); free(rtolv);
   return rc;
}

const bench_backend bench_backend_daskr = {"daskr", daskr_run, 1};
