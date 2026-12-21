/* Backend of the benchmark: the original FORTRAN 77 DASKR (original/solver/ddaskr.f),
 * called through its gfortran symbol `ddaskr_` (all arguments by reference).
 *
 * Mapping of bench_options to INFO (1-based, as in the prologue of ddaskr.f)
 *   INFO(1)  0 first call (1 for the continuation after IDID = -1)
 *   INFO(2)  1  vector tolerances: rtol_i = rtol, atol_i = atol * atol_scale[i]
 *   INFO(3) 0 interval-output mode: the integration goes to each output point, steps past
 *               it and interpolates (IDID = 3)
 *   INFO(4)  o->tstop: RWORK(1) = tend (re-set before every call)
 *   INFO(5)  analytic_jac (direct methods only)
 *   INFO(6)  1 for BENCH_BAND, IWORK(1) = ml, IWORK(2) = mu (bench_bandwidth)
 *   INFO(7)  0  no maximum step size
 *   INFO(8)  h0 > 0: RWORK(3) = h0
 *   INFO(9)  matched: 1 with IWORK(3) = 5 (the default; set explicitly)
 *   INFO(10) constraints on and a component flagged by problem->nonnegative: ICNSTR(i) =
 *            +1 (IC calculation and check of y0), and NONNEG during the integration if
 *            all components are flagged: 3; only some: 1. As the daskr backend
 *            (`constraints` array, `nonnegative` if all). Else 0.
 *   INFO(11) ic: 1 BENCH_IC_ALGEBRAIC, 2 BENCH_IC_Y
 *   INFO(12) 1 for BENCH_KRYLOV
 *   INFO(13) matched: 1 with IWORK(24..26) = min(5, neq), same, 5, RWORK(10) = 0.05 (the
 *            defaults, set explicitly); else 0
 *   INFO(14) 1 with ic != NONE: DDASKR returns IDID = 4 after the calculation; y0_ic and
 *            yp0_ic are recorded, then the integration starts with INFO(11) = 0 and
 *            INFO(1) = 0 (a new first call, as the prologue prescribes)
 *   INFO(15) Krylov with precond, psetup and psolve: 1 (JAC is the preconditioner setup)
 *   INFO(16) problem->exclude_algebraic (needs the ID array)
 *   INFO(17) 0  defaults of the initial-condition heuristics
 *   INFO(18) 0  no printing
 *   INFO(19), INFO(20): not used by DDASKR.
 * ICNSTR is IWORK(41..40+neq) (if INFO(10) is 1 or 3); the ID array is IWORK(LID+i),
 * LID = 40 (+ neq if INFO(10) is 1 or 3): +1 differential, -1 algebraic.
 * Sizes (LRW, LIW) follow the formulas of the prologue (+16 slack).
 *
 * Counters (IWORK): NST 11, NRE 12, NJE 13, NETF 14, NCFN 15, NCFL 16, NNI 19, NLI 20,
 * NPS 21, NRTE 36 (all read always: 0 where not applicable). KOLD = IWORK(8), HOLD =
 * RWORK(7). nsetups: -1. nre_ls: nje * neq (dense FD), nje * min(ml+mu+1, neq) (band FD),
 * 0 (analytic Jacobian), -1 (Krylov: the Jv differences are not separated from the other
 * residual calls). NRE counts all residual calls of the solver, the FD ones included. The
 * counters of an initial-condition calculation are reset by DDASKR at the start of the
 * integration and are NOT included (as in the daskr backend, whose statistics start at
 * daskr_start()).
 *
 * max_steps: DDASKR returns IDID = -1 after 500 steps in one call. The backend then
 * continues with INFO(1) = 1. After every call of DDASKR the total number of steps (NST)
 * is compared with max_steps (0: 1e8): failure (solver_code -1) if it is exceeded. The
 * granularity of the limit is one call of DDASKR (up to 500 steps, or one output
 * interval).
 *
 * IDID: 2 tstop reached, 3 tout reached by interpolation, 4 initial conditions computed,
 * 5 root found (continue): success codes; 1 (not returned with INFO(3) = 0) continues.
 * Negative codes: failure, status = 1, solver_code = IDID.
 *
 * ic_perturb: bench_perturb_ic (shared by all backends).
 * Without a calculation, y0_ic/yp0_ic are the initial values.
 *
 * Krylov without preconditioner: DDASKR always calls PSOL; an identity PSOL is supplied
 * (its calls are counted in NPS).
 *
 * Fixed in the F77 source, equal to the matched values: Newton iterations per step 4.
 *
 * Messages: on errors DDASKR prints through XERRWD with Fortran I/O (unit 6); the
 * original is not edited, so that output is not suppressed here.
 *
 * Thread safety: NOT thread-safe. Mutable SAVEd variables in ddaskr.f: `SAVE LID, LENID,
 * NONNEG, NCPHI` in DDASKR itself (set on the first call, read on continuation calls),
 * `SAVE ALPHA, X2, IMAX, LAST` in DROOTS (modified at each call), and in daux.f
 * `SAVE LUNIT, LUNDEF, MESFLG` (error message state of XERRWD). The other SAVE/DATA are
 * read-only constants (RHCUT, RATEMX, MULDEL, MAXIT, XRATE, ALPHA, FAC, ZERO, IRST ...).
 * XERRWD does Fortran I/O. The callbacks use only RPAR/IPAR, no global variable.
 */
#include "bench_solver.h"
#include "bench_util.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

typedef void (*f77_fn)(void);

extern void ddaskr_(f77_fn res, int *neq, double *t, double *y, double *yprime,
                    double *tout, int *info, double *rtol, double *atol, int *idid,
                    double *rwork, int *lrw, int *iwork, int *liw, double *rpar,
                    int *ipar, f77_fn jac, f77_fn psol, f77_fn rt, int *nrt, int *jroot);

/* Context passed through IPAR (as the raw bytes of a pointer) */
typedef struct {
   const bench_problem *p;
   void *ctx;
   int neq;
   int band;     /* 1: LINPACK band storage in JAC (else dense) */
   int ml, mu;   /* bench_bandwidth() of the problem; ml < 0: no band declared */
   double *jbuf; /* canonical band storage, neq * (ml + mu + 1) */
} bd_ctx;

#define BD_IPAR_LEN ((int)((sizeof(bd_ctx *) + sizeof(int) - 1) / sizeof(int)))

static bd_ctx *bd_get(int *ipar)
{
   bd_ctx *c;
   memcpy(&c, ipar, sizeof c);
   return c;
}

static void bd_res(const double *t, const double *y, const double *yp, const double *cj,
                   double *delta, int *ires, const double *rpar, int *ipar)
{
   bd_ctx *c = bd_get(ipar);
   int ret = c->p->res(c->ctx, *t, y, yp, delta);
   (void)cj; (void)rpar;
   if (ret != 0) *ires = ret > 0 ? -1 : -2;
}

/* Direct methods: PD(neq, neq) dense, or LINPACK band with 2 ml + mu + 1 rows */
static void bd_jac_direct(const double *t, const double *y, const double *yp, double *pd,
                          const double *cj, const double *rpar, int *ipar)
{
   bd_ctx *c = bd_get(ipar);
   (void)rpar;
   if (c->ml < 0)
   {
      (void)c->p->jac(c->ctx, *t, y, yp, *cj, pd); /* dense, ld = neq */
   }
   else
   {
      int neq = c->neq;
      memset(c->jbuf, 0, sizeof(double) * (size_t)(c->ml + c->mu + 1) * (size_t)neq);
      (void)c->p->jac(c->ctx, *t, y, yp, *cj, c->jbuf);
      if (c->band)
         bench_band_to_linpack(neq, c->ml, c->mu, c->jbuf, pd);
      else
         bench_band_to_dense(neq, c->ml, c->mu, c->jbuf, pd);
   }
}

/* Krylov: preconditioner setup */
static void bd_jac_krylov(f77_fn res, int *ires, const int *neq, const double *t,
                          const double *y, const double *yp, const double *rewt,
                          const double *savr, double *wk, const double *h,
                          const double *cj, double *wp, int *iwp, int *ier,
                          const double *rpar, int *ipar)
{
   bd_ctx *c = bd_get(ipar);
   int ret;
   (void)res; (void)ires; (void)neq; (void)rewt; (void)wk; (void)h; (void)wp; (void)iwp;
   (void)rpar;
   ret = c->p->psetup(c->ctx, *t, y, yp, savr, *cj);
   *ier = ret == 0 ? 0 : (ret > 0 ? 1 : -1);
}

static void bd_psol(const int *neq, const double *t, const double *y, const double *yp,
                    const double *savr, double *wk, const double *cj, const double *wght,
                    double *wp, int *iwp, double *b, const double *eplin, int *ier,
                    const double *rpar, int *ipar)
{
   bd_ctx *c = bd_get(ipar);
   int ret;
   (void)neq; (void)wk; (void)wght; (void)wp; (void)iwp; (void)eplin; (void)rpar;
   ret = c->p->psolve(c->ctx, *t, y, yp, savr, *cj, b);
   *ier = ret == 0 ? 0 : (ret > 0 ? 1 : -1);
}

static void bd_psol_identity(const int *neq, const double *t, const double *y,
                             const double *yp, const double *savr, double *wk,
                             const double *cj, const double *wght, double *wp, int *iwp,
                             double *b, const double *eplin, int *ier, const double *rpar,
                             int *ipar)
{
   (void)neq; (void)t; (void)y; (void)yp; (void)savr; (void)wk; (void)cj; (void)wght;
   (void)wp; (void)iwp; (void)b; (void)eplin; (void)rpar; (void)ipar;
   *ier = 0;
}

static void bd_rt(const int *neq, const double *t, const double *y, const double *yp,
                  const int *nrt, double *rval, const double *rpar, int *ipar)
{
   bd_ctx *c = bd_get(ipar);
   (void)neq; (void)nrt; (void)rpar;
   c->p->roots(c->ctx, *t, y, yp, rval);
}

static void bd_rt_dummy(const int *neq, const double *t, const double *y,
                        const double *yp, const int *nrt, double *rval,
                        const double *rpar, int *ipar)
{
   (void)neq; (void)t; (void)y; (void)yp; (void)nrt; (void)rval; (void)rpar; (void)ipar;
}

static void bd_jac_dummy(void) {}

static const char *bd_idid_text(int idid)
{
   switch (idid)
   {
   case -1: return "about 500 steps taken (step limit)";
   case -2: return "error tolerances too stringent";
   case -3: return "zero ATOL component and zero solution component";
   case -5: return "repeated failures in the evaluation or processing of the "
                   "preconditioner";
   case -6: return "repeated error test failures";
   case -7: return "the nonlinear solver could not converge";
   case -8: return "the matrix of partial derivatives appears to be singular";
   case -9: return "nonlinear convergence failures and repeated error test failures";
   case -10: return "nonlinear convergence failure because IRES = -1";
   case -11: return "IRES = -2 from RES (unrecoverable error)";
   case -12: return "failed to compute the initial Y, YPRIME";
   case -13: return "unrecoverable error in PSOL";
   case -14: return "the Krylov linear solver could not achieve convergence";
   case -33: return "unrecoverable trouble or illegal input";
   default: return "unknown IDID";
   }
}

static void bd_fail(bench_result *r, int idid, const char *where)
{
   r->status = 1;
   r->solver_code = idid;
   snprintf(r->message, sizeof r->message, "DDASKR IDID = %d (%s)%s%s", idid,
            bd_idid_text(idid), where[0] ? " " : "", where);
}

static int imax(int a, int b) { return a > b ? a : b; }
static int imin(int a, int b) { return a < b ? a : b; }

#define IW(i) iwork[(i)-1]
#define RW(i) rwork[(i)-1]

static int bd_run(const bench_problem *p, void *ctx, int neq, const bench_options *o,
                  bench_result *r)
{
   const int dense = o->linsol == BENCH_DENSE, band = o->linsol == BENCH_BAND,
             krylov = o->linsol == BENCH_KRYLOV;
   int nrt = (o->roots && p->roots) ? p->nroots : 0;
   const int use_ic = o->ic != BENCH_IC_NONE;
   const int use_id = o->ic == BENCH_IC_ALGEBRAIC || p->exclude_algebraic;
   int info[20] = {0};
   int ml = 0, mu = 0;
   int maxord = 5, maxl = imin(5, neq), kmp = maxl;
   int lenic = 0, lenid = 0, lid = 40, lrw = 0, liw = 0, ncphi, lenpd;
   int *alg = NULL, *nonneg = NULL, *jroot = NULL, *iwork = NULL;
   double *rwork = NULL, *y = NULL, *yp = NULL, *rtol = NULL, *atol = NULL, *scale = NULL;
   double rpar[1] = {0.0};
   int ipar[BD_IPAR_LEN + 1];
   bd_ctx c;
   bd_ctx *cp = &c;
   int idid = 0, ok = 1, anynn = 0, allnn = 1, nout = 1;
   long max_steps = o->max_steps > 0 ? o->max_steps : 100000000L;
   double t = p->t0, tout = p->tend;
   f77_fn jacf = (f77_fn)bd_jac_dummy, psolf = (f77_fn)bd_psol_identity,
          rtf = (f77_fn)bd_rt_dummy;

   r->status = 0;
   r->solver_code = 0;
   r->message[0] = '\0';
   r->nst = r->nre = r->nre_ls = r->nje = r->nsetups = r->netf = r->ncfn = r->nni =
      r->nli = r->ncfl = r->nps = r->nrte = -1;
   r->last_order = 0;
   r->last_h = 0.0;
   r->nroots_found = 0;
   r->t_reached = p->t0;

   bench_bandwidth(p, ctx, &ml, &mu);
   if (band && (ml < 0 || mu < 0))
   {
      snprintf(r->message, sizeof r->message, "band solver without bandwidths");
      r->status = 1;
      return r->status;
   }
   c.p = p;
   c.ctx = ctx;
   c.neq = neq;
   c.band = band;
   c.ml = ml;
   c.mu = mu;
   c.jbuf = NULL;
   memset(ipar, 0, sizeof ipar);
   memcpy(ipar, &cp, sizeof cp);

   y = (double *)calloc((size_t)neq, sizeof(double));
   yp = (double *)calloc((size_t)neq, sizeof(double));
   rtol = (double *)calloc((size_t)neq, sizeof(double));
   atol = (double *)calloc((size_t)neq, sizeof(double));
   scale = (double *)calloc((size_t)neq, sizeof(double));
   alg = (int *)calloc((size_t)neq, sizeof(int));
   nonneg = (int *)calloc((size_t)neq, sizeof(int));
   jroot = (int *)calloc((size_t)(nrt > 0 ? nrt : 1), sizeof(int));
   if (!y || !yp || !rtol || !atol || !scale || !alg || !nonneg || !jroot)
   {
      snprintf(r->message, sizeof r->message, "out of memory");
      r->status = 1;
      ok = 0;
   }

   if (ok)
   {
      p->initial(ctx, y, yp);
      for (int i = 0; i < neq; i++) scale[i] = 1.0;
      if (p->atol_scale) p->atol_scale(ctx, scale);
      for (int i = 0; i < neq; i++)
      {
         rtol[i] = o->rtol;
         atol[i] = o->atol * scale[i];
      }
      if (p->algebraic) p->algebraic(ctx, alg);
      if (o->constraints && p->nonnegative)
      {
         p->nonnegative(ctx, nonneg);
         for (int i = 0; i < neq; i++) anynn |= nonneg[i] != 0;
         for (int i = 0; i < neq; i++) allnn = allnn && nonneg[i] == 1;
      }
      if (use_id && !p->algebraic)
      {
         snprintf(r->message, sizeof r->message,
                  "ID array needed: problem->algebraic NULL");
         r->status = 1;
         ok = 0;
      }
   }

   if (ok)
   {
      /* INFO, 0-based: info[i-1] is INFO(i) */
      info[1] = 1;
      info[3] = o->tstop ? 1 : 0;
      info[4] = (!krylov && o->analytic_jac && p->jac) ? 1 : 0;
      info[5] = band ? 1 : 0;
      info[7] = o->h0 > 0.0 ? 1 : 0;
      info[8] = o->matched ? 1 : 0;
      /* as the daskr backend: ICNSTR (IC calculation, check of y0) and, if every
         component is constrained, NONNEG during the integration (INFO(10) = 3) */
      info[9] = anynn ? (allnn ? 3 : 1) : 0;
      info[10] = use_ic ? (int)o->ic : 0;
      info[11] = krylov ? 1 : 0;
      info[12] = (krylov && o->matched) ? 1 : 0;
      info[13] = use_ic ? 1 : 0;
      info[14] = (krylov && o->precond && p->psetup && p->psolve) ? 1 : 0;
      info[15] = p->exclude_algebraic ? 1 : 0;

      lenic = (info[9] == 1 || info[9] == 3) ? neq : 0;
      lenid = (info[10] == 1 || info[15] == 1) ? neq : 0;
      lid = 40 + lenic;
      if (krylov)
      {
         lenpd = (maxl + 3 + imin(1, maxl - kmp)) * neq + (maxl + 3) * maxl + 1;
         lrw = 60 + 3 * nrt + (maxord + 5) * neq + lenpd;
         liw = 40 + lenic + lenid;
      }
      else
      {
         ncphi = imax(maxord + 1, 4);
         if (dense)
            lenpd = neq * neq;
         else
         {
            lenpd = (2 * ml + mu + 1) * neq;
            if (!info[4]) lenpd += 2 * (neq / (ml + mu + 1) + 1);
         }
         lrw = 60 + 3 * nrt + (ncphi + 3) * neq + lenpd;
         liw = 40 + lenic + lenid + neq;
      }
      if (info[15]) lrw += neq;
      lrw += 16;
      liw += 16;
      iwork = (int *)calloc((size_t)liw, sizeof(int));
      rwork = (double *)calloc((size_t)lrw, sizeof(double));
      if (ml >= 0 && info[4])
         c.jbuf = (double *)calloc((size_t)(ml + mu + 1) * (size_t)neq, sizeof(double));
      if (!iwork || !rwork || (ml >= 0 && info[4] && !c.jbuf))
      {
         snprintf(r->message, sizeof r->message, "out of memory");
         r->status = 1;
         ok = 0;
      }
   }

   if (ok)
   {
      if (krylov)
      {
         if (info[14]) jacf = (f77_fn)bd_jac_krylov;
         psolf = (info[14] || (o->precond && p->psolve)) ? (f77_fn)bd_psol
                                                          : (f77_fn)bd_psol_identity;
      }
      else if (info[4])
         jacf = (f77_fn)bd_jac_direct;
      if (nrt > 0) rtf = (f77_fn)bd_rt;
      nout = p->nout > 0 ? p->nout : 1;
      tout = p->nout > 0 ? p->output(ctx, 0) : p->tend;

      /* Inputs in IWORK/RWORK (set again before every first call) */
#define SET_INPUTS()                                                                     \
   do                                                                                    \
   {                                                                                     \
      if (band) { IW(1) = ml; IW(2) = mu; }                                              \
      if (info[8]) IW(3) = maxord;                                                       \
      if (info[12]) { IW(24) = maxl; IW(25) = kmp; IW(26) = 5; RW(10) = 0.05; }          \
      if (lenic > 0)                                                                     \
         for (int i_ = 0; i_ < neq; i_++) IW(41 + i_) = nonneg[i_] ? 1 : 0;              \
      if (lenid > 0)                                                                     \
         for (int i_ = 0; i_ < neq; i_++) IW(lid + 1 + i_) = alg[i_] ? -1 : 1;           \
      if (info[3]) RW(1) = p->tend;                                                      \
      if (info[7]) RW(3) = o->h0;                                                        \
   } while (0)

      if (use_ic)
      {
         bench_perturb_ic(neq, o->ic, alg, o->ic_perturb, y, yp);
         SET_INPUTS();
         ddaskr_((f77_fn)bd_res, &neq, &t, y, yp, &tout, info, rtol, atol, &idid, rwork,
                 &lrw, iwork, &liw, rpar, ipar, jacf, psolf, rtf, &nrt, jroot);
         if (idid != 4)
         {
            bd_fail(r, idid, "in the initial-condition calculation");
            ok = 0;
         }
         else
         {
            memcpy(r->y0_ic, y, sizeof(double) * (size_t)neq);
            memcpy(r->yp0_ic, yp, sizeof(double) * (size_t)neq);
            info[10] = 0;
            info[13] = 0;
            t = p->t0;
         }
      }
      else
      {
         memcpy(r->y0_ic, y, sizeof(double) * (size_t)neq);
         memcpy(r->yp0_ic, yp, sizeof(double) * (size_t)neq);
      }
   }

   if (ok)
   {
      info[0] = 0;
      SET_INPUTS();
      for (int k = 0; k < nout && ok; k++)
      {
         tout = p->nout > 0 ? p->output(ctx, k) : p->tend;
         for (;;)
         {
            if (info[3]) RW(1) = p->tend;
            ddaskr_((f77_fn)bd_res, &neq, &t, y, yp, &tout, info, rtol, atol, &idid,
                    rwork, &lrw, iwork, &liw, rpar, ipar, jacf, psolf, rtf, &nrt, jroot);
            if (idid < 0 && idid != -1)
            {
               bd_fail(r, idid, "");
               ok = 0;
               break;
            }
            if (IW(11) > max_steps)
            {
               bd_fail(r, -1, "max_steps exceeded");
               ok = 0;
               break;
            }
            if (idid == 2 || idid == 3)
               break;
            if (idid == 5)
            {
               for (int i = 0; i < nrt; i++)
               {
                  if (jroot[i] == 0)
                     continue;
                  if (r->nroots_found < BENCH_MAX_ROOTS)
                  {
                     r->root_t[r->nroots_found] = t;
                     r->root_index[r->nroots_found] = i;
                     r->root_dir[r->nroots_found] = jroot[i] > 0 ? 1 : -1;
                  }
                  r->nroots_found++;
               }
               continue;
            }
            if (idid == 1)
               continue;
            if (idid == -1)
            {
               info[0] = 1;
               continue;
            }
            bd_fail(r, idid, "");
            ok = 0;
            break;
         }
         if (ok && o->record_outputs && r->y_out)
            memcpy(r->y_out + (size_t)k * (size_t)neq, y, sizeof(double) * (size_t)neq);
      }
   }

   if (iwork && rwork && idid != 0)
   {
      r->t_reached = t;
      r->nst = IW(11);
      r->nre = IW(12);
      r->nje = IW(13);
      r->netf = IW(14);
      r->ncfn = IW(15);
      r->ncfl = IW(16);
      r->nni = IW(19);
      r->nli = IW(20);
      r->nps = IW(21);
      r->nrte = IW(36);
      r->nsetups = -1;
      r->last_order = IW(8);
      r->last_h = RW(7);
      if (krylov)
         r->nre_ls = -1;
      else if (info[4])
         r->nre_ls = 0;
      else if (dense)
         r->nre_ls = r->nje * neq;
      else
         r->nre_ls = r->nje * imin(ml + mu + 1, neq);
   }
   if (y && r->y_end) memcpy(r->y_end, y, sizeof(double) * (size_t)neq);

   free(c.jbuf);
   free(rwork);
   free(iwork);
   free(jroot);
   free(nonneg);
   free(alg);
   free(scale);
   free(atol);
   free(rtol);
   free(yp);
   free(y);
   return r->status;
}

const bench_backend bench_backend_ddaskr = {"ddaskr", bd_run, 0};
