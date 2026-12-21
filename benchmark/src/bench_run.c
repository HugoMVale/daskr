/* bench_run: runs one benchmark configuration and prints one RESULT line (CSV).
 * Usage: bench_run --problem NAME --backend daskr|ddaskr|ida [options]; see usage().
 * Only the RESULT line goes to stdout: the original on stdout is redirected to stderr
 * while the backends run, since the F77 code writes with Fortran I/O to unit 6.
 */
#include "bench_problem.h"
#include "bench_solver.h"
#include "bench_util.h"

#include <math.h>
#include <pthread.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <unistd.h>

#define HEADER                                                                         \
   "problem,n,neq,backend,linsol,jac,precond,matched,ic,roots,constraints,rtol,atol,"  \
   "status,solver_code,t_reached,time_min,time_median,nst,nre,nre_ls,nje,nsetups,netf," \
   "ncfn,nni,nli,ncfl,nps,nrte,last_order,last_h,scd,mescd,"                          \
   "max_abs_err,mescd_out,"        \
   "deterministic," \
   "thread_ok,nroots_found,roots,message"

static void usage(void)
{
   fprintf(stderr,
      "usage: bench_run --problem NAME --backend daskr|ddaskr|ida [--rtol R] [--atol A]\n"
      "  [--linsol dense|band|krylov] [--jac analytic|fd] [--precond 0|1] [--n N]\n"
      "  [--matched 0|1] [--ic none|alg|y] [--ic-perturb X] [--roots 0|1]\n"
      "  [--constraints 0|1] [--tstop 0|1] [--h0 H] [--repeat K] [--threads T]\n"
      "  [--force-threads] [--ref FILE] [--dump-y FILE]\n"
      "  [--ref-out FILE] [--dump-out FILE] [--header] [--list] [--verbose]\n");
}

static double now(void)
{
   struct timespec ts;
   clock_gettime(CLOCK_MONOTONIC, &ts);
   return (double)ts.tv_sec + 1e-9 * (double)ts.tv_nsec;
}

static int cmp_double(const void *a, const void *b)
{
   const double x = *(const double *)a, y = *(const double *)b;
   return (x > y) - (x < y);
}

static bench_result *result_new(int neq, int nout, int record)
{
   bench_result *r = calloc(1, sizeof *r);
   if (!r) return NULL;
   r->y_end = calloc((size_t)neq, sizeof(double));
   r->y0_ic = calloc((size_t)neq, sizeof(double));
   r->yp0_ic = calloc((size_t)neq, sizeof(double));
   r->y_out = record ? calloc((size_t)neq * (size_t)(nout > 0 ? nout : 1), sizeof(double))
                     : NULL;
   return r;
}

static void result_free(bench_result *r)
{
   if (!r) return;
   free(r->y_end); free(r->y0_ic); free(r->yp0_ic); free(r->y_out); free(r);
}

/* Bitwise equality of the solution and equality of the counters. */
static int result_same(const bench_result *a, const bench_result *b, int neq)
{
   return a->status == b->status && a->nroots_found == b->nroots_found &&
          memcmp(a->y_end, b->y_end, sizeof(double) * (size_t)neq) == 0 &&
          a->nst == b->nst && a->nre == b->nre && a->nre_ls == b->nre_ls &&
          a->nje == b->nje && a->nsetups == b->nsetups && a->netf == b->netf &&
          a->ncfn == b->ncfn && a->nni == b->nni && a->nli == b->nli &&
          a->ncfl == b->ncfl && a->nps == b->nps && a->nrte == b->nrte;
}

typedef struct {
   const bench_problem *p;
   const bench_backend *be;
   const bench_options *o;
   int n;
   int neq;
   pthread_barrier_t *barrier;
   bench_result *res;
   int ok;
} thread_job;

static void *thread_main(void *arg)
{
   thread_job *j = (thread_job *)arg;
   void *ctx = j->p->create ? j->p->create(j->n) : NULL;
   j->res = result_new(j->neq, j->p->nout, 0);
   if (!j->res) { j->ok = 0; return NULL; }
   pthread_barrier_wait(j->barrier);
   j->be->run(j->p, ctx, j->neq, j->o, j->res);
   if (j->p->destroy) j->p->destroy(ctx);
   j->ok = 1;
   return NULL;
}

static void sanitize(char *dst, size_t len, const char *src)
{
   size_t i = 0;
   for (; src[i] && i + 1 < len; i++)
      dst[i] = (src[i] == ',' || src[i] == '"' || src[i] == '\n' || src[i] == '\r')
                  ? ';'
                  : src[i];
   dst[i] = '\0';
}

static int read_ref(const char *file, int neq, double *ref)
{
   FILE *f = fopen(file, "r");
   int i;
   if (!f) return 1;
   for (i = 0; i < neq; i++)
      if (fscanf(f, "%lf", &ref[i]) != 1) { fclose(f); return 1; }
   fclose(f);
   return 0;
}

int main(int argc, char **argv)
{
   const char *pname = NULL, *bname = NULL, *reffile = NULL, *dumpfile = NULL,
              *refoutfile = NULL, *dumpoutfile = NULL;
   bench_options o;
   int n = 0, repeat = 1, nthreads = 0, force_threads = 0, list = 0, header = 0;
   int a, k, i;
   double rtol = 1e-6, atol = -1.0;
   const bench_problem *p;
   const bench_backend *be = NULL;
   int out_fd;
   FILE *out;

   memset(&o, 0, sizeof o);
   o.linsol = BENCH_DENSE; o.analytic_jac = 1;

   for (a = 1; a < argc; a++) {
      const char *s = argv[a];
      const char *v = (a + 1 < argc) ? argv[a + 1] : NULL;
#define OPT(name) (strcmp(s, name) == 0 && v && (a++, 1))
      if (OPT("--problem")) pname = v;
      else if (OPT("--backend")) bname = v;
      else if (OPT("--rtol")) rtol = atof(v);
      else if (OPT("--atol")) atol = atof(v);
      else if (OPT("--linsol")) {
         if (!strcmp(v, "dense")) o.linsol = BENCH_DENSE;
         else if (!strcmp(v, "band")) o.linsol = BENCH_BAND;
         else if (!strcmp(v, "krylov")) o.linsol = BENCH_KRYLOV;
         else { usage(); return 2; }
      }
      else if (OPT("--jac")) {
         if (!strcmp(v, "analytic")) o.analytic_jac = 1;
         else if (!strcmp(v, "fd")) o.analytic_jac = 0;
         else { usage(); return 2; }
      }
      else if (OPT("--precond")) o.precond = atoi(v);
      else if (OPT("--n")) n = atoi(v);
      else if (OPT("--matched")) o.matched = atoi(v);
      else if (OPT("--ic")) {
         if (!strcmp(v, "none")) o.ic = BENCH_IC_NONE;
         else if (!strcmp(v, "alg")) o.ic = BENCH_IC_ALGEBRAIC;
         else if (!strcmp(v, "y")) o.ic = BENCH_IC_Y;
         else { usage(); return 2; }
      }
      else if (OPT("--ic-perturb")) o.ic_perturb = atof(v);
      else if (OPT("--roots")) o.roots = atoi(v);
      else if (OPT("--constraints")) o.constraints = atoi(v);
      else if (OPT("--tstop")) o.tstop = atoi(v);
      else if (OPT("--h0")) o.h0 = atof(v);
      else if (OPT("--repeat")) repeat = atoi(v);
      else if (OPT("--threads")) nthreads = atoi(v);
      else if (OPT("--ref")) reffile = v;
      else if (OPT("--dump-y")) dumpfile = v;
      else if (OPT("--ref-out")) refoutfile = v;
      else if (OPT("--dump-out")) dumpoutfile = v;
      else if (!strcmp(s, "--force-threads")) force_threads = 1;
      else if (!strcmp(s, "--header")) header = 1;
      else if (!strcmp(s, "--list")) list = 1;
      else if (!strcmp(s, "--verbose")) o.verbose = 1;
      else { fprintf(stderr, "bad argument: %s\n", s); usage(); return 2; }
#undef OPT
   }

   if (header) { printf("%s\n", HEADER); return 0; }
   if (list) {
      for (i = 0; i < bench_problem_count(); i++) {
         const bench_problem *q = bench_problem_get(i);
         printf("%s\t%s\n", q->name, q->description);
      }
      return 0;
   }
   if (!pname || !bname) { usage(); return 2; }
   p = bench_problem_find(pname);
   if (!p) { fprintf(stderr, "unknown problem: %s\n", pname); return 2; }
   if (!strcmp(bname, "daskr")) be = &bench_backend_daskr;
   else if (!strcmp(bname, "ida")) be = &bench_backend_ida;
#ifdef HAVE_DDASKR
   else if (!strcmp(bname, "ddaskr")) be = &bench_backend_ddaskr;
#endif
   if (!be) { fprintf(stderr, "unknown or unavailable backend: %s\n", bname); return 2; }
   if (repeat < 1) repeat = 1;
   o.rtol = rtol;
   o.atol = atol < 0.0 ? rtol : atol;
   if (!p->create) n = 0; else if (n <= 0) n = p->default_n;

   /* stdout -> stderr for everything but the RESULT line */
   fflush(stdout);
   out_fd = dup(1);
   out = fdopen(out_fd, "w");
   dup2(2, 1);

   o.record_outputs = ((p->reference_at != NULL || refoutfile != NULL
                        || dumpoutfile != NULL) && p->nout > 0);

   /* serial runs */
   int neq = 0;
   double *times = malloc(sizeof(double) * (size_t)repeat);
   bench_result *first = NULL;
   int deterministic = 1;
   for (k = 0; k < repeat; k++) {
      void *ctx = p->create ? p->create(n) : NULL;
      bench_result *r;
      double t0, t1;
      neq = p->get_neq ? p->get_neq(ctx) : p->neq;
      r = result_new(neq, p->nout, o.record_outputs);
      t0 = now();
      be->run(p, ctx, neq, &o, r);
      t1 = now();
      times[k] = t1 - t0;
      if (p->destroy) p->destroy(ctx);
      if (k == 0) first = r;
      else {
         if (!result_same(first, r, neq)) deterministic = 0;
         result_free(r);
      }
   }
   {
      double tmin;
      double tmed;
      qsort(times, (size_t)repeat, sizeof(double), cmp_double);
      tmin = times[0];
      tmed = (repeat % 2) ? times[repeat / 2]
                          : 0.5 * (times[repeat / 2 - 1] + times[repeat / 2]);

      /* errors against the reference */
      double scd = NAN, mescd = NAN, maxabs = NAN, mescd_out = NAN;
      int have_ref = 0;
      {
         void *ctx = p->create ? p->create(n) : NULL;
         double *ref = calloc((size_t)neq, sizeof(double));
         double *sc = malloc(sizeof(double) * (size_t)neq);
         if (reffile) have_ref = (read_ref(reffile, neq, ref) == 0);
         else if (p->reference) have_ref = (p->reference(ctx, ref) == 0);
         if (have_ref && first->status == 0) {
            double mr = 0.0, mm = 0.0;
            int nz = 0;
            for (i = 0; i < neq; i++) sc[i] = 1.0;
            if (p->atol_scale) p->atol_scale(ctx, sc);
            maxabs = 0.0;
            for (i = 0; i < neq; i++) {
               const double e = fabs(first->y_end[i] - ref[i]);
               const double ai = o.atol * sc[i];
               if (e > maxabs) maxabs = e;
               if (ref[i] != 0.0) {
                  nz = 1;
                  if (e / fabs(ref[i]) > mr) mr = e / fabs(ref[i]);
               }
               const double m = e / (ai / o.rtol + fabs(ref[i]));
               if (m > mm) mm = m;
            }
            if (nz) scd = -log10(mr > 1e-20 ? mr : 1e-20);
            mescd = -log10(mm > 1e-20 ? mm : 1e-20);
         }
         /* mixed error at all output points, against reference_at or --ref-out */
         if (o.record_outputs && first->y_out && first->status == 0 &&
             (p->reference_at != NULL || refoutfile)) {
            double *yr = malloc(sizeof(double) * (size_t)neq);
            double *refall = NULL;
            double worst = 0.0;
            int okk = (yr != NULL);
            if (okk && refoutfile) {
               FILE *f = fopen(refoutfile, "r");
               refall = malloc(sizeof(double) * (size_t)neq * (size_t)p->nout);
               okk = (f != NULL && refall != NULL);
               for (k = 0; okk && k < p->nout; k++)
                  for (i = 0; i < neq; i++)
                     if (fscanf(f, "%lf", &refall[(size_t)k * neq + i]) != 1) {
                        okk = 0;
                        break;
                     }
               if (f) fclose(f);
            }
            for (i = 0; i < neq; i++) sc[i] = 1.0;
            if (p->atol_scale) p->atol_scale(ctx, sc);
            for (k = 0; okk && k < p->nout; k++) {
               if (refall)
                  memcpy(yr, refall + (size_t)k * neq, sizeof(double) * (size_t)neq);
               else if (p->reference_at(ctx, p->output(ctx, k), yr) != 0) {
                  okk = 0;
                  break;
               }
               for (i = 0; i < neq; i++) {
                  const double e = fabs(first->y_out[(size_t)k * neq + i] - yr[i]);
                  const double m = e / (o.atol * sc[i] / o.rtol + fabs(yr[i]));
                  if (isnan(m)) worst = INFINITY;
                  else if (m > worst) worst = m;
               }
            }
            if (okk) mescd_out = -log10(worst > 1e-20 ? worst : 1e-20);
            free(yr); free(refall);
         }
         free(ref); free(sc);
         if (p->destroy) p->destroy(ctx);
      }

      if (dumpfile && first->status == 0) {
         FILE *f = fopen(dumpfile, "w");
         if (f) {
            for (i = 0; i < neq; i++) fprintf(f, "%.17e\n", first->y_end[i]);
            fclose(f);
         }
      }

      if (dumpoutfile && first->status == 0 && first->y_out) {
         FILE *f = fopen(dumpoutfile, "w");
         if (f) {
            for (k = 0; k < p->nout; k++) {
               for (i = 0; i < neq; i++)
                  fprintf(f, "%s%.17e", i ? " " : "", first->y_out[(size_t)k * neq + i]);
               fprintf(f, "\n");
            }
            fclose(f);
         }
      }

      /* threads */
      int thread_ok = -1;
      if (nthreads > 0 && (be->thread_safe || force_threads)) {
         pthread_t *th = malloc(sizeof(pthread_t) * (size_t)nthreads);
         thread_job *jobs = calloc((size_t)nthreads, sizeof(thread_job));
         pthread_barrier_t bar;
         int created = 0;
         pthread_barrier_init(&bar, NULL, (unsigned)nthreads);
         for (i = 0; i < nthreads; i++) {
            jobs[i].p = p; jobs[i].be = be; jobs[i].o = &o; jobs[i].n = n;
            jobs[i].neq = neq; jobs[i].barrier = &bar;
            if (pthread_create(&th[i], NULL, thread_main, &jobs[i]) != 0) break;
            created++;
         }
         thread_ok = (created == nthreads);
         for (i = 0; i < created; i++) pthread_join(th[i], NULL);
         for (i = 0; i < nthreads; i++) {
            if (!jobs[i].ok || !jobs[i].res || !result_same(first, jobs[i].res, neq))
               thread_ok = 0;
            result_free(jobs[i].res);
         }
         pthread_barrier_destroy(&bar);
         free(th); free(jobs);
      }

      /* the RESULT line */
      static const char *linsol_n[] = {"dense", "band", "krylov"};
      static const char *ic_n[] = {"none", "alg", "y"};
      char msg[300], roots[BENCH_MAX_ROOTS * 40 + 8];
      size_t pos = 0;
      int nr = first->nroots_found < BENCH_MAX_ROOTS
                  ? first->nroots_found : BENCH_MAX_ROOTS;
      roots[0] = '\0';
      for (i = 0; i < nr; i++)
         pos += (size_t)snprintf(roots + pos, sizeof roots - pos, "%s%d:%d:%.15e",
                                 i ? ";" : "", first->root_index[i], first->root_dir[i],
                                 first->root_t[i]);
      sanitize(msg, sizeof msg, first->message);

      fprintf(out, "RESULT,%s,", p->name);
      if (p->create) fprintf(out, "%d", n);
      fprintf(out, ",%d,%s,%s,%s,%d,%d,%s,%d,%d,%.6e,%.6e,%d,%d,%.15e,%.9e,%.9e,", neq,
              be->name, linsol_n[o.linsol], o.analytic_jac ? "analytic" : "fd",
              o.linsol == BENCH_KRYLOV ? o.precond : 0, o.matched, ic_n[o.ic], o.roots,
              o.constraints, o.rtol, o.atol, first->status, first->solver_code,
              first->t_reached, tmin, tmed);
      fprintf(out, "%ld,%ld,%ld,%ld,%ld,%ld,%ld,%ld,%ld,%ld,%ld,%ld,%d,%.6e,", first->nst,
              first->nre, first->nre_ls, first->nje, first->nsetups, first->netf,
              first->ncfn, first->nni, first->nli, first->ncfl, first->nps, first->nrte,
              first->last_order, first->last_h);
      if (!isnan(scd)) fprintf(out, "%.4f", scd);
      fprintf(out, ",");
      if (!isnan(mescd)) fprintf(out, "%.4f", mescd);
      fprintf(out, ",");
      if (!isnan(maxabs)) fprintf(out, "%.6e", maxabs);
      fprintf(out, ",");
      if (!isnan(mescd_out)) fprintf(out, "%.4f", mescd_out);
      fprintf(out, ",%d,", deterministic);
      if (thread_ok >= 0) fprintf(out, "%d", thread_ok);
      fprintf(out, ",%d,%s,\"%s\"\n", first->nroots_found, roots, msg);
      fflush(out);
   }
   result_free(first);
   free(times);
   return 0;
}
